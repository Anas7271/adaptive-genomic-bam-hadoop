/*
 * p1_map.c — GenoBalance Phase 1 BaseProfiler Mapper + In-Memory Combiner
 *
 * Input (via NLineInputFormat):
 *   [byte_offset\t]split_id\tmap_bucket\tsample_id\tbam_path\treg1;reg2;...
 *
 * Test mode (direct SAM on stdin, no samtools subprocess):
 *   p1_map --test-sam <chrom> <rs> <re> <sample> [rmap.tsv]
 *
 * Output (<K1P, V1P> for Custom Partitioner & Sort Grouper):
 *   reducer_id \t ref_id \t pos_10d \t sample_id \t nt \t cigar \t qbin \t count
 */
#define _POSIX_C_SOURCE 200809L
#ifdef _MSC_VER
#define _CRT_SECURE_NO_WARNINGS
#endif

#include <errno.h>
#include <limits.h>
#include <math.h>
#include <stddef.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifndef _WIN32
#include <sys/types.h>
#include <sys/wait.h>
#include <unistd.h>
#endif

#define HT_SIZE (1u << 19) /* 524,288 slots (~6 MB RAM) */
#define HT_MASK (HT_SIZE - 1u)
#define FLUSH_LIMIT 300000u
#define CHROM_MAX 128
#define MAX_MD_LEN 100000000u
#define PHRED_MAX 93

typedef struct {
    char chrom[CHROM_MAX];
    uint32_t start, end;
    int red_id;
} RedInterval;

typedef struct {
    uint32_t pos;
    uint8_t nt;   /* 0=A, 1=T, 2=C, 3=G, 4=N, 5=- */
    uint8_t cig;  /* 0=M(match), 1=X(mismatch), 2=D(del), 3=I(ins) */
    uint8_t qbin; /* Exact joint-error Phred bin: 0, 1, 2, 3 */
    uint8_t used;
    uint32_t cnt;
} Slot;

static const char NT_CH[6] = {'A', 'T', 'C', 'G', 'N', '-'};
static const char CIG_CH[4] = {'M', 'X', 'D', 'I'};

static RedInterval *rmap = NULL;
static size_t rmap_n = 0, last_rmap = 0;
static int rmap_disjoint = 1;
static Slot ht[HT_SIZE];
static uint32_t ht_used = 0;
static uint8_t *md_mm = NULL;
static size_t md_mm_cap = 0;
static uint8_t qbin_lut[PHRED_MAX + 1][PHRED_MAX + 1];

static inline int is_ascii_digit(char c) {
    return (c >= '0' && c <= '9');
}

static inline int is_ascii_alpha(char c) {
    return (c >= 'A' && c <= 'Z') || (c >= 'a' && c <= 'z');
}

static ptrdiff_t read_line(char **lineptr, size_t *n, FILE *stream) {
    if (!lineptr || !n || !stream) return -1;
    if (*lineptr == NULL || *n < 256u) {
        size_t init_n = 4096u;
        char *tmp = (char *)realloc(*lineptr, init_n);
        if (!tmp) {
            fprintf(stderr, "Out of memory allocating line buffer\n");
            exit(1);
        }
        *lineptr = tmp;
        *n = init_n;
    }
    size_t len = 0;
    for (;;) {
        size_t avail = *n - len;
        int chunk = (avail > (size_t)INT_MAX) ? INT_MAX : (int)avail;
        if (!fgets(*lineptr + len, chunk, stream)) {
            return (len > 0) ? (ptrdiff_t)len : -1;
        }
        size_t got = strlen(*lineptr + len);
        len += got;
        if (len > 0 && (*lineptr)[len - 1] == '\n') {
            return (ptrdiff_t)len;
        }
        if (feof(stream)) {
            return (ptrdiff_t)len;
        }
        if (*n > SIZE_MAX / 2u) {
            fprintf(stderr, "Line buffer capacity overflow\n");
            exit(1);
        }
        size_t new_n = (*n) * 2u;
        char *tmp = (char *)realloc(*lineptr, new_n);
        if (!tmp) {
            fprintf(stderr, "Out of memory growing line buffer\n");
            exit(1);
        }
        *lineptr = tmp;
        *n = new_n;
    }
}

static int cmp_red_interval(const void *a, const void *b) {
    const RedInterval *ra = (const RedInterval *)a;
    const RedInterval *rb = (const RedInterval *)b;
    int c = strcmp(ra->chrom, rb->chrom);
    if (c != 0) return c;
    if (ra->start < rb->start) return -1;
    if (ra->start > rb->start) return 1;
    if (ra->end < rb->end) return -1;
    if (ra->end > rb->end) return 1;
    return 0;
}

static void load_rmap_internal(const char *path, int required) {
    FILE *f = fopen(path, "r");
    if (!f) {
        if (required) {
            fprintf(stderr, "Cannot open reducer map: %s\n", path);
            exit(1);
        }
        return;
    }
    size_t cap = 128u;
    rmap = (RedInterval *)malloc(cap * sizeof(RedInterval));
    if (!rmap) {
        fprintf(stderr, "Out of memory allocating reducer map\n");
        fclose(f);
        exit(1);
    }
    char line[512];
    while (fgets(line, sizeof(line), f)) {
        if (line[0] == '#' || strncmp(line, "chrom\t", 6) == 0) continue;
        char c[CHROM_MAX];
        uint32_t s = 0, e = 0;
        int rid = 0;
        if (sscanf(line, "%127s\t%u\t%u\t%d", c, &s, &e, &rid) == 4) {
            if (rmap_n >= cap) {
                if (cap > SIZE_MAX / (2u * sizeof(RedInterval))) {
                    fprintf(stderr, "Reducer map capacity overflow\n");
                    fclose(f);
                    exit(1);
                }
                cap *= 2u;
                RedInterval *tmp = (RedInterval *)realloc(rmap, cap * sizeof(RedInterval));
                if (!tmp) {
                    fprintf(stderr, "Out of memory growing reducer map\n");
                    fclose(f);
                    exit(1);
                }
                rmap = tmp;
            }
            strcpy(rmap[rmap_n].chrom, c);
            rmap[rmap_n].start = s;
            rmap[rmap_n].end = e;
            rmap[rmap_n].red_id = rid;
            rmap_n++;
        }
    }
    fclose(f);

    if (rmap_n > 1u) {
        qsort(rmap, rmap_n, sizeof(RedInterval), cmp_red_interval);
    }
    rmap_disjoint = 1;
    for (size_t i = 1u; i < rmap_n; i++) {
        if (strcmp(rmap[i - 1u].chrom, rmap[i].chrom) == 0 && rmap[i - 1u].end >= rmap[i].start) {
            rmap_disjoint = 0;
            break;
        }
    }
    last_rmap = 0;
}

static inline int find_reducer(const char *chrom, uint32_t pos) {
    if (rmap_n == 0) return 0;
    RedInterval *ri = &rmap[last_rmap];
    if (pos >= ri->start && pos <= ri->end && strcmp(ri->chrom, chrom) == 0) return ri->red_id;

    /* O(log R) binary search over sorted (chrom, start) intervals */
    size_t lo = 0, hi = rmap_n;
    while (lo < hi) {
        size_t mid = lo + (hi - lo) / 2u;
        int cmp = strcmp(rmap[mid].chrom, chrom);
        if (cmp < 0 || (cmp == 0 && rmap[mid].start <= pos)) {
            lo = mid + 1u;
        } else {
            hi = mid;
        }
    }
    if (lo > 0u) {
        size_t idx = lo - 1u;
        if (strcmp(rmap[idx].chrom, chrom) == 0 && pos >= rmap[idx].start && pos <= rmap[idx].end) {
            last_rmap = idx;
            return rmap[idx].red_id;
        }
        if (!rmap_disjoint) {
            while (idx > 0u) {
                idx--;
                if (strcmp(rmap[idx].chrom, chrom) != 0) break;
                if (pos >= rmap[idx].start && pos <= rmap[idx].end) {
                    last_rmap = idx;
                    return rmap[idx].red_id;
                }
            }
        }
    }
    return 0;
}

static void flush_ht(const char *chrom, const char *sample) {
    if (ht_used == 0) return;
    for (uint32_t i = 0; i < HT_SIZE; i++) {
        if (ht[i].used) {
            int rid = find_reducer(chrom, ht[i].pos);
            printf("%d\t%s\t%010u\t%s\t%c\t%c\t%u\t%u\n",
                   rid, chrom, ht[i].pos, sample,
                   NT_CH[ht[i].nt], CIG_CH[ht[i].cig], (unsigned)ht[i].qbin, ht[i].cnt);
            ht[i].used = 0;
        }
    }
    ht_used = 0;
}

static inline void ht_add(uint32_t pos, uint8_t nt, uint8_t cig, uint8_t qbin,
                          const char *chrom, const char *sample) {
    if (ht_used >= FLUSH_LIMIT) flush_ht(chrom, sample);
    uint64_t key = ((uint64_t)pos << 8) | ((uint64_t)nt << 4) | ((uint64_t)cig << 2) | qbin;
    uint32_t idx = (uint32_t)((key * 2654435761ULL) & HT_MASK);
    while (ht[idx].used) {
        if (ht[idx].pos == pos && ht[idx].nt == nt && ht[idx].cig == cig && ht[idx].qbin == qbin) {
            ht[idx].cnt++;
            return;
        }
        idx = (idx + 1u) & HT_MASK;
    }
    ht[idx].pos = pos;
    ht[idx].nt = nt;
    ht[idx].cig = cig;
    ht[idx].qbin = qbin;
    ht[idx].cnt = 1;
    ht[idx].used = 1;
    ht_used++;
}

static inline uint8_t nt_code(char c) {
    switch (c) {
        case 'A': case 'a': return 0;
        case 'T': case 't': return 1;
        case 'C': case 'c': return 2;
        case 'G': case 'g': return 3;
        default: return 4;
    }
}

/* Exact Joint-Error Phred lookup table over (seq_q, map_q) in [0..93] x [0..93]:
 *   p_joint = 1 - (1 - 10^(-qs/10)) * (1 - 10^(-qm/10)), q_joint = -10 * log10(p_joint)
 *   bins: q_joint <= 10 -> 0, <= 20 -> 1, <= 30 -> 2, > 30 -> 3.
 */
static void init_qbin_lut(void) {
    for (int qs = 0; qs <= PHRED_MAX; qs++) {
        for (int qm = 0; qm <= PHRED_MAX; qm++) {
            if (qs == 0 || qm == 0) {
                qbin_lut[qs][qm] = 0u;
                continue;
            }
            double ps = pow(10.0, -(double)qs / 10.0);
            double pm = pow(10.0, -(double)qm / 10.0);
            double p_joint = 1.0 - (1.0 - ps) * (1.0 - pm);
            double q_joint = -10.0 * log10(p_joint);
            if (q_joint <= 10.0) qbin_lut[qs][qm] = 0u;
            else if (q_joint <= 20.0) qbin_lut[qs][qm] = 1u;
            else if (q_joint <= 30.0) qbin_lut[qs][qm] = 2u;
            else qbin_lut[qs][qm] = 3u;
        }
    }
}

static inline uint8_t discretize_jp(int seq_q, int map_q) {
    int qs = (seq_q < 0) ? 0 : (seq_q > PHRED_MAX ? PHRED_MAX : seq_q);
    int qm = (map_q < 0) ? 0 : (map_q > PHRED_MAX ? PHRED_MAX : map_q);
    return qbin_lut[qs][qm];
}

static void ensure_md_cap(size_t needed) {
    if (needed <= md_mm_cap) return;
    size_t new_cap = md_mm_cap ? md_mm_cap : 1024u;
    while (new_cap < needed) {
        if (new_cap > SIZE_MAX / 2u) {
            new_cap = needed;
            break;
        }
        new_cap *= 2u;
    }
    uint8_t *tmp = (uint8_t *)realloc(md_mm, new_cap * sizeof(uint8_t));
    if (!tmp) {
        fprintf(stderr, "Out of memory growing MD mismatch buffer to %zu bytes\n", new_cap);
        exit(1);
    }
    md_mm = tmp;
    md_mm_cap = new_cap;
}

/* Parse BWA MD:Z: tag into dynamically sized mismatch array over aligned M/=/X positions */
static size_t parse_md(const char *md) {
    size_t n = 0;
    const char *p = md;
    while (*p) {
        if (is_ascii_digit(*p)) {
            size_t cnt = 0;
            while (is_ascii_digit(*p)) {
                size_t d = (size_t)(*p - '0');
                if (cnt > (MAX_MD_LEN - d) / 10u) {
                    fprintf(stderr, "MD run length overflow\n");
                    return n;
                }
                cnt = cnt * 10u + d;
                p++;
            }
            if (cnt > MAX_MD_LEN - n) {
                fprintf(stderr, "MD total length overflow\n");
                return n;
            }
            if (cnt > 0) {
                ensure_md_cap(n + cnt);
                memset(md_mm + n, 0, cnt);
                n += cnt;
            }
        } else if (*p == '^') {
            p++;
            while (*p && is_ascii_alpha(*p)) p++; /* deletions handled via CIGAR D */
        } else if (is_ascii_alpha(*p)) {
            if (n >= MAX_MD_LEN) {
                fprintf(stderr, "MD total length overflow\n");
                return n;
            }
            ensure_md_cap(n + 1u);
            md_mm[n++] = 1;
            p++;
        } else {
            p++;
        }
    }
    return n;
}

static void process_sam_line(char *sline, const char *chrom, uint32_t rstart,
                             uint32_t rend, const char *sample) {
    char *cols[12];
    int ncol = 0;
    char *p = sline;
    cols[ncol++] = p;
    while (*p && ncol < 12) {
        if (*p == '\t') {
            *p = '\0';
            cols[ncol++] = p + 1;
        }
        p++;
    }
    if (ncol < 11) return;

    if (!is_ascii_digit(cols[3][0])) return;
    errno = 0;
    char *pos_end = NULL;
    unsigned long long pos_raw = strtoull(cols[3], &pos_end, 10);
    if (errno == ERANGE || !pos_end || pos_end == cols[3] || *pos_end != '\0' ||
        pos_raw == 0ULL || pos_raw > (unsigned long long)UINT32_MAX) {
        return;
    }
    uint32_t ref_pos = (uint32_t)pos_raw;
    uint32_t read_start = ref_pos;

    if (!(is_ascii_digit(cols[4][0]) || (cols[4][0] == '-' && is_ascii_digit(cols[4][1])))) return;
    errno = 0;
    char *mq_end = NULL;
    long mapq_raw = strtol(cols[4], &mq_end, 10);
    if (errno == ERANGE || !mq_end || mq_end == cols[4] || *mq_end != '\0') return;
    int mapq = (mapq_raw < 0L) ? 0 : (mapq_raw > (long)PHRED_MAX ? PHRED_MAX : (int)mapq_raw);
    const char *cigar = cols[5], *seq = cols[9], *qual = cols[10];
    if (cigar[0] == '\0' || (cigar[0] == '*' && cigar[1] == '\0')) return;
    if (seq[0] == '\0' || (seq[0] == '*' && seq[1] == '\0')) return;

    size_t seq_len = strlen(seq);
    int has_qual = (qual[0] != '\0' && !(qual[0] == '*' && qual[1] == '\0'));
    size_t qual_len = has_qual ? strlen(qual) : 0u;

    size_t md_len = 0;
    if (ncol >= 12) {
        char *tags = cols[11];
        char *scan = tags;
        char *md_ptr = NULL;
        while ((md_ptr = strstr(scan, "MD:Z:")) != NULL) {
            if (md_ptr == tags || md_ptr[-1] == '\t') {
                break;
            }
            scan = md_ptr + 1;
        }
        if (md_ptr) {
            md_ptr += 5;
            char *endp = md_ptr;
            while (*endp && *endp != '\t' && *endp != '\n' && *endp != '\r') endp++;
            char saved = *endp;
            *endp = '\0';
            md_len = parse_md(md_ptr);
            *endp = saved;
        }
    }

    size_t q_pos = 0, md_idx = 0;
    const char *cp = cigar;
    while (*cp) {
        if (!is_ascii_digit(*cp)) { cp++; continue; }
        uint32_t oplen = 0;
        int overflow = 0;
        while (is_ascii_digit(*cp)) {
            uint32_t d = (uint32_t)(*cp - '0');
            if (oplen > ((uint32_t)INT_MAX - d) / 10u) {
                overflow = 1;
                while (is_ascii_digit(*cp)) cp++;
                break;
            }
            oplen = oplen * 10u + d;
            cp++;
        }
        char op = *cp ? *cp++ : '\0';
        if (!op || overflow) break;

        if (op == 'M' || op == '=' || op == 'X') {
            for (uint32_t k = 0; k < oplen; k++) {
                uint8_t is_mm = (op == 'X') ? 1u : (op == '=') ? 0u : (md_idx < md_len ? md_mm[md_idx] : 0u);
                md_idx++;
                /* Exact coordinate clipping [rstart, rend] prevents boundary double-counting */
                if (ref_pos >= rstart && ref_pos <= rend && q_pos < seq_len) {
                    int sq = (has_qual && q_pos < qual_len) ? ((int)(unsigned char)qual[q_pos] - 33) : 20;
                    if (sq < 0) sq = 0;
                    ht_add(ref_pos, nt_code(seq[q_pos]), is_mm ? 1u : 0u, discretize_jp(sq, mapq), chrom, sample);
                }
                if (ref_pos == UINT32_MAX) return;
                ref_pos++;
                q_pos++;
            }
        } else if (op == 'I') {
            /* Left-anchor insertion to preceding aligned base so trailing I never drops across split boundaries */
            uint32_t anchor = (ref_pos > read_start) ? (ref_pos - 1u) : ref_pos;
            for (uint32_t k = 0; k < oplen; k++) {
                if (anchor >= rstart && anchor <= rend && q_pos < seq_len) {
                    int sq = (has_qual && q_pos < qual_len) ? ((int)(unsigned char)qual[q_pos] - 33) : 20;
                    if (sq < 0) sq = 0;
                    ht_add(anchor, nt_code(seq[q_pos]), 3u, discretize_jp(sq, mapq), chrom, sample);
                }
                q_pos++;
            }
        } else if (op == 'D') {
            uint8_t qb = discretize_jp(0, mapq);
            for (uint32_t k = 0; k < oplen; k++) {
                if (ref_pos >= rstart && ref_pos <= rend) ht_add(ref_pos, 5u, 2u, qb, chrom, sample);
                if (ref_pos == UINT32_MAX) return;
                ref_pos++;
            }
        } else if (op == 'N') {
            if (oplen > UINT32_MAX - ref_pos) return;
            ref_pos += oplen;
        } else if (op == 'S') {
            if ((size_t)oplen > SIZE_MAX - q_pos) return;
            q_pos += (size_t)oplen;
        }
    }
}

static int parse_region(const char *reg_tok, char *chrom, size_t chrom_sz,
                        uint32_t *rs, uint32_t *re) {
    const char *colon = strrchr(reg_tok, ':');
    if (!colon || colon == reg_tok) return 0;
    size_t clen = (size_t)(colon - reg_tok);
    if (clen == 0u || clen >= chrom_sz) return 0;
    memcpy(chrom, reg_tok, clen);
    chrom[clen] = '\0';

    if (!is_ascii_digit(colon[1])) return 0;
    errno = 0;
    char *end1 = NULL;
    unsigned long long s_val = strtoull(colon + 1, &end1, 10);
    if (errno == ERANGE || !end1 || end1 == colon + 1 || *end1 != '-') return 0;
    if (!is_ascii_digit(end1[1])) return 0;
    errno = 0;
    char *end2 = NULL;
    unsigned long long e_val = strtoull(end1 + 1, &end2, 10);
    if (errno == ERANGE || !end2 || end2 == end1 + 1 || *end2 != '\0') return 0;
    if (s_val > (unsigned long long)UINT32_MAX || e_val > (unsigned long long)UINT32_MAX) return 0;
    if (s_val > e_val) return 0;
    *rs = (uint32_t)s_val;
    *re = (uint32_t)e_val;
    return 1;
}

#ifndef _WIN32
static int run_samtools_region(const char *bam, const char *chrom, uint32_t rs,
                               uint32_t re, const char *sample,
                               char **sline, size_t *scap) {
    char reg_arg[CHROM_MAX + 32];
    snprintf(reg_arg, sizeof(reg_arg), "%s:%u-%u", chrom, rs, re);

    int pipefd[2];
    if (pipe(pipefd) != 0) {
        perror("pipe");
        return 2;
    }

    pid_t pid = fork();
    if (pid < 0) {
        perror("fork");
        close(pipefd[0]);
        close(pipefd[1]);
        return 2;
    }

    if (pid == 0) {
        close(pipefd[0]);
        if (dup2(pipefd[1], STDOUT_FILENO) < 0) {
            perror("dup2");
            _exit(127);
        }
        close(pipefd[1]);
        char *cmd_argv[] = {
            (char *)"samtools",
            (char *)"view",
            (char *)"-F",
            (char *)"0x704",
            (char *)"-q",
            (char *)"20",
            (char *)bam,
            reg_arg,
            NULL
        };
        execvp("samtools", cmd_argv);
        perror("execvp samtools");
        _exit(127);
    }

    close(pipefd[1]);
    FILE *fp = fdopen(pipefd[0], "r");
    if (!fp) {
        perror("fdopen");
        close(pipefd[0]);
        int status = 0;
        while (waitpid(pid, &status, 0) < 0 && errno == EINTR) {}
        return 2;
    }

    ptrdiff_t slen;
    while ((slen = read_line(sline, scap, fp)) != -1) {
        while (slen > 0 && ((*sline)[slen - 1] == '\n' || (*sline)[slen - 1] == '\r')) {
            (*sline)[--slen] = '\0';
        }
        if (slen > 0 && (*sline)[0] != '@') {
            process_sam_line(*sline, chrom, rs, re, sample);
        }
    }
    fclose(fp);

    int status = 0;
    while (waitpid(pid, &status, 0) < 0) {
        if (errno != EINTR) return 3;
    }
    if (!WIFEXITED(status) || WEXITSTATUS(status) != 0) {
        return 3;
    }
    flush_ht(chrom, sample);
    return 0;
}
#else
static int run_samtools_region(const char *bam, const char *chrom, uint32_t rs,
                               uint32_t re, const char *sample,
                               char **sline, size_t *scap) {
    (void)bam;
    (void)chrom;
    (void)rs;
    (void)re;
    (void)sample;
    (void)sline;
    (void)scap;
    fprintf(stderr, "BAM streaming via samtools requires POSIX (use --test-sam on Windows)\n");
    return 2;
}
#endif

int main(int argc, char **argv) {
    if (argc >= 2 && (strcmp(argv[1], "--version") == 0 || strcmp(argv[1], "-v") == 0)) {
        printf("p1_map (GenoBalance Phase 1 Mapper+Combiner) 2.0\n");
        return 0;
    }
    if (argc >= 2 && (strcmp(argv[1], "--help") == 0 || strcmp(argv[1], "-h") == 0)) {
        printf("p1_map (GenoBalance Phase 1 Mapper+Combiner) 2.0\n");
        printf("Usage: %s <rmap.tsv> | --test-sam <chrom> <rs> <re> <sample> [rmap.tsv]\n", argv[0]);
        return 0;
    }

    memset(ht, 0, sizeof(ht));
    init_qbin_lut();

    if (argc >= 2 && strcmp(argv[1], "--test-sam") == 0) {
        if (argc < 6) {
            fprintf(stderr, "Usage: %s --test-sam <chrom> <rs> <re> <sample> [rmap.tsv]\n", argv[0]);
            return 1;
        }
        const char *chrom = argv[2];
        if (!is_ascii_digit(argv[3][0]) || !is_ascii_digit(argv[4][0])) {
            fprintf(stderr, "Invalid region coordinates: %s %s\n", argv[3], argv[4]);
            return 1;
        }
        errno = 0;
        char *rs_end = NULL;
        unsigned long long rs_raw = strtoull(argv[3], &rs_end, 10);
        if (errno == ERANGE || !rs_end || *rs_end != '\0' || rs_raw > (unsigned long long)UINT32_MAX) {
            fprintf(stderr, "Invalid region start coordinate: %s\n", argv[3]);
            return 1;
        }
        errno = 0;
        char *re_end = NULL;
        unsigned long long re_raw = strtoull(argv[4], &re_end, 10);
        if (errno == ERANGE || !re_end || *re_end != '\0' || re_raw > (unsigned long long)UINT32_MAX) {
            fprintf(stderr, "Invalid region end coordinate: %s\n", argv[4]);
            return 1;
        }
        if (rs_raw > re_raw) {
            fprintf(stderr, "Inverted region coordinates: %llu-%llu\n", rs_raw, re_raw);
            return 1;
        }
        uint32_t rs = (uint32_t)rs_raw;
        uint32_t re = (uint32_t)re_raw;
        const char *sample = argv[5];

        if (argc >= 7) {
            load_rmap_internal(argv[6], 1);
        } else {
            load_rmap_internal("rmap.tsv", 0);
        }

        char *sline = NULL;
        size_t scap = 0;
        ptrdiff_t slen;
        while ((slen = read_line(&sline, &scap, stdin)) != -1) {
            while (slen > 0 && (sline[slen - 1] == '\n' || sline[slen - 1] == '\r')) {
                sline[--slen] = '\0';
            }
            if (slen > 0 && sline[0] != '@') {
                process_sam_line(sline, chrom, rs, re, sample);
            }
        }
        flush_ht(chrom, sample);
        free(sline);
        free(rmap);
        free(md_mm);
        return 0;
    }

    if (argc < 2) {
        fprintf(stderr, "Usage: %s <rmap.tsv> | --test-sam <chrom> <rs> <re> <sample> [rmap.tsv]\n", argv[0]);
        return 1;
    }
    load_rmap_internal(argv[1], 1);

    char *line = NULL, *sline = NULL;
    size_t lcap = 0, scap = 0;
    ptrdiff_t llen;
    int rc = 0;
    while ((llen = read_line(&line, &lcap, stdin)) != -1) {
        while (llen > 0 && (line[llen - 1] == '\n' || line[llen - 1] == '\r')) line[--llen] = '\0';
        if (llen == 0) continue;

        char *p = line;
        if (strncmp(p, "S_", 2) != 0) {
            char *t = strchr(p, '\t');
            if (!t) continue;
            p = t + 1;
        }
        char *f_split = p;
        char *t1 = strchr(f_split, '\t'); if (!t1) continue; *t1 = '\0';
        char *f_mb = t1 + 1;
        char *t2 = strchr(f_mb, '\t'); if (!t2) continue; *t2 = '\0';
        char *sample = t2 + 1;
        char *t3 = strchr(sample, '\t'); if (!t3) continue; *t3 = '\0';
        char *bam = t3 + 1;
        char *t4 = strchr(bam, '\t'); if (!t4) continue; *t4 = '\0';
        char *regions = t4 + 1;

        char *reg_tok = strtok(regions, ";");
        while (reg_tok) {
            char chrom[CHROM_MAX];
            uint32_t rs = 0, re = 0;
            if (!parse_region(reg_tok, chrom, sizeof(chrom), &rs, &re)) {
                fprintf(stderr, "Malformed region token: %s\n", reg_tok);
                rc = 1;
                goto cleanup;
            }
            rc = run_samtools_region(bam, chrom, rs, re, sample, &sline, &scap);
            if (rc != 0) goto cleanup;
            reg_tok = strtok(NULL, ";");
        }
    }

cleanup:
    free(line);
    free(sline);
    free(rmap);
    free(md_mm);
    return rc;
}
