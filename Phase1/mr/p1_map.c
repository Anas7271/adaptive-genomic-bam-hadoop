/*
 * p1_map.c — Samaddar et al. (2019) Algorithm 1 Mapper + In-Memory Combiner
 *
 * Input (via NLineInputFormat):
 *   [byte_offset\t]split_id\tmap_bucket\tsample_id\tbam_path\treg1;reg2;...
 *
 * Output (<K1P, V1P> for Custom Partitioner & Sort Grouper):
 *   reducer_id \t ref_id \t pos_10d \t sample_id \t nt \t cigar \t qbin \t count
 */
#define _POSIX_C_SOURCE 200809L
#include <ctype.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define HT_SIZE (1u << 19) /* 524,288 slots (~6 MB RAM) */
#define HT_MASK (HT_SIZE - 1u)
#define FLUSH_LIMIT 350000u
#define MAX_READ_BP 16384

typedef struct {
    char chrom[48];
    uint32_t start, end;
    int red_id;
} RedInterval;

typedef struct {
    uint32_t pos;
    uint8_t nt;   /* 0=A, 1=T, 2=C, 3=G, 4=N, 5=- */
    uint8_t cig;  /* 0=M(match), 1=X(mismatch), 2=D(del), 3=I(ins) */
    uint8_t qbin; /* Samaddar Alg 1 discrete bin: 0, 1, 2, 3 */
    uint8_t used;
    uint32_t cnt;
} Slot;

static const char NT_CH[6] = {'A', 'T', 'C', 'G', 'N', '-'};
static const char CIG_CH[4] = {'M', 'X', 'D', 'I'};

static RedInterval *rmap = NULL;
static int rmap_n = 0, last_rmap = 0;
static Slot ht[HT_SIZE];
static uint32_t ht_used = 0;
static uint8_t md_mm[MAX_READ_BP];

static void load_rmap(const char *path) {
    FILE *f = fopen(path, "r");
    if (!f) {
        fprintf(stderr, "Cannot open reducer map: %s\n", path);
        exit(1);
    }
    int cap = 128;
    rmap = (RedInterval *)malloc(cap * sizeof(RedInterval));
    char line[512];
    while (fgets(line, sizeof(line), f)) {
        if (line[0] == '#' || strncmp(line, "chrom\t", 6) == 0) continue;
        char c[48];
        uint32_t s, e;
        int rid;
        if (sscanf(line, "%47s\t%u\t%u\t%d", c, &s, &e, &rid) == 4) {
            if (rmap_n >= cap) {
                cap *= 2;
                rmap = (RedInterval *)realloc(rmap, cap * sizeof(RedInterval));
            }
            strcpy(rmap[rmap_n].chrom, c);
            rmap[rmap_n].start = s;
            rmap[rmap_n].end = e;
            rmap[rmap_n].red_id = rid;
            rmap_n++;
        }
    }
    fclose(f);
}

static inline int find_reducer(const char *chrom, uint32_t pos) {
    if (rmap_n == 0) return 0;
    RedInterval *ri = &rmap[last_rmap];
    if (pos >= ri->start && pos <= ri->end && strcmp(ri->chrom, chrom) == 0) return ri->red_id;
    for (int i = 0; i < rmap_n; i++) {
        if (pos >= rmap[i].start && pos <= rmap[i].end && strcmp(rmap[i].chrom, chrom) == 0) {
            last_rmap = i;
            return rmap[i].red_id;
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

/* Samaddar Joint Probability JP = 10^(-seqQual/10) * 10^(-mapQual/10) -> Phred bins {0..3} */
static inline uint8_t discretize_jp(int seq_q, int map_q) {
    int q = seq_q + map_q;
    if (q <= 10) return 0;
    if (q <= 20) return 1;
    if (q <= 30) return 2;
    return 3;
}

/* Parse BWA MD:Z: tag into mismatch array over aligned M/=/X positions */
static int parse_md(const char *md) {
    int n = 0;
    const char *p = md;
    while (*p) {
        if (isdigit((unsigned char)*p)) {
            int cnt = 0;
            while (isdigit((unsigned char)*p)) { cnt = cnt * 10 + (*p - '0'); p++; }
            while (cnt-- > 0 && n < MAX_READ_BP) md_mm[n++] = 0;
        } else if (*p == '^') {
            p++;
            while (*p && isalpha((unsigned char)*p)) p++; /* deletions handled via CIGAR D */
        } else if (isalpha((unsigned char)*p)) {
            if (n < MAX_READ_BP) md_mm[n++] = 1;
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

    uint32_t ref_pos = (uint32_t)strtoul(cols[3], NULL, 10);
    int mapq = atoi(cols[4]);
    const char *cigar = cols[5], *seq = cols[9], *qual = cols[10];
    if (cigar[0] == '*' || seq[0] == '*') return;

    int seq_len = (int)strlen(seq);
    int has_qual = (qual[0] != '*');
    int qual_len = has_qual ? (int)strlen(qual) : 0;

    int md_len = 0;
    if (ncol >= 12) {
        char *tags = cols[11];
        char *md_ptr = strstr(tags, "MD:Z:");
        if (md_ptr && (md_ptr == tags || md_ptr[-1] == '\t')) {
            md_ptr += 5;
            char *endp = md_ptr;
            while (*endp && *endp != '\t' && *endp != '\n' && *endp != '\r') endp++;
            char saved = *endp;
            *endp = '\0';
            md_len = parse_md(md_ptr);
            *endp = saved;
        }
    }

    int q_pos = 0, md_idx = 0;
    const char *cp = cigar;
    while (*cp) {
        if (!isdigit((unsigned char)*cp)) { cp++; continue; }
        int oplen = 0;
        while (isdigit((unsigned char)*cp)) { oplen = oplen * 10 + (*cp - '0'); cp++; }
        char op = *cp ? *cp++ : '\0';
        if (!op) break;

        if (op == 'M' || op == '=' || op == 'X') {
            for (int k = 0; k < oplen; k++) {
                uint8_t is_mm = (op == 'X') ? 1 : (op == '=') ? 0 : (md_idx < md_len ? md_mm[md_idx] : 0);
                md_idx++;
                /* Exact coordinate clipping [rstart, rend] prevents boundary double-counting */
                if (ref_pos >= rstart && ref_pos <= rend && q_pos < seq_len) {
                    int sq = (has_qual && q_pos < qual_len) ? ((int)(unsigned char)qual[q_pos] - 33) : 20;
                    if (sq < 0) sq = 0;
                    ht_add(ref_pos, nt_code(seq[q_pos]), is_mm ? 1 : 0, discretize_jp(sq, mapq), chrom, sample);
                }
                ref_pos++;
                q_pos++;
            }
        } else if (op == 'I') {
            for (int k = 0; k < oplen; k++) {
                if (ref_pos >= rstart && ref_pos <= rend && q_pos < seq_len) {
                    int sq = (has_qual && q_pos < qual_len) ? ((int)(unsigned char)qual[q_pos] - 33) : 20;
                    if (sq < 0) sq = 0;
                    ht_add(ref_pos, nt_code(seq[q_pos]), 3, discretize_jp(sq, mapq), chrom, sample);
                }
                q_pos++;
            }
        } else if (op == 'D') {
            uint8_t qb = discretize_jp(0, mapq);
            for (int k = 0; k < oplen; k++) {
                if (ref_pos >= rstart && ref_pos <= rend) ht_add(ref_pos, 5, 2, qb, chrom, sample);
                ref_pos++;
            }
        } else if (op == 'N') {
            ref_pos += (uint32_t)oplen;
        } else if (op == 'S') {
            q_pos += oplen;
        }
    }
}

int main(int argc, char **argv) {
    if (argc < 2) {
        fprintf(stderr, "Usage: %s <rmap.tsv>\n", argv[0]);
        return 1;
    }
    load_rmap(argv[1]);
    memset(ht, 0, sizeof(ht));

    char *line = NULL, *sline = NULL;
    size_t lcap = 0, scap = 0;
    ssize_t llen;
    while ((llen = getline(&line, &lcap, stdin)) != -1) {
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
            char chrom[48];
            uint32_t rs, re;
            if (sscanf(reg_tok, "%47[^:]:%u-%u", chrom, &rs, &re) == 3) {
                char cmd[1024];
                snprintf(cmd, sizeof(cmd), "samtools view -F 0x704 -q 20 '%s' '%s:%u-%u'", bam, chrom, rs, re);
                FILE *fp = popen(cmd, "r");
                if (!fp) return 2;
                ssize_t slen;
                while ((slen = getline(&sline, &scap, fp)) != -1) {
                    while (slen > 0 && (sline[slen - 1] == '\n' || sline[slen - 1] == '\r')) sline[--slen] = '\0';
                    if (slen > 0 && sline[0] != '@') process_sam_line(sline, chrom, rs, re, sample);
                }
                int rc = pclose(fp);
                if (rc != 0) return 3;
                flush_ht(chrom, sample);
            }
            reg_tok = strtok(NULL, ";");
        }
    }
    free(line);
    free(sline);
    free(rmap);
    return 0;
}
