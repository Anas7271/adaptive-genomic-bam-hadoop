#!/bin/bash
# ============================================================
#  p15a.sh  —  Phase 1.5A : ADAPTIVE + HLPT BaseProfiler MR
#              (Samaddar Alg 1/2/3 + Contiguous Prefix-Sum + HLPT)
#  Input  : /genomic_input/*.bam (.bai)
#           /genomic_output/phase1/{samp.bam, cost_pred.tsv, nodes.tsv}
#  Output : /genomic_output/phase1/mr_adaptive/      (-rm -f overwrite)
#           /genomic_output/phase1/mr_meta/adap_timing.json
#           /genomic_output/phase1/mr_meta/mr_timings.json (auto-merged)
#  Usage  : bash ~/p15a.sh [bench | 22 | 20 | 21 | MT]
# ============================================================
set -e

MODE="${1:-bench}"
REAL_HOME="$HOME"
BAM="$REAL_HOME/genomic_data/NA12878.mapped.ILLUMINA.bwa.CEU.low_coverage.20121211.bam"
BAI="${BAM}.bai"
LOC="$REAL_HOME/genomic_data/p1out"
BIN="$LOC/bin"
META="$LOC/mr_meta"
HDFS_P1="/genomic_output/phase1"
HDFS_META="$HDFS_P1/mr_meta"
HDFS_OUT="$HDFS_P1/mr_adaptive"

N_MAPS=8
N_REDS=4
SAMPLE_ID="NA12878"

echo "============================================"
echo "   Phase 1.5A : ADAPTIVE + HLPT BaseProfiler"
echo "   Mode: $MODE | Mappers=$N_MAPS | Reducers=$N_REDS"
echo "============================================"
date

mkdir -p "$LOC" "$BIN" "$META"

# ── Step 1: Verify tools, HDFS inputs & slave BAM sync ───────
echo ""
echo "[1/5] Checking tools & BAM sync across cluster..."
STREAMING_JAR=$(ls "$REAL_HOME"/hadoop/share/hadoop/tools/lib/hadoop-streaming-*.jar 2>/dev/null | head -1)
if [ -z "$STREAMING_JAR" ]; then
  echo "ERROR: hadoop-streaming jar not found in $REAL_HOME/hadoop/share/hadoop/tools/lib/"
  exit 1
fi

if [ ! -f "$BAM" ] || [ ! -f "$BAI" ]; then
  hdfs dfs -get -f "/genomic_input/$(basename "$BAM")" "$BAM"
  hdfs dfs -get -f "/genomic_input/$(basename "$BAI")" "$BAI"
fi
MASTER_BAM_SZ=$(stat -c%s "$BAM")
MASTER_BAI_SZ=$(stat -c%s "$BAI")

hdfs dfs -get -f "$HDFS_P1/samp.bam" "$LOC/samp.bam" 2>/dev/null || true
hdfs dfs -get -f "$HDFS_P1/nodes.tsv" "$LOC/nodes.tsv" 2>/dev/null || true
[ -f "$LOC/samp.bam" ] && [ ! -f "$LOC/samp.bam.bai" ] && samtools index "$LOC/samp.bam"

command -v samtools >/dev/null 2>&1 && command -v gcc >/dev/null 2>&1 || \
  (sudo apt-get update -qq && sudo apt-get install -y -qq samtools gcc)
command -v javac >/dev/null 2>&1 || \
  (sudo apt-get update -qq && sudo apt-get install -y -qq openjdk-11-jdk)

for host in hadoop-slave1 hadoop-slave2; do
  ssh -o StrictHostKeyChecking=no "$host" \
    "command -v samtools >/dev/null 2>&1 || (sudo apt-get update -qq && sudo apt-get install -y -qq samtools)"
  ssh -o StrictHostKeyChecking=no "$host" "mkdir -p '$REAL_HOME/genomic_data'"
  SLV_BAM_SZ=$(ssh -o StrictHostKeyChecking=no "$host" "stat -c%s '$BAM' 2>/dev/null || echo 0")
  if [ "$SLV_BAM_SZ" != "$MASTER_BAM_SZ" ]; then
    echo "  Syncing BAM+BAI to $host..."
    scp -o StrictHostKeyChecking=no "$BAI" "$host:$BAI"
    scp -o StrictHostKeyChecking=no "$BAM" "$host:$BAM"
  else
    echo "  $host BAM synced."
    SLV_BAI_SZ=$(ssh -o StrictHostKeyChecking=no "$host" "stat -c%s '$BAI' 2>/dev/null || echo 0")
    [ "$SLV_BAI_SZ" != "$MASTER_BAI_SZ" ] && scp -o StrictHostKeyChecking=no "$BAI" "$host:$BAI"
  fi
done

# ── Step 2: Build Samaddar Alg 1/2/3 MapReduce Binaries ──────
echo ""
echo "[2/5] Preparing Samaddar Alg 1/2/3 binaries..."

cat << 'EOF' > "$BIN/BucketPartitioner.java"
package samaddar;
import org.apache.hadoop.io.Text;
import org.apache.hadoop.mapred.JobConf;
import org.apache.hadoop.mapred.Partitioner;
public class BucketPartitioner implements Partitioner<Text, Text> {
    @Override public void configure(JobConf job) {}
    @Override public int getPartition(Text key, Text value, int numReduceTasks) {
        if (numReduceTasks <= 0) return 0;
        String k = key.toString();
        int tab = k.indexOf('\t');
        String bStr = (tab > 0) ? k.substring(0, tab) : k;
        try { return Math.floorMod(Integer.parseInt(bStr.trim()), numReduceTasks); }
        catch (NumberFormatException e) { return Math.floorMod(k.hashCode(), numReduceTasks); }
    }
}
EOF
rm -rf "$BIN/jbuild" && mkdir -p "$BIN/jbuild"
javac -cp "$("$REAL_HOME"/hadoop/bin/hadoop classpath)" -d "$BIN/jbuild" "$BIN/BucketPartitioner.java"
jar cf "$BIN/p1_part.jar" -C "$BIN/jbuild" .

cat << 'EOF' > "$BIN/p1_map.c"
#define _POSIX_C_SOURCE 200809L
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <ctype.h>

#define HT_SIZE (1u << 19)
#define HT_MASK (HT_SIZE - 1u)
#define FLUSH_LIMIT 350000u
#define MAX_READ_BP 16384

typedef struct { char chrom[48]; uint32_t start, end; int red_id; } RedInterval;
typedef struct { uint32_t pos; uint8_t nt, cig, qbin, used; uint32_t cnt; } Slot;

static const char NT_CH[6]  = {'A','T','C','G','N','-'};
static const char CIG_CH[4] = {'M','X','D','I'};
static RedInterval *rmap = NULL;
static int rmap_n = 0, last_rmap = 0;
static Slot ht[HT_SIZE];
static uint32_t ht_used = 0;
static uint8_t md_mm[MAX_READ_BP];

static void load_rmap(const char *path) {
    FILE *f = fopen(path, "r");
    if (!f) { fprintf(stderr, "Cannot open %s\n", path); exit(1); }
    int cap = 128;
    rmap = (RedInterval *)malloc(cap * sizeof(RedInterval));
    char line[512];
    while (fgets(line, sizeof(line), f)) {
        if (line[0] == '#' || strncmp(line, "chrom\t", 6) == 0) continue;
        char c[48]; uint32_t s, e; int rid;
        if (sscanf(line, "%47s\t%u\t%u\t%d", c, &s, &e, &rid) == 4) {
            if (rmap_n >= cap) { cap *= 2; rmap = (RedInterval *)realloc(rmap, cap * sizeof(RedInterval)); }
            strcpy(rmap[rmap_n].chrom, c); rmap[rmap_n].start = s; rmap[rmap_n].end = e; rmap[rmap_n].red_id = rid; rmap_n++;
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
            last_rmap = i; return rmap[i].red_id;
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
                   rid, chrom, ht[i].pos, sample, NT_CH[ht[i].nt], CIG_CH[ht[i].cig], (unsigned)ht[i].qbin, ht[i].cnt);
            ht[i].used = 0;
        }
    }
    ht_used = 0;
}

static inline void ht_add(uint32_t pos, uint8_t nt, uint8_t cig, uint8_t qbin, const char *chrom, const char *sample) {
    if (ht_used >= FLUSH_LIMIT) flush_ht(chrom, sample);
    uint64_t key = ((uint64_t)pos << 8) | ((uint64_t)nt << 4) | ((uint64_t)cig << 2) | qbin;
    uint32_t idx = (uint32_t)((key * 2654435761ULL) & HT_MASK);
    while (ht[idx].used) {
        if (ht[idx].pos == pos && ht[idx].nt == nt && ht[idx].cig == cig && ht[idx].qbin == qbin) { ht[idx].cnt++; return; }
        idx = (idx + 1u) & HT_MASK;
    }
    ht[idx].pos = pos; ht[idx].nt = nt; ht[idx].cig = cig; ht[idx].qbin = qbin; ht[idx].cnt = 1; ht[idx].used = 1; ht_used++;
}

static inline uint8_t nt_code(char c) {
    switch (c) { case 'A': case 'a': return 0; case 'T': case 't': return 1; case 'C': case 'c': return 2; case 'G': case 'g': return 3; default: return 4; }
}

static inline uint8_t discretize_jp(int sq, int mq) {
    int q = sq + mq; return (q <= 10) ? 0 : (q <= 20) ? 1 : (q <= 30) ? 2 : 3;
}

static int parse_md(const char *md) {
    int n = 0; const char *p = md;
    while (*p) {
        if (isdigit((unsigned char)*p)) { int cnt = 0; while (isdigit((unsigned char)*p)) { cnt = cnt * 10 + (*p - '0'); p++; } while (cnt-- > 0 && n < MAX_READ_BP) md_mm[n++] = 0; }
        else if (*p == '^') { p++; while (*p && isalpha((unsigned char)*p)) p++; }
        else if (isalpha((unsigned char)*p)) { if (n < MAX_READ_BP) md_mm[n++] = 1; p++; }
        else p++;
    }
    return n;
}

static void process_sam_line(char *sline, const char *chrom, uint32_t rstart, uint32_t rend, const char *sample) {
    char *cols[12]; int ncol = 0; char *p = sline; cols[ncol++] = p;
    while (*p && ncol < 12) { if (*p == '\t') { *p = '\0'; cols[ncol++] = p + 1; } p++; }
    if (ncol < 11) return;
    uint32_t ref_pos = (uint32_t)strtoul(cols[3], NULL, 10);
    int mapq = atoi(cols[4]);
    const char *cigar = cols[5], *seq = cols[9], *qual = cols[10];
    if (cigar[0] == '*' || seq[0] == '*') return;
    int seq_len = (int)strlen(seq), has_qual = (qual[0] != '*'), qual_len = has_qual ? (int)strlen(qual) : 0;
    int md_len = 0;
    if (ncol >= 12) {
        char *tags = cols[11], *md_ptr = strstr(tags, "MD:Z:");
        if (md_ptr && (md_ptr == tags || md_ptr[-1] == '\t')) {
            md_ptr += 5; char *endp = md_ptr;
            while (*endp && *endp != '\t' && *endp != '\n' && *endp != '\r') endp++;
            char saved = *endp; *endp = '\0'; md_len = parse_md(md_ptr); *endp = saved;
        }
    }
    int q_pos = 0, md_idx = 0; const char *cp = cigar;
    while (*cp) {
        if (!isdigit((unsigned char)*cp)) { cp++; continue; }
        int oplen = 0; while (isdigit((unsigned char)*cp)) { oplen = oplen * 10 + (*cp - '0'); cp++; }
        char op = *cp ? *cp++ : '\0'; if (!op) break;
        if (op == 'M' || op == '=' || op == 'X') {
            for (int k = 0; k < oplen; k++) {
                uint8_t is_mm = (op == 'X') ? 1 : (op == '=') ? 0 : (md_idx < md_len ? md_mm[md_idx] : 0);
                md_idx++;
                if (ref_pos >= rstart && ref_pos <= rend && q_pos < seq_len) {
                    int sq = (has_qual && q_pos < qual_len) ? ((int)(unsigned char)qual[q_pos] - 33) : 20;
                    if (sq < 0) sq = 0;
                    ht_add(ref_pos, nt_code(seq[q_pos]), is_mm ? 1 : 0, discretize_jp(sq, mapq), chrom, sample);
                }
                ref_pos++; q_pos++;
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
        } else if (op == 'N') ref_pos += (uint32_t)oplen;
        else if (op == 'S') q_pos += oplen;
    }
}

int main(int argc, char **argv) {
    if (argc < 2) return 1;
    load_rmap(argv[1]); memset(ht, 0, sizeof(ht));
    char *line = NULL, *sline = NULL; size_t lcap = 0, scap = 0; ssize_t llen;
    while ((llen = getline(&line, &lcap, stdin)) != -1) {
        while (llen > 0 && (line[llen-1] == '\n' || line[llen-1] == '\r')) line[--llen] = '\0';
        if (llen == 0) continue;
        char *p = line;
        if (strncmp(p, "S_", 2) != 0) { char *t = strchr(p, '\t'); if (!t) continue; p = t + 1; }
        char *f_split = p, *t1 = strchr(f_split, '\t'); if (!t1) continue; *t1 = '\0';
        char *f_mb = t1 + 1, *t2 = strchr(f_mb, '\t'); if (!t2) continue; *t2 = '\0';
        char *sample = t2 + 1, *t3 = strchr(sample, '\t'); if (!t3) continue; *t3 = '\0';
        char *bam = t3 + 1, *t4 = strchr(bam, '\t'); if (!t4) continue; *t4 = '\0';
        char *regions = t4 + 1, *reg_tok = strtok(regions, ";");
        while (reg_tok) {
            char chrom[48]; uint32_t rs, re;
            if (sscanf(reg_tok, "%47[^:]:%u-%u", chrom, &rs, &re) == 3) {
                char cmd[1024];
                snprintf(cmd, sizeof(cmd), "samtools view -F 0x704 -q 20 '%s' '%s:%u-%u'", bam, chrom, rs, re);
                FILE *fp = popen(cmd, "r"); if (!fp) return 2;
                ssize_t slen;
                while ((slen = getline(&sline, &scap, fp)) != -1) {
                    while (slen > 0 && (sline[slen-1] == '\n' || sline[slen-1] == '\r')) sline[--slen] = '\0';
                    if (slen > 0 && sline[0] != '@') process_sam_line(sline, chrom, rs, re, sample);
                }
                int rc = pclose(fp); if (rc != 0) return 3;
                flush_ht(chrom, sample);
            }
            reg_tok = strtok(NULL, ";");
        }
    }
    free(line); free(sline); free(rmap);
    return 0;
}
EOF
gcc -O3 "$BIN/p1_map.c" -o "$BIN/p1_map" 2>/dev/null && chmod +x "$BIN/p1_map" || : > "$BIN/p1_map"

cat << 'EOF' > "$BIN/p1_map.py"
#!/usr/bin/env python3
import sys, re, subprocess
from collections import defaultdict
CIGAR_RE = re.compile(r'(\d+)([MIDNSHP=X])')
MD_RE = re.compile(r'(\d+)|(\^[A-Za-z]+)|([A-Za-z])')
def load_rmap(p):
    return [(c,int(s),int(e),int(r)) for l in open(p) if l.strip() and not l.startswith(('#','chrom\t')) for c,s,e,r in [l.strip().split('\t')]]
def find_red(rm, ch, pos, ca):
    i = ca[0]
    if 0 <= i < len(rm) and rm[i][1] <= pos <= rm[i][2] and rm[i][0] == ch: return rm[i][3]
    for idx,(c,s,e,r) in enumerate(rm):
        if s <= pos <= e and c == ch: ca[0] = idx; return r
    return 0
def parse_md(md):
    mm = []
    for num,_,b in MD_RE.findall(md):
        if num: mm.extend([0]*int(num))
        elif b: mm.append(1)
    return mm
def qbin(sq, mq):
    q = sq + mq; return 0 if q <= 10 else (1 if q <= 20 else (2 if q <= 30 else 3))
def main():
    rm, ca = load_rmap(sys.argv[1]), [0]
    for raw in sys.stdin:
        line = raw.rstrip('\r\n')
        if not line: continue
        if not line.startswith('S_') and '\t' in line: line = line.split('\t',1)[1]
        parts = line.split('\t')
        if len(parts) < 5: continue
        _,_,sample,bam,regs = parts[:5]
        for reg in regs.split(';'):
            ch, se = reg.split(':'); rs, re_e = map(int, se.split('-'))
            proc = subprocess.Popen(['samtools','view','-F','0x704','-q','20',bam,f'{ch}:{rs}-{re_e}'], stdout=subprocess.PIPE, text=True)
            comb = defaultdict(int)
            for sl in proc.stdout:
                if sl[0] == '@': continue
                cols = sl.rstrip('\n').split('\t')
                if len(cols)<11 or cols[5]=='*' or cols[9]=='*': continue
                rp, mq, cig, seq, qual = int(cols[3]), int(cols[4]), cols[5], cols[9].upper(), cols[10]
                hq = (qual != '*'); md_mm = []
                for t in cols[11:]:
                    if t.startswith('MD:Z:'): md_mm = parse_md(t[5:]); break
                qp = mi = 0
                for ns, op in CIGAR_RE.findall(cig):
                    ol = int(ns)
                    if op in ('M','=','X'):
                        for _ in range(ol):
                            mm = (op=='X') or (op=='M' and mi<len(md_mm) and md_mm[mi]==1); mi+=1
                            if rs <= rp <= re_e:
                                sq = max(0, ord(qual[qp])-33) if hq else 20
                                comb[(rp, seq[qp] if seq[qp] in 'ATCG' else 'N', 'X' if mm else 'M', qbin(sq,mq))] += 1
                            rp+=1; qp+=1
                    elif op == 'I':
                        for _ in range(ol):
                            if rs <= rp <= re_e:
                                sq = max(0, ord(qual[qp])-33) if hq else 20
                                comb[(rp, seq[qp] if seq[qp] in 'ATCG' else 'N', 'I', qbin(sq,mq))] += 1
                            qp+=1
                    elif op == 'D':
                        qb = qbin(0,mq)
                        for _ in range(ol):
                            if rs <= rp <= re_e: comb[(rp,'-','D',qb)] += 1
                            rp+=1
                    elif op == 'N': rp += ol
                    elif op == 'S': qp += ol
                if len(comb)>=300000:
                    for (pos,nt,cg,qb),cnt in comb.items(): sys.stdout.write(f"{find_red(rm,ch,pos,ca)}\t{ch}\t{pos:010d}\t{sample}\t{nt}\t{cg}\t{qb}\t{cnt}\n")
                    comb.clear()
            if proc.wait() != 0: sys.exit(1)
            for (pos,nt,cg,qb),cnt in comb.items(): sys.stdout.write(f"{find_red(rm,ch,pos,ca)}\t{ch}\t{pos:010d}\t{sample}\t{nt}\t{cg}\t{qb}\t{cnt}\n")
if __name__=='__main__': main()
EOF

cat << 'EOF' > "$BIN/p1_map_run.sh"
#!/bin/bash
if [ -s ./p1_map ]; then chmod +x ./p1_map && exec ./p1_map rmap.tsv; else exec python3 ./p1_map.py rmap.tsv; fi
EOF

cat << 'EOF' > "$BIN/p1_red.py"
#!/usr/bin/env python3
import sys
def emit(k, s):
    c, p, sid = k
    al = s[5]+s[6]+s[7]; at = s[1]+s[2]+s[3]+s[4]
    gc = round(((s[3]+s[4])/at*100.0), 2) if at > 0 else 0.0
    sys.stdout.write(f"{c}\t{p}\t{sid}\t{s[0]}\t{s[1]}\t{s[2]}\t{s[3]}\t{s[4]}\t{s[5]}\t{s[6]}\t{s[7]}\t{s[8]}\t{s[9]}\t{s[10]}\t{s[11]}\t{s[12]}\t{al}\t{gc}\n")
def main():
    ck, s = None, [0]*13
    nm = {'A':1,'T':2,'C':3,'G':4}; cm = {'M':5,'X':6,'D':7,'I':8}
    for line in sys.stdin:
        p = line.rstrip('\n').split('\t')
        if len(p) < 8: continue
        key = (p[1], int(p[2]), p[3])
        if ck is not None and key != ck: emit(ck, s); s = [0]*13
        ck = key; cnt = int(p[7]); s[0] += cnt
        ni = nm.get(p[4]); ci = cm.get(p[5]); qb = int(p[6])
        if ni: s[ni] += cnt
        if ci: s[ci] += cnt
        if 0 <= qb <= 3: s[9+qb] += cnt
    if ck is not None: emit(ck, s)
if __name__=='__main__': main()
EOF
chmod +x "$BIN/p1_map_run.sh" "$BIN/p1_map.py" "$BIN/p1_red.py"

# ── Step 3: Contiguous Prefix-Sum Adaptive + HLPT Splits ──────
echo ""
echo "[3/5] Generating CONTIGUOUS Adaptive + HLPT Splits (0 fragmentation)..."
python3 - <<PYEOF
import os, subprocess

LOC, META, BAM, SAMP, SAMPLE, MODE = "$LOC", "$META", "$BAM", "$LOC/samp.bam", "$SAMPLE_ID", "$MODE"
N_MAPS, N_REDS = $N_MAPS, $N_REDS

chrom_len = {}
idx_file = f"{LOC}/idx.txt"
if not os.path.exists(idx_file):
    open(idx_file, "w").write(subprocess.check_output(f"samtools idxstats {BAM}", shell=True, text=True))
for l in open(idx_file):
    p = l.strip().split('\t')
    if len(p) >= 2 and p[0] != '*': chrom_len[p[0]] = int(p[1])

if MODE == "bench":
    targets = [("1",2000000,3500000), ("1",121000000,124000000), ("20",1000000,3500000), ("22",16000000,18500000), ("MT",1,chrom_len.get("MT",16569))]
elif MODE in chrom_len:
    targets = [(MODE, 1, chrom_len[MODE])]
else:
    raise SystemExit(f"Unknown mode: {MODE}")

open(f"{META}/targets.bed","w").writelines(f"{c}\t{s-1}\t{e}\n" for c,s,e in targets)
open(f"{META}/targets.tsv","w").writelines(f"{c}\t{s}\t{e}\n" for c,s,e in targets)

# Fine probe bins in exact target order (2kb on MT, 100kb on autosomes)
probe_bins = []
for c, s, e in targets:
    step = 2000 if c == "MT" else (100000 if MODE == "bench" else max(100000, (e-s+1)//200))
    pos = s
    while pos <= e:
        pe = min(e, pos + step - 1)
        probe_bins.append((c, pos, pe))
        pos = pe + 1

bed_f = f"{META}/probe.bed"
open(bed_f, "w").writelines(f"{c}\t{s-1}\t{e}\n" for c,s,e in probe_bins)
probe_bam = SAMP if os.path.exists(SAMP) else BAM
cov_out = subprocess.check_output(f"samtools bedcov {bed_f} {probe_bam}", shell=True, text=True)

wbins = []
for line in cov_out.strip().splitlines():
    p = line.split('\t')
    wbins.append((p[0], int(p[1])+1, int(p[2]), int(float(p[3])) + 500))

def contiguous_prefix_pack(bins, k_parts, speeds=None):
    if speeds is None: speeds = [1.0]*k_parts
    buckets = [[] for _ in range(k_parts)]
    loads = [0]*k_parts
    idx, n = 0, len(bins)
    for b in range(k_parts):
        if b == k_parts - 1:
            while idx < n:
                buckets[b].append(bins[idx][:3]); loads[b] += bins[idx][3]; idx += 1
            break
        rem_w = sum(x[3] for x in bins[idx:])
        rem_sp = sum(speeds[b:])
        target_w = rem_w * (speeds[b] / rem_sp)
        rem_buckets = k_parts - 1 - b
        cur = 0
        while idx < n - rem_buckets:
            w = bins[idx][3]
            if cur == 0 or abs(cur + w - target_w) <= abs(cur - target_w):
                buckets[b].append(bins[idx][:3]); cur += w; idx += 1
            else:
                break
        loads[b] = cur
    # Merge adjacent intervals within each bucket -> minimal samtools calls!
    merged = []
    for bk in buckets:
        out = []
        for c, s, e in bk:
            if out and out[-1][0] == c and out[-1][2] + 1 == s: out[-1] = (c, out[-1][1], e)
            else: out.append((c, s, e))
        merged.append(out)
    return merged, loads

worker_speeds = [1.0] * N_REDS
if os.path.exists(f"{LOC}/nodes.tsv"):
    scores = [float(l.strip().split('\t')[4]) for i,l in enumerate(open(f"{LOC}/nodes.tsv")) if i>0 and len(l.strip().split('\t'))>=5 and "slave" in l.split('\t')[0]]
    if scores:
        ms = sum(scores)/len(scores); ns = [s/ms for s in scores]
        worker_speeds = [ns[i%len(ns)] for i in range(N_REDS)]

adap_maps, map_est = contiguous_prefix_pack(wbins, N_MAPS)
adap_reds, red_est = contiguous_prefix_pack(wbins, N_REDS, worker_speeds)

with open(f"{META}/splits_adaptive.tsv","w") as f:
    for i, regs in enumerate(adap_maps):
        if regs: f.write(f"S_{i:02d}\t{i}\t{SAMPLE}\t{BAM}\t" + ";".join(f"{c}:{s}-{e}" for c,s,e in regs) + "\n")
with open(f"{META}/rmap_adaptive.tsv","w") as f:
    f.write("chrom\tstart\tend\tred_id\n")
    for rid, regs in enumerate(adap_reds):
        for c,s,e in regs: f.write(f"{c}\t{s}\t{e}\t{rid}\n")

print(f"  Contiguous Mapper regions/map : {[len(x) for x in adap_maps]} (total={sum(len(x) for x in adap_maps)} spawns)")
print(f"  Adaptive Est Reducer Loads    : {red_est}")
PYEOF

hdfs dfs -mkdir -p "$HDFS_META"
hdfs dfs -put -f "$META/splits_adaptive.tsv" "$HDFS_META/splits_adaptive.tsv"
hdfs dfs -put -f "$META/rmap_adaptive.tsv" "$HDFS_META/rmap_adaptive.tsv"
hdfs dfs -put -f "$META/targets.tsv" "$HDFS_META/targets.tsv"
hdfs dfs -put -f "$META/targets.bed" "$HDFS_META/targets.bed"

# ── Step 4: Run Hadoop MapReduce (ADAPTIVE) ──────────────────
echo ""
echo "[4/5] Running Hadoop MR Job: ADAPTIVE + HLPT..."
hdfs dfs -rm -r -f "$HDFS_OUT" >/dev/null 2>&1 || true

T0=$(date +%s.%N)
"$REAL_HOME"/hadoop/bin/hadoop jar "$STREAMING_JAR" \
  -files "$BIN/p1_map_run.sh,$BIN/p1_map,$BIN/p1_map.py,$BIN/p1_red.py,$META/rmap_adaptive.tsv#rmap.tsv" \
  -libjars "$BIN/p1_part.jar" \
  -D "mapreduce.job.name=Samaddar_Phase1_Adaptive" \
  -D "mapreduce.job.reduces=$N_REDS" \
  -D "mapreduce.input.lineinputformat.linespermap=1" \
  -D "stream.num.map.output.key.fields=4" \
  -input "$HDFS_META/splits_adaptive.tsv" \
  -output "$HDFS_OUT" \
  -inputformat org.apache.hadoop.mapred.lib.NLineInputFormat \
  -partitioner samaddar.BucketPartitioner \
  -mapper "bash p1_map_run.sh" \
  -reducer "python3 p1_red.py" 2>&1 | tee "$META/mr_adaptive.log"
T1=$(date +%s.%N)
ADAP_TIME=$(python3 -c "print(round($T1 - $T0, 3))")

# ── Step 5: Save adaptive timing & auto-merge comparison ─────
echo ""
echo "[5/5] Saving Adaptive metrics & merging comparison..."
hdfs dfs -ls "$HDFS_OUT"/part-* > "$META/parts_adaptive.txt"
hdfs dfs -get -f "$HDFS_META/stat_timing.json" "$META/stat_timing.json" 2>/dev/null || true

python3 - <<PYEOF
import re, json, os, statistics
META, AD_WALL, MODE = "$META", float("$ADAP_TIME"), "$MODE"
txt = open(f"{META}/mr_adaptive.log").read()
def gm(pat): m = re.search(pat, txt); return int(m.group(1)) if m else 0
sizes = [int(l.split()[4]) for l in open(f"{META}/parts_adaptive.txt") if len(l.split())>=8 and 'part-' in l.split()[-1]]
ms = statistics.mean(sizes) if sizes else 1
sf = round(max(sizes)/ms, 4) if ms>0 else 1.0
cov = round((statistics.stdev(sizes) if len(sizes)>1 else 0)/ms*100, 2) if ms>0 else 0.0
adap_rec = {
    "wall_clock_sec": AD_WALL,
    "counters": {
        "app_id": getattr(re.search(r'(application_\d+_\d+)', txt), 'group', lambda x:'')(1) if re.search(r'(application_\d+_\d+)', txt) else "",
        "launched_maps": gm(r'Launched map tasks=(\d+)'),
        "launched_reduces": gm(r'Launched reduce tasks=(\d+)'),
        "map_time_ms": gm(r'Total time spent by all maps in occupied slots \(ms\)=(\d+)'),
        "reduce_time_ms": gm(r'Total time spent by all reduces in occupied slots \(ms\)=(\d+)'),
        "map_out_records": gm(r'Map output records=(\d+)'),
        "reduce_out_records": gm(r'Reduce output records=(\d+)'),
        "shuffled_bytes": gm(r'Reduce shuffle bytes=(\d+)')
    },
    "reducer_part_bytes": sizes,
    "reducer_straggler_factor": sf,
    "reducer_cv_pct": cov
}
json.dump(adap_rec, open(f"{META}/adap_timing.json","w"), indent=2)
print(f"\n[ADAPTIVE DONE] Wall-Clock={AD_WALL}s | Maps={adap_rec['counters']['map_time_ms']:,}ms | Reduces={adap_rec['counters']['reduce_time_ms']:,}ms | CV={cov}% | SF={sf}")

if os.path.exists(f"{META}/stat_timing.json"):
    st = json.load(open(f"{META}/stat_timing.json"))
    sp = round(st["wall_clock_sec"] / AD_WALL, 4) if AD_WALL > 0 else 1.0
    summary = {"mode": MODE, "static_samaddar": st, "adaptive_proposed": adap_rec, "speedup": sp,
               "reducer_sf_reduction_pct": round((st["reducer_straggler_factor"]-sf)/st["reducer_straggler_factor"]*100, 2) if st["reducer_straggler_factor"]>0 else 0}
    json.dump(summary, open(f"{META}/mr_timings.json","w"), indent=2)
    print(f"=== A/B COMPARISON READY === Static={st['wall_clock_sec']}s vs Adaptive={AD_WALL}s -> Speedup={sp}x")
PYEOF

hdfs dfs -put -f "$META/adap_timing.json" "$HDFS_META/adap_timing.json"
hdfs dfs -put -f "$META/parts_adaptive.txt" "$HDFS_META/parts_adaptive.txt"
[ -f "$META/mr_timings.json" ] && hdfs dfs -put -f "$META/mr_timings.json" "$HDFS_META/mr_timings.json"

echo ""
echo "Phase 1.5A (ADAPTIVE) COMPLETE!"
date
