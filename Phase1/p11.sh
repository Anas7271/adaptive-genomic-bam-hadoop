#!/bin/bash
# ============================================================
#  p11.sh  —  Phase 1.1 : Adaptive BAM Sampling
#  Noise Filter : -F 0x400 (dup) -q 20 (mapq)
#  Sample Size  : 2% (Cochran 1977 validated)
#  Normalization: Min-Max per feature column
#  HDFS Output  : /genomic_output/phase1/   (-f = overwrite)
# ============================================================
set -e

# ── Paths ────────────────────────────────────────────────────
BAM=~/genomic_data/NA12878.mapped.ILLUMINA.bwa.CEU.low_coverage.20121211.bam
BAI=~/genomic_data/NA12878.mapped.ILLUMINA.bwa.CEU.low_coverage.20121211.bam.bai
HDFS_IN=/genomic_input
HDFS_OUT=/genomic_output/phase1
LOC=~/genomic_data/p1out

echo "============================================"
echo "   Phase 1.1 : Adaptive BAM Sampling"
echo "============================================"
date

# ── Step 1: Disk check ───────────────────────────────────────
echo ""
echo "[1/7] Disk check:"
df -h / | tail -1

# ── Step 2: Output dir ───────────────────────────────────────
echo "[2/7] Creating output dir: $LOC"
mkdir -p $LOC

# ── Step 3: Pull BAM from HDFS if missing locally ────────────
echo "[3/7] Checking local BAM..."
if [ ! -f "$BAM" ]; then
  echo "  Not found locally — pulling from HDFS..."
  hdfs dfs -get $HDFS_IN/NA12878.mapped.ILLUMINA.bwa.CEU.low_coverage.20121211.bam ~/genomic_data/
  hdfs dfs -get $HDFS_IN/NA12878.mapped.ILLUMINA.bwa.CEU.low_coverage.20121211.bam.bai ~/genomic_data/
  echo "  Pull done."
else
  echo "  BAM found locally: $BAM"
fi

# ── Step 4: idxstats — index-only probe (<1 sec, 0% BAM read) 
echo "[4/7] samtools idxstats (index probe)..."
samtools idxstats $BAM > $LOC/idx.txt
echo "  Done. First 5 chroms:"
head -5 $LOC/idx.txt

# ── Step 5: 2% sample with noise filtering ───────────────────
echo "[5/7] Sampling 2% reads  [-F 0x400 -q 20]..."
samtools view -F 0x400 -q 20 -s 42.02 -b $BAM -o $LOC/samp.bam
samtools index $LOC/samp.bam
echo "  Sample BAM: $LOC/samp.bam"

# ── Step 6: Feature extraction + Min-Max normalization ────────
echo "[6/7] Feature extraction + normalization..."
python3 - <<'PYEOF'
import subprocess, os, math

LOC = os.path.expanduser("~/genomic_data/p1out")
idx_f   = f"{LOC}/idx.txt"
samp    = f"{LOC}/samp.bam"
raw_out = f"{LOC}/base_profile.tsv"
norm_out= f"{LOC}/norm_profile.tsv"

rows = []
with open(idx_f) as f:
    for line in f:
        p = line.strip().split('\t')
        if len(p) < 4: continue
        chrom, length, mapped, unmapped = p
        length, mapped, unmapped = int(length), int(mapped), int(unmapped)
        if length == 0 or mapped == 0 or chrom == '*': continue

        length_kb      = length / 1000.0
        density        = mapped / length_kb           # reads / KB
        mapped_ratio   = mapped / (mapped + unmapped + 1)
        log_mapped     = math.log10(mapped + 1)
        log_len        = math.log10(length + 1)

        # Per-chrom depth from 2% sample
        try:
            res = subprocess.check_output(
                f"samtools coverage -r {chrom} {samp} 2>/dev/null",
                shell=True).decode()
            vals = res.strip().split('\n')
            if len(vals) >= 2:
                v = vals[1].split('\t')
                mean_depth = float(v[6]) if len(v) > 6 else 0.0
                breadth    = float(v[5]) if len(v) > 5 else 0.0
            else:
                mean_depth = breadth = 0.0
        except:
            mean_depth = breadth = 0.0

        rows.append(dict(chrom=chrom, length_bp=length,
                         mapped_reads=mapped,
                         density_per_kb=round(density,4),
                         mapped_ratio=round(mapped_ratio,4),
                         log_mapped=round(log_mapped,4),
                         log_len=round(log_len,4),
                         mean_depth=round(mean_depth,4),
                         breadth_pct=round(breadth,4)))

RAW_COLS = ['chrom','length_bp','mapped_reads','density_per_kb',
            'mapped_ratio','log_mapped','log_len','mean_depth','breadth_pct']

# Write raw profile
with open(raw_out,'w') as f:
    f.write('\t'.join(RAW_COLS)+'\n')
    for r in rows:
        f.write('\t'.join(str(r[c]) for c in RAW_COLS)+'\n')
print(f"  base_profile.tsv  : {len(rows)} chromosomes")

# Min-Max normalization
NUM = ['density_per_kb','mapped_ratio','log_mapped','log_len','mean_depth','breadth_pct']
minv = {c: min(r[c] for r in rows) for c in NUM}
maxv = {c: max(r[c] for r in rows) for c in NUM}

norm_rows = []
for r in rows:
    nr = {k: r[k] for k in ('chrom','length_bp','mapped_reads')}
    for c in NUM:
        rng = maxv[c] - minv[c]
        nr[f'n_{c}'] = round((r[c]-minv[c])/rng, 6) if rng>0 else 0.0
    norm_rows.append(nr)

NORM_COLS = ['chrom','length_bp','mapped_reads']+[f'n_{c}' for c in NUM]
with open(norm_out,'w') as f:
    f.write('\t'.join(NORM_COLS)+'\n')
    for r in norm_rows:
        f.write('\t'.join(str(r[c]) for c in NORM_COLS)+'\n')
print(f"  norm_profile.tsv  : Min-Max applied to {len(NUM)} features")

print("\n--- base_profile preview (top 6 rows) ---")
with open(raw_out) as f:
    for i,l in enumerate(f):
        if i>6: break
        print(l.rstrip())
PYEOF

# ── Step 7: Upload to HDFS (force overwrite -f) ──────────────
echo "[7/7] Uploading to HDFS (overwrite with -f)..."
hdfs dfs -mkdir -p $HDFS_OUT
hdfs dfs -put -f $LOC/base_profile.tsv $HDFS_OUT/base_profile.tsv
hdfs dfs -put -f $LOC/norm_profile.tsv $HDFS_OUT/norm_profile.tsv
hdfs dfs -put -f $LOC/samp.bam        $HDFS_OUT/samp.bam

echo ""
echo "============================================"
echo "   Phase 1.1 COMPLETE"
echo "============================================"
echo "HDFS files:"
hdfs dfs -ls -h $HDFS_OUT/
echo ""
echo "Local files:"
ls -lh $LOC/
date
