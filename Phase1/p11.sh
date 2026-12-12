#!/bin/bash
# ============================================================
#  p11.sh — Stage 1.1 Runner: Adaptive BAM Sampling
#  Logic  : src/s1_sampler.py (feature extraction & Min-Max norm)
# ============================================================
set -e
PHASE1_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

BAM="$HOME/genomic_data/NA12878.mapped.ILLUMINA.bwa.CEU.low_coverage.20121211.bam"
BAI="${BAM}.bai"
HDFS_IN="/genomic_input"
HDFS_OUT="/genomic_output/phase1"
LOC="$HOME/genomic_data/p1out"

echo "=== Phase 1.1 : Adaptive BAM Sampling ==="
date
mkdir -p "$LOC"
df -h / | tail -1

if [ ! -f "$BAM" ]; then
  echo "Pulling BAM + BAI from HDFS..."
  hdfs dfs -get "$HDFS_IN/$(basename "$BAM")" "$BAM"
  hdfs dfs -get "$HDFS_IN/$(basename "$BAI")" "$BAI"
fi

echo "[1/4] Index probe (samtools idxstats)..."
samtools idxstats "$BAM" > "$LOC/idx.txt"

echo "[2/4] Sampling 2% reads [-F 0x400 -q 20 -s 42.02]..."
samtools view -F 0x400 -q 20 -s 42.02 -b "$BAM" -o "$LOC/samp.bam"
samtools index "$LOC/samp.bam"

echo "[3/4] Extracting & normalizing features (src/s1_sampler.py)..."
python3 "$PHASE1_DIR/src/s1_sampler.py" "$LOC"

echo "[4/4] Uploading Stage 1.1 outputs to HDFS..."
hdfs dfs -mkdir -p "$HDFS_OUT"
hdfs dfs -put -f "$LOC/base_profile.tsv" "$HDFS_OUT/base_profile.tsv"
hdfs dfs -put -f "$LOC/norm_profile.tsv" "$HDFS_OUT/norm_profile.tsv"
hdfs dfs -put -f "$LOC/samp.bam"         "$HDFS_OUT/samp.bam"
hdfs dfs -put -f "$LOC/samp.bam.bai"     "$HDFS_OUT/samp.bam.bai"
hdfs dfs -ls -h "$HDFS_OUT/"
date
