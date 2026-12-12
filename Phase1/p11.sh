#!/bin/bash
# ============================================================
#  p11.sh — Stage 1.1 Runner: Adaptive BAM Sampling
#  Logic  : src/s1_sampler.py (feature extraction & Min-Max norm)
# ============================================================
set -euo pipefail
PHASE1_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

BAM="${BAM:-$HOME/genomic_data/NA12878.mapped.ILLUMINA.bwa.CEU.low_coverage.20121211.bam}"
BAI="${BAI:-${BAM}.bai}"
HDFS_IN="${HDFS_IN:-/genomic_input}"
HDFS_OUT="${HDFS_OUT:-/genomic_output/phase1}"
LOC="${LOC:-$HOME/genomic_data/p1out}"
THREADS="${THREADS:-$(nproc 2>/dev/null || echo 2)}"

echo "=== Phase 1.1 : Adaptive BAM Sampling (Threads=$THREADS) ==="
date
mkdir -p "$LOC" "$(dirname "$BAM")" "$(dirname "$BAI")"
df -Ph / | tail -1

if ! command -v samtools >/dev/null 2>&1; then
  sudo apt-get update -qq && sudo apt-get install -y -qq samtools
fi

if [ ! -f "$BAM" ]; then
  echo "Pulling BAM from HDFS..."
  hdfs dfs -get "$HDFS_IN/$(basename "$BAM")" "$BAM"
fi
if [ ! -f "$BAI" ] || [ "$BAM" -nt "$BAI" ]; then
  echo "Pulling BAI from HDFS..."
  hdfs dfs -get -f "$HDFS_IN/$(basename "$BAI")" "$BAI"
fi

echo "[1/4] Index probe (samtools idxstats)..."
samtools idxstats "$BAM" > "$LOC/idx.txt"

echo "[2/4] Sampling 2% reads [-F 0x704 -q 20 -s 42.02 -@ $THREADS]..."
samtools view -@ "$THREADS" -F 0x704 -q 20 -s 42.02 -b "$BAM" -o "$LOC/samp.bam"
samtools index -@ "$THREADS" "$LOC/samp.bam"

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
