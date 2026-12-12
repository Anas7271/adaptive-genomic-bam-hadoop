#!/bin/bash
set -euo pipefail

BAM_URL="${BAM_URL:-https://1000genomes.s3.amazonaws.com/phase3/data/NA12878/alignment/NA12878.mapped.ILLUMINA.bwa.CEU.low_coverage.20121211.bam}"
BAI_URL="${BAI_URL:-${BAM_URL}.bai}"
DATA_DIR="${DATA_DIR:-$HOME/genomic_data}"
HDFS_INPUT="${HDFS_INPUT:-/genomic_input}"

BAM_URL_CLEAN="${BAM_URL%%\?*}"
BAM_URL_CLEAN="${BAM_URL_CLEAN%%#*}"
BAI_URL_CLEAN="${BAI_URL%%\?*}"
BAI_URL_CLEAN="${BAI_URL_CLEAN%%#*}"
BAM_NAME="$(basename "$BAM_URL_CLEAN")"
BAI_NAME="$(basename "$BAI_URL_CLEAN")"
BAM_PATH="$DATA_DIR/$BAM_NAME"
BAI_PATH="$DATA_DIR/$BAI_NAME"

echo "=== Checking aria2c ==="
if ! command -v aria2c >/dev/null 2>&1; then
    sudo apt-get update -qq && sudo apt-get install -y aria2
fi

echo "=== Downloading BAM & index into $DATA_DIR ==="
mkdir -p "$DATA_DIR"

echo "Downloading BAM (.bam): $BAM_URL"
aria2c --auto-file-renaming=false -d "$DATA_DIR" -o "$BAM_NAME" -s 16 -x 16 -k 1M -c "$BAM_URL"

echo "Downloading index (.bai): $BAI_URL"
aria2c --auto-file-renaming=false -d "$DATA_DIR" -o "$BAI_NAME" -s 4 -x 4 -c "$BAI_URL"

echo "=== Uploading to HDFS ($HDFS_INPUT) ==="
hdfs dfs -mkdir -p "$HDFS_INPUT"
hdfs dfs -put -f "$BAM_PATH" "$BAI_PATH" "${HDFS_INPUT%/}/"

echo "=== SUCCESS! Files in HDFS: ==="
hdfs dfs -ls -h "$HDFS_INPUT"
