#!/bin/bash
set -e

echo "=== Killing old wget if running ==="
pkill -f wget 2>/dev/null || true

echo "=== Installing aria2 ==="
if ! command -v aria2c &> /dev/null; then
    sudo apt-get update -qq && sudo apt-get install -y aria2
fi

echo "=== Downloading 15GB BAM via AWS S3 (16 parallel streams) ==="
mkdir -p ~/genomic_data && cd ~/genomic_data

BAM_URL="https://1000genomes.s3.amazonaws.com/phase3/data/NA12878/alignment/NA12878.mapped.ILLUMINA.bwa.CEU.low_coverage.20121211.bam"

echo "Downloading index (.bai)..."
aria2c -s 4 -x 4 -c "${BAM_URL}.bai"

echo "Downloading full BAM (.bam)..."
aria2c -s 16 -x 16 -k 1M -c "${BAM_URL}"

echo "=== Uploading to HDFS ==="
hdfs dfs -mkdir -p /genomic_input
hdfs dfs -put -f *.bam *.bai /genomic_input/

echo "=== SUCCESS! Files in HDFS: ==="
hdfs dfs -ls -h /genomic_input/
