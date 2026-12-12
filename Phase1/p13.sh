#!/bin/bash
# ============================================================
#  p13.sh — Stage 1.3 Runner: Adaptive Chromosome Partitioner
#  Logic  : src/s3_partitioner.py
# ============================================================
set -e
PHASE1_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

HDFS_P1="/genomic_output/phase1"
LOC="$HOME/genomic_data/p1out"
N_MAPPERS="${1:-6}"

echo "=== Phase 1.3 : Adaptive Partitioner (Mappers=$N_MAPPERS) ==="
date
mkdir -p "$LOC"

echo "[1/3] Pulling cost_pred.tsv from HDFS..."
hdfs dfs -get -f "$HDFS_P1/cost_pred.tsv" "$LOC/cost_pred.tsv"

echo "[2/3] Running Greedy LPT Partitioner (src/s3_partitioner.py)..."
python3 "$PHASE1_DIR/src/s3_partitioner.py" "$LOC" "$N_MAPPERS"

echo "[3/3] Uploading partition plan & balance metrics to HDFS..."
hdfs dfs -put -f "$LOC/partition.tsv" "$HDFS_P1/partition.tsv"
hdfs dfs -put -f "$LOC/balance.json"  "$HDFS_P1/balance.json"
hdfs dfs -ls -h "$HDFS_P1/"
date
