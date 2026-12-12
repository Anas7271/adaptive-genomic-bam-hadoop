#!/bin/bash
# ============================================================
#  p14.sh — Stage 1.4 Runner: Hardware Discovery & HLPT
#  Logic  : src/s4_hlpt_scheduler.py
# ============================================================
set -e
PHASE1_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

HDFS_P1="/genomic_output/phase1"
LOC="$HOME/genomic_data/p1out"

echo "=== Phase 1.4 : HLPT Scheduler ==="
date
mkdir -p "$LOC"

echo "[1/4] Pulling partition & balance files from HDFS..."
hdfs dfs -get -f "$HDFS_P1/partition.tsv"    "$LOC/partition.tsv"
hdfs dfs -get -f "$HDFS_P1/balance.json"     "$LOC/balance.json"
hdfs dfs -get -f "$HDFS_P1/base_profile.tsv" "$LOC/base_profile.tsv"

echo "[2/4] Collecting node hardware info via SSH..."
NODE_INFO="$LOC/nodes.tsv"
echo -e "node\tcores\tram_mb\tdisk_gb\tspeed_score" > "$NODE_INFO"
for host in hadoop-master hadoop-slave1 hadoop-slave2; do
  cores=$(ssh -o StrictHostKeyChecking=no -o ConnectTimeout=5 "$host" "nproc" 2>/dev/null || echo "2")
  ram=$(ssh -o StrictHostKeyChecking=no -o ConnectTimeout=5 "$host" "free -m | awk '/Mem:/{print \$2}'" 2>/dev/null || echo "3913")
  disk=$(ssh -o StrictHostKeyChecking=no -o ConnectTimeout=5 "$host" "df -BG / | tail -1 | awk '{print int(\$2)}'" 2>/dev/null || echo "146")
  score=$(python3 -c "print(round($cores * ($ram / 1000.0), 2))")
  echo -e "$host\t$cores\t$ram\t$disk\t$score" >> "$NODE_INFO"
done
cat "$NODE_INFO"

echo "[3/4] Running HLPT Scheduler (src/s4_hlpt_scheduler.py)..."
python3 "$PHASE1_DIR/src/s4_hlpt_scheduler.py" "$LOC"

echo "[4/4] Uploading schedule & results to HDFS..."
hdfs dfs -put -f "$LOC/schedule.tsv" "$HDFS_P1/schedule.tsv"
hdfs dfs -put -f "$LOC/results.json" "$HDFS_P1/results.json"
hdfs dfs -put -f "$LOC/nodes.tsv"    "$HDFS_P1/nodes.tsv"
hdfs dfs -ls -h "$HDFS_P1/"
date
