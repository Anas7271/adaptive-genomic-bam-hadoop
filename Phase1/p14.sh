#!/bin/bash
# ============================================================
#  p14.sh — Stage 1.4 Runner: Hardware Discovery & HLPT
#  Logic  : src/s4_hlpt_scheduler.py
# ============================================================
set -euo pipefail
PHASE1_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

HDFS_P1="${HDFS_P1:-/genomic_output/phase1}"
LOC="${LOC:-$HOME/genomic_data/p1out}"
HADOOP_HOME_DIR="${HADOOP_HOME:-$HOME/hadoop}"
WORKERS_FILE="$HADOOP_HOME_DIR/etc/hadoop/workers"

echo "=== Phase 1.4 : HLPT Scheduler ==="
date
mkdir -p "$LOC"

echo "[1/4] Pulling partition & balance files from HDFS..."
hdfs dfs -get -f "$HDFS_P1/partition.tsv" "$LOC/partition.tsv"
hdfs dfs -get -f "$HDFS_P1/balance.json"  "$LOC/balance.json"

trim_ws() {
  local s="${1//$'\r'/}"
  s="${s#"${s%%[![:space:]]*}"}"
  s="${s%"${s##*[![:space:]]}"}"
  printf '%s' "$s"
}

echo "[2/4] Discovering worker nodes & collecting hardware info via SSH..."
NODE_LIST=()
if [ -n "${NODES:-}" ]; then
  read -r -a NODE_LIST <<< "${NODES//,/ }"
elif [ -f "$WORKERS_FILE" ]; then
  while IFS= read -r line || [ -n "$line" ]; do
    line="${line%%#*}"
    line="$(trim_ws "$line")"
    if [ -n "$line" ]; then
      NODE_LIST+=("$line")
    fi
  done < "$WORKERS_FILE"
fi

if [ "${#NODE_LIST[@]}" -eq 0 ]; then
  echo "WARNING: No workers discovered from \$NODES or $WORKERS_FILE; using fallback workers (hadoop-slave1 hadoop-slave2)." >&2
  NODE_LIST=(hadoop-slave1 hadoop-slave2)
fi

SSH_OPTS=(-o BatchMode=yes -o ConnectTimeout=5)
NODE_INFO="$LOC/nodes.tsv"
printf 'node\tcores\tram_mb\tdisk_gb\tspeed_score\n' > "$NODE_INFO"

PROBE_CMD='c=$(nproc 2>/dev/null || true); r=$(LC_ALL=C free -m 2>/dev/null | awk '\''/Mem:/{print $2}'\''); d=$(LC_ALL=C df -PBG / 2>/dev/null | awk '\''NR==2{print int($2)}'\''); printf "%s\t%s\t%s\n" "$c" "$r" "$d"'

for host in "${NODE_LIST[@]}"; do
  used_fallback=0
  probe_out=$(ssh "${SSH_OPTS[@]}" "$host" "$PROBE_CMD" 2>/dev/null || true)
  probe_out="$(trim_ws "$probe_out")"
  raw_cores=""
  raw_ram=""
  raw_disk=""
  if [ -n "$probe_out" ]; then
    IFS=$'\t' read -r raw_cores raw_ram raw_disk <<< "$probe_out"
    raw_cores="$(trim_ws "${raw_cores:-}")"
    raw_ram="$(trim_ws "${raw_ram:-}")"
    raw_disk="$(trim_ws "${raw_disk:-}")"
  fi

  if [[ "$raw_cores" =~ ^[1-9][0-9]*$ ]]; then
    cores="$raw_cores"
  else
    cores=2
    used_fallback=1
  fi

  if [[ "$raw_ram" =~ ^[1-9][0-9]*$ ]]; then
    ram="$raw_ram"
  else
    ram=3913
    used_fallback=1
  fi

  if [[ "$raw_disk" =~ ^[0-9]+$ ]]; then
    disk="$raw_disk"
  else
    disk=146
    used_fallback=1
  fi

  if [ "$used_fallback" -eq 1 ]; then
    echo "WARNING: SSH probe incomplete for '$host'; using fallback specs (cores=$cores, ram_mb=$ram, disk_gb=$disk)." >&2
  fi

  score=$(python3 -c 'import sys; c = int(sys.argv[1]); r = int(sys.argv[2]); print(round(c * (r / 1024.0), 4))' "$cores" "$ram")
  printf '%s\t%s\t%s\t%s\t%s\n' "$host" "$cores" "$ram" "$disk" "$score" >> "$NODE_INFO"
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
