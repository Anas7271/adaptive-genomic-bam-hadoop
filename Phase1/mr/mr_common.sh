#!/bin/bash
# mr_common.sh — Shared Stage 1.5 cluster prep, MR build, and Hadoop Streaming runner.
# Sourced by Phase1/p15s.sh (Static) and Phase1/p15a.sh (Adaptive + HLPT).

MR_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REAL_HOME="${REAL_HOME:-$HOME}"
HADOOP_HOME_DIR="${HADOOP_HOME:-$REAL_HOME/hadoop}"
HDFS_IN="${HDFS_IN:-/genomic_input}"
BAM="${BAM:-$REAL_HOME/genomic_data/NA12878.mapped.ILLUMINA.bwa.CEU.low_coverage.20121211.bam}"
BAI="${BAI:-${BAM}.bai}"
LOC="${LOC:-$REAL_HOME/genomic_data/p1out}"
META="${META:-$LOC/mr_meta}"
HDFS_P1="${HDFS_P1:-/genomic_output/phase1}"
HDFS_META="${HDFS_META:-$HDFS_P1/mr_meta}"
SLAVES="${SLAVES:-}"
N_MAPS="${N_MAPS:-8}"
N_REDS="${N_REDS:-4}"
SAMPLE_ID="${SAMPLE_ID:-NA12878}"
HLPT_PINNED="${HLPT_PINNED:-0}"

_trim_ws() {
  local s="${1//$'\r'/}"
  s="${s#"${s%%[![:space:]]*}"}"
  s="${s%"${s##*[![:space:]]}"}"
  printf '%s' "$s"
}

check_tools_and_sync_slaves() {
  echo ""
  echo "[1/5] Checking tools & BAM sync across cluster..."
  local -a streaming_jars=("$HADOOP_HOME_DIR"/share/hadoop/tools/lib/hadoop-streaming-*.jar)
  local jar_cand
  STREAMING_JAR=""
  for jar_cand in "${streaming_jars[@]}"; do
    [ -e "$jar_cand" ] || continue
    case "$jar_cand" in
      *-sources.jar|*-tests.jar|*-javadoc.jar) continue ;;
    esac
    STREAMING_JAR="$jar_cand"
    break
  done
  if [ -z "$STREAMING_JAR" ]; then
    echo "ERROR: hadoop-streaming jar not found in $HADOOP_HOME_DIR/share/hadoop/tools/lib/" >&2
    exit 1
  fi

  command -v samtools >/dev/null 2>&1 && command -v gcc >/dev/null 2>&1 || \
    (sudo apt-get update -qq && sudo apt-get install -y -qq samtools gcc)
  command -v javac >/dev/null 2>&1 || \
    (sudo apt-get update -qq && sudo apt-get install -y -qq openjdk-11-jdk)

  mkdir -p "$LOC" "$META" "$(dirname "$BAM")" "$(dirname "$BAI")"

  if [ ! -f "$BAM" ]; then
    hdfs dfs -get -f "${HDFS_IN%/}/$(basename "$BAM")" "$BAM"
  fi
  if [ ! -f "$BAI" ]; then
    hdfs dfs -get -f "${HDFS_IN%/}/$(basename "$BAI")" "$BAI"
  fi
  local master_bam_sz master_bai_sz
  master_bam_sz=$(stat -c%s "$BAM")
  master_bai_sz=$(stat -c%s "$BAI")

  hdfs dfs -get -f "$HDFS_P1/samp.bam" "$LOC/samp.bam" 2>/dev/null || true
  hdfs dfs -get -f "$HDFS_P1/samp.bam.bai" "$LOC/samp.bam.bai" 2>/dev/null || true
  hdfs dfs -get -f "$HDFS_P1/nodes.tsv" "$LOC/nodes.tsv" 2>/dev/null || true
  if [ -f "$LOC/samp.bam" ] && { [ ! -f "$LOC/samp.bam.bai" ] || [ "$LOC/samp.bam" -nt "$LOC/samp.bam.bai" ]; }; then
    samtools index "$LOC/samp.bam"
  fi

  local host slv_bam_sz slv_bai_sz bam_dir workers_file line
  local -a slave_list=()
  workers_file="$HADOOP_HOME_DIR/etc/hadoop/workers"
  if [ -n "${NODES:-}" ]; then
    read -r -a slave_list <<< "${NODES//,/ }"
  elif [ -n "${SLAVES:-}" ]; then
    read -r -a slave_list <<< "${SLAVES//,/ }"
  elif [ -f "$workers_file" ]; then
    while IFS= read -r line || [ -n "$line" ]; do
      line="${line%%#*}"
      line="$(_trim_ws "$line")"
      if [ -n "$line" ]; then
        slave_list+=("$line")
      fi
    done < "$workers_file"
  fi
  if [ "${#slave_list[@]}" -eq 0 ]; then
    slave_list=(hadoop-slave1 hadoop-slave2)
  fi

  local -a ssh_opts=(-o StrictHostKeyChecking=no -o BatchMode=yes -o ConnectTimeout=5)
  bam_dir="$(dirname "$BAM")"
  for host in "${slave_list[@]}"; do
    [ -n "$host" ] || continue
    ssh "${ssh_opts[@]}" "$host" \
      "command -v samtools >/dev/null 2>&1 || (sudo apt-get update -qq && sudo apt-get install -y -qq samtools)"
    ssh "${ssh_opts[@]}" "$host" "mkdir -p '$bam_dir'"
    slv_bam_sz=$(ssh "${ssh_opts[@]}" "$host" "stat -c%s '$BAM' 2>/dev/null || echo 0")
    if [ "$slv_bam_sz" != "$master_bam_sz" ]; then
      echo "  Syncing BAM+BAI to $host..."
      scp "${ssh_opts[@]}" "$BAM" "$host:$BAM"
      scp "${ssh_opts[@]}" "$BAI" "$host:$BAI"
    else
      echo "  $host BAM synced."
      slv_bai_sz=$(ssh "${ssh_opts[@]}" "$host" "stat -c%s '$BAI' 2>/dev/null || echo 0")
      if [ "$slv_bai_sz" != "$master_bai_sz" ]; then
        scp "${ssh_opts[@]}" "$BAI" "$host:$BAI"
      fi
    fi
  done
}

run_samaddar_mr() {
  local kind="$1"   # static | adaptive
  local mode="${2:-bench}"
  local hdfs_out job_name title peer_timing own_timing phase_tag

  if [ "$kind" = "static" ]; then
    hdfs_out="$HDFS_P1/mr_static"
    job_name="GenoBalance_Phase1_Static"
    title="Phase 1.5S : STATIC Uniform BaseProfiler (GenoBalance)"
    own_timing="stat_timing.json"
    peer_timing="adap_timing.json"
    phase_tag="1.5S (STATIC)"
  elif [ "$kind" = "adaptive" ]; then
    hdfs_out="$HDFS_P1/mr_adaptive"
    job_name="GenoBalance_Phase1_Adaptive"
    title="Phase 1.5A : ADAPTIVE + HLPT BaseProfiler (GenoBalance)"
    own_timing="adap_timing.json"
    peer_timing="stat_timing.json"
    phase_tag="1.5A (ADAPTIVE)"
  else
    echo "ERROR: unknown mode kind '$kind' (expected static or adaptive)" >&2
    exit 1
  fi

  echo "============================================"
  echo "   $title"
  echo "   Mode: $mode | Mappers=$N_MAPS | Reducers=$N_REDS"
  echo "============================================"
  date

  check_tools_and_sync_slaves

  echo ""
  echo "[2/5] Preparing GenoBalance Phase 1 MR binaries..."
  bash "$MR_DIR/build_mr.sh"

  echo ""
  echo "[3/5] Generating $kind splits & reducer map..."
  local -a plan_extra=()
  if [ "$kind" = "adaptive" ] && [ "${HLPT_PINNED:-0}" = "1" ]; then
    plan_extra+=(--hlpt-pinned)
  fi
  python3 "$MR_DIR/split_utils.py" \
    --plan "$kind" \
    --mode "$mode" \
    --loc "$LOC" \
    --meta "$META" \
    --bam "$BAM" \
    --sample "$SAMPLE_ID" \
    --nmaps "$N_MAPS" \
    --nreds "$N_REDS" \
    "${plan_extra[@]}"

  hdfs dfs -mkdir -p "$HDFS_META"
  hdfs dfs -put -f "$META/splits_${kind}.tsv" "$HDFS_META/splits_${kind}.tsv"
  hdfs dfs -put -f "$META/rmap_${kind}.tsv" "$HDFS_META/rmap_${kind}.tsv"
  hdfs dfs -put -f "$META/targets.tsv" "$HDFS_META/targets.tsv"
  hdfs dfs -put -f "$META/targets.bed" "$HDFS_META/targets.bed"

  echo ""
  echo "[4/5] Running Hadoop MR Job: $job_name..."
  hdfs dfs -rm -r -f "$hdfs_out" >/dev/null 2>&1 || true

  local t0 t1 wall_sec
  t0=$(python3 -c 'import time; print(time.time())')
  "$HADOOP_HOME_DIR/bin/hadoop" jar "$STREAMING_JAR" \
    -files "$MR_DIR/p1_map_run.sh,$MR_DIR/p1_map,$MR_DIR/p1_map.py,$MR_DIR/p1_red.py,$META/rmap_${kind}.tsv#rmap.tsv" \
    -libjars "$MR_DIR/p1_part.jar" \
    -D "mapreduce.job.name=$job_name" \
    -D "mapreduce.job.reduces=$N_REDS" \
    -D "mapreduce.input.lineinputformat.linespermap=1" \
    -D "stream.num.map.output.key.fields=4" \
    -input "$HDFS_META/splits_${kind}.tsv" \
    -output "$hdfs_out" \
    -inputformat org.apache.hadoop.mapred.lib.NLineInputFormat \
    -partitioner samaddar.BucketPartitioner \
    -mapper "bash p1_map_run.sh" \
    -reducer "python3 p1_red.py" 2>&1 | tee "$META/mr_${kind}.log"
  t1=$(python3 -c 'import time; print(time.time())')
  wall_sec=$(python3 -c "print(round(float('$t1') - float('$t0'), 3))")

  echo ""
  echo "[5/5] Saving $kind metrics & merging comparison..."
  hdfs dfs -ls "$hdfs_out"/part-* > "$META/parts_${kind}.txt"
  hdfs dfs -get -f "$HDFS_META/$peer_timing" "$META/$peer_timing" 2>/dev/null || true

  python3 "$MR_DIR/split_utils.py" \
    --metrics "$kind" \
    --meta "$META" \
    --wall "$wall_sec" \
    --mode "$mode" \
    --nmaps "$N_MAPS" \
    --nreds "$N_REDS" \
    --sample "$SAMPLE_ID"

  hdfs dfs -put -f "$META/$own_timing" "$HDFS_META/$own_timing"
  hdfs dfs -put -f "$META/parts_${kind}.txt" "$HDFS_META/parts_${kind}.txt"
  if [ -f "$META/mr_timings.json" ]; then
    hdfs dfs -put -f "$META/mr_timings.json" "$HDFS_META/mr_timings.json"
  fi

  echo ""
  echo "Phase $phase_tag COMPLETE!"
  date
}
