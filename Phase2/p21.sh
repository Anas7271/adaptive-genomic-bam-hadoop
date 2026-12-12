#!/bin/bash
# ============================================================
#  p21.sh  —  Phase 2 : SeqClust Cross-Sample Pattern Clustering
#  Project  : GenoBalance (Final Year Group Research Project)
#  Logic    : Phase2/src/seqclust.py
#  Input    : /genomic_output/phase1/repo/  (Parquet / TSV.GZ / TSV)
#  Output   : /genomic_output/phase2/repo/  (TSV, Parquet, Index, Summary)
#  Usage    : bash Phase2/p21.sh
# ============================================================
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REAL_HOME="${REAL_HOME:-$HOME}"

HDFS_P1_REPO="${HDFS_P1_REPO:-/genomic_output/phase1/repo}"
HDFS_P2_REPO="${HDFS_P2_REPO:-/genomic_output/phase2/repo}"
LOCAL_WORK_DIR="${LOCAL_WORK_DIR:-$REAL_HOME/genomic_data/p2out}"
IN_DIR="$LOCAL_WORK_DIR/input"
OUT_DIR="$LOCAL_WORK_DIR/repo"

MIN_SAMPLES="${MIN_SAMPLES:-2}"
MIN_COV="${MIN_COV:-1}"
MIN_ALLELE_FRAC="${MIN_ALLELE_FRAC:-0.5}"
MAX_OVERLAP="${MAX_OVERLAP:-1}"
LOCAL_INPUTS="${LOCAL_INPUTS:-}"
SKIP_HDFS_UPLOAD="${SKIP_HDFS_UPLOAD:-0}"

echo "============================================"
echo "   Phase 2 : SeqClust Pattern Clustering"
echo "============================================"
date

mkdir -p "$IN_DIR" "$OUT_DIR"

# Clean stale Phase 2 outputs so obsolete Parquet/TSV/JSON files are never re-uploaded
rm -f "$OUT_DIR"/*.parquet "$OUT_DIR"/*.tsv "$OUT_DIR"/*.json

# ── Step 1: Collect Phase 1 Repository Inputs ────────────────
INPUT_FILES=()
if [ -n "$LOCAL_INPUTS" ]; then
  echo ""
  echo "[1/3] Using local Phase 1 inputs from LOCAL_INPUTS..."
  INPUT_ARR=()
  read -r -a INPUT_ARR <<< "$LOCAL_INPUTS" || true
  for f in "${INPUT_ARR[@]+"${INPUT_ARR[@]}"}"; do
    [ -n "$f" ] && INPUT_FILES+=("$f")
  done
else
  echo ""
  echo "[1/3] Pulling Phase 1 repository from HDFS ($HDFS_P1_REPO)..."
  if ! command -v hdfs >/dev/null 2>&1; then
    echo "ERROR: 'hdfs' command not found in PATH. Set LOCAL_INPUTS for local execution." >&2
    exit 1
  fi
  if ! hdfs dfs -test -e "$HDFS_P1_REPO"; then
    echo "ERROR: HDFS Phase 1 repository not found: $HDFS_P1_REPO" >&2
    exit 1
  fi

  rm -rf "${IN_DIR:?}"/*

  HAS_PYARROW=0
  if python3 -c "import pyarrow" >/dev/null 2>&1; then
    HAS_PYARROW=1
  fi

  HDFS_LS_OUT="$(hdfs dfs -ls "$HDFS_P1_REPO")"
  PARQUET_HDFS=()
  GZ_HDFS=()
  TSV_HDFS=()
  while IFS= read -r entry; do
    [ -z "$entry" ] && continue
    base_name="$(basename "$entry")"
    case "$base_name" in
      *.parquet)             PARQUET_HDFS+=("$entry") ;;
      *.tsv.gz)              GZ_HDFS+=("$entry") ;;
      window_analytics*.tsv) continue ;;
      *.tsv)                 TSV_HDFS+=("$entry") ;;
    esac
  done <<< "$(printf '%s\n' "$HDFS_LS_OUT" | awk '$1 ~ /^-/ {print $NF}')"

  shopt -s nullglob
  if [ "$HAS_PYARROW" -eq 1 ] && [ "${#PARQUET_HDFS[@]}" -gt 0 ]; then
    hdfs dfs -get -f "${PARQUET_HDFS[@]}" "$IN_DIR/"
    INPUT_FILES=("$IN_DIR"/*.parquet)
  elif [ "${#GZ_HDFS[@]}" -gt 0 ]; then
    hdfs dfs -get -f "${GZ_HDFS[@]}" "$IN_DIR/"
    INPUT_FILES=("$IN_DIR"/*.tsv.gz)
  elif [ "${#TSV_HDFS[@]}" -gt 0 ]; then
    hdfs dfs -get -f "${TSV_HDFS[@]}" "$IN_DIR/"
    for candidate in "$IN_DIR"/*.tsv; do
      base_name="$(basename "$candidate")"
      case "$base_name" in
        window_analytics*) continue ;;
        *) INPUT_FILES+=("$candidate") ;;
      esac
    done
  fi
  shopt -u nullglob
fi

if [ "${#INPUT_FILES[@]}" -eq 0 ]; then
  echo "ERROR: No Phase 1 profile files (.parquet, .tsv.gz, or .tsv) found." >&2
  exit 1
fi

echo "  Input files (${#INPUT_FILES[@]}):"
for f in "${INPUT_FILES[@]}"; do
  echo "    - $f"
done

# ── Step 2: Execute SeqClust Clustering & Interval Indexing ──
echo ""
echo "[2/3] Running Phase2/src/seqclust.py..."
python3 "$SCRIPT_DIR/src/seqclust.py" \
  --input "${INPUT_FILES[@]}" \
  --out-dir "$OUT_DIR" \
  --min-samples "$MIN_SAMPLES" \
  --min-cov "$MIN_COV" \
  --min-allele-frac "$MIN_ALLELE_FRAC" \
  --max-overlap "$MAX_OVERLAP"

DETECTED_SAMPLES="$(python3 -c 'import json, sys; d = json.load(open(sys.argv[1], encoding="utf-8")); print(int(d.get("total_samples", 0)))' "$OUT_DIR/p2_seqclust_summary.json")"
if [ "$MIN_SAMPLES" -ge 2 ] && [ "$DETECTED_SAMPLES" -le 1 ]; then
  echo "WARNING: Only $DETECTED_SAMPLES sample(s) detected in Phase 1 inputs while MIN_SAMPLES=$MIN_SAMPLES." >&2
  echo "         SeqClust requires >= $MIN_SAMPLES samples to discover cross-sample shared patterns." >&2
fi

echo "  Local Phase 2 outputs:"
ls -lh "$OUT_DIR/"

# ── Step 3: Archive Phase 2 Outputs to HDFS ──────────────────
if [ "${SKIP_HDFS_UPLOAD:-0}" = "0" ]; then
  if ! command -v hdfs >/dev/null 2>&1; then
    echo "ERROR: 'hdfs' command not found in PATH for HDFS upload. Set SKIP_HDFS_UPLOAD=1 to skip." >&2
    exit 1
  fi
  echo ""
  echo "[3/3] Archiving Phase 2 repository to HDFS ($HDFS_P2_REPO)..."
  hdfs dfs -mkdir -p "$HDFS_P2_REPO"
  hdfs dfs -put -f "$OUT_DIR/seqclust_patterns.tsv" "$HDFS_P2_REPO/seqclust_patterns.tsv"
  if [ -f "$OUT_DIR/seqclust_patterns.parquet" ]; then
    hdfs dfs -put -f "$OUT_DIR/seqclust_patterns.parquet" "$HDFS_P2_REPO/seqclust_patterns.parquet"
  fi
  hdfs dfs -put -f "$OUT_DIR/seqclust_interval_index.json" "$HDFS_P2_REPO/seqclust_interval_index.json"
  hdfs dfs -put -f "$OUT_DIR/p2_seqclust_summary.json" "$HDFS_P2_REPO/p2_seqclust_summary.json"

  echo ""
  echo "HDFS Phase 2 Repository:"
  hdfs dfs -ls -h "$HDFS_P2_REPO/"
else
  echo ""
  echo "[3/3] Skipping HDFS upload (SKIP_HDFS_UPLOAD=$SKIP_HDFS_UPLOAD)."
fi

echo ""
echo "============================================"
echo "   PHASE 2 (SeqClust) — COMPLETE!"
echo "============================================"
date
