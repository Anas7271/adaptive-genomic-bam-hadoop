#!/bin/bash
# ============================================================
#  p12.sh — Stage 1.2 Runner: Random Forest Cost Regressor
#  Logic  : src/s2_rf_cost.py
# ============================================================
set -euo pipefail
PHASE1_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

HDFS_P1="${HDFS_P1:-/genomic_output/phase1}"
LOC="${LOC:-$HOME/genomic_data/p1out}"

echo "=== Phase 1.2 : RF Cost Regressor ==="
date
mkdir -p "$LOC"

echo "[1/3] Pulling Stage 1.1 profiles from HDFS..."
hdfs dfs -get -f "$HDFS_P1/base_profile.tsv" "$LOC/base_profile.tsv"
hdfs dfs -get -f "$HDFS_P1/norm_profile.tsv" "$LOC/norm_profile.tsv" 2>/dev/null || true

if ! python3 -c "import sklearn" 2>/dev/null; then
  echo "Attempting to install scikit-learn via python3 -m pip (non-fatal)..."
  python3 -m pip install --quiet scikit-learn 2>/dev/null || \
    echo "WARNING: scikit-learn install skipped/failed (PEP 668 or offline); s2_rf_cost.py will use FallbackIdentity." >&2
fi

echo "[2/3] Training Random Forest & predicting costs (src/s2_rf_cost.py)..."
python3 "$PHASE1_DIR/src/s2_rf_cost.py" "$LOC"

echo "[3/3] Uploading Stage 1.2 outputs to HDFS..."
hdfs dfs -put -f "$LOC/cost_pred.tsv"   "$HDFS_P1/cost_pred.tsv"
hdfs dfs -put -f "$LOC/feat_import.tsv" "$HDFS_P1/feat_import.tsv"
hdfs dfs -put -f "$LOC/rf_info.json"    "$HDFS_P1/rf_info.json"
if [ -f "$LOC/rf_model.pkl" ]; then
  hdfs dfs -put -f "$LOC/rf_model.pkl" "$HDFS_P1/rf_model.pkl"
fi
hdfs dfs -ls -h "$HDFS_P1/"
date
