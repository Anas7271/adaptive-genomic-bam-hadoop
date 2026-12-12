#!/bin/bash
# ============================================================
#  export_results.sh — Package Phase 1 Normalized Profiles,
#                      5-Region CSV Analytics & Reports into
#                      Phase1/results/ for GitHub Upload
#  Logic             : Phase1/src/export_results.py
#  Usage             : bash Phase1/export_results.sh [--push]
# ============================================================
set -euo pipefail

PHASE1_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "$PHASE1_DIR/.." && pwd)"
LOC="$HOME/genomic_data/p1out"
OUT_DIR="$PHASE1_DIR/results"
HDFS_P1="/genomic_output/phase1"
PUSH_FLAG="${1:-}"

echo "============================================"
echo "   Export Phase 1 Results -> GitHub CSV Tree"
echo "============================================"

# ── Step 1: Hydrate missing local files from HDFS (if HDFS is available) ──
echo "[1/3] Checking local outputs in $LOC (pulling any missing files from HDFS)..."
mkdir -p "$LOC/mr_meta" "$LOC/records"
if command -v hdfs >/dev/null 2>&1; then
  for f in base_profile.tsv norm_profile.tsv cost_pred.tsv feat_import.tsv rf_info.json \
           partition.tsv balance.json schedule.tsv nodes.tsv results.json; do
    if [ ! -f "$LOC/$f" ]; then
      hdfs dfs -get -f "$HDFS_P1/$f" "$LOC/$f" 2>/dev/null || true
    fi
  done
  for f in targets.tsv splits_static.tsv rmap_static.tsv splits_adaptive.tsv rmap_adaptive.tsv \
           stat_timing.json adap_timing.json mr_timings.json; do
    if [ ! -f "$LOC/mr_meta/$f" ]; then
      hdfs dfs -get -f "$HDFS_P1/mr_meta/$f" "$LOC/mr_meta/$f" 2>/dev/null || true
    fi
  done
  for f in window_analytics_10kb.tsv p1_match_report.json p1_final_summary.json \
           p1_final_report.txt storage_compression.json; do
    if [ ! -f "$LOC/records/$f" ]; then
      hdfs dfs -get -f "$HDFS_P1/records/$f" "$LOC/records/$f" 2>/dev/null || true
    fi
  done
fi

# ── Step 2: Convert TSVs -> clean CSVs & organize Phase1/results/ ──
echo "[2/3] Generating clean CSV & JSON tree in Phase1/results/..."
python3 "$PHASE1_DIR/src/export_results.py" --loc "$LOC" --out "$OUT_DIR"

# ── Step 3: Stage in Git & optionally commit/push ──
echo ""
echo "[3/3] Checking Git status for Phase1/results/..."
git -C "$REPO_ROOT" add "$OUT_DIR"
git -C "$REPO_ROOT" status --short "$OUT_DIR"

if [ "$PUSH_FLAG" = "--push" ]; then
  if git -C "$REPO_ROOT" diff --cached --quiet -- "$OUT_DIR"; then
    echo "No new result changes to commit."
  else
    git -C "$REPO_ROOT" \
      -c user.name="$(git -C "$REPO_ROOT" config user.name || echo 'Anas Ahmad')" \
      -c user.email="$(git -C "$REPO_ROOT" config user.email || echo 'anas7271nal@gmail.com')" \
      commit -m "Add organized Phase 1 CSV results, normalized features & 5-region reports" -- "$OUT_DIR"
    if git -C "$REPO_ROOT" push origin main; then
      echo "Pushed Phase1/results/ cleanly to GitHub origin/main!"
    else
      echo "Push failed (likely GitHub auth needed on VM). Archive saved for download:"
      tar -czvf "$HOME/phase1_results_github.tar.gz" -C "$REPO_ROOT" Phase1/results
    fi
  fi
else
  echo ""
  echo "Ready! To commit & push from here (if GitHub PAT/gh is logged in):"
  echo "  bash Phase1/export_results.sh --push"
  echo "Or pack into a ~100 KB archive to download & push from Windows:"
  tar -czvf "$HOME/phase1_results_github.tar.gz" -C "$REPO_ROOT" Phase1/results
fi
