#!/bin/bash
# ============================================================
#  p16.sh  —  Phase 1.6 : Output Matching, Samtools Ground-Truth
#             Verification, & Phase 1 Reusable Repository
#  Logic    : Phase1/src/s6_verify.py, Phase1/src/s6_parquet.py
#  Input    : /genomic_output/phase1/{mr_static, mr_adaptive, mr_meta}
#  Output   : /genomic_output/phase1/repo/      (Parquet Snappy + TSV.GZ)
#             /genomic_output/phase1/records/   (Match + A/B Report JSON/TXT)
#  Usage    : bash Phase1/p16.sh
# ============================================================
set -euo pipefail

PHASE1_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REAL_HOME="${REAL_HOME:-$HOME}"
BAM="${BAM:-$REAL_HOME/genomic_data/NA12878.mapped.ILLUMINA.bwa.CEU.low_coverage.20121211.bam}"
BAI="${BAI:-${BAM}.bai}"
LOC="${LOC:-$REAL_HOME/genomic_data/p1out}"
META="${META:-$LOC/mr_meta}"
VER="${VER:-$LOC/verify}"
REPO="${REPO:-$LOC/repo}"
REC="${REC:-$LOC/records}"

HDFS_P1="${HDFS_P1:-/genomic_output/phase1}"
HDFS_META="${HDFS_META:-$HDFS_P1/mr_meta}"
HDFS_STAT="${HDFS_STAT:-$HDFS_P1/mr_static}"
HDFS_ADAP="${HDFS_ADAP:-$HDFS_P1/mr_adaptive}"
HDFS_REPO="${HDFS_REPO:-$HDFS_P1/repo}"
HDFS_REC="${HDFS_REC:-$HDFS_P1/records}"

TMP_GT_RAW=""
cleanup() {
  if [ -n "${TMP_GT_RAW:-}" ] && [ -f "$TMP_GT_RAW" ]; then
    rm -f "$TMP_GT_RAW"
  fi
}
trap cleanup EXIT

echo "============================================"
echo "   Phase 1.6 : Output Match & Phase 1 Repo"
echo "============================================"
date

mkdir -p "$VER" "$REPO" "$REC" "$META"

# ── Preflight: Verify MapReduce _SUCCESS & local BAM/BAI ────
if ! hdfs dfs -test -e "$HDFS_STAT/_SUCCESS"; then
  echo "ERROR: Missing $HDFS_STAT/_SUCCESS — Static MapReduce job did not finish cleanly." >&2
  exit 1
fi
if ! hdfs dfs -test -e "$HDFS_ADAP/_SUCCESS"; then
  echo "ERROR: Missing $HDFS_ADAP/_SUCCESS — Adaptive MapReduce job did not finish cleanly." >&2
  exit 1
fi
if [ ! -f "$BAM" ]; then
  echo "ERROR: Local BAM not found at $BAM" >&2
  exit 1
fi
if [ ! -f "$BAI" ]; then
  echo "ERROR: Local BAM index not found at $BAI" >&2
  exit 1
fi

# ── Step 1: Pull Static, Adaptive & Timing Metadata from HDFS ─
echo ""
echo "[1/5] Pulling Static, Adaptive & Timing metadata from HDFS..."
rm -f "$META/targets.tsv" "$META/targets.bed" \
      "$META/stat_timing.json" "$META/adap_timing.json" "$META/mr_timings.json" \
      "$LOC/balance.json" "$LOC/rf_info.json"

hdfs dfs -get -f "$HDFS_META/targets.tsv" "$META/targets.tsv"
hdfs dfs -get -f "$HDFS_META/targets.bed" "$META/targets.bed" 2>/dev/null || true
hdfs dfs -get -f "$HDFS_META/stat_timing.json" "$META/stat_timing.json" 2>/dev/null || true
hdfs dfs -get -f "$HDFS_META/adap_timing.json" "$META/adap_timing.json" 2>/dev/null || true
hdfs dfs -get -f "$HDFS_META/mr_timings.json" "$META/mr_timings.json" 2>/dev/null || true
hdfs dfs -get -f "$HDFS_P1/balance.json" "$LOC/balance.json" 2>/dev/null || true
hdfs dfs -get -f "$HDFS_P1/rf_info.json" "$LOC/rf_info.json" 2>/dev/null || true

rm -f "$VER/static_all.tsv" "$VER/adaptive_all.tsv"
hdfs dfs -cat "$HDFS_STAT/part-*" | LC_ALL=C sort -t$'\t' -k1,1 -k2,2n -k3,3 > "$VER/static_all.tsv"
hdfs dfs -cat "$HDFS_ADAP/part-*" | LC_ALL=C sort -t$'\t' -k1,1 -k2,2n -k3,3 > "$VER/adaptive_all.tsv"

STAT_LINES=$(wc -l < "$VER/static_all.tsv")
ADAP_LINES=$(wc -l < "$VER/adaptive_all.tsv")
echo "  Static rows   : $STAT_LINES"
echo "  Adaptive rows : $ADAP_LINES"

# ── Step 2: Generate samtools mpileup Ground Truth ───────────
echo ""
echo "[2/5] Computing samtools mpileup ground truth (identical -F 0x704 -q 20, -d 0)..."
TMP_GT_RAW="$(mktemp "$VER/mpileup_gt.raw.XXXXXX")"
rm -f "$VER/mpileup_gt.tsv"

while IFS=$'\t' read -r c rs re || [ -n "${c:-}" ]; do
  [ -z "${c:-}" ] && continue
  # Filter exact [rs, re] in awk (never pass -r to mpileup reading stdin)
  samtools view -b -F 0x704 -q 20 "$BAM" "${c}:${rs}-${re}" | \
    samtools mpileup -A -B -x -Q 0 -d 0 - | \
    awk -F'\t' -v rs="$rs" -v re="$re" '$2>=rs && $2<=re && $4>0 {print $1"\t"$2"\t"$4}' >> "$TMP_GT_RAW"
done < "$META/targets.tsv"

LC_ALL=C sort -t$'\t' -k1,1 -k2,2n "$TMP_GT_RAW" > "$VER/mpileup_gt.tsv"
rm -f "$TMP_GT_RAW"
TMP_GT_RAW=""

GT_LINES=$(wc -l < "$VER/mpileup_gt.tsv")
echo "  Ground truth positions: $GT_LINES"

# ── Step 3: Streaming O(1)-RAM Verification & Analytics ──────
echo ""
echo "[3/5] Running streaming Output Match & Samaddar Alg 3 checks (strict mode)..."
python3 "$PHASE1_DIR/src/s6_verify.py" --loc "$LOC" --meta "$META" --ver "$VER" --rec "$REC"

# ── Step 4: Build Reusable Phase 1 Repository (Parquet + GZ) ─
echo ""
echo "[4/5] Packaging Reusable BaseProfiler Repository (Parquet Snappy + TSV.GZ) for Phase 2 & 3..."
{
  printf "chrom\tpos\tsample_id\tbase_cov\tA_cov\tT_cov\tC_cov\tG_cov\tcigar_match\tcigar_mismatch\tcigar_del\tcigar_ins\tqual0\tqual1\tqual2\tqual3\taligned_cov\tgc_pct\n"
  cat "$VER/adaptive_all.tsv"
} | gzip -c > "$REPO/base_profiler_exact.tsv.gz"

python3 "$PHASE1_DIR/src/s6_parquet.py" --ver "$VER" --repo "$REPO" --rec "$REC"

cp "$REC/window_analytics_10kb.tsv" "$REPO/window_analytics_10kb.tsv"
echo "  Repository files:"
ls -lh "$REPO/"

# ── Step 5: Upload everything to HDFS (force overwrite -f) ───
echo ""
echo "[5/5] Uploading repository & verification records to HDFS..."
hdfs dfs -mkdir -p "$HDFS_REPO" "$HDFS_REC"
if [ -f "$META/mr_timings.json" ]; then
  hdfs dfs -put -f "$META/mr_timings.json" "$HDFS_META/mr_timings.json"
fi
hdfs dfs -put -f "$REPO/base_profiler_exact.parquet" "$HDFS_REPO/base_profiler_exact.parquet"
hdfs dfs -put -f "$REPO/base_profiler_exact.tsv.gz"  "$HDFS_REPO/base_profiler_exact.tsv.gz"
hdfs dfs -put -f "$REPO/window_analytics_10kb.tsv"   "$HDFS_REPO/window_analytics_10kb.tsv"
hdfs dfs -put -f "$REC/p1_match_report.json"         "$HDFS_REC/p1_match_report.json"
hdfs dfs -put -f "$REC/p1_final_summary.json"        "$HDFS_REC/p1_final_summary.json"
hdfs dfs -put -f "$REC/p1_final_report.txt"          "$HDFS_REC/p1_final_report.txt"
hdfs dfs -put -f "$REC/storage_compression.json"     "$HDFS_REC/storage_compression.json"
hdfs dfs -put -f "$REC/window_analytics_10kb.tsv"    "$HDFS_REC/window_analytics_10kb.tsv"

echo ""
echo "============================================"
echo "   PHASE 1 — 100% VERIFIED & ARCHIVED!"
echo "============================================"
echo "HDFS Repository (input for Phase 2 SeqClust & Phase 3 ContigClust):"
hdfs dfs -ls -h "$HDFS_REPO/"
echo ""
echo "HDFS Records & Verification Reports:"
hdfs dfs -ls -h "$HDFS_REC/"
date
