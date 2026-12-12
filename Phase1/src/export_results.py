#!/usr/bin/env python3
"""
export_results.py — Export Phase 1 normalized profiles, 5-region analytics, and
verification metrics into clean CSV/JSON/TXT files under `Phase1/results/`.

All exported tabular data is converted to RFC-4180 CSV (quoting comma-containing
fields like chromosome lists) so GitHub renders clean tables in the browser.
"""

import argparse
import csv
import os
import statistics


# (src_rel_to_loc, dst_rel_to_out, header_if_headerless)
TSV_TO_CSV_SPECS = [
    (
        "idx.txt",
        "01_sampling_and_normalized/chrom_idxstats.csv",
        ["chrom", "length_bp", "mapped_reads", "unmapped_reads"],
    ),
    ("base_profile.tsv", "01_sampling_and_normalized/base_profile.csv", None),
    ("norm_profile.tsv", "01_sampling_and_normalized/norm_profile.csv", None),
    ("cost_pred.tsv", "02_rf_cost_model/cost_pred.csv", None),
    ("feat_import.tsv", "02_rf_cost_model/feat_import.csv", None),
    ("partition.tsv", "03_partitioning/partition_lpt.csv", None),
    ("schedule.tsv", "04_hlpt_scheduling/schedule_hlpt.csv", None),
    ("nodes.tsv", "04_hlpt_scheduling/nodes.csv", None),
    (
        "mr_meta/targets.tsv",
        "05_mapreduce_5_regions/targets_5_regions.csv",
        ["chrom", "start_bp", "end_bp"],
    ),
    (
        "mr_meta/splits_static.tsv",
        "05_mapreduce_5_regions/splits_static.csv",
        ["split_id", "map_bucket", "sample_id", "bam_path", "regions"],
    ),
    ("mr_meta/rmap_static.tsv", "05_mapreduce_5_regions/rmap_static.csv", None),
    (
        "mr_meta/splits_adaptive.tsv",
        "05_mapreduce_5_regions/splits_adaptive.csv",
        ["split_id", "map_bucket", "sample_id", "bam_path", "regions"],
    ),
    ("mr_meta/rmap_adaptive.tsv", "05_mapreduce_5_regions/rmap_adaptive.csv", None),
    (
        "records/window_analytics_10kb.tsv",
        "06_verification_and_analytics/window_analytics_10kb.csv",
        None,
    ),
]

TSV_CANDIDATES = {
    "records/window_analytics_10kb.tsv": [
        "records/window_analytics_10kb.tsv",
        "repo/window_analytics_10kb.tsv",
    ]
}

# (candidate_src_paths_rel_to_loc, dst_rel_to_out)
VERBATIM_COPY_SPECS = [
    (["rf_info.json"], "02_rf_cost_model/rf_info.json"),
    (["balance.json"], "03_partitioning/balance.json"),
    (["results.json"], "04_hlpt_scheduling/results.json"),
    (["mr_meta/stat_timing.json"], "05_mapreduce_5_regions/stat_timing.json"),
    (["mr_meta/adap_timing.json"], "05_mapreduce_5_regions/adap_timing.json"),
    (["mr_meta/mr_timings.json"], "05_mapreduce_5_regions/mr_timings.json"),
    (["records/p1_match_report.json"], "06_verification_and_analytics/p1_match_report.json"),
    (["records/p1_final_summary.json"], "06_verification_and_analytics/p1_final_summary.json"),
    (["records/p1_final_report.txt"], "06_verification_and_analytics/p1_final_report.txt"),
    (["records/storage_compression.json"], "06_verification_and_analytics/storage_compression.json"),
]


def convert_tsv_to_csv(src_path, dst_path, header=None):
    """Convert a TSV file into a UTF-8 LF CSV file with proper quoting."""
    os.makedirs(os.path.dirname(dst_path), exist_ok=True)
    rows_written = 0
    with open(src_path, "r", encoding="utf-8") as fin, open(
        dst_path, "w", encoding="utf-8", newline=""
    ) as fout:
        writer = csv.writer(fout, lineterminator="\n")
        if header is not None:
            writer.writerow(header)
        for line in fin:
            stripped = line.rstrip("\r\n")
            if not stripped:
                continue
            fields = stripped.split("\t")
            # Drop trailing '*' unmapped sentinel row in samtools idxstats
            if header and header[0] == "chrom" and fields[0] == "*":
                continue
            writer.writerow(fields)
            rows_written += 1
    return rows_written


def build_5_area_summary(loc_dir, out_dir):
    """Aggregate 10-kb window analytics into a compact per-region CSV table."""
    targets_path = os.path.join(loc_dir, "mr_meta", "targets.tsv")
    win_candidates = [
        os.path.join(loc_dir, "records", "window_analytics_10kb.tsv"),
        os.path.join(loc_dir, "repo", "window_analytics_10kb.tsv"),
    ]
    win_path = next((p for p in win_candidates if os.path.exists(p)), None)
    if not (os.path.exists(targets_path) and win_path):
        return False

    targets = []
    with open(targets_path, "r", encoding="utf-8") as f:
        for line in f:
            p = line.strip().split("\t")
            if len(p) >= 3:
                targets.append((p[0], int(p[1]), int(p[2])))

    windows = []
    with open(win_path, "r", encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            windows.append(
                {
                    "chrom": row["chrom"],
                    "ws": int(row["win_start"]),
                    "we": int(row["win_end"]),
                    "bases": int(row["covered_bases"]),
                    "depth": float(row.get("covered_mean_depth") or row.get("mean_depth") or 0.0),
                    "gc": float(row["gc_pct"]),
                    "qual": float(row["mean_qual_bin"]),
                    "mm": float(row["mismatch_rate_pct"]),
                }
            )

    dst_path = os.path.join(out_dir, "06_verification_and_analytics", "region_summary_5_areas.csv")
    os.makedirs(os.path.dirname(dst_path), exist_ok=True)
    with open(dst_path, "w", encoding="utf-8", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow([
            "region",
            "chrom",
            "start_bp",
            "end_bp",
            "span_bp",
            "windows_10kb",
            "covered_bases",
            "mean_depth",
            "gc_pct",
            "mean_qual_bin",
            "mismatch_rate_pct",
        ])
        for chrom, rs, re in targets:
            matched = [w for w in windows if w["chrom"] == chrom and w["we"] >= rs and w["ws"] <= re]
            cov_bases = sum(w["bases"] for w in matched)
            if matched and cov_bases > 0:
                mean_d = round(sum(w["depth"] * w["bases"] for w in matched) / cov_bases, 3)
                mean_gc = round(sum(w["gc"] * w["bases"] for w in matched) / cov_bases, 2)
                mean_q = round(sum(w["qual"] * w["bases"] for w in matched) / cov_bases, 3)
                mean_mm = round(statistics.mean(w["mm"] for w in matched), 3)
            else:
                mean_d = mean_gc = mean_q = mean_mm = 0.0
            writer.writerow([
                f"{chrom}:{rs}-{re}",
                chrom,
                rs,
                re,
                re - rs + 1,
                len(matched),
                cov_bases,
                mean_d,
                mean_gc,
                mean_q,
                mean_mm,
            ])
    return True


def write_results_readme(out_dir, copied_files):
    """Write a concise index README inside `Phase1/results/`."""
    readme_path = os.path.join(out_dir, "README.md")
    lines = [
        "# Phase 1 Verified Results & Exported CSV Dataset",
        "",
        "Generated automatically by `Phase1/export_results.sh` (`Phase1/src/export_results.py`) from the 3-node GCP Hadoop 3.3.6 run on **NA12878**.",
        "",
        "> **Note:** Raw 5.94M-row per-base outputs (`296 MB` TSV / `41.9 MB` Parquet / `22.2 MB` TSV.GZ) stay in HDFS `/genomic_output/phase1/repo/` (ignored by `.gitignore` to keep the Git repository fast); all stage metrics, normalized chromosome features, MapReduce split plans, and 10-kb analytics across the 5 target areas are versioned here as clean CSV/JSON/TXT files.",
        "",
        "## Folder Breakdown",
        "- `01_sampling_and_normalized/` — `idxstats` counts, raw `base_profile.csv`, and `[0, 1]` Min-Max `norm_profile.csv` across chromosomes",
        "- `02_rf_cost_model/` — Stage 1.2 Random Forest cost predictions (`cost_pred.csv`), feature importances, and model info",
        "- `03_partitioning/` — Stage 1.3 Greedy LPT chromosome-to-mapper assignment (`partition_lpt.csv`) and balance JSON",
        "- `04_hlpt_scheduling/` — Stage 1.4 HLPT cluster schedule (`schedule_hlpt.csv`), node hardware (`nodes.csv`), and comparison JSON",
        "- `05_mapreduce_5_regions/` — Target 5 genomic coordinates (`targets_5_regions.csv`), Static vs Adaptive splits/rmaps, and Hadoop MR job counters",
        "- `06_verification_and_analytics/` — All 670 10-kb binned windows (`window_analytics_10kb.csv`), `region_summary_5_areas.csv`, SHA-256/`samtools mpileup` concordance reports, and Snappy Parquet compression stats",
        "",
        f"Total exported files: **{len(copied_files)}**",
        "",
    ]
    with open(readme_path, "w", encoding="utf-8", newline="\n") as f:
        f.write("\n".join(lines))


def export_all(loc_dir, out_dir):
    if not os.path.isdir(loc_dir):
        raise SystemExit(f"ERROR: local p1out directory not found: {loc_dir}")

    os.makedirs(out_dir, exist_ok=True)
    exported = []
    skipped = []

    for src_rel, dst_rel, header in TSV_TO_CSV_SPECS:
        cands = TSV_CANDIDATES.get(src_rel, [src_rel])
        src_path = next((os.path.join(loc_dir, c) for c in cands if os.path.exists(os.path.join(loc_dir, c))), None)
        dst_path = os.path.join(out_dir, dst_rel)
        if src_path:
            rows = convert_tsv_to_csv(src_path, dst_path, header)
            exported.append((dst_rel, f"{rows} rows"))
        else:
            skipped.append(src_rel)

    if build_5_area_summary(loc_dir, out_dir):
        exported.append(("06_verification_and_analytics/region_summary_5_areas.csv", "5-region summary"))

    for candidates, dst_rel in VERBATIM_COPY_SPECS:
        found = next((os.path.join(loc_dir, c) for c in candidates if os.path.exists(os.path.join(loc_dir, c))), None)
        if found:
            dst_path = os.path.join(out_dir, dst_rel)
            os.makedirs(os.path.dirname(dst_path), exist_ok=True)
            # Normalize line endings to LF when copying JSON/TXT
            with open(found, "r", encoding="utf-8") as fin:
                content = fin.read().replace("\r\n", "\n")
            with open(dst_path, "w", encoding="utf-8", newline="\n") as fout:
                fout.write(content)
            exported.append((dst_rel, f"{os.path.getsize(dst_path)} B"))
        else:
            skipped.append(candidates[0])

    # Keep dashboard data/phase1_verified.json synced summary info untouched; just write results README
    write_results_readme(out_dir, exported)

    print(f"Exported {len(exported)} files into {out_dir}:")
    for path_rel, detail in exported:
        print(f"  + {path_rel} ({detail})")
    if skipped:
        print(f"Skipped {len(skipped)} missing source files (run Stages 1.1-1.6 first if needed):")
        for s in skipped:
            print(f"  - {s}")


def main():
    parser = argparse.ArgumentParser(description="Export Phase 1 results into organized CSV/JSON folder.")
    parser.add_argument("--loc", default=os.path.expanduser("~/genomic_data/p1out"), help="Local p1out directory.")
    parser.add_argument("--out", required=True, help="Output directory (e.g. Phase1/results).")
    args = parser.parse_args()
    export_all(args.loc, args.out)


if __name__ == "__main__":
    main()
