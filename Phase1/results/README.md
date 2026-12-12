# Phase 1 Verified Results & Exported CSV Dataset

Generated automatically by `Phase1/export_results.sh` (`Phase1/src/export_results.py`) from the 3-node GCP Hadoop 3.3.6 run on **NA12878**.

> **Note:** Raw 5.94M-row per-base outputs (`296 MB` TSV / `41.9 MB` Parquet / `22.2 MB` TSV.GZ) stay in HDFS `/genomic_output/phase1/repo/` (ignored by `.gitignore` to keep the Git repository fast); all stage metrics, normalized chromosome features, MapReduce split plans, and 10-kb analytics across the 5 target areas are versioned here as clean CSV/JSON/TXT files.

## Folder Breakdown
- `01_sampling_and_normalized/` — `idxstats` counts, raw `base_profile.csv`, and `[0, 1]` Min-Max `norm_profile.csv` across chromosomes
- `02_rf_cost_model/` — Stage 1.2 Random Forest cost predictions (`cost_pred.csv`), feature importances, and model info
- `03_partitioning/` — Stage 1.3 Greedy LPT chromosome-to-mapper assignment (`partition_lpt.csv`) and balance JSON
- `04_hlpt_scheduling/` — Stage 1.4 HLPT cluster schedule (`schedule_hlpt.csv`), node hardware (`nodes.csv`), and comparison JSON
- `05_mapreduce_5_regions/` — Target 5 genomic coordinates (`targets_5_regions.csv`), Static vs Adaptive splits/rmaps, and Hadoop MR job counters
- `06_verification_and_analytics/` — All 670 10-kb binned windows (`window_analytics_10kb.csv`), `region_summary_5_areas.csv`, SHA-256/`samtools mpileup` concordance reports, and Snappy Parquet compression stats

Total exported files: **25**
