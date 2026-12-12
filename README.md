# GenoBalance — Adaptive Genomic Partitioning, Heterogeneous YARN Scheduling & Multi-Phase BAM Analytics

**GenoBalance** is a **Final Year Group Research Project** bridging distributed Next-Generation Sequencing (NGS) base profiling on **Apache Hadoop 3.3.6 / YARN**, Cochran statistical sampling, log-space Random Forest workload modeling, heterogeneity-aware scheduling, columnar Parquet genomic storage, cross-sample sequence clustering, and regional feature contig segmentation.

> **Project Scope:** All **3 architectural phases** are implemented and tested end-to-end: **Phase 1 (`BaseProfiler` + Adaptive Partitioning & HLPT)** is verified on a real **3-node GCP Apache Hadoop 3.3.6 YARN** cluster over the 15.1 GB 1000 Genomes `NA12878` BAM alignment; **Phase 2 (`SeqClust`)** and **Phase 3 (`ContigClust`)** directly consume the verified Phase 1 18-column repository (Parquet, TSV.GZ, or TSV) and integrate with the interactive **GenoBalance Web Workbench**.

---

## System Architecture

```text
RAW BAM + BAI (HDFS /genomic_input/)
   │
   ├── PHASE 1 — Adaptive Base Profiling & Reusable Columnar Repository (Phase1/)
   │     ├─► Stage 1.1 (p11.sh): samtools idxstats + 2% Cochran-validated sampling (-F 0x704 -q 20) + Min-Max features
   │     ├─► Stage 1.2 (p12.sh): Log-space Random Forest Regressor (100 trees, 5-fold CV) -> cost_pred.tsv
   │     ├─► Stage 1.3 (p13.sh): Greedy LPT Chromosome Partitioner + Uniform-bp Baseline -> partition.tsv
   │     ├─► Stage 1.4 (p14.sh): Hardware-aware HLPT Capacity Scheduler -> schedule.tsv
   │     ├─► Stage 1.5 (p15s.sh vs. p15a.sh): Hadoop 3.3.6 YARN MapReduce Exact Base Profiler
   │     │      • Compiled C Mapper + Python fallback: exact joint-error Phred binning {qual0..qual3},
   │     │        CIGAR + MD:Z: classification, boundary-safe insertion anchoring, 524,288-slot combiner
   │     │      • Custom Java BucketPartitioner: Static uniform [p,q] vs. Contiguous bedcov prefix-sum + HLPT
   │     │      • 18-Column Reducer: (chrom, pos, sample_id) + 13 per-base metrics + aligned_cov + gc_pct
   │     └─► Stage 1.6 (p16.sh): Streaming O(1)-RAM SHA-256 + samtools mpileup Verification
   │            • 100.0% Static == Adaptive (bit-identical) & 100.0% mpileup concordance (0 reads diff)
   │            • Columnar Parquet archive (Snappy default / ZSTD option, 7.06x compression) + 10-kb window analytics
   │
   ├── PHASE 2 — SeqClust Cross-Sample Pattern Clustering (Phase2/)
   │     └─► Stage 2.1 (p21.sh / src/seqclust.py):
   │            • Streaming active-mask sweep-line clustering across multi-sample Phase 1 profiles
   │            • Arbitrary-precision hex & RLE sample membership bitmaps
   │            • Balanced Augmented Interval-Tree Index (O(log N + k) range + min-sample queries)
   │
   └── PHASE 3 — ContigClust Feature-Based Contig Segmentation (Phase3/)
         └─► Stage 3.1 (p31.sh / src/contigclust.py):
                • Regional sliding-window GC% + CIGAR / quality 6-class (+ UNCOVERED) classification
                • Single-pass strictly disjoint contig segmentation per (sample_id, chrom)
                • Multilevel B+-style block + interval index for pruned locus & class queries
```

### Core Research Contributions
1. **Eliminating Genomic Skew Without Sacrificing Exactness:** Uniform genomic coordinate slicing wastes cluster slots on sparse centromeric intervals while dense loci (e.g., `MT` or CNV spikes) bottleneck reducers as stragglers. GenoBalance uses a **2% Cochran-validated sample** (`-F 0x704 -q 20`) strictly for cost modeling and contiguous prefix-sum split planning, then executes **100% exact per-base profiling** across every filtered read in Hadoop MapReduce.
2. **Exact Joint-Error Quality & Boundary-Safe Alignment Profiling:** Both the compiled C mapper (`Phase1/mr/p1_map.c`) and its Python twin (`Phase1/mr/p1_map.py`) compute exact joint-error probability $P_{\text{err}} = 1 - (1 - 10^{-Q_{\text{seq}}/10})(1 - 10^{-Q_{\text{map}}/10})$ mapped to $Q_{\text{joint}} = -10\log_{10}(P_{\text{err}})$ into discrete quality bins `qual0..qual3`, with left-anchored insertion coordinates so arbitrary split boundaries remain bit-identical.
3. **Unified 3-Phase Genomic Analytics Warehouse:** Rather than discarding intermediate MapReduce outputs, Phase 1 persists verified 18-column profiles in compressed columnar Parquet (`7.06x` reduction vs. raw TSV) that directly power Phase 2 (`SeqClust`) cohort sharing discovery and Phase 3 (`ContigClust`) regional feature segmentation.

---

## Repository Structure

```text
.
├── index.html                        # Interactive GenoBalance Web Workbench (light editorial full-width UI)
├── vercel.json                       # Hardened static hosting headers (CSP, Permissions-Policy, Cache-Control)
├── .vercelignore                     # Excludes cluster scripts, tests, CI, and source pipelines from web deploys
├── .gitignore                        # Ignores large genomic binaries, build artifacts, and local output dirs
├── .gitattributes                    # Enforces LF line endings across scripts, source code, and web assets
├── dl.sh                             # Parallel aria2c downloader (1000 Genomes AWS S3 BAM/BAI -> HDFS)
├── README.md
├── .github/
│   └── workflows/
│       └── ci.yml                    # GitHub Actions CI: C compile (-Werror), JS check, JSON check & pytest
├── assets/
│   ├── app.js                        # Interactive charts, YARN replay, calculators, Sandbox, Phase 2/3 & importer
│   └── styles.css                    # Light editorial full-width workbench styling
├── data/
│   └── phase1_verified.json          # Verified 3-node GCP Hadoop 3.3.6 telemetry & HDFS storage records
├── Phase1/
│   ├── p11.sh                        # Stage 1.1 runner -> src/s1_sampler.py
│   ├── p12.sh                        # Stage 1.2 runner -> src/s2_rf_cost.py
│   ├── p13.sh                        # Stage 1.3 runner -> src/s3_partitioner.py
│   ├── p14.sh                        # Stage 1.4 runner -> src/s4_hlpt_scheduler.py
│   ├── p15a.sh                       # Stage 1.5A runner -> mr/mr_common.sh (Adaptive + HLPT)
│   ├── p15s.sh                       # Stage 1.5S runner -> mr/mr_common.sh (Static Uniform Baseline)
│   ├── p16.sh                        # Stage 1.6 runner -> src/s6_verify.py & src/s6_parquet.py
│   ├── export_results.sh             # Exports CSVs, normalized tables & 5-region analytics -> results/
│   ├── src/
│   │   ├── s1_sampler.py             # Stage 1.1: idxstats + 2% Cochran-validated sampling + Min-Max features
│   │   ├── s2_rf_cost.py             # Stage 1.2: Log-space Random Forest cost regressor (5-fold CV)
│   │   ├── s3_partitioner.py         # Stage 1.3: Greedy LPT chromosome partitioner + uniform-bp comparison
│   │   ├── s4_hlpt_scheduler.py      # Stage 1.4: HLPT heterogeneous node capacity scheduler
│   │   ├── s6_verify.py              # Stage 1.6: Streaming O(1)-RAM SHA-256, invariants, mpileup & 10-kb windows
│   │   ├── s6_parquet.py             # Stage 1.6: Chunked Snappy/ZSTD Columnar Parquet repository builder
│   │   └── export_results.py         # RFC-4180 CSV converter & 5-region analytics organizer
│   └── mr/
│       ├── BucketPartitioner.java    # Custom Hadoop Partitioner routing static or adaptive+HLPT buckets
│       ├── build_mr.sh               # Incremental javac -> p1_part.jar & gcc -O3 -> p1_map builder
│       ├── mr_common.sh              # Worker sync, split planning dispatch & Hadoop Streaming driver
│       ├── p1_map.c                  # High-speed C Mapper + 524,288-slot open-addressed in-memory combiner
│       ├── p1_map.py                 # Exact Python fallback twin of p1_map.c
│       ├── p1_map_run.sh             # Mapper entrypoint (runs compiled p1_map or Python fallback)
│       ├── p1_red.py                 # 18-column per-base Reducer (13 core metrics + aligned_cov + gc_pct)
│       └── split_utils.py            # Static uniform vs. Adaptive bedcov prefix-sum + HLPT planner & metrics
├── Phase2/
│   ├── p21.sh                        # Phase 2 runner -> HDFS/local Phase 1 repo -> src/seqclust.py -> HDFS
│   └── src/
│       └── seqclust.py               # SeqClust: streaming sweep-line clustering, hex/RLE bitmaps, interval tree
├── Phase3/
│   ├── p31.sh                        # Phase 3 runner -> HDFS/local Phase 1 repo -> src/contigclust.py -> HDFS
│   └── src/
│       └── contigclust.py            # ContigClust: regional GC%/CIGAR 6-class (+ UNCOVERED) contigs & block index
└── tests/
    ├── test_phase1_mr.py             # Phase 1 MapReduce unit tests & C-vs-Python parity suite
    ├── test_phase1_stages.py         # Phase 1 Stages 1.1–1.4 & 1.6 unit and invariant tests
    ├── test_phase2_phase3.py         # Phase 2 SeqClust & Phase 3 ContigClust unit & query tests
    └── test_e2e_pipeline.py          # End-to-end cross-phase integration test (SAM -> P1 -> Verify -> P2 -> P3)
```

---

## Verified Experimental Results (3-Node GCP Hadoop 3.3.6 Cluster)

### Cluster & Benchmark Dataset
- **Dataset:** 1000 Genomes Project Phase 3 (`NA12878.mapped.ILLUMINA.bwa.CEU.low_coverage.20121211.bam` — **15.1 GB BAM + 8.4 MB `.bai`**, **327.0 MB** 2% filtered sample `-F 0x704 -q 20 -s 42.02`).
- **Cluster:** 3 GCP VMs (`hadoop-master`, `hadoop-slave1`, `hadoop-slave2`), `2 vCPUs`, `3913 MB RAM`, `146 GB` disk per node (`Apache Hadoop 3.3.6` YARN, `replication=2`, `4` worker cores, `speed_score = 7.83`).

### 1. Stage 1.3 Chromosome-Level Partitioning (`Phase1/p13.sh`, 6 Mappers)
| Metric | Static Baseline | Adaptive (LPT) | Improvement |
|---|---:|---:|---:|
| **Straggler Factor** | `4.5916` | `1.0090` | **78.0% reduction** |
| **Load Imbalance (%)** | `459.1%` | `1.2%` | **99.7% reduction** |

### 2. Real Hadoop MapReduce A/B Benchmark (`p15s.sh` vs. `p15a.sh`) & Verification (`p16.sh`)
*Benchmark workload (`bench`): `chr1:2M-3.5M` (incl. `2.1M-3.1M` CNV region), `chr1:121M-124M` centromere skew, `chr20:1M-3.5M`, `chr22:16M-18.5M`, and `MT:1-16569` across 8 Mappers / 4 Reducers.*

| Metric | Static Uniform Baseline | Adaptive + HLPT (GenoBalance) | Measured Result |
|---|---:|---:|---|
| **Output Rows (`<K1R, V1R>`)** | `5,939,854` | `5,939,854` | **100.0% Exact 18-Col Match** |
| **SHA-256 Bit-Identical Check** | — | — | **`True`** |
| **Per-Base Conservation Invariants** | `5,939,854 / 5,939,854` | `5,939,854 / 5,939,854` | **100.0% Valid** |
| **`samtools mpileup` Ground Truth** | — | `5,939,854 / 5,939,854` | **100.0% (`0 reads` max diff)** |
| **Wall-Clock Makespan** | `139.699 s` | **`125.65 s`** | **`1.1118x` Speedup (`-10.06%`)** |
| **All-Maps Occupied Slot Time** | `393,929 ms` | **`330,574 ms`** | **`-16.08%` Map Slot Time** |
| **All-Reduces Occupied Slot Time** | `274,703 ms` | **`217,844 ms`** | **`-20.70%` Reduce Slot Time** |

> *Reducer Output Distribution Note:* All 3 GCP VMs in the verified cluster are homogeneous (`speed_score = 7.83`). Adaptive partitioning balances read-depth CPU cost via `samtools bedcov`, isolating ultra-dense mitochondrial DNA (`MT`, `16,569` rows → `0.53 MiB` reducer output) on a dedicated reducer slot to cut Reduce slot time by `20.70%`, while sparse autosomal intervals emit wider row counts (`147.35 MiB` / `142.80 MiB`).

### 3. Columnar Storage Repository (`Phase1/p16.sh` → HDFS `/genomic_output/phase1/repo/`)
| Format | Size | Compression Ratio vs. Raw TSV |
|---|---:|---:|
| Raw Base Profile TSV (`5,939,854` rows, 18 cols) | `296.10 MB` | `1.00x` |
| **Columnar Parquet (Snappy default / ZSTD optional)** | **`41.93 MB`** | **`7.06x`** |
| GZIP TSV (`base_profiler_exact.tsv.gz`) | `22.20 MB` | `13.34x` |
| 10-kb Window Analytics (`670` windows) | `31.2 KB` | — |

---

## Interactive Web Workbench

The static **GenoBalance Web Workbench** (`index.html`, `assets/`, `data/`) provides a light editorial, full-width interface with seven focused views:
1. **Cluster & MapReduce Telemetry:** Verified KPI cards, 3-node GCP hardware cards, A/B MapReduce benchmark table & chart, animated YARN slot replay, and HDFS reducer output distribution.
2. **Sampling & Partitioning (Stages 1.1–1.4):** Stage 1.3 LPT bucket balance, BAM index probe table, and interactive Cochran sample-size, HLPT heterogeneous what-if, and exact Joint-Error Phred calculators.
3. **Base Profiler & Storage:** Complete 18-column profile schema, Snappy Parquet compression comparison, and interactive dual-axis 10-kb read-depth / GC% window viewer.
4. **Live Genomic Partitioning Sandbox:** Client-side `.sam` alignment and genomic depth TSV uploader comparing uniform slicing against GenoBalance prefix-sum load packing.
5. **Phase 2 · `SeqClust`:** Cross-sample shared pattern explorer with hex/RLE bitmaps, sample-overlap filters, and interval-tree range inspection.
6. **Phase 3 · `ContigClust`:** Interactive feature-segmented contig track (`CONSERVED_MATCH`, `HIGH_GC_CONSERVED`, `VARIANT_MISMATCH_RICH`, `INDEL_ENRICHED`, `LOW_QUALITY_COMPLEX`, `MIXED_FEATURE`, `UNCOVERED`) and locus table.
7. **Research Gap & 3-Phase Roadmap:** Full methodology synthesis and live **Phase 1–3 JSON / TSV file importer** (`p1_final_summary.json`, `window_analytics_10kb.tsv`, `p2_seqclust_summary.json`, `seqclust_patterns.tsv`, `p3_contigclust_summary.json`, `contigclust_contigs.tsv`).

---

## Quick Start

### 1. Run the Interactive Web Workbench Locally
```bash
python -m http.server 8000
# Open http://localhost:8000 in your browser
```

### 2. Run the Automated Test Suite (`pytest`)
```bash
pip install pytest numpy pandas scikit-learn pyarrow
python -m pytest -p no:anyio tests/ -v
```

### 3. Run the Full 3-Phase Pipeline on an Apache Hadoop 3.3.6 YARN Cluster
```bash
# 0. Clone the repository on the cluster head node
git clone <repository-url>
cd adaptive-genomic-bam-hadoop

# 1. Download the 15.1 GB NA12878 BAM + BAI and stage in HDFS
bash dl.sh

# 2. Phase 1 — Stages 1.1–1.4: Sampling, RF Cost Model, LPT Partitioning & HLPT Schedule
bash Phase1/p11.sh
bash Phase1/p12.sh
bash Phase1/p13.sh
bash Phase1/p14.sh

# 3. Phase 1 — Stage 1.5: Run Adaptive+HLPT & Static Baseline MapReduce Jobs (A/B)
bash Phase1/p15a.sh    # Adaptive + HLPT -> /genomic_output/phase1/mr_adaptive/
bash Phase1/p15s.sh    # Static Baseline -> /genomic_output/phase1/mr_static/

# 4. Phase 1 — Stage 1.6: Strict Verification, mpileup Concordance & Parquet Repository
bash Phase1/p16.sh

# 5. Phase 2 — SeqClust Cross-Sample Pattern Clustering & Interval Indexing
bash Phase2/p21.sh

# 6. Phase 3 — ContigClust Regional Feature Segmentation & Multilevel Indexing
bash Phase3/p31.sh
```

---

## Academic References

- H. Li, B. Handsaker, A. Wysoker, T. Fennell, J. Ruan, N. Homer, G. Marth, G. Abecasis, R. Durbin, and 1000 Genome Project Data Processing Subgroup, *"The Sequence Alignment/Map format and SAMtools,"* *Bioinformatics*, vol. 25, no. 16, pp. 2078–2079, Aug. 2009.
- J. Dean and S. Ghemawat, *"MapReduce: Simplified Data Processing on Large Clusters,"* *Communications of the ACM*, vol. 51, no. 1, pp. 107–113, Jan. 2008.
- W. G. Cochran, *Sampling Techniques*, 3rd ed., New York, NY, USA: John Wiley & Sons, 1977.
- L. Breiman, *"Random Forests,"* *Machine Learning*, vol. 45, no. 1, pp. 5–32, Oct. 2001.
- R. L. Graham, *"Bounds on Multiprocessing Timing Anomalies,"* *SIAM Journal on Applied Mathematics*, vol. 17, no. 2, pp. 416–429, Mar. 1969.
- S. Samaddar, R. Sinha, and R. K. De, *"A Model for Distributed Processing and Analyses of NGS Data under Map-Reduce Paradigm,"* *IEEE/ACM Transactions on Computational Biology and Bioinformatics*, vol. 16, no. 3, pp. 827–840, May/June 2019.
- The 1000 Genomes Project Consortium, *"A global reference for human genetic variation,"* *Nature*, vol. 526, pp. 68–74, Oct. 2015.
