# Sampling-Assisted Adaptive Genomic Partitioning & Heterogeneity-Aware HLPT Scheduling for Exact BAM Coverage Computation

Distributed Next-Generation Sequencing (NGS) **Phase 1 (`BaseProfiler`)** implementation on a **multi-node Apache Hadoop 3.3.6 / YARN** cluster, extending **Samaddar, Sinha, & De (*IEEE/ACM TCBB*, 2019)** with sampling-assisted adaptive genomic partitioning, Random Forest cost estimation, heterogeneity-aware HLPT scheduling, `samtools mpileup` ground-truth verification, and Snappy-compressed columnar Parquet storage.

> **Current Repository Scope:** Phase 1 (`BaseProfiler` + Adaptive & HLPT Extensions) is **implemented, executed on a real 3-node GCP Hadoop cluster, and 100% verified**. Phase 2 (`SeqClust`) and Phase 3 (`ContigClust`) will consume the Phase 1 HDFS repository in upcoming updates.

---

## Architecture Overview

```text
RAW BAM + BAI (HDFS /genomic_input/)
   │
   ├─► Stage 1.1 (p11.sh): samtools idxstats + 2% stratified sampling (-F 0x400 -q 20) + Min-Max normalization
   ├─► Stage 1.2 (p12.sh): Random Forest Regressor (100 trees, depth=4, 5-fold CV) -> cost_pred.tsv
   ├─► Stage 1.3 (p13.sh): Greedy LPT Chromosome Partitioner -> partition.tsv (SF: 4.5916 -> 1.0090)
   ├─► Stage 1.4 (p14.sh): Hardware-aware HLPT Scheduler -> schedule.tsv
   │
   ├─► Stage 1.5 (p15s.sh vs. p15a.sh): Samaddar BaseProfiler on Real Hadoop 3.3.6 YARN MapReduce
   │      • Alg 1 Mapper (C + Python fallback): JP Phred binning {0..3}, CIGAR + MD:Z:, exact [p,q] clipping
   │      • Combiner: 524,288-slot open-addressed in-mapper hash table
   │      • Alg 2 Partitioner: Custom Java BucketPartitioner (Static [p,q] vs. Contiguous Adaptive + HLPT)
   │      • Grouper & Alg 3 Reducer (Python): All 13 Samaddar per-base metrics + aligned_cov + gc_pct
   │
   └─► Stage 1.6 (p16.sh): Streaming O(1)-RAM 3-Way Verification + Reusable HDFS Repository
          • 100.0% Static == Adaptive (SHA-256 identical) & 100.0% samtools mpileup match (0 discrepancy)
          • Columnar Parquet (Snappy, 7.06x compression) + TSV.GZ + 10-kb Fig. 7 Window Analytics
```

### What Phase 1 Solves vs. Samaddar et al. (2019)
1. **Genomic Workload Skew:** Samaddar's original *BaseProfiler* Algorithm 2 divides coordinates into uniform `[p, q]` intervals, leaving sparse centromeric splits nearly idle while high-depth hotspots (e.g., `MT` or CNV regions) bottleneck reducers as stragglers.
2. **Exact Base-Level Profiling Preserved:** Sampling (`<2%`, Cochran 1977 validated) is used **strictly for cost estimation & boundary planning**; final base coverage and all **13 Samaddar Algorithm 3 statistics** are computed over **100% of filtered alignments** (`-F 0x704 -q 20`) inside Hadoop MapReduce.
3. **Reusable Columnar Profile:** Stores verified Phase 1 `<K1R, V1R>` outputs in HDFS using **Columnar Parquet + Snappy compression** (`7.06x` compression vs. raw TSV) for downstream Phase 2 (`SeqClust`) and Phase 3 (`ContigClust`).

---

## Repository Structure

```text
.
├── index.html                # Interactive Phase 1 Telemetry Dashboard (Vercel-ready)
├── vercel.json               # Static hosting configuration for Vercel
├── assets/
│   ├── app.js                # Dashboard charts, YARN replay, Cochran/HLPT/JP calculators & TSV loader
│   └── styles.css            # Dark research UI styling
├── data/
│   └── phase1_verified.json  # Measured 3-node GCP Hadoop 3.3.6 Phase 1 benchmark metrics
├── dl.sh                     # Parallel aria2c downloader (1000 Genomes AWS S3 BAM/BAI -> HDFS)
├── README.md
└── Phase1/
    ├── p11.sh                      # Stage 1.1 runner -> calls src/s1_sampler.py
    ├── p12.sh                      # Stage 1.2 runner -> calls src/s2_rf_cost.py
    ├── p13.sh                      # Stage 1.3 runner -> calls src/s3_partitioner.py
    ├── p14.sh                      # Stage 1.4 runner -> calls src/s4_hlpt_scheduler.py
    ├── p15a.sh                     # Stage 1.5A runner -> calls mr/mr_common.sh (Adaptive + HLPT)
    ├── p15s.sh                     # Stage 1.5S runner -> calls mr/mr_common.sh (Static Samaddar Alg 2)
    ├── p16.sh                      # Stage 1.6 runner -> calls src/s6_verify.py & src/s6_parquet.py
    ├── compare_notes.txt           # Evaluation metrics & viva reference notes
    ├── src/                        # Modular Python stage logic (Stages 1.1–1.4 & 1.6)
    │   ├── s1_sampler.py           # Stage 1.1: idxstats + 2% -F 0x400 -q 20 sampling + Min-Max features
    │   ├── s2_rf_cost.py           # Stage 1.2: Random Forest cost regressor (100 trees, depth=4, 5-fold CV)
    │   ├── s3_partitioner.py       # Stage 1.3: Greedy LPT chromosome partitioner + balance metrics
    │   ├── s4_hlpt_scheduler.py    # Stage 1.4: HLPT heterogeneous node scheduler
    │   ├── s6_verify.py            # Stage 1.6: Streaming O(1)-RAM 3-way match, Alg 3 invariants, Fig 7 windows
    │   └── s6_parquet.py           # Stage 1.6: Chunked Snappy Columnar Parquet repository builder
    └── mr/                         # Shared Stage 1.5 Hadoop MapReduce modules
        ├── BucketPartitioner.java  # Samaddar Alg 2 custom Hadoop Partitioner (samaddar.BucketPartitioner)
        ├── build_mr.sh             # Incremental javac -> p1_part.jar & gcc -O3 -> p1_map builder
        ├── mr_common.sh            # Shared slave sync, split planning dispatch & Hadoop Streaming driver
        ├── p1_map.c                # Samaddar Alg 1 C Mapper + 524k-slot open-addressed In-Memory Combiner
        ├── p1_map.py               # Exact Python fallback twin of p1_map.c
        ├── p1_map_run.sh           # Mapper entrypoint (runs compiled p1_map or p1_map.py fallback)
        ├── p1_red.py               # Samaddar Grouper & Algorithm 3 18-column Reducer
        └── split_utils.py          # Static uniform vs Adaptive bedcov+HLPT split planner & metrics aggregator
```

---

## Cluster & Dataset Setup

- **Dataset:** 1000 Genomes Project Phase 3 (`NA12878.mapped.ILLUMINA.bwa.CEU.low_coverage.20121211.bam` — **15.1 GB BAM + 8.4 MB `.bai`** in HDFS `/genomic_input/`)
- **Hadoop Cluster (GCP):** 3 nodes (`hadoop-master`, `hadoop-slave1`, `hadoop-slave2`), `2 vCPUs`, `3913 MB RAM`, `146 GB` disk per node (`Hadoop 3.3.6` YARN, `replication=2`, `4` worker cores across slaves)
- **Samaddar `BaseProfiler` Implementation (`Phase1/mr/` invoked via `Phase1/p15a.sh` & `Phase1/p15s.sh`):**
  - **Algorithm 1 (`Phase1/mr/p1_map.c` + `p1_map.py` fallback):** Isolates per-base records `(ref_id, pos, sample_id)`, computes Joint Probability $JP = 10^{-\text{seqQual}/10} \times 10^{-\text{mapQual}/10}$ discretized into Phred bins `{0, 1, 2, 3}`, classifies CIGAR + `MD:Z:` operations (`match`, `mismatch`, `deletion`, `insertion`), and enforces exact `[r_start, r_end]` boundary clipping to avoid boundary double-counting.
  - **Combiner (`Phase1/mr/p1_map.c`):** In-memory open-addressed hash table (`524,288` slots) aggregating identical `<K1C, V1C>` keys prior to shuffle.
  - **Algorithm 2 (`Phase1/mr/BucketPartitioner.java` + `split_utils.py`):** Custom Hadoop `Partitioner` routing keys either by uniform `[p, q]` intervals (`p15s.sh`) or contiguous prefix-sum `bedcov` + HLPT buckets (`p15a.sh`).
  - **Grouper & Algorithm 3 (`Phase1/mr/p1_red.py`):** Emits all **13 Samaddar per-base metrics** (`base_cov`, `A/T/C/G`, `cigar_match/mismatch/del/ins`, `qual0..3`) plus `aligned_cov` and `gc_pct`.

---

## Verified Experimental Results (Real GCP Hadoop 3.3.6 Cluster)

### 1. Stage 1.3 Chromosome-Level Partitioning (`Phase1/p13.sh`, 6 Mappers)
| Metric | Static Baseline | Adaptive (LPT) | Improvement |
|---|---:|---:|---:|
| **Straggler Factor** | `4.5916` | `1.0090` | **78.0% reduction** |
| **Load Imbalance (%)** | `459.1%` | `1.2%` | **99.7% reduction** |

### 2. Real Hadoop MapReduce A/B Execution (`p15s.sh` vs. `p15a.sh`) & Verification (`p16.sh`)
*Benchmark workload (`bench`): `chr1:2M-3.5M` (incl. Samaddar Fig. 7 `2.1M-3.1M` CNV region), `chr1:121M-123M/124M` centromere, `chr20:1M-3.5M`, `chr22:16M-18.5M`, and `MT:1-16569` across 8 Mappers / 4 Reducers.*

| Metric | Static (Samaddar Alg 2) | Adaptive + HLPT (Ours) | Result |
|---|---:|---:|---|
| **Output Rows (`<K1R, V1R>`)** | `5,939,854` | `5,939,854` | **100.0% Exact 18-Col Match** |
| **SHA-256 Bit-Identical Check** | — | — | **`True`** |
| **Samaddar Alg 3 Invariants OK** | `5,939,854 / 5,939,854` | `5,939,854 / 5,939,854` | **100.0% Valid** |
| **`samtools mpileup` Concordance** | — | `5,939,854 / 5,939,854` | **100.0% (`0 reads` max diff)** |
| **Wall-Clock Makespan** | `139.699 s` | **`125.65 s`** | **`1.1118x` Speedup** |
| **All-Maps Slot Time** | `393,929 ms` | **`330,574 ms`** | **16.1% faster Maps** |
| **All-Reduces Slot Time** | `274,703 ms` | **`217,844 ms`** | **20.7% faster Reduces** |

> *Note on `nodes.tsv` & Reducer Bytes:* All 3 GCP VMs in the current testbed are homogeneous (`2 cores, 3913 MB RAM, speed_score = 7.83`). Adaptive partitioning balances input read-depth CPU load (`samtools bedcov`), assigning ultra-high-depth `MT` (`16,569` output rows → `0.55 MB`) its own reducer slot to cut Reduce CPU time by `20.7%`, whereas low-depth autosome intervals emit wider row counts per file (`154 MB` / `149 MB`).

### 3. Columnar Storage Repository (`Phase1/p16.sh` → HDFS `/genomic_output/phase1/repo/`)
| Format | Size | Compression Ratio vs. Raw TSV |
|---|---:|---:|
| Raw TSV (`5,939,854` bases, 18 cols) | `296.10 MB` | `1.00x` |
| **Columnar Parquet (Snappy)** | **`41.93 MB`** | **`7.06x`** |
| GZIP TSV (`base_profiler_exact.tsv.gz`) | `22.20 MB` | `13.34x` |
| 10-kb Fig. 7 Window Analytics (`670` windows) | `31.2 KB` | — |

---

## Quick Start (On Configured Hadoop 3.3.6 Cluster)

```bash
# 0. Clone or pull the repository on hadoop-master
git clone https://github.com/Anas7271/adaptive-genomic-bam-hadoop.git
cd adaptive-genomic-bam-hadoop
# (Or run `git pull origin main` inside an existing clone)

# 1. Download 15.1 GB NA12878 BAM + BAI from AWS S3 and push to HDFS
bash dl.sh

# 2. Stages 1.1 - 1.4: Sampling, RF Cost Model, Partitioning & HLPT Schedule
bash Phase1/p11.sh
bash Phase1/p12.sh
bash Phase1/p13.sh
bash Phase1/p14.sh

# 3. Stage 1.5: Run Adaptive & Static BaseProfiler Hadoop MapReduce Jobs (A/B)
bash Phase1/p15a.sh    # Proposed Adaptive + HLPT -> /genomic_output/phase1/mr_adaptive/
bash Phase1/p15s.sh    # Static Baseline          -> /genomic_output/phase1/mr_static/

# 4. Stage 1.6: Exact Verification, samtools Concordance & Parquet Snappy Repo
bash Phase1/p16.sh
```

---

## Roadmap
- [x] **Phase 1:** Adaptive Sampling (`p11`), RF Cost Regressor (`p12`), Partitioning (`p13`), HLPT (`p14`), Samaddar `BaseProfiler` on Hadoop MR (`p15a`/`p15s`), Verification & Snappy Parquet Repository (`p16`)
- [x] **Web Dashboard (`index.html`):** Interactive telemetry dashboard backed by real `data/phase1_verified.json` + live `window_analytics_10kb.tsv` / `p1_final_summary.json` HDFS file loader (ready for Vercel deployment)
- [ ] **Phase 2:** `SeqClust` (Cross-sample pattern clustering consuming `/genomic_output/phase1/repo/`)
- [ ] **Phase 3:** `ContigClust` (Feature segmentation & CIGAR/GC contig repository)

---

## Reference
- S. Samaddar, R. Sinha, and R. K. De, *"A Model for Distributed Processing and Analyses of NGS Data under Map-Reduce Paradigm,"* IEEE/ACM Transactions on Computational Biology and Bioinformatics, vol. 16, no. 3, pp. 827–840, May/June 2019, DOI: [`10.1109/TCBB.2018.2816022`](https://doi.org/10.1109/TCBB.2018.2816022).
