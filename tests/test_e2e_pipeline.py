#!/usr/bin/env python3
"""
tests/test_e2e_pipeline.py — End-to-End Cross-Phase Integration Suite for GenoBalance.

Exercises the complete multi-stage genomic analytics pipeline in an isolated
`tmp_path` without requiring `samtools` or a live Hadoop cluster:
  1. Synthetic multi-sample SAM alignments (S1, S2, S3 over chr1:1..120) with
     SNPs, a high-GC depth hotspot, deletions, low-quality reads, an uncovered
     gap, and a trailing insertion (`10M2I`) right on a static split boundary.
  2. Real Phase 1 MapReduce execution (`p1_map.py` + `split_utils.py` + `p1_red.py`)
     comparing Static uniform splits vs. Adaptive prefix-sum splits for exact
     byte-identical 18-column `<K1R, V1R>` profiles.
  3. Real Stage 1.6 verification (`s6_verify.py`) under both
     `--strict --allow-missing-gt` and `--strict` with an independent
     `mpileup_gt.tsv` ground-truth oracle, checking `p1_final_summary.json` and
     the 10-column `window_analytics_10kb.tsv`.
  4. Real Phase 2 (`Phase2/src/seqclust.py`) cross-sample clustering &
     interval-tree indexing directly on the Phase 1 multi-sample output.
  5. Real Phase 3 (`Phase3/src/contigclust.py`) regional feature segmentation
     & multilevel indexing directly on the Phase 1 output, verifying strictly
     disjoint contigs and multi-class discovery.
  6. Full Stage 1.1 -> 1.2 -> 1.3 -> 1.4 planning chain (`s1_sampler`,
     `s2_rf_cost`, `s3_partitioner`, `s4_hlpt_scheduler`) verifying end-to-end
     schema compatibility across planning stages.
"""

from __future__ import annotations

from collections import defaultdict
import csv
import hashlib
import importlib.util
import json
from pathlib import Path
import re
import subprocess
import sys
from types import SimpleNamespace
from typing import Dict, List, Sequence, Tuple

import pytest

REPO_ROOT = Path(__file__).resolve().parents[1]
PHASE1_SRC = REPO_ROOT / "Phase1" / "src"
PHASE1_MR = REPO_ROOT / "Phase1" / "mr"
PHASE2_SRC = REPO_ROOT / "Phase2" / "src"
PHASE3_SRC = REPO_ROOT / "Phase3" / "src"

S6_VERIFY_SCRIPT = PHASE1_SRC / "s6_verify.py"
P1_MAP_SCRIPT = PHASE1_MR / "p1_map.py"
P1_RED_SCRIPT = PHASE1_MR / "p1_red.py"


def _load_module(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, str(path))
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


split_utils = _load_module("e2e_split_utils", PHASE1_MR / "split_utils.py")
s1_sampler = _load_module("e2e_s1_sampler", PHASE1_SRC / "s1_sampler.py")
s2_rf_cost = _load_module("e2e_s2_rf_cost", PHASE1_SRC / "s2_rf_cost.py")
s3_partitioner = _load_module("e2e_s3_partitioner", PHASE1_SRC / "s3_partitioner.py")
s4_hlpt_scheduler = _load_module("e2e_s4_hlpt_scheduler", PHASE1_SRC / "s4_hlpt_scheduler.py")
seqclust = _load_module("e2e_seqclust", PHASE2_SRC / "seqclust.py")
contigclust = _load_module("e2e_contigclust", PHASE3_SRC / "contigclust.py")

CIGAR_RE = re.compile(r"(\d+)([MIDNSHP=X])")


# ---------------------------------------------------------------------------
# Synthetic Multi-Sample SAM Builder & Independent Ground-Truth Oracle
# ---------------------------------------------------------------------------


def _make_sam_line(
    qname: str,
    rname: str,
    pos: int,
    mapq: int,
    cigar: str,
    seq: str,
    qual: str,
    md_tag: str,
    flag: int = 0,
) -> str:
    query_len = sum(int(n) for n, op in CIGAR_RE.findall(cigar) if op in ("M", "=", "X", "I", "S"))
    assert query_len == len(seq) == len(qual), (
        f"Inconsistent synthetic SAM read {qname}: cigar query_len={query_len}, "
        f"len(seq)={len(seq)}, len(qual)={len(qual)}"
    )
    cols = [
        qname,
        str(flag),
        rname,
        str(pos),
        str(mapq),
        cigar,
        "*",
        "0",
        "0",
        seq,
        qual,
        f"MD:Z:{md_tag}",
    ]
    return "\t".join(cols)


def _sam_ref_span(sam_line: str) -> Tuple[str, int, int]:
    cols = sam_line.split("\t")
    rname = cols[2]
    start = int(cols[3])
    ref_len = sum(int(n) for n, op in CIGAR_RE.findall(cols[5]) if op in ("M", "=", "X", "D", "N"))
    return rname, start, start + max(1, ref_len) - 1


def _build_synthetic_cohort_sam() -> Dict[str, List[str]]:
    """
    Generate realistic multi-sample SAM alignments for S1, S2, S3 over chr1:1..120:
      - 1..30    : Conserved AT-rich block across S1/S2/S3 (6x) -> CONSERVED_MATCH + 3-sample pattern
      - 31..40   : S1 has 10M2I trailing insertion right on static split boundary 40|41 (4x);
                   S2/S3 have 10M (4x)
      - 41..60   : S1 & S2 share 8-bp SNP cluster at 45..52 (6x) -> VARIANT_MISMATCH_RICH + 2-sample pattern;
                   S3 matches reference (6x)
      - 61..90   : High-GC (100% GC) high-depth hotspot across S1/S2/S3 (20x) -> HIGH_GC_CONSERVED
                   and strong workload skew driving distinct Adaptive prefix-sum split boundaries
      - 91..105  : Indel cluster with 3-bp deletions at 96..98 (4x 5M3D7M + 2x 15M) -> INDEL_ENRICHED
      - 106..110 : Uncovered 5-bp gap across all samples
      - 111..120 : Low-quality reads (MAPQ=10, seqQ=3) across S1/S2/S3 (5x) -> LOW_QUALITY_COMPLEX
    """
    samples = ("S1", "S2", "S3")
    reads_by_sample: Dict[str, List[str]] = {s: [] for s in samples}
    rid = 0

    def add_reads(sample: str, count: int, pos: int, mapq: int, cigar: str, seq: str, qual: str, md: str):
        nonlocal rid
        for _ in range(count):
            rid += 1
            reads_by_sample[sample].append(
                _make_sam_line(f"{sample}_R{rid:04d}", "chr1", pos, mapq, cigar, seq, qual, md)
            )

    # 1..30: Conserved AT-rich match
    seq_1_30 = "AATTAATTAATTAATTAATTAATTAATTAA"
    for s in samples:
        add_reads(s, 6, 1, 60, "30M", seq_1_30, "I" * 30, "30")

    # 31..40: Trailing 2I right at split boundary 40 | 41 in S1
    add_reads("S1", 4, 31, 60, "10M2I", "AATTAATTAAAA", "I" * 12, "10")
    for s in ("S2", "S3"):
        add_reads(s, 4, 31, 60, "10M", "AATTAATTAA", "I" * 10, "10")

    # 41..60: Shared SNP cluster (45..52) in S1 & S2; reference in S3
    seq_41_60_alt = "AATTTTTTTTTTTTAATTAA"
    seq_41_60_ref = "AATTAAAAAAAATTAATTAA"
    for s in ("S1", "S2"):
        add_reads(s, 6, 41, 60, "20M", seq_41_60_alt, "I" * 20, "4A0A0A0A0A0A0A0A8")
    add_reads("S3", 6, 41, 60, "20M", seq_41_60_ref, "I" * 20, "20")

    # 61..90: High-GC (100%) high-depth (20x) hotspot
    seq_61_90_gc = "GCGCGCGCGCGCGCGCGCGCGCGCGCGCGC"
    for s in samples:
        add_reads(s, 20, 61, 60, "30M", seq_61_90_gc, "I" * 30, "30")

    # 91..105: Deletion cluster at 96..98 (4x 5M3D7M + 2x 15M)
    for s in samples:
        add_reads(s, 4, 91, 60, "5M3D7M", "AATTATTAATTA", "I" * 12, "5^AAA7")
        add_reads(s, 2, 91, 60, "15M", "AATTAAAATTAATTA", "I" * 15, "15")

    # 106..110: Intentionally uncovered 5-bp gap

    # 111..120: Low-quality reads (MAPQ=10, seqQ=3 -> '$' -> qual0)
    for s in samples:
        add_reads(s, 5, 111, 10, "10M", "AATTAATTAA", "$" * 10, "10")

    return reads_by_sample


def _compute_independent_mpileup_gt(
    reads_by_sample: Dict[str, List[str]],
) -> List[Tuple[str, int, int]]:
    """Compute exact per-(chrom, pos) reference-aligned depth (M+X+D) across all samples."""
    depths: Dict[Tuple[str, int], int] = defaultdict(int)
    for reads in reads_by_sample.values():
        for line in reads:
            cols = line.split("\t")
            chrom = cols[2]
            ref_pos = int(cols[3])
            for n_str, op in CIGAR_RE.findall(cols[5]):
                oplen = int(n_str)
                if op in ("M", "=", "X", "D"):
                    for offset in range(oplen):
                        depths[(chrom, ref_pos + offset)] += 1
                    ref_pos += oplen
                elif op == "N":
                    ref_pos += oplen
    return [(c, p, d) for (c, p), d in sorted(depths.items(), key=lambda kv: (kv[0][0], kv[0][1])) if d > 0]


def _write_rmap(path: Path, red_splits: Sequence[Sequence[Tuple[str, int, int]]]) -> None:
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("chrom\tstart\tend\tred_id\n")
        for rid, regs in enumerate(red_splits):
            for chrom, start, end in regs:
                fh.write(f"{chrom}\t{start}\t{end}\t{rid}\n")


def _run_mr_simulation(
    reads_by_sample: Dict[str, List[str]],
    map_splits: Sequence[Sequence[Tuple[str, int, int]]],
    red_splits: Sequence[Sequence[Tuple[str, int, int]]],
    work_dir: Path,
    tag: str,
) -> Path:
    """
    Execute real `Phase1/mr/p1_map.py --test-sam` + reducer partitioning +
    `Phase1/mr/p1_red.py` mirroring Hadoop Streaming + Stage 1.6 merge sort.
    """
    rmap_path = work_dir / f"rmap_{tag}.tsv"
    _write_rmap(rmap_path, red_splits)

    # Map phase: simulate `samtools view` overlap fetch per split interval
    by_reducer: Dict[int, List[str]] = defaultdict(list)
    for sample_id, reads in reads_by_sample.items():
        for bucket in map_splits:
            for chrom, rs, re_end in bucket:
                overlapping = []
                for line in reads:
                    r_chrom, aln_s, aln_e = _sam_ref_span(line)
                    if r_chrom == chrom and aln_s <= re_end and aln_e >= rs:
                        overlapping.append(line)
                if not overlapping:
                    continue

                proc = subprocess.run(
                    [
                        sys.executable,
                        str(P1_MAP_SCRIPT),
                        "--test-sam",
                        chrom,
                        str(rs),
                        str(re_end),
                        sample_id,
                        str(rmap_path),
                    ],
                    input="\n".join(overlapping) + "\n",
                    capture_output=True,
                    text=True,
                    check=True,
                )
                for out_line in proc.stdout.splitlines():
                    if not out_line.strip():
                        continue
                    rid = int(out_line.split("\t", 1)[0])
                    by_reducer[rid].append(out_line)

    # Shuffle + Reduce phase: sort inside each reducer partition, pipe to p1_red.py
    reduced_rows: List[Tuple[Tuple[str, int, str], str]] = []
    for rid in sorted(by_reducer.keys()):
        sorted_records = sorted(
            by_reducer[rid],
            key=lambda ln: tuple(ln.split("\t")[:4]),
        )
        red_proc = subprocess.run(
            [sys.executable, str(P1_RED_SCRIPT)],
            input="\n".join(sorted_records) + "\n",
            capture_output=True,
            text=True,
            check=True,
        )
        for row in red_proc.stdout.splitlines():
            if not row.strip():
                continue
            cols = row.split("\t")
            assert len(cols) == 18, f"Expected 18 columns from p1_red.py, got {len(cols)}"
            reduced_rows.append(((cols[0], int(cols[1]), cols[2]), row))

    # Stage 1.6 canonical merge order: LC_ALL=C chrom, numeric pos, sample_id
    reduced_rows.sort(key=lambda item: item[0])
    out_path = work_dir / f"{tag}_all.tsv"
    with open(out_path, "w", encoding="utf-8", newline="\n") as fh:
        for _, row in reduced_rows:
            fh.write(row + "\n")
    return out_path


# ---------------------------------------------------------------------------
# Test 1: Full Cross-Phase E2E Pipeline (SAM -> Phase 1 -> Verify -> Phase 2 -> Phase 3)
# ---------------------------------------------------------------------------


def test_e2e_sam_through_phase1_verify_phase2_phase3(tmp_path):
    reads_by_sample = _build_synthetic_cohort_sam()
    gt_depths = _compute_independent_mpileup_gt(reads_by_sample)
    gt_depth_map = {(c, p): d for c, p, d in gt_depths}

    # Build Static uniform splits vs. Adaptive prefix-sum splits over chr1:1..120
    regions = [("chr1", 1, 120)]
    static_maps = split_utils.slice_uniform(regions, 3)
    static_reds = split_utils.slice_uniform(regions, 2)

    # 10-bp probe bins mimicking `samtools bedcov` on 2% sample
    probe_bins = []
    for start in range(1, 121, 10):
        end = start + 9
        weight = sum(gt_depth_map.get(("chr1", pos), 0) for pos in range(start, end + 1)) + 10
        probe_bins.append(("chr1", start, end, weight))

    adaptive_maps, _ = split_utils.contiguous_prefix_pack(probe_bins, 3)
    adaptive_reds, _ = split_utils.contiguous_prefix_pack(probe_bins, 2)

    # Confirm Static splits right on 40|41 (trailing 2I boundary) and Adaptive splits differently
    assert static_maps[0] == [("chr1", 1, 40)]
    assert adaptive_maps != static_maps
    assert adaptive_reds != static_reds

    # Execute Phase 1 MapReduce for Static and Adaptive
    mr_dir = tmp_path / "mr_run"
    mr_dir.mkdir(parents=True, exist_ok=True)
    static_tsv = _run_mr_simulation(reads_by_sample, static_maps, static_reds, mr_dir, "static")
    adaptive_tsv = _run_mr_simulation(reads_by_sample, adaptive_maps, adaptive_reds, mr_dir, "adaptive")

    # Verify byte-identical 18-column profiles across Static vs. Adaptive (incl. trailing 2I boundary!)
    static_bytes = static_tsv.read_bytes()
    adaptive_bytes = adaptive_tsv.read_bytes()
    assert len(adaptive_bytes) > 0
    assert hashlib.sha256(static_bytes).hexdigest() == hashlib.sha256(adaptive_bytes).hexdigest()
    assert static_bytes == adaptive_bytes

    # Confirm trailing 2I at S1 chr1:40 was preserved (not dropped across Static's 40|41 split)
    s1_pos40 = None
    for line in adaptive_tsv.read_text(encoding="utf-8").splitlines():
        cols = line.split("\t")
        if cols[0] == "chr1" and int(cols[1]) == 40 and cols[2] == "S1":
            s1_pos40 = cols
            break
    assert s1_pos40 is not None
    assert int(s1_pos40[11]) == 8, f"Expected 8 trailing insertion obs at chr1:40 for S1, got {s1_pos40[11]}"
    assert int(s1_pos40[16]) == 4, f"Expected aligned_cov=4 at chr1:40 for S1, got {s1_pos40[16]}"

    # ------------------------------------------------------------------
    # Stage 1.6 Verification (A): --strict --allow-missing-gt (no GT file)
    # ------------------------------------------------------------------
    loc_dir = tmp_path / "p1out"
    meta_dir = tmp_path / "mr_meta"
    ver_no_gt = tmp_path / "verify_no_gt"
    rec_no_gt = tmp_path / "records_no_gt"
    for d in (loc_dir, meta_dir, ver_no_gt, rec_no_gt):
        d.mkdir(parents=True, exist_ok=True)
    (ver_no_gt / "static_all.tsv").write_bytes(static_bytes)
    (ver_no_gt / "adaptive_all.tsv").write_bytes(adaptive_bytes)

    proc_no_gt = subprocess.run(
        [
            sys.executable,
            str(S6_VERIFY_SCRIPT),
            "--loc",
            str(loc_dir),
            "--meta",
            str(meta_dir),
            "--ver",
            str(ver_no_gt),
            "--rec",
            str(rec_no_gt),
            "--strict",
            "--allow-missing-gt",
        ],
        capture_output=True,
        text=True,
    )
    assert proc_no_gt.returncode == 0, f"s6_verify --allow-missing-gt failed:\n{proc_no_gt.stderr}"

    summary_no_gt_path = rec_no_gt / "p1_final_summary.json"
    win_no_gt_path = rec_no_gt / "window_analytics_10kb.tsv"
    assert summary_no_gt_path.exists()
    assert win_no_gt_path.exists()

    summary_no_gt = json.loads(summary_no_gt_path.read_text(encoding="utf-8"))
    ver_rep_no_gt = summary_no_gt["stage_1_6_verification"]
    assert ver_rep_no_gt["verification_passed"] is True
    assert ver_rep_no_gt["static_vs_adaptive"]["sha256_identical"] is True
    assert ver_rep_no_gt["samtools_mpileup_ground_truth"]["ground_truth_present"] is False

    win_lines = win_no_gt_path.read_text(encoding="utf-8").splitlines()
    assert len(win_lines) == 4  # header + 3 samples (S1, S2, S3)
    assert len(win_lines[0].split("\t")) == 10
    for row_line in win_lines[1:]:
        assert len(row_line.split("\t")) == 10

    # ------------------------------------------------------------------
    # Stage 1.6 Verification (B): --strict with synthetic mpileup_gt.tsv
    # ------------------------------------------------------------------
    ver_gt = tmp_path / "verify_with_gt"
    rec_gt = tmp_path / "records_with_gt"
    ver_gt.mkdir(parents=True, exist_ok=True)
    rec_gt.mkdir(parents=True, exist_ok=True)
    (ver_gt / "static_all.tsv").write_bytes(static_bytes)
    (ver_gt / "adaptive_all.tsv").write_bytes(adaptive_bytes)
    with open(ver_gt / "mpileup_gt.tsv", "w", encoding="utf-8", newline="\n") as fh:
        for chrom, pos, depth in gt_depths:
            fh.write(f"{chrom}\t{pos}\t{depth}\n")

    proc_gt = subprocess.run(
        [
            sys.executable,
            str(S6_VERIFY_SCRIPT),
            "--loc",
            str(loc_dir),
            "--meta",
            str(meta_dir),
            "--ver",
            str(ver_gt),
            "--rec",
            str(rec_gt),
            "--strict",
        ],
        capture_output=True,
        text=True,
    )
    assert proc_gt.returncode == 0, f"s6_verify --strict with GT failed:\n{proc_gt.stderr}"

    summary_gt = json.loads((rec_gt / "p1_final_summary.json").read_text(encoding="utf-8"))
    ver_rep_gt = summary_gt["stage_1_6_verification"]
    assert ver_rep_gt["verification_passed"] is True
    assert ver_rep_gt["static_vs_adaptive"]["sha256_identical"] is True
    gt_info = ver_rep_gt["samtools_mpileup_ground_truth"]
    assert gt_info["ground_truth_present"] is True
    assert gt_info["positions_checked"] == len(gt_depths)
    assert gt_info["concordance_pct"] == 100.0
    assert gt_info["max_abs_diff"] == 0
    win_gt_lines = (rec_gt / "window_analytics_10kb.tsv").read_text(encoding="utf-8").splitlines()
    assert len(win_gt_lines[0].split("\t")) == 10

    # ------------------------------------------------------------------
    # Phase 2 (SeqClust): consume REAL Phase 1 18-col multi-sample output
    # ------------------------------------------------------------------
    p2_out = tmp_path / "p2_out"
    run_p2 = getattr(seqclust, "run_seqclust_pipeline", None) or getattr(seqclust, "run_seqclust")
    run_p2([adaptive_tsv], p2_out, min_samples=2)

    p2_summary_path = p2_out / "p2_seqclust_summary.json"
    p2_tsv_path = p2_out / "seqclust_patterns.tsv"
    p2_idx_path = p2_out / "seqclust_interval_index.json"
    assert p2_summary_path.exists()
    assert p2_tsv_path.exists()
    assert p2_idx_path.exists()

    p2_summary = json.loads(p2_summary_path.read_text(encoding="utf-8"))
    assert p2_summary["total_samples"] == 3
    assert set(p2_summary["sample_ids"]) == {"S1", "S2", "S3"}
    assert p2_summary["shared_patterns_count"] >= 2
    assert p2_summary["max_pattern_length"] >= 20

    with open(p2_tsv_path, "r", encoding="utf-8") as fh:
        p2_rows = list(csv.DictReader(fh, delimiter="\t"))
    assert len(p2_rows) == p2_summary["shared_patterns_count"]
    assert any(int(r["sample_count"]) == 3 for r in p2_rows)
    assert any(
        int(r["sample_count"]) == 2
        and set(r["sample_ids"].split(",")) == {"S1", "S2"}
        and int(r["start"]) <= 45
        and int(r["end"]) >= 52
        for r in p2_rows
    ), "Expected {S1, S2} shared SNP haplotype covering chr1:45..52"

    p2_index = seqclust.SeqClustIndex.load(p2_idx_path)
    q_conserved = p2_index.query("chr1", 1, 30, min_samples=3)
    assert len(q_conserved) >= 1
    q_snp = p2_index.query("chr1", 45, 52, min_samples=2)
    assert len(q_snp) >= 1

    # ------------------------------------------------------------------
    # Phase 3 (ContigClust): consume REAL Phase 1 18-col output
    # ------------------------------------------------------------------
    p3_out = tmp_path / "p3_out"
    run_p3 = getattr(contigclust, "run_contigclust_pipeline", None) or getattr(
        contigclust, "run_contigclust"
    )
    run_p3([adaptive_tsv], p3_out)

    p3_summary_path = p3_out / "p3_contigclust_summary.json"
    p3_tsv_path = p3_out / "contigclust_contigs.tsv"
    p3_idx_path = p3_out / "contigclust_index.json"
    assert p3_summary_path.exists()
    assert p3_tsv_path.exists()
    assert p3_idx_path.exists()

    p3_summary = json.loads(p3_summary_path.read_text(encoding="utf-8"))
    assert p3_summary["total_samples"] == 3
    assert p3_summary["total_contigs"] > 0

    with open(p3_tsv_path, "r", encoding="utf-8") as fh:
        p3_rows = list(csv.DictReader(fh, delimiter="\t"))
    assert len(p3_rows) == p3_summary["total_contigs"]

    # Verify strictly disjoint contigs per (sample_id, chrom) and biological class discovery
    by_sample_chrom: Dict[Tuple[str, str], List[Dict[str, str]]] = defaultdict(list)
    discovered_classes = set()
    for row in p3_rows:
        s_pos = int(row["start"])
        e_pos = int(row["end"])
        length_bp = int(row["length_bp"])
        assert s_pos <= e_pos
        assert length_bp == e_pos - s_pos + 1
        if row["class_label"] != "UNCOVERED":
            assert len(row["consensus_seq"]) == length_bp
        discovered_classes.add(row["class_label"])
        by_sample_chrom[(row["sample_id"], row["chrom"])].append(row)

    for (sample_id, chrom), contigs in by_sample_chrom.items():
        ordered = sorted(contigs, key=lambda r: (int(r["start"]), int(r["end"])))
        for prev_c, cur_c in zip(ordered, ordered[1:]):
            assert int(prev_c["end"]) < int(cur_c["start"]), (
                f"Overlapping contigs for ({sample_id}, {chrom}): "
                f"{prev_c['contig_id']} [{prev_c['start']}..{prev_c['end']}] vs "
                f"{cur_c['contig_id']} [{cur_c['start']}..{cur_c['end']}]"
            )

    expected_classes = {
        "CONSERVED_MATCH",
        "HIGH_GC_CONSERVED",
        "VARIANT_MISMATCH_RICH",
        "INDEL_ENRICHED",
        "LOW_QUALITY_COMPLEX",
    }
    assert expected_classes.issubset(discovered_classes), (
        f"Missing expected biological feature classes: {expected_classes - discovered_classes} "
        f"(found: {discovered_classes})"
    )

    p3_index = contigclust.ContigMultilevelIndex.load(p3_idx_path)
    gc_hits = p3_index.query("chr1", 61, 90, class_label="HIGH_GC_CONSERVED", sample_id="S1")
    assert len(gc_hits) >= 1


# ---------------------------------------------------------------------------
# Test 2: Stage 1.1 -> 1.2 -> 1.3 -> 1.4 Planning Chain Schema Compatibility
# ---------------------------------------------------------------------------


def test_e2e_stage1_planning_chain_s1_to_s4(tmp_path, monkeypatch):
    loc_dir = tmp_path / "p1_chain"
    loc_dir.mkdir(parents=True, exist_ok=True)

    # Synthetic 12-chromosome idxstats + mocked samtools coverage (skewed lengths + dense MT)
    chrom_specs = [
        ("1", 249_250_621, 12_800_000, 77_000, 91.5, 5.10),
        ("2", 243_199_373, 13_700_000, 73_000, 95.2, 5.60),
        ("3", 198_022_430, 11_200_000, 54_000, 96.1, 5.65),
        ("4", 191_154_276, 10_900_000, 54_500, 95.8, 5.70),
        ("5", 180_915_260, 10_300_000, 53_900, 95.4, 5.68),
        ("6", 171_115_067, 9_600_000, 48_000, 94.9, 5.61),
        ("7", 159_138_663, 8_800_000, 44_000, 94.0, 5.53),
        ("8", 146_364_022, 8_100_000, 40_000, 93.8, 5.52),
        ("9", 141_213_431, 6_700_000, 38_000, 84.5, 4.74),
        ("10", 135_534_747, 7_400_000, 35_000, 93.2, 5.45),
        ("22", 51_304_566, 2_100_000, 18_000, 68.4, 4.09),
        ("MT", 16_569, 450_000, 2_000, 99.9, 1020.50),
    ]
    total_expected_reads = sum(r[2] for r in chrom_specs)

    with open(loc_dir / "idx.txt", "w", encoding="utf-8", newline="\n") as fh:
        for chrom, length, mapped, unmapped, _, _ in chrom_specs:
            fh.write(f"{chrom}\t{length}\t{mapped}\t{unmapped}\n")
        fh.write("*\t0\t0\t12000\n")

    cov_lines = ["#rname\tstartpos\tendpos\tnumreads\tcovbases\tcoverage\tmeandepth\tmeanbaseq\tmeanmapq"]
    for chrom, length, mapped, _, breadth, depth in chrom_specs:
        cov_bases = int(length * breadth / 100.0)
        cov_lines.append(f"{chrom}\t1\t{length}\t{mapped // 50}\t{cov_bases}\t{breadth}\t{depth}\t36.0\t55.0")
    cov_stdout = "\n".join(cov_lines) + "\n"

    def _mock_coverage_run(*args, **kwargs):
        return SimpleNamespace(stdout=cov_stdout, stderr="", returncode=0)

    monkeypatch.setattr(s1_sampler.subprocess, "run", _mock_coverage_run)

    # Stage 1.1: Feature extraction & normalization
    s1_rows = s1_sampler.extract_and_normalize(str(loc_dir))
    assert len(s1_rows) == len(chrom_specs)
    assert (loc_dir / "base_profile.tsv").exists()
    assert (loc_dir / "norm_profile.tsv").exists()

    # Stage 1.2: Random Forest workload modeling
    rf_info = s2_rf_cost.train_and_predict(str(loc_dir))
    assert (loc_dir / "cost_pred.tsv").exists()
    assert (loc_dir / "feat_import.tsv").exists()
    assert (loc_dir / "rf_info.json").exists()
    assert rf_info["n_samples"] == len(chrom_specs)
    with open(loc_dir / "cost_pred.tsv", "r", encoding="utf-8") as fh:
        pred_rows = list(csv.DictReader(fh, delimiter="\t"))
    assert len(pred_rows) == len(chrom_specs)
    assert all(int(r["pred_cost_reads"]) >= 0 for r in pred_rows)

    # Stage 1.3: Adaptive LPT chromosome partitioning
    bal_info = s3_partitioner.run_partitioner(str(loc_dir), n_mappers=4)
    assert (loc_dir / "partition.tsv").exists()
    assert (loc_dir / "balance.json").exists()
    with open(loc_dir / "partition.tsv", "r", encoding="utf-8") as fh:
        part_rows = list(csv.DictReader(fh, delimiter="\t"))
    assert len(part_rows) == 4
    assigned_chroms = []
    for pr in part_rows:
        if pr["chromosomes"]:
            assigned_chroms.extend(pr["chromosomes"].split(","))
    assert set(assigned_chroms) == {c[0] for c in chrom_specs}
    assert len(assigned_chroms) == len(chrom_specs)
    assert sum(int(pr["total_reads"]) for pr in part_rows) == total_expected_reads
    assert bal_info["adaptive"]["straggler_factor"] <= bal_info["static_baseline"]["straggler_factor"]

    # Stage 1.4: Heterogeneity-aware HLPT node scheduling
    with open(loc_dir / "nodes.tsv", "w", encoding="utf-8", newline="\n") as fh:
        fh.write("node\tcores\tram_mb\tspeed_score\n")
        fh.write("node-fast\t8\t16384\t128.0\n")
        fh.write("node-med\t4\t8192\t32.0\n")
        fh.write("node-slow\t2\t4096\t8.0\n")

    sched_res = s4_hlpt_scheduler.run_scheduler(str(loc_dir))
    assert (loc_dir / "schedule.tsv").exists()
    assert (loc_dir / "results.json").exists()
    with open(loc_dir / "schedule.tsv", "r", encoding="utf-8") as fh:
        sched_rows = list(csv.DictReader(fh, delimiter="\t"))
    assert len(sched_rows) == 3
    scheduled_mappers = []
    for sr in sched_rows:
        if sr["partitions"] and sr["partitions"] != "NONE":
            scheduled_mappers.extend(sr["partitions"].split(","))
    assert set(scheduled_mappers) == {f"mapper_{i}" for i in range(1, 5)}
    assert sum(int(sr["total_reads"]) for sr in sched_rows) == total_expected_reads
    assert sched_res["hlpt_scheduling"]["makespan"] <= sched_res["static_scheduling"]["makespan"]
    assert sched_res["comparison"]["speedup"] >= 1.0
