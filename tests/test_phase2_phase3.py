#!/usr/bin/env python3
"""
Comprehensive end-to-end pytest suite for GenoBalance Phase 2 (SeqClust)
and Phase 3 (ContigClust).
"""

from __future__ import annotations

import gzip
import importlib.util
import json
import sys
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import pytest

REPO_ROOT = Path(__file__).resolve().parents[1]


def _load_module(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, str(path))
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


seqclust = _load_module("genobalance_seqclust", REPO_ROOT / "Phase2" / "src" / "seqclust.py")
contigclust = _load_module(
    "genobalance_contigclust", REPO_ROOT / "Phase3" / "src" / "contigclust.py"
)

PHASE1_HEADER = "\t".join(seqclust.PHASE1_COLUMNS)


def make_phase1_row(
    chrom: str,
    pos: int,
    sample_id: str,
    *,
    A_cov: int = 0,
    T_cov: int = 0,
    C_cov: int = 0,
    G_cov: int = 0,
    cigar_match: Optional[int] = None,
    cigar_mismatch: int = 0,
    cigar_del: int = 0,
    cigar_ins: int = 0,
    qual0: int = 0,
    qual1: int = 0,
    qual2: int = 0,
    qual3: Optional[int] = None,
    base_cov: Optional[int] = None,
    aligned_cov: Optional[int] = None,
    gc_pct: Optional[float] = None,
) -> Tuple[Any, ...]:
    """Construct an exact 18-column Phase 1 base-profile tuple."""
    atcg = A_cov + T_cov + C_cov + G_cov
    if cigar_match is None:
        cigar_match = max(0, atcg - cigar_mismatch - cigar_ins)
    if base_cov is None:
        base_cov = cigar_match + cigar_mismatch + cigar_del + cigar_ins
    if aligned_cov is None:
        aligned_cov = cigar_match + cigar_mismatch + cigar_del
    if qual3 is None:
        qual3 = max(0, base_cov - (qual0 + qual1 + qual2))
    if gc_pct is None:
        gc_pct = round(((C_cov + G_cov) / atcg) * 100.0, 2) if atcg > 0 else 0.0
    return (
        chrom,
        pos,
        sample_id,
        base_cov,
        A_cov,
        T_cov,
        C_cov,
        G_cov,
        cigar_match,
        cigar_mismatch,
        cigar_del,
        cigar_ins,
        qual0,
        qual1,
        qual2,
        qual3,
        aligned_cov,
        gc_pct,
    )


def make_simple_base_row(
    chrom: str,
    pos: int,
    sample_id: str,
    base: str,
    depth: int = 20,
) -> Tuple[Any, ...]:
    counts = {"A_cov": 0, "T_cov": 0, "C_cov": 0, "G_cov": 0}
    counts[f"{base}_cov"] = depth
    return make_phase1_row(chrom, pos, sample_id, **counts)


def write_phase1_file(
    path: Path,
    rows: Sequence[Tuple[Any, ...]],
    *,
    include_header: bool = True,
    gzipped: bool = False,
) -> Path:
    lines: List[str] = []
    if include_header:
        lines.append(PHASE1_HEADER)
    for row in rows:
        assert len(row) == 18
        lines.append("\t".join(str(x) for x in row))
    payload = "\n".join(lines) + "\n"
    if gzipped:
        with gzip.open(path, "wt", encoding="utf-8", newline="\n") as fh:
            fh.write(payload)
    else:
        path.write_text(payload, encoding="utf-8", newline="\n")
    return path


# ===========================================================================
# Phase 2 — SeqClust Tests
# ===========================================================================


class TestPhase2SeqClust:
    def test_loader_headered_headerless_and_gzip(self, tmp_path: Path) -> None:
        rows_s1 = [
            make_simple_base_row("chr1", 10, "S1", "A", depth=15),
            make_simple_base_row("chr1", 11, "S1", "G", depth=12),
        ]
        rows_s2 = [
            make_simple_base_row("chr1", 10, "S2", "A", depth=18),
            make_simple_base_row("chr1", 11, "S2", "G", depth=14),
        ]
        p_headered = write_phase1_file(
            tmp_path / "s1_header.tsv", rows_s1, include_header=True, gzipped=False
        )
        p_headerless = write_phase1_file(
            tmp_path / "s1_noheader.tsv", rows_s1, include_header=False, gzipped=False
        )
        p_gz = write_phase1_file(
            tmp_path / "s2.tsv.gz", rows_s2, include_header=True, gzipped=True
        )

        rec_h = seqclust.load_phase1_profiles(p_headered)
        rec_nh = seqclust.load_phase1_profiles(p_headerless)
        assert rec_h == rec_nh
        assert len(rec_h) == 2
        assert rec_h[0].chrom == "chr1"
        assert rec_h[0].pos == 10
        assert rec_h[0].sample_id == "S1"
        assert rec_h[0].A_cov == 15
        assert rec_h[0].aligned_cov == 15

        combined = seqclust.load_phase1_profiles([p_headerless, p_gz])
        assert len(combined) == 4
        assert {r.sample_id for r in combined} == {"S1", "S2"}

    def test_dominant_allele_calling(self) -> None:
        # Clear dominant allele
        r_ok = seqclust.Phase1Record(
            *make_phase1_row("chr1", 1, "S1", A_cov=8, T_cov=2, cigar_match=10)
        )
        assert seqclust.call_dominant_allele(r_ok, min_cov=5, min_allele_frac=0.5) == "A"

        # Below min_cov threshold
        assert seqclust.call_dominant_allele(r_ok, min_cov=11, min_allele_frac=0.5) is None

        # Below min_allele_frac threshold (4/10 = 0.4 < 0.5)
        r_ambig = seqclust.Phase1Record(
            *make_phase1_row(
                "chr1", 2, "S1", A_cov=4, T_cov=3, C_cov=3, cigar_match=10
            )
        )
        assert seqclust.call_dominant_allele(r_ambig, min_cov=1, min_allele_frac=0.5) is None

        # Deletion-heavy site (aligned_cov=10, only 2 'G' bases -> 2/10 = 0.2 < 0.5)
        r_del = seqclust.Phase1Record(
            *make_phase1_row(
                "chr1", 3, "S1", G_cov=2, cigar_match=2, cigar_del=8, base_cov=10, aligned_cov=10
            )
        )
        assert seqclust.call_dominant_allele(r_del, min_cov=1, min_allele_frac=0.5) is None

        # All-zero bases
        r_empty = seqclust.Phase1Record(
            *make_phase1_row("chr1", 4, "S1", cigar_del=5, base_cov=5, aligned_cov=5)
        )
        assert seqclust.call_dominant_allele(r_empty, min_cov=1, min_allele_frac=0.5) is None

    def test_compressed_bitmap_roundtrip(self) -> None:
        # Test arbitrary-precision (>64-bit) masks, sparse, dense, alternating, and zero
        test_masks = [
            (0, 0),
            (0, 5),
            (0b111, 3),
            (0b1010101, 7),
            ((1 << 0) | (1 << 5) | (1 << 64) | (1 << 129), 132),
            ((1 << 100) - 1, 100),
        ]
        for mask, num_samples in test_masks:
            hex_enc = seqclust.encode_bitmap_hex(mask)
            assert seqclust.decode_bitmap_hex(hex_enc) == mask

            rle_enc = seqclust.encode_bitmap_rle(mask, num_samples=num_samples)
            assert seqclust.decode_bitmap_rle(rle_enc) == mask

        reg = seqclust.SampleBitmapRegistry(["NA12892", "NA12878", "NA12891"])
        assert reg.index_to_sample == ["NA12878", "NA12891", "NA12892"]
        m = reg.sample_ids_to_mask(["NA12878", "NA12892"])
        assert m == 0b101
        assert reg.mask_to_sample_ids(m) == ["NA12878", "NA12892"]

    def test_three_sample_snp_divergence_and_min_samples(self, tmp_path: Path) -> None:
        # 3 samples: NA12878, NA12891, NA12892
        # chr1:100..105 -> NA12878 & NA12891 have "ACGTAC"; NA12892 has SNP at 102 ("ACTTAC")
        # chr1:200..202 -> all 3 have "GGC" (coordinate gap separates from 100..105)
        # chr2:100..102 -> NA12878 & NA12892 share "TAG"; NA12891 has "CCC"
        rows_tsv: List[Tuple[Any, ...]] = []
        rows_gz: List[Tuple[Any, ...]] = []

        seqs_chr1 = {
            "NA12878": "ACGTAC",
            "NA12891": "ACGTAC",
            "NA12892": "ACTTAC",
        }
        for sid, seq in seqs_chr1.items():
            target = rows_gz if sid == "NA12892" else rows_tsv
            for offset, base in enumerate(seq):
                target.append(make_simple_base_row("chr1", 100 + offset, sid, base))
            for offset, base in enumerate("GGC"):
                target.append(make_simple_base_row("chr1", 200 + offset, sid, base))

        seqs_chr2 = {
            "NA12878": "TAG",
            "NA12891": "CCC",
            "NA12892": "TAG",
        }
        for sid, seq in seqs_chr2.items():
            target = rows_gz if sid == "NA12892" else rows_tsv
            for offset, base in enumerate(seq):
                target.append(make_simple_base_row("chr2", 100 + offset, sid, base))

        p1 = write_phase1_file(tmp_path / "s12.tsv", rows_tsv, include_header=False)
        p2 = write_phase1_file(tmp_path / "s3.tsv.gz", rows_gz, include_header=True, gzipped=True)

        # Run with min_samples=2
        res2 = seqclust.run_seqclust([p1, p2], tmp_path / "out_min2", min_samples=2)
        reg2 = res2["registry"]
        got2 = {
            (p.chrom, p.start, p.end, p.pattern_seq, tuple(reg2.mask_to_sample_ids(p.sample_mask)))
            for p in res2["patterns"]
        }
        expected2 = {
            ("chr1", 100, 101, "AC", ("NA12878", "NA12891", "NA12892")),
            ("chr1", 100, 105, "ACGTAC", ("NA12878", "NA12891")),
            ("chr1", 103, 105, "TAC", ("NA12878", "NA12891", "NA12892")),
            ("chr1", 200, 202, "GGC", ("NA12878", "NA12891", "NA12892")),
            ("chr2", 100, 102, "TAG", ("NA12878", "NA12892")),
        }
        assert got2 == expected2
        assert len(res2["patterns"]) == len(expected2)

        # Ensure zero redundant strict sub-patterns with identical sample mask
        for i, p_a in enumerate(res2["patterns"]):
            for j, p_b in enumerate(res2["patterns"]):
                if i == j:
                    continue
                if p_a.chrom == p_b.chrom and p_a.sample_mask == p_b.sample_mask:
                    assert not (p_a.start <= p_b.start and p_b.end <= p_a.end)

        # Run with min_samples=3 -> SNP cleanly breaks chr1 into 2 conserved 3-sample blocks
        res3 = seqclust.run_seqclust([p1, p2], tmp_path / "out_min3", min_samples=3)
        reg3 = res3["registry"]
        got3 = {
            (p.chrom, p.start, p.end, p.pattern_seq, tuple(reg3.mask_to_sample_ids(p.sample_mask)))
            for p in res3["patterns"]
        }
        expected3 = {
            ("chr1", 100, 101, "AC", ("NA12878", "NA12891", "NA12892")),
            ("chr1", 103, 105, "TAC", ("NA12878", "NA12891", "NA12892")),
            ("chr1", 200, 202, "GGC", ("NA12878", "NA12891", "NA12892")),
        }
        assert got3 == expected3

    def test_combine_patterns_zero_gap_and_one_bp_overlap(self) -> None:
        # 1) 0-bp gap adjacency: [100..101 "AC"] + [102..103 "GT"] -> [100..103 "ACGT"]
        p_left = seqclust.SharedPattern("chr1", 100, 101, "AC", 0b111)
        p_right = seqclust.SharedPattern("chr1", 102, 103, "GT", 0b111)
        merged_gap0 = seqclust.combine_patterns([p_left, p_right], min_samples=2, max_overlap=0)
        assert [(p.start, p.end, p.pattern_seq, p.sample_mask) for p in merged_gap0] == [
            (100, 103, "ACGT", 0b111)
        ]

        # 2) 1-bp matching overlap: [100..102 "ACG", 0b111] + [102..104 "GTA", 0b011]
        p_ov1 = seqclust.SharedPattern("chr1", 100, 102, "ACG", 0b111)
        p_ov2 = seqclust.SharedPattern("chr1", 102, 104, "GTA", 0b011)

        # With max_overlap=1: merges into [100..104 "ACGTA", 0b011], keeps [100..102 "ACG", 0b111]
        merged_ov1 = seqclust.combine_patterns([p_ov1, p_ov2], min_samples=2, max_overlap=1)
        assert {(p.start, p.end, p.pattern_seq, p.sample_mask) for p in merged_ov1} == {
            (100, 102, "ACG", 0b111),
            (100, 104, "ACGTA", 0b011),
        }

        # With max_overlap=0: 1-bp overlap is NOT merged
        not_merged = seqclust.combine_patterns([p_ov1, p_ov2], min_samples=2, max_overlap=0)
        assert {(p.start, p.end, p.pattern_seq, p.sample_mask) for p in not_merged} == {
            (100, 102, "ACG", 0b111),
            (102, 104, "GTA", 0b011),
        }

        # 3) Conflicting overlapping base at pos 102 ('G' vs 'T') must NEVER merge
        p_conflict = seqclust.SharedPattern("chr1", 102, 104, "TTA", 0b011)
        no_merge_conflict = seqclust.combine_patterns(
            [p_ov1, p_conflict], min_samples=2, max_overlap=1
        )
        assert {(p.start, p.end, p.pattern_seq, p.sample_mask) for p in no_merge_conflict} == {
            (100, 102, "ACG", 0b111),
            (102, 104, "TTA", 0b011),
        }

    def test_interval_tree_queries_and_json_roundtrip(self, tmp_path: Path) -> None:
        reg = seqclust.SampleBitmapRegistry(["S1", "S2", "S3", "S4"])
        patterns: List[seqclust.SharedPattern] = []
        # Create 40 diverse patterns on chr1 + 5 on chr2
        for i in range(40):
            start = 100 + i * 15
            end = start + (i % 7) + 3
            mask = 0b1111 if i % 3 == 0 else (0b0111 if i % 3 == 1 else 0b0011)
            seq = "A" * (end - start + 1)
            patterns.append(
                seqclust.SharedPattern("chr1", start, end, seq, mask, f"P2_{i + 1:06d}")
            )
        for j in range(5):
            start = 100 + j * 20
            end = start + 5
            patterns.append(
                seqclust.SharedPattern("chr2", start, end, "C" * 6, 0b1100, f"P2_{100 + j:06d}")
            )

        idx = seqclust.SeqClustIndex.build(patterns, reg)
        idx_path = tmp_path / "seqclust_interval_index.json"
        idx.save(idx_path)
        reloaded = seqclust.SeqClustIndex.load(idx_path)

        # Brute-force oracle verification across exact hits, partial overlaps, misses, min_samples, chroms
        queries = [
            ("chr1", 100, 103, None),       # exact hit on first
            ("chr1", 102, 120, None),       # partial overlap spanning multiple
            ("chr1", 104, 114, None),       # gap miss between 100..103 and 115..119
            ("chr1", 1, 99, None),          # miss before all
            ("chr1", 5000, 6000, None),     # miss after all
            ("chr1", 100, 750, 4),          # encompassing with min_samples=4
            ("chr1", 200, 400, 3),          # mid range with min_samples=3
            ("chr2", 100, 125, None),       # chromosome isolation chr2
            ("chr2", 100, 125, 3),          # min_samples pruning on chr2 (all have 2)
            ("chrX", 1, 1000, None),        # missing chromosome
        ]
        for chrom, q_start, q_end, min_s in queries:
            expected_ids = sorted(
                p.pattern_id
                for p in patterns
                if p.chrom == chrom
                and p.start <= q_end
                and p.end >= q_start
                and (min_s is None or p.sample_count >= min_s)
            )
            got_live = sorted(h["pattern_id"] for h in idx.query(chrom, q_start, q_end, min_s))
            got_disk = sorted(
                h["pattern_id"] for h in reloaded.query(chrom, q_start, q_end, min_s)
            )
            assert got_live == expected_ids
            assert got_disk == expected_ids

    def test_p2_cli_and_artifact_exports(self, tmp_path: Path) -> None:
        rows = [
            make_simple_base_row("chr1", 50, "S1", "G"),
            make_simple_base_row("chr1", 51, "S1", "C"),
            make_simple_base_row("chr1", 50, "S2", "G"),
            make_simple_base_row("chr1", 51, "S2", "C"),
        ]
        in_file = write_phase1_file(tmp_path / "p1.tsv", rows, include_header=True)
        out_dir = tmp_path / "p2_out"

        rc = seqclust.main(
            [
                "--input",
                str(in_file),
                "--out-dir",
                str(out_dir),
                "--min-samples",
                "2",
                "--min-cov",
                "1",
                "--max-overlap",
                "1",
            ]
        )
        assert rc == 0

        tsv_lines = (out_dir / "seqclust_patterns.tsv").read_text(encoding="utf-8").splitlines()
        assert tsv_lines[0].split("\t") == list(seqclust.PATTERN_TSV_COLUMNS)
        assert len(tsv_lines) == 2
        cols = tsv_lines[1].split("\t")
        assert cols[1:9] == ["chr1", "50", "51", "2", "GC", "2", "0x3", "S1,S2"]

        summary = json.loads((out_dir / "p2_seqclust_summary.json").read_text(encoding="utf-8"))
        assert summary["total_samples"] == 2
        assert summary["total_input_rows"] == 4
        assert summary["shared_patterns_count"] == 1
        assert summary["max_pattern_length"] == 2
        assert summary["mean_shared_samples"] == 2.0
        assert len(summary["top_patterns"]) == 1
        assert summary["runtime_ms"] >= 0.0

        loaded_idx = seqclust.SeqClustIndex.load(out_dir / "seqclust_interval_index.json")
        hits = loaded_idx.query("chr1", 50, 50)
        assert len(hits) == 1
        assert hits[0]["pattern_seq"] == "GC"

    def test_p2_empty_input_and_biallelic_four_sample_split(self, tmp_path: Path) -> None:
        # Empty header-only input -> valid empty outputs
        empty_in = write_phase1_file(tmp_path / "empty.tsv", [], include_header=True)
        res_empty = seqclust.run_seqclust(empty_in, tmp_path / "out_empty")
        assert res_empty["summary"]["shared_patterns_count"] == 0
        assert res_empty["summary"]["max_pattern_length"] == 0
        assert res_empty["summary"]["mean_shared_samples"] == 0.0
        assert res_empty["index"].query("chr1", 1, 100) == []

        # 4-sample biallelic SNP at pos 101: S1,S2 = AGC; S3,S4 = ATC
        rows = []
        for sid, seq in (("S1", "AGC"), ("S2", "AGC"), ("S3", "ATC"), ("S4", "ATC")):
            for off, nt in enumerate(seq):
                rows.append(make_simple_base_row("chr1", 100 + off, sid, nt))
        p_bi = write_phase1_file(tmp_path / "bi.tsv", rows, include_header=True)
        res_bi = seqclust.run_seqclust(p_bi, tmp_path / "out_bi", min_samples=2)
        reg = res_bi["registry"]
        got = {
            (p.start, p.end, p.pattern_seq, tuple(reg.mask_to_sample_ids(p.sample_mask)))
            for p in res_bi["patterns"]
        }
        assert got == {
            (100, 100, "A", ("S1", "S2", "S3", "S4")),
            (100, 102, "AGC", ("S1", "S2")),
            (100, 102, "ATC", ("S3", "S4")),
            (102, 102, "C", ("S1", "S2", "S3", "S4")),
        }


# ===========================================================================
# Phase 3 — ContigClust Tests
# ===========================================================================


class TestPhase3ContigClust:
    def test_cigar_percentages_and_all_six_feature_classes(self) -> None:
        # 1) INDEL_ENRICHED: del_pct=10% + ins_pct=5% = 15% >= 15% (takes priority over mismatch & low qual)
        r_indel = contigclust.Phase1Record(
            *make_phase1_row(
                "chr1",
                1,
                "NA12878",
                A_cov=10,
                cigar_match=5,
                cigar_mismatch=12,
                cigar_del=2,
                cigar_ins=1,
                base_cov=20,
                qual0=20,
                qual3=0,
            )
        )
        f_indel = contigclust.compute_base_features(r_indel)
        assert f_indel.match_pct == pytest.approx(25.0)
        assert f_indel.mismatch_pct == pytest.approx(60.0)
        assert f_indel.del_pct == pytest.approx(10.0)
        assert f_indel.ins_pct == pytest.approx(5.0)
        assert f_indel.indel_pct == pytest.approx(15.0)
        assert f_indel.dominant_qual == 0
        assert f_indel.consensus_base == "A"
        assert f_indel.class_label == contigclust.CLASS_INDEL_ENRICHED

        # 2) VARIANT_MISMATCH_RICH: indel=5% (<15), mismatch=25% (>=20), takes priority over low qual
        r_var = contigclust.Phase1Record(
            *make_phase1_row(
                "chr1",
                2,
                "NA12878",
                T_cov=19,
                cigar_match=14,
                cigar_mismatch=5,
                cigar_del=1,
                cigar_ins=0,
                base_cov=20,
                qual1=18,
                qual3=2,
            )
        )
        f_var = contigclust.compute_base_features(r_var)
        assert f_var.mismatch_pct == pytest.approx(25.0)
        assert f_var.indel_pct == pytest.approx(5.0)
        assert f_var.consensus_base == "T"
        assert f_var.class_label == contigclust.CLASS_VARIANT_MISMATCH_RICH

        # 3) LOW_QUALITY_COMPLEX: indel=0, mismatch=5%, dominant_qual=1 <= 1
        r_lowq = contigclust.Phase1Record(
            *make_phase1_row(
                "chr1",
                3,
                "NA12878",
                C_cov=20,
                cigar_match=19,
                cigar_mismatch=1,
                base_cov=20,
                qual1=15,
                qual3=5,
            )
        )
        f_lowq = contigclust.compute_base_features(r_lowq)
        assert f_lowq.dominant_qual == 1
        assert f_lowq.class_label == contigclust.CLASS_LOW_QUALITY_COMPLEX

        # 4) HIGH_GC_CONSERVED: match=95% >= 85%, dominant_qual=3, gc_pct=75% >= 60%
        r_higc = contigclust.Phase1Record(
            *make_phase1_row(
                "chr1",
                4,
                "NA12878",
                G_cov=15,
                A_cov=5,
                cigar_match=19,
                cigar_mismatch=1,
                base_cov=20,
                qual3=20,
                gc_pct=75.0,
            )
        )
        f_higc = contigclust.compute_base_features(r_higc)
        assert f_higc.match_pct == pytest.approx(95.0)
        assert f_higc.dominant_qual == 3
        assert f_higc.consensus_base == "G"
        assert f_higc.class_label == contigclust.CLASS_HIGH_GC_CONSERVED

        # 5) CONSERVED_MATCH: match=90% >= 85%, dominant_qual=2, gc_pct=30% < 60%
        r_cons = contigclust.Phase1Record(
            *make_phase1_row(
                "chr1",
                5,
                "NA12878",
                A_cov=14,
                C_cov=6,
                cigar_match=18,
                cigar_mismatch=2,
                base_cov=20,
                qual2=15,
                qual3=5,
                gc_pct=30.0,
            )
        )
        f_cons = contigclust.compute_base_features(r_cons)
        assert f_cons.dominant_qual == 2
        assert f_cons.class_label == contigclust.CLASS_CONSERVED_MATCH

        # 6) MIXED_FEATURE: indel=10% (<15), mismatch=10% (<20), match=80% (<85), qual=3
        r_mix = contigclust.Phase1Record(
            *make_phase1_row(
                "chr1",
                6,
                "NA12878",
                A_cov=10,
                T_cov=8,
                cigar_match=16,
                cigar_mismatch=2,
                cigar_del=2,
                base_cov=20,
                qual3=20,
                gc_pct=0.0,
            )
        )
        f_mix = contigclust.compute_base_features(r_mix)
        assert f_mix.match_pct == pytest.approx(80.0)
        assert f_mix.class_label == contigclust.CLASS_MIXED_FEATURE

        # 7) All-zero ATCG -> consensus_base == "N" and zero base_cov handled without ZeroDivisionError
        r_zero = contigclust.Phase1Record(
            *make_phase1_row(
                "chr1", 7, "NA12878", cigar_match=0, base_cov=0, aligned_cov=0, qual3=0
            )
        )
        f_zero = contigclust.compute_base_features(r_zero)
        assert f_zero.consensus_base == "N"
        assert f_zero.match_pct == 0.0
        assert f_zero.indel_pct == 0.0

    def test_single_pass_segmentation_gap_splitting_and_consensus(self) -> None:
        # Build positions on chr1 for NA12878:
        # 10, 11, 12 -> CONSERVED_MATCH (A, T, A) -> merges into 1 contig "ATA"
        # 14, 15     -> CONSERVED_MATCH (T, A)    -> gap=2 splits under max_gap=1, merges as "ATANTA" under max_gap=2!
        # 16, 17     -> HIGH_GC_CONSERVED (G, C)  -> class transition splits cleanly into "GC"
        raw_rows = [
            make_phase1_row("chr1", 10, "NA12878", A_cov=20, cigar_match=20, qual3=20, gc_pct=0.0),
            make_phase1_row("chr1", 11, "NA12878", T_cov=20, cigar_match=20, qual3=20, gc_pct=0.0),
            make_phase1_row("chr1", 12, "NA12878", A_cov=20, cigar_match=20, qual3=20, gc_pct=0.0),
            make_phase1_row("chr1", 14, "NA12878", T_cov=20, cigar_match=20, qual3=20, gc_pct=0.0),
            make_phase1_row("chr1", 15, "NA12878", A_cov=20, cigar_match=20, qual3=20, gc_pct=0.0),
            make_phase1_row("chr1", 16, "NA12878", G_cov=20, cigar_match=20, qual3=20, gc_pct=100.0),
            make_phase1_row("chr1", 17, "NA12878", C_cov=20, cigar_match=20, qual3=20, gc_pct=100.0),
        ]
        # Deliberately feed out-of-order to verify internal sorting
        annotated = [
            contigclust.compute_base_features(contigclust.Phase1Record(*r))
            for r in reversed(raw_rows)
        ]

        contigs_g1 = contigclust.segment_contigs(annotated, max_gap=1)
        assert [
            (c.start, c.end, c.length_bp, c.class_label, c.consensus_seq, c.dominant_qual_bin)
            for c in contigs_g1
        ] == [
            (10, 12, 3, contigclust.CLASS_CONSERVED_MATCH, "ATA", 3),
            (14, 15, 2, contigclust.CLASS_CONSERVED_MATCH, "TA", 3),
            (16, 17, 2, contigclust.CLASS_HIGH_GC_CONSERVED, "GC", 3),
        ]

        # With max_gap=2, positions 12 -> 14 merge with 1 'N' filler at pos 13
        contigs_g2 = contigclust.segment_contigs(annotated, max_gap=2)
        assert [
            (c.start, c.end, c.length_bp, c.class_label, c.consensus_seq)
            for c in contigs_g2
        ] == [
            (10, 15, 6, contigclust.CLASS_CONSERVED_MATCH, "ATANTA"),
            (16, 17, 2, contigclust.CLASS_HIGH_GC_CONSERVED, "GC"),
        ]

    def test_multisample_and_sample_id_filter(self, tmp_path: Path) -> None:
        rows_a = [
            make_phase1_row("chr1", 100, "NA12878", A_cov=20, cigar_match=20, qual3=20, gc_pct=0.0),
            make_phase1_row("chr1", 101, "NA12878", T_cov=20, cigar_match=20, qual3=20, gc_pct=0.0),
        ]
        rows_b = [
            make_phase1_row(
                "chr1", 100, "NA12891", G_cov=20, cigar_match=10, cigar_mismatch=10, qual3=20, gc_pct=100.0
            ),
            make_phase1_row(
                "chr1", 101, "NA12891", C_cov=20, cigar_match=10, cigar_mismatch=10, qual3=20, gc_pct=100.0
            ),
        ]
        p_a = write_phase1_file(tmp_path / "a.tsv", rows_a, include_header=False)
        p_b = write_phase1_file(tmp_path / "b.tsv.gz", rows_b, include_header=True, gzipped=True)

        # Unfiltered: processes both samples independently
        res_all = contigclust.run_contigclust([p_a, p_b], tmp_path / "out_all")
        assert res_all["summary"]["total_samples"] == 2
        assert res_all["summary"]["total_contigs"] == 2
        by_sample = {c.sample_id: c for c in res_all["contigs"]}
        assert by_sample["NA12878"].class_label == contigclust.CLASS_CONSERVED_MATCH
        assert by_sample["NA12878"].consensus_seq == "AT"
        assert by_sample["NA12891"].class_label == contigclust.CLASS_VARIANT_MISMATCH_RICH
        assert by_sample["NA12891"].consensus_seq == "GC"

        # Filtered to NA12878 only
        res_one = contigclust.run_contigclust(
            [p_a, p_b], tmp_path / "out_one", sample_id="NA12878"
        )
        assert res_one["summary"]["total_samples"] == 1
        assert res_one["summary"]["sample_ids"] == ["NA12878"]
        assert len(res_one["contigs"]) == 1
        assert res_one["contigs"][0].sample_id == "NA12878"

    def test_multilevel_bplus_index_pruning_and_roundtrip(self, tmp_path: Path) -> None:
        classes = list(contigclust.ALL_FEATURE_CLASSES)
        samples = ["NA12878", "NA12891"]
        contigs: List[contigclust.GenomicContig] = []

        # Create 18 contigs on chr1 (including a wide spanning contig to verify max_end pruning!)
        for i in range(18):
            start = 100 + i * 25
            end = start + (80 if i == 2 else 10)  # contig #2 spans far right (150..230)!
            cls_label = classes[i % len(classes)]
            sid = samples[i % len(samples)]
            contigs.append(
                contigclust.GenomicContig(
                    contig_id=f"P3_{i + 1:06d}",
                    sample_id=sid,
                    chrom="chr1",
                    start=start,
                    end=end,
                    length_bp=end - start + 1,
                    class_label=cls_label,
                    consensus_seq="A" * (end - start + 1),
                    mean_cov=20.0,
                    mean_match_pct=90.0,
                    mean_mismatch_pct=5.0,
                    mean_indel_pct=5.0,
                    mean_gc_pct=50.0,
                    dominant_qual_bin=3,
                )
            )

        # Plus 4 contigs on chr2 for chromosome isolation
        for j in range(4):
            start = 100 + j * 30
            end = start + 8
            contigs.append(
                contigclust.GenomicContig(
                    contig_id=f"P3_{100 + j:06d}",
                    sample_id="NA12878",
                    chrom="chr2",
                    start=start,
                    end=end,
                    length_bp=9,
                    class_label=contigclust.CLASS_HIGH_GC_CONSERVED,
                    consensus_seq="G" * 9,
                    mean_cov=25.0,
                    mean_match_pct=96.0,
                    mean_mismatch_pct=4.0,
                    mean_indel_pct=0.0,
                    mean_gc_pct=85.0,
                    dominant_qual_bin=3,
                )
            )

        # Build with block_size=2 -> 9 leaf blocks on chr1 -> 4+ tree levels (multilevel B+ directory!)
        index = contigclust.ContigMultilevelIndex.build(contigs, block_size=2)
        stats = index.stats()
        assert stats["block_size"] == 2
        assert stats["total_leaf_blocks"] == 11  # 9 on chr1 + 2 on chr2
        assert stats["total_internal_nodes"] > 0
        assert stats["max_tree_levels"] >= 4
        assert stats["chromosomes_indexed"] == 2

        idx_path = tmp_path / "contigclust_index.json"
        index.save(idx_path)
        reloaded = contigclust.ContigMultilevelIndex.load(idx_path)

        queries = [
            ("chr1", 100, 110, None, None),                                # exact hit first block
            ("chr1", 215, 225, None, None),                                # catches long spanning contig #2 (150..230)!
            ("chr1", 112, 120, None, None),                                # gap miss between 100..110 and 125..135
            ("chr1", 1, 50, None, None),                                   # miss before all
            ("chr1", 9000, 9500, None, None),                              # miss after all
            ("chr1", 100, 600, contigclust.CLASS_INDEL_ENRICHED, None),    # class filter
            ("chr1", 100, 600, None, "NA12891"),                           # sample filter
            ("chr1", 100, 600, contigclust.CLASS_CONSERVED_MATCH, "NA12878"),  # combined filter
            ("chr1", 100, 600, contigclust.CLASS_CONSERVED_MATCH, "NA12891"),  # combined filter
            ("chr2", 120, 170, contigclust.CLASS_HIGH_GC_CONSERVED, "NA12878"),
            ("chr2", 120, 170, contigclust.CLASS_INDEL_ENRICHED, None),    # pruned by class_labels
            ("chr9", 1, 1000, None, None),                                 # missing chrom
        ]

        for chrom, q_start, q_end, cls_f, smp_f in queries:
            expected_ids = sorted(
                c.contig_id
                for c in contigs
                if c.chrom == chrom
                and c.start <= q_end
                and c.end >= q_start
                and (cls_f is None or c.class_label == cls_f)
                and (smp_f is None or c.sample_id == smp_f)
            )
            got_live = sorted(
                h["contig_id"]
                for h in index.query(chrom, q_start, q_end, class_label=cls_f, sample_id=smp_f)
            )
            got_disk = sorted(
                h["contig_id"]
                for h in reloaded.query(chrom, q_start, q_end, class_label=cls_f, sample_id=smp_f)
            )
            assert got_live == expected_ids
            assert got_disk == expected_ids

    def test_p3_cli_and_artifact_exports(self, tmp_path: Path) -> None:
        # Cover all 6 feature classes in one sample profile
        rows = [
            # INDEL_ENRICHED (pos 1..2)
            make_phase1_row(
                "chr1", 1, "NA12878", A_cov=16, cigar_match=16, cigar_del=4, base_cov=20, qual3=20, gc_pct=0.0
            ),
            make_phase1_row(
                "chr1", 2, "NA12878", T_cov=16, cigar_match=16, cigar_ins=4, base_cov=20, qual3=20, gc_pct=0.0
            ),
            # VARIANT_MISMATCH_RICH (pos 3..4)
            make_phase1_row(
                "chr1", 3, "NA12878", C_cov=20, cigar_match=14, cigar_mismatch=6, base_cov=20, qual3=20, gc_pct=100.0
            ),
            make_phase1_row(
                "chr1", 4, "NA12878", G_cov=20, cigar_match=14, cigar_mismatch=6, base_cov=20, qual3=20, gc_pct=100.0
            ),
            # LOW_QUALITY_COMPLEX (pos 5)
            make_phase1_row(
                "chr1", 5, "NA12878", A_cov=20, cigar_match=20, base_cov=20, qual0=15, qual3=5, gc_pct=0.0
            ),
            # HIGH_GC_CONSERVED (pos 6..8)
            make_phase1_row("chr1", 6, "NA12878", G_cov=20, cigar_match=20, qual3=20, gc_pct=100.0),
            make_phase1_row("chr1", 7, "NA12878", C_cov=20, cigar_match=20, qual3=20, gc_pct=100.0),
            make_phase1_row("chr1", 8, "NA12878", G_cov=20, cigar_match=20, qual3=20, gc_pct=100.0),
            # CONSERVED_MATCH (pos 9..10)
            make_phase1_row("chr1", 9, "NA12878", A_cov=20, cigar_match=20, qual3=20, gc_pct=0.0),
            make_phase1_row("chr1", 10, "NA12878", T_cov=20, cigar_match=20, qual3=20, gc_pct=0.0),
            # MIXED_FEATURE (pos 11)
            make_phase1_row(
                "chr1", 11, "NA12878", A_cov=18, cigar_match=16, cigar_mismatch=2, cigar_del=2, base_cov=20, qual2=20, qual3=0, gc_pct=0.0
            ),
        ]
        in_file = write_phase1_file(tmp_path / "p1_all6.tsv.gz", rows, include_header=True, gzipped=True)
        out_dir = tmp_path / "p3_out"

        rc = contigclust.main(
            [
                "--input",
                str(in_file),
                "--out-dir",
                str(out_dir),
                "--sample-id",
                "NA12878",
                "--block-size",
                "2",
            ]
        )
        assert rc == 0

        tsv_lines = (out_dir / "contigclust_contigs.tsv").read_text(encoding="utf-8").splitlines()
        assert tsv_lines[0].split("\t") == list(contigclust.CONTIG_TSV_COLUMNS)
        assert len(tsv_lines) == 7  # header + 6 contigs

        summary = json.loads((out_dir / "p3_contigclust_summary.json").read_text(encoding="utf-8"))
        assert summary["total_samples"] == 1
        assert summary["total_input_rows"] == 11
        assert summary["total_contigs"] == 6
        for cls_name in contigclust.ALL_FEATURE_CLASSES:
            assert summary["class_distribution"][cls_name] == 1
        assert summary["longest_contig"]["class_label"] == contigclust.CLASS_HIGH_GC_CONSERVED
        assert summary["longest_contig"]["consensus_seq"] == "GCG"
        assert summary["longest_contig"]["length_bp"] == 3
        assert summary["coverage_stats"]["overall_mean_cov"] == pytest.approx(20.0)
        assert summary["index_stats"]["total_leaf_blocks"] == 3
        assert summary["runtime_ms"] >= 0.0

        loaded_idx = contigclust.ContigMultilevelIndex.load(out_dir / "contigclust_index.json")
        hits = loaded_idx.query("chr1", 6, 8, class_label=contigclust.CLASS_HIGH_GC_CONSERVED)
        assert len(hits) == 1
        assert hits[0]["consensus_seq"] == "GCG"

    def test_p3_empty_and_unmatched_sample_filter(self, tmp_path: Path) -> None:
        rows = [make_simple_base_row("chr1", 10, "NA12878", "A")]
        in_file = write_phase1_file(tmp_path / "one.tsv", rows, include_header=True)
        res = contigclust.run_contigclust(
            in_file, tmp_path / "out_none", sample_id="NON_EXISTENT"
        )
        assert res["summary"]["total_contigs"] == 0
        assert res["summary"]["longest_contig"] is None
        assert res["summary"]["coverage_stats"]["overall_mean_cov"] == 0.0
        assert res["summary"]["index_stats"]["total_leaf_blocks"] == 0
        assert res["index"].query("chr1", 1, 100) == []


# ===========================================================================
# Hadoop Bash Runner Script Validation
# ===========================================================================


class TestRunnerScripts:
    @pytest.mark.parametrize(
        ("rel_path", "expected_script", "expected_out_hdfs"),
        [
            ("Phase2/p21.sh", "src/seqclust.py", "/genomic_output/phase2/repo"),
            ("Phase3/p31.sh", "src/contigclust.py", "/genomic_output/phase3/repo"),
        ],
    )
    def test_shell_runners_structure_and_lf_endings(
        self, rel_path: str, expected_script: str, expected_out_hdfs: str
    ) -> None:
        script_path = REPO_ROOT / rel_path
        raw = script_path.read_bytes()
        assert b"\r\n" not in raw, f"{rel_path} must use LF line endings"
        text = raw.decode("utf-8")
        assert text.startswith("#!/bin/bash\n")
        assert "set -euo pipefail" in text
        assert "/genomic_output/phase1/repo" in text
        assert expected_out_hdfs in text
        assert expected_script in text
        for forbidden in ("Anas", "Anas7271"):
            assert forbidden not in text
