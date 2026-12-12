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
import time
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
    header_line: Optional[str] = None,
    gzipped: bool = False,
) -> Path:
    lines: List[str] = []
    if include_header:
        lines.append(header_line if header_line is not None else PHASE1_HEADER)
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
    def test_loader_headered_headerless_gzip_and_case_insensitive_header(
        self, tmp_path: Path
    ) -> None:
        rows_s1 = [
            make_simple_base_row("chr1", 10, "S1", "A", depth=15),
            make_simple_base_row("chr1", 11, "S1", "G", depth=12),
        ]
        rows_s2 = [
            make_simple_base_row("chr1", 10, "S2", "A", depth=18),
            make_simple_base_row("chr1", 11, "S2", "G", depth=14),
        ]
        mixed_header = "\t".join(
            col.upper() if i % 2 == 0 else col.lower()
            for i, col in enumerate(seqclust.PHASE1_COLUMNS)
        )
        p_headered = write_phase1_file(
            tmp_path / "s1_header.tsv", rows_s1, include_header=True, gzipped=False
        )
        p_mixed = write_phase1_file(
            tmp_path / "s1_mixed.tsv",
            rows_s1,
            include_header=True,
            header_line=mixed_header,
            gzipped=False,
        )
        p_headerless = write_phase1_file(
            tmp_path / "s1_noheader.tsv", rows_s1, include_header=False, gzipped=False
        )
        p_gz = write_phase1_file(
            tmp_path / "s2.tsv.gz", rows_s2, include_header=True, gzipped=True
        )

        rec_h = seqclust.load_phase1_profiles(p_headered)
        rec_mixed = seqclust.load_phase1_profiles(p_mixed)
        rec_nh = seqclust.load_phase1_profiles(p_headerless)
        assert rec_h == rec_nh == rec_mixed
        assert len(rec_h) == 2
        assert rec_h[0].chrom == "chr1"
        assert rec_h[0].pos == 10
        assert rec_h[0].sample_id == "S1"
        assert rec_h[0].A_cov == 15
        assert rec_h[0].aligned_cov == 15

        combined = seqclust.load_phase1_profiles([p_headerless, p_gz])
        assert len(combined) == 4
        assert {r.sample_id for r in combined} == {"S1", "S2"}

    def test_dominant_allele_calling_and_strict_heterozygous_tie_rejection(self) -> None:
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

        # Strict 50/50 heterozygous tie MUST return None (never bias to A > T > C > G)
        r_het_at = seqclust.Phase1Record(
            *make_phase1_row("chr1", 5, "S1", A_cov=10, T_cov=10, cigar_match=20)
        )
        assert seqclust.call_dominant_allele(r_het_at, min_cov=1, min_allele_frac=0.5) is None
        assert seqclust.call_dominant_allele(r_het_at, min_cov=1, min_allele_frac=0.25) is None

        # 3-way tie also rejected
        r_tie3 = seqclust.Phase1Record(
            *make_phase1_row("chr1", 6, "S1", A_cov=5, C_cov=5, G_cov=5, cigar_match=15)
        )
        assert seqclust.call_dominant_allele(r_tie3, min_cov=1, min_allele_frac=0.2) is None

        # Guard against insertion-inflated alleles: atcg_total=11 > aligned_cov=10 -> 6/11 < 0.6
        r_ins_inflated = seqclust.Phase1Record(
            *make_phase1_row(
                "chr1", 7, "S1", A_cov=6, T_cov=5, cigar_match=10, cigar_ins=1, base_cov=11, aligned_cov=10
            )
        )
        assert (
            seqclust.call_dominant_allele(r_ins_inflated, min_cov=1, min_allele_frac=0.6)
            is None
        )

    def test_compressed_bitmap_roundtrip_negative_guards_and_linear_rle(self) -> None:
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

        # Negative bitmask guards (no silent negative values or infinite loops!)
        for bad_hex in ("-0x1", "-0x0", "-1", "  -0xff  "):
            with pytest.raises(ValueError):
                seqclust.decode_bitmap_hex(bad_hex)

        with pytest.raises(ValueError):
            seqclust.encode_bitmap_hex(-1)
        with pytest.raises(ValueError):
            seqclust.encode_bitmap_rle(-1)
        with pytest.raises(ValueError):
            seqclust._popcount(-1)

        reg = seqclust.SampleBitmapRegistry(["NA12892", "NA12878", "NA12891"])
        assert reg.index_to_sample == ["NA12878", "NA12891", "NA12892"]
        m = reg.sample_ids_to_mask(["NA12878", "NA12892"])
        assert m == 0b101
        assert reg.mask_to_sample_ids(m) == ["NA12878", "NA12892"]

        with pytest.raises(ValueError):
            reg.mask_to_sample_ids(-1)

        # Linear-time RLE verification on a wide 5,000-sample sparse mask
        wide_mask = (1 << 0) | (1 << 2500) | (1 << 4999)
        t0 = time.perf_counter()
        wide_rle = seqclust.encode_bitmap_rle(wide_mask, num_samples=5000)
        elapsed = time.perf_counter() - t0
        assert elapsed < 0.2
        assert seqclust.decode_bitmap_rle(wide_rle) == wide_mask

    def test_four_sample_staggered_snps_regression(self, tmp_path: Path) -> None:
        """
        Regression test for C1: 4-sample staggered SNPs where S1='ACCG', S2='ACCG',
        S3='ACCT', S4='TCCG' MUST recover [1..4, 'ACCG', {S1, S2}] alongside all
        other closed maximal patterns.
        """
        seqs = {
            "S1": "ACCG",
            "S2": "ACCG",
            "S3": "ACCT",
            "S4": "TCCG",
        }
        # Build sorted (chrom, pos, sample_id) rows for streaming fast-path
        sorted_rows: List[Tuple[Any, ...]] = []
        for pos_idx in range(4):
            for sid in ("S1", "S2", "S3", "S4"):
                sorted_rows.append(make_simple_base_row("chr1", pos_idx + 1, sid, seqs[sid][pos_idx]))

        # Also build sample-grouped unsorted rows to verify fallback parity
        unsorted_rows: List[Tuple[Any, ...]] = []
        for sid, seq in seqs.items():
            for pos_idx, nt in enumerate(seq):
                unsorted_rows.append(make_simple_base_row("chr1", pos_idx + 1, sid, nt))

        p_sorted = write_phase1_file(tmp_path / "staggered_sorted.tsv", sorted_rows)
        p_unsorted = write_phase1_file(tmp_path / "staggered_unsorted.tsv", unsorted_rows)

        expected = {
            ("chr1", 1, 3, "ACC", ("S1", "S2", "S3")),
            ("chr1", 1, 4, "ACCG", ("S1", "S2")),
            ("chr1", 2, 3, "CC", ("S1", "S2", "S3", "S4")),
            ("chr1", 2, 4, "CCG", ("S1", "S2", "S4")),
        }

        for label, in_path in (("sorted", p_sorted), ("unsorted", p_unsorted)):
            res = seqclust.run_seqclust(in_path, tmp_path / f"out_{label}", min_samples=2)
            reg = res["registry"]
            got = {
                (p.chrom, p.start, p.end, p.pattern_seq, tuple(reg.mask_to_sample_ids(p.sample_mask)))
                for p in res["patterns"]
            }
            assert got == expected, f"Mismatch for {label} input: {got}"
            assert ("chr1", 1, 4, "ACCG", ("S1", "S2")) in got

        # Also verify direct build_initial_patterns + combine_patterns path
        recs = seqclust.load_phase1_profiles(p_sorted)
        init_pats, reg_direct = seqclust.build_initial_patterns(recs, min_samples=2)
        combined = seqclust.combine_patterns(init_pats, min_samples=2, max_overlap=1)
        got_direct = {
            (p.chrom, p.start, p.end, p.pattern_seq, tuple(reg_direct.mask_to_sample_ids(p.sample_mask)))
            for p in combined
        }
        assert got_direct == expected

    def test_determinism_and_linear_speed_5000_sites(self, tmp_path: Path) -> None:
        """
        Regression test for C2: 5,000 sites across 4 samples with periodic staggered SNPs
        must run in < 2.0 seconds (zero O(M^2) hang) and be 100% deterministic.
        """
        n_sites = 5000
        base_cycle = ("A", "C", "G", "T")
        alt_cycle = ("T", "G", "C", "A")
        rows: List[Tuple[Any, ...]] = []
        for pos in range(1, n_sites + 1):
            ref_b = base_cycle[pos % 4]
            alt_b = alt_cycle[pos % 4]
            # Periodic staggered SNPs every 10-20 bp across S1..S4
            s1_b = ref_b
            s2_b = ref_b
            s3_b = alt_b if pos % 13 == 0 else ref_b
            s4_b = alt_b if pos % 17 == 0 else ref_b
            rows.append(make_simple_base_row("chr1", pos, "S1", s1_b))
            rows.append(make_simple_base_row("chr1", pos, "S2", s2_b))
            rows.append(make_simple_base_row("chr1", pos, "S3", s3_b))
            rows.append(make_simple_base_row("chr1", pos, "S4", s4_b))

        in_file = write_phase1_file(tmp_path / "perf_5k.tsv", rows)

        t0 = time.perf_counter()
        res1 = seqclust.run_seqclust(in_file, tmp_path / "perf_out1", min_samples=2)
        elapsed = time.perf_counter() - t0
        assert elapsed < 2.0, f"Sweep-line took too long ({elapsed:.2f}s); expected < 2.0s"

        res2 = seqclust.run_seqclust(in_file, tmp_path / "perf_out2", min_samples=2)
        assert res1["patterns"] == res2["patterns"]
        assert res1["summary"]["shared_patterns_count"] == res2["summary"]["shared_patterns_count"]
        assert res1["summary"]["max_pattern_length"] == n_sites

        # Verify >200 bp pattern preview truncation in p2_seqclust_summary.json
        top0 = res1["summary"]["top_patterns"][0]
        assert top0["length_bp"] == n_sites
        assert top0["pattern_seq_truncated"] is True
        assert len(top0["pattern_seq"]) == seqclust.SUMMARY_SEQ_PREVIEW_LEN
        # Full sequence must still be preserved in seqclust_patterns.tsv
        tsv_text = (tmp_path / "perf_out1" / "seqclust_patterns.tsv").read_text(encoding="utf-8")
        assert any(
            int(line.split("\t")[4]) == n_sites and len(line.split("\t")[5]) == n_sites
            for line in tsv_text.splitlines()[1:]
        )

    def test_three_sample_snp_divergence_and_min_samples(self, tmp_path: Path) -> None:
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

    def test_interval_tree_overlapping_intervals_compact_nodes_and_roundtrip(
        self, tmp_path: Path
    ) -> None:
        reg = seqclust.SampleBitmapRegistry(["S1", "S2", "S3", "S4"])
        patterns: List[seqclust.SharedPattern] = [
            # Long spanning left-subtree intervals that extend far right past the root!
            seqclust.SharedPattern("chr1", 10, 950, "A" * 941, 0b0011, "P2_900001"),
            seqclust.SharedPattern("chr1", 25, 420, "C" * 396, 0b0111, "P2_900002"),
            seqclust.SharedPattern("chr1", 50, 50, "G", 0b1111, "P2_900003"),
        ]
        # Plus 40 overlapping/staggered patterns on chr1 + 5 on chr2
        for i in range(40):
            start = 100 + i * 15
            end = start + (i % 7) + 20  # deliberate overlaps between consecutive intervals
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

        # Verify compact node representation (no redundant sample_ids arrays in JSON nodes)
        raw_idx = json.loads(idx_path.read_text(encoding="utf-8"))
        assert raw_idx["sample_id_map"] == ["S1", "S2", "S3", "S4"]
        assert "O(k log N)" in raw_idx["query_complexity"]
        for chrom_tree in raw_idx["chromosomes"].values():
            for node in chrom_tree["nodes"]:
                assert "sample_ids" not in node
                assert "sample_bitmap_hex" in node

        reloaded = seqclust.SeqClustIndex.load(idx_path)

        # Brute-force oracle verification across overlapping spans, left-subtree spanning hits, misses, min_samples, chroms
        queries = [
            ("chr1", 10, 15, None),         # catches wide left-subtree interval P2_900001
            ("chr1", 900, 940, None),       # catches ONLY wide left-subtree interval P2_900001 far past root!
            ("chr1", 900, 940, 3),          # pruned by min_samples=3 (P2_900001 has 2)
            ("chr1", 102, 140, None),       # overlapping intervals spanning multiple
            ("chr1", 400, 430, 3),          # catches P2_900002 + mid-tree intervals
            ("chr1", 1, 9, None),           # miss before all
            ("chr1", 5000, 6000, None),     # miss after all
            ("chr1", 100, 750, 4),          # encompassing with min_samples=4
            ("chr2", 100, 125, None),       # chromosome isolation chr2
            ("chr2", 100, 125, 3),          # min_samples pruning on chr2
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
            live_hits = idx.query(chrom, q_start, q_end, min_s)
            disk_hits = reloaded.query(chrom, q_start, q_end, min_s)
            assert sorted(h["pattern_id"] for h in live_hits) == expected_ids
            assert sorted(h["pattern_id"] for h in disk_hits) == expected_ids
            # Verify reconstructed sample_ids match bitmasks exactly
            for hit in disk_hits:
                expected_sids = reg.mask_to_sample_ids(
                    seqclust.decode_bitmap_hex(hit["sample_bitmap_hex"])
                )
                assert hit["sample_ids"] == expected_sids

    def test_p2_cli_validation_and_artifact_exports(self, tmp_path: Path) -> None:
        rows = [
            make_simple_base_row("chr1", 50, "S1", "G"),
            make_simple_base_row("chr1", 51, "S1", "C"),
            make_simple_base_row("chr1", 50, "S2", "G"),
            make_simple_base_row("chr1", 51, "S2", "C"),
        ]
        in_file = write_phase1_file(tmp_path / "p1.tsv", rows, include_header=True)
        out_dir = tmp_path / "p2_out"

        # Upfront CLI parameter validation must reject bad args cleanly before reading data
        for bad_args in (
            ["--input", str(in_file), "--out-dir", str(out_dir), "--min-samples", "0"],
            ["--input", str(in_file), "--out-dir", str(out_dir), "--min-cov", "-1"],
            ["--input", str(in_file), "--out-dir", str(out_dir), "--min-allele-frac", "0"],
            ["--input", str(in_file), "--out-dir", str(out_dir), "--min-allele-frac", "1.5"],
            ["--input", str(in_file), "--out-dir", str(out_dir), "--max-overlap", "-1"],
        ):
            with pytest.raises(SystemExit) as exc_info:
                seqclust.main(bad_args)
            assert exc_info.value.code != 0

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
        assert summary["top_patterns"][0]["pattern_seq_truncated"] is False
        assert summary["runtime_ms"] >= 0.0

        loaded_idx = seqclust.SeqClustIndex.load(out_dir / "seqclust_interval_index.json")
        hits = loaded_idx.query("chr1", 50, 50)
        assert len(hits) == 1
        assert hits[0]["pattern_seq"] == "GC"
        assert hits[0]["sample_ids"] == ["S1", "S2"]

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
    def test_cigar_percentages_all_seven_feature_classes_and_ties(self) -> None:
        # 1) INDEL_ENRICHED: del_pct=10% + ins_pct=5% = 15% >= 15%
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

        # 2) VARIANT_MISMATCH_RICH: indel=5% (<15), mismatch=25% (>=20)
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

        # 7) H1: base_cov == 0 and aligned_cov == 0 -> UNCOVERED (NEVER LOW_QUALITY_COMPLEX!)
        r_zero = contigclust.Phase1Record(
            *make_phase1_row(
                "chr1", 7, "NA12878", cigar_match=0, base_cov=0, aligned_cov=0, qual3=0
            )
        )
        f_zero = contigclust.compute_base_features(r_zero)
        assert f_zero.consensus_base == "N"
        assert f_zero.match_pct == 0.0
        assert f_zero.indel_pct == 0.0
        assert f_zero.class_label == contigclust.CLASS_UNCOVERED

        # 8) M1: 50/50 dominant nucleotide tie -> IUPAC 'N', and quality tie -> higher bin (2, not 1)
        r_tie = contigclust.Phase1Record(
            *make_phase1_row(
                "chr1",
                8,
                "NA12878",
                A_cov=10,
                T_cov=10,
                cigar_match=20,
                base_cov=20,
                qual1=10,
                qual2=10,
                qual3=0,
                gc_pct=0.0,
            )
        )
        f_tie = contigclust.compute_base_features(r_tie)
        assert f_tie.consensus_base == "N"
        assert f_tie.dominant_qual == 2
        assert f_tie.class_label == contigclust.CLASS_CONSERVED_MATCH

    def test_regional_sliding_window_gc_and_cpg_island(self, tmp_path: Path) -> None:
        """
        Regression test for C4:
          - Realistic 100-bp mixed alternating DNA (ACGTATGC...) stays 1 intact
            CONSERVED_MATCH contig under default gc_window=50 (NOT shattered into 1-2 bp).
          - A true 50-bp GC-rich CpG island classifies as 1 intact HIGH_GC_CONSERVED contig.
        """
        mixed_motif = "ACGTATGC"
        mixed_seq = (mixed_motif * 13)[:100]  # 100 bp, exact 50% GC overall
        rows_mixed = [
            make_simple_base_row("chr1", 100 + i, "NA12878", nt, depth=20)
            for i, nt in enumerate(mixed_seq)
        ]
        p_mixed = write_phase1_file(tmp_path / "mixed_dna.tsv", rows_mixed)

        # Default gc_window=50 -> 1 intact 100-bp CONSERVED_MATCH contig!
        res_win50 = contigclust.run_contigclust(p_mixed, tmp_path / "out_win50", gc_window=50)
        assert len(res_win50["contigs"]) == 1
        c = res_win50["contigs"][0]
        assert c.class_label == contigclust.CLASS_CONSERVED_MATCH
        assert c.length_bp == 100
        assert c.consensus_seq == mixed_seq

        # True 50-bp GC-rich CpG island (80% GC: CGGCG repeated 10x) -> 1 intact HIGH_GC_CONSERVED contig
        cpg_seq = "CGGCG" * 10  # 50 bp, 100% GC -> even 80% GC with 'A' every 5th base
        cpg_seq_80 = "CGCGA" * 10  # 50 bp, 80% GC >= 60%
        rows_cpg = [
            make_simple_base_row("chr2", 1000 + i, "NA12878", nt, depth=25)
            for i, nt in enumerate(cpg_seq_80)
        ]
        p_cpg = write_phase1_file(tmp_path / "cpg.tsv", rows_cpg)
        res_cpg = contigclust.run_contigclust(p_cpg, tmp_path / "out_cpg", gc_window=50)
        assert len(res_cpg["contigs"]) == 1
        c_cpg = res_cpg["contigs"][0]
        assert c_cpg.class_label == contigclust.CLASS_HIGH_GC_CONSERVED
        assert c_cpg.length_bp == 50
        assert c_cpg.mean_gc_pct == pytest.approx(80.0, abs=1.0)
        assert len(cpg_seq) == 50

        # gc_window=1 falls back to per-base gc_pct (shattering mixed DNA at every AT/GC flip)
        res_win1 = contigclust.run_contigclust(p_mixed, tmp_path / "out_win1", gc_window=1)
        assert len(res_win1["contigs"]) > 20

    def test_max_gap_intervening_class_disjointness_and_dedup(self, tmp_path: Path) -> None:
        """
        Regression test for C3:
          - pos 10 CONSERVED_MATCH, pos 11 INDEL_ENRICHED, pos 12 CONSERVED_MATCH with max_gap=2
            MUST emit 3 strictly disjoint contigs ([10..10], [11..11], [12..12]) with ZERO overlap!
          - Duplicate (sample_id, chrom, pos) keeps the higher base_cov row before segmentation.
        """
        rows = [
            make_phase1_row("chr1", 10, "NA12878", A_cov=20, cigar_match=20, qual3=20, gc_pct=0.0),
            # Duplicate at pos 10 with LOWER base_cov -> must NOT overwrite 20x row
            make_phase1_row(
                "chr1", 10, "NA12878", T_cov=5, cigar_match=1, cigar_del=4, base_cov=5, qual3=5, gc_pct=0.0
            ),
            # Intervening INDEL_ENRICHED at pos 11
            make_phase1_row(
                "chr1", 11, "NA12878", C_cov=15, cigar_match=15, cigar_del=5, base_cov=20, qual3=20, gc_pct=0.0
            ),
            # CONSERVED_MATCH at pos 12 (within max_gap=2 of pos 10, but separated by pos 11!)
            make_phase1_row("chr1", 12, "NA12878", T_cov=20, cigar_match=20, qual3=20, gc_pct=0.0),
        ]

        # Direct segment_contigs verification
        annotated = [
            contigclust.compute_base_features(contigclust.Phase1Record(*r)) for r in rows
        ]
        contigs_direct = contigclust.segment_contigs(annotated, max_gap=2)
        assert [
            (c.start, c.end, c.class_label, c.consensus_seq, c.mean_cov)
            for c in contigs_direct
        ] == [
            (10, 10, contigclust.CLASS_CONSERVED_MATCH, "A", 20.0),
            (11, 11, contigclust.CLASS_INDEL_ENRICHED, "C", 20.0),
            (12, 12, contigclust.CLASS_CONSERVED_MATCH, "T", 20.0),
        ]

        # End-to-end streaming pipeline verification
        in_file = write_phase1_file(tmp_path / "disjoint.tsv", rows)
        res = contigclust.run_contigclust(in_file, tmp_path / "out_disjoint", max_gap=2, gc_window=1)
        contigs = res["contigs"]
        assert [(c.start, c.end, c.class_label) for c in contigs] == [
            (10, 10, contigclust.CLASS_CONSERVED_MATCH),
            (11, 11, contigclust.CLASS_INDEL_ENRICHED),
            (12, 12, contigclust.CLASS_CONSERVED_MATCH),
        ]
        # Verify strict disjointness across all emitted contigs
        for prev_c, next_c in zip(contigs, contigs[1:]):
            assert prev_c.end < next_c.start

    def test_base_weighted_overall_mean_cov_and_longest_truncation(
        self, tmp_path: Path
    ) -> None:
        """
        Regression test for M5 & summary truncation:
          - 100 bp at 40x + 1 bp at 2x -> overall_mean_cov ~= 39.6238x (NOT 21.0x!).
          - A >200 bp longest contig truncates consensus_seq preview in summary JSON
            while keeping full sequence in contigclust_contigs.tsv.
        """
        rows = [
            make_phase1_row("chr1", pos, "NA12878", A_cov=40, cigar_match=40, qual3=40, gc_pct=0.0)
            for pos in range(1, 101)
        ]
        # 1 bp INDEL_ENRICHED at 2x
        rows.append(
            make_phase1_row(
                "chr1", 101, "NA12878", T_cov=1, cigar_match=1, cigar_del=1, base_cov=2, qual3=2, gc_pct=0.0
            )
        )
        in_file = write_phase1_file(tmp_path / "weighted_cov.tsv", rows)
        res = contigclust.run_contigclust(in_file, tmp_path / "out_wcov", gc_window=50)
        expected_weighted = (100 * 40.0 + 1 * 2.0) / 101.0
        assert res["summary"]["coverage_stats"]["overall_mean_cov"] == pytest.approx(
            expected_weighted, abs=1e-3
        )
        assert res["summary"]["coverage_stats"]["overall_mean_cov"] > 39.0
        assert res["summary"]["coverage_stats"]["total_covered_bases"] == 101

        # Verify >200 bp longest_contig truncation in summary JSON
        long_rows = [
            make_phase1_row("chr1", pos, "NA12878", A_cov=30, cigar_match=30, qual3=30, gc_pct=0.0)
            for pos in range(1, 251)
        ]
        p_long = write_phase1_file(tmp_path / "long_contig.tsv", long_rows)
        res_long = contigclust.run_contigclust(p_long, tmp_path / "out_long", gc_window=50)
        lc = res_long["summary"]["longest_contig"]
        assert lc["length_bp"] == 250
        assert lc["consensus_seq_truncated"] is True
        assert len(lc["consensus_seq"]) == contigclust.SUMMARY_SEQ_PREVIEW_LEN
        tsv_lines = (tmp_path / "out_long" / "contigclust_contigs.tsv").read_text(
            encoding="utf-8"
        ).splitlines()
        assert len(tsv_lines[1].split("\t")[7]) == 250

    def test_single_pass_segmentation_gap_splitting_and_consensus(self) -> None:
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
            (c.start, c.end, c.length_bp, c.covered_bases, c.class_label, c.consensus_seq)
            for c in contigs_g2
        ] == [
            (10, 15, 6, 5, contigclust.CLASS_CONSERVED_MATCH, "ATANTA"),
            (16, 17, 2, 2, contigclust.CLASS_HIGH_GC_CONSERVED, "GC"),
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

        # Verify unused `max_start` was removed from leaf blocks and directory nodes
        raw_idx = json.loads(idx_path.read_text(encoding="utf-8"))
        for cidx in raw_idx["chromosomes"].values():
            for b in cidx["leaf_blocks"]:
                assert "max_start" not in b
            for level in cidx["directory_levels"]:
                for node in level:
                    assert "max_start" not in node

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

    def test_p3_cli_validation_and_artifact_exports(self, tmp_path: Path) -> None:
        # Cover all 7 feature classes (including UNCOVERED) in one sample profile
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
            # UNCOVERED (pos 12)
            make_phase1_row(
                "chr1", 12, "NA12878", cigar_match=0, base_cov=0, aligned_cov=0, qual3=0, gc_pct=0.0
            ),
        ]
        in_file = write_phase1_file(tmp_path / "p1_all7.tsv.gz", rows, include_header=True, gzipped=True)
        out_dir = tmp_path / "p3_out"

        # Upfront CLI parameter validation must reject invalid thresholds / window / gap / block_size
        for bad_args in (
            ["--input", str(in_file), "--out-dir", str(out_dir), "--indel-thresh", "-1"],
            ["--input", str(in_file), "--out-dir", str(out_dir), "--mismatch-thresh", "105"],
            ["--input", str(in_file), "--out-dir", str(out_dir), "--match-thresh", "101"],
            ["--input", str(in_file), "--out-dir", str(out_dir), "--high-gc-thresh", "-5"],
            ["--input", str(in_file), "--out-dir", str(out_dir), "--max-gap", "0"],
            ["--input", str(in_file), "--out-dir", str(out_dir), "--block-size", "0"],
            ["--input", str(in_file), "--out-dir", str(out_dir), "--gc-window", "0"],
        ):
            with pytest.raises(SystemExit) as exc_info:
                contigclust.main(bad_args)
            assert exc_info.value.code != 0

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
                "--gc-window",
                "1",
            ]
        )
        assert rc == 0

        tsv_lines = (out_dir / "contigclust_contigs.tsv").read_text(encoding="utf-8").splitlines()
        assert tsv_lines[0].split("\t") == list(contigclust.CONTIG_TSV_COLUMNS)
        assert len(tsv_lines) == 8  # header + 7 contigs

        summary = json.loads((out_dir / "p3_contigclust_summary.json").read_text(encoding="utf-8"))
        assert summary["total_samples"] == 1
        assert summary["total_input_rows"] == 12
        assert summary["total_contigs"] == 7
        for cls_name in contigclust.ALL_FEATURE_CLASSES:
            assert summary["class_distribution"][cls_name] == 1
        assert summary["longest_contig"]["class_label"] == contigclust.CLASS_HIGH_GC_CONSERVED
        assert summary["longest_contig"]["consensus_seq"] == "GCG"
        assert summary["longest_contig"]["length_bp"] == 3
        assert summary["longest_contig"]["consensus_seq_truncated"] is False
        assert summary["coverage_stats"]["overall_mean_cov"] == pytest.approx((11 * 20.0) / 12.0, abs=1e-3)
        assert summary["parameters"]["gc_window"] == 1
        assert summary["index_stats"]["total_leaf_blocks"] == 4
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
        assert 'REAL_HOME="${REAL_HOME:-$HOME}"' in text
        assert 'rm -f "$OUT_DIR"/*.parquet "$OUT_DIR"/*.tsv "$OUT_DIR"/*.json' in text
        assert 'read -r -a INPUT_ARR <<< "$LOCAL_INPUTS"' in text
        assert "command -v hdfs" in text
        assert 'hdfs dfs -test -e "$HDFS_P1_REPO"' in text
        assert '[ "${SKIP_HDFS_UPLOAD:-0}" = "0" ]' in text
        assert "2>/dev/null || true" not in text
        assert "/genomic_output/phase1/repo" in text
        assert expected_out_hdfs in text
        assert expected_script in text
        for forbidden in ("Anas", "Anas7271", "Samaddar"):
            assert forbidden not in text

    def test_p2_and_p3_runner_specific_features(self) -> None:
        p2_text = (REPO_ROOT / "Phase2/p21.sh").read_text(encoding="utf-8")
        assert "WARNING:" in p2_text
        assert "DETECTED_SAMPLES" in p2_text

        p3_text = (REPO_ROOT / "Phase3/p31.sh").read_text(encoding="utf-8")
        assert 'GC_WINDOW="${GC_WINDOW:-50}"' in p3_text
        assert '--gc-window "$GC_WINDOW"' in p3_text
