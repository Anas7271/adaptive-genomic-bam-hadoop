#!/usr/bin/env python3
"""
contigclust.py — Phase 3: Single-Individual Feature-Based Contig Segmentation (ContigClust).

GenoBalance — Final Year Group Research Project.
Performs base-level CIGAR, coverage, quality, and GC feature classification over
the Phase 1 18-column reusable repository (Parquet, TSV.GZ, or TSV), segments
same-class runs into annotated genomic contigs in a single pass, and builds a
Multilevel B+-Style Block + Interval Index (`ContigMultilevelIndex`) for pruned
range and attribute queries.
"""

from __future__ import annotations

import argparse
import gzip
import json
import sys
import time
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Dict, Iterator, List, Optional, Sequence, Set, Tuple, Union

PHASE1_COLUMNS: Tuple[str, ...] = (
    "chrom",
    "pos",
    "sample_id",
    "base_cov",
    "A_cov",
    "T_cov",
    "C_cov",
    "G_cov",
    "cigar_match",
    "cigar_mismatch",
    "cigar_del",
    "cigar_ins",
    "qual0",
    "qual1",
    "qual2",
    "qual3",
    "aligned_cov",
    "gc_pct",
)

CONTIG_TSV_COLUMNS: Tuple[str, ...] = (
    "contig_id",
    "sample_id",
    "chrom",
    "start",
    "end",
    "length_bp",
    "class_label",
    "consensus_seq",
    "mean_cov",
    "mean_match_pct",
    "mean_mismatch_pct",
    "mean_indel_pct",
    "mean_gc_pct",
    "dominant_qual_bin",
)

CLASS_INDEL_ENRICHED = "INDEL_ENRICHED"
CLASS_VARIANT_MISMATCH_RICH = "VARIANT_MISMATCH_RICH"
CLASS_LOW_QUALITY_COMPLEX = "LOW_QUALITY_COMPLEX"
CLASS_HIGH_GC_CONSERVED = "HIGH_GC_CONSERVED"
CLASS_CONSERVED_MATCH = "CONSERVED_MATCH"
CLASS_MIXED_FEATURE = "MIXED_FEATURE"

ALL_FEATURE_CLASSES: Tuple[str, ...] = (
    CLASS_INDEL_ENRICHED,
    CLASS_VARIANT_MISMATCH_RICH,
    CLASS_LOW_QUALITY_COMPLEX,
    CLASS_HIGH_GC_CONSERVED,
    CLASS_CONSERVED_MATCH,
    CLASS_MIXED_FEATURE,
)


@dataclass(frozen=True, slots=True)
class Phase1Record:
    """Single 18-column base-level profile row emitted by Phase 1."""

    chrom: str
    pos: int
    sample_id: str
    base_cov: int
    A_cov: int
    T_cov: int
    C_cov: int
    G_cov: int
    cigar_match: int
    cigar_mismatch: int
    cigar_del: int
    cigar_ins: int
    qual0: int
    qual1: int
    qual2: int
    qual3: int
    aligned_cov: int
    gc_pct: float


@dataclass(frozen=True, slots=True)
class AnnotatedPosition:
    """Feature percentages, consensus nucleotide, and assigned class at one position."""

    chrom: str
    pos: int
    sample_id: str
    base_cov: int
    match_pct: float
    mismatch_pct: float
    del_pct: float
    ins_pct: float
    indel_pct: float
    gc_pct: float
    dominant_qual: int
    qual_counts: Tuple[int, int, int, int]
    consensus_base: str
    class_label: str


@dataclass(frozen=True, slots=True)
class GenomicContig:
    """Segmented contiguous genomic interval sharing a uniform feature class."""

    contig_id: str
    sample_id: str
    chrom: str
    start: int
    end: int
    length_bp: int
    class_label: str
    consensus_seq: str
    mean_cov: float
    mean_match_pct: float
    mean_mismatch_pct: float
    mean_indel_pct: float
    mean_gc_pct: float
    dominant_qual_bin: int

    def to_dict(self) -> Dict[str, Any]:
        return {
            "contig_id": self.contig_id,
            "sample_id": self.sample_id,
            "chrom": self.chrom,
            "start": self.start,
            "end": self.end,
            "length_bp": self.length_bp,
            "class_label": self.class_label,
            "consensus_seq": self.consensus_seq,
            "mean_cov": self.mean_cov,
            "mean_match_pct": self.mean_match_pct,
            "mean_mismatch_pct": self.mean_mismatch_pct,
            "mean_indel_pct": self.mean_indel_pct,
            "mean_gc_pct": self.mean_gc_pct,
            "dominant_qual_bin": self.dominant_qual_bin,
        }


# ---------------------------------------------------------------------------
# Phase 1 Repository Loader (.parquet, .tsv.gz, .tsv — headered & headerless)
# ---------------------------------------------------------------------------


def _normalize_paths(paths: Union[str, Path, Sequence[Union[str, Path]]]) -> List[Path]:
    if isinstance(paths, (str, Path)):
        return [Path(paths)]
    return [Path(p) for p in paths]


def _is_header_row(parts: List[str]) -> bool:
    if len(parts) < 18:
        return False
    if parts[0].strip().lower() == "chrom" and parts[1].strip().lower() == "pos":
        return True
    try:
        int(parts[1])
        return False
    except ValueError:
        return True


def _parse_tsv_record(parts: List[str], col_idx: Sequence[int]) -> Phase1Record:
    return Phase1Record(
        chrom=parts[col_idx[0]],
        pos=int(parts[col_idx[1]]),
        sample_id=parts[col_idx[2]],
        base_cov=int(parts[col_idx[3]]),
        A_cov=int(parts[col_idx[4]]),
        T_cov=int(parts[col_idx[5]]),
        C_cov=int(parts[col_idx[6]]),
        G_cov=int(parts[col_idx[7]]),
        cigar_match=int(parts[col_idx[8]]),
        cigar_mismatch=int(parts[col_idx[9]]),
        cigar_del=int(parts[col_idx[10]]),
        cigar_ins=int(parts[col_idx[11]]),
        qual0=int(parts[col_idx[12]]),
        qual1=int(parts[col_idx[13]]),
        qual2=int(parts[col_idx[14]]),
        qual3=int(parts[col_idx[15]]),
        aligned_cov=int(parts[col_idx[16]]),
        gc_pct=float(parts[col_idx[17]]),
    )


def _iter_tsv_file(path: Path, sample_id: Optional[str]) -> Iterator[Phase1Record]:
    opener = gzip.open if path.name.lower().endswith(".gz") else open
    col_idx: List[int] = list(range(18))
    checked_header = False

    with opener(path, "rt", encoding="utf-8") as fh:
        for line_num, raw_line in enumerate(fh, start=1):
            line = raw_line.rstrip("\r\n")
            if not line:
                continue
            parts = line.split("\t")
            if len(parts) < 18:
                raise ValueError(
                    f"{path}:{line_num}: expected 18 tab-separated Phase 1 columns, got {len(parts)}"
                )
            if not checked_header:
                checked_header = True
                if _is_header_row(parts):
                    name_to_idx = {name.strip(): idx for idx, name in enumerate(parts)}
                    missing = [col for col in PHASE1_COLUMNS if col not in name_to_idx]
                    if missing:
                        raise ValueError(
                            f"{path}: header missing required Phase 1 columns: {missing}"
                        )
                    col_idx = [name_to_idx[col] for col in PHASE1_COLUMNS]
                    continue
            if sample_id is not None and parts[col_idx[2]] != sample_id:
                continue
            yield _parse_tsv_record(parts, col_idx)


def _iter_parquet_file(path: Path, sample_id: Optional[str]) -> Iterator[Phase1Record]:
    try:
        import pyarrow.parquet as pq
    except ImportError as exc:
        raise RuntimeError(
            "Reading Parquet files requires 'pyarrow' to be installed. "
            "Install pyarrow or supply .tsv / .tsv.gz Phase 1 files."
        ) from exc

    parquet_file = pq.ParquetFile(str(path))
    for batch in parquet_file.iter_batches(columns=list(PHASE1_COLUMNS)):
        cols = [batch.column(i).to_pylist() for i in range(18)]
        for i in range(batch.num_rows):
            rec_sample = str(cols[2][i])
            if sample_id is not None and rec_sample != sample_id:
                continue
            yield Phase1Record(
                chrom=str(cols[0][i]),
                pos=int(cols[1][i]),
                sample_id=rec_sample,
                base_cov=int(cols[3][i]),
                A_cov=int(cols[4][i]),
                T_cov=int(cols[5][i]),
                C_cov=int(cols[6][i]),
                G_cov=int(cols[7][i]),
                cigar_match=int(cols[8][i]),
                cigar_mismatch=int(cols[9][i]),
                cigar_del=int(cols[10][i]),
                cigar_ins=int(cols[11][i]),
                qual0=int(cols[12][i]),
                qual1=int(cols[13][i]),
                qual2=int(cols[14][i]),
                qual3=int(cols[15][i]),
                aligned_cov=int(cols[16][i]),
                gc_pct=float(cols[17][i]),
            )


def iter_phase1_profiles(
    paths: Union[str, Path, Sequence[Union[str, Path]]],
    sample_id: Optional[str] = None,
) -> Iterator[Phase1Record]:
    """Stream Phase 1 18-column profile rows, optionally filtered to one sample_id."""
    for path in _normalize_paths(paths):
        if not path.exists():
            raise FileNotFoundError(f"Phase 1 profile file not found: {path}")
        if path.name.lower().endswith(".parquet"):
            yield from _iter_parquet_file(path, sample_id=sample_id)
        else:
            yield from _iter_tsv_file(path, sample_id=sample_id)


def load_phase1_profiles(
    paths: Union[str, Path, Sequence[Union[str, Path]]],
    sample_id: Optional[str] = None,
) -> List[Phase1Record]:
    """Load Phase 1 18-column profile rows from .parquet, .tsv.gz, or .tsv files."""
    return list(iter_phase1_profiles(paths, sample_id=sample_id))


# ---------------------------------------------------------------------------
# Feature Computation, Deterministic Classification & Single-Pass Segmentation
# ---------------------------------------------------------------------------


def assign_feature_class(
    match_pct: float,
    mismatch_pct: float,
    indel_pct: float,
    dominant_qual: int,
    gc_pct: float,
    indel_thresh: float = 15.0,
    mismatch_thresh: float = 20.0,
    match_thresh: float = 85.0,
    high_gc_thresh: float = 60.0,
) -> str:
    """
    Deterministically classify a base position into one of six genomic feature classes:
      1. INDEL_ENRICHED        if indel_pct >= indel_thresh (default 15.0%)
      2. VARIANT_MISMATCH_RICH if mismatch_pct >= mismatch_thresh (default 20.0%)
      3. LOW_QUALITY_COMPLEX   if dominant_qual <= 1
      4. HIGH_GC_CONSERVED     if match_pct >= match_thresh (85.0%) and gc_pct >= high_gc_thresh (60.0%)
      5. CONSERVED_MATCH       if match_pct >= match_thresh (85.0%)
      6. MIXED_FEATURE         otherwise
    """
    if indel_pct >= indel_thresh:
        return CLASS_INDEL_ENRICHED
    if mismatch_pct >= mismatch_thresh:
        return CLASS_VARIANT_MISMATCH_RICH
    if dominant_qual <= 1:
        return CLASS_LOW_QUALITY_COMPLEX
    if match_pct >= match_thresh and gc_pct >= high_gc_thresh:
        return CLASS_HIGH_GC_CONSERVED
    if match_pct >= match_thresh:
        return CLASS_CONSERVED_MATCH
    return CLASS_MIXED_FEATURE


def compute_base_features(
    record: Phase1Record,
    indel_thresh: float = 15.0,
    mismatch_thresh: float = 20.0,
    match_thresh: float = 85.0,
    high_gc_thresh: float = 60.0,
) -> AnnotatedPosition:
    """Compute CIGAR percentages, dominant quality bin, consensus base, and feature class."""
    cov = record.base_cov
    if cov > 0:
        match_pct = (record.cigar_match / cov) * 100.0
        mismatch_pct = (record.cigar_mismatch / cov) * 100.0
        del_pct = (record.cigar_del / cov) * 100.0
        ins_pct = (record.cigar_ins / cov) * 100.0
    else:
        match_pct = 0.0
        mismatch_pct = 0.0
        del_pct = 0.0
        ins_pct = 0.0
    indel_pct = del_pct + ins_pct

    qual_counts = (record.qual0, record.qual1, record.qual2, record.qual3)
    dominant_qual = max(range(4), key=lambda idx: qual_counts[idx])

    atcg = (
        ("A", record.A_cov),
        ("T", record.T_cov),
        ("C", record.C_cov),
        ("G", record.G_cov),
    )
    if max(cnt for _, cnt in atcg) <= 0:
        consensus_base = "N"
    else:
        consensus_base = max(atcg, key=lambda item: item[1])[0]

    label = assign_feature_class(
        match_pct=match_pct,
        mismatch_pct=mismatch_pct,
        indel_pct=indel_pct,
        dominant_qual=dominant_qual,
        gc_pct=record.gc_pct,
        indel_thresh=indel_thresh,
        mismatch_thresh=mismatch_thresh,
        match_thresh=match_thresh,
        high_gc_thresh=high_gc_thresh,
    )

    return AnnotatedPosition(
        chrom=record.chrom,
        pos=record.pos,
        sample_id=record.sample_id,
        base_cov=record.base_cov,
        match_pct=match_pct,
        mismatch_pct=mismatch_pct,
        del_pct=del_pct,
        ins_pct=ins_pct,
        indel_pct=indel_pct,
        gc_pct=record.gc_pct,
        dominant_qual=dominant_qual,
        qual_counts=qual_counts,
        consensus_base=consensus_base,
        class_label=label,
    )


def _finalize_contig_run(
    sample_id: str,
    chrom: str,
    class_label: str,
    run: Sequence[AnnotatedPosition],
) -> GenomicContig:
    start = run[0].pos
    end = run[-1].pos
    length_bp = end - start + 1
    n = len(run)

    seq_parts: List[str] = [run[0].consensus_base]
    for prev_item, cur_item in zip(run, run[1:]):
        gap = cur_item.pos - prev_item.pos - 1
        if gap > 0:
            seq_parts.append("N" * gap)
        seq_parts.append(cur_item.consensus_base)
    consensus_seq = "".join(seq_parts)

    q_totals = [0, 0, 0, 0]
    cov_sum = 0.0
    match_sum = 0.0
    mismatch_sum = 0.0
    indel_sum = 0.0
    gc_sum = 0.0

    for item in run:
        cov_sum += item.base_cov
        match_sum += item.match_pct
        mismatch_sum += item.mismatch_pct
        indel_sum += item.indel_pct
        gc_sum += item.gc_pct
        q_totals[0] += item.qual_counts[0]
        q_totals[1] += item.qual_counts[1]
        q_totals[2] += item.qual_counts[2]
        q_totals[3] += item.qual_counts[3]

    dominant_qual_bin = max(range(4), key=lambda idx: q_totals[idx])

    return GenomicContig(
        contig_id="",
        sample_id=sample_id,
        chrom=chrom,
        start=start,
        end=end,
        length_bp=length_bp,
        class_label=class_label,
        consensus_seq=consensus_seq,
        mean_cov=round(cov_sum / n, 4),
        mean_match_pct=round(match_sum / n, 4),
        mean_mismatch_pct=round(mismatch_sum / n, 4),
        mean_indel_pct=round(indel_sum / n, 4),
        mean_gc_pct=round(gc_sum / n, 4),
        dominant_qual_bin=dominant_qual_bin,
    )


def segment_contigs(
    annotated: Sequence[AnnotatedPosition],
    max_gap: int = 1,
) -> List[GenomicContig]:
    """
    Group annotated positions by (sample_id, chrom, class_label), sort ascending
    by `pos`, and execute single-pass segmentation merging consecutive positions
    with `pos - prev_pos <= max_gap`.
    """
    if max_gap < 1:
        raise ValueError("max_gap must be >= 1.")

    grouped: Dict[Tuple[str, str, str], List[AnnotatedPosition]] = defaultdict(list)
    for item in annotated:
        grouped[(item.sample_id, item.chrom, item.class_label)].append(item)

    raw_contigs: List[GenomicContig] = []
    for (sample_id, chrom, class_label), positions in grouped.items():
        positions.sort(key=lambda p: p.pos)

        # Deduplicate duplicate coordinates within a group (keep latest)
        deduped: List[AnnotatedPosition] = []
        for pos_item in positions:
            if deduped and deduped[-1].pos == pos_item.pos:
                deduped[-1] = pos_item
            else:
                deduped.append(pos_item)

        current_run: List[AnnotatedPosition] = [deduped[0]]
        for pos_item in deduped[1:]:
            if (pos_item.pos - current_run[-1].pos) <= max_gap:
                current_run.append(pos_item)
            else:
                raw_contigs.append(
                    _finalize_contig_run(sample_id, chrom, class_label, current_run)
                )
                current_run = [pos_item]
        raw_contigs.append(
            _finalize_contig_run(sample_id, chrom, class_label, current_run)
        )

    raw_contigs.sort(
        key=lambda c: (c.chrom, c.start, c.end, c.sample_id, c.class_label)
    )
    return [
        GenomicContig(
            contig_id=f"P3_{idx:06d}",
            sample_id=c.sample_id,
            chrom=c.chrom,
            start=c.start,
            end=c.end,
            length_bp=c.length_bp,
            class_label=c.class_label,
            consensus_seq=c.consensus_seq,
            mean_cov=c.mean_cov,
            mean_match_pct=c.mean_match_pct,
            mean_mismatch_pct=c.mean_mismatch_pct,
            mean_indel_pct=c.mean_indel_pct,
            mean_gc_pct=c.mean_gc_pct,
            dominant_qual_bin=c.dominant_qual_bin,
        )
        for idx, c in enumerate(raw_contigs, start=1)
    ]


# ---------------------------------------------------------------------------
# Multilevel B+-Style Block + Interval Index (`ContigMultilevelIndex`)
# ---------------------------------------------------------------------------


class ContigMultilevelIndex:
    """
    Per-chromosome Multilevel B+-Style Block + Interval Index.

    Leaf blocks hold up to `block_size` contigs sorted by `(chrom, start)`,
    augmented with `(min_start, max_start, max_end, class_labels, sample_ids)`.
    Internal directory levels group blocks bottom-up with branching factor
    `max(2, block_size)` so range and attribute queries prune whole subtrees
    before scanning matching leaf blocks.
    """

    def __init__(
        self,
        block_size: int,
        chrom_indexes: Dict[str, Dict[str, Any]],
        total_contigs: int,
    ) -> None:
        self.block_size: int = block_size
        self.chrom_indexes: Dict[str, Dict[str, Any]] = chrom_indexes
        self.total_contigs: int = total_contigs

    @classmethod
    def build(
        cls,
        contigs: Sequence[GenomicContig],
        block_size: int = 32,
    ) -> "ContigMultilevelIndex":
        if block_size < 1:
            raise ValueError("block_size must be >= 1.")

        by_chrom: Dict[str, List[GenomicContig]] = defaultdict(list)
        for contig in contigs:
            by_chrom[contig.chrom].append(contig)

        fanout = max(2, block_size)
        chrom_indexes: Dict[str, Dict[str, Any]] = {}

        for chrom in sorted(by_chrom.keys()):
            sorted_contigs = sorted(
                by_chrom[chrom],
                key=lambda c: (c.start, c.end, c.sample_id, c.contig_id),
            )

            # Level 0: Leaf blocks
            leaf_blocks: List[Dict[str, Any]] = []
            for block_id, offset in enumerate(range(0, len(sorted_contigs), block_size)):
                chunk = sorted_contigs[offset : offset + block_size]
                entries = [c.to_dict() for c in chunk]
                leaf_blocks.append(
                    {
                        "block_id": block_id,
                        "min_start": chunk[0].start,
                        "max_start": chunk[-1].start,
                        "max_end": max(c.end for c in chunk),
                        "class_labels": sorted({c.class_label for c in chunk}),
                        "sample_ids": sorted({c.sample_id for c in chunk}),
                        "entries": entries,
                    }
                )

            # Levels 1..H: Internal B+-style directory levels
            directory_levels: List[List[Dict[str, Any]]] = []
            current_nodes: List[Dict[str, Any]] = leaf_blocks
            while len(current_nodes) > 1:
                parent_level: List[Dict[str, Any]] = []
                for parent_id, offset in enumerate(range(0, len(current_nodes), fanout)):
                    children = current_nodes[offset : offset + fanout]
                    child_indices = list(range(offset, offset + len(children)))
                    cls_union: Set[str] = set()
                    smp_union: Set[str] = set()
                    for ch in children:
                        cls_union.update(ch["class_labels"])
                        smp_union.update(ch["sample_ids"])
                    parent_level.append(
                        {
                            "node_id": parent_id,
                            "min_start": min(ch["min_start"] for ch in children),
                            "max_start": max(ch["max_start"] for ch in children),
                            "max_end": max(ch["max_end"] for ch in children),
                            "class_labels": sorted(cls_union),
                            "sample_ids": sorted(smp_union),
                            "child_indices": child_indices,
                        }
                    )
                directory_levels.append(parent_level)
                current_nodes = parent_level

            chrom_indexes[chrom] = {
                "contig_count": len(sorted_contigs),
                "leaf_block_count": len(leaf_blocks),
                "tree_levels": 1 + len(directory_levels),
                "min_start": leaf_blocks[0]["min_start"],
                "max_end": max(b["max_end"] for b in leaf_blocks),
                "leaf_blocks": leaf_blocks,
                "directory_levels": directory_levels,
            }

        return cls(
            block_size=block_size,
            chrom_indexes=chrom_indexes,
            total_contigs=len(contigs),
        )

    @staticmethod
    def _node_may_match(
        node: Dict[str, Any],
        start: int,
        end: int,
        class_label: Optional[str],
        sample_id: Optional[str],
    ) -> bool:
        if node["min_start"] > end or node["max_end"] < start:
            return False
        if class_label is not None and class_label not in node["class_labels"]:
            return False
        if sample_id is not None and sample_id not in node["sample_ids"]:
            return False
        return True

    def query(
        self,
        chrom: str,
        start: int,
        end: int,
        class_label: Optional[str] = None,
        sample_id: Optional[str] = None,
    ) -> List[Dict[str, Any]]:
        """
        Pruned genomic range query on `chrom` over closed interval `[start, end]`,
        optionally filtered by `class_label` and/or `sample_id`.
        """
        if start > end:
            return []
        cidx = self.chrom_indexes.get(chrom)
        if not cidx:
            return []

        leaf_blocks: List[Dict[str, Any]] = cidx["leaf_blocks"]
        directory_levels: List[List[Dict[str, Any]]] = cidx["directory_levels"]

        # Descend internal directory levels from root (top) down to leaf block indices
        if directory_levels:
            active_indices: List[int] = list(range(len(directory_levels[-1])))
            for level_idx in range(len(directory_levels) - 1, -1, -1):
                level_nodes = directory_levels[level_idx]
                next_indices: List[int] = []
                for node_idx in active_indices:
                    node = level_nodes[node_idx]
                    if self._node_may_match(node, start, end, class_label, sample_id):
                        next_indices.extend(node["child_indices"])
                active_indices = next_indices
                if not active_indices:
                    return []
            candidate_leaf_indices = active_indices
        else:
            candidate_leaf_indices = list(range(len(leaf_blocks)))

        hits: List[Dict[str, Any]] = []
        for leaf_idx in candidate_leaf_indices:
            block = leaf_blocks[leaf_idx]
            if not self._node_may_match(block, start, end, class_label, sample_id):
                continue
            for entry in block["entries"]:
                if entry["start"] > end:
                    break
                if entry["end"] < start:
                    continue
                if class_label is not None and entry["class_label"] != class_label:
                    continue
                if sample_id is not None and entry["sample_id"] != sample_id:
                    continue
                hits.append(dict(entry))

        hits.sort(
            key=lambda h: (
                h["chrom"],
                h["start"],
                h["end"],
                h["sample_id"],
                h["contig_id"],
            )
        )
        return hits

    def stats(self) -> Dict[str, Any]:
        total_leaf_blocks = sum(
            c["leaf_block_count"] for c in self.chrom_indexes.values()
        )
        total_internal_nodes = sum(
            sum(len(level) for level in c["directory_levels"])
            for c in self.chrom_indexes.values()
        )
        max_levels = max(
            (c["tree_levels"] for c in self.chrom_indexes.values()),
            default=0,
        )
        return {
            "block_size": self.block_size,
            "total_leaf_blocks": total_leaf_blocks,
            "total_internal_nodes": total_internal_nodes,
            "max_tree_levels": max_levels,
            "chromosomes_indexed": len(self.chrom_indexes),
        }

    def to_dict(self) -> Dict[str, Any]:
        return {
            "index_type": "multilevel_bplus_block_interval_index",
            "version": "1.0",
            "block_size": self.block_size,
            "total_contigs": self.total_contigs,
            "index_stats": self.stats(),
            "chromosomes": self.chrom_indexes,
        }

    def save(self, path: Union[str, Path]) -> None:
        with open(path, "w", encoding="utf-8", newline="\n") as fh:
            json.dump(self.to_dict(), fh, indent=2)

    @classmethod
    def from_dict(cls, data: Dict[str, Any]) -> "ContigMultilevelIndex":
        return cls(
            block_size=int(data.get("block_size", 32)),
            chrom_indexes=data.get("chromosomes", {}),
            total_contigs=int(data.get("total_contigs", 0)),
        )

    @classmethod
    def load(cls, path: Union[str, Path]) -> "ContigMultilevelIndex":
        with open(path, "r", encoding="utf-8") as fh:
            return cls.from_dict(json.load(fh))


# ---------------------------------------------------------------------------
# Artifact Writers & Pipeline Entrypoint
# ---------------------------------------------------------------------------


def write_contigs_tsv(
    contigs: Sequence[GenomicContig],
    path: Union[str, Path],
) -> None:
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\t".join(CONTIG_TSV_COLUMNS) + "\n")
        for c in contigs:
            fh.write(
                f"{c.contig_id}\t{c.sample_id}\t{c.chrom}\t{c.start}\t{c.end}\t"
                f"{c.length_bp}\t{c.class_label}\t{c.consensus_seq}\t"
                f"{c.mean_cov}\t{c.mean_match_pct}\t{c.mean_mismatch_pct}\t"
                f"{c.mean_indel_pct}\t{c.mean_gc_pct}\t{c.dominant_qual_bin}\n"
            )


def write_contigs_parquet_if_available(
    contigs: Sequence[GenomicContig],
    path: Union[str, Path],
) -> bool:
    """Write Snappy-compressed Parquet output if `pyarrow` is installed."""
    try:
        import pyarrow as pa
        import pyarrow.parquet as pq
    except ImportError:
        return False

    schema = pa.schema(
        [
            ("contig_id", pa.string()),
            ("sample_id", pa.string()),
            ("chrom", pa.string()),
            ("start", pa.int64()),
            ("end", pa.int64()),
            ("length_bp", pa.int32()),
            ("class_label", pa.string()),
            ("consensus_seq", pa.string()),
            ("mean_cov", pa.float64()),
            ("mean_match_pct", pa.float64()),
            ("mean_mismatch_pct", pa.float64()),
            ("mean_indel_pct", pa.float64()),
            ("mean_gc_pct", pa.float64()),
            ("dominant_qual_bin", pa.int32()),
        ]
    )
    table = pa.table(
        {
            "contig_id": [c.contig_id for c in contigs],
            "sample_id": [c.sample_id for c in contigs],
            "chrom": [c.chrom for c in contigs],
            "start": [c.start for c in contigs],
            "end": [c.end for c in contigs],
            "length_bp": [c.length_bp for c in contigs],
            "class_label": [c.class_label for c in contigs],
            "consensus_seq": [c.consensus_seq for c in contigs],
            "mean_cov": [c.mean_cov for c in contigs],
            "mean_match_pct": [c.mean_match_pct for c in contigs],
            "mean_mismatch_pct": [c.mean_mismatch_pct for c in contigs],
            "mean_indel_pct": [c.mean_indel_pct for c in contigs],
            "mean_gc_pct": [c.mean_gc_pct for c in contigs],
            "dominant_qual_bin": [c.dominant_qual_bin for c in contigs],
        },
        schema=schema,
    )
    pq.write_table(table, str(path), compression="snappy")
    return True


def run_contigclust(
    input_paths: Union[str, Path, Sequence[Union[str, Path]]],
    out_dir: Union[str, Path],
    sample_id: Optional[str] = None,
    indel_thresh: float = 15.0,
    mismatch_thresh: float = 20.0,
    match_thresh: float = 85.0,
    high_gc_thresh: float = 60.0,
    max_gap: int = 1,
    block_size: int = 32,
) -> Dict[str, Any]:
    """Execute full Phase 3 ContigClust pipeline and emit TSV, optional Parquet, index, and summary."""
    t0 = time.perf_counter()
    out_path = Path(out_dir)
    out_path.mkdir(parents=True, exist_ok=True)

    records = load_phase1_profiles(input_paths, sample_id=sample_id)
    annotated = [
        compute_base_features(
            rec,
            indel_thresh=indel_thresh,
            mismatch_thresh=mismatch_thresh,
            match_thresh=match_thresh,
            high_gc_thresh=high_gc_thresh,
        )
        for rec in records
    ]
    contigs = segment_contigs(annotated, max_gap=max_gap)
    index = ContigMultilevelIndex.build(contigs, block_size=block_size)

    tsv_path = out_path / "contigclust_contigs.tsv"
    parquet_path = out_path / "contigclust_contigs.parquet"
    index_path = out_path / "contigclust_index.json"
    summary_path = out_path / "p3_contigclust_summary.json"

    write_contigs_tsv(contigs, tsv_path)
    parquet_written = write_contigs_parquet_if_available(contigs, parquet_path)
    index.save(index_path)

    runtime_ms = round((time.perf_counter() - t0) * 1000.0, 3)

    sample_ids = sorted({r.sample_id for r in records})
    class_distribution: Dict[str, int] = {cls_name: 0 for cls_name in ALL_FEATURE_CLASSES}
    class_bp_distribution: Dict[str, int] = {cls_name: 0 for cls_name in ALL_FEATURE_CLASSES}
    for contig in contigs:
        class_distribution[contig.class_label] = (
            class_distribution.get(contig.class_label, 0) + 1
        )
        class_bp_distribution[contig.class_label] = (
            class_bp_distribution.get(contig.class_label, 0) + contig.length_bp
        )

    longest_contig = (
        max(contigs, key=lambda c: (c.length_bp, c.mean_cov, c.contig_id)).to_dict()
        if contigs
        else None
    )

    if contigs:
        cov_values = [c.mean_cov for c in contigs]
        coverage_stats = {
            "min_mean_cov": round(min(cov_values), 4),
            "max_mean_cov": round(max(cov_values), 4),
            "overall_mean_cov": round(sum(cov_values) / len(cov_values), 4),
        }
    else:
        coverage_stats = {
            "min_mean_cov": 0.0,
            "max_mean_cov": 0.0,
            "overall_mean_cov": 0.0,
        }

    summary: Dict[str, Any] = {
        "pipeline_phase": "Phase 3 — ContigClust",
        "project": "GenoBalance — Final Year Group Research Project",
        "total_samples": len(sample_ids),
        "sample_ids": sample_ids,
        "total_input_rows": len(records),
        "total_contigs": len(contigs),
        "class_distribution": class_distribution,
        "class_bp_distribution": class_bp_distribution,
        "longest_contig": longest_contig,
        "coverage_stats": coverage_stats,
        "index_stats": index.stats(),
        "parameters": {
            "sample_id": sample_id,
            "indel_thresh": indel_thresh,
            "mismatch_thresh": mismatch_thresh,
            "match_thresh": match_thresh,
            "high_gc_thresh": high_gc_thresh,
            "max_gap": max_gap,
            "block_size": block_size,
        },
        "outputs": {
            "contigs_tsv": str(tsv_path),
            "contigs_parquet": str(parquet_path) if parquet_written else None,
            "index_json": str(index_path),
            "summary_json": str(summary_path),
        },
        "parquet_written": parquet_written,
        "runtime_ms": runtime_ms,
    }

    with open(summary_path, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(summary, fh, indent=2)

    return {
        "contigs": contigs,
        "index": index,
        "summary": summary,
    }


def build_arg_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Phase 3 (ContigClust): Single-individual feature-based contig segmentation."
    )
    parser.add_argument(
        "--input",
        nargs="+",
        required=True,
        help="One or more Phase 1 18-column profile files (.parquet, .tsv.gz, or .tsv).",
    )
    parser.add_argument(
        "--out-dir",
        required=True,
        help="Output directory for ContigClust TSV, optional Parquet, multilevel index, and summary.",
    )
    parser.add_argument(
        "--sample-id",
        default=None,
        help="Optional sample_id filter; processes all samples independently if omitted.",
    )
    parser.add_argument(
        "--indel-thresh",
        type=float,
        default=15.0,
        help="Minimum indel percentage (del_pct + ins_pct) for INDEL_ENRICHED (default: 15.0).",
    )
    parser.add_argument(
        "--mismatch-thresh",
        type=float,
        default=20.0,
        help="Minimum mismatch percentage for VARIANT_MISMATCH_RICH (default: 20.0).",
    )
    parser.add_argument(
        "--match-thresh",
        type=float,
        default=85.0,
        help="Minimum match percentage for CONSERVED_MATCH / HIGH_GC_CONSERVED (default: 85.0).",
    )
    parser.add_argument(
        "--high-gc-thresh",
        type=float,
        default=60.0,
        help="Minimum gc_pct for HIGH_GC_CONSERVED (default: 60.0).",
    )
    parser.add_argument(
        "--max-gap",
        type=int,
        default=1,
        help="Maximum coordinate delta (pos - prev_pos) merged into one contig (default: 1).",
    )
    parser.add_argument(
        "--block-size",
        type=int,
        default=32,
        help="Leaf block capacity for the multilevel B+-style interval index (default: 32).",
    )
    return parser


def main(argv: Optional[Sequence[str]] = None) -> int:
    parser = build_arg_parser()
    args = parser.parse_args(argv)
    result = run_contigclust(
        input_paths=args.input,
        out_dir=args.out_dir,
        sample_id=args.sample_id,
        indel_thresh=args.indel_thresh,
        mismatch_thresh=args.mismatch_thresh,
        match_thresh=args.match_thresh,
        high_gc_thresh=args.high_gc_thresh,
        max_gap=args.max_gap,
        block_size=args.block_size,
    )
    s = result["summary"]
    print(
        f"[ContigClust] samples={s['total_samples']} rows={s['total_input_rows']} "
        f"contigs={s['total_contigs']} leaf_blocks={s['index_stats']['total_leaf_blocks']} "
        f"parquet={s['parquet_written']} runtime_ms={s['runtime_ms']}"
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
