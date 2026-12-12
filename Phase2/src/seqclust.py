#!/usr/bin/env python3
"""
seqclust.py — Phase 2: Cross-Sample Shared Nucleotide Pattern Clustering (SeqClust).

GenoBalance — Final Year Group Research Project.
Implements multi-sample shared nucleotide pattern discovery over the Phase 1
18-column reusable base-profile repository (Parquet, TSV.GZ, or TSV):

  1. Dominant allele calling per (chrom, pos, sample_id) with coverage,
     allele-fraction, and strict heterozygous tie rejection thresholds.
  2. Arbitrary-precision compressed sample membership bitmasks with lossless
     hex and linear-time run-length encoded (RLE) serialization.
  3. Step 1: 1-base initial shared pattern groups retained at >= min_samples.
  4. Step 2: Streaming left-to-right active-mask sweep-line algorithm capturing
     all closed maximal shared motifs (including staggered-SNP overlapping
     patterns) in linear O(L * S) time and O(S) working memory per chromosome.
  5. Step 3: Compact Balanced Augmented Interval-Tree Index (`SeqClustIndex`)
     serialized to JSON for O(k log N) worst-case genomic range queries.
"""

from __future__ import annotations

import argparse
import gzip
import heapq
import json
import math
import re
import sys
import time
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Dict, Iterable, Iterator, List, Optional, Sequence, Set, Tuple, Union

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

PATTERN_TSV_COLUMNS: Tuple[str, ...] = (
    "pattern_id",
    "chrom",
    "start",
    "end",
    "length_bp",
    "pattern_seq",
    "sample_count",
    "sample_bitmap_hex",
    "sample_ids",
)

SUMMARY_SEQ_PREVIEW_LEN: int = 200
_RLE_RUN_RE = re.compile(r"0+|1+")


if hasattr(int, "bit_count"):

    def _popcount(x: int) -> int:
        """Portable population count (Python 3.8+ compatible)."""
        if x < 0:
            raise ValueError("Sample bitmap mask must be non-negative.")
        return x.bit_count()

else:

    def _popcount(x: int) -> int:
        """Portable population count (Python 3.8+ compatible)."""
        if x < 0:
            raise ValueError("Sample bitmap mask must be non-negative.")
        return bin(x).count("1")


@dataclass(frozen=True)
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


@dataclass(frozen=True)
class SharedPattern:
    """Contiguous shared nucleotide pattern across a cohort subset."""

    chrom: str
    start: int
    end: int
    pattern_seq: str
    sample_mask: int
    pattern_id: str = ""

    @property
    def length_bp(self) -> int:
        return self.end - self.start + 1

    @property
    def sample_count(self) -> int:
        return _popcount(self.sample_mask)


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


def _iter_tsv_file(path: Path) -> Iterator[Phase1Record]:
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
                    name_to_idx = {
                        name.strip().lower(): idx for idx, name in enumerate(parts)
                    }
                    missing = [
                        col for col in PHASE1_COLUMNS if col.lower() not in name_to_idx
                    ]
                    if missing:
                        raise ValueError(
                            f"{path}: header missing required Phase 1 columns: {missing}"
                        )
                    col_idx = [name_to_idx[col.lower()] for col in PHASE1_COLUMNS]
                    continue
            yield _parse_tsv_record(parts, col_idx)


def _iter_parquet_file(path: Path) -> Iterator[Phase1Record]:
    try:
        import pyarrow.parquet as pq
    except ImportError as exc:
        raise RuntimeError(
            "Reading Parquet files requires 'pyarrow' to be installed. "
            "Install pyarrow or supply .tsv / .tsv.gz Phase 1 files."
        ) from exc

    parquet_file = pq.ParquetFile(str(path))
    for batch in parquet_file.iter_batches(batch_size=32768, columns=list(PHASE1_COLUMNS)):
        cols = [batch.column(i).to_pylist() for i in range(18)]
        for i in range(batch.num_rows):
            yield Phase1Record(
                chrom=str(cols[0][i]),
                pos=int(cols[1][i]),
                sample_id=str(cols[2][i]),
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


def _iter_single_path(path: Path) -> Iterator[Phase1Record]:
    if not path.exists():
        raise FileNotFoundError(f"Phase 1 profile file not found: {path}")
    if path.name.lower().endswith(".parquet"):
        yield from _iter_parquet_file(path)
    else:
        yield from _iter_tsv_file(path)


def iter_phase1_profiles(
    paths: Union[str, Path, Sequence[Union[str, Path]]],
) -> Iterator[Phase1Record]:
    """Stream Phase 1 18-column profile rows from .parquet, .tsv.gz, or .tsv files."""
    for path in _normalize_paths(paths):
        yield from _iter_single_path(path)


def load_phase1_profiles(
    paths: Union[str, Path, Sequence[Union[str, Path]]],
) -> List[Phase1Record]:
    """Load one or more Phase 1 18-column profile files (.parquet, .tsv.gz, .tsv)."""
    return list(iter_phase1_profiles(paths))


# ---------------------------------------------------------------------------
# Compressed Sample Membership Bitmap Codec (Arbitrary-Precision Bitmasks)
# ---------------------------------------------------------------------------


def encode_bitmap_hex(mask: int) -> str:
    """Encode an integer sample membership bitmask as a compact 0x-prefixed hex string."""
    if mask < 0:
        raise ValueError("Sample bitmap mask must be non-negative.")
    return f"0x{mask:x}"


def decode_bitmap_hex(hex_str: str) -> int:
    """Decode a hex-encoded sample membership bitmask back to an integer."""
    cleaned = hex_str.strip()
    if not cleaned:
        return 0
    if cleaned.startswith("-"):
        raise ValueError(f"Sample bitmap hex must be non-negative: {hex_str!r}")
    val = int(cleaned, 16)
    if val < 0:
        raise ValueError(f"Sample bitmap hex must be non-negative: {hex_str!r}")
    return val


def encode_bitmap_rle(mask: int, num_samples: Optional[int] = None) -> str:
    """
    Run-length encode a sample membership bitmask (LSB = sample index 0) in O(S) time.

    Example: mask=0b1011 (bits 1,1,0,1 for 4 samples) -> '1x2,0x1,1x1'.
    """
    if mask < 0:
        raise ValueError("Sample bitmap mask must be non-negative.")
    if num_samples is not None and num_samples < 0:
        raise ValueError("num_samples must be non-negative.")
    width = max(mask.bit_length(), num_samples or 0)
    if width == 0:
        return ""

    bits_lsb = format(mask, f"0{width}b")[::-1]
    return ",".join(
        f"{bits_lsb[m.start()]}x{m.end() - m.start()}"
        for m in _RLE_RUN_RE.finditer(bits_lsb)
    )


def decode_bitmap_rle(rle_str: str) -> int:
    """Decode an RLE-encoded sample bitmap back into an arbitrary-precision int mask."""
    cleaned = rle_str.strip()
    if not cleaned:
        return 0

    mask = 0
    bit_offset = 0
    for token in cleaned.split(","):
        if "x" not in token:
            raise ValueError(f"Invalid RLE bitmap token: {token!r}")
        bit_str, count_str = token.split("x", 1)
        bit_val = int(bit_str)
        run_len = int(count_str)
        if bit_val not in (0, 1) or run_len < 0:
            raise ValueError(f"Invalid RLE bitmap token: {token!r}")
        if bit_val == 1 and run_len > 0:
            mask |= ((1 << run_len) - 1) << bit_offset
        bit_offset += run_len
    return mask


class SampleBitmapRegistry:
    """Bijective mapping between sample_id strings and compact bit indices 0..S-1."""

    def __init__(self, sample_ids: Iterable[str]) -> None:
        self.index_to_sample: List[str] = sorted(set(sample_ids))
        self.sample_to_index: Dict[str, int] = {
            sid: idx for idx, sid in enumerate(self.index_to_sample)
        }

    @property
    def num_samples(self) -> int:
        return len(self.index_to_sample)

    def bit_for(self, sample_id: str) -> int:
        return 1 << self.sample_to_index[sample_id]

    def sample_ids_to_mask(self, sample_ids: Iterable[str]) -> int:
        mask = 0
        for sid in sample_ids:
            mask |= 1 << self.sample_to_index[sid]
        return mask

    def mask_to_sample_ids(self, mask: int) -> List[str]:
        if mask < 0:
            raise ValueError("Sample bitmap mask must be non-negative.")
        result: List[str] = []
        rem = mask
        while rem:
            low_bit = rem & -rem
            idx = low_bit.bit_length() - 1
            if idx < len(self.index_to_sample):
                result.append(self.index_to_sample[idx])
            rem ^= low_bit
        return result


def _remap_mask(mask: int, dyn_to_canon_bit: Sequence[int]) -> int:
    """Permute bit positions from dynamic arrival order to canonical sorted order."""
    out = 0
    rem = mask
    while rem:
        low_bit = rem & -rem
        idx = low_bit.bit_length() - 1
        out |= dyn_to_canon_bit[idx]
        rem ^= low_bit
    return out


# ---------------------------------------------------------------------------
# Dominant Allele Calling & Streaming Active-Mask Sweep-Line Clustering
# ---------------------------------------------------------------------------


def _validate_seqclust_params(
    min_samples: int,
    min_cov: int,
    min_allele_frac: float,
    max_overlap: int,
) -> None:
    if min_samples < 1:
        raise ValueError("min_samples must be >= 1.")
    if min_cov < 0:
        raise ValueError("min_cov must be >= 0.")
    if math.isnan(min_allele_frac) or not (0.0 < min_allele_frac <= 1.0):
        raise ValueError("min_allele_frac must be in (0.0, 1.0].")
    if max_overlap < 0:
        raise ValueError("max_overlap must be >= 0.")


def call_dominant_allele(
    record: Phase1Record,
    min_cov: int = 1,
    min_allele_frac: float = 0.5,
) -> Optional[str]:
    """
    Call the dominant nucleotide (A/T/C/G) at a single (chrom, pos, sample_id).

    Requires:
      - `aligned_cov >= min_cov`
      - positive `atcg_total = A_cov + T_cov + C_cov + G_cov`
      - a strict unique leader (50/50 or multi-way ties return `None`)
      - dominant allele fraction `best_cov / max(atcg_total, aligned_cov) >= min_allele_frac`
        (using `atcg_total` guards against insertion-inflated base counts).
    """
    if record.aligned_cov < min_cov:
        return None
    atcg_total = record.A_cov + record.T_cov + record.C_cov + record.G_cov
    if atcg_total <= 0:
        return None
    counts = (
        ("A", record.A_cov),
        ("T", record.T_cov),
        ("C", record.C_cov),
        ("G", record.G_cov),
    )
    best_cov = max(record.A_cov, record.T_cov, record.C_cov, record.G_cov)
    if best_cov <= 0:
        return None
    leaders = [base for base, cnt in counts if cnt == best_cov]
    if len(leaders) != 1:
        return None
    best_base = leaders[0]
    denom = max(atcg_total, record.aligned_cov)
    if (best_cov / denom) < min_allele_frac:
        return None
    return best_base


def build_initial_patterns(
    records: Sequence[Phase1Record],
    min_samples: int = 2,
    min_cov: int = 1,
    min_allele_frac: float = 0.5,
) -> Tuple[List[SharedPattern], SampleBitmapRegistry]:
    """
    Step 1: Call dominant alleles and build 1-base initial shared pattern groups
    `(chrom, pos, pos, base, sample_mask)` retaining only `_popcount(mask) >= min_samples`.
    """
    if min_samples < 1:
        raise ValueError("min_samples must be >= 1.")
    all_samples: Set[str] = {r.sample_id for r in records}
    registry = SampleBitmapRegistry(all_samples)

    # Ensure each (chrom, pos, sample_id) maps to at most one dominant base call.
    per_site_sample: Dict[Tuple[str, int, str], Optional[str]] = {}
    for rec in records:
        base = call_dominant_allele(rec, min_cov=min_cov, min_allele_frac=min_allele_frac)
        per_site_sample[(rec.chrom, rec.pos, rec.sample_id)] = base

    # Group bitmasks by (chrom, pos, base).
    grouped_masks: Dict[Tuple[str, int, str], int] = defaultdict(int)
    for (chrom, pos, sample_id), base in per_site_sample.items():
        if base is None:
            continue
        grouped_masks[(chrom, pos, base)] |= registry.bit_for(sample_id)

    initial_patterns: List[SharedPattern] = []
    for (chrom, pos, base), mask in grouped_masks.items():
        if _popcount(mask) >= min_samples:
            initial_patterns.append(
                SharedPattern(
                    chrom=chrom,
                    start=pos,
                    end=pos,
                    pattern_seq=base,
                    sample_mask=mask,
                )
            )

    initial_patterns.sort(key=lambda p: (p.chrom, p.start, p.end, -p.sample_count, p.pattern_seq))
    return initial_patterns, registry


# Backwards-compatible alias
extract_base_patterns = build_initial_patterns


def try_merge_patterns(
    left: SharedPattern,
    right: SharedPattern,
    min_samples: int = 2,
    max_overlap: int = 1,
) -> Optional[SharedPattern]:
    """
    Attempt to combine two adjacent/overlapping patterns on the same chromosome.

    Supports 0-bp gap (`left.end + 1 == right.start`) and up to `max_overlap`-bp
    overlap (`0 <= left.end - right.start + 1 <= max_overlap`) when overlapping
    nucleotides match identically and `_popcount(shared_mask) >= min_samples`.
    """
    if left.chrom != right.chrom:
        return None
    if not (left.start < right.start and right.end > left.end):
        return None

    overlap = left.end - right.start + 1
    if overlap < 0 or overlap > max_overlap:
        return None

    if overlap > 0:
        if left.pattern_seq[-overlap:] != right.pattern_seq[:overlap]:
            return None
        merged_seq = left.pattern_seq + right.pattern_seq[overlap:]
    else:
        merged_seq = left.pattern_seq + right.pattern_seq

    shared_mask = left.sample_mask & right.sample_mask
    if _popcount(shared_mask) < min_samples:
        return None

    return SharedPattern(
        chrom=left.chrom,
        start=left.start,
        end=right.end,
        pattern_seq=merged_seq,
        sample_mask=shared_mask,
    )


def _subsumes(outer: SharedPattern, inner: SharedPattern) -> bool:
    """Return True if `outer` covers `inner` with identical sample mask and sequence."""
    if outer.chrom != inner.chrom or outer.sample_mask != inner.sample_mask:
        return False
    if not (outer.start <= inner.start and inner.end <= outer.end):
        return False
    offset = inner.start - outer.start
    return outer.pattern_seq[offset : offset + inner.length_bp] == inner.pattern_seq


class _ChromSweepLine:
    """
    Streaming left-to-right active-mask sweep-line combiner for one chromosome.

    Maintains only patterns actively ending at `prev_pos` (at most S entries
    for S samples) using a persistent cons-cell rope so every non-branching
    extension runs in O(1) time without quadratic string/list copying.

    Every emitted pattern is guaranteed left-maximal, right-maximal, and
    sample-subset-maximal (closed), naturally recovering all maximal overlapping
    shared motifs including multi-sample staggered-SNP configurations.
    """

    def __init__(self, chrom: str, min_samples: int) -> None:
        self.chrom: str = chrom
        self.min_samples: int = min_samples
        # sample_mask -> [start_pos, parent_cons_node, tail_chars_list]
        self.active: Dict[int, List[Any]] = {}
        self.prev_pos: Optional[int] = None
        self.emitted: List[SharedPattern] = []

    @staticmethod
    def _freeze(state: List[Any]) -> Any:
        if state[2]:
            state[1] = (state[1], "".join(state[2]))
            state[2] = []
        return state[1]

    @staticmethod
    def _materialize(state: List[Any]) -> str:
        parts: List[str] = []
        if state[2]:
            parts.append("".join(state[2]))
        node = state[1]
        while node is not None:
            parent, chunk = node
            parts.append(chunk)
            node = parent
        parts.reverse()
        return "".join(parts)

    @staticmethod
    def _prune_dominated(mapping: Dict[int, List[Any]]) -> Dict[int, List[Any]]:
        """Drop any mask strictly subsumed by a superset mask with start <= s_pos."""
        if len(mapping) <= 1:
            return mapping
        ordered = sorted(
            mapping.items(),
            key=lambda kv: (-_popcount(kv[0]), kv[1][0], kv[0]),
        )
        kept: Dict[int, List[Any]] = {}
        kept_meta: List[Tuple[int, int]] = []
        for mask, state in ordered:
            s_pos = state[0]
            subsumed = False
            for sup_mask, sup_start in kept_meta:
                if sup_start <= s_pos and (sup_mask & mask) == mask:
                    subsumed = True
                    break
            if not subsumed:
                kept[mask] = state
                kept_meta.append((mask, s_pos))
        return kept

    def _flush_active(self) -> None:
        if not self.active or self.prev_pos is None:
            self.active.clear()
            return
        end_pos = self.prev_pos
        active_items = list(self.active.items())
        for mask, state in active_items:
            s_pos = state[0]
            subsumed = False
            for sup_mask, sup_state in active_items:
                if (
                    sup_mask != mask
                    and sup_state[0] <= s_pos
                    and (sup_mask & mask) == mask
                ):
                    subsumed = True
                    break
            if not subsumed:
                self.emitted.append(
                    SharedPattern(
                        chrom=self.chrom,
                        start=s_pos,
                        end=end_pos,
                        pattern_seq=self._materialize(state),
                        sample_mask=mask,
                    )
                )
        self.active.clear()

    def step(self, pos: int, site_alleles: Sequence[Tuple[str, int]]) -> None:
        """Advance sweep-line to coordinate `pos` (strictly ascending per chrom)."""
        if self.prev_pos is not None and pos <= self.prev_pos:
            raise ValueError(
                f"Sweep-line requires strictly ascending positions on {self.chrom}: "
                f"got {pos} after {self.prev_pos}"
            )

        valid_alleles = [
            (base, mask)
            for base, mask in site_alleles
            if _popcount(mask) >= self.min_samples
        ]
        if not valid_alleles:
            self._flush_active()
            self.prev_pos = None
            return

        if self.prev_pos is None or pos > self.prev_pos + 1:
            self._flush_active()
            next_active: Dict[int, List[Any]] = {}
            for base, m_b in valid_alleles:
                next_active[m_b] = [pos, None, [base]]
            self.active = self._prune_dominated(next_active)
            self.prev_pos = pos
            return

        # Contiguous transition: pos == prev_pos + 1
        prev_pos = self.prev_pos
        next_active = {}

        # Verify pairwise disjointness of allele masks at `pos` (always true for
        # dominant-allele site calls) before enabling O(1) in-place tail append.
        seen_bits = 0
        all_disjoint = True
        for _, m_b in valid_alleles:
            if seen_bits & m_b:
                all_disjoint = False
                break
            seen_bits |= m_b

        for prev_mask, state in self.active.items():
            s_pos = state[0]
            for base, m_b in valid_alleles:
                inter = prev_mask & m_b
                if inter == 0 or _popcount(inter) < self.min_samples:
                    continue
                existing = next_active.get(inter)
                if existing is not None and existing[0] <= s_pos:
                    continue
                if all_disjoint and inter == prev_mask:
                    state[2].append(base)
                    next_active[inter] = state
                    break
                frozen = self._freeze(state)
                next_active[inter] = [s_pos, frozen, [base]]

        for base, m_b in valid_alleles:
            if m_b not in next_active:
                next_active[m_b] = [pos, None, [base]]

        next_active = self._prune_dominated(next_active)

        # Emit patterns from `self.active` that are right-maximal at `prev_pos`
        active_items = list(self.active.items())
        for prev_mask, state in active_items:
            s_pos = state[0]
            nxt = next_active.get(prev_mask)
            if nxt is not None and nxt[0] == s_pos:
                continue
            subsumed = False
            for sup_mask, sup_state in active_items:
                if (
                    sup_mask != prev_mask
                    and sup_state[0] <= s_pos
                    and (sup_mask & prev_mask) == prev_mask
                ):
                    subsumed = True
                    break
            if not subsumed:
                self.emitted.append(
                    SharedPattern(
                        chrom=self.chrom,
                        start=s_pos,
                        end=prev_pos,
                        pattern_seq=self._materialize(state),
                        sample_mask=prev_mask,
                    )
                )

        self.active = next_active
        self.prev_pos = pos

    def finish(self) -> List[SharedPattern]:
        self._flush_active()
        return self.emitted


def _combine_multibp_intervals(
    chrom_patterns: Sequence[SharedPattern],
    min_samples: int,
    max_overlap: int,
) -> List[SharedPattern]:
    """
    Bounded-overlap interval combiner for callers supplying pre-merged multi-bp
    patterns directly to `combine_patterns()`, honoring exact `max_overlap`
    and rejecting conflicting overlapping nucleotides.
    """
    by_mask: Dict[int, List[SharedPattern]] = defaultdict(list)
    by_start: Dict[int, Set[SharedPattern]] = defaultdict(set)
    by_end: Dict[int, Set[SharedPattern]] = defaultdict(set)

    def is_subsumed(candidate: SharedPattern) -> bool:
        for existing in by_mask.get(candidate.sample_mask, ()):
            if _subsumes(existing, candidate):
                return True
        return False

    def insert_pattern(candidate: SharedPattern) -> bool:
        if is_subsumed(candidate):
            return False
        mask_list = by_mask[candidate.sample_mask]
        kept: List[SharedPattern] = []
        for existing in mask_list:
            if _subsumes(candidate, existing):
                by_start[existing.start].discard(existing)
                if not by_start[existing.start]:
                    del by_start[existing.start]
                by_end[existing.end].discard(existing)
                if not by_end[existing.end]:
                    del by_end[existing.end]
            else:
                kept.append(existing)
        kept.append(candidate)
        by_mask[candidate.sample_mask] = kept
        by_start[candidate.start].add(candidate)
        by_end[candidate.end].add(candidate)
        return True

    ordered = sorted(
        chrom_patterns,
        key=lambda p: (p.start, -p.end, -p.sample_count, p.pattern_seq),
    )
    frontier: List[SharedPattern] = []
    for pat in ordered:
        if insert_pattern(pat):
            frontier.append(pat)

    while frontier:
        next_frontier: List[SharedPattern] = []
        for pat in frontier:
            if pat not in by_start.get(pat.start, ()):
                continue
            for r_start in range(pat.end + 1 - max_overlap, pat.end + 2):
                right_candidates = by_start.get(r_start)
                if not right_candidates:
                    continue
                for right in sorted(
                    right_candidates, key=lambda p: (p.start, p.end, p.sample_mask, p.pattern_seq)
                ):
                    merged = try_merge_patterns(
                        pat, right, min_samples=min_samples, max_overlap=max_overlap
                    )
                    if merged is not None and insert_pattern(merged):
                        next_frontier.append(merged)
            for l_end in range(pat.start - 1, pat.start + max_overlap):
                left_candidates = by_end.get(l_end)
                if not left_candidates:
                    continue
                for left in sorted(
                    left_candidates, key=lambda p: (p.start, p.end, p.sample_mask, p.pattern_seq)
                ):
                    merged = try_merge_patterns(
                        left, pat, min_samples=min_samples, max_overlap=max_overlap
                    )
                    if merged is not None and insert_pattern(merged):
                        next_frontier.append(merged)
        frontier = next_frontier

    result: List[SharedPattern] = []
    for mask_list in by_mask.values():
        result.extend(mask_list)
    return result


def _assign_pattern_ids(patterns: Sequence[SharedPattern]) -> List[SharedPattern]:
    ordered = sorted(
        patterns,
        key=lambda p: (p.chrom, p.start, p.end, -p.sample_count, p.pattern_seq, p.sample_mask),
    )
    return [
        SharedPattern(
            chrom=p.chrom,
            start=p.start,
            end=p.end,
            pattern_seq=p.pattern_seq,
            sample_mask=p.sample_mask,
            pattern_id=f"P2_{idx:06d}",
        )
        for idx, p in enumerate(ordered, start=1)
    ]


def combine_patterns(
    initial_patterns: Sequence[SharedPattern],
    min_samples: int = 2,
    max_overlap: int = 1,
) -> List[SharedPattern]:
    """
    Step 2: Discover all closed maximal shared patterns per chromosome.

    For 1-bp site patterns (the standard Phase 1 -> Phase 2 workflow), executes
    the linear-time O(L * S) left-to-right active-mask sweep-line algorithm,
    which naturally captures all maximal overlapping shared motifs (including
    multi-sample staggered-SNP patterns) without O(M^2) cross-mask blowup.
    `max_overlap` is validated (>= 0) and additionally controls bounded-overlap
    merging when pre-merged multi-bp patterns are supplied directly.
    """
    if max_overlap < 0:
        raise ValueError("max_overlap must be >= 0.")
    if min_samples < 1:
        raise ValueError("min_samples must be >= 1.")

    by_chrom: Dict[str, List[SharedPattern]] = defaultdict(list)
    for pat in initial_patterns:
        if pat.sample_count >= min_samples:
            by_chrom[pat.chrom].append(pat)

    maximal_all: List[SharedPattern] = []

    for chrom in sorted(by_chrom.keys()):
        chrom_pats = by_chrom[chrom]
        if all(p.start == p.end and len(p.pattern_seq) == 1 for p in chrom_pats):
            # 1-bp site patterns -> exact streaming active-mask sweep-line
            pos_alleles: Dict[int, Dict[str, int]] = defaultdict(dict)
            for pat in chrom_pats:
                base_map = pos_alleles[pat.start]
                base_map[pat.pattern_seq] = (
                    base_map.get(pat.pattern_seq, 0) | pat.sample_mask
                )
            sweep = _ChromSweepLine(chrom=chrom, min_samples=min_samples)
            for pos in sorted(pos_alleles.keys()):
                alleles = sorted(pos_alleles[pos].items())
                sweep.step(pos, alleles)
            maximal_all.extend(sweep.finish())
        else:
            maximal_all.extend(
                _combine_multibp_intervals(
                    chrom_pats, min_samples=min_samples, max_overlap=max_overlap
                )
            )

    return _assign_pattern_ids(maximal_all)


# ---------------------------------------------------------------------------
# Streaming Multi-File Phase 1 -> Sweep-Line Driver (Low-Memory Path)
# ---------------------------------------------------------------------------


class _UnsortedInputError(Exception):
    """Raised internally when a Phase 1 stream is not monotonic in (chrom, pos)."""


def _stream_sorted_inputs(
    paths: Sequence[Path],
    min_samples: int,
    min_cov: int,
    min_allele_frac: float,
) -> Tuple[List[SharedPattern], SampleBitmapRegistry, int, int]:
    """
    Single-pass k-way merge streaming sorted Phase 1 files directly into the
    per-chromosome active-mask sweep-line. Uses O(S + F) working memory even
    for multi-million-row whole-genome inputs.
    """
    iterators: List[Iterator[Phase1Record]] = [_iter_single_path(p) for p in paths]
    heap: List[Tuple[str, int, int, int, Phase1Record]] = []
    seq_no = 0
    for file_idx, it in enumerate(iterators):
        first = next(it, None)
        if first is not None:
            heapq.heappush(heap, (first.chrom, first.pos, file_idx, seq_no, first))
            seq_no += 1

    dyn_sample_to_idx: Dict[str, int] = {}
    dyn_index_to_sample: List[str] = []

    total_input_rows = 0
    retained_single_base_groups = 0
    emitted_raw: List[SharedPattern] = []

    cur_chrom: Optional[str] = None
    cur_pos: Optional[int] = None
    sweep: Optional[_ChromSweepLine] = None
    site_sample_base: Dict[int, Optional[str]] = {}
    last_key: Optional[Tuple[str, int]] = None

    def flush_site() -> None:
        nonlocal retained_single_base_groups
        if not site_sample_base or cur_pos is None or sweep is None:
            site_sample_base.clear()
            return
        masks: Dict[str, int] = {}
        for s_idx, base in site_sample_base.items():
            if base is None:
                continue
            masks[base] = masks.get(base, 0) | (1 << s_idx)
        site_sample_base.clear()
        alleles = [
            (base, mask)
            for base, mask in sorted(masks.items())
            if _popcount(mask) >= min_samples
        ]
        retained_single_base_groups += len(alleles)
        sweep.step(cur_pos, alleles)

    while heap:
        chrom, pos, file_idx, _, rec = heapq.heappop(heap)
        nxt = next(iterators[file_idx], None)
        if nxt is not None:
            heapq.heappush(heap, (nxt.chrom, nxt.pos, file_idx, seq_no, nxt))
            seq_no += 1

        key = (chrom, pos)
        if last_key is not None and key < last_key:
            raise _UnsortedInputError(
                f"Unsorted coordinate encountered: {key} after {last_key}"
            )
        last_key = key

        total_input_rows += 1
        s_idx = dyn_sample_to_idx.get(rec.sample_id)
        if s_idx is None:
            s_idx = len(dyn_index_to_sample)
            dyn_sample_to_idx[rec.sample_id] = s_idx
            dyn_index_to_sample.append(rec.sample_id)

        base = call_dominant_allele(rec, min_cov=min_cov, min_allele_frac=min_allele_frac)

        if cur_chrom is None:
            cur_chrom = chrom
            cur_pos = pos
            sweep = _ChromSweepLine(chrom=chrom, min_samples=min_samples)
        elif chrom != cur_chrom:
            flush_site()
            assert sweep is not None
            emitted_raw.extend(sweep.finish())
            cur_chrom = chrom
            cur_pos = pos
            sweep = _ChromSweepLine(chrom=chrom, min_samples=min_samples)
        elif pos != cur_pos:
            flush_site()
            cur_pos = pos

        site_sample_base[s_idx] = base

    if sweep is not None:
        flush_site()
        emitted_raw.extend(sweep.finish())

    registry = SampleBitmapRegistry(dyn_index_to_sample)
    if dyn_index_to_sample != registry.index_to_sample and emitted_raw:
        dyn_to_canon_bit = [
            1 << registry.sample_to_index[sid] for sid in dyn_index_to_sample
        ]
        emitted_raw = [
            SharedPattern(
                chrom=p.chrom,
                start=p.start,
                end=p.end,
                pattern_seq=p.pattern_seq,
                sample_mask=_remap_mask(p.sample_mask, dyn_to_canon_bit),
            )
            for p in emitted_raw
        ]

    return (
        _assign_pattern_ids(emitted_raw),
        registry,
        total_input_rows,
        retained_single_base_groups,
    )


def _stream_unsorted_fallback(
    paths: Sequence[Path],
    min_samples: int,
    min_cov: int,
    min_allele_frac: float,
) -> Tuple[List[SharedPattern], SampleBitmapRegistry, int, int]:
    """
    Memory-compact fallback for unsorted Phase 1 files: calls dominant alleles
    on the fly (discarding all 18-column records immediately) and sweeps one
    chromosome at a time, freeing each chromosome's site map immediately after.
    """
    dyn_sample_to_idx: Dict[str, int] = {}
    dyn_index_to_sample: List[str] = []
    # chrom -> pos -> {dyn_sample_idx: base_or_None}
    chrom_sites: Dict[str, Dict[int, Dict[int, Optional[str]]]] = defaultdict(
        lambda: defaultdict(dict)
    )
    total_input_rows = 0

    for rec in iter_phase1_profiles(paths):
        total_input_rows += 1
        s_idx = dyn_sample_to_idx.get(rec.sample_id)
        if s_idx is None:
            s_idx = len(dyn_index_to_sample)
            dyn_sample_to_idx[rec.sample_id] = s_idx
            dyn_index_to_sample.append(rec.sample_id)
        base = call_dominant_allele(rec, min_cov=min_cov, min_allele_frac=min_allele_frac)
        chrom_sites[rec.chrom][rec.pos][s_idx] = base

    registry = SampleBitmapRegistry(dyn_index_to_sample)
    dyn_to_canon_bit = [
        1 << registry.sample_to_index[sid] for sid in dyn_index_to_sample
    ]

    emitted_raw: List[SharedPattern] = []
    retained_single_base_groups = 0

    for chrom in sorted(list(chrom_sites.keys())):
        sites = chrom_sites.pop(chrom)
        sweep = _ChromSweepLine(chrom=chrom, min_samples=min_samples)
        for pos in sorted(sites.keys()):
            sample_bases = sites.pop(pos)
            masks: Dict[str, int] = {}
            for s_idx, base in sample_bases.items():
                if base is None:
                    continue
                masks[base] = masks.get(base, 0) | dyn_to_canon_bit[s_idx]
            alleles = [
                (base, mask)
                for base, mask in sorted(masks.items())
                if _popcount(mask) >= min_samples
            ]
            retained_single_base_groups += len(alleles)
            sweep.step(pos, alleles)
        emitted_raw.extend(sweep.finish())

    return (
        _assign_pattern_ids(emitted_raw),
        registry,
        total_input_rows,
        retained_single_base_groups,
    )


# ---------------------------------------------------------------------------
# Step 3: Compact Balanced Augmented Interval-Tree Index (`SeqClustIndex`)
# ---------------------------------------------------------------------------


class SeqClustIndex:
    """
    Per-chromosome Balanced Augmented Interval Tree for O(k log N) worst-case
    genomic range queries (where N is indexed patterns on the chromosome and k
    is the number of overlapping matches).

    Each node is stored in a flat array per chromosome with augmented `max_end`
    and `max_sample_count` subtree bounds and compact `sample_bitmap_hex` /
    `sample_bitmap_rle` encodings. Full `sample_ids` lists are omitted from
    nodes and reconstructed on demand from the root `sample_id_map`.
    """

    def __init__(
        self,
        sample_id_map: Sequence[str],
        chrom_trees: Dict[str, Dict[str, Any]],
        total_patterns: int,
    ) -> None:
        self.sample_id_map: List[str] = list(sample_id_map)
        self.chrom_trees: Dict[str, Dict[str, Any]] = chrom_trees
        self.total_patterns: int = total_patterns

    def _mask_hex_to_sample_ids(self, bitmap_hex: str) -> List[str]:
        mask = decode_bitmap_hex(bitmap_hex)
        result: List[str] = []
        rem = mask
        while rem:
            low_bit = rem & -rem
            idx = low_bit.bit_length() - 1
            if idx < len(self.sample_id_map):
                result.append(self.sample_id_map[idx])
            rem ^= low_bit
        return result

    @classmethod
    def build(
        cls,
        patterns: Sequence[SharedPattern],
        registry: SampleBitmapRegistry,
    ) -> "SeqClustIndex":
        by_chrom: Dict[str, List[SharedPattern]] = defaultdict(list)
        for pat in patterns:
            by_chrom[pat.chrom].append(pat)

        chrom_trees: Dict[str, Dict[str, Any]] = {}
        for chrom in sorted(by_chrom.keys()):
            sorted_pats = sorted(
                by_chrom[chrom],
                key=lambda p: (p.start, p.end, p.pattern_id),
            )
            nodes: List[Dict[str, Any]] = []

            def build_subtree(lo: int, hi: int) -> int:
                if lo > hi:
                    return -1
                mid = (lo + hi) // 2
                pat = sorted_pats[mid]
                node_idx = len(nodes)
                nodes.append({})
                left_idx = build_subtree(lo, mid - 1)
                right_idx = build_subtree(mid + 1, hi)

                max_end = pat.end
                max_samples = pat.sample_count
                if left_idx != -1:
                    max_end = max(max_end, nodes[left_idx]["max_end"])
                    max_samples = max(max_samples, nodes[left_idx]["max_sample_count"])
                if right_idx != -1:
                    max_end = max(max_end, nodes[right_idx]["max_end"])
                    max_samples = max(max_samples, nodes[right_idx]["max_sample_count"])

                nodes[node_idx] = {
                    "pattern_id": pat.pattern_id,
                    "chrom": pat.chrom,
                    "start": pat.start,
                    "end": pat.end,
                    "length_bp": pat.length_bp,
                    "pattern_seq": pat.pattern_seq,
                    "sample_count": pat.sample_count,
                    "sample_bitmap_hex": encode_bitmap_hex(pat.sample_mask),
                    "sample_bitmap_rle": encode_bitmap_rle(
                        pat.sample_mask, registry.num_samples
                    ),
                    "max_end": max_end,
                    "max_sample_count": max_samples,
                    "left": left_idx,
                    "right": right_idx,
                }
                return node_idx

            root_idx = build_subtree(0, len(sorted_pats) - 1)
            chrom_trees[chrom] = {
                "root": root_idx,
                "pattern_count": len(sorted_pats),
                "min_start": sorted_pats[0].start if sorted_pats else 0,
                "max_end": nodes[root_idx]["max_end"] if root_idx != -1 else 0,
                "nodes": nodes,
            }

        return cls(
            sample_id_map=registry.index_to_sample,
            chrom_trees=chrom_trees,
            total_patterns=len(patterns),
        )

    def query(
        self,
        chrom: str,
        start: int,
        end: int,
        min_samples: Optional[int] = None,
    ) -> List[Dict[str, Any]]:
        """
        Return all indexed shared patterns on `chrom` overlapping `[start, end]`,
        optionally filtered by `sample_count >= min_samples`, in O(k log N) worst-case.
        Reconstructs `sample_ids` dynamically from `sample_bitmap_hex` and `sample_id_map`.
        """
        if start > end:
            return []
        tree = self.chrom_trees.get(chrom)
        if not tree or tree["root"] == -1:
            return []

        nodes = tree["nodes"]
        hits: List[Dict[str, Any]] = []
        stack: List[int] = [tree["root"]]

        while stack:
            idx = stack.pop()
            node = nodes[idx]
            if node["max_end"] < start:
                continue
            if min_samples is not None and node["max_sample_count"] < min_samples:
                continue

            # Push right child only if current node.start <= end (BST start-ordering pruning)
            right_idx = node["right"]
            if right_idx != -1 and node["start"] <= end:
                if nodes[right_idx]["max_end"] >= start:
                    stack.append(right_idx)

            # Check overlap on current node
            if node["start"] <= end and node["end"] >= start:
                if min_samples is None or node["sample_count"] >= min_samples:
                    sample_ids = (
                        list(node["sample_ids"])
                        if "sample_ids" in node
                        else self._mask_hex_to_sample_ids(node["sample_bitmap_hex"])
                    )
                    hits.append(
                        {
                            "pattern_id": node["pattern_id"],
                            "chrom": node["chrom"],
                            "start": node["start"],
                            "end": node["end"],
                            "length_bp": node["length_bp"],
                            "pattern_seq": node["pattern_seq"],
                            "sample_count": node["sample_count"],
                            "sample_bitmap_hex": node["sample_bitmap_hex"],
                            "sample_bitmap_rle": node["sample_bitmap_rle"],
                            "sample_ids": sample_ids,
                        }
                    )

            # Push left child only if its subtree max_end reaches query start
            left_idx = node["left"]
            if left_idx != -1 and nodes[left_idx]["max_end"] >= start:
                stack.append(left_idx)

        hits.sort(key=lambda h: (h["chrom"], h["start"], h["end"], h["pattern_id"]))
        return hits

    def to_dict(self) -> Dict[str, Any]:
        return {
            "index_type": "augmented_interval_tree",
            "version": "1.1",
            "query_complexity": "O(k log N) worst-case",
            "sample_id_map": self.sample_id_map,
            "total_patterns": self.total_patterns,
            "chromosomes": self.chrom_trees,
        }

    def save(self, path: Union[str, Path]) -> None:
        with open(path, "w", encoding="utf-8", newline="\n") as fh:
            json.dump(self.to_dict(), fh, indent=2)

    @classmethod
    def from_dict(cls, data: Dict[str, Any]) -> "SeqClustIndex":
        return cls(
            sample_id_map=data.get("sample_id_map", []),
            chrom_trees=data.get("chromosomes", {}),
            total_patterns=int(data.get("total_patterns", 0)),
        )

    @classmethod
    def load(cls, path: Union[str, Path]) -> "SeqClustIndex":
        with open(path, "r", encoding="utf-8") as fh:
            return cls.from_dict(json.load(fh))


# ---------------------------------------------------------------------------
# Artifact Writers & Pipeline Entrypoint
# ---------------------------------------------------------------------------


def write_patterns_tsv(
    patterns: Sequence[SharedPattern],
    registry: SampleBitmapRegistry,
    path: Union[str, Path],
) -> None:
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\t".join(PATTERN_TSV_COLUMNS) + "\n")
        for pat in patterns:
            sample_ids_str = ",".join(registry.mask_to_sample_ids(pat.sample_mask))
            fh.write(
                f"{pat.pattern_id}\t{pat.chrom}\t{pat.start}\t{pat.end}\t"
                f"{pat.length_bp}\t{pat.pattern_seq}\t{pat.sample_count}\t"
                f"{encode_bitmap_hex(pat.sample_mask)}\t{sample_ids_str}\n"
            )


def write_patterns_parquet_if_available(
    patterns: Sequence[SharedPattern],
    registry: SampleBitmapRegistry,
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
            ("pattern_id", pa.string()),
            ("chrom", pa.string()),
            ("start", pa.int64()),
            ("end", pa.int64()),
            ("length_bp", pa.int32()),
            ("pattern_seq", pa.string()),
            ("sample_count", pa.int32()),
            ("sample_bitmap_hex", pa.string()),
            ("sample_ids", pa.string()),
        ]
    )
    table = pa.table(
        {
            "pattern_id": [p.pattern_id for p in patterns],
            "chrom": [p.chrom for p in patterns],
            "start": [p.start for p in patterns],
            "end": [p.end for p in patterns],
            "length_bp": [p.length_bp for p in patterns],
            "pattern_seq": [p.pattern_seq for p in patterns],
            "sample_count": [p.sample_count for p in patterns],
            "sample_bitmap_hex": [encode_bitmap_hex(p.sample_mask) for p in patterns],
            "sample_ids": [
                ",".join(registry.mask_to_sample_ids(p.sample_mask)) for p in patterns
            ],
        },
        schema=schema,
    )
    pq.write_table(table, str(path), compression="snappy")
    return True


def run_seqclust(
    input_paths: Union[str, Path, Sequence[Union[str, Path]]],
    out_dir: Union[str, Path],
    min_samples: int = 2,
    min_cov: int = 1,
    min_allele_frac: float = 0.5,
    max_overlap: int = 1,
) -> Dict[str, Any]:
    """
    Execute full Phase 2 SeqClust pipeline using the streaming per-chromosome
    active-mask sweep-line algorithm and emit TSV, optional Parquet, compact
    interval index, and summary JSON.
    """
    _validate_seqclust_params(
        min_samples=min_samples,
        min_cov=min_cov,
        min_allele_frac=min_allele_frac,
        max_overlap=max_overlap,
    )
    t0 = time.perf_counter()
    paths = _normalize_paths(input_paths)
    for p in paths:
        if not p.exists():
            raise FileNotFoundError(f"Phase 1 profile file not found: {p}")

    out_path = Path(out_dir)
    out_path.mkdir(parents=True, exist_ok=True)

    try:
        patterns, registry, total_input_rows, retained_single_base = _stream_sorted_inputs(
            paths,
            min_samples=min_samples,
            min_cov=min_cov,
            min_allele_frac=min_allele_frac,
        )
    except _UnsortedInputError:
        patterns, registry, total_input_rows, retained_single_base = _stream_unsorted_fallback(
            paths,
            min_samples=min_samples,
            min_cov=min_cov,
            min_allele_frac=min_allele_frac,
        )

    index = SeqClustIndex.build(patterns, registry)

    tsv_path = out_path / "seqclust_patterns.tsv"
    parquet_path = out_path / "seqclust_patterns.parquet"
    index_path = out_path / "seqclust_interval_index.json"
    summary_path = out_path / "p2_seqclust_summary.json"

    write_patterns_tsv(patterns, registry, tsv_path)
    parquet_written = write_patterns_parquet_if_available(patterns, registry, parquet_path)
    index.save(index_path)

    runtime_ms = round((time.perf_counter() - t0) * 1000.0, 3)

    chrom_counts: Dict[str, int] = defaultdict(int)
    for pat in patterns:
        chrom_counts[pat.chrom] += 1

    max_len = max((p.length_bp for p in patterns), default=0)
    mean_len = (
        round(sum(p.length_bp for p in patterns) / len(patterns), 4) if patterns else 0.0
    )
    mean_shared = (
        round(sum(p.sample_count for p in patterns) / len(patterns), 4)
        if patterns
        else 0.0
    )

    top_sorted = sorted(
        patterns, key=lambda p: (-p.length_bp, -p.sample_count, p.chrom, p.start)
    )[:10]
    top_patterns: List[Dict[str, Any]] = []
    for p in top_sorted:
        truncated = len(p.pattern_seq) > SUMMARY_SEQ_PREVIEW_LEN
        seq_preview = (
            p.pattern_seq[:SUMMARY_SEQ_PREVIEW_LEN] if truncated else p.pattern_seq
        )
        entry: Dict[str, Any] = {
            "pattern_id": p.pattern_id,
            "chrom": p.chrom,
            "start": p.start,
            "end": p.end,
            "length_bp": p.length_bp,
            "pattern_seq": seq_preview,
            "pattern_seq_truncated": truncated,
            "sample_count": p.sample_count,
            "sample_bitmap_hex": encode_bitmap_hex(p.sample_mask),
            "sample_bitmap_rle": encode_bitmap_rle(p.sample_mask, registry.num_samples),
            "sample_ids": registry.mask_to_sample_ids(p.sample_mask),
        }
        top_patterns.append(entry)

    summary: Dict[str, Any] = {
        "pipeline_phase": "Phase 2 — SeqClust",
        "project": "GenoBalance — Final Year Group Research Project",
        "algorithm": "streaming_active_mask_sweep_line",
        "total_samples": registry.num_samples,
        "sample_ids": registry.index_to_sample,
        "total_input_rows": total_input_rows,
        "retained_single_base_groups": retained_single_base,
        "shared_patterns_count": len(patterns),
        "max_pattern_length": max_len,
        "mean_pattern_length": mean_len,
        "mean_shared_samples": mean_shared,
        "chromosomes": dict(sorted(chrom_counts.items())),
        "top_patterns": top_patterns,
        "parameters": {
            "min_samples": min_samples,
            "min_cov": min_cov,
            "min_allele_frac": min_allele_frac,
            "max_overlap": max_overlap,
        },
        "outputs": {
            "patterns_tsv": str(tsv_path),
            "patterns_parquet": str(parquet_path) if parquet_written else None,
            "interval_index_json": str(index_path),
            "summary_json": str(summary_path),
        },
        "parquet_written": parquet_written,
        "runtime_ms": runtime_ms,
    }

    with open(summary_path, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(summary, fh, indent=2)

    return {
        "patterns": patterns,
        "registry": registry,
        "index": index,
        "summary": summary,
    }


# Backwards-compatible alias
run_seqclust_pipeline = run_seqclust


def build_arg_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Phase 2 (SeqClust): Cross-sample shared nucleotide pattern clustering."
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
        help="Output directory for SeqClust TSV, optional Parquet, interval index, and summary.",
    )
    parser.add_argument(
        "--min-samples",
        type=int,
        default=2,
        help="Minimum number of samples sharing a nucleotide pattern (>= 1, default: 2).",
    )
    parser.add_argument(
        "--min-cov",
        type=int,
        default=1,
        help="Minimum aligned_cov required to call a dominant allele (>= 0, default: 1).",
    )
    parser.add_argument(
        "--min-allele-frac",
        type=float,
        default=0.5,
        help="Minimum dominant allele fraction in (0, 1] required to call A/T/C/G (default: 0.5).",
    )
    parser.add_argument(
        "--max-overlap",
        type=int,
        default=1,
        help=(
            "Overlap tolerance (>= 0, default: 1); note the streaming active-mask sweep-line "
            "naturally captures all closed maximal overlapping motifs."
        ),
    )
    return parser


def main(argv: Optional[Sequence[str]] = None) -> int:
    parser = build_arg_parser()
    args = parser.parse_args(argv)
    try:
        _validate_seqclust_params(
            min_samples=args.min_samples,
            min_cov=args.min_cov,
            min_allele_frac=args.min_allele_frac,
            max_overlap=args.max_overlap,
        )
    except ValueError as exc:
        parser.error(str(exc))

    result = run_seqclust(
        input_paths=args.input,
        out_dir=args.out_dir,
        min_samples=args.min_samples,
        min_cov=args.min_cov,
        min_allele_frac=args.min_allele_frac,
        max_overlap=args.max_overlap,
    )
    s = result["summary"]
    print(
        f"[SeqClust] samples={s['total_samples']} rows={s['total_input_rows']} "
        f"patterns={s['shared_patterns_count']} max_len={s['max_pattern_length']} "
        f"mean_shared={s['mean_shared_samples']} parquet={s['parquet_written']} "
        f"runtime_ms={s['runtime_ms']}"
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
