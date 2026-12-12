#!/usr/bin/env python3
"""
s1_sampler.py — Stage 1.1: Adaptive BAM Sampling & Feature Normalization
Probes `.bai` index metadata via `samtools idxstats` (idx.txt) together with
2% filtered `samp.bam` depth and breadth coverage (`samtools coverage`) to
compute per-chromosome raw profiles, Cochran (1977) sampling statistics, and
Min-Max normalized feature vectors for GenoBalance Stage 1.2.
"""

import argparse
import inspect
import json
import math
import os
import subprocess
import sys


FILTER_FLAGS = "-F 0x704 -q 20"


def _is_finite_number(val):
    return isinstance(val, (int, float)) and not isinstance(val, bool) and math.isfinite(val)


def cochran_sample_size(z=2.576, e=0.01, p=0.5, population=None):
    """Compute Cochran (1977) minimum sample size for proportions with optional FPC.

    Defaults correspond to 99% confidence (z=2.576), +/-1% margin of error (e=0.01),
    and maximum variance proportion (p=0.5), yielding n0 = 16,590 reads.
    """
    if not _is_finite_number(z) or z <= 0:
        raise ValueError(f"z-score must be positive and finite, got {z}")
    if not _is_finite_number(e) or e <= 0:
        raise ValueError(f"margin of error must be positive and finite, got {e}")
    if not _is_finite_number(p) or not (0.0 < p < 1.0):
        raise ValueError(f"proportion p must be finite and lie in (0, 1), got {p}")
    n0 = (z ** 2) * p * (1.0 - p) / (e ** 2)
    if population is not None:
        if not _is_finite_number(population) or population <= 0:
            raise ValueError(f"population size must be positive and finite, got {population}")
        n0 = n0 / (1.0 + (n0 - 1.0) / float(population))
    return int(math.ceil(n0))


def cochran_continuous_sample_size(z, std_dev, margin_error, population=None):
    """Compute Cochran (1977) minimum sample size for a continuous variable (e.g., depth).

    Uses n0 = (z^2 * std_dev^2) / margin_error^2 with optional finite-population
    correction n = n0 / (1 + (n0 - 1) / population).
    """
    if not _is_finite_number(z) or z <= 0:
        raise ValueError(f"z-score must be positive and finite, got {z}")
    if not _is_finite_number(std_dev) or std_dev <= 0:
        raise ValueError(f"std_dev must be positive and finite, got {std_dev}")
    if not _is_finite_number(margin_error) or margin_error <= 0:
        raise ValueError(f"margin_error must be positive and finite, got {margin_error}")
    n0 = (z ** 2) * (std_dev ** 2) / (margin_error ** 2)
    if population is not None:
        if not _is_finite_number(population) or population <= 0:
            raise ValueError(f"population size must be positive and finite, got {population}")
        n0 = n0 / (1.0 + (n0 - 1.0) / float(population))
    return int(math.ceil(n0))


def load_idxstats(idx_path):
    """Parse samtools idxstats output into (chrom, length, mapped, unmapped) rows."""
    stats = []
    with open(idx_path, "r", encoding="utf-8") as f:
        for line in f:
            parts = line.strip().split("\t")
            if len(parts) < 4:
                continue
            chrom = parts[0]
            length = int(parts[1])
            mapped = int(parts[2])
            unmapped = int(parts[3])
            if length <= 0 or mapped <= 0 or chrom == "*":
                continue
            stats.append((chrom, length, mapped, unmapped))
    return stats


def get_sample_coverage(samp_bam, strict=False, meta=None):
    """Run samtools coverage once on 2% sample BAM and map chrom -> (breadth_pct, mean_depth)."""
    cov_map = {}
    sample_reads_total = 0
    saw_data_or_header = False
    try:
        proc = subprocess.run(
            ["samtools", "coverage", samp_bam],
            capture_output=True,
            text=True,
            check=True,
        )
        for line in proc.stdout.splitlines():
            if not line:
                continue
            if line.startswith("#"):
                saw_data_or_header = True
                continue
            cols = line.split("\t")
            if len(cols) >= 7:
                numreads = int(cols[3])
                breadth = float(cols[5])
                mean_depth = float(cols[6])
                if numreads < 0 or not math.isfinite(breadth) or not math.isfinite(mean_depth):
                    raise ValueError(
                        f"invalid coverage metrics for contig '{cols[0]}': "
                        f"numreads={cols[3]!r}, coverage={cols[5]!r}, meandepth={cols[6]!r}"
                    )
                cov_map[cols[0]] = (breadth, mean_depth)
                sample_reads_total += numreads
                saw_data_or_header = True
        if not saw_data_or_header:
            raise ValueError("samtools coverage produced empty output")
        if meta is not None:
            meta["ok"] = True
            meta["sample_reads_counted"] = sample_reads_total
    except (subprocess.SubprocessError, OSError, ValueError) as exc:
        cov_map = {}
        if meta is not None:
            meta["ok"] = False
            meta["sample_reads_counted"] = None
        detail = (getattr(exc, "stderr", "") or str(exc)).strip()
        if strict:
            raise RuntimeError(
                f"samtools coverage failed for '{samp_bam}' ({detail})"
            ) from exc
        sys.stderr.write(
            f"WARNING: samtools coverage failed for '{samp_bam}' ({detail}); "
            "defaulting breadth_pct and mean_depth to 0.0.\n"
        )
    return cov_map


def extract_and_normalize(loc_dir, strict_coverage=False):
    idx_file = os.path.join(loc_dir, "idx.txt")
    samp_bam = os.path.join(loc_dir, "samp.bam")
    raw_out = os.path.join(loc_dir, "base_profile.tsv")
    norm_out = os.path.join(loc_dir, "norm_profile.tsv")
    info_out = os.path.join(loc_dir, "sampling_info.json")

    stats = load_idxstats(idx_file)

    cov_meta = {}
    sig = inspect.signature(get_sample_coverage)
    if "strict" in sig.parameters and "meta" in sig.parameters:
        cov_map = get_sample_coverage(samp_bam, strict=strict_coverage, meta=cov_meta)
    else:
        cov_map = get_sample_coverage(samp_bam)
        cov_meta["ok"] = bool(cov_map)
        cov_meta["sample_reads_counted"] = None

    rows = []
    unrounded_rows = []
    for chrom, length, mapped, unmapped in stats:
        length_kb = length / 1000.0
        density = mapped / length_kb
        denom = mapped + unmapped
        mapped_ratio = (mapped / denom) if denom > 0 else 0.0
        log_mapped = math.log10(mapped + 1)
        log_len = math.log10(length + 1)
        breadth, mean_depth = cov_map.get(chrom, (0.0, 0.0))

        unrounded_rows.append({
            "chrom": chrom,
            "length_bp": length,
            "mapped_reads": mapped,
            "density_per_kb": density,
            "mapped_ratio": mapped_ratio,
            "log_mapped": log_mapped,
            "log_len": log_len,
            "mean_depth": mean_depth,
            "breadth_pct": breadth,
        })
        rows.append({
            "chrom": chrom,
            "length_bp": length,
            "mapped_reads": mapped,
            "density_per_kb": round(density, 4),
            "mapped_ratio": round(mapped_ratio, 4),
            "log_mapped": round(log_mapped, 4),
            "log_len": round(log_len, 4),
            "mean_depth": round(mean_depth, 4),
            "breadth_pct": round(breadth, 4),
        })

    raw_cols = [
        "chrom", "length_bp", "mapped_reads", "density_per_kb",
        "mapped_ratio", "log_mapped", "log_len", "mean_depth", "breadth_pct",
    ]
    num_cols = [
        "density_per_kb", "mapped_ratio", "log_mapped",
        "log_len", "mean_depth", "breadth_pct",
    ]
    norm_cols = ["chrom", "length_bp", "mapped_reads"] + [f"n_{c}" for c in num_cols]

    with open(raw_out, "w", encoding="utf-8", newline="\n") as f:
        f.write("\t".join(raw_cols) + "\n")
        for r in rows:
            f.write("\t".join(str(r[c]) for c in raw_cols) + "\n")
    print(f"  base_profile.tsv : {len(rows)} chromosomes")

    total_mapped = sum(r["mapped_reads"] for r in rows)
    cochran_n0 = cochran_sample_size()
    cochran_fpc = cochran_sample_size(population=total_mapped) if total_mapped > 0 else 0
    coverage_probe_ok = bool(cov_meta.get("ok", False))
    if coverage_probe_ok and cov_meta.get("sample_reads_counted") is not None:
        sample_reads_counted = int(cov_meta["sample_reads_counted"])
    else:
        sample_reads_counted = int(total_mapped * 0.02)

    sampling_info = {
        "total_mapped_reads": total_mapped,
        "chrom_count": len(rows),
        "cochran_n0_99_1pct": cochran_n0,
        "cochran_fpc_99_1pct": cochran_fpc,
        "coverage_probe_ok": coverage_probe_ok,
        "sample_reads_counted": sample_reads_counted,
        "filter_flags": FILTER_FLAGS,
    }
    with open(info_out, "w", encoding="utf-8", newline="\n") as f:
        json.dump(sampling_info, f, indent=2)

    if not rows:
        sys.stderr.write(
            f"WARNING: No valid mapped chromosomes found in '{idx_file}'; "
            "writing header-only norm_profile.tsv.\n"
        )
        with open(norm_out, "w", encoding="utf-8", newline="\n") as f:
            f.write("\t".join(norm_cols) + "\n")
        return rows

    print(
        f"  Cochran (1977) minimum n (99% CI, +/-1%): n0={cochran_n0:,} | "
        f"FPC={cochran_fpc:,} reads | 2% sample={sample_reads_counted:,} reads "
        f"(probe_ok={coverage_probe_ok})"
    )

    # Compute Min-Max normalization from unrounded raw floats to avoid double-rounding
    mins = {c: min(r[c] for r in unrounded_rows) for c in num_cols}
    maxs = {c: max(r[c] for r in unrounded_rows) for c in num_cols}

    with open(norm_out, "w", encoding="utf-8", newline="\n") as f:
        f.write("\t".join(norm_cols) + "\n")
        for r in unrounded_rows:
            nr = {k: r[k] for k in ("chrom", "length_bp", "mapped_reads")}
            for c in num_cols:
                rng = maxs[c] - mins[c]
                nr[f"n_{c}"] = round((r[c] - mins[c]) / rng, 6) if rng > 0 else 0.0
            f.write("\t".join(str(nr[c]) for c in norm_cols) + "\n")
    print(f"  norm_profile.tsv : Min-Max normalized {len(num_cols)} features")

    print("\n--- base_profile preview (top 6 rows) ---")
    with open(raw_out, "r", encoding="utf-8") as f:
        for i, line in enumerate(f):
            if i > 6:
                break
            print(line.rstrip())

    return rows


def main():
    parser = argparse.ArgumentParser(
        description="Stage 1.1: Adaptive BAM sampling metadata extraction and normalization."
    )
    parser.add_argument(
        "loc_dir",
        nargs="?",
        default="~/genomic_data/p1out",
        help="Local Stage 1 output directory containing idx.txt and samp.bam.",
    )
    parser.add_argument(
        "--strict-coverage",
        action="store_true",
        default=False,
        help="Exit non-zero if samtools coverage fails on samp.bam.",
    )
    args = parser.parse_args()
    loc_dir = os.path.expanduser(args.loc_dir)
    try:
        extract_and_normalize(loc_dir, strict_coverage=args.strict_coverage)
    except RuntimeError as exc:
        sys.stderr.write(f"ERROR: {exc}\n")
        sys.exit(1)


if __name__ == "__main__":
    main()
