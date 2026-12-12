#!/usr/bin/env python3
"""
s1_sampler.py — Stage 1.1: Adaptive BAM Sampling & Feature Normalization
Reads idxstats (idx.txt) + 2% filtered BAM sample (samp.bam) to compute
per-chromosome features and Min-Max normalized vectors without scanning
the full 15.1 GB BAM file.
"""

import math
import os
import subprocess
import sys


def cochran_sample_size(z=2.576, e=0.01, p=0.5, population=None):
    """Compute Cochran (1977) minimum sample size with optional finite-population correction.

    Defaults correspond to 99% confidence (z=2.576), +/-1% margin of error (e=0.01),
    and maximum variance proportion (p=0.5), yielding n0 = 16,590 reads.
    """
    if z <= 0:
        raise ValueError(f"z-score must be positive, got {z}")
    if e <= 0:
        raise ValueError(f"margin of error must be positive, got {e}")
    if not (0.0 < p < 1.0):
        raise ValueError(f"proportion p must lie in (0, 1), got {p}")
    n0 = (z ** 2) * p * (1.0 - p) / (e ** 2)
    if population is not None:
        if population <= 0:
            raise ValueError(f"population size must be positive, got {population}")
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


def get_sample_coverage(samp_bam):
    """Run samtools coverage once on 2% sample BAM and map chrom -> (breadth_pct, mean_depth)."""
    cov_map = {}
    try:
        proc = subprocess.run(
            ["samtools", "coverage", samp_bam],
            capture_output=True,
            text=True,
            check=True,
        )
        for line in proc.stdout.splitlines():
            if not line or line.startswith("#"):
                continue
            cols = line.split("\t")
            if len(cols) >= 7:
                cov_map[cols[0]] = (float(cols[5]), float(cols[6]))
    except (subprocess.CalledProcessError, FileNotFoundError, OSError) as exc:
        detail = (getattr(exc, "stderr", "") or str(exc)).strip()
        sys.stderr.write(
            f"WARNING: samtools coverage failed for '{samp_bam}' ({detail}); "
            "defaulting breadth_pct and mean_depth to 0.0.\n"
        )
    return cov_map


def extract_and_normalize(loc_dir):
    idx_file = os.path.join(loc_dir, "idx.txt")
    samp_bam = os.path.join(loc_dir, "samp.bam")
    raw_out = os.path.join(loc_dir, "base_profile.tsv")
    norm_out = os.path.join(loc_dir, "norm_profile.tsv")

    stats = load_idxstats(idx_file)
    cov_map = get_sample_coverage(samp_bam)

    rows = []
    for chrom, length, mapped, unmapped in stats:
        length_kb = length / 1000.0
        density = mapped / length_kb
        denom = mapped + unmapped
        mapped_ratio = (mapped / denom) if denom > 0 else 0.0
        log_mapped = math.log10(mapped + 1)
        log_len = math.log10(length + 1)
        breadth, mean_depth = cov_map.get(chrom, (0.0, 0.0))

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

    if not rows:
        sys.stderr.write(
            f"WARNING: No valid mapped chromosomes found in '{idx_file}'; "
            "writing header-only norm_profile.tsv.\n"
        )
        with open(norm_out, "w", encoding="utf-8", newline="\n") as f:
            f.write("\t".join(norm_cols) + "\n")
        return rows

    total_mapped = sum(r["mapped_reads"] for r in rows)
    min_cochran = cochran_sample_size(population=total_mapped)
    est_2pct = int(round(total_mapped * 0.02))
    print(
        f"  Cochran (1977) minimum n (99% CI, +/-1%): {min_cochran:,} reads "
        f"| 2% sample ~= {est_2pct:,} reads"
    )

    mins = {c: min(r[c] for r in rows) for c in num_cols}
    maxs = {c: max(r[c] for r in rows) for c in num_cols}

    with open(norm_out, "w", encoding="utf-8", newline="\n") as f:
        f.write("\t".join(norm_cols) + "\n")
        for r in rows:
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
    loc_dir = os.path.expanduser(sys.argv[1] if len(sys.argv) > 1 else "~/genomic_data/p1out")
    extract_and_normalize(loc_dir)


if __name__ == "__main__":
    main()
