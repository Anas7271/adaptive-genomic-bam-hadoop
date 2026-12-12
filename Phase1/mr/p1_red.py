#!/usr/bin/env python3
"""
p1_red.py — GenoBalance Phase 1 BaseProfiler Grouper & Reducer

Input (sorted by Hadoop Shuffle on <red_id, chrom, pos_10d, sample_id>):
  red_id \t chrom \t pos_10d \t sample_id \t nt \t cigar \t qbin \t count

Output (<K1R, V1R> 18 columns: 3 key + 13 base-profile metrics + aligned_cov + gc_pct):
  chrom \t pos \t sample_id \t base_cov \t A \t T \t C \t G \t
  c_match \t c_mismatch \t c_del \t c_ins \t q0 \t q1 \t q2 \t q3 \t
  aligned_cov \t gc_pct
"""

import sys


NT_IDX = {"A": 1, "T": 2, "C": 3, "G": 4}
CIG_IDX = {"M": 5, "X": 6, "D": 7, "I": 8}


def emit(cur_key, stats, emit_fn=None):
    if emit_fn is None:
        emit_fn = sys.stdout.write
    chrom, pos, sample = cur_key
    aligned_cov = stats[5] + stats[6] + stats[7]  # M + X + D (exact mpileup reference depth)
    atcg = stats[1] + stats[2] + stats[3] + stats[4]
    gc_pct = round(((stats[3] + stats[4]) / atcg * 100.0), 2) if atcg > 0 else 0.0
    emit_fn(
        f"{chrom}\t{pos}\t{sample}\t"
        + "\t".join(str(x) for x in stats)
        + f"\t{aligned_cov}\t{gc_pct}\n"
    )


def reduce_stream(lines, emit_fn=None):
    """Aggregate sorted mapper tuples into 18-column base-profile rows."""
    if emit_fn is None:
        emit_fn = sys.stdout.write
    cur_key = None
    stats = [0] * 13  # [base_cov, A, T, C, G, M, X, D, I, q0, q1, q2, q3]

    for line in lines:
        stripped = line.rstrip("\r\n")
        if not stripped:
            continue
        parts = stripped.split("\t")
        if len(parts) < 8:
            continue
        key = (parts[1], int(parts[2]), parts[3])
        if cur_key is not None and key != cur_key:
            emit(cur_key, stats, emit_fn)
            stats = [0] * 13

        cur_key = key
        cnt = int(parts[7])
        stats[0] += cnt
        ni = NT_IDX.get(parts[4])
        ci = CIG_IDX.get(parts[5])
        qb = int(parts[6])
        if ni:
            stats[ni] += cnt
        if ci:
            stats[ci] += cnt
        if 0 <= qb <= 3:
            stats[9 + qb] += cnt

    if cur_key is not None:
        emit(cur_key, stats, emit_fn)


def main():
    reduce_stream(sys.stdin, sys.stdout.write)


if __name__ == "__main__":
    main()
