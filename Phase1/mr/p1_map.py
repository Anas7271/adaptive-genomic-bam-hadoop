#!/usr/bin/env python3
"""
p1_map.py — Samaddar et al. (2019) Algorithm 1 Mapper + Combiner (Python Twin)
Fallback when gcc is unavailable; mirrors p1_map.c behavior identically.
"""

from collections import defaultdict
import re
import subprocess
import sys

CIGAR_RE = re.compile(r"(\d+)([MIDNSHP=X])")
MD_RE = re.compile(r"(\d+)|(\^[A-Za-z]+)|([A-Za-z])")


def load_rmap(path):
    rmap = []
    with open(path) as f:
        for line in f:
            if not line.strip() or line.startswith(("#", "chrom\t")):
                continue
            chrom, start, end, rid = line.strip().split("\t")
            rmap.append((chrom, int(start), int(end), int(rid)))
    return rmap


def find_reducer(rmap, chrom, pos, cache):
    i = cache[0]
    if 0 <= i < len(rmap) and rmap[i][1] <= pos <= rmap[i][2] and rmap[i][0] == chrom:
        return rmap[i][3]
    for idx, (c, s, e, rid) in enumerate(rmap):
        if s <= pos <= e and c == chrom:
            cache[0] = idx
            return rid
    return 0


def parse_md(md):
    mm = []
    for num, _, base in MD_RE.findall(md):
        if num:
            mm.extend([0] * int(num))
        elif base:
            mm.append(1)
    return mm


def qbin(seq_q, map_q):
    """Discretize Joint Probability Phred score into {0, 1, 2, 3}."""
    q = seq_q + map_q
    return 0 if q <= 10 else (1 if q <= 20 else (2 if q <= 30 else 3))


def flush_comb(comb, rmap, chrom, sample, cache):
    for (pos, nt, cig, qb), cnt in comb.items():
        rid = find_reducer(rmap, chrom, pos, cache)
        sys.stdout.write(f"{rid}\t{chrom}\t{pos:010d}\t{sample}\t{nt}\t{cig}\t{qb}\t{cnt}\n")
    comb.clear()


def main():
    rmap = load_rmap(sys.argv[1])
    cache = [0]

    for raw in sys.stdin:
        line = raw.rstrip("\r\n")
        if not line:
            continue
        if not line.startswith("S_") and "\t" in line:
            line = line.split("\t", 1)[1]
        parts = line.split("\t")
        if len(parts) < 5:
            continue
        _, _, sample, bam, regs = parts[:5]

        for reg in regs.split(";"):
            chrom, se = reg.split(":")
            rs, re_end = map(int, se.split("-"))
            proc = subprocess.Popen(
                ["samtools", "view", "-F", "0x704", "-q", "20", bam, f"{chrom}:{rs}-{re_end}"],
                stdout=subprocess.PIPE,
                text=True,
            )
            comb = defaultdict(int)
            for sline in proc.stdout:
                if sline[0] == "@":
                    continue
                cols = sline.rstrip("\n").split("\t")
                if len(cols) < 11 or cols[5] == "*" or cols[9] == "*":
                    continue

                ref_pos, mapq = int(cols[3]), int(cols[4])
                cigar, seq, qual = cols[5], cols[9].upper(), cols[10]
                has_q = qual != "*"
                md_mm = next((parse_md(t[5:]) for t in cols[11:] if t.startswith("MD:Z:")), [])

                q_pos = md_idx = 0
                for n_str, op in CIGAR_RE.findall(cigar):
                    oplen = int(n_str)
                    if op in ("M", "=", "X"):
                        for _ in range(oplen):
                            is_mm = (op == "X") or (op == "M" and md_idx < len(md_mm) and md_mm[md_idx] == 1)
                            md_idx += 1
                            if rs <= ref_pos <= re_end:
                                sq = max(0, ord(qual[q_pos]) - 33) if has_q else 20
                                nt = seq[q_pos] if seq[q_pos] in "ATCG" else "N"
                                comb[(ref_pos, nt, "X" if is_mm else "M", qbin(sq, mapq))] += 1
                            ref_pos += 1
                            q_pos += 1
                    elif op == "I":
                        for _ in range(oplen):
                            if rs <= ref_pos <= re_end:
                                sq = max(0, ord(qual[q_pos]) - 33) if has_q else 20
                                nt = seq[q_pos] if seq[q_pos] in "ATCG" else "N"
                                comb[(ref_pos, nt, "I", qbin(sq, mapq))] += 1
                            q_pos += 1
                    elif op == "D":
                        qb = qbin(0, mapq)
                        for _ in range(oplen):
                            if rs <= ref_pos <= re_end:
                                comb[(ref_pos, "-", "D", qb)] += 1
                            ref_pos += 1
                    elif op == "N":
                        ref_pos += oplen
                    elif op == "S":
                        q_pos += oplen

                if len(comb) >= 300000:
                    flush_comb(comb, rmap, chrom, sample, cache)

            if proc.wait() != 0:
                sys.stderr.write(f"samtools failed for {reg}\n")
                sys.exit(1)
            flush_comb(comb, rmap, chrom, sample, cache)


if __name__ == "__main__":
    main()
