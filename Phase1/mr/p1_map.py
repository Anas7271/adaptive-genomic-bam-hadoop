#!/usr/bin/env python3
"""
p1_map.py — Samaddar et al. (2019) Algorithm 1 Mapper + Combiner (Python Twin)
Fallback when gcc is unavailable; mirrors p1_map.c behavior identically.
"""

from collections import defaultdict
import os
import re
import subprocess
import sys

CIGAR_RE = re.compile(r"(\d+)([MIDNSHP=X])")
MD_RE = re.compile(r"(\d+)|(\^[A-Za-z]+)|([A-Za-z])")
VALID_NTS = {"A", "T", "C", "G"}


def load_rmap(path):
    rmap = []
    with open(path, "r", encoding="utf-8") as f:
        for line in f:
            if not line.strip() or line.startswith(("#", "chrom\t")):
                continue
            chrom, start, end, rid = line.strip().split("\t")
            rmap.append((chrom, int(start), int(end), int(rid)))
    return rmap


def find_reducer(rmap, chrom, pos, cache):
    if not rmap:
        return 0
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


def parse_region(reg):
    """Parse 'chrom:start-end' supporting contig names containing ':' (e.g. HLA contigs)."""
    chrom, se = reg.rsplit(":", 1)
    rs_str, re_str = se.split("-", 1)
    return chrom, int(rs_str), int(re_str)


def flush_comb(comb, rmap, chrom, sample, cache, emit_fn=None):
    if emit_fn is None:
        emit_fn = sys.stdout.write
    for (pos, nt, cig, qb), cnt in comb.items():
        rid = find_reducer(rmap, chrom, pos, cache)
        emit_fn(f"{rid}\t{chrom}\t{pos:010d}\t{sample}\t{nt}\t{cig}\t{qb}\t{cnt}\n")
    comb.clear()


def process_sam_stream(lines, chrom, r_start, r_end, sample_id, rmap, emit_fn=None, flush_limit=300000):
    """Stream SAM alignment lines within [r_start, r_end] and emit combined <K1P, V1P> records."""
    if emit_fn is None:
        emit_fn = sys.stdout.write
    comb = defaultdict(int)
    cache = [0]

    for sline in lines:
        line = sline.rstrip("\r\n")
        if not line or line[0] == "@":
            continue
        cols = line.split("\t")
        if len(cols) < 11 or cols[5] in ("*", "") or cols[9] in ("*", ""):
            continue

        ref_pos, mapq = int(cols[3]), int(cols[4])
        cigar, seq, qual = cols[5], cols[9].upper(), cols[10]
        seq_len = len(seq)
        has_q = qual != "" and qual != "*"
        qual_len = len(qual) if has_q else 0
        md_mm = next((parse_md(t[5:]) for t in cols[11:] if t.startswith("MD:Z:")), [])
        md_len = len(md_mm)

        q_pos = 0
        md_idx = 0
        for n_str, op in CIGAR_RE.findall(cigar):
            oplen = int(n_str)
            if op in ("M", "=", "X"):
                for _ in range(oplen):
                    is_mm = (op == "X") or (op == "M" and md_idx < md_len and md_mm[md_idx] == 1)
                    md_idx += 1
                    if r_start <= ref_pos <= r_end and q_pos < seq_len:
                        sq = max(0, ord(qual[q_pos]) - 33) if (has_q and q_pos < qual_len) else 20
                        nt = seq[q_pos] if seq[q_pos] in VALID_NTS else "N"
                        comb[(ref_pos, nt, "X" if is_mm else "M", qbin(sq, mapq))] += 1
                    ref_pos += 1
                    q_pos += 1
            elif op == "I":
                for _ in range(oplen):
                    if r_start <= ref_pos <= r_end and q_pos < seq_len:
                        sq = max(0, ord(qual[q_pos]) - 33) if (has_q and q_pos < qual_len) else 20
                        nt = seq[q_pos] if seq[q_pos] in VALID_NTS else "N"
                        comb[(ref_pos, nt, "I", qbin(sq, mapq))] += 1
                    q_pos += 1
            elif op == "D":
                qb = qbin(0, mapq)
                for _ in range(oplen):
                    if r_start <= ref_pos <= r_end:
                        comb[(ref_pos, "-", "D", qb)] += 1
                    ref_pos += 1
            elif op == "N":
                ref_pos += oplen
            elif op == "S":
                q_pos += oplen

        if len(comb) >= flush_limit:
            flush_comb(comb, rmap, chrom, sample_id, cache, emit_fn)

    flush_comb(comb, rmap, chrom, sample_id, cache, emit_fn)


def main(argv=None):
    args = sys.argv if argv is None else argv

    if len(args) >= 2 and args[1] == "--test-sam":
        if len(args) < 6:
            sys.stderr.write(f"Usage: {args[0]} --test-sam <chrom> <rs> <re> <sample> [rmap.tsv]\n")
            sys.exit(1)
        chrom = args[2]
        rs = int(args[3])
        re_end = int(args[4])
        sample = args[5]
        if len(args) >= 7:
            rmap = load_rmap(args[6])
        else:
            rmap = load_rmap("rmap.tsv") if os.path.exists("rmap.tsv") else []
        process_sam_stream(sys.stdin, chrom, rs, re_end, sample, rmap, sys.stdout.write)
        return

    if len(args) < 2:
        sys.stderr.write(f"Usage: {args[0]} <rmap.tsv> | --test-sam <chrom> <rs> <re> <sample> [rmap.tsv]\n")
        sys.exit(1)
    rmap = load_rmap(args[1])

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
            if not reg:
                continue
            chrom, rs, re_end = parse_region(reg)
            with subprocess.Popen(
                ["samtools", "view", "-F", "0x704", "-q", "20", bam, f"{chrom}:{rs}-{re_end}"],
                stdout=subprocess.PIPE,
                text=True,
            ) as proc:
                process_sam_stream(proc.stdout, chrom, rs, re_end, sample, rmap, sys.stdout.write)
                if proc.wait() != 0:
                    sys.stderr.write(f"samtools failed for {reg}\n")
                    sys.exit(1)


if __name__ == "__main__":
    main()
