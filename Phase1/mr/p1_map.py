#!/usr/bin/env python3
"""
p1_map.py — GenoBalance Phase 1 BaseProfiler Mapper + Combiner (Python Twin)
Fallback when gcc is unavailable; mirrors p1_map.c behavior identically.
"""

from collections import defaultdict
import math
import os
import re
import subprocess
import sys

CIGAR_RE = re.compile(r"(\d+)([MIDNSHP=X])")
MD_RE = re.compile(r"(\d+)|(\^[A-Za-z]+)|([A-Za-z])")
VALID_NTS = {"A", "T", "C", "G"}
FLUSH_LIMIT = 300000
PHRED_MAX = 93
UINT32_MAX = 0xFFFFFFFF


def _build_qbin_lut():
    """Precompute exact Joint-Error Phred bins over (seq_q, map_q) in [0..93] x [0..93]."""
    lut = [[0] * (PHRED_MAX + 1) for _ in range(PHRED_MAX + 1)]
    for qs in range(1, PHRED_MAX + 1):
        ps = 10.0 ** (-qs / 10.0)
        for qm in range(1, PHRED_MAX + 1):
            pm = 10.0 ** (-qm / 10.0)
            p_joint = 1.0 - (1.0 - ps) * (1.0 - pm)
            q_joint = -10.0 * math.log10(p_joint)
            if q_joint <= 10.0:
                lut[qs][qm] = 0
            elif q_joint <= 20.0:
                lut[qs][qm] = 1
            elif q_joint <= 30.0:
                lut[qs][qm] = 2
            else:
                lut[qs][qm] = 3
    return tuple(tuple(row) for row in lut)


_QBIN_LUT = _build_qbin_lut()


def load_rmap(path):
    rmap = []
    with open(path, "r", encoding="utf-8") as f:
        for line in f:
            if not line.strip() or line.startswith(("#", "chrom\t")):
                continue
            chrom, start, end, rid = line.strip().split("\t")
            rmap.append((chrom, int(start), int(end), int(rid)))
    rmap.sort(key=lambda item: (item[0], item[1], item[2]))
    return rmap


def _rmap_is_disjoint(rmap):
    for idx in range(1, len(rmap)):
        if rmap[idx - 1][0] == rmap[idx][0] and rmap[idx - 1][2] >= rmap[idx][1]:
            return False
    return True


def find_reducer(rmap, chrom, pos, cache, is_disjoint=True):
    if not rmap:
        return 0
    i = cache[0]
    if 0 <= i < len(rmap) and rmap[i][1] <= pos <= rmap[i][2] and rmap[i][0] == chrom:
        return rmap[i][3]

    # O(log R) binary search over sorted (chrom, start) intervals
    lo, hi = 0, len(rmap)
    while lo < hi:
        mid = (lo + hi) // 2
        mc, ms = rmap[mid][0], rmap[mid][1]
        if mc < chrom or (mc == chrom and ms <= pos):
            lo = mid + 1
        else:
            hi = mid
    if lo > 0:
        idx = lo - 1
        if rmap[idx][0] == chrom and rmap[idx][1] <= pos <= rmap[idx][2]:
            cache[0] = idx
            return rmap[idx][3]
        if not is_disjoint:
            while idx > 0:
                idx -= 1
                if rmap[idx][0] != chrom:
                    break
                if rmap[idx][1] <= pos <= rmap[idx][2]:
                    cache[0] = idx
                    return rmap[idx][3]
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
    """Discretize exact Joint-Error Phred score into {0, 1, 2, 3}."""
    qs = 0 if seq_q < 0 else (PHRED_MAX if seq_q > PHRED_MAX else seq_q)
    qm = 0 if map_q < 0 else (PHRED_MAX if map_q > PHRED_MAX else map_q)
    return _QBIN_LUT[qs][qm]


def parse_region(reg):
    """Parse 'chrom:start-end' supporting contig names containing ':' (e.g. HLA contigs)."""
    if ":" not in reg:
        raise ValueError(f"Malformed region token: {reg!r}")
    chrom, se = reg.rsplit(":", 1)
    if not chrom or "-" not in se:
        raise ValueError(f"Malformed region token: {reg!r}")
    rs_str, re_str = se.split("-", 1)
    if not (rs_str.isascii() and rs_str.isdigit() and re_str.isascii() and re_str.isdigit()):
        raise ValueError(f"Malformed region token: {reg!r}")
    rs, re_end = int(rs_str), int(re_str)
    if rs > UINT32_MAX or re_end > UINT32_MAX or rs > re_end:
        raise ValueError(f"Invalid region coordinates: {reg!r}")
    return chrom, rs, re_end


def flush_comb(comb, rmap, chrom, sample, cache, emit_fn=None, is_disjoint=True):
    if emit_fn is None:
        emit_fn = sys.stdout.write
    for (pos, nt, cig, qb), cnt in comb.items():
        rid = find_reducer(rmap, chrom, pos, cache, is_disjoint=is_disjoint)
        emit_fn(f"{rid}\t{chrom}\t{pos:010d}\t{sample}\t{nt}\t{cig}\t{qb}\t{cnt}\n")
    comb.clear()


def process_sam_stream(
    lines, chrom, r_start, r_end, sample_id, rmap, emit_fn=None, flush_limit=FLUSH_LIMIT
):
    """Stream SAM alignment lines within [r_start, r_end] and emit combined <K1P, V1P> records."""
    if emit_fn is None:
        emit_fn = sys.stdout.write
    sorted_rmap = sorted(rmap, key=lambda item: (item[0], item[1], item[2])) if rmap else []
    is_disjoint = _rmap_is_disjoint(sorted_rmap)
    comb = defaultdict(int)
    cache = [0]

    for sline in lines:
        line = sline.rstrip("\r\n")
        if not line or line[0] == "@":
            continue
        cols = line.split("\t")
        if len(cols) < 11 or cols[5] in ("*", "") or cols[9] in ("*", ""):
            continue

        try:
            ref_pos = int(cols[3])
            mapq = int(cols[4])
        except ValueError:
            continue
        if ref_pos <= 0 or ref_pos > UINT32_MAX:
            continue
        read_start = ref_pos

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
                # Left-anchor insertion to preceding aligned base so trailing I never drops across splits
                anchor = (ref_pos - 1) if ref_pos > read_start else ref_pos
                for _ in range(oplen):
                    if r_start <= anchor <= r_end and q_pos < seq_len:
                        sq = max(0, ord(qual[q_pos]) - 33) if (has_q and q_pos < qual_len) else 20
                        nt = seq[q_pos] if seq[q_pos] in VALID_NTS else "N"
                        comb[(anchor, nt, "I", qbin(sq, mapq))] += 1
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
            flush_comb(comb, sorted_rmap, chrom, sample_id, cache, emit_fn, is_disjoint=is_disjoint)

    flush_comb(comb, sorted_rmap, chrom, sample_id, cache, emit_fn, is_disjoint=is_disjoint)


def main(argv=None):
    args = sys.argv if argv is None else argv

    if len(args) >= 2 and args[1] in ("--version", "-v"):
        sys.stdout.write("p1_map (GenoBalance Phase 1 Mapper+Combiner) 2.0\n")
        return
    if len(args) >= 2 and args[1] in ("--help", "-h"):
        sys.stdout.write("p1_map (GenoBalance Phase 1 Mapper+Combiner) 2.0\n")
        sys.stdout.write(
            f"Usage: {args[0]} <rmap.tsv> | --test-sam <chrom> <rs> <re> <sample> [rmap.tsv]\n"
        )
        return

    if len(args) >= 2 and args[1] == "--test-sam":
        if len(args) < 6:
            sys.stderr.write(f"Usage: {args[0]} --test-sam <chrom> <rs> <re> <sample> [rmap.tsv]\n")
            sys.exit(1)
        chrom = args[2]
        try:
            rs = int(args[3])
            re_end = int(args[4])
        except ValueError:
            sys.stderr.write(f"Invalid region coordinates: {args[3]} {args[4]}\n")
            sys.exit(1)
        if rs < 0 or re_end < 0 or rs > UINT32_MAX or re_end > UINT32_MAX or rs > re_end:
            sys.stderr.write(f"Invalid region coordinates: {args[3]}-{args[4]}\n")
            sys.exit(1)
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
            try:
                chrom, rs, re_end = parse_region(reg)
            except ValueError as exc:
                sys.stderr.write(f"{exc}\n")
                sys.exit(1)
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
