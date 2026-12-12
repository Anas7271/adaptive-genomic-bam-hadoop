#!/usr/bin/env python3
"""
split_utils.py — GenoBalance Stage 1.5 MapReduce Split Planner & Metrics Recorder.

Supports two sub-workflows:
  1. --plan {static,adaptive}:
       Generates targets.{tsv,bed}, splits_{static,adaptive}.tsv, and
       rmap_{static,adaptive}.tsv using either:
         - Static Uniform Coordinate Slicing (exact integer divmod baseline)
         - Adaptive Contiguous Prefix-Sum Packing with decoupled mapper/reducer cost models
           over 2% samp.bam bedcov + optional pinned HLPT worker speeds (--hlpt-pinned)
  2. --metrics {static,adaptive}:
       Parses Hadoop streaming counters (mr_{static,adaptive}.log) and reducer
       part byte sizes (parts_{static,adaptive}.txt), writes stat_timing.json or
       adap_timing.json, and auto-merges mr_timings.json when both exist.
"""

import argparse
import json
import math
import os
import re
import statistics
import subprocess
import sys


ENSEMBL_TO_UCSC = {"MT": "chrM"}
UCSC_TO_ENSEMBL = {"chrM": "MT"}


def _parse_idxstats_text(text):
    chrom_len = {}
    for line in text.splitlines():
        parts = line.strip().split("\t")
        if len(parts) >= 2 and parts[0] != "*":
            try:
                chrom_len[parts[0]] = int(parts[1])
            except ValueError:
                continue
    return chrom_len


def load_chrom_lengths(loc, bam):
    """Load chromosome lengths from cached idx.txt or `samtools idxstats`."""
    idx_file = os.path.join(loc, "idx.txt")
    chrom_len = {}
    if os.path.exists(idx_file) and os.path.getsize(idx_file) > 0:
        with open(idx_file, "r", encoding="utf-8") as f:
            chrom_len = _parse_idxstats_text(f.read())

    if not chrom_len:
        out = subprocess.check_output(["samtools", "idxstats", bam], text=True)
        with open(idx_file, "w", encoding="utf-8", newline="\n") as f:
            f.write(out)
        chrom_len = _parse_idxstats_text(out)

    return chrom_len


def resolve_contig(chrom_len, name):
    """Resolve Ensembl ('1', '20', '22', 'MT') or UCSC ('chr1', 'chr20', 'chr22', 'chrM') contig names."""
    if name in chrom_len:
        return name
    if name in ENSEMBL_TO_UCSC and ENSEMBL_TO_UCSC[name] in chrom_len:
        return ENSEMBL_TO_UCSC[name]
    if name in UCSC_TO_ENSEMBL and UCSC_TO_ENSEMBL[name] in chrom_len:
        return UCSC_TO_ENSEMBL[name]
    if name.startswith("chr"):
        alt = name[3:]
        if alt in chrom_len:
            return alt
    else:
        alt = f"chr{name}"
        if alt in chrom_len:
            return alt
    return None


def build_targets(mode, chrom_len, meta):
    """Resolve target genomic intervals for `bench` or single-chromosome mode."""
    if mode == "bench":
        c1 = resolve_contig(chrom_len, "1") or "1"
        c20 = resolve_contig(chrom_len, "20") or "20"
        c22 = resolve_contig(chrom_len, "22") or "22"
        cmt = resolve_contig(chrom_len, "MT") or ("chrM" if c1.startswith("chr") else "MT")
        raw_targets = [
            (c1, 2000000, 3500000),
            (c1, 121000000, 124000000),
            (c20, 1000000, 3500000),
            (c22, 16000000, 18500000),
            (cmt, 1, chrom_len.get(cmt, 16569)),
        ]
        targets = []
        for c, s, e in raw_targets:
            clen = chrom_len.get(c)
            if clen is not None:
                if clen <= 0 or s > clen:
                    continue
                targets.append((c, max(1, s), min(e, clen)))
            else:
                targets.append((c, s, e))
        if not targets:
            for c in (c1, c20, c22, cmt):
                clen = chrom_len.get(c, 0)
                if clen > 0:
                    targets.append((c, 1, clen))
    else:
        resolved = resolve_contig(chrom_len, mode)
        if resolved is not None:
            targets = [(resolved, 1, chrom_len[resolved])]
        else:
            raise SystemExit(f"Unknown mode: {mode}")

    with open(os.path.join(meta, "targets.bed"), "w", encoding="utf-8", newline="\n") as f:
        f.writelines(f"{c}\t{s - 1}\t{e}\n" for c, s, e in targets)
    with open(os.path.join(meta, "targets.tsv"), "w", encoding="utf-8", newline="\n") as f:
        f.writelines(f"{c}\t{s}\t{e}\n" for c, s, e in targets)
    return targets


def slice_uniform(regions, k_parts):
    """Uniform genomic coordinate slicing baseline using exact integer divmod."""
    if k_parts <= 0:
        raise ValueError("k_parts must be >= 1")
    total_bp = sum(e - s + 1 for _, s, e in regions)
    base_bp, extra = divmod(total_bp, k_parts)
    buckets = [[] for _ in range(k_parts)]
    rem = list(regions)
    idx = 0
    for b in range(k_parts):
        need = base_bp + (1 if b < extra else 0)
        while idx < len(rem) and need > 0:
            c, s, e = rem[idx]
            avail = e - s + 1
            if avail <= need:
                buckets[b].append((c, s, e))
                need -= avail
                idx += 1
            else:
                buckets[b].append((c, s, s + need - 1))
                rem[idx] = (c, s + need, e)
                need = 0
    return buckets


def _find_header_col(headers, candidates):
    for cand in candidates:
        if cand in headers:
            return headers.index(cand)
    return None


def load_worker_speeds(nodes_file, n_reds):
    """Read header-aware worker normalized throughput scores from HLPT Stage 1.4 `nodes.tsv`.

    Accepts either a directory containing `nodes.tsv` or a direct path to a `nodes.tsv` file.
    """
    if n_reds <= 0:
        return []
    nodes_path = os.path.join(nodes_file, "nodes.tsv") if os.path.isdir(nodes_file) else nodes_file
    if not os.path.exists(nodes_path):
        return [1.0] * n_reds

    with open(nodes_path, "r", encoding="utf-8") as f:
        raw_lines = [line.rstrip("\r\n") for line in f if line.strip()]
    if len(raw_lines) < 2:
        return [1.0] * n_reds

    headers = [h.strip().lower() for h in raw_lines[0].split("\t")]
    host_idx = _find_header_col(headers, ("node", "host", "hostname"))
    if host_idx is None:
        host_idx = 0

    score_candidates = []
    for col_name in ("reads_per_sec", "speed_score", "score"):
        idx = _find_header_col(headers, (col_name,))
        if idx is not None:
            score_candidates.append(idx)
    if not score_candidates and len(headers) >= 2:
        score_candidates.append(len(headers) - 1)
    if not score_candidates:
        return [1.0] * n_reds

    parsed_rows = []
    for line in raw_lines[1:]:
        parts = [p.strip() for p in line.split("\t")]
        if host_idx >= len(parts):
            continue
        name = parts[host_idx]
        if not name:
            continue
        parsed_rows.append((name, parts))

    if not parsed_rows:
        return [1.0] * n_reds

    non_master = [row for row in parsed_rows if "master" not in row[0].lower()]
    selected_rows = non_master if non_master else parsed_rows

    scores = []
    for score_idx in score_candidates:
        col_scores = []
        for _, parts in selected_rows:
            if score_idx >= len(parts):
                continue
            try:
                val = float(parts[score_idx])
            except ValueError:
                continue
            if math.isfinite(val) and val > 0.0:
                col_scores.append(val)
        if col_scores:
            scores = col_scores
            break

    if not scores:
        return [1.0] * n_reds
    mean_score = sum(scores) / len(scores)
    if not math.isfinite(mean_score) or mean_score <= 0.0:
        return [1.0] * n_reds
    norm = [s / mean_score for s in scores]
    return [norm[i % len(norm)] for i in range(n_reds)]


def reducer_bin_weight(span_bp, depth_sum, covered_bp=None, sample_scale=1.0):
    """Post-combiner reducer cost model: covered_bp * (1.0 + log2(1.0 + mean_depth)).

    In-memory mapper combining collapses read depth per coordinate into O(1) distinct keys,
    so reducer I/O scales with covered reference span rather than raw pileup depth.
    """
    span = max(1, int(span_bp))
    depth = max(0.0, float(depth_sum))
    if depth <= 0.0 and (covered_bp is None or covered_bp <= 0):
        return 1
    scale = max(1.0, float(sample_scale))
    est_depth_sum = depth * scale
    est_mean_over_span = est_depth_sum / span
    if covered_bp is None:
        cov_bp = span * (1.0 - math.exp(-est_mean_over_span))
    else:
        cov_bp = max(0.0, min(float(span), float(covered_bp)))
    mean_depth = (est_depth_sum / cov_bp) if cov_bp > 0.0 else 0.0
    return max(1, int(round(cov_bp * (1.0 + math.log2(1.0 + mean_depth)))))


def contiguous_prefix_pack(bins, k_parts, speeds=None):
    """Pack ordered probe bins into contiguous buckets weighted by worker speed."""
    if k_parts <= 0:
        raise ValueError("k_parts must be >= 1")
    if speeds is None or len(speeds) == 0:
        speeds = [1.0] * k_parts
    elif len(speeds) < k_parts:
        speeds = [speeds[i % len(speeds)] for i in range(k_parts)]

    buckets = [[] for _ in range(k_parts)]
    loads = [0] * k_parts
    idx, n = 0, len(bins)

    if n <= k_parts:
        for i in range(n):
            buckets[i].append(bins[i][:3])
            loads[i] = bins[i][3]
    else:
        for b in range(k_parts):
            if b == k_parts - 1:
                while idx < n:
                    buckets[b].append(bins[idx][:3])
                    loads[b] += bins[idx][3]
                    idx += 1
                break

            rem_w = sum(x[3] for x in bins[idx:])
            rem_sp = sum(speeds[b:])
            rem_slots = k_parts - b
            if rem_sp > 0:
                target_w = rem_w * (speeds[b] / rem_sp)
            else:
                target_w = rem_w / rem_slots
            rem_buckets = k_parts - 1 - b
            cur = 0
            while idx < n - rem_buckets:
                w = bins[idx][3]
                if cur == 0 or abs(cur + w - target_w) <= abs(cur - target_w):
                    buckets[b].append(bins[idx][:3])
                    cur += w
                    idx += 1
                else:
                    break
            loads[b] = cur

    # Merge contiguous neighboring bins so each mapper spawns minimal samtools calls
    merged = []
    for bk in buckets:
        out = []
        for c, s, e in bk:
            if out and out[-1][0] == c and out[-1][2] + 1 == s:
                out[-1] = (c, out[-1][1], e)
            else:
                out.append((c, s, e))
        merged.append(out)
    return merged, loads


def plan_adaptive(targets, loc, meta, bam, mode, n_maps, n_reds, hlpt_pinned=False, use_worker_speeds=None):
    """Probe 2% samp.bam coverage via bedcov and build decoupled mapper/reducer splits."""
    probe_bins = []
    for c, s, e in targets:
        step = 2000 if c in ("MT", "chrM") else (100000 if mode == "bench" else max(100000, (e - s + 1) // 200))
        pos = s
        while pos <= e:
            pe = min(e, pos + step - 1)
            probe_bins.append((c, pos, pe))
            pos = pe + 1

    bed_f = os.path.join(meta, "probe.bed")
    with open(bed_f, "w", encoding="utf-8", newline="\n") as f:
        f.writelines(f"{c}\t{s - 1}\t{e}\n" for c, s, e in probe_bins)

    samp_bam = os.path.join(loc, "samp.bam")
    samp_has_index = (
        os.path.exists(samp_bam + ".bai")
        or os.path.exists(os.path.splitext(samp_bam)[0] + ".bai")
    )
    using_samp = os.path.exists(samp_bam) and samp_has_index
    if using_samp:
        bedcov_cmd = ["samtools", "bedcov", bed_f, samp_bam]
    else:
        bedcov_cmd = ["samtools", "bedcov", "-Q", "20", bed_f, bam]
    cov_out = subprocess.check_output(bedcov_cmd, text=True)

    sample_scale = 50.0 if using_samp else 1.0
    map_wbins = []
    red_wbins = []
    for line in cov_out.strip().splitlines():
        p = line.split("\t")
        chrom = p[0]
        s = int(p[1]) + 1
        e = int(p[2])
        depth_sum = float(p[3])
        covered_bp = float(p[4]) if len(p) >= 5 else None
        # Mapper cost scales with raw depth (BAM decompression + CIGAR/MD parsing)
        map_w = int(depth_sum) + 500
        # Reducer cost scales with post-combiner unique covered span * (1 + log2(1 + mean_depth))
        red_w = reducer_bin_weight(e - s + 1, depth_sum, covered_bp=covered_bp, sample_scale=sample_scale)
        map_wbins.append((chrom, s, e, map_w))
        red_wbins.append((chrom, s, e, red_w))

    apply_speeds = hlpt_pinned if use_worker_speeds is None else bool(use_worker_speeds)
    red_speeds = load_worker_speeds(loc, n_reds) if apply_speeds else None
    adap_maps, _ = contiguous_prefix_pack(map_wbins, n_maps)
    adap_reds, red_est = contiguous_prefix_pack(red_wbins, n_reds, red_speeds)
    return adap_maps, adap_reds, red_est


def write_mr_inputs(meta, kind, map_splits, red_splits, sample, bam):
    """Write NLineInputFormat mapper splits and reducer coordinate lookup table."""
    splits_path = os.path.join(meta, f"splits_{kind}.tsv")
    rmap_path = os.path.join(meta, f"rmap_{kind}.tsv")

    with open(splits_path, "w", encoding="utf-8", newline="\n") as f:
        for i, regs in enumerate(map_splits):
            if regs:
                reg_str = ";".join(f"{c}:{s}-{e}" for c, s, e in regs)
                f.write(f"S_{i:02d}\t{i}\t{sample}\t{bam}\t{reg_str}\n")

    with open(rmap_path, "w", encoding="utf-8", newline="\n") as f:
        f.write("chrom\tstart\tend\tred_id\n")
        for rid, regs in enumerate(red_splits):
            for c, s, e in regs:
                f.write(f"{c}\t{s}\t{e}\t{rid}\n")


def parse_counter(txt, pattern):
    m = re.search(pattern, txt)
    return int(m.group(1)) if m else 0


def parse_app_id(txt):
    m = re.search(r"(application_\d+_\d+)", txt)
    return m.group(1) if m else ""


def record_metrics(kind, meta, wall_sec, mode, n_maps=None, n_reds=None, sample_id="NA12878"):
    """Parse Hadoop counters & reducer sizes; write timing JSON and A/B summary."""
    log_path = os.path.join(meta, f"mr_{kind}.log")
    parts_path = os.path.join(meta, f"parts_{kind}.txt")

    with open(log_path, "r", encoding="utf-8") as f:
        txt = f.read()

    sizes = []
    with open(parts_path, "r", encoding="utf-8") as f:
        for line in f:
            cols = line.split()
            if len(cols) >= 8 and "part-" in cols[-1]:
                sizes.append(int(cols[4]))

    ms = statistics.mean(sizes) if sizes else 1
    sf = round(max(sizes) / ms, 4) if ms > 0 and sizes else 1.0
    cov = round((statistics.stdev(sizes) if len(sizes) > 1 else 0.0) / ms * 100.0, 2) if ms > 0 else 0.0
    cov_pop = round((statistics.pstdev(sizes) if len(sizes) > 1 else 0.0) / ms * 100.0, 2) if ms > 0 else 0.0

    launched_maps = parse_counter(txt, r"Launched map tasks=(\d+)")
    launched_reduces = parse_counter(txt, r"Launched reduce tasks=(\d+)")
    resolved_n_maps = n_maps if n_maps is not None else (launched_maps if launched_maps > 0 else None)
    resolved_n_reds = n_reds if n_reds is not None else (
        launched_reduces if launched_reduces > 0 else (len(sizes) if sizes else None)
    )

    rec = {
        "mode": mode,
        "n_maps": resolved_n_maps,
        "n_reds": resolved_n_reds,
        "sample_id": sample_id,
        "wall_clock_sec": wall_sec,
        "counters": {
            "app_id": parse_app_id(txt),
            "launched_maps": launched_maps,
            "launched_reduces": launched_reduces,
            "map_time_ms": parse_counter(txt, r"Total time spent by all maps in occupied slots \(ms\)=(\d+)"),
            "reduce_time_ms": parse_counter(txt, r"Total time spent by all reduces in occupied slots \(ms\)=(\d+)"),
            "map_out_records": parse_counter(txt, r"Map output records=(\d+)"),
            "reduce_out_records": parse_counter(txt, r"Reduce output records=(\d+)"),
            "shuffled_bytes": parse_counter(txt, r"Reduce shuffle bytes=(\d+)"),
        },
        "reducer_part_bytes": sizes,
        "reducer_straggler_factor": sf,
        "reducer_cv_pct": cov,
        "reducer_cv_pop_pct": cov_pop,
    }

    timing_name = "stat_timing.json" if kind == "static" else "adap_timing.json"
    with open(os.path.join(meta, timing_name), "w", encoding="utf-8", newline="\n") as f:
        json.dump(rec, f, indent=2)

    label = "STATIC" if kind == "static" else "ADAPTIVE"
    print(
        f"\n[{label} DONE] Wall-Clock={wall_sec}s | "
        f"Maps={rec['counters']['map_time_ms']:,}ms | "
        f"Reduces={rec['counters']['reduce_time_ms']:,}ms | "
        f"CV={cov}% (pop={cov_pop}%) | SF={sf}"
    )

    stat_file = os.path.join(meta, "stat_timing.json")
    adap_file = os.path.join(meta, "adap_timing.json")
    timings_file = os.path.join(meta, "mr_timings.json")
    if os.path.exists(stat_file) and os.path.exists(adap_file):
        with open(stat_file, "r", encoding="utf-8") as f:
            st = json.load(f)
        with open(adap_file, "r", encoding="utf-8") as f:
            ad = json.load(f)

        mismatches = []
        for key in ("mode", "n_maps", "n_reds", "sample_id"):
            st_val = st.get(key)
            ad_val = ad.get(key)
            if st_val is not None and ad_val is not None and st_val != ad_val:
                mismatches.append(f"{key}: static={st_val!r} vs adaptive={ad_val!r}")

        if mismatches:
            if os.path.exists(timings_file):
                os.remove(timings_file)
            sys.stderr.write(
                "WARNING: Refusing to merge mr_timings.json due to mismatched run metadata ("
                + ", ".join(mismatches)
                + ")\n"
            )
            return rec

        ad_wall = ad["wall_clock_sec"]
        st_wall = st["wall_clock_sec"]
        st_sf = st["reducer_straggler_factor"]
        ad_sf = ad["reducer_straggler_factor"]
        speedup = round(st_wall / ad_wall, 4) if ad_wall > 0 else 1.0
        sf_red = round((st_sf - ad_sf) / st_sf * 100.0, 2) if st_sf > 0 else 0.0

        summary = {
            "mode": mode,
            "static_samaddar": st,
            "adaptive_proposed": ad,
            "speedup": speedup,
            "reducer_sf_reduction_pct": sf_red,
        }
        with open(timings_file, "w", encoding="utf-8", newline="\n") as f:
            json.dump(summary, f, indent=2)
        print(f"=== A/B COMPARISON READY === Static={st_wall}s vs Adaptive={ad_wall}s -> Speedup={speedup}x")

    return rec


def main():
    parser = argparse.ArgumentParser(description="Stage 1.5 MapReduce split planner and metrics aggregator.")
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--plan", choices=["static", "adaptive"], help="Generate splits and rmap TSVs.")
    group.add_argument("--metrics", choices=["static", "adaptive"], help="Record MR counters and A/B timing.")

    parser.add_argument("--mode", default="bench", help="Target mode: bench or chromosome name (22, 20, 21, MT).")
    parser.add_argument("--loc", default="", help="Local p1out directory (required for --plan).")
    parser.add_argument("--meta", required=True, help="Local mr_meta directory.")
    parser.add_argument("--bam", default="", help="Full BAM path (required for --plan).")
    parser.add_argument("--sample", default="NA12878", help="Sample ID.")
    parser.add_argument("--nmaps", type=int, default=8, help="Number of mapper splits.")
    parser.add_argument("--nreds", type=int, default=4, help="Number of reducer buckets.")
    parser.add_argument("--wall", type=float, default=0.0, help="Measured wall-clock duration in seconds (--metrics).")
    parser.add_argument(
        "--hlpt-pinned",
        action="store_true",
        default=False,
        help="Weight adaptive reducer buckets by HLPT worker speeds (for pinned YARN clusters).",
    )
    args = parser.parse_args()

    os.makedirs(args.meta, exist_ok=True)

    if args.plan:
        if not args.loc or not args.bam:
            parser.error("--plan requires --loc and --bam")
        os.makedirs(args.loc, exist_ok=True)
        chrom_len = load_chrom_lengths(args.loc, args.bam)
        targets = build_targets(args.mode, chrom_len, args.meta)

        if args.plan == "static":
            map_splits = slice_uniform(targets, args.nmaps)
            red_splits = slice_uniform(targets, args.nreds)
            write_mr_inputs(args.meta, "static", map_splits, red_splits, args.sample, args.bam)
            print(f"  Static Mapper regions/map : {[len(x) for x in map_splits]}")
        else:
            map_splits, red_splits, red_est = plan_adaptive(
                targets,
                args.loc,
                args.meta,
                args.bam,
                args.mode,
                args.nmaps,
                args.nreds,
                hlpt_pinned=args.hlpt_pinned,
            )
            write_mr_inputs(args.meta, "adaptive", map_splits, red_splits, args.sample, args.bam)
            print(
                f"  Contiguous Mapper regions/map : {[len(x) for x in map_splits]} "
                f"(total={sum(len(x) for x in map_splits)} spawns)"
            )
            print(f"  Adaptive Est Reducer Loads    : {red_est}")
    else:
        record_metrics(
            args.metrics,
            args.meta,
            args.wall,
            args.mode,
            n_maps=args.nmaps,
            n_reds=args.nreds,
            sample_id=args.sample,
        )


if __name__ == "__main__":
    main()
