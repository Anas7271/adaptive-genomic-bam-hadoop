#!/usr/bin/env python3
"""
split_utils.py — Stage 1.5 MapReduce Split Planner & Metrics Recorder.

Supports two sub-workflows:
  1. --plan {static,adaptive}:
       Generates targets.{tsv,bed}, splits_{static,adaptive}.tsv, and
       rmap_{static,adaptive}.tsv using either:
         - Static Uniform Coordinate Slicing (Samaddar et al. 2019 Alg 2)
         - Adaptive Contiguous Prefix-Sum Packing over 2% samp.bam bedcov + HLPT speeds
  2. --metrics {static,adaptive}:
       Parses Hadoop streaming counters (mr_{static,adaptive}.log) and reducer
       part byte sizes (parts_{static,adaptive}.txt), writes stat_timing.json or
       adap_timing.json, and auto-merges mr_timings.json when both exist.
"""

import argparse
import json
import os
import re
import statistics
import subprocess
import sys


ENSEMBL_TO_UCSC = {"MT": "chrM"}
UCSC_TO_ENSEMBL = {"chrM": "MT"}


def load_chrom_lengths(loc, bam):
    """Load chromosome lengths from cached idx.txt or `samtools idxstats`."""
    idx_file = os.path.join(loc, "idx.txt")
    if not os.path.exists(idx_file):
        out = subprocess.check_output(["samtools", "idxstats", bam], text=True)
        with open(idx_file, "w", encoding="utf-8", newline="\n") as f:
            f.write(out)

    chrom_len = {}
    with open(idx_file, "r", encoding="utf-8") as f:
        for line in f:
            parts = line.strip().split("\t")
            if len(parts) >= 2 and parts[0] != "*":
                chrom_len[parts[0]] = int(parts[1])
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
        targets = [
            (c1, 2000000, 3500000),
            (c1, 121000000, 124000000),
            (c20, 1000000, 3500000),
            (c22, 16000000, 18500000),
            (cmt, 1, chrom_len.get(cmt, 16569)),
        ]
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
    """Uniform genomic coordinate slicing baseline (Samaddar Alg 2)."""
    if k_parts <= 0:
        raise ValueError("k_parts must be >= 1")
    total_bp = sum(e - s + 1 for _, s, e in regions)
    target_bp = total_bp / k_parts
    buckets = [[] for _ in range(k_parts)]
    rem = list(regions)
    idx = 0
    for b in range(k_parts):
        if b == k_parts - 1:
            while idx < len(rem):
                buckets[b].append(rem[idx])
                idx += 1
            break
        need = target_bp
        while idx < len(rem) and need > 0:
            c, s, e = rem[idx]
            avail = e - s + 1
            if avail <= need:
                buckets[b].append((c, s, e))
                need -= avail
                idx += 1
            else:
                take = min(avail, max(1, int(round(need))))
                buckets[b].append((c, s, s + take - 1))
                if take >= avail:
                    idx += 1
                else:
                    rem[idx] = (c, s + take, e)
                need = 0
    return buckets


def load_worker_speeds(loc, n_reds):
    """Read slave normalized throughput scores from HLPT Stage 1.4 `nodes.tsv`."""
    if n_reds <= 0:
        return []
    nodes_path = os.path.join(loc, "nodes.tsv")
    if not os.path.exists(nodes_path):
        return [1.0] * n_reds

    scores = []
    with open(nodes_path, "r", encoding="utf-8") as f:
        for i, line in enumerate(f):
            if i == 0:
                continue
            parts = line.strip().split("\t")
            if len(parts) >= 5 and "slave" in parts[0]:
                scores.append(float(parts[4]))

    if not scores:
        return [1.0] * n_reds
    mean_score = sum(scores) / len(scores)
    if mean_score <= 0:
        return [1.0] * n_reds
    norm = [s / mean_score for s in scores]
    return [norm[i % len(norm)] for i in range(n_reds)]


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


def plan_adaptive(targets, loc, meta, bam, mode, n_maps, n_reds):
    """Probe 2% samp.bam coverage via bedcov and build contiguous HLPT splits."""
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
    if os.path.exists(samp_bam):
        bedcov_cmd = ["samtools", "bedcov", bed_f, samp_bam]
    else:
        bedcov_cmd = ["samtools", "bedcov", "-Q", "20", bed_f, bam]
    cov_out = subprocess.check_output(bedcov_cmd, text=True)

    wbins = []
    for line in cov_out.strip().splitlines():
        p = line.split("\t")
        wbins.append((p[0], int(p[1]) + 1, int(p[2]), int(float(p[3])) + 500))

    worker_speeds = load_worker_speeds(loc, n_reds)
    adap_maps, _ = contiguous_prefix_pack(wbins, n_maps)
    adap_reds, red_est = contiguous_prefix_pack(wbins, n_reds, worker_speeds)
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
    if os.path.exists(stat_file) and os.path.exists(adap_file):
        with open(stat_file, "r", encoding="utf-8") as f:
            st = json.load(f)
        with open(adap_file, "r", encoding="utf-8") as f:
            ad = json.load(f)

        mismatches = []
        for key in ("mode", "n_maps", "n_reds"):
            st_val = st.get(key)
            ad_val = ad.get(key)
            if st_val is not None and ad_val is not None and st_val != ad_val:
                mismatches.append(f"{key}: static={st_val!r} vs adaptive={ad_val!r}")

        if mismatches:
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
        with open(os.path.join(meta, "mr_timings.json"), "w", encoding="utf-8", newline="\n") as f:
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
                targets, args.loc, args.meta, args.bam, args.mode, args.nmaps, args.nreds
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
