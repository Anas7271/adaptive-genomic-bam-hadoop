#!/usr/bin/env python3
"""
s3_partitioner.py — Stage 1.3: Adaptive Chromosome Greedy LPT Partitioner
Packs chromosomes into N balanced mapper buckets using Longest Processing Time
first (LPT) driven by predicted cost (pred_cost_reads), evaluates realized load
balance on actual mapped_reads, and compares against both equal-chromosome-count
and uniform genomic-span (bp) sequential slicing baselines.
"""

import csv
import json
import os
import statistics
import sys


REQUIRED_COST_COLS = {"chrom", "mapped_reads", "pred_cost_reads"}


def karyotype_sort_key(chrom):
    """Canonical karyotype sort key: autosomes 1..22, X, Y, M/MT, then other contigs."""
    c = chrom[3:] if chrom.lower().startswith("chr") else chrom
    cu = c.upper()
    if cu.isascii() and cu.isdigit():
        return (0, int(cu), chrom)
    if cu == "X":
        return (1, 0, chrom)
    if cu == "Y":
        return (1, 1, chrom)
    if cu in ("M", "MT"):
        return (2, 0, chrom)
    return (3, 0, chrom)


def is_standard_karyotype_chrom(chrom):
    return karyotype_sort_key(chrom)[0] < 3


def _validate_columns(fieldnames, required, filename):
    present = set(fieldnames or [])
    missing = required - present
    if missing:
        raise ValueError(f"{filename} missing required columns: {sorted(missing)}")


def greedy_lpt_pack(rows, n_mappers):
    """Assign highest predicted-cost chromosomes first to the bucket with minimum
    current predicted load, returning realized actual loads alongside predicted loads."""
    if n_mappers <= 0:
        raise ValueError(f"n_mappers must be a positive integer, got {n_mappers}")
    for r in rows:
        if r["reads"] < 0 or r["pred_reads"] < 0:
            raise ValueError(
                f"Chromosome '{r.get('chrom', '?')}' has negative read counts: "
                f"reads={r['reads']}, pred_reads={r['pred_reads']}"
            )

    ordered = sorted(rows, key=lambda x: x["pred_reads"], reverse=True)
    buckets = [[] for _ in range(n_mappers)]
    pred_loads = [0] * n_mappers
    actual_loads = [0] * n_mappers
    for r in ordered:
        idx = pred_loads.index(min(pred_loads))
        buckets[idx].append(r["chrom"])
        pred_loads[idx] += r["pred_reads"]
        actual_loads[idx] += r["reads"]
    return buckets, actual_loads, pred_loads, ordered


def static_sequential_loads(rows, n_mappers):
    """Simulate uniform sequential chromosome-count slicing in the exact given order."""
    if n_mappers <= 0:
        raise ValueError(f"n_mappers must be a positive integer, got {n_mappers}")
    for r in rows:
        if r["reads"] < 0:
            raise ValueError(f"Chromosome '{r.get('chrom', '?')}' has negative reads: {r['reads']}")

    n = len(rows)
    base, rem = divmod(n, n_mappers)
    loads = []
    idx = 0
    for i in range(n_mappers):
        size = base + (1 if i < rem else 0)
        loads.append(sum(r["reads"] for r in rows[idx:idx + size]))
        idx += size
    return loads


def static_uniform_bp_loads(rows, n_mappers):
    """Simulate static contiguous genomic-span (bp) partitioning in the given order."""
    if n_mappers <= 0:
        raise ValueError(f"n_mappers must be a positive integer, got {n_mappers}")
    for r in rows:
        if r["reads"] < 0:
            raise ValueError(f"Chromosome '{r.get('chrom', '?')}' has negative reads: {r['reads']}")
        if r.get("length_bp", 0) < 0:
            raise ValueError(
                f"Chromosome '{r.get('chrom', '?')}' has negative length_bp: {r.get('length_bp')}"
            )
    if not rows:
        return [0] * n_mappers

    total_bp = sum(r.get("length_bp", 0) for r in rows)
    if total_bp <= 0:
        return static_sequential_loads(rows, n_mappers)

    loads = [0] * n_mappers
    idx = 0
    n = len(rows)
    for b in range(n_mappers):
        if idx >= n:
            break
        if b == n_mappers - 1:
            loads[b] = sum(r["reads"] for r in rows[idx:])
            break
        rem_bp = sum(r["length_bp"] for r in rows[idx:])
        rem_slots = n_mappers - b
        target_bp = rem_bp / rem_slots
        rem_buckets = n_mappers - 1 - b
        cur_bp = 0
        cur_reads = 0
        max_idx = n - rem_buckets if (n - idx) > rem_buckets else idx + 1
        while idx < max_idx:
            w = rows[idx]["length_bp"]
            if cur_bp == 0 or abs(cur_bp + w - target_bp) <= abs(cur_bp - target_bp):
                cur_bp += w
                cur_reads += rows[idx]["reads"]
                idx += 1
            else:
                break
        loads[b] = cur_reads
    return loads


def _load_base_profile_metadata(loc_dir):
    """Load chromosome order and optional length_bp from base_profile.tsv when present."""
    base_path = os.path.join(loc_dir, "base_profile.tsv")
    order_map = {}
    length_map = {}
    if not os.path.exists(base_path):
        return order_map, length_map

    with open(base_path, "r", encoding="utf-8") as f:
        reader = csv.DictReader(f, delimiter="\t")
        _validate_columns(reader.fieldnames, {"chrom"}, "base_profile.tsv")
        fieldnames = set(reader.fieldnames or [])
        has_len = "length_bp" in fieldnames
        has_mapped = "mapped_reads" in fieldnames
        for idx, r in enumerate(reader):
            chrom = r["chrom"]
            order_map[chrom] = idx
            if has_len and r["length_bp"] != "":
                lbp = int(r["length_bp"])
                if lbp < 0:
                    raise ValueError(
                        f"base_profile.tsv contains negative length_bp for '{chrom}': {lbp}"
                    )
                length_map[chrom] = lbp
            if has_mapped and r["mapped_reads"] != "":
                mr = int(r["mapped_reads"])
                if mr < 0:
                    raise ValueError(
                        f"base_profile.tsv contains negative mapped_reads for '{chrom}': {mr}"
                    )
    return order_map, length_map


def order_rows_for_static_baseline(rows, loc_dir, order_map=None):
    """Determine honest karyotype or original BAM input order for the static baseline."""
    if order_map is None:
        order_map, _ = _load_base_profile_metadata(loc_dir)
    if order_map:
        fallback_base = len(order_map)
        ordered = sorted(
            rows,
            key=lambda r: (
                0 if r["chrom"] in order_map else 1,
                order_map.get(r["chrom"], fallback_base),
                karyotype_sort_key(r["chrom"]),
            ),
        )
        return ordered, "input_profile_order"

    if any(is_standard_karyotype_chrom(r["chrom"]) for r in rows):
        return sorted(rows, key=lambda r: karyotype_sort_key(r["chrom"])), "karyotype_order"

    return list(rows), "input_order"


def classify_bucket_group(load_pct, n_mappers, total_reads):
    """Scale-aware bucket group label relative to ideal share (100 / n_mappers)."""
    if total_reads <= 0 or n_mappers <= 0:
        return "Light"
    ideal_pct = 100.0 / n_mappers
    if load_pct > ideal_pct * 1.15:
        return "Heavy"
    if load_pct >= ideal_pct * 0.85:
        return "Medium"
    return "Light"


def _compute_load_metrics(loads):
    mean_l = statistics.mean(loads) if loads else 0.0
    std_l = statistics.stdev(loads) if len(loads) > 1 else 0.0
    if mean_l > 0:
        sf = round(max(loads) / mean_l, 4)
        imb = round((max(loads) - min(loads)) / mean_l * 100.0, 2)
    else:
        sf = 1.0
        imb = 0.0
    return mean_l, std_l, sf, imb


def run_partitioner(loc_dir, n_mappers=6):
    if n_mappers <= 0:
        raise ValueError(f"n_mappers must be a positive integer, got {n_mappers}")

    cost_path = os.path.join(loc_dir, "cost_pred.tsv")
    part_path = os.path.join(loc_dir, "partition.tsv")
    bal_path = os.path.join(loc_dir, "balance.json")

    order_map, base_lengths = _load_base_profile_metadata(loc_dir)

    rows = []
    with open(cost_path, "r", encoding="utf-8") as f:
        reader = csv.DictReader(f, delimiter="\t")
        _validate_columns(reader.fieldnames, REQUIRED_COST_COLS, "cost_pred.tsv")
        fieldnames = set(reader.fieldnames or [])
        has_cost_len = "length_bp" in fieldnames
        for r in reader:
            reads = int(r["mapped_reads"])
            pred_reads = int(r["pred_cost_reads"])
            if reads < 0 or pred_reads < 0:
                raise ValueError(
                    f"cost_pred.tsv contains negative counts for '{r['chrom']}': "
                    f"mapped_reads={reads}, pred_cost_reads={pred_reads}"
                )
            entry = {
                "chrom": r["chrom"],
                "reads": reads,
                "pred_reads": pred_reads,
                "group": r.get("group", ""),
            }
            if has_cost_len and r["length_bp"] != "":
                lbp = int(r["length_bp"])
                if lbp < 0:
                    raise ValueError(
                        f"cost_pred.tsv contains negative length_bp for '{r['chrom']}': {lbp}"
                    )
                entry["length_bp"] = lbp
            elif r["chrom"] in base_lengths:
                entry["length_bp"] = base_lengths[r["chrom"]]
            rows.append(entry)

    if not rows:
        sys.stderr.write(
            f"WARNING: '{cost_path}' contains no chromosomes; writing empty partition plan.\n"
        )

    buckets, b_load, pred_loads, _ = greedy_lpt_pack(rows, n_mappers)
    total_reads = sum(b_load)

    with open(part_path, "w", encoding="utf-8", newline="\n") as f:
        f.write("mapper_id\tchromosomes\tpred_cost_reads\ttotal_reads\tload_pct\tgroup_label\n")
        for i, (chroms_b, pred_load, load) in enumerate(zip(buckets, pred_loads, b_load)):
            exact_pct = (load / total_reads * 100.0) if total_reads > 0 else 0.0
            pct = round(exact_pct, 2)
            grp = classify_bucket_group(exact_pct, n_mappers, total_reads)
            f.write(f"mapper_{i+1}\t{','.join(chroms_b)}\t{pred_load}\t{load}\t{pct}\t{grp}\n")

    mean_l, std_l, sf, imbalance = _compute_load_metrics(b_load)

    baseline_rows, baseline_order = order_rows_for_static_baseline(rows, loc_dir, order_map=order_map)
    static_loads = static_sequential_loads(baseline_rows, n_mappers)
    static_mean, static_std, static_sf, static_imb = _compute_load_metrics(static_loads)

    has_all_lengths = bool(baseline_rows) and all("length_bp" in r for r in baseline_rows)
    if has_all_lengths:
        uniform_bp_loads = static_uniform_bp_loads(baseline_rows, n_mappers)
        _, _, uniform_bp_sf, uniform_bp_imb = _compute_load_metrics(uniform_bp_loads)
    else:
        uniform_bp_loads = None
        uniform_bp_sf = None
        uniform_bp_imb = None

    worst_case_rows = sorted(rows, key=lambda r: r["reads"], reverse=True)
    worst_loads = static_sequential_loads(worst_case_rows, n_mappers)
    _, _, worst_sf, worst_imb = _compute_load_metrics(worst_loads)

    sf_red = round((static_sf - sf) / static_sf * 100.0, 2) if static_sf > 0 else 0.0
    excess_sf_red = (
        round((static_sf - sf) / (static_sf - 1.0) * 100.0, 2) if static_sf > 1.0 else 0.0
    )
    if static_imb > 0:
        imb_red = round((static_imb - imbalance) / static_imb * 100.0, 2)
    elif imbalance > 0:
        imb_red = -round(imbalance, 2)
    else:
        imb_red = 0.0

    static_baseline_block = {
        "order": baseline_order,
        "loads": static_loads,
        "mean_load": round(static_mean, 0),
        "std_load": round(static_std, 0),
        "straggler_factor": static_sf,
        "imbalance_pct": static_imb,
        "worst_case_sorted_sf": worst_sf,
        "worst_case_sorted_imbalance_pct": worst_imb,
        "static_uniform_bp_loads": uniform_bp_loads,
        "static_uniform_bp_sf": uniform_bp_sf,
        "static_uniform_bp_imbalance_pct": uniform_bp_imb,
    }

    info = {
        "n_mappers": n_mappers,
        "total_reads": total_reads,
        "packing_cost_source": "pred_cost_reads",
        "evaluation_metric_source": "mapped_reads",
        "adaptive": {
            "loads": b_load,
            "predicted_loads": pred_loads,
            "mean_load": round(mean_l, 0),
            "std_load": round(std_l, 0),
            "straggler_factor": sf,
            "imbalance_pct": imbalance,
        },
        "static_baseline": static_baseline_block,
        "improvement": {
            "sf_reduction_pct": sf_red,
            "excess_sf_reduction_pct": excess_sf_red,
            "imbalance_reduction_pct": imb_red,
        },
    }
    with open(bal_path, "w", encoding="utf-8", newline="\n") as f:
        json.dump(info, f, indent=2)

    print("\n--- Partition Plan ---")
    print(f"{'Mapper':<12} {'Chromosomes':<30} {'PredReads':>12} {'ActualReads':>12} {'Load%':>8}")
    print("-" * 80)
    for i, (chroms_b, pred_load, load) in enumerate(zip(buckets, pred_loads, b_load)):
        pct = (load / total_reads * 100.0) if total_reads > 0 else 0.0
        print(f"mapper_{i+1:<5} {','.join(chroms_b):<30} {pred_load:>12,} {load:>12,} {pct:>7.1f}%")

    print(f"\n--- Balance Comparison (Baseline: {baseline_order}) ---")
    print(f"{'Metric':<30} {'Static':>12} {'Adaptive':>12} {'Improvement':>12}")
    print("-" * 70)
    print(f"{'Straggler Factor':<30} {static_sf:>12.4f} {sf:>12.4f} {sf_red:>10.1f}%")
    print(f"{'Excess SF Reduction %':<30} {'':>12} {'':>12} {excess_sf_red:>10.1f}%")
    print(f"{'Imbalance %':<30} {static_imb:>11.1f}% {imbalance:>11.1f}% {imb_red:>10.1f}%")
    if uniform_bp_sf is not None:
        print(f"{'Uniform-BP Static SF (ref)':<30} {uniform_bp_sf:>12.4f} (imb={uniform_bp_imb:.1f}%)")
    print(f"{'Worst-Case Sorted SF (ref)':<30} {worst_sf:>12.4f}")

    return info


def main():
    loc_dir = os.path.expanduser(sys.argv[1] if len(sys.argv) > 1 else "~/genomic_data/p1out")
    n_mappers = int(sys.argv[2]) if len(sys.argv) > 2 else 6
    run_partitioner(loc_dir, n_mappers)


if __name__ == "__main__":
    main()
