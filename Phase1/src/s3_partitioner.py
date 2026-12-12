#!/usr/bin/env python3
"""
s3_partitioner.py — Stage 1.3: Adaptive Chromosome Greedy LPT Partitioner
Packs chromosomes into N balanced mapper buckets using Longest Processing Time
first (LPT) driven by predicted cost (pred_cost_reads), evaluates realized load
balance on actual mapped_reads, and compares against an honest karyotype /
input-order sequential slicing baseline.
"""

import csv
import json
import os
import statistics
import sys


def karyotype_sort_key(chrom):
    """Canonical karyotype sort key: autosomes 1..22, X, Y, M/MT, then other contigs."""
    c = chrom[3:] if chrom.lower().startswith("chr") else chrom
    cu = c.upper()
    if cu.isdigit():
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


def greedy_lpt_pack(rows, n_mappers):
    """Assign highest predicted-cost chromosomes first to the bucket with minimum
    current predicted load, returning realized actual loads alongside predicted loads."""
    if n_mappers <= 0:
        raise ValueError(f"n_mappers must be a positive integer, got {n_mappers}")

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

    n = len(rows)
    base, rem = divmod(n, n_mappers)
    loads = []
    idx = 0
    for i in range(n_mappers):
        size = base + (1 if i < rem else 0)
        loads.append(sum(r["reads"] for r in rows[idx:idx + size]))
        idx += size
    return loads


def order_rows_for_static_baseline(rows, loc_dir):
    """Determine honest karyotype or original BAM input order for the static baseline."""
    base_path = os.path.join(loc_dir, "base_profile.tsv")
    if os.path.exists(base_path):
        order_map = {}
        with open(base_path, "r", encoding="utf-8") as f:
            for idx, r in enumerate(csv.DictReader(f, delimiter="\t")):
                order_map[r["chrom"]] = idx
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

    rows = []
    with open(cost_path, "r", encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            rows.append({
                "chrom": r["chrom"],
                "reads": int(r["mapped_reads"]),
                "pred_reads": int(r["pred_cost_reads"]),
                "group": r["group"],
            })

    if not rows:
        sys.stderr.write(
            f"WARNING: '{cost_path}' contains no chromosomes; writing empty partition plan.\n"
        )

    buckets, b_load, pred_loads, _ = greedy_lpt_pack(rows, n_mappers)
    total_reads = sum(b_load)

    with open(part_path, "w", encoding="utf-8", newline="\n") as f:
        f.write("mapper_id\tchromosomes\ttotal_reads\tload_pct\tgroup_label\n")
        for i, (chroms_b, load) in enumerate(zip(buckets, b_load)):
            pct = round(load / total_reads * 100.0, 2) if total_reads > 0 else 0.0
            grp = classify_bucket_group(pct, n_mappers, total_reads)
            f.write(f"mapper_{i+1}\t{','.join(chroms_b)}\t{load}\t{pct}\t{grp}\n")

    mean_l, std_l, sf, imbalance = _compute_load_metrics(b_load)

    baseline_rows, baseline_order = order_rows_for_static_baseline(rows, loc_dir)
    static_loads = static_sequential_loads(baseline_rows, n_mappers)
    static_mean, static_std, static_sf, static_imb = _compute_load_metrics(static_loads)

    worst_case_rows = sorted(rows, key=lambda r: r["reads"], reverse=True)
    worst_loads = static_sequential_loads(worst_case_rows, n_mappers)
    _, _, worst_sf, worst_imb = _compute_load_metrics(worst_loads)

    sf_red = round((static_sf - sf) / static_sf * 100.0, 2) if static_sf > 0 else 0.0
    imb_red = round((static_imb - imbalance) / static_imb * 100.0, 2) if static_imb > 0 else 0.0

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
        "static_baseline": {
            "order": baseline_order,
            "loads": static_loads,
            "mean_load": round(static_mean, 0),
            "std_load": round(static_std, 0),
            "straggler_factor": static_sf,
            "imbalance_pct": static_imb,
            "worst_case_sorted_sf": worst_sf,
            "worst_case_sorted_imbalance_pct": worst_imb,
        },
        "improvement": {
            "sf_reduction_pct": sf_red,
            "imbalance_reduction_pct": imb_red,
        },
    }
    with open(bal_path, "w", encoding="utf-8", newline="\n") as f:
        json.dump(info, f, indent=2)

    print("\n--- Partition Plan ---")
    print(f"{'Mapper':<12} {'Chromosomes':<30} {'Reads':>12} {'Load%':>8}")
    print("-" * 70)
    for i, (chroms_b, load) in enumerate(zip(buckets, b_load)):
        pct = (load / total_reads * 100.0) if total_reads > 0 else 0.0
        print(f"mapper_{i+1:<5} {','.join(chroms_b):<30} {load:>12,} {pct:>7.1f}%")

    print(f"\n--- Balance Comparison (Baseline: {baseline_order}) ---")
    print(f"{'Metric':<30} {'Static':>12} {'Adaptive':>12} {'Improvement':>12}")
    print("-" * 70)
    print(f"{'Straggler Factor':<30} {static_sf:>12.4f} {sf:>12.4f} {sf_red:>10.1f}%")
    print(f"{'Imbalance %':<30} {static_imb:>11.1f}% {imbalance:>11.1f}% {imb_red:>10.1f}%")
    print(f"{'Worst-Case Sorted SF (ref)':<30} {worst_sf:>12.4f}")

    return info


def main():
    loc_dir = os.path.expanduser(sys.argv[1] if len(sys.argv) > 1 else "~/genomic_data/p1out")
    n_mappers = int(sys.argv[2]) if len(sys.argv) > 2 else 6
    run_partitioner(loc_dir, n_mappers)


if __name__ == "__main__":
    main()
