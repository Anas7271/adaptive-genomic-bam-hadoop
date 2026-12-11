#!/usr/bin/env python3
"""
s3_partitioner.py — Stage 1.3: Adaptive Chromosome Greedy LPT Partitioner
Packs chromosomes into N balanced mapper buckets using Longest Processing Time
first (LPT) and compares imbalance against naive static sequential slicing.
"""

import csv
import json
import os
import statistics
import sys


def greedy_lpt_pack(rows, n_mappers):
    """Assign heaviest chromosomes first to the bucket with minimum current load."""
    ordered = sorted(rows, key=lambda x: x["reads"], reverse=True)
    buckets = [[] for _ in range(n_mappers)]
    loads = [0] * n_mappers
    for r in ordered:
        idx = loads.index(min(loads))
        buckets[idx].append(r["chrom"])
        loads[idx] += r["reads"]
    return buckets, loads, ordered


def static_sequential_loads(ordered_rows, n_mappers):
    """Simulate uniform sequential slicing (baseline skew) over the chromosome list."""
    chunk_size = max(1, len(ordered_rows) // n_mappers)
    loads = []
    for i in range(n_mappers):
        start = i * chunk_size
        end = start + chunk_size if i < n_mappers - 1 else len(ordered_rows)
        loads.append(sum(r["reads"] for r in ordered_rows[start:end]))
    return loads


def run_partitioner(loc_dir, n_mappers=6):
    cost_path = os.path.join(loc_dir, "cost_pred.tsv")
    part_path = os.path.join(loc_dir, "partition.tsv")
    bal_path = os.path.join(loc_dir, "balance.json")

    rows = []
    with open(cost_path) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            rows.append({
                "chrom": r["chrom"],
                "reads": int(r["mapped_reads"]),
                "pred_reads": int(r["pred_cost_reads"]),
                "group": r["group"],
            })

    buckets, b_load, ordered = greedy_lpt_pack(rows, n_mappers)
    total_reads = sum(b_load)

    with open(part_path, "w") as f:
        f.write("mapper_id\tchromosomes\ttotal_reads\tload_pct\tgroup_label\n")
        for i, (chroms_b, load) in enumerate(zip(buckets, b_load)):
            pct = round(load / total_reads * 100, 2)
            grp = "Heavy" if pct > 20 else ("Medium" if pct > 10 else "Light")
            f.write(f"mapper_{i+1}\t{','.join(chroms_b)}\t{load}\t{pct}\t{grp}\n")

    mean_l = statistics.mean(b_load)
    std_l = statistics.stdev(b_load) if len(b_load) > 1 else 0
    sf = round(max(b_load) / mean_l, 4)
    imbalance = round((max(b_load) - min(b_load)) / mean_l * 100, 2)

    static_loads = static_sequential_loads(ordered, n_mappers)
    static_mean = statistics.mean(static_loads)
    static_sf = round(max(static_loads) / static_mean, 4)
    static_imb = round((max(static_loads) - min(static_loads)) / static_mean * 100, 2)

    info = {
        "n_mappers": n_mappers,
        "total_reads": total_reads,
        "adaptive": {
            "loads": b_load,
            "mean_load": round(mean_l, 0),
            "std_load": round(std_l, 0),
            "straggler_factor": sf,
            "imbalance_pct": imbalance,
        },
        "static_baseline": {
            "loads": static_loads,
            "mean_load": round(static_mean, 0),
            "std_load": round(statistics.stdev(static_loads) if len(static_loads) > 1 else 0, 0),
            "straggler_factor": static_sf,
            "imbalance_pct": static_imb,
        },
        "improvement": {
            "sf_reduction_pct": round((static_sf - sf) / static_sf * 100, 2),
            "imbalance_reduction_pct": round((static_imb - imbalance) / static_imb * 100, 2) if static_imb > 0 else 0,
        },
    }
    with open(bal_path, "w") as f:
        json.dump(info, f, indent=2)

    print("\n--- Partition Plan ---")
    print(f"{'Mapper':<12} {'Chromosomes':<30} {'Reads':>12} {'Load%':>8}")
    print("-" * 70)
    for i, (chroms_b, load) in enumerate(zip(buckets, b_load)):
        print(f"mapper_{i+1:<5} {','.join(chroms_b):<30} {load:>12,} {load/total_reads*100:>7.1f}%")

    print("\n--- Balance Comparison ---")
    print(f"{'Metric':<30} {'Static':>12} {'Adaptive':>12} {'Improvement':>12}")
    print("-" * 70)
    print(f"{'Straggler Factor':<30} {static_sf:>12.4f} {sf:>12.4f} {info['improvement']['sf_reduction_pct']:>10.1f}%")
    print(f"{'Imbalance %':<30} {static_imb:>11.1f}% {imbalance:>11.1f}% {info['improvement']['imbalance_reduction_pct']:>10.1f}%")


def main():
    loc_dir = os.path.expanduser(sys.argv[1] if len(sys.argv) > 1 else "~/genomic_data/p1out")
    n_mappers = int(sys.argv[2]) if len(sys.argv) > 2 else 6
    run_partitioner(loc_dir, n_mappers)


if __name__ == "__main__":
    main()
