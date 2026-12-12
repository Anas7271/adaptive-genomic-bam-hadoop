#!/usr/bin/env python3
"""
s4_hlpt_scheduler.py — Stage 1.4: Heterogeneity-Aware HLPT Node Scheduler
Maps balanced partitions from Stage 1.3 onto cluster nodes using node speed scores
(cores * RAM_GiB) to minimize earliest completion time (makespan).
"""

import csv
import json
import math
import os
import statistics
import sys


REQUIRED_PART_COLS = {"mapper_id", "chromosomes", "total_reads", "load_pct"}
REQUIRED_NODE_COLS = {"node", "cores", "ram_mb", "speed_score"}


def hlpt_schedule(parts, nodes):
    """Assign heaviest partition iteratively to the node achieving earliest finish time."""
    if not nodes:
        raise ValueError("Cannot schedule partitions onto an empty node list")
    for n in nodes:
        score = n.get("score", 0.0)
        if not isinstance(score, (int, float)) or not math.isfinite(score) or score <= 0:
            raise ValueError(
                f"Node '{n.get('name', '?')}' has invalid non-positive speed_score: {score}"
            )
    for p in parts:
        if p["reads"] < 0:
            raise ValueError(
                f"Partition '{p.get('mapper', '?')}' has negative total_reads: {p['reads']}"
            )

    n_nodes = len(nodes)
    node_load = [0.0] * n_nodes
    node_tasks = [[] for _ in range(n_nodes)]

    if not parts:
        return node_load, node_tasks

    ordered_parts = sorted(parts, key=lambda x: x["reads"], reverse=True)
    for p in ordered_parts:
        best_m = min(
            range(n_nodes),
            key=lambda m: (
                node_load[m] + p["reads"] / (nodes[m]["score"] * 1000.0),
                -nodes[m]["score"],
            ),
        )
        node_load[best_m] += p["reads"] / (nodes[best_m]["score"] * 1000.0)
        node_tasks[best_m].append(p)

    return node_load, node_tasks


def _validate_columns(fieldnames, required, filename):
    present = set(fieldnames or [])
    missing = required - present
    if missing:
        raise ValueError(f"{filename} missing required columns: {sorted(missing)}")


def run_scheduler(loc_dir):
    part_f = os.path.join(loc_dir, "partition.tsv")
    node_f = os.path.join(loc_dir, "nodes.tsv")
    bal_f = os.path.join(loc_dir, "balance.json")
    sched_f = os.path.join(loc_dir, "schedule.tsv")
    result_f = os.path.join(loc_dir, "results.json")

    with open(part_f, "r", encoding="utf-8") as f:
        reader = csv.DictReader(f, delimiter="\t")
        _validate_columns(reader.fieldnames, REQUIRED_PART_COLS, "partition.tsv")
        parts = [
            {
                "mapper": r["mapper_id"],
                "chroms": r["chromosomes"],
                "reads": int(r["total_reads"]),
                "pct": float(r["load_pct"]),
            }
            for r in reader
        ]
    parts.sort(key=lambda x: x["reads"], reverse=True)

    with open(node_f, "r", encoding="utf-8") as f:
        reader = csv.DictReader(f, delimiter="\t")
        _validate_columns(reader.fieldnames, REQUIRED_NODE_COLS, "nodes.tsv")
        nodes = [
            {
                "name": r["node"],
                "cores": int(r["cores"]),
                "ram": int(r["ram_mb"]),
                "score": float(r["speed_score"]),
            }
            for r in reader
        ]

    if not nodes:
        raise ValueError("nodes.tsv contains no cluster nodes")
    nodes.sort(key=lambda x: x["score"], reverse=True)

    node_load, node_tasks = hlpt_schedule(parts, nodes)

    n_nodes = len(nodes)
    static_load = [0.0] * n_nodes
    for i, p in enumerate(parts):
        m = i % n_nodes
        static_load[m] += p["reads"] / (nodes[m]["score"] * 1000.0)

    with open(sched_f, "w", encoding="utf-8", newline="\n") as f:
        f.write("node\tspeed_score\tpartitions\ttotal_reads\test_time\n")
        for m in range(n_nodes):
            total_reads = sum(t["reads"] for t in node_tasks[m])
            mappers = ",".join(t["mapper"] for t in node_tasks[m])
            f.write(f"{nodes[m]['name']}\t{nodes[m]['score']}\t{mappers}\t{total_reads}\t{node_load[m]:.2f}\n")

    hlpt_mk = max(node_load) if node_load else 0.0
    stat_mk = max(static_load) if static_load else 0.0
    hlpt_mean = statistics.mean(node_load) if node_load else 0.0
    stat_mean = statistics.mean(static_load) if static_load else 0.0
    hlpt_sf = round(hlpt_mk / hlpt_mean, 4) if hlpt_mean > 0 else 1.0
    stat_sf = round(stat_mk / stat_mean, 4) if stat_mean > 0 else 1.0
    speedup = round(stat_mk / hlpt_mk, 4) if hlpt_mk > 0 else 1.0

    bal = {}
    if os.path.exists(bal_f):
        with open(bal_f, "r", encoding="utf-8") as f:
            bal = json.load(f)

    partitioning_summary = {}
    if bal:
        partitioning_summary = {
            "adaptive_sf": bal.get("adaptive", {}).get("straggler_factor"),
            "static_sf": bal.get("static_baseline", {}).get("straggler_factor"),
            "imbalance_reduction": f"{bal.get('improvement', {}).get('imbalance_reduction_pct', 0)}%",
        }

    results = {
        "phase1_summary": "Adaptive Partitioning + HLPT Scheduling",
        "nodes": [
            {
                "name": nodes[m]["name"],
                "speed_score": nodes[m]["score"],
                "assigned_partitions": [t["mapper"] for t in node_tasks[m]],
                "total_reads": sum(t["reads"] for t in node_tasks[m]),
                "est_time_units": round(node_load[m], 2),
            }
            for m in range(n_nodes)
        ],
        "hlpt_scheduling": {
            "makespan": round(hlpt_mk, 2),
            "straggler_factor": hlpt_sf,
            "node_times": [round(t, 2) for t in node_load],
        },
        "static_scheduling": {
            "makespan": round(stat_mk, 2),
            "straggler_factor": stat_sf,
            "node_times": [round(t, 2) for t in static_load],
        },
        "comparison": {
            "speedup": speedup,
            "makespan_reduction_pct": round((stat_mk - hlpt_mk) / stat_mk * 100.0, 2) if stat_mk > 0 else 0.0,
        },
        "partitioning_from_p13": partitioning_summary,
    }
    with open(result_f, "w", encoding="utf-8", newline="\n") as f:
        json.dump(results, f, indent=2)

    print("\n" + "=" * 70)
    print("   PHASE 1 — STAGE 1.4 HLPT RESULTS SUMMARY")
    print("=" * 70)
    print(f"{'Node':<20} {'Speed':>8} {'Partitions':<30} {'Reads':>12} {'Est.Time':>10}")
    print("-" * 85)
    for m in range(n_nodes):
        tot = sum(t["reads"] for t in node_tasks[m])
        maps = ",".join(t["mapper"] for t in node_tasks[m])
        print(f"{nodes[m]['name']:<20} {nodes[m]['score']:>8.2f} {maps:<30} {tot:>12,} {node_load[m]:>10.2f}")
    print(f"\nHLPT Speedup vs Round-Robin on Stage 1.3 buckets: {speedup:.4f}x")

    return results


def main():
    loc_dir = os.path.expanduser(sys.argv[1] if len(sys.argv) > 1 else "~/genomic_data/p1out")
    run_scheduler(loc_dir)


if __name__ == "__main__":
    main()
