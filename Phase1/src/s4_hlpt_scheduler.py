#!/usr/bin/env python3
"""
s4_hlpt_scheduler.py — Stage 1.4: Heterogeneity-Aware HLPT Node Scheduler
Maps balanced partitions from Stage 1.3 onto cluster nodes using a physically
linear effective-throughput score (or benchmarked `reads_per_sec`) and
predicted partition cost (`pred_cost_reads`) to minimize earliest completion
time (makespan), while evaluating realized makespan on `total_reads`.
"""

import argparse
import csv
import json
import math
import os
import statistics


REQUIRED_PART_COLS = {"total_reads", "load_pct"}
REQUIRED_NODE_BASE_COLS = {"node", "cores", "ram_mb"}


def compute_speed_score(cores, ram_mb):
    """Compute physically linear effective-throughput score from CPU cores and RAM (MiB).

    Formula:
        effective_speed = cores * (0.7 + 0.3 * min(ram_gib / max(cores, 1.0), 4.0) / 4.0)
    Preserves identical scores on homogeneous nodes while scaling linearly with
    CPU cores (never quadratically) on heterogeneous VMs.
    """
    if not isinstance(cores, (int, float)) or isinstance(cores, bool) or not math.isfinite(cores) or cores <= 0:
        raise ValueError(f"cores must be positive and finite, got {cores}")
    if not isinstance(ram_mb, (int, float)) or isinstance(ram_mb, bool) or not math.isfinite(ram_mb) or ram_mb <= 0:
        raise ValueError(f"ram_mb must be positive and finite, got {ram_mb}")
    ram_gib = ram_mb / 1024.0
    return round(cores * (0.7 + 0.3 * min(ram_gib / max(cores, 1.0), 4.0) / 4.0), 4)


def hlpt_schedule(parts, nodes):
    """Assign highest predicted-cost partition iteratively to the node achieving
    earliest predicted finish time, returning realized completion times and tasks."""
    if not nodes:
        raise ValueError("Cannot schedule partitions onto an empty node list")
    for n in nodes:
        score = n.get("score", 0.0)
        if not isinstance(score, (int, float)) or isinstance(score, bool) or not math.isfinite(score) or score <= 0:
            raise ValueError(
                f"Node '{n.get('name', '?')}' has invalid non-positive speed_score: {score}"
            )
    for p in parts:
        if p["reads"] < 0:
            raise ValueError(
                f"Partition '{p.get('mapper', '?')}' has negative total_reads: {p['reads']}"
            )
        pred_r = p.get("pred_reads", p["reads"])
        if pred_r < 0:
            raise ValueError(
                f"Partition '{p.get('mapper', '?')}' has negative pred_cost_reads: {pred_r}"
            )

    n_nodes = len(nodes)
    pred_load = [0.0] * n_nodes
    realized_load = [0.0] * n_nodes
    node_tasks = [[] for _ in range(n_nodes)]

    if not parts:
        return realized_load, node_tasks

    ordered_parts = sorted(parts, key=lambda x: x.get("pred_reads", x["reads"]), reverse=True)
    for p in ordered_parts:
        p_pred = p.get("pred_reads", p["reads"])
        best_m = min(
            range(n_nodes),
            key=lambda m: (
                pred_load[m] + p_pred / (nodes[m]["score"] * 1000.0),
                -nodes[m]["score"],
            ),
        )
        pred_load[best_m] += p_pred / (nodes[best_m]["score"] * 1000.0)
        realized_load[best_m] += p["reads"] / (nodes[best_m]["score"] * 1000.0)
        node_tasks[best_m].append(p)

    return realized_load, node_tasks


def _validate_columns(fieldnames, required, filename):
    present = set(fieldnames or [])
    missing = required - present
    if missing:
        raise ValueError(f"{filename} missing required columns: {sorted(missing)}")


def _resolve_node_speed(row, fieldnames, recompute_speed=False):
    cores = int(row["cores"])
    ram_mb = int(row["ram_mb"])

    if "reads_per_sec" in fieldnames:
        raw_rps = (row.get("reads_per_sec") or "").strip()
        if raw_rps != "":
            rps = float(raw_rps)
            if math.isfinite(rps) and rps > 0:
                return rps, "reads_per_sec"
            raise ValueError(
                f"Node '{row.get('node', '?')}' has invalid non-positive reads_per_sec: {raw_rps}"
            )

    if not recompute_speed and "speed_score" in fieldnames:
        raw_score = (row.get("speed_score") or "").strip()
        if raw_score != "":
            score = float(raw_score)
            if not math.isfinite(score) or score <= 0:
                raise ValueError(
                    f"Node '{row.get('node', '?')}' has invalid non-positive speed_score: {score}"
                )
            return score, "speed_score"

    return compute_speed_score(cores, ram_mb), "linear_effective_speed"


def _compute_sched_metrics(times):
    mk = max(times) if times else 0.0
    mean_t = statistics.mean(times) if times else 0.0
    sf = round(mk / mean_t, 4) if mean_t > 0 else 1.0
    return mk, sf


def run_scheduler(loc_dir, recompute_speed=False):
    part_f = os.path.join(loc_dir, "partition.tsv")
    node_f = os.path.join(loc_dir, "nodes.tsv")
    bal_f = os.path.join(loc_dir, "balance.json")
    sched_f = os.path.join(loc_dir, "schedule.tsv")
    result_f = os.path.join(loc_dir, "results.json")

    with open(part_f, "r", encoding="utf-8") as f:
        reader = csv.DictReader(f, delimiter="\t")
        part_fields = set(reader.fieldnames or [])
        _validate_columns(part_fields, REQUIRED_PART_COLS, "partition.tsv")
        mapper_col = "mapper_id" if "mapper_id" in part_fields else ("mapper" if "mapper" in part_fields else None)
        chroms_col = "chromosomes" if "chromosomes" in part_fields else ("chroms" if "chroms" in part_fields else None)
        if mapper_col is None or chroms_col is None:
            missing_part = []
            if mapper_col is None:
                missing_part.append("mapper_id")
            if chroms_col is None:
                missing_part.append("chromosomes")
            raise ValueError(f"partition.tsv missing required columns: {sorted(missing_part)}")

        has_pred_cost = "pred_cost_reads" in part_fields
        scheduling_cost_source = "pred_cost_reads" if has_pred_cost else "total_reads"
        orig_parts = []
        for r in reader:
            reads = int(r["total_reads"])
            pred_reads = int(r["pred_cost_reads"]) if has_pred_cost else reads
            orig_parts.append({
                "mapper": r[mapper_col],
                "chroms": r[chroms_col],
                "reads": reads,
                "pred_reads": pred_reads,
                "pct": float(r["load_pct"]),
            })

    with open(node_f, "r", encoding="utf-8") as f:
        reader = csv.DictReader(f, delimiter="\t")
        node_fields = set(reader.fieldnames or [])
        _validate_columns(node_fields, REQUIRED_NODE_BASE_COLS, "nodes.tsv")
        if not recompute_speed and "speed_score" not in node_fields and "reads_per_sec" not in node_fields:
            raise ValueError(
                "nodes.tsv missing required columns: ['speed_score'] "
                "(or provide 'reads_per_sec' or pass --recompute-speed)"
            )
        orig_nodes = []
        speed_sources = set()
        for r in reader:
            score, src = _resolve_node_speed(r, node_fields, recompute_speed=recompute_speed)
            speed_sources.add(src)
            orig_nodes.append({
                "name": r["node"],
                "cores": int(r["cores"]),
                "ram": int(r["ram_mb"]),
                "score": score,
                "speed_source": src,
            })

    if not orig_nodes:
        raise ValueError("nodes.tsv contains no cluster nodes")

    # Static round-robin baseline strictly preserves original file order of
    # partition.tsv and nodes.tsv (no pre-sorting before round-robin).
    n_nodes = len(orig_nodes)
    static_load = [0.0] * n_nodes
    static_pred_load = [0.0] * n_nodes
    for i, p in enumerate(orig_parts):
        m = i % n_nodes
        static_load[m] += p["reads"] / (orig_nodes[m]["score"] * 1000.0)
        static_pred_load[m] += p["pred_reads"] / (orig_nodes[m]["score"] * 1000.0)

    # Sort nodes descending by score for deterministic HLPT scheduling/output
    nodes = sorted(orig_nodes, key=lambda x: x["score"], reverse=True)
    node_load, node_tasks = hlpt_schedule(orig_parts, nodes)
    pred_node_load = [
        sum(t["pred_reads"] for t in node_tasks[m]) / (nodes[m]["score"] * 1000.0)
        for m in range(n_nodes)
    ]

    with open(sched_f, "w", encoding="utf-8", newline="\n") as f:
        f.write("node\tspeed_score\tpartitions\ttotal_reads\test_time\n")
        for m in range(n_nodes):
            total_reads = sum(t["reads"] for t in node_tasks[m])
            mappers = ",".join(t["mapper"] for t in node_tasks[m]) if node_tasks[m] else "NONE"
            f.write(f"{nodes[m]['name']}\t{nodes[m]['score']}\t{mappers}\t{total_reads}\t{node_load[m]:.2f}\n")

    hlpt_mk, hlpt_sf = _compute_sched_metrics(node_load)
    hlpt_pred_mk, hlpt_pred_sf = _compute_sched_metrics(pred_node_load)
    stat_mk, stat_sf = _compute_sched_metrics(static_load)
    stat_pred_mk, stat_pred_sf = _compute_sched_metrics(static_pred_load)

    speedup = round(stat_mk / hlpt_mk, 4) if hlpt_mk > 0 else 1.0
    pred_speedup = round(stat_pred_mk / hlpt_pred_mk, 4) if hlpt_pred_mk > 0 else 1.0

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
        "phase1_summary": "GenoBalance Adaptive Partitioning + HLPT Scheduling",
        "scheduling_cost_source": scheduling_cost_source,
        "evaluation_metric_source": "total_reads",
        "speed_sources": sorted(speed_sources),
        "recompute_speed": bool(recompute_speed),
        "nodes": [
            {
                "name": nodes[m]["name"],
                "speed_score": nodes[m]["score"],
                "speed_source": nodes[m]["speed_source"],
                "assigned_partitions": [t["mapper"] for t in node_tasks[m]],
                "total_reads": sum(t["reads"] for t in node_tasks[m]),
                "pred_cost_reads": sum(t["pred_reads"] for t in node_tasks[m]),
                "est_time_units": round(node_load[m], 2),
                "pred_est_time_units": round(pred_node_load[m], 2),
            }
            for m in range(n_nodes)
        ],
        "hlpt_scheduling": {
            "makespan": round(hlpt_mk, 2),
            "straggler_factor": hlpt_sf,
            "node_times": [round(t, 2) for t in node_load],
            "predicted_makespan": round(hlpt_pred_mk, 2),
            "predicted_straggler_factor": hlpt_pred_sf,
            "predicted_node_times": [round(t, 2) for t in pred_node_load],
        },
        "static_scheduling": {
            "baseline_order": "original_file_order_round_robin",
            "makespan": round(stat_mk, 2),
            "straggler_factor": stat_sf,
            "node_times": [round(t, 2) for t in static_load],
            "predicted_makespan": round(stat_pred_mk, 2),
            "predicted_straggler_factor": stat_pred_sf,
            "predicted_node_times": [round(t, 2) for t in static_pred_load],
        },
        "comparison": {
            "speedup": speedup,
            "makespan_reduction_pct": round((stat_mk - hlpt_mk) / stat_mk * 100.0, 2) if stat_mk > 0 else 0.0,
            "predicted_speedup": pred_speedup,
            "predicted_makespan_reduction_pct": (
                round((stat_pred_mk - hlpt_pred_mk) / stat_pred_mk * 100.0, 2)
                if stat_pred_mk > 0
                else 0.0
            ),
        },
        "partitioning_from_p13": partitioning_summary,
    }
    with open(result_f, "w", encoding="utf-8", newline="\n") as f:
        json.dump(results, f, indent=2)

    print("\n" + "=" * 70)
    print("   GENOBALANCE — STAGE 1.4 HLPT RESULTS SUMMARY")
    print("=" * 70)
    print(f"{'Node':<20} {'Speed':>8} {'Partitions':<30} {'Reads':>12} {'Est.Time':>10}")
    print("-" * 85)
    for m in range(n_nodes):
        tot = sum(t["reads"] for t in node_tasks[m])
        maps = ",".join(t["mapper"] for t in node_tasks[m]) if node_tasks[m] else "NONE"
        print(f"{nodes[m]['name']:<20} {nodes[m]['score']:>8.2f} {maps:<30} {tot:>12,} {node_load[m]:>10.2f}")
    print(f"\nHLPT Speedup vs Unsorted Round-Robin on Stage 1.3 buckets: {speedup:.4f}x")

    return results


def main():
    parser = argparse.ArgumentParser(
        description="Stage 1.4: Heterogeneity-aware HLPT node scheduler."
    )
    parser.add_argument(
        "loc_dir",
        nargs="?",
        default="~/genomic_data/p1out",
        help="Local Stage 1 output directory containing partition.tsv and nodes.tsv.",
    )
    parser.add_argument(
        "--recompute-speed",
        action="store_true",
        default=False,
        help="Recompute linear effective throughput from cores and ram_mb instead of using speed_score.",
    )
    args = parser.parse_args()
    loc_dir = os.path.expanduser(args.loc_dir)
    run_scheduler(loc_dir, recompute_speed=args.recompute_speed)


if __name__ == "__main__":
    main()
