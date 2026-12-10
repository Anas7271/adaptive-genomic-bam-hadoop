#!/bin/bash
# ============================================================
#  p13.sh  —  Phase 1.3 : Adaptive Genomic Partitioner
#  Input  : /genomic_output/phase1/cost_pred.tsv  (HDFS)
#  Output : /genomic_output/phase1/partition.tsv  (HDFS)
#           /genomic_output/phase1/balance.json   (HDFS)
#  Goal   : Bin-pack chromosomes into N balanced mapper groups
#           so each mapper gets equal read workload (no straggler)
# ============================================================
set -e

HDFS_P1=/genomic_output/phase1
LOC=~/genomic_data/p1out
N_MAPPERS=6    # Change this to match your cluster mapper count

echo "============================================"
echo "   Phase 1.3 : Adaptive Partitioner"
echo "   Target mappers: $N_MAPPERS"
echo "============================================"
date

# ── Step 1: Pull cost_pred.tsv from HDFS ─────────────────────
echo "[1/4] Pulling cost_pred.tsv from HDFS..."
mkdir -p $LOC
hdfs dfs -get -f $HDFS_P1/cost_pred.tsv $LOC/cost_pred.tsv
echo "  Done."

# ── Step 2: Greedy Bin-Pack partitioner ──────────────────────
echo "[2/4] Running Greedy Bin-Pack partitioner..."
python3 - <<PYEOF
import os, csv, json

LOC       = os.path.expanduser("~/genomic_data/p1out")
cost_f    = f"{LOC}/cost_pred.tsv"
part_f    = f"{LOC}/partition.tsv"
balance_f = f"{LOC}/balance.json"

N = $N_MAPPERS   # number of mapper buckets

# ── Load chromosomes sorted by predicted cost desc ────────────
rows = []
with open(cost_f) as f:
    reader = csv.DictReader(f, delimiter='\t')
    for r in reader:
        rows.append({
            'chrom':      r['chrom'],
            'reads':      int(r['mapped_reads']),
            'pred_reads': int(r['pred_cost_reads']),
            'group':      r['group']
        })

# Sort by reads descending (Longest Processing Time first = LPT rule)
rows.sort(key=lambda x: x['reads'], reverse=True)

# ── Greedy LPT Bin-Packing ────────────────────────────────────
# Classic LPT: assign each chrom to the bucket with min current load
buckets  = [[] for _ in range(N)]
b_load   = [0] * N          # current total reads per bucket

for r in rows:
    # Pick bucket with minimum load
    min_idx = b_load.index(min(b_load))
    buckets[min_idx].append(r['chrom'])
    b_load[min_idx] += r['reads']

# ── Write partition.tsv ───────────────────────────────────────
total_reads = sum(b_load)
with open(part_f, 'w') as f:
    f.write("mapper_id\tchromosomes\ttotal_reads\tload_pct\tgroup_label\n")
    for i, (chroms_in_bucket, load) in enumerate(zip(buckets, b_load)):
        pct  = round(load / total_reads * 100, 2)
        grp  = "Heavy" if pct > 20 else ("Medium" if pct > 10 else "Light")
        f.write(f"mapper_{i+1}\t{','.join(chroms_in_bucket)}\t{load}\t{pct}\t{grp}\n")

# ── Compute balance metrics ───────────────────────────────────
import statistics
mean_load  = statistics.mean(b_load)
std_load   = statistics.stdev(b_load) if len(b_load) > 1 else 0
max_load   = max(b_load)
min_load   = min(b_load)
sf         = round(max_load / mean_load, 4)   # Straggler Factor
imbalance  = round((max_load - min_load) / mean_load * 100, 2)

# ── Simulate static partitioning for comparison ───────────────
# Static: split chromosomes in sequential order (1-22, X, Y)
# (simulates Samaddar's [p,q] coordinate split)
static_loads  = []
chunk_size    = max(1, len(rows) // N)
for i in range(N):
    start = i * chunk_size
    end   = start + chunk_size if i < N-1 else len(rows)
    load  = sum(r['reads'] for r in rows[start:end])
    static_loads.append(load)

static_mean = statistics.mean(static_loads)
static_sf   = round(max(static_loads) / static_mean, 4)
static_imb  = round((max(static_loads)-min(static_loads))/static_mean*100, 2)

# ── Write balance.json (comparison data) ─────────────────────
info = {
    "n_mappers": N,
    "total_reads": total_reads,
    "adaptive": {
        "loads": b_load,
        "mean_load": round(mean_load, 0),
        "std_load": round(std_load, 0),
        "straggler_factor": sf,
        "imbalance_pct": imbalance,
    },
    "static_baseline": {
        "loads": static_loads,
        "mean_load": round(static_mean, 0),
        "std_load": round(statistics.stdev(static_loads) if len(static_loads)>1 else 0, 0),
        "straggler_factor": static_sf,
        "imbalance_pct": static_imb,
    },
    "improvement": {
        "sf_reduction_pct": round((static_sf - sf) / static_sf * 100, 2),
        "imbalance_reduction_pct": round((static_imb - imbalance) / static_imb * 100, 2) if static_imb > 0 else 0
    }
}
with open(balance_f, 'w') as f:
    json.dump(info, f, indent=2)

# ── Print results ─────────────────────────────────────────────
print("\n--- Partition Plan ---")
print(f"{'Mapper':<12} {'Chromosomes':<30} {'Reads':>12} {'Load%':>8}")
print("-" * 70)
for i, (chroms_b, load) in enumerate(zip(buckets, b_load)):
    pct = load/total_reads*100
    print(f"mapper_{i+1:<5} {','.join(chroms_b):<30} {load:>12,} {pct:>7.1f}%")

print(f"\n--- Balance Comparison ---")
print(f"{'Metric':<30} {'Static':>12} {'Adaptive':>12} {'Improvement':>12}")
print("-" * 70)
print(f"{'Straggler Factor':<30} {static_sf:>12.4f} {sf:>12.4f} {info['improvement']['sf_reduction_pct']:>10.1f}%")
print(f"{'Imbalance %':<30} {static_imb:>11.1f}% {imbalance:>11.1f}% {info['improvement']['imbalance_reduction_pct']:>10.1f}%")

print(f"\nbalance.json saved — use these numbers in your report!")
PYEOF

# ── Step 3: Upload to HDFS (force overwrite) ─────────────────
echo "[3/4] Uploading to HDFS..."
hdfs dfs -put -f $LOC/partition.tsv  $HDFS_P1/partition.tsv
hdfs dfs -put -f $LOC/balance.json   $HDFS_P1/balance.json

# ── Step 4: Verify ────────────────────────────────────────────
echo "[4/4] HDFS verification:"
hdfs dfs -ls -h $HDFS_P1/

echo ""
echo "============================================"
echo "   Phase 1.3 COMPLETE"
echo "============================================"
echo "Key files:"
echo "  partition.tsv → which chroms go to which mapper"
echo "  balance.json  → straggler factor comparison (REPORT DATA!)"
echo ""
echo "Next: bash p14.sh  (HLPT Scheduler)"
date
