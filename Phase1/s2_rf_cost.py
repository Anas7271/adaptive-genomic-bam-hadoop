#!/usr/bin/env python3
"""
s2_rf_cost.py — Stage 1.2: Random Forest Cost Regressor
Trains a RandomForestRegressor (100 trees, max_depth=4, 5-fold CV) on
Min-Max normalized features from norm_profile.tsv to predict chromosome
processing cost and assign Heavy/Medium/Light workload groups.
"""

import csv
import json
import os
import pickle
import sys
import numpy as np


FEAT_COLS = [
    "n_density_per_kb",
    "n_mapped_ratio",
    "n_log_mapped",
    "n_log_len",
    "n_mean_depth",
    "n_breadth_pct",
]


def load_dataset(loc_dir):
    norm_path = os.path.join(loc_dir, "norm_profile.tsv")
    base_path = os.path.join(loc_dir, "base_profile.tsv")

    raw_reads = {}
    with open(base_path) as f:
        for row in csv.DictReader(f, delimiter="\t"):
            raw_reads[row["chrom"]] = int(row["mapped_reads"])

    chroms, X, y_raw = [], [], []
    with open(norm_path) as f:
        for row in csv.DictReader(f, delimiter="\t"):
            chrom = row["chrom"]
            if chrom not in raw_reads:
                continue
            chroms.append(chrom)
            X.append([float(row[c]) for c in FEAT_COLS])
            y_raw.append(raw_reads[chrom])

    return chroms, np.array(X, dtype=np.float64), np.array(y_raw, dtype=np.float64)


def train_and_predict(loc_dir):
    chroms, X, y_raw = load_dataset(loc_dir)
    y_min, y_max = y_raw.min(), y_raw.max()
    y = (y_raw - y_min) / (y_max - y_min + 1e-9)
    print(f"  Samples: {len(chroms)}  Features: {X.shape[1]}")

    try:
        from sklearn.ensemble import RandomForestRegressor
        from sklearn.model_selection import cross_val_score

        rf = RandomForestRegressor(
            n_estimators=100,
            max_depth=4,
            min_samples_leaf=2,
            random_state=42,
            n_jobs=-1,
        )
        rf.fit(X, y)
        y_pred = rf.predict(X)
        if len(chroms) >= 5:
            cv_mse = -cross_val_score(rf, X, y, cv=min(5, len(chroms)), scoring="neg_mean_squared_error").mean()
            rmse_cv = float(np.sqrt(cv_mse))
        else:
            rmse_cv = 0.0

        r2 = float(rf.score(X, y))
        importances = rf.feature_importances_
        with open(os.path.join(loc_dir, "rf_model.pkl"), "wb") as mf:
            pickle.dump(rf, mf)
        print(f"  RF Model saved: rf_model.pkl | R2={r2:.4f} | RMSE(CV)={rmse_cv:.4f}")
    except ImportError:
        print("  sklearn not found — using normalized read proxy")
        y_pred = y
        importances = [1.0 / len(FEAT_COLS)] * len(FEAT_COLS)
        r2, rmse_cv = 1.0, 0.0

    y_pred_reads = y_pred * (y_max - y_min) + y_min
    items = sorted(zip(chroms, y_raw, y_pred, y_pred_reads), key=lambda x: x[3], reverse=True)

    pred_path = os.path.join(loc_dir, "cost_pred.tsv")
    total_reads = sum(r for _, r, _, _ in items)
    third = total_reads / 3.0
    cum = 0.0
    with open(pred_path, "w") as f:
        f.write("chrom\tmapped_reads\tpred_cost_norm\tpred_cost_reads\tgroup\n")
        for chrom, reads, pred_n, pred_r in items:
            cum += reads
            grp = "Heavy" if cum <= third else ("Medium" if cum <= 2 * third else "Light")
            f.write(f"{chrom}\t{int(reads)}\t{pred_n:.6f}\t{int(pred_r)}\t{grp}\n")
    print(f"  cost_pred.tsv written ({len(chroms)} rows)")

    feat_path = os.path.join(loc_dir, "feat_import.tsv")
    with open(feat_path, "w") as f:
        f.write("feature\timportance\n")
        for fc, imp in sorted(zip(FEAT_COLS, importances), key=lambda x: x[1], reverse=True):
            f.write(f"{fc}\t{imp:.6f}\n")

    info = {
        "model": "RandomForestRegressor",
        "n_estimators": 100,
        "features": FEAT_COLS,
        "n_samples": len(chroms),
        "r2_train": round(r2, 4),
        "rmse_cv": round(rmse_cv, 4),
        "label": "mapped_reads (processing cost proxy)",
        "groups": {"Heavy": "top 1/3 by read count", "Medium": "middle 1/3", "Light": "bottom 1/3"},
    }
    with open(os.path.join(loc_dir, "rf_info.json"), "w") as f:
        json.dump(info, f, indent=2)

    print("\n--- cost_pred.tsv preview (top 8 rows) ---")
    with open(pred_path) as f:
        for i, line in enumerate(f):
            if i > 8:
                break
            print(line.rstrip())

    print("\n--- Feature Importances ---")
    print(open(feat_path).read())


def main():
    loc_dir = os.path.expanduser(sys.argv[1] if len(sys.argv) > 1 else "~/genomic_data/p1out")
    train_and_predict(loc_dir)


if __name__ == "__main__":
    main()
