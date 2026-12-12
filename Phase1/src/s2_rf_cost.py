#!/usr/bin/env python3
"""
s2_rf_cost.py — Stage 1.2: Random Forest Cost Regressor
Trains a leak-free Pipeline(MinMaxScaler + RandomForestRegressor) directly on
raw non-target features from base_profile.tsv, evaluates honest out-of-fold CV
R2 & RMSE via cross_val_predict, and assigns Heavy/Medium/Light workload groups.
"""

import csv
import json
import os
import pickle
import sys
import numpy as np


# Non-target-identical features only (excludes log_mapped & density_per_kb to
# prevent target leakage, and reads raw values from base_profile.tsv so scaling
# is fit strictly inside each cross-validation fold).
FEAT_COLS = [
    "log_len",
    "mean_depth",
    "breadth_pct",
    "mapped_ratio",
]


def load_dataset(loc_dir):
    """Load raw non-target features and target mapped_reads from base_profile.tsv."""
    base_path = os.path.join(loc_dir, "base_profile.tsv")
    chroms, X, y_raw = [], [], []
    with open(base_path, "r", encoding="utf-8") as f:
        reader = csv.DictReader(f, delimiter="\t")
        required = {"chrom", "mapped_reads", *FEAT_COLS}
        fieldnames = set(reader.fieldnames or [])
        missing = required - fieldnames
        if missing:
            raise ValueError(f"base_profile.tsv missing required columns: {sorted(missing)}")
        for row in reader:
            chroms.append(row["chrom"])
            X.append([float(row[c]) for c in FEAT_COLS])
            y_raw.append(float(row["mapped_reads"]))

    return chroms, np.array(X, dtype=np.float64), np.array(y_raw, dtype=np.float64)


def assign_workload_groups(items):
    """Assign Heavy/Medium/Light tiers using cumulative reads before each chromosome.

    Using cum_before guarantees that even when a single heaviest chromosome
    accounts for >1/3 of all mapped reads, it is still assigned to Heavy.
    """
    total_reads = sum(int(reads) for _, reads, _, _ in items)
    grouped = []
    cum_before = 0
    for chrom, reads, pred_n, pred_r in items:
        r_int = int(reads)
        if total_reads <= 0:
            grp = "Light"
        elif cum_before * 3 < total_reads:
            grp = "Heavy"
        elif cum_before * 3 < 2 * total_reads:
            grp = "Medium"
        else:
            grp = "Light"
        cum_before += r_int
        grouped.append((chrom, r_int, float(pred_n), int(round(pred_r)), grp))
    return grouped


def train_and_predict(loc_dir):
    chroms, X, y_raw = load_dataset(loc_dir)
    if len(chroms) == 0:
        raise ValueError("base_profile.tsv contains no chromosomes to train on")

    y_min = float(y_raw.min())
    y_max = float(y_raw.max())
    y_span = y_max - y_min
    print(f"  Samples: {len(chroms)}  Features: {X.shape[1]} ({', '.join(FEAT_COLS)})")

    model_name = "FallbackIdentity"
    pipeline_steps = []
    n_estimators = 0
    r2_train = None
    r2_cv = None
    rmse_cv_reads = None
    rmse_cv = None

    try:
        from sklearn.ensemble import RandomForestRegressor
        from sklearn.metrics import mean_squared_error, r2_score
        from sklearn.model_selection import KFold, cross_val_predict
        from sklearn.pipeline import Pipeline
        from sklearn.preprocessing import MinMaxScaler

        min_leaf = 2 if len(chroms) >= 5 else 1
        n_estimators = 100
        pipe = Pipeline([
            ("scaler", MinMaxScaler()),
            (
                "rf",
                RandomForestRegressor(
                    n_estimators=n_estimators,
                    max_depth=4,
                    min_samples_leaf=min_leaf,
                    random_state=42,
                    n_jobs=-1,
                ),
            ),
        ])

        if len(chroms) >= 2:
            cv = KFold(n_splits=min(5, len(chroms)), shuffle=True, random_state=42)
            y_oof = cross_val_predict(pipe, X, y_raw, cv=cv)
            rmse_cv_reads = float(np.sqrt(mean_squared_error(y_raw, y_oof)))
            rmse_cv = float(rmse_cv_reads / y_span) if y_span > 0 else 0.0
            r2_cv = float(r2_score(y_raw, y_oof)) if y_span > 0 else 1.0
        else:
            rmse_cv_reads = 0.0
            rmse_cv = 0.0
            r2_cv = 1.0

        pipe.fit(X, y_raw)
        y_pred_reads = np.clip(pipe.predict(X), 0.0, None)
        r2_train = float(r2_score(y_raw, y_pred_reads)) if y_span > 0 else 1.0
        importances = pipe.named_steps["rf"].feature_importances_.tolist()
        model_name = "RandomForestRegressor"
        pipeline_steps = ["MinMaxScaler", "RandomForestRegressor"]

        with open(os.path.join(loc_dir, "rf_model.pkl"), "wb") as mf:
            pickle.dump(pipe, mf)
        print(
            f"  RF Pipeline saved: rf_model.pkl | R2(CV)={r2_cv:.4f} | "
            f"R2(Train)={r2_train:.4f} | RMSE(CV,norm)={rmse_cv:.4f} | "
            f"RMSE(CV,reads)={rmse_cv_reads:,.1f}"
        )
    except ImportError:
        sys.stderr.write("WARNING: scikit-learn not found — using FallbackIdentity cost proxy.\n")
        y_pred_reads = y_raw.copy()
        importances = [0.0] * len(FEAT_COLS)

    if y_span > 0:
        y_pred_norm = np.clip((y_pred_reads - y_min) / y_span, 0.0, 1.0)
    else:
        y_pred_norm = np.zeros_like(y_pred_reads, dtype=np.float64)

    items = sorted(
        zip(chroms, y_raw, y_pred_norm, y_pred_reads),
        key=lambda x: x[3],
        reverse=True,
    )
    grouped_items = assign_workload_groups(items)

    pred_path = os.path.join(loc_dir, "cost_pred.tsv")
    with open(pred_path, "w", encoding="utf-8", newline="\n") as f:
        f.write("chrom\tmapped_reads\tpred_cost_norm\tpred_cost_reads\tgroup\n")
        for chrom, reads, pred_n, pred_r, grp in grouped_items:
            f.write(f"{chrom}\t{reads}\t{pred_n:.6f}\t{pred_r}\t{grp}\n")
    print(f"  cost_pred.tsv written ({len(chroms)} rows)")

    feat_path = os.path.join(loc_dir, "feat_import.tsv")
    with open(feat_path, "w", encoding="utf-8", newline="\n") as f:
        f.write("feature\timportance\n")
        for fc, imp in sorted(zip(FEAT_COLS, importances), key=lambda x: x[1], reverse=True):
            f.write(f"{fc}\t{imp:.6f}\n")

    info = {
        "model": model_name,
        "pipeline_steps": pipeline_steps,
        "n_estimators": n_estimators,
        "features": FEAT_COLS,
        "n_samples": len(chroms),
        "r2_cv": round(r2_cv, 4) if r2_cv is not None else None,
        "r2_train": round(r2_train, 4) if r2_train is not None else None,
        "rmse_cv": round(rmse_cv, 4) if rmse_cv is not None else None,
        "rmse_cv_reads": round(rmse_cv_reads, 2) if rmse_cv_reads is not None else None,
        "label": "mapped_reads (processing cost proxy)",
        "groups": {"Heavy": "top 1/3 by read count", "Medium": "middle 1/3", "Light": "bottom 1/3"},
    }
    with open(os.path.join(loc_dir, "rf_info.json"), "w", encoding="utf-8", newline="\n") as f:
        json.dump(info, f, indent=2)

    print("\n--- cost_pred.tsv preview (top 8 rows) ---")
    with open(pred_path, "r", encoding="utf-8") as f:
        for i, line in enumerate(f):
            if i > 8:
                break
            print(line.rstrip())

    print("\n--- Feature Importances ---")
    with open(feat_path, "r", encoding="utf-8") as f:
        print(f.read())

    return info


def main():
    loc_dir = os.path.expanduser(sys.argv[1] if len(sys.argv) > 1 else "~/genomic_data/p1out")
    train_and_predict(loc_dir)


if __name__ == "__main__":
    main()
