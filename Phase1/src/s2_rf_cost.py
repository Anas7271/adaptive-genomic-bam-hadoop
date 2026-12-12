#!/usr/bin/env python3
"""
s2_rf_cost.py — Stage 1.2: Log-Space Random Forest Cost Regressor
Trains a leak-free Pipeline(MinMaxScaler + TransformedTargetRegressor(log1p, RandomForestRegressor))
directly on raw non-target features from base_profile.tsv, evaluates honest out-of-fold CV
predictions (LeaveOneOut for 2 <= n <= 30; 5-fold CV for n > 30) alongside a log-space
Ridge linear baseline, writes out-of-fold predictions into cost_pred.tsv, and assigns
Heavy/Medium/Light workload tiers strictly from predicted cost (zero target leakage).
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


def _fmt_metric(val, fmt=".4f"):
    return format(val, fmt) if val is not None else "N/A"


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
            reads = float(row["mapped_reads"])
            if reads < 0:
                raise ValueError(
                    f"base_profile.tsv contains negative mapped_reads for '{row['chrom']}': {reads}"
                )
            chroms.append(row["chrom"])
            X.append([float(row[c]) for c in FEAT_COLS])
            y_raw.append(reads)

    return chroms, np.array(X, dtype=np.float64), np.array(y_raw, dtype=np.float64)


def assign_workload_groups(items):
    """Assign Heavy/Medium/Light tiers strictly from cumulative pred_cost_reads.

    Using cum_before on predicted cost (never ground-truth mapped_reads) avoids
    target leakage and guarantees that even when the single heaviest chromosome
    accounts for >1/3 of total predicted workload, it is assigned to Heavy.
    """
    total_pred = sum(max(0, int(round(pred_r))) for _, _, _, pred_r in items)
    grouped = []
    cum_before = 0
    for chrom, reads, pred_n, pred_r in items:
        r_int = int(round(reads))
        pred_int = max(0, int(round(pred_r)))
        if total_pred <= 0:
            grp = "Light"
        elif cum_before * 3 < total_pred:
            grp = "Heavy"
        elif cum_before * 3 < 2 * total_pred:
            grp = "Medium"
        else:
            grp = "Light"
        cum_before += pred_int
        grouped.append((chrom, r_int, float(pred_n), pred_int, grp))
    return grouped


def train_and_predict(loc_dir):
    chroms, X, y_raw = load_dataset(loc_dir)
    n_samples = len(chroms)
    if n_samples == 0:
        raise ValueError("base_profile.tsv contains no chromosomes to train on")

    y_min = float(y_raw.min())
    y_max = float(y_raw.max())
    y_span = y_max - y_min
    print(f"  Samples: {n_samples}  Features: {X.shape[1]} ({', '.join(FEAT_COLS)})")

    model_name = "FallbackIdentity"
    pipeline_steps = []
    target_transform = None
    cv_strategy = None
    cost_pred_source = "fallback_identity"
    n_estimators = 0
    r2_train = None
    r2_cv = None
    rmse_cv_reads = None
    rmse_cv = None
    mae_cv_reads = None
    baseline_linear_cv_mae = None
    baseline_linear_cv_r2 = None

    try:
        from sklearn.compose import TransformedTargetRegressor
        from sklearn.ensemble import RandomForestRegressor
        from sklearn.linear_model import Ridge
        from sklearn.metrics import mean_absolute_error, mean_squared_error, r2_score
        from sklearn.model_selection import KFold, LeaveOneOut, cross_val_predict
        from sklearn.pipeline import Pipeline
        from sklearn.preprocessing import MinMaxScaler

        min_leaf = 2 if n_samples >= 5 else 1
        n_estimators = 100
        pipe = Pipeline([
            ("scaler", MinMaxScaler()),
            (
                "rf",
                TransformedTargetRegressor(
                    regressor=RandomForestRegressor(
                        n_estimators=n_estimators,
                        max_depth=4,
                        min_samples_leaf=min_leaf,
                        random_state=42,
                        n_jobs=-1,
                    ),
                    func=np.log1p,
                    inverse_func=np.expm1,
                ),
            ),
        ])

        if n_samples >= 2:
            if n_samples <= 30:
                cv = LeaveOneOut()
                cv_strategy = "LeaveOneOut"
            else:
                n_splits = min(5, n_samples)
                cv = KFold(n_splits=n_splits, shuffle=True, random_state=42)
                cv_strategy = f"KFold({n_splits})"

            y_oof = np.clip(cross_val_predict(pipe, X, y_raw, cv=cv), 0.0, None)
            rmse_cv_reads = float(np.sqrt(mean_squared_error(y_raw, y_oof)))
            mae_cv_reads = float(mean_absolute_error(y_raw, y_oof))
            rmse_cv = float(rmse_cv_reads / y_span) if y_span > 0 else None
            r2_cv = float(r2_score(y_raw, y_oof)) if y_span > 0 else None

            linear_pipe = Pipeline([
                ("scaler", MinMaxScaler()),
                ("ridge", Ridge(alpha=1.0)),
            ])
            y_lin_oof = np.clip(cross_val_predict(linear_pipe, X, y_raw, cv=cv), 0.0, None)
            baseline_linear_cv_mae = float(mean_absolute_error(y_raw, y_lin_oof))
            baseline_linear_cv_r2 = float(r2_score(y_raw, y_lin_oof)) if y_span > 0 else None

            y_pred_reads = y_oof
            cost_pred_source = "out_of_fold_cv"
        else:
            cv_strategy = None
            rmse_cv_reads = None
            mae_cv_reads = None
            rmse_cv = None
            r2_cv = None
            baseline_linear_cv_mae = None
            baseline_linear_cv_r2 = None
            cost_pred_source = "in_sample_single"

        # Fit full pipeline for saving rf_model.pkl (used on unseen BAMs)
        pipe.fit(X, y_raw)
        y_fit_reads = np.clip(pipe.predict(X), 0.0, None)
        if n_samples < 2:
            y_pred_reads = y_fit_reads
        r2_train = float(r2_score(y_raw, y_fit_reads)) if (n_samples >= 2 and y_span > 0) else None
        importances = pipe.named_steps["rf"].regressor_.feature_importances_.tolist()
        model_name = "RandomForestRegressor"
        target_transform = "log1p"
        pipeline_steps = ["MinMaxScaler", "TransformedTargetRegressor(log1p)", "RandomForestRegressor"]

        with open(os.path.join(loc_dir, "rf_model.pkl"), "wb") as mf:
            pickle.dump(pipe, mf)
        print(
            f"  RF Pipeline saved: rf_model.pkl | CV={cv_strategy or 'N/A'} | "
            f"R2(CV)={_fmt_metric(r2_cv)} | R2(Train)={_fmt_metric(r2_train)} | "
            f"RMSE(CV,norm)={_fmt_metric(rmse_cv)} | "
            f"RMSE(CV,reads)={_fmt_metric(rmse_cv_reads, ',.1f')} | "
            f"Ridge R2(CV)={_fmt_metric(baseline_linear_cv_r2)}"
        )
    except ImportError:
        sys.stderr.write("WARNING: scikit-learn not found — using FallbackIdentity cost proxy.\n")
        stale_pkl = os.path.join(loc_dir, "rf_model.pkl")
        if os.path.exists(stale_pkl):
            os.remove(stale_pkl)
        y_pred_reads = np.clip(y_raw.copy(), 0.0, None)
        importances = [0.0] * len(FEAT_COLS)

    pred_min = float(y_pred_reads.min())
    pred_span = float(y_pred_reads.max()) - pred_min
    if pred_span > 0:
        y_pred_norm = np.clip((y_pred_reads - pred_min) / pred_span, 0.0, 1.0)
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
    print(f"  cost_pred.tsv written ({n_samples} rows, source={cost_pred_source})")

    feat_path = os.path.join(loc_dir, "feat_import.tsv")
    with open(feat_path, "w", encoding="utf-8", newline="\n") as f:
        f.write("feature\timportance\n")
        for fc, imp in sorted(zip(FEAT_COLS, importances), key=lambda x: x[1], reverse=True):
            f.write(f"{fc}\t{imp:.6f}\n")

    info = {
        "model": model_name,
        "pipeline_steps": pipeline_steps,
        "target_transform": target_transform,
        "cv_strategy": cv_strategy,
        "cost_pred_source": cost_pred_source,
        "n_estimators": n_estimators,
        "features": FEAT_COLS,
        "n_samples": n_samples,
        "r2_cv": round(r2_cv, 4) if r2_cv is not None else None,
        "r2_train": round(r2_train, 4) if r2_train is not None else None,
        "rmse_cv": round(rmse_cv, 4) if rmse_cv is not None else None,
        "rmse_cv_reads": round(rmse_cv_reads, 2) if rmse_cv_reads is not None else None,
        "mae_cv_reads": round(mae_cv_reads, 2) if mae_cv_reads is not None else None,
        "baseline_linear_cv_mae": round(baseline_linear_cv_mae, 2) if baseline_linear_cv_mae is not None else None,
        "baseline_linear_cv_r2": round(baseline_linear_cv_r2, 4) if baseline_linear_cv_r2 is not None else None,
        "label": "mapped_reads (processing cost proxy)",
        "groups": {
            "Heavy": "top 1/3 by predicted cost",
            "Medium": "middle 1/3 by predicted cost",
            "Light": "bottom 1/3 by predicted cost",
        },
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
