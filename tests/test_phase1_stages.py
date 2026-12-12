"""Comprehensive pytest suite for Phase 1 Stages 1.1-1.4 and Stage 1.6."""

import builtins
import csv
import gzip
import json
import os
import pickle
import subprocess
import sys
from pathlib import Path
from types import SimpleNamespace

import pytest

REPO_ROOT = Path(__file__).resolve().parents[1]
PHASE1_SRC = REPO_ROOT / "Phase1" / "src"
if str(PHASE1_SRC) not in sys.path:
    sys.path.insert(0, str(PHASE1_SRC))

import s1_sampler  # noqa: E402
import s2_rf_cost  # noqa: E402
import s3_partitioner  # noqa: E402
import s4_hlpt_scheduler  # noqa: E402
import s6_parquet  # noqa: E402
import s6_verify  # noqa: E402


# ---------------------------------------------------------------------------
# Helper builders
# ---------------------------------------------------------------------------

def make_bp_row(
    chrom="1",
    pos=100,
    sample_id="NA12878",
    a=4,
    t=3,
    c=2,
    g=1,
    m=8,
    x=2,
    d=0,
    ins=0,
    q0=1,
    q1=2,
    q2=3,
    q3=4,
    base_cov=None,
    aligned_cov=None,
    gc_pct=None,
):
    if base_cov is None:
        base_cov = m + x + d + ins
    if aligned_cov is None:
        aligned_cov = m + x + d
    if gc_pct is None:
        atcg = a + t + c + g
        gc_pct = round(((c + g) / atcg) * 100.0, 2) if atcg > 0 else 0.0
    cols = [
        chrom, pos, sample_id, base_cov,
        a, t, c, g,
        m, x, d, ins,
        q0, q1, q2, q3,
        aligned_cov, gc_pct,
    ]
    return "\t".join(str(v) for v in cols)


def write_lines(path: Path, lines):
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8", newline="\n") as f:
        for line in lines:
            f.write(line + "\n")


# ---------------------------------------------------------------------------
# Stage 1.1: s1_sampler
# ---------------------------------------------------------------------------

class TestS1Sampler:
    def test_cochran_sample_size_defaults_and_fpc(self):
        # 99% CI (z=2.576), +/-1% margin (e=0.01), p=0.5 -> ceil(16589.44) = 16590
        assert s1_sampler.cochran_sample_size() == 16590
        assert s1_sampler.cochran_sample_size(z=1.96, e=0.05, p=0.5) == 385
        # Finite population correction reduces required n below infinite n0
        fpc = s1_sampler.cochran_sample_size(z=2.576, e=0.01, p=0.5, population=20000)
        assert 0 < fpc < 16590

        for bad_kwargs in (
            {"z": 0},
            {"z": float("nan")},
            {"z": float("inf")},
            {"e": 0},
            {"e": float("nan")},
            {"e": float("inf")},
            {"p": 1.0},
            {"p": float("nan")},
            {"population": 0},
            {"population": float("nan")},
            {"population": float("inf")},
        ):
            with pytest.raises(ValueError):
                s1_sampler.cochran_sample_size(**bad_kwargs)

    def test_cochran_continuous_sample_size_and_validation(self):
        # z=1.96, sigma=10, e=1 -> ceil(384.16) = 385
        assert s1_sampler.cochran_continuous_sample_size(1.96, 10.0, 1.0) == 385
        fpc = s1_sampler.cochran_continuous_sample_size(1.96, 10.0, 1.0, population=1000)
        assert fpc == 278
        assert 0 < fpc < 385

        for args in (
            (float("nan"), 1.0, 0.1, None),
            (float("inf"), 1.0, 0.1, None),
            (1.96, 0.0, 0.1, None),
            (1.96, float("nan"), 0.1, None),
            (1.96, 1.0, float("inf"), None),
            (1.96, 1.0, 0.1, float("nan")),
            (1.96, 1.0, 0.1, 0),
        ):
            with pytest.raises(ValueError):
                s1_sampler.cochran_continuous_sample_size(*args)

    def test_mapped_ratio_has_no_plus_one_bias_and_warns_on_coverage_failure(
        self, tmp_path, monkeypatch, capsys
    ):
        idx_file = tmp_path / "idx.txt"
        write_lines(
            idx_file,
            [
                "1\t100000\t100\t0",
                "2\t50000\t80\t20",
                "*\t0\t0\t500",
            ],
        )

        def fail_run(*args, **kwargs):
            raise subprocess.CalledProcessError(1, args[0], stderr="mock samtools error")

        monkeypatch.setattr(s1_sampler.subprocess, "run", fail_run)

        rows = s1_sampler.extract_and_normalize(str(tmp_path))
        captured = capsys.readouterr()
        assert "WARNING: samtools coverage failed" in captured.err
        assert len(rows) == 2

        by_chrom = {r["chrom"]: r for r in rows}
        # Exact mapped / (mapped + unmapped), no +1 denominator bias
        assert by_chrom["1"]["mapped_ratio"] == 1.0
        assert by_chrom["2"]["mapped_ratio"] == 0.8

        assert (tmp_path / "base_profile.tsv").exists()
        assert (tmp_path / "norm_profile.tsv").exists()
        assert (tmp_path / "sampling_info.json").exists()

        with open(tmp_path / "sampling_info.json", "r", encoding="utf-8") as f:
            sinfo = json.load(f)
        assert sinfo["total_mapped_reads"] == 180
        assert sinfo["chrom_count"] == 2
        assert sinfo["cochran_n0_99_1pct"] == 16590
        assert sinfo["cochran_fpc_99_1pct"] == s1_sampler.cochran_sample_size(population=180)
        assert sinfo["coverage_probe_ok"] is False
        assert sinfo["sample_reads_counted"] == int(180 * 0.02)
        assert sinfo["filter_flags"] == "-F 0x704 -q 20"

    def test_coverage_value_error_strict_mode_unrounded_norm_and_sampling_info(
        self, tmp_path, monkeypatch, capsys
    ):
        # Tiny density values (1 / 100_000 kb = 0.00001 and 4 / 100_000 kb = 0.00004)
        # both round to 0.0 in 4-decimal base_profile.tsv, but unrounded Min-Max must distinguish them.
        write_lines(
            tmp_path / "idx.txt",
            [
                "1\t100000000\t1\t0",
                "2\t100000000\t4\t0",
            ],
        )

        real_run = subprocess.run

        # Case 1: malformed samtools coverage output raises ValueError -> caught in non-strict, raises in strict
        def bad_cov(*args, **kwargs):
            return SimpleNamespace(
                stdout="#rname\tstartpos\tendpos\tnumreads\tcovbases\tcoverage\tmeandepth\n1\t1\t100\t5\t10\tNA\tbad\n"
            )

        monkeypatch.setattr(s1_sampler.subprocess, "run", bad_cov)
        s1_sampler.extract_and_normalize(str(tmp_path), strict_coverage=False)
        captured = capsys.readouterr()
        assert "WARNING: samtools coverage failed" in captured.err
        with pytest.raises(RuntimeError, match="samtools coverage failed"):
            s1_sampler.extract_and_normalize(str(tmp_path), strict_coverage=True)

        # Case 2: CLI --strict-coverage fails non-zero when samtools coverage cannot run on missing samp.bam
        proc = real_run(
            [sys.executable, str(PHASE1_SRC / "s1_sampler.py"), str(tmp_path), "--strict-coverage"],
            capture_output=True,
            text=True,
            check=False,
        )
        assert proc.returncode == 1
        assert "ERROR:" in proc.stderr

        # Case 3: valid samtools coverage populates actual sample_reads_counted and unrounded norm
        def good_cov(*args, **kwargs):
            return SimpleNamespace(
                stdout=(
                    "#rname\tstartpos\tendpos\tnumreads\tcovbases\tcoverage\tmeandepth\tmeanbaseq\tmeanmapq\n"
                    "1\t1\t100000000\t1234\t50000\t12.34\t0.5\t30\t40\n"
                    "2\t1\t100000000\t5678\t90000\t56.78\t1.5\t30\t40\n"
                )
            )

        monkeypatch.setattr(s1_sampler.subprocess, "run", good_cov)
        s1_sampler.extract_and_normalize(str(tmp_path), strict_coverage=True)

        with open(tmp_path / "sampling_info.json", "r", encoding="utf-8") as f:
            sinfo = json.load(f)
        assert sinfo["coverage_probe_ok"] is True
        assert sinfo["sample_reads_counted"] == 1234 + 5678

        with open(tmp_path / "norm_profile.tsv", "r", encoding="utf-8") as f:
            norm_rows = {r["chrom"]: r for r in csv.DictReader(f, delimiter="\t")}
        # Unrounded density_per_kb: 0.00001 vs 0.00004 -> normalized 0.0 vs 1.0 (not collapsed to 0.0/0.0!)
        assert float(norm_rows["1"]["n_density_per_kb"]) == 0.0
        assert float(norm_rows["2"]["n_density_per_kb"]) == 1.0

    def test_empty_idxstats_handled_gracefully(self, tmp_path, monkeypatch, capsys):
        idx_file = tmp_path / "idx.txt"
        write_lines(idx_file, ["*\t0\t0\t100", "chrUn\t5000\t0\t10"])

        monkeypatch.setattr(s1_sampler, "get_sample_coverage", lambda _: {})
        rows = s1_sampler.extract_and_normalize(str(tmp_path))
        captured = capsys.readouterr()

        assert rows == []
        assert "WARNING: No valid mapped chromosomes" in captured.err
        # Both TSVs exist with header only
        with open(tmp_path / "base_profile.tsv", "r", encoding="utf-8") as f:
            assert len(f.readlines()) == 1
        with open(tmp_path / "norm_profile.tsv", "r", encoding="utf-8") as f:
            assert len(f.readlines()) == 1


# ---------------------------------------------------------------------------
# Stage 1.2: s2_rf_cost
# ---------------------------------------------------------------------------

class TestS2RfCost:
    def _write_synthetic_base_profile(self, tmp_path, n=12):
        header = (
            "chrom\tlength_bp\tmapped_reads\tdensity_per_kb\t"
            "mapped_ratio\tlog_mapped\tlog_len\tmean_depth\tbreadth_pct"
        )
        lines = [header]
        for i in range(1, n + 1):
            length_bp = i * 20_000_000
            mean_depth = 3.0 + (i % 3) * 0.5
            mapped_reads = int(length_bp * mean_depth / 100.0)
            density = round(mapped_reads / (length_bp / 1000.0), 4)
            mapped_ratio = round(0.95 + 0.003 * (i % 5), 4)
            log_mapped = round(float(s1_sampler.math.log10(mapped_reads + 1)), 4)
            log_len = round(float(s1_sampler.math.log10(length_bp + 1)), 4)
            breadth = round(90.0 + (i % 8), 4)
            lines.append(
                f"{i}\t{length_bp}\t{mapped_reads}\t{density}\t"
                f"{mapped_ratio}\t{log_mapped}\t{log_len}\t{mean_depth}\t{breadth}"
            )
        write_lines(tmp_path / "base_profile.tsv", lines)

    def test_leak_free_pipeline_and_oof_cv_from_base_profile_only(self, tmp_path):
        self._write_synthetic_base_profile(tmp_path, n=24)
        # Deliberately omit norm_profile.tsv to prove no pre-CV scaling leakage
        assert not (tmp_path / "norm_profile.tsv").exists()

        info = s2_rf_cost.train_and_predict(str(tmp_path))

        assert s2_rf_cost.FEAT_COLS == ["log_len", "mean_depth", "breadth_pct", "mapped_ratio"]
        assert "log_mapped" not in info["features"]
        assert "density_per_kb" not in info["features"]
        assert info["model"] == "RandomForestRegressor"
        assert info["target_transform"] == "log1p"
        assert info["cv_strategy"] == "LeaveOneOut"
        assert info["cost_pred_source"] == "out_of_fold_cv"
        assert info["pipeline_steps"] == [
            "MinMaxScaler",
            "TransformedTargetRegressor(log1p)",
            "RandomForestRegressor",
        ]
        assert info["r2_cv"] is not None
        assert info["rmse_cv"] is not None
        assert info["rmse_cv_reads"] is not None
        assert info["baseline_linear_cv_mae"] is not None
        assert info["baseline_linear_cv_r2"] is not None
        assert info["r2_cv"] > 0.7
        assert info["r2_cv"] <= info["r2_train"]

        with open(tmp_path / "rf_model.pkl", "rb") as f:
            model = pickle.load(f)
        assert hasattr(model, "named_steps")
        assert "scaler" in model.named_steps
        assert "rf" in model.named_steps
        assert hasattr(model.named_steps["rf"], "regressor_")

        # Verify cost_pred.tsv stores out-of-fold predictions, NOT memorized in-sample predictions
        chroms, X, _ = s2_rf_cost.load_dataset(str(tmp_path))
        in_sample = {c: int(round(p)) for c, p in zip(chroms, model.predict(X))}
        with open(tmp_path / "cost_pred.tsv", "r", encoding="utf-8") as f:
            exported = {r["chrom"]: int(r["pred_cost_reads"]) for r in csv.DictReader(f, delimiter="\t")}
        assert exported != in_sample

    def test_heavy_boundary_fix_and_zero_target_leakage_in_groups(self):
        # Chrom 1 alone holds 60% (> 1/3) of total predicted workload
        items = [
            ("1", 600_000, 1.0, 600_000.0),
            ("2", 250_000, 0.4, 250_000.0),
            ("3", 150_000, 0.1, 150_000.0),
        ]
        grouped = s2_rf_cost.assign_workload_groups(items)
        groups = {c: g for c, _, _, _, g in grouped}
        assert groups["1"] == "Heavy"
        assert groups["2"] == "Medium"
        assert groups["3"] == "Light"

        # Ground-truth mapped_reads completely inverted from pred_cost_reads:
        # Tiers must follow pred_cost_reads strictly (zero target leakage!)
        inverted = [
            ("a", 10, 1.0, 700_000.0),
            ("b", 10, 0.5, 200_000.0),
            ("c", 9_999_999, 0.0, 100_000.0),
        ]
        inv_groups = {c: g for c, _, _, _, g in s2_rf_cost.assign_workload_groups(inverted)}
        assert inv_groups["a"] == "Heavy"
        assert inv_groups["b"] == "Light"
        assert inv_groups["c"] == "Light"

    def test_undefined_r2_returns_none_and_large_n_uses_kfold(self, tmp_path):
        # n == 1: CV and R2 are mathematically undefined -> None (never fake 1.0)
        d1 = tmp_path / "n1"
        d1.mkdir()
        self._write_synthetic_base_profile(d1, n=1)
        info1 = s2_rf_cost.train_and_predict(str(d1))
        assert info1["r2_cv"] is None
        assert info1["r2_train"] is None
        assert info1["rmse_cv"] is None
        assert info1["rmse_cv_reads"] is None
        assert info1["baseline_linear_cv_r2"] is None

        # Constant target (y_span == 0): R2 is mathematically undefined -> None
        d_const = tmp_path / "const"
        d_const.mkdir()
        write_lines(
            d_const / "base_profile.tsv",
            [
                "chrom\tlength_bp\tmapped_reads\tdensity_per_kb\tmapped_ratio\tlog_mapped\tlog_len\tmean_depth\tbreadth_pct",
                "1\t100000\t5000\t50.0\t0.95\t3.7\t5.0\t2.0\t90.0",
                "2\t200000\t5000\t25.0\t0.96\t3.7\t5.3\t1.0\t85.0",
                "3\t300000\t5000\t16.7\t0.97\t3.7\t5.5\t0.7\t80.0",
                "4\t400000\t5000\t12.5\t0.98\t3.7\t5.6\t0.5\t75.0",
            ],
        )
        info_c = s2_rf_cost.train_and_predict(str(d_const))
        assert info_c["r2_cv"] is None
        assert info_c["r2_train"] is None
        assert info_c["baseline_linear_cv_r2"] is None

        # n > 30 uses 5-Fold CV instead of LOO
        d32 = tmp_path / "n32"
        d32.mkdir()
        self._write_synthetic_base_profile(d32, n=32)
        info32 = s2_rf_cost.train_and_predict(str(d32))
        assert info32["cv_strategy"] == "KFold(5)"
        assert info32["r2_cv"] is not None

    def test_fallback_identity_when_sklearn_unavailable(self, tmp_path, monkeypatch, capsys):
        self._write_synthetic_base_profile(tmp_path, n=6)
        # Plant a stale rf_model.pkl to ensure fallback removes it
        (tmp_path / "rf_model.pkl").write_bytes(b"stale-pickle")

        real_import = builtins.__import__

        def block_sklearn(name, *args, **kwargs):
            if name == "sklearn" or name.startswith("sklearn."):
                raise ImportError("simulated missing sklearn")
            return real_import(name, *args, **kwargs)

        monkeypatch.setattr(builtins, "__import__", block_sklearn)

        info = s2_rf_cost.train_and_predict(str(tmp_path))
        captured = capsys.readouterr()

        assert info["model"] == "FallbackIdentity"
        assert info["n_estimators"] == 0
        assert info["r2_cv"] is None
        assert info["rmse_cv"] is None
        assert "FallbackIdentity" in captured.err
        assert not (tmp_path / "rf_model.pkl").exists()


# ---------------------------------------------------------------------------
# Stage 1.3: s3_partitioner
# ---------------------------------------------------------------------------

class TestS3Partitioner:
    def test_packs_on_pred_cost_reads_and_evaluates_on_actual_mapped_reads(self, tmp_path):
        # Design rows where pred_cost_reads order differs sharply from actual mapped_reads:
        #   pred order: c1(100), c2(90), c3(80), c4(70)
        #   LPT on pred with 2 mappers:
        #     bucket 0: c1(pred 100) + c4(pred 70) = pred 170, actual = 10 + 400 = 410
        #     bucket 1: c2(pred 90)  + c3(pred 80) = pred 170, actual = 200 + 300 = 500
        #   Whereas LPT on actual reads would put c4(400)+c1(10)=410 vs c3(300)+c2(200)=500
        # Let's make them diverge cleanly:
        #   c1: pred=100, actual=100
        #   c2: pred=90,  actual=500
        #   c3: pred=80,  actual=500
        #   c4: pred=70,  actual=100
        # LPT on pred: b0=[c1, c4] (actual 200), b1=[c2, c3] (actual 1000) -> SF = 1000/600 = 1.6667
        # LPT on actual would have done: b0=[c2, c4] (600), b1=[c3, c1] (600) -> SF = 1.0
        write_lines(
            tmp_path / "cost_pred.tsv",
            [
                "chrom\tmapped_reads\tpred_cost_norm\tpred_cost_reads\tgroup",
                "c1\t100\t1.0\t100\tHeavy",
                "c2\t500\t0.67\t90\tHeavy",
                "c3\t500\t0.33\t80\tMedium",
                "c4\t100\t0.0\t70\tLight",
            ],
        )

        info = s3_partitioner.run_partitioner(str(tmp_path), n_mappers=2)
        assert info["packing_cost_source"] == "pred_cost_reads"
        assert info["evaluation_metric_source"] == "mapped_reads"
        assert info["adaptive"]["predicted_loads"] == [170, 170]
        assert info["adaptive"]["loads"] == [200, 1000]
        assert info["adaptive"]["straggler_factor"] == round(1000 / 600, 4)

    def test_honest_karyotype_baseline_not_descending_strawman(self, tmp_path):
        # Input cost_pred.tsv is descending by pred_cost_reads, NOT karyotype order.
        # In karyotype order [1, 2, 3, 4]:
        #   bucket0 = chr1(100) + chr2(900) = 1000
        #   bucket1 = chr3(900) + chr4(100) = 1000 -> honest karyotype SF = 1.0!
        # Worst-case descending sorted [2(900), 3(900), 1(100), 4(100)]:
        #   bucket0 = 1800, bucket1 = 200 -> worst_case_sorted_sf = 1.8!
        write_lines(
            tmp_path / "cost_pred.tsv",
            [
                "chrom\tmapped_reads\tpred_cost_norm\tpred_cost_reads\tgroup",
                "2\t900\t1.0\t900\tHeavy",
                "3\t900\t1.0\t900\tHeavy",
                "1\t100\t0.0\t100\tLight",
                "4\t100\t0.0\t100\tLight",
            ],
        )

        info = s3_partitioner.run_partitioner(str(tmp_path), n_mappers=2)
        assert info["static_baseline"]["order"] == "karyotype_order"
        assert info["static_baseline"]["loads"] == [1000, 1000]
        assert info["static_baseline"]["straggler_factor"] == 1.0
        assert info["static_baseline"]["worst_case_sorted_sf"] == 1.8

    def test_zero_reads_empty_input_and_invalid_mappers_guards(self, tmp_path, capsys):
        with pytest.raises(ValueError):
            s3_partitioner.run_partitioner(str(tmp_path), n_mappers=0)
        with pytest.raises(ValueError):
            s3_partitioner.greedy_lpt_pack([], n_mappers=-2)

        # Zero reads
        write_lines(
            tmp_path / "cost_pred.tsv",
            [
                "chrom\tmapped_reads\tpred_cost_norm\tpred_cost_reads\tgroup",
                "1\t0\t0.0\t0\tLight",
                "2\t0\t0.0\t0\tLight",
            ],
        )
        info_zero = s3_partitioner.run_partitioner(str(tmp_path), n_mappers=2)
        assert info_zero["total_reads"] == 0
        assert info_zero["adaptive"]["straggler_factor"] == 1.0
        assert info_zero["static_baseline"]["straggler_factor"] == 1.0

        # Empty input (header only)
        write_lines(
            tmp_path / "cost_pred.tsv",
            ["chrom\tmapped_reads\tpred_cost_norm\tpred_cost_reads\tgroup"],
        )
        info_empty = s3_partitioner.run_partitioner(str(tmp_path), n_mappers=3)
        captured = capsys.readouterr()
        assert "WARNING:" in captured.err
        assert info_empty["total_reads"] == 0
        assert info_empty["adaptive"]["loads"] == [0, 0, 0]

    def test_scale_aware_bucket_group_labels(self):
        # 2 mappers -> ideal is 50%: balanced 50% must be Medium (not hardcoded Heavy > 20%)
        assert s3_partitioner.classify_bucket_group(50.0, n_mappers=2, total_reads=1000) == "Medium"
        assert s3_partitioner.classify_bucket_group(65.0, n_mappers=2, total_reads=1000) == "Heavy"
        assert s3_partitioner.classify_bucket_group(35.0, n_mappers=2, total_reads=1000) == "Light"

        # 12 mappers -> ideal is 8.33%: balanced 8.33% must be Medium (not hardcoded Light <= 10%)
        assert s3_partitioner.classify_bucket_group(8.33, n_mappers=12, total_reads=12000) == "Medium"
        assert s3_partitioner.classify_bucket_group(11.0, n_mappers=12, total_reads=12000) == "Heavy"
        assert s3_partitioner.classify_bucket_group(5.0, n_mappers=12, total_reads=12000) == "Light"

    def test_validation_guards_unicode_digit_and_exact_pct_boundary(self, tmp_path):
        # Unicode superscript digits must not raise ValueError in karyotype_sort_key
        assert s3_partitioner.karyotype_sort_key("chr²") == (3, 0, "chr²")
        assert s3_partitioner.karyotype_sort_key("²") == (3, 0, "²")

        # Missing required columns in cost_pred.tsv
        write_lines(tmp_path / "cost_pred.tsv", ["chrom\tmapped_reads", "1\t100"])
        with pytest.raises(ValueError, match="missing required columns"):
            s3_partitioner.run_partitioner(str(tmp_path), n_mappers=2)

        # Negative counts guard in cost_pred.tsv
        write_lines(
            tmp_path / "cost_pred.tsv",
            ["chrom\tmapped_reads\tpred_cost_reads", "1\t-5\t100"],
        )
        with pytest.raises(ValueError, match="negative"):
            s3_partitioner.run_partitioner(str(tmp_path), n_mappers=2)

        # Invalid base_profile.tsv (missing chrom) and negative length_bp guard
        write_lines(
            tmp_path / "cost_pred.tsv",
            ["chrom\tmapped_reads\tpred_cost_reads", "1\t100\t100"],
        )
        write_lines(tmp_path / "base_profile.tsv", ["bad_col\tlength_bp", "1\t1000"])
        with pytest.raises(ValueError, match="missing required columns"):
            s3_partitioner.run_partitioner(str(tmp_path), n_mappers=2)

        write_lines(tmp_path / "base_profile.tsv", ["chrom\tlength_bp", "1\t-10"])
        with pytest.raises(ValueError, match="negative length_bp"):
            s3_partitioner.run_partitioner(str(tmp_path), n_mappers=2)

        # Exact unrounded pct passed to classify_bucket_group:
        # 6 mappers -> ideal = 16.6666..., 0.85*ideal = 14.16666...
        # Load 14166 / 100000 = 14.166% (< 14.16666% -> Light), even though round(14.166, 2) == 14.17 (>= 14.16666%!)
        (tmp_path / "base_profile.tsv").unlink()
        write_lines(
            tmp_path / "cost_pred.tsv",
            [
                "chrom\tmapped_reads\tpred_cost_reads",
                "c1\t18000\t18000",
                "c2\t17000\t17000",
                "c3\t17000\t17000",
                "c4\t17000\t17000",
                "c5\t16834\t16834",
                "c6\t14166\t14166",
            ],
        )
        s3_partitioner.run_partitioner(str(tmp_path), n_mappers=6)
        with open(tmp_path / "partition.tsv", "r", encoding="utf-8") as f:
            part_rows = list(csv.DictReader(f, delimiter="\t"))
        c6_row = [r for r in part_rows if r["chromosomes"] == "c6"][0]
        assert float(c6_row["load_pct"]) == 14.17
        assert c6_row["group_label"] == "Light"

    def test_uniform_bp_baseline_excess_sf_signed_imbalance_and_pred_cost_export(self, tmp_path):
        # Skewed chromosome lengths: chr1=300kb (300 reads), chr2..4=100kb (100 reads each)
        # Sequential chrom-count (2 mappers): [chr1+chr2=400, chr3+chr4=200] -> SF = 400/300 = 1.3333
        # Uniform-BP static (2 mappers): [chr1=300kb -> 300 reads, chr2+3+4=300kb -> 300 reads] -> SF = 1.0
        # Adaptive LPT (2 mappers): [chr1=300, chr2+3+4=300] -> SF = 1.0 -> excess SF reduction = 100.0%
        write_lines(
            tmp_path / "base_profile.tsv",
            [
                "chrom\tlength_bp\tmapped_reads",
                "1\t300000\t300",
                "2\t100000\t100",
                "3\t100000\t100",
                "4\t100000\t100",
            ],
        )
        write_lines(
            tmp_path / "cost_pred.tsv",
            [
                "chrom\tmapped_reads\tpred_cost_norm\tpred_cost_reads\tgroup",
                "1\t300\t1.0\t310\tHeavy",
                "2\t100\t0.0\t105\tMedium",
                "3\t100\t0.0\t100\tLight",
                "4\t100\t0.0\t95\tLight",
            ],
        )
        info = s3_partitioner.run_partitioner(str(tmp_path), n_mappers=2)
        sb = info["static_baseline"]
        assert sb["loads"] == [400, 200]
        assert sb["static_uniform_bp_loads"] == [300, 300]
        assert sb["static_uniform_bp_sf"] == 1.0
        assert sb["static_uniform_bp_imbalance_pct"] == 0.0
        assert info["improvement"]["excess_sf_reduction_pct"] == 100.0

        # Check partition.tsv exports BOTH pred_cost_reads and total_reads
        with open(tmp_path / "partition.tsv", "r", encoding="utf-8") as f:
            reader = csv.DictReader(f, delimiter="\t")
            assert "pred_cost_reads" in reader.fieldnames
            assert "total_reads" in reader.fieldnames
            part_rows = list(reader)
        assert sum(int(r["pred_cost_reads"]) for r in part_rows) == 310 + 105 + 100 + 95
        assert sum(int(r["total_reads"]) for r in part_rows) == 600

        # Test signed imbalance_reduction_pct when static_imb == 0 and adaptive worsens balance:
        # Static karyotype [1(100)+2(500)=600, 3(500)+4(100)=600] -> static_imb = 0, static_sf = 1.0
        # Bad predictions cause adaptive loads [200, 1000] -> imbalance = 133.33% -> imb_red = -133.33
        d_neg = tmp_path / "neg_imb"
        d_neg.mkdir()
        write_lines(
            d_neg / "cost_pred.tsv",
            [
                "chrom\tmapped_reads\tpred_cost_reads",
                "1\t100\t100",
                "2\t500\t90",
                "3\t500\t80",
                "4\t100\t70",
            ],
        )
        info_neg = s3_partitioner.run_partitioner(str(d_neg), n_mappers=2)
        assert info_neg["static_baseline"]["imbalance_pct"] == 0.0
        assert info_neg["improvement"]["excess_sf_reduction_pct"] == 0.0
        assert info_neg["improvement"]["imbalance_reduction_pct"] == -round(
            info_neg["adaptive"]["imbalance_pct"], 2
        )
        assert info_neg["improvement"]["imbalance_reduction_pct"] < 0


# ---------------------------------------------------------------------------
# Stage 1.4: s4_hlpt_scheduler
# ---------------------------------------------------------------------------

class TestS4HlptScheduler:
    def test_heterogeneous_cluster_speedup(self, tmp_path):
        write_lines(
            tmp_path / "partition.tsv",
            [
                "mapper_id\tchromosomes\ttotal_reads\tload_pct\tgroup_label",
                "mapper_1\t1,10\t100000\t16.67\tMedium",
                "mapper_2\t2,11\t100000\t16.67\tMedium",
                "mapper_3\t3,12\t100000\t16.67\tMedium",
                "mapper_4\t4,13\t100000\t16.67\tMedium",
                "mapper_5\t5,14\t100000\t16.67\tMedium",
                "mapper_6\t6,15\t100000\t16.67\tMedium",
            ],
        )
        # Fast node is 4x faster than slow node
        write_lines(
            tmp_path / "nodes.tsv",
            [
                "node\tcores\tram_mb\tdisk_gb\tspeed_score",
                "fast-worker\t8\t16384\t200\t128.0",
                "slow-worker\t2\t4096\t200\t8.0",
            ],
        )
        with open(tmp_path / "balance.json", "w", encoding="utf-8") as f:
            json.dump(
                {
                    "adaptive": {"straggler_factor": 1.0},
                    "static_baseline": {"straggler_factor": 2.5},
                    "improvement": {"imbalance_reduction_pct": 95.0},
                },
                f,
            )

        res = s4_hlpt_scheduler.run_scheduler(str(tmp_path))
        assert res["comparison"]["speedup"] > 1.5
        assert res["hlpt_scheduling"]["makespan"] < res["static_scheduling"]["makespan"]
        # Fast worker should take far more partitions than slow worker
        by_node = {n["name"]: n for n in res["nodes"]}
        assert len(by_node["fast-worker"]["assigned_partitions"]) > len(
            by_node["slow-worker"]["assigned_partitions"]
        )

    def test_zero_score_empty_nodes_and_missing_column_guards(self, tmp_path):
        with pytest.raises(ValueError, match="empty node list"):
            s4_hlpt_scheduler.hlpt_schedule([{"mapper": "m1", "reads": 100}], [])

        with pytest.raises(ValueError, match="non-positive speed_score"):
            s4_hlpt_scheduler.hlpt_schedule(
                [{"mapper": "m1", "reads": 100}],
                [{"name": "bad-node", "score": 0.0}],
            )

        with pytest.raises(ValueError, match="non-positive speed_score"):
            s4_hlpt_scheduler.hlpt_schedule(
                [{"mapper": "m1", "reads": 100}],
                [{"name": "neg-node", "score": -4.0}],
            )

        # Empty partitions is allowed cleanly
        loads, tasks = s4_hlpt_scheduler.hlpt_schedule([], [{"name": "w1", "score": 8.0}])
        assert loads == [0.0]
        assert tasks == [[]]

        # Missing required column in nodes.tsv raises ValueError
        write_lines(
            tmp_path / "partition.tsv",
            ["mapper_id\tchromosomes\ttotal_reads\tload_pct\tgroup_label", "m1\t1\t100\t100.0\tMedium"],
        )
        write_lines(tmp_path / "nodes.tsv", ["node\tcores\tram_mb", "w1\t2\t4096"])
        with pytest.raises(ValueError, match="missing required columns"):
            s4_hlpt_scheduler.run_scheduler(str(tmp_path))

    def test_linear_speed_score_reads_per_sec_and_recompute_speed(self, tmp_path):
        # Linear scaling with cores (constant 2 GiB/core): 2c/4G -> 1.7, 4c/8G -> 3.4, 8c/16G -> 6.8
        s2 = s4_hlpt_scheduler.compute_speed_score(2, 4096)
        s4 = s4_hlpt_scheduler.compute_speed_score(4, 8192)
        s8 = s4_hlpt_scheduler.compute_speed_score(8, 16384)
        assert s2 == 1.7
        assert s4 == pytest.approx(2.0 * s2)
        assert s8 == pytest.approx(4.0 * s2)
        # RAM bonus caps at 4 GiB/core
        assert s4_hlpt_scheduler.compute_speed_score(4, 16384) == 4.0
        assert s4_hlpt_scheduler.compute_speed_score(4, 65536) == 4.0
        with pytest.raises(ValueError):
            s4_hlpt_scheduler.compute_speed_score(0, 4096)
        with pytest.raises(ValueError):
            s4_hlpt_scheduler.compute_speed_score(2, float("nan"))

        # reads_per_sec column takes precedence directly
        d_rps = tmp_path / "rps"
        d_rps.mkdir()
        write_lines(
            d_rps / "partition.tsv",
            [
                "mapper_id\tchromosomes\tpred_cost_reads\ttotal_reads\tload_pct\tgroup_label",
                "m1\t1\t10000\t10000\t50.0\tMedium",
                "m2\t2\t10000\t10000\t50.0\tMedium",
            ],
        )
        write_lines(
            d_rps / "nodes.tsv",
            [
                "node\tcores\tram_mb\treads_per_sec",
                "w1\t2\t4096\t50.0",
                "w2\t2\t4096\t10.0",
            ],
        )
        res_rps = s4_hlpt_scheduler.run_scheduler(str(d_rps))
        by_node = {n["name"]: n for n in res_rps["nodes"]}
        assert by_node["w1"]["speed_score"] == 50.0
        assert by_node["w2"]["speed_score"] == 10.0
        assert res_rps["speed_sources"] == ["reads_per_sec"]

        # --recompute-speed overrides legacy quadratic speed_score with linear model
        d_rec = tmp_path / "recompute"
        d_rec.mkdir()
        write_lines(
            d_rec / "partition.tsv",
            [
                "mapper_id\tchromosomes\ttotal_reads\tload_pct\tgroup_label",
                "m1\t1\t10000\t100.0\tMedium",
            ],
        )
        write_lines(
            d_rec / "nodes.tsv",
            [
                "node\tcores\tram_mb\tspeed_score",
                "fast\t8\t16384\t128.0",
                "slow\t2\t4096\t8.0",
            ],
        )
        res_rec = s4_hlpt_scheduler.run_scheduler(str(d_rec), recompute_speed=True)
        by_rec = {n["name"]: n for n in res_rec["nodes"]}
        assert by_rec["fast"]["speed_score"] == 6.8
        assert by_rec["slow"]["speed_score"] == 1.7

    def test_pred_cost_scheduling_unsorted_round_robin_and_none_idle_node(self, tmp_path):
        # 2 partitions, 3 nodes listed in UNSORTED order [slow, fast, idle]
        # m1 has high pred_cost (9000) but low actual (1000); m2 has low pred (1000) but high actual (9000)
        write_lines(
            tmp_path / "partition.tsv",
            [
                "mapper_id\tchromosomes\tpred_cost_reads\ttotal_reads\tload_pct\tgroup_label",
                "m1\t1\t9000\t1000\t10.0\tLight",
                "m2\t2\t1000\t9000\t90.0\tHeavy",
            ],
        )
        write_lines(
            tmp_path / "nodes.tsv",
            [
                "node\tcores\tram_mb\tspeed_score",
                "slow-node\t2\t4096\t1.0",
                "fast-node\t8\t16384\t10.0",
                "tiny-idle\t1\t1024\t0.5",
            ],
        )

        res = s4_hlpt_scheduler.run_scheduler(str(tmp_path))
        assert res["scheduling_cost_source"] == "pred_cost_reads"
        assert res["evaluation_metric_source"] == "total_reads"
        assert res["static_scheduling"]["baseline_order"] == "original_file_order_round_robin"

        # Unsorted round-robin assigns m1(1000) -> slow-node(1.0) => 1.0,
        # m2(9000) -> fast-node(10.0) => 0.9, tiny-idle => 0.0 -> static makespan = 1.0
        assert res["static_scheduling"]["node_times"] == [1.0, 0.9, 0.0]
        assert res["static_scheduling"]["makespan"] == 1.0

        # HLPT schedules on pred_cost_reads:
        # m1(pred 9000) -> fast-node(10.0) [pred_time=0.9]
        # m2(pred 1000) -> fast-node(10.0) [pred_time=1.0] vs slow-node(1.0) [pred_time=1.0], tie -> faster fast-node!
        # So fast-node gets both m1 and m2; slow-node and tiny-idle are idle ("NONE" in schedule.tsv)!
        by_node = {n["name"]: n for n in res["nodes"]}
        assert by_node["fast-node"]["assigned_partitions"] == ["m1", "m2"]
        assert by_node["slow-node"]["assigned_partitions"] == []
        assert by_node["tiny-idle"]["assigned_partitions"] == []
        assert res["hlpt_scheduling"]["predicted_makespan"] == 1.0
        assert res["hlpt_scheduling"]["makespan"] == 1.0

        with open(tmp_path / "schedule.tsv", "r", encoding="utf-8") as f:
            sched_rows = {r["node"]: r for r in csv.DictReader(f, delimiter="\t")}
        assert sched_rows["fast-node"]["partitions"] == "m1,m2"
        assert sched_rows["slow-node"]["partitions"] == "NONE"
        assert sched_rows["tiny-idle"]["partitions"] == "NONE"


# ---------------------------------------------------------------------------
# Stage 1.6: s6_verify
# ---------------------------------------------------------------------------

class TestS6Verify:
    def _setup_dirs(self, tmp_path):
        loc = tmp_path / "loc"
        meta = tmp_path / "meta"
        ver = tmp_path / "ver"
        rec = tmp_path / "rec"
        for d in (loc, meta, ver, rec):
            d.mkdir(parents=True, exist_ok=True)
        return loc, meta, ver, rec

    def _run_cli(self, loc, meta, ver, rec, extra_args=None):
        cmd = [
            sys.executable,
            str(PHASE1_SRC / "s6_verify.py"),
            "--loc", str(loc),
            "--meta", str(meta),
            "--ver", str(ver),
            "--rec", str(rec),
        ]
        if extra_args:
            cmd.extend(extra_args)
        return subprocess.run(cmd, capture_output=True, text=True, check=False)

    def test_check_invariants_complete_base_profiler(self):
        # Valid row with 1 deletion and 1 insertion:
        # base_cov = M(6) + X(2) + D(1) + I(1) = 10; aligned_cov = 6+2+1 = 9
        # atcg = A(3)+T(2)+C(2)+G(2) = 9 <= base_cov - D (9); gc_pct = 4/9*100 = 44.44
        valid = ["10", "3", "2", "2", "2", "6", "2", "1", "1", "1", "2", "3", "4", "9", "44.44"]
        assert s6_verify.check_invariants(valid) is True

        # base_cov == 0 fails
        zero_bc = ["0", "0", "0", "0", "0", "0", "0", "0", "0", "0", "0", "0", "0", "0", "0.0"]
        assert s6_verify.check_invariants(zero_bc) is False

        # Negative count fails
        neg = list(valid)
        neg[1] = "-1"
        assert s6_verify.check_invariants(neg) is False

        # CIGAR sum mismatch fails
        bad_cig = list(valid)
        bad_cig[5] = "5"
        assert s6_verify.check_invariants(bad_cig) is False

        # Quality sum mismatch fails
        bad_q = list(valid)
        bad_q[9] = "0"
        assert s6_verify.check_invariants(bad_q) is False

        # A+T+C+G > base_cov - D fails (10 > 9)
        bad_atcg = list(valid)
        bad_atcg[1] = "4"  # 4+2+2+2 = 10 > 10 - 1
        assert s6_verify.check_invariants(bad_atcg) is False

        # aligned_cov != M+X+D fails
        bad_ac = list(valid)
        bad_ac[13] = "10"
        assert s6_verify.check_invariants(bad_ac) is False

        # gc_pct off by > 0.02 fails
        bad_gc = list(valid)
        bad_gc[14] = "44.50"
        assert s6_verify.check_invariants(bad_gc) is False

        # All-N bases (atcg == 0): gc_pct must be 0.0
        all_n = ["5", "0", "0", "0", "0", "5", "0", "0", "0", "0", "0", "0", "5", "5", "0.0"]
        assert s6_verify.check_invariants(all_n) is True
        all_n_bad_gc = list(all_n)
        all_n_bad_gc[14] = "1.0"
        assert s6_verify.check_invariants(all_n_bad_gc) is False

    def test_strict_cli_passes_on_clean_inputs_with_ground_truth(self, tmp_path):
        loc, meta, ver, rec = self._setup_dirs(tmp_path)
        rows = [
            make_bp_row("1", 100, "S1", a=4, t=3, c=2, g=1, m=8, x=2, d=0, ins=0, q0=1, q1=2, q2=3, q3=4),
            make_bp_row("1", 101, "S1", a=2, t=2, c=3, g=3, m=9, x=1, d=0, ins=0, q0=0, q1=1, q2=4, q3=5),
        ]
        write_lines(ver / "static_all.tsv", rows)
        write_lines(ver / "adaptive_all.tsv", rows)
        write_lines(ver / "mpileup_gt.tsv", ["1\t100\t10", "1\t101\t10"])

        proc = self._run_cli(loc, meta, ver, rec)
        assert proc.returncode == 0, proc.stderr
        with open(rec / "p1_match_report.json", "r", encoding="utf-8") as f:
            rep = json.load(f)
        assert rep["verification_passed"] is True
        assert rep["failure_reasons"] == []
        assert rep["samtools_mpileup_ground_truth"]["concordance_pct"] == 100.0

    @pytest.mark.parametrize(
        "scenario,expected_reason",
        [
            ("sha_mismatch", "sha256_mismatch"),
            ("invariant_fail", "invariant_failure"),
            ("unsorted", "unsorted=1"),
            ("duplicate", "duplicates=1"),
            ("malformed", "malformed=1"),
            ("empty", "empty_output"),
            ("gt_mismatch", "ground_truth_mismatch"),
        ],
    )
    def test_strict_cli_exits_nonzero_on_every_failure_mode(self, tmp_path, scenario, expected_reason):
        loc, meta, ver, rec = self._setup_dirs(tmp_path)
        r1 = make_bp_row("1", 100, "S1")
        r2 = make_bp_row("1", 200, "S1")

        if scenario == "sha_mismatch":
            write_lines(ver / "static_all.tsv", [r1, r2])
            write_lines(ver / "adaptive_all.tsv", [r1, make_bp_row("1", 200, "S1", m=7, x=3)])
        elif scenario == "invariant_fail":
            bad = make_bp_row("1", 100, "S1", aligned_cov=99)
            write_lines(ver / "static_all.tsv", [bad])
            write_lines(ver / "adaptive_all.tsv", [bad])
        elif scenario == "unsorted":
            write_lines(ver / "static_all.tsv", [r2, r1])
            write_lines(ver / "adaptive_all.tsv", [r2, r1])
        elif scenario == "duplicate":
            write_lines(ver / "static_all.tsv", [r1, r1])
            write_lines(ver / "adaptive_all.tsv", [r1, r1])
        elif scenario == "malformed":
            write_lines(ver / "static_all.tsv", [r1, "bad\tline"])
            write_lines(ver / "adaptive_all.tsv", [r1, "bad\tline"])
        elif scenario == "empty":
            write_lines(ver / "static_all.tsv", [])
            write_lines(ver / "adaptive_all.tsv", [])
        elif scenario == "gt_mismatch":
            write_lines(ver / "static_all.tsv", [r1])
            write_lines(ver / "adaptive_all.tsv", [r1])
            write_lines(ver / "mpileup_gt.tsv", ["1\t100\t99"])

        proc = self._run_cli(loc, meta, ver, rec)
        assert proc.returncode == 1
        with open(rec / "p1_match_report.json", "r", encoding="utf-8") as f:
            rep = json.load(f)
        assert rep["verification_passed"] is False
        assert any(expected_reason in r for r in rep["failure_reasons"]), rep["failure_reasons"]

        # Verify --no-strict returns 0 while still reporting failure
        proc_nostrict = self._run_cli(loc, meta, ver, rec, extra_args=["--no-strict"])
        assert proc_nostrict.returncode == 0

    def test_multisample_windowing_depths_mismatch_denominator_and_gt_aggregation(self, tmp_path):
        loc, meta, ver, rec = self._setup_dirs(tmp_path)
        # Two samples at the SAME genomic position (1, 100) with deletions:
        # S1: M=6, X=2, D=2 -> base_cov=10, aligned_cov=10, M+X=8, mismatch_rate = 2/8*100 = 25.0%
        #     (old buggy denominator aligned_cov=10 would have given 20.0%!)
        # S2: M=4, X=0, D=1 -> base_cov=5, aligned_cov=5, M+X=4, mismatch_rate = 0.0%
        # Combined mpileup depth at (1, 100) = 10 + 5 = 15
        rows = [
            make_bp_row("1", 100, "S1", a=4, t=2, c=1, g=1, m=6, x=2, d=2, ins=0, q0=0, q1=2, q2=4, q3=4),
            make_bp_row("1", 100, "S2", a=2, t=1, c=1, g=0, m=4, x=0, d=1, ins=0, q0=0, q1=1, q2=2, q3=2),
        ]
        write_lines(ver / "static_all.tsv", rows)
        write_lines(ver / "adaptive_all.tsv", rows)
        write_lines(ver / "mpileup_gt.tsv", ["1\t100\t15"])

        passed, rep = s6_verify.run_verification(str(loc), str(meta), str(ver), str(rec), strict=True)
        assert passed is True, rep["failure_reasons"]
        assert rep["samtools_mpileup_ground_truth"]["positions_checked"] == 1
        assert rep["samtools_mpileup_ground_truth"]["exact_coverage_matches"] == 1

        with open(rec / "window_analytics_10kb.tsv", "r", encoding="utf-8") as f:
            win_rows = list(csv.DictReader(f, delimiter="\t"))
        assert len(win_rows) == 2
        by_sample = {r["sample_id"]: r for r in win_rows}

        assert float(by_sample["S1"]["window_mean_depth"]) == round(10 / 10000.0, 3)
        assert float(by_sample["S1"]["covered_mean_depth"]) == 10.0
        assert float(by_sample["S1"]["mismatch_rate_pct"]) == 25.0

        assert float(by_sample["S2"]["window_mean_depth"]) == round(5 / 10000.0, 3)
        assert float(by_sample["S2"]["covered_mean_depth"]) == 5.0
        assert float(by_sample["S2"]["mismatch_rate_pct"]) == 0.0

    def test_mr_timings_preserves_existing_mode(self, tmp_path):
        meta = tmp_path / "meta"
        meta.mkdir()
        stat = {"wall_clock_sec": 140.0, "reducer_straggler_factor": 1.5, "reducer_cv_pct": 30.0, "reducer_part_bytes": [10, 20]}
        adap = {"wall_clock_sec": 120.0, "reducer_straggler_factor": 1.1, "reducer_cv_pct": 8.0, "reducer_part_bytes": [15, 15]}
        with open(meta / "stat_timing.json", "w", encoding="utf-8") as f:
            json.dump(stat, f)
        with open(meta / "adap_timing.json", "w", encoding="utf-8") as f:
            json.dump(adap, f)
        with open(meta / "mr_timings.json", "w", encoding="utf-8") as f:
            json.dump({"mode": "bench"}, f)

        merged = s6_verify.load_or_merge_mr_timings(str(meta))
        assert merged["mode"] == "bench"
        assert merged["speedup"] == round(140.0 / 120.0, 4)

    def test_strict_missing_or_empty_gt_fails_unless_allow_missing_gt(self, tmp_path):
        loc, meta, ver, rec = self._setup_dirs(tmp_path)
        rows = [make_bp_row("1", 100, "S1")]
        write_lines(ver / "static_all.tsv", rows)
        write_lines(ver / "adaptive_all.tsv", rows)

        # Missing mpileup_gt.tsv -> strict mode MUST fail (exit 1)
        proc_missing = self._run_cli(loc, meta, ver, rec)
        assert proc_missing.returncode == 1
        with open(rec / "p1_match_report.json", "r", encoding="utf-8") as f:
            rep = json.load(f)
        assert rep["verification_passed"] is False
        assert any("ground_truth_missing" in r for r in rep["failure_reasons"])

        # Explicit --allow-missing-gt allows missing GT even in strict mode
        proc_allowed = self._run_cli(loc, meta, ver, rec, extra_args=["--allow-missing-gt"])
        assert proc_allowed.returncode == 0, proc_allowed.stderr
        with open(rec / "p1_match_report.json", "r", encoding="utf-8") as f:
            rep_ok = json.load(f)
        assert rep_ok["verification_passed"] is True

        # Empty mpileup_gt.tsv (0 bytes) -> strict mode fails with ground_truth_empty
        (ver / "mpileup_gt.tsv").write_text("", encoding="utf-8")
        proc_empty = self._run_cli(loc, meta, ver, rec)
        assert proc_empty.returncode == 1
        with open(rec / "p1_match_report.json", "r", encoding="utf-8") as f:
            rep_empty = json.load(f)
        assert rep_empty["verification_passed"] is False
        assert any("ground_truth_empty" in r for r in rep_empty["failure_reasons"])

    def test_mr_timings_metadata_mismatch_fresh_mode_and_partial_print(self, tmp_path):
        loc, meta, ver, rec = self._setup_dirs(tmp_path)
        rows = [make_bp_row("1", 100, "S1")]
        write_lines(ver / "static_all.tsv", rows)
        write_lines(ver / "adaptive_all.tsv", rows)
        write_lines(ver / "mpileup_gt.tsv", ["1\t100\t10"])

        # Case 1: Fresh stat/adap mode ("bench") MUST NOT be overwritten by stale mr_timings.json ("22")
        stat = {"mode": "bench", "n_maps": 8, "n_reds": 4, "sample_id": "S1", "wall_clock_sec": 100.0, "reducer_straggler_factor": 1.4}
        adap = {"mode": "bench", "n_maps": 8, "n_reds": 4, "sample_id": "S1", "wall_clock_sec": 50.0, "reducer_straggler_factor": 1.05}
        (meta / "stat_timing.json").write_text(json.dumps(stat), encoding="utf-8")
        (meta / "adap_timing.json").write_text(json.dumps(adap), encoding="utf-8")
        (meta / "mr_timings.json").write_text(json.dumps({"mode": "22"}), encoding="utf-8")

        merged = s6_verify.load_or_merge_mr_timings(str(meta))
        assert merged["mode"] == "bench"
        assert merged["metadata_mismatch"] is False
        assert merged["speedup"] == 2.0

        # Case 2: Metadata mismatch (different sample_id / n_reds) refuses merge and records metadata_mismatch=True
        adap_bad = dict(adap, n_reds=8, sample_id="S2")
        (meta / "adap_timing.json").write_text(json.dumps(adap_bad), encoding="utf-8")
        refused = s6_verify.load_or_merge_mr_timings(str(meta))
        assert refused["metadata_mismatch"] is True
        assert any("n_reds" in m for m in refused["mismatch_details"])
        assert any("sample_id" in m for m in refused["mismatch_details"])

        # Case 3: Partial mr_timings.json (missing nested keys) must never raise KeyError in summary report
        (meta / "stat_timing.json").unlink()
        (meta / "adap_timing.json").unlink()
        (meta / "mr_timings.json").write_text(json.dumps({"mode": "partial_only"}), encoding="utf-8")
        passed, _ = s6_verify.run_verification(str(loc), str(meta), str(ver), str(rec), strict=True)
        assert passed is True

    def test_max_window_depth_ucsc_chr1_streaming_flush_and_6col_gt_rejection(self, tmp_path):
        loc, meta, ver, rec = self._setup_dirs(tmp_path)
        # 10 distinct 10-kb windows across 2 samples on UCSC "chr1" inside 2100kb..3100kb CNV query region:
        # Each window has 1 covered base -> covered_mean_depth == aligned_cov (10 or 50),
        # while window_mean_depth == aligned_cov / 10000 (0.001 or 0.005).
        rows = []
        gt_rows = []
        for idx in range(10):
            pos = 2100005 + idx * 10000
            depth_s1 = 50 if idx == 5 else 10
            rows.append(
                make_bp_row(
                    "chr1", pos, "S1",
                    a=depth_s1, t=0, c=0, g=0,
                    m=depth_s1, x=0, d=0, ins=0,
                    q0=0, q1=0, q2=0, q3=depth_s1,
                )
            )
            rows.append(
                make_bp_row(
                    "chr1", pos, "S2",
                    a=10, t=0, c=0, g=0,
                    m=10, x=0, d=0, ins=0,
                    q0=0, q1=0, q2=0, q3=10,
                )
            )
            gt_rows.append(f"chr1\t{pos}\t{depth_s1 + 10}")

        write_lines(ver / "static_all.tsv", rows)
        write_lines(ver / "adaptive_all.tsv", rows)
        write_lines(ver / "mpileup_gt.tsv", gt_rows)

        # Also plant Stage 1.1 sampling_info.json and Stage 1.4 results.json in meta
        (meta / "sampling_info.json").write_text(
            json.dumps({"total_mapped_reads": 1000, "coverage_probe_ok": True}), encoding="utf-8"
        )
        (meta / "results.json").write_text(
            json.dumps({"comparison": {"speedup": 1.42}}), encoding="utf-8"
        )

        passed, rep = s6_verify.run_verification(str(loc), str(meta), str(ver), str(rec), strict=True)
        assert passed is True, rep["failure_reasons"]

        # UCSC "chr1" accepted & max_window_depth uses w[2] (window_mean_depth=0.005, NOT covered_mean_depth=50.0!)
        cnv = rep["cnv_window_query_1_2100kb_3100kb"]
        assert cnv["windows_evaluated"] == 20
        assert cnv["max_window_depth"] == round(50 / 10000.0, 3)
        assert cnv["max_covered_depth"] == 50.0

        # True O(S) streaming window flushing: 20 windows written, peak active bins == 2 (not 20!)
        assert rep["window_streaming_stats"]["windows_written"] == 20
        assert rep["window_streaming_stats"]["max_active_bins"] == 2

        # p1_final_summary.json includes Stage 1.1 + Stage 1.4 + GenoBalance branding (zero single-paper/person text)
        summary_text = (rec / "p1_final_summary.json").read_text(encoding="utf-8")
        report_text = (rec / "p1_final_report.txt").read_text(encoding="utf-8")
        summary = json.loads(summary_text)
        assert summary["stage_1_1_sampling"]["total_mapped_reads"] == 1000
        assert summary["stage_1_4_hlpt_scheduling"]["comparison"]["speedup"] == 1.42
        assert "GenoBalance" in summary["project"]
        assert "GenoBalance" in report_text or "GENOBALANCE" in report_text
        for forbidden in ("Samaddar", "samaddar", "Anas"):
            assert forbidden not in summary_text
            assert forbidden not in report_text

        # Raw 6-column samtools mpileup line must be rejected as malformed by iter_gt()
        write_lines(ver / "mpileup_gt.tsv", ["chr1\t2100005\tN\t60\t....\tIIII"])
        gt_stats = s6_verify._new_stream_stats()
        parsed_gt = list(s6_verify.iter_gt(str(ver / "mpileup_gt.tsv"), gt_stats))
        assert parsed_gt == []
        assert gt_stats["malformed"] == 1


# ---------------------------------------------------------------------------
# Stage 1.6: s6_parquet
# ---------------------------------------------------------------------------

class TestS6Parquet:
    def test_na_sample_id_preserved_and_empty_tsv_handled_with_pandas(self, tmp_path):
        tsv = tmp_path / "adaptive_all.tsv"
        write_lines(
            tsv,
            [
                make_bp_row("1", 100, "NA"),
                make_bp_row("1", 101, "NULL"),
                make_bp_row("1", 102, "NA12878"),
            ],
        )
        chunks = list(s6_parquet.iter_tsv_chunks(str(tsv), chunksize=10))
        assert len(chunks) == 1
        df = chunks[0]
        assert list(df["sample_id"]) == ["NA", "NULL", "NA12878"]
        assert df["sample_id"].isna().sum() == 0
        assert str(df["gc_pct"].dtype) == "float64"

        # Embedded quote in sample_id must not swallow following rows (quoting=csv.QUOTE_NONE)
        quote_tsv = tmp_path / "quote.tsv"
        write_lines(
            quote_tsv,
            [
                make_bp_row("1", 100, '"S1'),
                make_bp_row("1", 101, "S2"),
            ],
        )
        q_chunks = list(s6_parquet.iter_tsv_chunks(str(quote_tsv), chunksize=10))
        assert len(q_chunks[0]) == 2
        assert list(q_chunks[0]["sample_id"]) == ['"S1', "S2"]

        # >18-column row must not silently shift column 0 into index (index_col=False)
        extra_tsv = tmp_path / "extra.tsv"
        write_lines(extra_tsv, [make_bp_row("chr7", 555, "S1") + "\tTRAILING_EXTRA"])
        e_chunks = list(s6_parquet.iter_tsv_chunks(str(extra_tsv), chunksize=10))
        assert list(e_chunks[0]["chrom"]) == ["chr7"]
        assert list(e_chunks[0]["pos"]) == [555]
        assert list(e_chunks[0]["sample_id"]) == ["S1"]

        # Empty 0-row TSV must yield 0 chunks without raising EmptyDataError
        empty_tsv = tmp_path / "empty.tsv"
        empty_tsv.write_text("", encoding="utf-8")
        assert list(s6_parquet.iter_tsv_chunks(str(empty_tsv))) == []

    def test_missing_deps_raises_without_auto_pip_install(self, monkeypatch):
        real_import = builtins.__import__

        def block_pyarrow(name, *args, **kwargs):
            if name == "pyarrow" or name.startswith("pyarrow."):
                raise ImportError("no pyarrow")
            return real_import(name, *args, **kwargs)

        monkeypatch.setattr(builtins, "__import__", block_pyarrow)
        pip_called = []
        monkeypatch.setattr(s6_parquet.subprocess, "check_call", lambda cmd: pip_called.append(cmd))

        with pytest.raises(ImportError, match="--install-deps"):
            s6_parquet.ensure_parquet_deps(install_deps=False)
        assert pip_called == []

    def test_build_parquet_standalone_no_gz_and_empty_file_with_mock_pyarrow(self, tmp_path, monkeypatch):
        import pandas as pd

        ver = tmp_path / "ver"
        repo = tmp_path / "repo"
        rec = tmp_path / "rec"
        ver.mkdir()
        (ver / "adaptive_all.tsv").write_text("", encoding="utf-8")

        written_tables = []
        seen_compressions = []
        seen_schemas = []

        class FakeWriter:
            def __init__(self, path, schema, compression="snappy"):
                self.path = path
                self.schema = schema
                self.compression = compression
                self.closed = False
                seen_compressions.append(compression)
                seen_schemas.append(schema)

            def __enter__(self):
                return self

            def write_table(self, table):
                written_tables.append(table)

            def __exit__(self, exc_type, exc, tb):
                self.closed = True
                if exc_type is None:
                    Path(self.path).write_bytes(b"PAR1FAKEPAR1")
                return False

        fake_pa = SimpleNamespace(
            string=lambda: "string",
            int64=lambda: "int64",
            int32=lambda: "int32",
            float64=lambda: "float64",
            schema=lambda fields: list(fields),
            Table=SimpleNamespace(
                from_pandas=lambda df, schema, preserve_index=False: ("pandas", df),
                from_pydict=lambda data, schema: ("pydict", data),
            ),
        )
        fake_pq = SimpleNamespace(ParquetWriter=FakeWriter)
        monkeypatch.setattr(s6_parquet, "ensure_parquet_deps", lambda install_deps=False: (pd, fake_pa, fake_pq))

        # No .tsv.gz present (standalone run) and 0-row TSV
        info = s6_parquet.build_parquet(str(ver), str(repo), str(rec))
        assert len(written_tables) == 1
        assert written_tables[0][0] == "pydict"
        assert dict(seen_schemas[-1])["gc_pct"] == "float64"
        assert info["gzip_tsv_bytes"] == 0
        assert info["gzip_compression_ratio"] == 0.0
        assert info["parquet_snappy_bytes"] > 0
        assert not (repo / "base_profiler_exact.parquet.tmp").exists()

        # Now test with non-empty TSV + .tsv.gz present + zstd compression -> records zstd & gzip metrics
        write_lines(ver / "adaptive_all.tsv", [make_bp_row("1", 100, "NA")])
        with gzip.open(repo / "base_profiler_exact.tsv.gz", "wb") as gz:
            gz.write(b"header\n" + (ver / "adaptive_all.tsv").read_bytes())

        info2 = s6_parquet.build_parquet(str(ver), str(repo), str(rec), compression="zstd")
        assert seen_compressions[-1] == "zstd"
        assert info2["parquet_compression"] == "zstd"
        assert info2["parquet_zstd_bytes"] > 0
        assert info2["row_count"] == 1
        assert info2["gzip_tsv_bytes"] > 0
        assert "gzip_compression_ratio" in info2
        assert info2["gzip_compression_ratio"] > 0.0

    def test_atomic_tmp_cleanup_and_rowcount_verification(self, tmp_path, monkeypatch):
        import pandas as pd

        ver = tmp_path / "ver"
        repo = tmp_path / "repo"
        rec = tmp_path / "rec"
        ver.mkdir()
        repo.mkdir()
        write_lines(ver / "adaptive_all.tsv", [make_bp_row("1", 100, "S1"), make_bp_row("1", 101, "S1")])
        existing_pq = repo / "base_profiler_exact.parquet"
        existing_pq.write_bytes(b"ORIGINAL_GOOD_PARQUET")

        class FailingWriter:
            def __init__(self, path, schema, compression="snappy"):
                self.path = path

            def __enter__(self):
                Path(self.path).write_bytes(b"PARTIAL_TMP")
                return self

            def write_table(self, table):
                raise IOError("simulated disk write failure")

            def __exit__(self, exc_type, exc, tb):
                return False

        fake_pa = SimpleNamespace(
            string=lambda: "string",
            int64=lambda: "int64",
            int32=lambda: "int32",
            float64=lambda: "float64",
            schema=lambda fields: list(fields),
            Table=SimpleNamespace(
                from_pandas=lambda df, schema, preserve_index=False: df,
                from_pydict=lambda data, schema: data,
            ),
        )
        fake_pq_fail = SimpleNamespace(ParquetWriter=FailingWriter)
        monkeypatch.setattr(
            s6_parquet, "ensure_parquet_deps", lambda install_deps=False: (pd, fake_pa, fake_pq_fail)
        )

        with pytest.raises(IOError, match="simulated disk write failure"):
            s6_parquet.build_parquet(str(ver), str(repo), str(rec))
        assert not (repo / "base_profiler_exact.parquet.tmp").exists()
        assert existing_pq.read_bytes() == b"ORIGINAL_GOOD_PARQUET"

        # Row-count mismatch in ParquetFile metadata aborts atomic swap and cleans up .tmp
        class MismatchWriter:
            def __init__(self, path, schema, compression="snappy"):
                self.path = path

            def __enter__(self):
                return self

            def write_table(self, table):
                pass

            def __exit__(self, exc_type, exc, tb):
                Path(self.path).write_bytes(b"BAD_ROWCOUNT")
                return False

        class FakeParquetFile:
            def __init__(self, path):
                self.metadata = SimpleNamespace(num_rows=999)

        fake_pq_mismatch = SimpleNamespace(ParquetWriter=MismatchWriter, ParquetFile=FakeParquetFile)
        monkeypatch.setattr(
            s6_parquet, "ensure_parquet_deps", lambda install_deps=False: (pd, fake_pa, fake_pq_mismatch)
        )
        with pytest.raises(RuntimeError, match="Parquet row-count mismatch"):
            s6_parquet.build_parquet(str(ver), str(repo), str(rec))
        assert not (repo / "base_profiler_exact.parquet.tmp").exists()
        assert existing_pq.read_bytes() == b"ORIGINAL_GOOD_PARQUET"

        # Unsupported compression raises ValueError
        with pytest.raises(ValueError, match="Unsupported compression"):
            s6_parquet.build_parquet(str(ver), str(repo), str(rec), compression="lz4")

    def test_real_pyarrow_roundtrip_na_and_empty(self, tmp_path):
        pq = pytest.importorskip("pyarrow.parquet")

        ver = tmp_path / "ver"
        repo = tmp_path / "repo"
        rec = tmp_path / "rec"
        ver.mkdir()
        write_lines(ver / "adaptive_all.tsv", [make_bp_row("1", 100, "NA"), make_bp_row("1", 101, "NA12878")])

        s6_parquet.build_parquet(str(ver), str(repo), str(rec))
        table = pq.read_table(repo / "base_profiler_exact.parquet")
        assert table.column("sample_id").to_pylist() == ["NA", "NA12878"]

        # 0-row Parquet round-trip
        (ver / "adaptive_all.tsv").write_text("", encoding="utf-8")
        s6_parquet.build_parquet(str(ver), str(repo), str(rec))
        empty_table = pq.read_table(repo / "base_profiler_exact.parquet")
        assert empty_table.num_rows == 0
        assert empty_table.column_names == s6_parquet.COLS


# ---------------------------------------------------------------------------
# Shell script hygiene checks (LF endings, strict mode, key safety flags)
# ---------------------------------------------------------------------------

class TestShellScripts:
    @pytest.mark.parametrize(
        "rel_path",
        [
            "dl.sh",
            "Phase1/p11.sh",
            "Phase1/p12.sh",
            "Phase1/p13.sh",
            "Phase1/p14.sh",
            "Phase1/p16.sh",
        ],
    )
    def test_strict_mode_and_lf_endings(self, rel_path):
        raw = (REPO_ROOT / rel_path).read_bytes()
        assert b"\r\n" not in raw, f"{rel_path} contains CRLF line endings"
        text = raw.decode("utf-8")
        assert "set -euo pipefail" in text

    def test_script_specific_fixes(self):
        dl = (REPO_ROOT / "dl.sh").read_text(encoding="utf-8")
        assert "pkill" not in dl
        assert 'BAM_URL="${BAM_URL:-' in dl
        assert 'BAI_URL="${BAI_URL:-' in dl
        assert 'DATA_DIR="${DATA_DIR:-' in dl
        assert 'HDFS_INPUT="${HDFS_INPUT:-' in dl

        p11 = (REPO_ROOT / "Phase1" / "p11.sh").read_text(encoding="utf-8")
        assert "-F 0x704 -q 20" in p11
        assert '-@ "$THREADS"' in p11
        assert 'if [ ! -f "$BAI" ]' in p11

        p12 = (REPO_ROOT / "Phase1" / "p12.sh").read_text(encoding="utf-8")
        assert "python3 -m pip" in p12

        p14 = (REPO_ROOT / "Phase1" / "p14.sh").read_text(encoding="utf-8")
        assert "BatchMode=yes" in p14
        assert "ConnectTimeout=5" in p14
        assert "1024.0" in p14
        assert "base_profile.tsv" not in p14
        assert "etc/hadoop/workers" in p14

        p16 = (REPO_ROOT / "Phase1" / "p16.sh").read_text(encoding="utf-8")
        assert "_SUCCESS" in p16
        assert "-k1,1 -k2,2n -k3,3" in p16
        assert "-d 0" in p16
        assert "trap cleanup EXIT" in p16
        assert '|| [ -n "${c:-}" ]' in p16
