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

        with pytest.raises(ValueError):
            s1_sampler.cochran_sample_size(z=0)
        with pytest.raises(ValueError):
            s1_sampler.cochran_sample_size(e=0)
        with pytest.raises(ValueError):
            s1_sampler.cochran_sample_size(p=1.0)
        with pytest.raises(ValueError):
            s1_sampler.cochran_sample_size(population=0)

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
        assert info["pipeline_steps"] == ["MinMaxScaler", "RandomForestRegressor"]
        assert info["r2_cv"] is not None
        assert info["rmse_cv"] is not None
        assert info["rmse_cv_reads"] is not None
        assert info["r2_cv"] > 0.7
        assert info["r2_cv"] <= info["r2_train"]

        with open(tmp_path / "rf_model.pkl", "rb") as f:
            model = pickle.load(f)
        assert hasattr(model, "named_steps")
        assert "scaler" in model.named_steps
        assert "rf" in model.named_steps

    def test_heavy_boundary_fix_when_single_chrom_exceeds_one_third(self):
        # Chrom 1 alone holds 60% (> 1/3) of total reads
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

    def test_fallback_identity_when_sklearn_unavailable(self, tmp_path, monkeypatch, capsys):
        self._write_synthetic_base_profile(tmp_path, n=6)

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

    def test_check_invariants_complete_samaddar_alg3(self):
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

        class FakeWriter:
            def __init__(self, path, schema, compression="snappy"):
                self.path = path
                self.schema = schema
                self.compression = compression
                self.closed = False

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
            float32=lambda: "float32",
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
        assert info["gzip_tsv_bytes"] == 0
        assert info["gzip_compression_ratio"] == 0.0
        assert info["parquet_snappy_bytes"] > 0

        # Now test with non-empty TSV + .tsv.gz present -> records gzip_compression_ratio
        write_lines(ver / "adaptive_all.tsv", [make_bp_row("1", 100, "NA")])
        with gzip.open(repo / "base_profiler_exact.tsv.gz", "wb") as gz:
            gz.write(b"header\n" + (ver / "adaptive_all.tsv").read_bytes())

        info2 = s6_parquet.build_parquet(str(ver), str(repo), str(rec))
        assert info2["gzip_tsv_bytes"] > 0
        assert "gzip_compression_ratio" in info2
        assert info2["gzip_compression_ratio"] > 0.0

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
