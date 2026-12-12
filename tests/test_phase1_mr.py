"""
Comprehensive unit and C-vs-Python parity tests for Phase 1 MapReduce engine:
  - Phase1/mr/split_utils.py
  - Phase1/mr/p1_map.py
  - Phase1/mr/p1_map.c (compiled via gcc -O2 -Wall -Wextra, or fallback C compiler)
  - Phase1/mr/build_mr.sh & Phase1/mr/mr_common.sh
"""

import glob
import json
import os
from pathlib import Path
import shutil
import statistics
import subprocess
import sys

import pytest

REPO_ROOT = Path(__file__).resolve().parents[1]
MR_DIR = REPO_ROOT / "Phase1" / "mr"
if str(MR_DIR) not in sys.path:
    sys.path.insert(0, str(MR_DIR))

import p1_map  # noqa: E402
import split_utils  # noqa: E402


def _make_sam(
    qname="r1",
    flag=0,
    rname="1",
    pos=100,
    mapq=30,
    cigar="10M",
    seq="ACGTACGTAC",
    qual="IIIIIIIIII",
    tags=None,
):
    cols = [qname, str(flag), rname, str(pos), str(mapq), cigar, "*", "0", "0", seq, qual]
    if tags:
        cols.extend(tags)
    return "\t".join(cols) + "\n"


def _assert_exact_coordinate_partition(regions, buckets):
    """Verify buckets contain no inverted intervals, no gaps, and no overlaps."""
    expected_by_chrom = {}
    for c, s, e in regions:
        assert s <= e, f"Invalid input region ({c}, {s}, {e})"
        expected_by_chrom.setdefault(c, []).append((s, e))

    got_by_chrom = {}
    for b_idx, bk in enumerate(buckets):
        for c, s, e in bk:
            assert s <= e, f"Inverted interval in bucket {b_idx}: ({c}, {s}, {e})"
            got_by_chrom.setdefault(c, []).append((s, e))

    assert set(got_by_chrom.keys()) == set(expected_by_chrom.keys())
    for c, exp_intervals in expected_by_chrom.items():
        got_intervals = got_by_chrom[c]
        # Verify strictly disjoint and ordered intervals
        for i in range(1, len(got_intervals)):
            prev_s, prev_e = got_intervals[i - 1]
            cur_s, cur_e = got_intervals[i]
            assert prev_e < cur_s, f"Overlap/out-of-order on {c}: {(prev_s, prev_e)} vs {(cur_s, cur_e)}"
        # Merge contiguous intervals and confirm exact match with input regions
        merged = []
        for s, e in got_intervals:
            if merged and merged[-1][1] + 1 == s:
                merged[-1] = (merged[-1][0], e)
            else:
                merged.append((s, e))
        assert merged == exp_intervals, f"Coverage mismatch on {c}: got {merged}, expected {exp_intervals}"


# ---------------------------------------------------------------------------
# 1. split_utils.py — slice_uniform
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    "regions,k_parts",
    [
        # Exact repro of the former inverted-interval (c, e+1, e) bug
        ([("1", 1, 5), ("2", 1, 34)], 8),
        # Fewer base pairs than buckets
        ([("1", 1, 2)], 5),
        # Exact divisibility
        ([("1", 1, 100)], 4),
        # Single bucket
        ([("1", 1, 5), ("2", 1, 34)], 1),
        # Bench-like multi-region targets
        (
            [
                ("1", 2000000, 3500000),
                ("1", 121000000, 124000000),
                ("20", 1000000, 3500000),
                ("22", 16000000, 18500000),
                ("MT", 1, 16569),
            ],
            8,
        ),
        (
            [
                ("1", 2000000, 3500000),
                ("1", 121000000, 124000000),
                ("20", 1000000, 3500000),
                ("22", 16000000, 18500000),
                ("MT", 1, 16569),
            ],
            4,
        ),
        # Many tiny intervals hitting round(need) == avail boundaries
        ([("1", 1, 1), ("2", 1, 2), ("3", 1, 3), ("4", 1, 4), ("5", 1, 5)], 7),
        # Huge coordinate span (> 10^12 bp)
        ([("1", 1, 2 * 10**12)], 3),
    ],
)
def test_slice_uniform_exact_partition_no_inverted_intervals(regions, k_parts):
    buckets = split_utils.slice_uniform(regions, k_parts)
    assert len(buckets) == k_parts
    _assert_exact_coordinate_partition(regions, buckets)


def test_slice_uniform_invalid_k():
    with pytest.raises(ValueError):
        split_utils.slice_uniform([("1", 1, 10)], 0)


# ---------------------------------------------------------------------------
# 2. split_utils.py — load_worker_speeds & contiguous_prefix_pack
# ---------------------------------------------------------------------------


def test_load_worker_speeds_zero_guard_and_normalization(tmp_path):
    # Missing nodes.tsv -> uniform 1.0
    assert split_utils.load_worker_speeds(str(tmp_path), 4) == [1.0, 1.0, 1.0, 1.0]

    # All-zero slave throughput scores must NOT raise ZeroDivisionError
    nodes = tmp_path / "nodes.tsv"
    nodes.write_text(
        "host\tcpu\tmem\tio\tscore\n"
        "hadoop-master\t4\t8\t100\t1.0\n"
        "hadoop-slave1\t4\t8\t0\t0.0\n"
        "hadoop-slave2\t4\t8\t0\t0.0\n",
        encoding="utf-8",
    )
    assert split_utils.load_worker_speeds(str(tmp_path), 4) == [1.0, 1.0, 1.0, 1.0]

    # Heterogeneous positive scores normalize around mean 1.0
    nodes.write_text(
        "host\tcpu\tmem\tio\tscore\n"
        "hadoop-slave1\t4\t8\t100\t1.0\n"
        "hadoop-slave2\t8\t16\t300\t3.0\n",
        encoding="utf-8",
    )
    speeds = split_utils.load_worker_speeds(str(tmp_path), 4)
    assert speeds == pytest.approx([0.5, 1.5, 0.5, 1.5])


def test_contiguous_prefix_pack_zero_speeds_and_merge():
    bins = [
        ("1", 1, 100, 1000),
        ("1", 101, 200, 1000),
        ("1", 201, 300, 1000),
        ("1", 301, 400, 1000),
        ("2", 1, 100, 1000),
        ("2", 101, 200, 1000),
    ]
    # All-zero speeds must not raise ZeroDivisionError
    buckets, loads = split_utils.contiguous_prefix_pack(bins, 3, speeds=[0.0, 0.0, 0.0])
    assert len(buckets) == 3
    assert sum(loads) == 6000
    _assert_exact_coordinate_partition([("1", 1, 400), ("2", 1, 200)], buckets)

    # Trailing-zero speeds must not raise ZeroDivisionError
    buckets2, loads2 = split_utils.contiguous_prefix_pack(bins, 3, speeds=[2.0, 0.0, 0.0])
    assert sum(loads2) == 6000
    _assert_exact_coordinate_partition([("1", 1, 400), ("2", 1, 200)], buckets2)

    # Heterogeneous weighted packing assigns larger share to faster worker and merges contiguous bins
    buckets3, loads3 = split_utils.contiguous_prefix_pack(bins, 2, speeds=[1.0, 2.0])
    assert loads3[1] > loads3[0]
    assert buckets3[0] == [("1", 1, 200)]
    assert buckets3[1] == [("1", 201, 400), ("2", 1, 200)]


# ---------------------------------------------------------------------------
# 3. split_utils.py — Ensembl & UCSC contig resolution + bedcov -Q 20 fallback
# ---------------------------------------------------------------------------


def test_build_targets_ensembl_and_ucsc_contigs(tmp_path):
    ensembl = {"1": 249250621, "20": 63025520, "22": 51304566, "MT": 16569}
    ucsc = {"chr1": 248956422, "chr20": 64444167, "chr22": 50818468, "chrM": 16569}

    t_ens = split_utils.build_targets("bench", ensembl, str(tmp_path))
    assert [c for c, _, _ in t_ens] == ["1", "1", "20", "22", "MT"]
    assert t_ens[-1] == ("MT", 1, 16569)

    t_ucsc = split_utils.build_targets("bench", ucsc, str(tmp_path))
    assert [c for c, _, _ in t_ucsc] == ["chr1", "chr1", "chr20", "chr22", "chrM"]
    assert t_ucsc[-1] == ("chrM", 1, 16569)

    # Cross-alias single-chromosome mode
    assert split_utils.build_targets("MT", ucsc, str(tmp_path)) == [("chrM", 1, 16569)]
    assert split_utils.build_targets("chr22", ensembl, str(tmp_path)) == [("22", 1, 51304566)]

    with pytest.raises(SystemExit):
        split_utils.build_targets("chrUnknown", ucsc, str(tmp_path))


def test_plan_adaptive_bedcov_q20_on_full_bam_fallback(tmp_path, monkeypatch):
    loc = tmp_path / "loc"
    meta = tmp_path / "meta"
    loc.mkdir()
    meta.mkdir()

    seen_cmds = []

    def fake_check_output(cmd, text=True):
        seen_cmds.append(cmd)
        bed_path = cmd[-2]
        lines = []
        with open(bed_path, "r", encoding="utf-8") as f:
            for line in f:
                c, s0, e = line.strip().split("\t")
                lines.append(f"{c}\t{s0}\t{e}\t1000")
        return "\n".join(lines) + "\n"

    monkeypatch.setattr(split_utils.subprocess, "check_output", fake_check_output)

    targets = [("chrM", 1, 8000)]
    # Case 1: samp.bam absent -> full BAM fallback MUST include -Q 20
    split_utils.plan_adaptive(targets, str(loc), str(meta), "/data/full.bam", "bench", 2, 2)
    assert seen_cmds[-1][:4] == ["samtools", "bedcov", "-Q", "20"]
    assert seen_cmds[-1][-1] == "/data/full.bam"

    # Case 2: samp.bam present -> probes samp.bam directly
    samp_bam = loc / "samp.bam"
    samp_bam.write_bytes(b"BAM")
    split_utils.plan_adaptive(targets, str(loc), str(meta), "/data/full.bam", "bench", 2, 2)
    assert seen_cmds[-1][:2] == ["samtools", "bedcov"]
    assert "-Q" not in seen_cmds[-1]
    assert seen_cmds[-1][-1] == str(samp_bam)


# ---------------------------------------------------------------------------
# 4. split_utils.py — record_metrics metadata, pstdev, and mismatch refusal
# ---------------------------------------------------------------------------


def _write_fake_mr_outputs(meta, kind, sizes, maps=8, reds=4):
    (meta / f"mr_{kind}.log").write_text(
        "Submitted application application_1700000000_0001\n"
        f"\tLaunched map tasks={maps}\n"
        f"\tLaunched reduce tasks={reds}\n"
        "\tTotal time spent by all maps in occupied slots (ms)=12000\n"
        "\tTotal time spent by all reduces in occupied slots (ms)=6000\n"
        "\tMap output records=50000\n"
        "\tReduce output records=10000\n"
        "\tReduce shuffle bytes=204800\n",
        encoding="utf-8",
    )
    parts_lines = [
        f"-rw-r--r--   1 hduser supergroup   {sz} 2026-01-01 00:00 /out/part-{i:05d}\n"
        for i, sz in enumerate(sizes)
    ]
    (meta / f"parts_{kind}.txt").write_text("".join(parts_lines), encoding="utf-8")


def test_record_metrics_pstdev_and_merge_guard(tmp_path, capsys):
    # Matching static + adaptive -> writes metadata, pstdev, and merges mr_timings.json
    meta_ok = tmp_path / "meta_ok"
    meta_ok.mkdir()
    stat_sizes = [100, 300, 100, 300]
    adap_sizes = [190, 210, 195, 205]
    _write_fake_mr_outputs(meta_ok, "static", stat_sizes, maps=8, reds=4)
    _write_fake_mr_outputs(meta_ok, "adaptive", adap_sizes, maps=8, reds=4)

    split_utils.record_metrics("static", str(meta_ok), 120.0, "bench", n_maps=8, n_reds=4, sample_id="NA12878")
    split_utils.record_metrics("adaptive", str(meta_ok), 60.0, "bench", n_maps=8, n_reds=4, sample_id="NA12878")

    st = json.loads((meta_ok / "stat_timing.json").read_text(encoding="utf-8"))
    assert st["mode"] == "bench"
    assert st["n_maps"] == 8
    assert st["n_reds"] == 4
    assert st["sample_id"] == "NA12878"
    expected_cv = round(statistics.stdev(stat_sizes) / statistics.mean(stat_sizes) * 100.0, 2)
    expected_cv_pop = round(statistics.pstdev(stat_sizes) / statistics.mean(stat_sizes) * 100.0, 2)
    assert st["reducer_cv_pct"] == expected_cv
    assert st["reducer_cv_pop_pct"] == expected_cv_pop
    assert st["reducer_cv_pop_pct"] < st["reducer_cv_pct"]

    merged = json.loads((meta_ok / "mr_timings.json").read_text(encoding="utf-8"))
    assert merged["speedup"] == 2.0

    # Mismatched mode -> refuses to create mr_timings.json and warns on stderr
    meta_bad_mode = tmp_path / "meta_bad_mode"
    meta_bad_mode.mkdir()
    _write_fake_mr_outputs(meta_bad_mode, "static", stat_sizes, maps=8, reds=4)
    _write_fake_mr_outputs(meta_bad_mode, "adaptive", adap_sizes, maps=8, reds=4)

    split_utils.record_metrics("static", str(meta_bad_mode), 120.0, "bench", n_maps=8, n_reds=4)
    capsys.readouterr()
    split_utils.record_metrics("adaptive", str(meta_bad_mode), 60.0, "22", n_maps=8, n_reds=4)
    err = capsys.readouterr().err
    assert "WARNING" in err and "mode" in err
    assert not (meta_bad_mode / "mr_timings.json").exists()

    # Mismatched n_maps / n_reds -> refuses to create mr_timings.json and warns on stderr
    meta_bad_tasks = tmp_path / "meta_bad_tasks"
    meta_bad_tasks.mkdir()
    _write_fake_mr_outputs(meta_bad_tasks, "static", stat_sizes, maps=8, reds=4)
    _write_fake_mr_outputs(meta_bad_tasks, "adaptive", adap_sizes, maps=16, reds=4)

    split_utils.record_metrics("static", str(meta_bad_tasks), 120.0, "bench", n_maps=8, n_reds=4)
    capsys.readouterr()
    split_utils.record_metrics("adaptive", str(meta_bad_tasks), 60.0, "bench", n_maps=16, n_reds=4)
    err2 = capsys.readouterr().err
    assert "WARNING" in err2 and "n_maps" in err2
    assert not (meta_bad_tasks / "mr_timings.json").exists()


# ---------------------------------------------------------------------------
# 5. p1_map.py — unit tests (Q9 '*', false MD:Z:, CIGAR, bounds, HLA colons)
# ---------------------------------------------------------------------------


def _run_py_stream(sam_lines, chrom, rs, re_end, sample="NA12878", rmap=None):
    out = []
    p1_map.process_sam_stream(sam_lines, chrom, rs, re_end, sample, rmap or [], emit_fn=out.append)
    return sorted(out)


def test_p1_map_py_q9_leading_star_and_missing_qual():
    # Leading '*' is Phred Q9 (ASCII 42 - 33 = 9), NOT missing quality ('*' alone)!
    # With mapq=20: Q9 + 20 = 29 -> qbin 2; missing '*' -> default 20 + 20 = 40 -> qbin 3.
    sam_q9 = [_make_sam(pos=10, mapq=20, cigar="3M", seq="ACG", qual="*II", tags=["MD:Z:3"])]
    out_q9 = _run_py_stream(sam_q9, "1", 1, 100)
    assert out_q9 == [
        "0\t1\t0000000010\tNA12878\tA\tM\t2\t1\n",
        "0\t1\t0000000011\tNA12878\tC\tM\t3\t1\n",
        "0\t1\t0000000012\tNA12878\tG\tM\t3\t1\n",
    ]

    sam_star = [_make_sam(pos=10, mapq=20, cigar="3M", seq="ACG", qual="*", tags=["MD:Z:3"])]
    out_star = _run_py_stream(sam_star, "1", 1, 100)
    assert out_star == [
        "0\t1\t0000000010\tNA12878\tA\tM\t3\t1\n",
        "0\t1\t0000000011\tNA12878\tC\tM\t3\t1\n",
        "0\t1\t0000000012\tNA12878\tG\tM\t3\t1\n",
    ]


def test_p1_map_py_false_md_substring_in_earlier_tag():
    # Earlier tag embeds "MD:Z:999"; real MD:Z:2A2 marks offset 2 as a mismatch!
    sam = [
        _make_sam(
            pos=100,
            mapq=30,
            cigar="5M",
            seq="AACGT",
            qual="IIIII",
            tags=["CO:Z:comment_MD:Z:999", "MD:Z:2A2"],
        )
    ]
    out = _run_py_stream(sam, "1", 1, 200)
    assert out == [
        "0\t1\t0000000100\tNA12878\tA\tM\t3\t1\n",
        "0\t1\t0000000101\tNA12878\tA\tM\t3\t1\n",
        "0\t1\t0000000102\tNA12878\tC\tX\t3\t1\n",
        "0\t1\t0000000103\tNA12878\tG\tM\t3\t1\n",
        "0\t1\t0000000104\tNA12878\tT\tM\t3\t1\n",
    ]


def test_p1_map_py_cigar_ops_and_boundary_clipping():
    # 2S (skip query 0..1) + 2M (ref 99,100) + 1I (at ref 101) + 2D (ref 101,102)
    # + 2N (skip ref 103,104) + 1= (ref 105) + 1X (ref 106)
    # Clipping to [100, 105] excludes ref 99 and ref 106!
    sam = [
        "@HD\tVN:1.6\n",
        _make_sam(
            pos=99,
            mapq=20,
            cigar="2S2M1I2D2N1=1X",
            seq="NNACTTT",
            qual="!!IIIII",
            tags=["MD:Z:1T^GG2"],
        ),
    ]
    out = _run_py_stream(sam, "1", 100, 105)
    assert out == [
        "0\t1\t0000000100\tNA12878\tC\tX\t3\t1\n",
        "0\t1\t0000000101\tNA12878\t-\tD\t1\t1\n",
        "0\t1\t0000000101\tNA12878\tT\tI\t3\t1\n",
        "0\t1\t0000000102\tNA12878\t-\tD\t1\t1\n",
        "0\t1\t0000000105\tNA12878\tT\tM\t3\t1\n",
    ]


def test_p1_map_py_malformed_short_seq_and_qual_no_index_error():
    # CIGAR claims 6M2I, but SEQ has only 4 bases and QUAL has only 2 chars
    sam = [
        _make_sam(
            pos=50,
            mapq=15,
            cigar="6M2I",
            seq="ACGT",
            qual="!!",
            tags=["MD:Z:6"],
        )
    ]
    out = _run_py_stream(sam, "1", 1, 100)
    # First 2 bases use '!' (Q0 + 15 = 15 -> qbin 1), next 2 fall back to sq=20 (20 + 15 = 35 -> qbin 3),
    # remaining bases past len(seq) are skipped safely without IndexError.
    assert out == [
        "0\t1\t0000000050\tNA12878\tA\tM\t1\t1\n",
        "0\t1\t0000000051\tNA12878\tC\tM\t1\t1\n",
        "0\t1\t0000000052\tNA12878\tG\tM\t3\t1\n",
        "0\t1\t0000000053\tNA12878\tT\tM\t3\t1\n",
    ]


def test_p1_map_py_hla_colon_contig_parse_region():
    assert p1_map.parse_region("HLA-A*01:01:01:01:100-250") == ("HLA-A*01:01:01:01", 100, 250)
    assert p1_map.parse_region("chr22:16000000-18500000") == ("chr22", 16000000, 18500000)


# ---------------------------------------------------------------------------
# 6. C-vs-Python 100% Byte-for-Byte Parity Suite (p1_map.c vs p1_map.py)
# ---------------------------------------------------------------------------


def _find_vcvars64():
    candidates = glob.glob(
        r"C:\Program Files*\Microsoft Visual Studio\*\*\VC\Auxiliary\Build\vcvars64.bat"
    )
    return candidates[0] if candidates else None


@pytest.fixture(scope="module")
def compiled_p1_map(tmp_path_factory):
    """Compile Phase1/mr/p1_map.c with gcc -O2 -Wall -Wextra (or fallback C compiler)."""
    build_dir = tmp_path_factory.mktemp("p1_map_build")
    src = MR_DIR / "p1_map.c"
    exe_name = "p1_map.exe" if os.name == "nt" else "p1_map"
    out_bin = build_dir / exe_name

    # Primary: gcc -O2 -Wall -Wextra
    gcc = shutil.which("gcc")
    if gcc:
        try:
            probe = subprocess.run([gcc, "--version"], capture_output=True, text=True)
        except OSError:
            probe = None
        if probe and probe.returncode == 0:
            res = subprocess.run(
                [gcc, "-O2", "-Wall", "-Wextra", str(src), "-o", str(out_bin)],
                capture_output=True,
                text=True,
            )
            assert res.returncode == 0, f"gcc failed:\n{res.stderr}"
            assert res.stderr.strip() == "", f"gcc emitted warnings:\n{res.stderr}"
            return out_bin

    # Secondary: clang -O2 -Wall -Wextra
    clang = shutil.which("clang")
    if clang:
        try:
            probe = subprocess.run([clang, "--version"], capture_output=True, text=True)
        except OSError:
            probe = None
        if probe and probe.returncode == 0:
            res = subprocess.run(
                [clang, "-O2", "-Wall", "-Wextra", str(src), "-o", str(out_bin)],
                capture_output=True,
                text=True,
            )
            assert res.returncode == 0, f"clang failed:\n{res.stderr}"
            assert res.stderr.strip() == "", f"clang emitted warnings:\n{res.stderr}"
            return out_bin

    # Tertiary (Windows MSVC Build Tools when MinGW gcc is unavailable/broken)
    if os.name == "nt":
        vcvars = _find_vcvars64()
        if vcvars:
            obj_path = build_dir / "p1_map.obj"
            bat_path = build_dir / "build_msvc.bat"
            bat_path.write_text(
                "@echo off\r\n"
                f'call "{vcvars}" >nul\r\n'
                f'cl /nologo /O2 /W4 /WX "{src}" /Fo"{obj_path}" /Fe"{out_bin}"\r\n',
                encoding="utf-8",
            )
            res = subprocess.run(["cmd", "/c", str(bat_path)], capture_output=True, text=True)
            assert res.returncode == 0, f"MSVC cl.exe failed:\n{res.stdout}\n{res.stderr}"
            return out_bin

    pytest.skip("No working C compiler (gcc/clang/cl) available in this environment")


def _run_c_and_py_parity(c_bin, sam_text, chrom, rs, re_end, sample="NA12878", rmap_path=None, cwd=None):
    c_cmd = [str(c_bin), "--test-sam", chrom, str(rs), str(re_end), sample]
    py_cmd = [sys.executable, str(MR_DIR / "p1_map.py"), "--test-sam", chrom, str(rs), str(re_end), sample]
    if rmap_path is not None:
        c_cmd.append(str(rmap_path))
        py_cmd.append(str(rmap_path))

    c_res = subprocess.run(c_cmd, input=sam_text, capture_output=True, text=True, cwd=cwd)
    py_res = subprocess.run(py_cmd, input=sam_text, capture_output=True, text=True, cwd=cwd)

    assert c_res.returncode == 0, f"C binary failed: {c_res.stderr}"
    assert py_res.returncode == 0, f"Python script failed: {py_res.stderr}"

    c_sorted = "\n".join(sorted(c_res.stdout.splitlines())).encode("utf-8")
    py_sorted = "\n".join(sorted(py_res.stdout.splitlines())).encode("utf-8")
    assert c_sorted == py_sorted, (
        "C-vs-Python parity mismatch!\n"
        f"C output (first 10 sorted):\n{sorted(c_res.stdout.splitlines())[:10]}\n"
        f"Py output (first 10 sorted):\n{sorted(py_res.stdout.splitlines())[:10]}"
    )
    return sorted(c_res.stdout.splitlines())


def test_c_vs_python_parity_q9_false_md_indels_and_combiner(compiled_p1_map):
    sam_text = "".join(
        [
            "@HD\tVN:1.6\n",
            # Q9 leading '*' read (duplicated twice to test combiner count=2)
            _make_sam("q9_a", pos=100, mapq=20, cigar="5M", seq="ACGTA", qual="*IIII", tags=["MD:Z:5"]),
            _make_sam("q9_b", pos=100, mapq=20, cigar="5M", seq="ACGTA", qual="*IIII", tags=["MD:Z:5"]),
            # Missing quality '*' read (fallback sq=20 + mapq=15 = 35 -> qbin 3, distinct from Q9 qbin 2)
            _make_sam("star_q", pos=100, mapq=15, cigar="4M", seq="acgn", qual="*", tags=["MD:Z:4"]),
            # False MD:Z: inside earlier tags, real MD:Z: later
            _make_sam(
                "false_md_real",
                pos=110,
                mapq=25,
                cigar="6M",
                seq="AACGGT",
                qual="*!#II?",
                tags=["CO:Z:badMD:Z:6", "RG:Z:xMD:Z:y", "MD:Z:2A2T0"],
            ),
            # False MD:Z: with NO real MD:Z: tag (must treat all M bases as match)
            _make_sam(
                "false_md_only",
                pos=120,
                mapq=30,
                cigar="4M",
                seq="TCGA",
                qual="IIII",
                tags=["CO:Z:fooMD:Z:0A0C0G0T", "NM:i:0"],
            ),
            # Complex CIGAR: soft-clip, match, insertion, deletion, intron skip, explicit = and X, hard-clip
            _make_sam(
                "complex",
                pos=130,
                mapq=15,
                cigar="2S3M2I2D2M3N1=1X2H",
                seq="NNACGTGCCAT",
                qual="!!*IIIIII!I",
                tags=["MD:Z:1T1^AA2"],
            ),
            # Malformed short SEQ/QUAL parity
            _make_sam(
                "short_malformed",
                pos=150,
                mapq=10,
                cigar="6M2I",
                seq="ACGT",
                qual="*!",
                tags=["MD:Z:1G4"],
            ),
        ]
    )
    lines = _run_c_and_py_parity(compiled_p1_map, sam_text, "1", 100, 160, "NA12878")
    # Spot-check key invariants in the verified identical output:
    # 1) Q9 leading '*' base at pos 100 combined twice with qbin 2 (9+20=29),
    #    while missing '*' read at pos 100 got fallback sq=20 -> qbin 3 (20+15=35)
    assert "0\t1\t0000000100\tNA12878\tA\tM\t2\t2" in lines
    assert "0\t1\t0000000100\tNA12878\tA\tM\t3\t1" in lines
    # 2) False MD:Z: skipped and real MD:Z:2A2T0 flagged mismatches at pos 112 and pos 115
    assert "0\t1\t0000000112\tNA12878\tC\tX\t2\t1" in lines
    assert "0\t1\t0000000115\tNA12878\tT\tX\t3\t1" in lines
    # 3) False MD:Z: only did not trigger spurious mismatches
    assert "0\t1\t0000000120\tNA12878\tT\tM\t3\t1" in lines
    # 4) Deletions and insertions emitted at expected coordinates
    assert "0\t1\t0000000133\tNA12878\t-\tD\t1\t1" in lines
    assert "0\t1\t0000000133\tNA12878\tT\tI\t3\t1" in lines


def test_c_vs_python_parity_long_read_over_17kb(compiled_p1_map):
    # Synthetic 17,500 bp long read (> old MAX_READ_BP=16384) with mismatches before & after 16384!
    read_len = 17500
    mm_offsets = [100, 16380, 16384, 16500, 17499]
    seq_chars = ["A"] * read_len
    for off in mm_offsets:
        seq_chars[off] = "G"
    seq = "".join(seq_chars)
    # First base has Q9 '*' as extra stress test!
    qual = "*" + ("I" * (read_len - 1))

    # Build exact MD:Z: tag for mm_offsets
    md_parts = []
    prev = 0
    for off in mm_offsets:
        md_parts.append(str(off - prev))
        md_parts.append("A")
        prev = off + 1
    md_parts.append(str(read_len - prev))
    md_tag = "MD:Z:" + "".join(md_parts)

    sam_text = _make_sam(
        "long_ont_17500bp",
        pos=1000,
        mapq=20,
        cigar=f"{read_len}M",
        seq=seq,
        qual=qual,
        tags=[md_tag],
    )
    lines = _run_c_and_py_parity(compiled_p1_map, sam_text, "chr1", 1000, 20000, "NA12878")
    assert len(lines) == read_len
    # Confirm every mismatch — especially past 16,384 bp — was detected identically in C and Python!
    line_set = set(lines)
    for off in mm_offsets:
        pos = 1000 + off
        assert f"0\tchr1\t{pos:010d}\tNA12878\tG\tX\t3\t1" in line_set
    # Confirm leading Q9 base at pos 1000 got qbin 2 (9+20=29)
    assert "0\tchr1\t0000001000\tNA12878\tA\tM\t2\t1" in line_set


def test_c_vs_python_parity_multi_region_clipping_and_rmap(compiled_p1_map, tmp_path):
    # Test multi-reducer rmap.tsv auto-loading from CWD AND explicit HLA colon contig
    chrom = "HLA-A*01:01:01:01"
    rmap_file = tmp_path / "rmap.tsv"
    rmap_file.write_text(
        "chrom\tstart\tend\tred_id\n"
        f"{chrom}\t100\t104\t0\n"
        f"{chrom}\t105\t109\t1\n"
        f"{chrom}\t110\t120\t2\n",
        encoding="utf-8",
    )
    sam_text = "".join(
        [
            _make_sam("r_left", pos=98, mapq=30, rname=chrom, cigar="6M", seq="ACGTAC", qual="IIIIII", tags=["MD:Z:6"]),
            _make_sam("r_mid", pos=104, mapq=30, rname=chrom, cigar="8M", seq="GGGGCCCC", qual="IIIIIIII", tags=["MD:Z:8"]),
            _make_sam("r_right", pos=111, mapq=30, rname=chrom, cigar="5M", seq="TTTTT", qual="IIIII", tags=["MD:Z:5"]),
        ]
    )
    # Clip to [100, 113] using default CWD rmap.tsv auto-load
    lines = _run_c_and_py_parity(
        compiled_p1_map, sam_text, chrom, 100, 113, "SAMPLE_HLA", rmap_path=None, cwd=str(tmp_path)
    )
    # Verify boundary clipping (pos 98, 99 and 114, 115 excluded) and reducer IDs 0, 1, 2
    positions_and_reds = {(int(line.split("\t")[2]), int(line.split("\t")[0])) for line in lines}
    assert all(100 <= pos <= 113 for pos, _ in positions_and_reds)
    assert (100, 0) in positions_and_reds
    assert (105, 1) in positions_and_reds
    assert (110, 2) in positions_and_reds
    assert (113, 2) in positions_and_reds


# ---------------------------------------------------------------------------
# 7. Shell script hygiene & regression checks (build_mr.sh & mr_common.sh)
# ---------------------------------------------------------------------------


def test_shell_scripts_lf_and_safety_contracts():
    build_raw = (MR_DIR / "build_mr.sh").read_bytes()
    common_raw = (MR_DIR / "mr_common.sh").read_bytes()
    assert b"\r" not in build_raw, "build_mr.sh must use LF line endings"
    assert b"\r" not in common_raw, "mr_common.sh must use LF line endings"

    build_txt = build_raw.decode("utf-8")
    assert '[ ! -s "$MR_DIR/p1_map" ]' in build_txt
    assert "-Wall -Wextra" in build_txt
    assert "gcc -O3" in build_txt
    assert "2>/dev/null" not in [line for line in build_txt.splitlines() if "gcc" in line and "-o" in line][0]

    common_txt = common_raw.decode("utf-8")
    for var in ("BAM", "LOC", "HDFS_P1", "SLAVES"):
        assert f'{var}="${{{var}:-' in common_txt, f"{var} should be parameterized via ${{VAR:-default}}"
    assert "| head -1" not in common_txt
    assert "streaming_jars=(" in common_txt
    assert "samp.bam.bai" in common_txt
    # BAM must be copied BEFORE BAI during worker sync
    bam_scp_idx = common_txt.index('scp -o StrictHostKeyChecking=no "$BAM" "$host:$BAM"')
    bai_scp_idx = common_txt.index('scp -o StrictHostKeyChecking=no "$BAI" "$host:$BAI"')
    assert bam_scp_idx < bai_scp_idx, "BAM must be copied before BAI to avoid index-older warnings"
    assert '--nmaps "$N_MAPS"' in common_txt
    assert '--nreds "$N_REDS"' in common_txt
    assert '--sample "$SAMPLE_ID"' in common_txt
