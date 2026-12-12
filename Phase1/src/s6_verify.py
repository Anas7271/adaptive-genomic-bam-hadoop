#!/usr/bin/env python3
"""
s6_verify.py — Stage 1.6 Streaming O(1)-RAM Output Matching & Samaddar Alg 3 Validator.

Performs strict three-way verification without loading multi-million-row TSVs into RAM:
  1. Static vs Adaptive two-pointer 18-column comparison + SHA-256 bit-identical check
  2. Full Samaddar Alg 3 conservation invariants, monotonic ordering & duplicate checks
  3. Multi-sample-aware ground-truth comparison against `samtools mpileup` (`aligned_cov`)
  4. Sample-aware 10kb window analytics (Fig 7) & Phase 1 final summary reports
"""

import argparse
import hashlib
import json
import math
import os
import statistics
import sys


def sha256_file(path):
    """Stream-compute SHA-256 digest of a file."""
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def key_lt(k1, k2):
    """Compare (chrom, pos, sample) in LC_ALL=C chrom + numeric pos + sample order."""
    if k1[0] != k2[0]:
        return k1[0] < k2[0]
    if k1[1] != k2[1]:
        return k1[1] < k2[1]
    return k1[2] < k2[2]


def pos_lt(p1, p2):
    """Compare (chrom, pos) in LC_ALL=C chrom + numeric pos order."""
    if p1[0] != p2[0]:
        return p1[0] < p2[0]
    return p1[1] < p2[1]


def _new_stream_stats():
    return {
        "malformed": 0,
        "duplicates": 0,
        "unsorted": 0,
        "issue_samples": [],
    }


def _record_issue(stats, kind, detail):
    if stats is None:
        return
    stats[kind] += 1
    if len(stats["issue_samples"]) < 5:
        stats["issue_samples"].append({"issue": kind, "detail": detail})


def iter_bp(path, stream_stats=None):
    """Yield ((chrom, pos, sample_id), 15 value columns) from sorted 18-col TSV.

    Detects malformed lines, out-of-order keys, and duplicate keys in stream_stats.
    """
    prev_key = None
    with open(path, "r", encoding="utf-8") as f:
        for lineno, raw_line in enumerate(f, start=1):
            line = raw_line.rstrip("\r\n")
            if not line:
                _record_issue(stream_stats, "malformed", f"line {lineno}: empty line")
                continue
            p = line.split("\t")
            if len(p) != 18:
                _record_issue(
                    stream_stats,
                    "malformed",
                    f"line {lineno}: expected 18 columns, got {len(p)}",
                )
                continue
            chrom, pos_s, sample = p[0], p[1], p[2]
            if not chrom or not sample:
                _record_issue(stream_stats, "malformed", f"line {lineno}: empty chrom or sample_id")
                continue
            try:
                pos = int(pos_s)
                if pos <= 0:
                    raise ValueError("pos <= 0")
                for col_s in p[3:17]:
                    int(col_s)
                gc_val = float(p[17])
                if not math.isfinite(gc_val):
                    raise ValueError("non-finite gc_pct")
            except ValueError as exc:
                _record_issue(stream_stats, "malformed", f"line {lineno}: {exc}")
                continue

            key = (chrom, pos, sample)
            if prev_key is not None:
                if key == prev_key:
                    _record_issue(stream_stats, "duplicates", f"line {lineno}: duplicate key {key}")
                elif key_lt(key, prev_key):
                    _record_issue(
                        stream_stats,
                        "unsorted",
                        f"line {lineno}: key {key} < previous {prev_key}",
                    )
            prev_key = key
            yield key, p[3:18]


def check_invariants(vals):
    """Verify full Samaddar Alg 3 internal conservation laws on a single position.

    vals order (15 elements):
      [0] base_cov, [1..4] A, T, C, G, [5..8] M, X, D, I,
      [9..12] q0, q1, q2, q3, [13] aligned_cov, [14] gc_pct
    """
    if len(vals) != 15:
        return False
    try:
        ints = [int(v) for v in vals[:14]]
        gc_pct = float(vals[14])
    except (TypeError, ValueError):
        return False

    if not math.isfinite(gc_pct):
        return False

    bc = ints[0]
    if bc <= 0 or any(v < 0 for v in ints):
        return False

    a_c, t_c, c_c, g_c = ints[1], ints[2], ints[3], ints[4]
    m_c, x_c, d_c, i_c = ints[5], ints[6], ints[7], ints[8]
    q0, q1, q2, q3 = ints[9], ints[10], ints[11], ints[12]
    aligned_cov = ints[13]

    if bc != (m_c + x_c + d_c + i_c):
        return False
    if bc != (q0 + q1 + q2 + q3):
        return False

    atcg = a_c + t_c + c_c + g_c
    if not (0 <= atcg <= bc - d_c):
        return False

    if aligned_cov != (m_c + x_c + d_c):
        return False

    expected_gc = ((c_c + g_c) / atcg * 100.0) if atcg > 0 else 0.0
    if abs(gc_pct - expected_gc) > 0.02:
        return False

    return True


def add_window_bin(bins, key, vals):
    """Accumulate per-base counts into sample-aware 10kb genomic windows."""
    c, pos, sample_id = key
    b_start = ((pos - 1) // 10000) * 10000 + 1
    bk = (sample_id, c, b_start)
    if bk not in bins:
        bins[bk] = [0, 0, 0, 0, 0, 0, 0, 0]
    b = bins[bk]
    b[0] += 1                                                      # covered_bases
    b[1] += int(vals[13])                                          # sum aligned_cov
    b[2] += int(vals[3]) + int(vals[4])                            # C + G
    b[3] += int(vals[1]) + int(vals[2]) + int(vals[3]) + int(vals[4])  # A+T+C+G
    b[4] += int(vals[10]) + 2 * int(vals[11]) + 3 * int(vals[12])  # weighted qbin
    b[5] += int(vals[0])                                           # base_cov
    b[6] += int(vals[6])                                           # mismatches (X)
    b[7] += int(vals[5]) + int(vals[6])                            # M + X (excludes deletions)


def compare_static_adaptive(st_path, ad_path):
    """Two-pointer streaming compare of Static vs Adaptive outputs and Fig 7 binning."""
    st_stats = _new_stream_stats()
    ad_stats = _new_stream_stats()
    st_it = iter_bp(st_path, st_stats)
    ad_it = iter_bp(ad_path, ad_stats)
    st_cur = next(st_it, None)
    ad_cur = next(ad_it, None)

    st_cnt = ad_cnt = st_inv = ad_inv = unique_keys = exact_match = 0
    diff_samples = []
    bins = {}

    while st_cur is not None or ad_cur is not None:
        unique_keys += 1
        if st_cur is not None and (ad_cur is None or key_lt(st_cur[0], ad_cur[0])):
            st_cnt += 1
            if check_invariants(st_cur[1]):
                st_inv += 1
            if len(diff_samples) < 5:
                diff_samples.append({"key": str(st_cur[0]), "issue": "only_in_static"})
            st_cur = next(st_it, None)
        elif ad_cur is not None and (st_cur is None or key_lt(ad_cur[0], st_cur[0])):
            ad_cnt += 1
            if check_invariants(ad_cur[1]):
                ad_inv += 1
            add_window_bin(bins, ad_cur[0], ad_cur[1])
            if len(diff_samples) < 5:
                diff_samples.append({"key": str(ad_cur[0]), "issue": "only_in_adaptive"})
            ad_cur = next(ad_it, None)
        else:
            st_cnt += 1
            ad_cnt += 1
            if check_invariants(st_cur[1]):
                st_inv += 1
            if check_invariants(ad_cur[1]):
                ad_inv += 1
            add_window_bin(bins, ad_cur[0], ad_cur[1])
            if st_cur[1] == ad_cur[1]:
                exact_match += 1
            elif len(diff_samples) < 5:
                diff_samples.append({"key": str(ad_cur[0]), "issue": "value_mismatch"})
            st_cur = next(st_it, None)
            ad_cur = next(ad_it, None)

    return {
        "st_cnt": st_cnt,
        "ad_cnt": ad_cnt,
        "st_inv": st_inv,
        "ad_inv": ad_inv,
        "unique_keys": unique_keys,
        "exact_match": exact_match,
        "diff_samples": diff_samples,
        "bins": bins,
        "static_stream_issues": st_stats,
        "adaptive_stream_issues": ad_stats,
    }


def write_window_analytics(bins, rec_dir):
    """Write sample-aware 10kb window analytics TSV and extract chr1 CNV query summary."""
    win_path = os.path.join(rec_dir, "window_analytics_10kb.tsv")
    cnv_windows = []
    with open(win_path, "w", encoding="utf-8", newline="\n") as f:
        f.write(
            "sample_id\tchrom\twin_start\twin_end\tcovered_bases\t"
            "window_mean_depth\tcovered_mean_depth\tgc_pct\tmean_qual_bin\tmismatch_rate_pct\n"
        )
        for sample_id, c, bs in sorted(bins.keys()):
            nb, scov, sgc, satcg, swq, sqc, smm, smx = bins[(sample_id, c, bs)]
            win_mean_d = round(scov / 10000.0, 3)
            cov_mean_d = round(scov / nb, 3) if nb else 0.0
            gc_p = round(sgc / satcg * 100.0, 2) if satcg else 0.0
            mq = round(swq / sqc, 3) if sqc else 0.0
            mm_r = round(smm / smx * 100.0, 3) if smx else 0.0
            f.write(
                f"{sample_id}\t{c}\t{bs}\t{bs + 9999}\t{nb}\t"
                f"{win_mean_d}\t{cov_mean_d}\t{gc_p}\t{mq}\t{mm_r}\n"
            )
            if c == "1" and 2100000 <= bs <= 3100000:
                cnv_windows.append((sample_id, bs, win_mean_d, cov_mean_d, gc_p, mq))
    return cnv_windows


def iter_gt(path, stream_stats=None):
    """Yield ((chrom, pos), depth) for non-zero mpileup positions."""
    if not os.path.exists(path):
        return
    prev_pos = None
    with open(path, "r", encoding="utf-8") as f:
        for lineno, raw_line in enumerate(f, start=1):
            line = raw_line.strip()
            if not line:
                continue
            p = line.split("\t")
            if len(p) < 3:
                _record_issue(
                    stream_stats,
                    "malformed",
                    f"mpileup_gt line {lineno}: expected >=3 columns, got {len(p)}",
                )
                continue
            try:
                pos = int(p[1])
                d = int(p[2])
                if pos <= 0 or d < 0:
                    raise ValueError("non-positive pos or negative depth")
            except ValueError as exc:
                _record_issue(stream_stats, "malformed", f"mpileup_gt line {lineno}: {exc}")
                continue

            cur_pos = (p[0], pos)
            if prev_pos is not None:
                if cur_pos == prev_pos:
                    _record_issue(
                        stream_stats, "duplicates", f"mpileup_gt line {lineno}: duplicate {cur_pos}"
                    )
                elif pos_lt(cur_pos, prev_pos):
                    _record_issue(
                        stream_stats,
                        "unsorted",
                        f"mpileup_gt line {lineno}: {cur_pos} < {prev_pos}",
                    )
            prev_pos = cur_pos
            if d > 0:
                yield cur_pos, d


def iter_ad_cov(path):
    """Yield ((chrom, pos), aggregated_aligned_cov) for non-zero BaseProfiler positions.

    Aggregates consecutive rows sharing (chrom, pos) across multiple sample_ids in O(1) RAM.
    """
    cur_pos = None
    cur_cov = 0
    with open(path, "r", encoding="utf-8") as f:
        for raw_line in f:
            line = raw_line.rstrip("\r\n")
            if not line:
                continue
            p = line.split("\t")
            if len(p) != 18:
                continue
            try:
                pos_key = (p[0], int(p[1]))
                ac = int(p[16])
            except ValueError:
                continue

            if cur_pos is None:
                cur_pos = pos_key
                cur_cov = ac
            elif pos_key == cur_pos:
                cur_cov += ac
            else:
                if cur_cov > 0:
                    yield cur_pos, cur_cov
                cur_pos = pos_key
                cur_cov = ac

    if cur_pos is not None and cur_cov > 0:
        yield cur_pos, cur_cov


def compare_mpileup_ground_truth(gt_path, ad_path):
    """Streaming two-pointer comparison against `samtools mpileup` depths."""
    gt_stats = _new_stream_stats()
    if not os.path.exists(gt_path):
        return {
            "ground_truth_present": False,
            "positions_checked": 0,
            "exact_coverage_matches": 0,
            "concordance_pct": 0.0,
            "max_abs_diff": 0,
            "sample_mismatches": [],
            "gt_stream_issues": gt_stats,
        }

    gt_it = iter_gt(gt_path, gt_stats)
    ac_it = iter_ad_cov(ad_path)
    gt_cur = next(gt_it, None)
    ac_cur = next(ac_it, None)

    gt_checked = gt_exact = max_abs_err = 0
    gt_mismatches = []

    while gt_cur is not None or ac_cur is not None:
        gt_checked += 1
        if gt_cur is not None and (ac_cur is None or pos_lt(gt_cur[0], ac_cur[0])):
            err = gt_cur[1]
            if err > max_abs_err:
                max_abs_err = err
            if len(gt_mismatches) < 10:
                gt_mismatches.append({"pos": str(gt_cur[0]), "samtools": gt_cur[1], "adaptive": 0})
            gt_cur = next(gt_it, None)
        elif ac_cur is not None and (gt_cur is None or gt_cur[0] != ac_cur[0]):
            err = ac_cur[1]
            if err > max_abs_err:
                max_abs_err = err
            if len(gt_mismatches) < 10:
                gt_mismatches.append({"pos": str(ac_cur[0]), "samtools": 0, "adaptive": ac_cur[1]})
            ac_cur = next(ac_it, None)
        else:
            err = abs(gt_cur[1] - ac_cur[1])
            if err > max_abs_err:
                max_abs_err = err
            if err == 0:
                gt_exact += 1
            elif len(gt_mismatches) < 10:
                gt_mismatches.append({"pos": str(gt_cur[0]), "samtools": gt_cur[1], "adaptive": ac_cur[1]})
            gt_cur = next(gt_it, None)
            ac_cur = next(ac_it, None)

    gt_pct = round(gt_exact / gt_checked * 100.0, 6) if gt_checked else 0.0
    return {
        "ground_truth_present": True,
        "positions_checked": gt_checked,
        "exact_coverage_matches": gt_exact,
        "concordance_pct": gt_pct,
        "max_abs_diff": max_abs_err,
        "sample_mismatches": gt_mismatches,
        "gt_stream_issues": gt_stats,
    }


def load_or_merge_mr_timings(meta_dir):
    """Load mr_timings.json or rebuild it from stat_timing.json + adap_timing.json
    while preserving any existing `mode` field."""
    st_file = os.path.join(meta_dir, "stat_timing.json")
    ad_file = os.path.join(meta_dir, "adap_timing.json")
    tim_file = os.path.join(meta_dir, "mr_timings.json")

    existing_mode = None
    existing_data = None
    if os.path.exists(tim_file):
        with open(tim_file, "r", encoding="utf-8") as f:
            existing_data = json.load(f)
        if isinstance(existing_data, dict) and existing_data.get("mode"):
            existing_mode = existing_data["mode"]

    if os.path.exists(st_file) and os.path.exists(ad_file):
        with open(st_file, "r", encoding="utf-8") as f:
            st = json.load(f)
        with open(ad_file, "r", encoding="utf-8") as f:
            ad = json.load(f)
        ad_w = ad["wall_clock_sec"]
        st_sf = st["reducer_straggler_factor"]
        preserved_mode = existing_mode or ad.get("mode") or st.get("mode") or "merged_in_p16"
        mr_tim = {
            "mode": preserved_mode,
            "static_samaddar": st,
            "adaptive_proposed": ad,
            "speedup": round(st["wall_clock_sec"] / ad_w, 4) if ad_w > 0 else 1.0,
            "reducer_sf_reduction_pct": round((st_sf - ad["reducer_straggler_factor"]) / st_sf * 100.0, 2)
            if st_sf > 0
            else 0.0,
        }
        with open(tim_file, "w", encoding="utf-8", newline="\n") as f:
            json.dump(mr_tim, f, indent=2)
        return mr_tim

    if existing_data is not None:
        return existing_data
    return {}


def _has_stream_issues(stats):
    return (stats["malformed"] + stats["duplicates"] + stats["unsorted"]) > 0


def run_verification(loc, meta, ver, rec, strict=True):
    """Execute full streaming verification, write reports, and return (passed, match_rep)."""
    os.makedirs(rec, exist_ok=True)
    st_path = os.path.join(ver, "static_all.tsv")
    ad_path = os.path.join(ver, "adaptive_all.tsv")
    gt_path = os.path.join(ver, "mpileup_gt.tsv")

    st_sha = sha256_file(st_path)
    ad_sha = sha256_file(ad_path)

    cmp_res = compare_static_adaptive(st_path, ad_path)
    cnv_windows = write_window_analytics(cmp_res["bins"], rec)
    gt_rep = compare_mpileup_ground_truth(gt_path, ad_path)

    u_keys = cmp_res["unique_keys"]
    exact_match = cmp_res["exact_match"]
    match_pct = round(exact_match / u_keys * 100.0, 6) if u_keys else 0.0

    failure_reasons = []
    if u_keys == 0:
        failure_reasons.append("empty_output: 0 unique keys found in static/adaptive TSVs")
    if exact_match != u_keys:
        failure_reasons.append(f"row_mismatch: {exact_match}/{u_keys} exact matches")
    if st_sha != ad_sha:
        failure_reasons.append("sha256_mismatch: static_all.tsv and adaptive_all.tsv differ")
    if cmp_res["st_inv"] != cmp_res["st_cnt"]:
        failure_reasons.append(
            f"static_invariant_failure: {cmp_res['st_inv']}/{cmp_res['st_cnt']} passed"
        )
    if cmp_res["ad_inv"] != cmp_res["ad_cnt"]:
        failure_reasons.append(
            f"adaptive_invariant_failure: {cmp_res['ad_inv']}/{cmp_res['ad_cnt']} passed"
        )
    for label, s_stats in (
        ("static", cmp_res["static_stream_issues"]),
        ("adaptive", cmp_res["adaptive_stream_issues"]),
        ("mpileup_gt", gt_rep["gt_stream_issues"]),
    ):
        if _has_stream_issues(s_stats):
            failure_reasons.append(
                f"{label}_stream_issues: malformed={s_stats['malformed']}, "
                f"unsorted={s_stats['unsorted']}, duplicates={s_stats['duplicates']}"
            )
    gt_checked = gt_rep["positions_checked"]
    gt_exact = gt_rep["exact_coverage_matches"]
    if gt_checked > 0 and gt_exact != gt_checked:
        failure_reasons.append(
            f"ground_truth_mismatch: {gt_exact}/{gt_checked} exact matches "
            f"(max_abs_diff={gt_rep['max_abs_diff']})"
        )

    passed = len(failure_reasons) == 0

    match_rep = {
        "strict_mode": strict,
        "verification_passed": passed,
        "failure_reasons": failure_reasons,
        "static_vs_adaptive": {
            "static_rows": cmp_res["st_cnt"],
            "adaptive_rows": cmp_res["ad_cnt"],
            "unique_keys": u_keys,
            "exact_all_col_matches": exact_match,
            "match_pct": match_pct,
            "static_sha256": st_sha,
            "adaptive_sha256": ad_sha,
            "sha256_identical": (st_sha == ad_sha),
            "sample_diffs": cmp_res["diff_samples"],
            "static_stream_issues": cmp_res["static_stream_issues"],
            "adaptive_stream_issues": cmp_res["adaptive_stream_issues"],
        },
        "samaddar_alg3_invariants": {
            "static_conservation_passed": f"{cmp_res['st_inv']}/{cmp_res['st_cnt']}",
            "adaptive_conservation_passed": f"{cmp_res['ad_inv']}/{cmp_res['ad_cnt']}",
        },
        "samtools_mpileup_ground_truth": gt_rep,
        "samaddar_fig7_query_1_2100kb_3100kb": {
            "windows_evaluated": len(cnv_windows),
            "mean_depth": round(statistics.mean([w[3] for w in cnv_windows]), 2) if cnv_windows else 0,
            "mean_window_depth": round(statistics.mean([w[2] for w in cnv_windows]), 2) if cnv_windows else 0,
            "mean_covered_depth": round(statistics.mean([w[3] for w in cnv_windows]), 2) if cnv_windows else 0,
            "max_window_depth": max([w[3] for w in cnv_windows]) if cnv_windows else 0,
            "mean_gc_pct": round(statistics.mean([w[4] for w in cnv_windows]), 2) if cnv_windows else 0,
        },
    }

    with open(os.path.join(rec, "p1_match_report.json"), "w", encoding="utf-8", newline="\n") as f:
        json.dump(match_rep, f, indent=2)

    mr_tim = load_or_merge_mr_timings(meta)
    bal_file = os.path.join(loc, "balance.json")
    rf_file = os.path.join(loc, "rf_info.json")
    bal = {}
    if os.path.exists(bal_file):
        with open(bal_file, "r", encoding="utf-8") as f:
            bal = json.load(f)
    rf = {}
    if os.path.exists(rf_file):
        with open(rf_file, "r", encoding="utf-8") as f:
            rf = json.load(f)

    final_summary = {
        "project_phase": "Phase 1 Complete (Samaddar BaseProfiler + Adaptive & HLPT Extensions)",
        "stage_1_1_sampling": "2% Cochran-validated (-F 0x704 -q 20) + Min-Max normalized",
        "stage_1_2_rf_regressor": rf,
        "stage_1_3_genome_partitioning": bal,
        "stage_1_5_hadoop_mapreduce": mr_tim,
        "stage_1_6_verification": match_rep,
    }
    with open(os.path.join(rec, "p1_final_summary.json"), "w", encoding="utf-8", newline="\n") as f:
        json.dump(final_summary, f, indent=2)

    lines = [
        "====================================================================",
        "  PHASE 1 FINAL EXECUTION & VERIFICATION REPORT",
        "  (Samaddar et al. 2019 BaseProfiler + Adaptive Sampling + HLPT)",
        "====================================================================",
        "",
        "1. OUTPUT MATCHING & CORRECTNESS VALIDATION",
        f"   Verification Status           : {'PASSED' if passed else 'FAILED'}",
        f"   Static vs Adaptive Rows       : {cmp_res['st_cnt']:,} vs {cmp_res['ad_cnt']:,}",
        f"   Exact 18-Col <K1R,V1R> Match  : {exact_match:,} / {u_keys:,} ({match_pct}%)",
        f"   SHA-256 Bit-Identical Check   : {st_sha == ad_sha}",
        f"   Samaddar Alg 3 Invariants OK  : {cmp_res['ad_inv']:,} / {cmp_res['ad_cnt']:,}",
        f"   Samtools mpileup Concordance  : {gt_exact:,} / {gt_checked:,} ({gt_rep['concordance_pct']}%)",
        f"   Max Coverage Discrepancy      : {gt_rep['max_abs_diff']} reads",
        "",
    ]
    if failure_reasons:
        lines.append("   FAILURE REASONS:")
        for reason in failure_reasons:
            lines.append(f"     - {reason}")
        lines.append("")

    if mr_tim:
        st_m = mr_tim["static_samaddar"]
        ad_m = mr_tim["adaptive_proposed"]
        sc = st_m.get("counters", {})
        ac = ad_m.get("counters", {})
        lines += [
            "2. HADOOP MAPREDUCE PERFORMANCE COMPARISON (A/B TEST)",
            f"   Mode                          : {mr_tim.get('mode', 'unknown')}",
            f"   Static Makespan (Wall-Clock)  : {st_m['wall_clock_sec']} s",
            f"   Adaptive+HLPT Makespan        : {ad_m['wall_clock_sec']} s",
            f"   Real MapReduce Speedup        : {mr_tim['speedup']}x",
            f"   All-Maps Slot Time (ms)       : Static={sc.get('map_time_ms', 0):,} | Adaptive={ac.get('map_time_ms', 0):,}",
            f"   All-Reduces Slot Time (ms)    : Static={sc.get('reduce_time_ms', 0):,} | Adaptive={ac.get('reduce_time_ms', 0):,}",
            f"   Static Reducer SF             : {st_m['reducer_straggler_factor']} (CV={st_m['reducer_cv_pct']}%)",
            f"   Adaptive Reducer SF           : {ad_m['reducer_straggler_factor']} (CV={ad_m['reducer_cv_pct']}%)",
            f"   Reducer Bytes Distribution    : Static={st_m['reducer_part_bytes']}",
            f"                                   Adaptive={ad_m['reducer_part_bytes']}",
            "",
        ]

    lines += [
        "3. REUSABLE REPOSITORY (FOR PHASE 2 SeqClust & PHASE 3 ContigClust)",
        f"   Total Base Records Stored     : {cmp_res['ad_cnt']:,}",
        f"   10kb Analytics Windows (Fig7) : {len(cmp_res['bins']):,}",
        "====================================================================",
    ]

    report_txt = "\n".join(lines) + "\n"
    with open(os.path.join(rec, "p1_final_report.txt"), "w", encoding="utf-8", newline="\n") as f:
        f.write(report_txt)
    print(report_txt)

    return passed, match_rep


def main():
    parser = argparse.ArgumentParser(description="Stage 1.6 streaming verification and analytics.")
    parser.add_argument("--loc", required=True, help="Local p1out directory.")
    parser.add_argument("--meta", required=True, help="Local mr_meta directory.")
    parser.add_argument("--ver", required=True, help="Local verify directory.")
    parser.add_argument("--rec", required=True, help="Local records directory.")
    parser.add_argument(
        "--strict",
        dest="strict",
        action="store_true",
        default=True,
        help="Exit non-zero if any verification check fails (default).",
    )
    parser.add_argument(
        "--no-strict",
        dest="strict",
        action="store_false",
        help="Report verification failures without exiting non-zero.",
    )
    args = parser.parse_args()

    passed, match_rep = run_verification(args.loc, args.meta, args.ver, args.rec, strict=args.strict)
    if args.strict and not passed:
        sys.stderr.write(
            "ERROR: Strict verification failed: " + "; ".join(match_rep["failure_reasons"]) + "\n"
        )
        sys.exit(1)


if __name__ == "__main__":
    main()
