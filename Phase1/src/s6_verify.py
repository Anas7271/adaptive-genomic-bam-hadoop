#!/usr/bin/env python3
"""
s6_verify.py — Stage 1.6 Streaming O(1)-RAM Output Matching & Samaddar Alg 3 Validator.

Performs three-way verification without loading multi-million-row TSVs into RAM:
  1. Static vs Adaptive two-pointer 18-column comparison + SHA-256 bit-identical check
  2. Samaddar Alg 3 conservation invariants (base_cov == M+X+D+I == q0+q1+q2+q3)
  3. Ground-truth comparison against `samtools mpileup` (`aligned_cov`)
  4. Samaddar Fig 7 10kb window analytics & Phase 1 final summary reports
"""

import argparse
import hashlib
import json
import os
import statistics


def sha256_file(path):
    """Stream-compute SHA-256 digest of a file."""
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def iter_bp(path):
    """Yield ((chrom, pos, sample_id), 15 value columns) from sorted 18-col TSV."""
    with open(path, "r", encoding="utf-8") as f:
        for line in f:
            p = line.rstrip("\n").split("\t")
            if len(p) < 18:
                continue
            yield (p[0], int(p[1]), p[2]), p[3:18]


def key_lt(k1, k2):
    """Compare (chrom, pos, sample) in LC_ALL=C chrom + numeric pos order."""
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


def check_invariants(vals):
    """Verify Samaddar Alg 3 internal conservation laws on a single position."""
    bc = int(vals[0])
    cig = int(vals[5]) + int(vals[6]) + int(vals[7]) + int(vals[8])
    qul = int(vals[9]) + int(vals[10]) + int(vals[11]) + int(vals[12])
    return bc == cig and bc == qul


def add_window_bin(bins, key, vals):
    """Accumulate per-base counts into 10kb genomic windows."""
    c, pos, _ = key
    b_start = ((pos - 1) // 10000) * 10000 + 1
    bk = (c, b_start)
    if bk not in bins:
        bins[bk] = [0, 0, 0, 0, 0, 0, 0]
    b = bins[bk]
    b[0] += 1
    b[1] += int(vals[13])  # aligned_cov
    b[2] += int(vals[3]) + int(vals[4])  # G + C
    b[3] += int(vals[1]) + int(vals[2]) + int(vals[3]) + int(vals[4])  # A+T+C+G
    b[4] += int(vals[10]) + 2 * int(vals[11]) + 3 * int(vals[12])  # weighted qbin
    b[5] += int(vals[0])  # base_cov
    b[6] += int(vals[6])  # mismatches


def compare_static_adaptive(st_path, ad_path):
    """Two-pointer streaming compare of Static vs Adaptive outputs and Fig 7 binning."""
    st_it = iter_bp(st_path)
    ad_it = iter_bp(ad_path)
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
    }


def write_window_analytics(bins, rec_dir):
    """Write 10kb window analytics TSV and extract chr1 CNV query summary."""
    win_path = os.path.join(rec_dir, "window_analytics_10kb.tsv")
    cnv_windows = []
    with open(win_path, "w", encoding="utf-8", newline="\n") as f:
        f.write("chrom\twin_start\twin_end\tcovered_bases\tmean_depth\tgc_pct\tmean_qual_bin\tmismatch_rate_pct\n")
        for c, bs in sorted(bins.keys()):
            nb, scov, sgc, satcg, swq, sqc, smm = bins[(c, bs)]
            mean_d = round(scov / nb, 3) if nb else 0.0
            gc_p = round(sgc / satcg * 100.0, 2) if satcg else 0.0
            mq = round(swq / sqc, 3) if sqc else 0.0
            mm_r = round(smm / scov * 100.0, 3) if scov else 0.0
            f.write(f"{c}\t{bs}\t{bs + 9999}\t{nb}\t{mean_d}\t{gc_p}\t{mq}\t{mm_r}\n")
            if c == "1" and 2100000 <= bs <= 3100000:
                cnv_windows.append((bs, mean_d, gc_p, mq))
    return cnv_windows


def iter_gt(path):
    """Yield ((chrom, pos), depth) for non-zero mpileup positions."""
    if not os.path.exists(path):
        return
    with open(path, "r", encoding="utf-8") as f:
        for line in f:
            p = line.strip().split("\t")
            if len(p) >= 3:
                d = int(p[2])
                if d > 0:
                    yield (p[0], int(p[1])), d


def iter_ad_cov(path):
    """Yield ((chrom, pos), aligned_cov) for non-zero BaseProfiler positions."""
    with open(path, "r", encoding="utf-8") as f:
        for line in f:
            p = line.rstrip("\n").split("\t")
            if len(p) < 17:
                continue
            ac = int(p[16])
            if ac > 0:
                yield (p[0], int(p[1])), ac


def compare_mpileup_ground_truth(gt_path, ad_path):
    """Streaming two-pointer comparison against `samtools mpileup` depths."""
    gt_it = iter_gt(gt_path)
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
        "positions_checked": gt_checked,
        "exact_coverage_matches": gt_exact,
        "concordance_pct": gt_pct,
        "max_abs_diff": max_abs_err,
        "sample_mismatches": gt_mismatches,
    }


def load_or_merge_mr_timings(meta_dir):
    """Load mr_timings.json or rebuild it from stat_timing.json + adap_timing.json."""
    st_file = os.path.join(meta_dir, "stat_timing.json")
    ad_file = os.path.join(meta_dir, "adap_timing.json")
    tim_file = os.path.join(meta_dir, "mr_timings.json")

    if os.path.exists(st_file) and os.path.exists(ad_file):
        with open(st_file, "r", encoding="utf-8") as f:
            st = json.load(f)
        with open(ad_file, "r", encoding="utf-8") as f:
            ad = json.load(f)
        ad_w = ad["wall_clock_sec"]
        st_sf = st["reducer_straggler_factor"]
        mr_tim = {
            "mode": "merged_in_p16",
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

    if os.path.exists(tim_file):
        with open(tim_file, "r", encoding="utf-8") as f:
            return json.load(f)
    return {}


def main():
    parser = argparse.ArgumentParser(description="Stage 1.6 streaming verification and analytics.")
    parser.add_argument("--loc", required=True, help="Local p1out directory.")
    parser.add_argument("--meta", required=True, help="Local mr_meta directory.")
    parser.add_argument("--ver", required=True, help="Local verify directory.")
    parser.add_argument("--rec", required=True, help="Local records directory.")
    args = parser.parse_args()

    st_path = os.path.join(args.ver, "static_all.tsv")
    ad_path = os.path.join(args.ver, "adaptive_all.tsv")
    gt_path = os.path.join(args.ver, "mpileup_gt.tsv")

    st_sha = sha256_file(st_path)
    ad_sha = sha256_file(ad_path)

    cmp_res = compare_static_adaptive(st_path, ad_path)
    cnv_windows = write_window_analytics(cmp_res["bins"], args.rec)
    gt_rep = compare_mpileup_ground_truth(gt_path, ad_path)

    u_keys = cmp_res["unique_keys"]
    match_pct = round(cmp_res["exact_match"] / u_keys * 100.0, 6) if u_keys else 0.0

    match_rep = {
        "static_vs_adaptive": {
            "static_rows": cmp_res["st_cnt"],
            "adaptive_rows": cmp_res["ad_cnt"],
            "unique_keys": u_keys,
            "exact_all_col_matches": cmp_res["exact_match"],
            "match_pct": match_pct,
            "static_sha256": st_sha,
            "adaptive_sha256": ad_sha,
            "sha256_identical": (st_sha == ad_sha),
            "sample_diffs": cmp_res["diff_samples"],
        },
        "samaddar_alg3_invariants": {
            "static_conservation_passed": f"{cmp_res['st_inv']}/{cmp_res['st_cnt']}",
            "adaptive_conservation_passed": f"{cmp_res['ad_inv']}/{cmp_res['ad_cnt']}",
        },
        "samtools_mpileup_ground_truth": gt_rep,
        "samaddar_fig7_query_1_2100kb_3100kb": {
            "windows_evaluated": len(cnv_windows),
            "mean_depth": round(statistics.mean([w[1] for w in cnv_windows]), 2) if cnv_windows else 0,
            "max_window_depth": max([w[1] for w in cnv_windows]) if cnv_windows else 0,
            "mean_gc_pct": round(statistics.mean([w[2] for w in cnv_windows]), 2) if cnv_windows else 0,
        },
    }

    with open(os.path.join(args.rec, "p1_match_report.json"), "w", encoding="utf-8", newline="\n") as f:
        json.dump(match_rep, f, indent=2)

    mr_tim = load_or_merge_mr_timings(args.meta)
    bal_file = os.path.join(args.loc, "balance.json")
    rf_file = os.path.join(args.loc, "rf_info.json")
    bal = json.load(open(bal_file, "r", encoding="utf-8")) if os.path.exists(bal_file) else {}
    rf = json.load(open(rf_file, "r", encoding="utf-8")) if os.path.exists(rf_file) else {}

    final_summary = {
        "project_phase": "Phase 1 Complete (Samaddar BaseProfiler + Adaptive & HLPT Extensions)",
        "stage_1_1_sampling": "2% Cochran-validated (-F 0x400 -q 20) + Min-Max normalized",
        "stage_1_2_rf_regressor": rf,
        "stage_1_3_genome_partitioning": bal,
        "stage_1_5_hadoop_mapreduce": mr_tim,
        "stage_1_6_verification": match_rep,
    }
    with open(os.path.join(args.rec, "p1_final_summary.json"), "w", encoding="utf-8", newline="\n") as f:
        json.dump(final_summary, f, indent=2)

    lines = [
        "====================================================================",
        "  PHASE 1 FINAL EXECUTION & VERIFICATION REPORT",
        "  (Samaddar et al. 2019 BaseProfiler + Adaptive Sampling + HLPT)",
        "====================================================================",
        "",
        "1. OUTPUT MATCHING & CORRECTNESS VALIDATION",
        f"   Static vs Adaptive Rows       : {cmp_res['st_cnt']:,} vs {cmp_res['ad_cnt']:,}",
        f"   Exact 18-Col <K1R,V1R> Match  : {cmp_res['exact_match']:,} / {u_keys:,} ({match_pct}%)",
        f"   SHA-256 Bit-Identical Check   : {st_sha == ad_sha}",
        f"   Samaddar Alg 3 Invariants OK  : {cmp_res['ad_inv']:,} / {cmp_res['ad_cnt']:,}",
        f"   Samtools mpileup Concordance  : {gt_rep['exact_coverage_matches']:,} / {gt_rep['positions_checked']:,} ({gt_rep['concordance_pct']}%)",
        f"   Max Coverage Discrepancy      : {gt_rep['max_abs_diff']} reads",
        "",
    ]

    if mr_tim:
        st_m = mr_tim["static_samaddar"]
        ad_m = mr_tim["adaptive_proposed"]
        sc = st_m.get("counters", {})
        ac = ad_m.get("counters", {})
        lines += [
            "2. HADOOP MAPREDUCE PERFORMANCE COMPARISON (A/B TEST)",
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
    with open(os.path.join(args.rec, "p1_final_report.txt"), "w", encoding="utf-8", newline="\n") as f:
        f.write(report_txt)
    print(report_txt)


if __name__ == "__main__":
    main()
