#!/usr/bin/env python3
"""
s6_parquet.py — Stage 1.6 Reusable Columnar Parquet Repository Builder.

Streams `adaptive_all.tsv` in bounded 500k-row chunks into Snappy-compressed
Parquet (`base_profiler_exact.parquet`) and records compression metrics.
"""

import argparse
import json
import os
import subprocess


def ensure_parquet_deps():
    """Import pandas + pyarrow, installing on demand if absent on master."""
    try:
        import pandas as pd
        import pyarrow as pa
        import pyarrow.parquet as pq
    except ImportError:
        print("  Installing pandas + pyarrow for Snappy Columnar Parquet...")
        subprocess.check_call(["pip", "install", "-q", "pandas", "pyarrow"])
        import pandas as pd
        import pyarrow as pa
        import pyarrow.parquet as pq
    return pd, pa, pq


def build_parquet(ver_dir, repo_dir, rec_dir):
    pd, pa, pq = ensure_parquet_deps()

    cols = [
        "chrom", "pos", "sample_id", "base_cov", "A_cov", "T_cov", "C_cov", "G_cov",
        "cigar_match", "cigar_mismatch", "cigar_del", "cigar_ins",
        "qual0", "qual1", "qual2", "qual3", "aligned_cov", "gc_pct",
    ]
    dtypes = {
        "chrom": str,
        "pos": "int64",
        "sample_id": str,
        **{c: "int32" for c in cols[3:17]},
        "gc_pct": "float32",
    }
    schema = pa.schema([
        ("chrom", pa.string()),
        ("pos", pa.int64()),
        ("sample_id", pa.string()),
        ("base_cov", pa.int32()),
        ("A_cov", pa.int32()),
        ("T_cov", pa.int32()),
        ("C_cov", pa.int32()),
        ("G_cov", pa.int32()),
        ("cigar_match", pa.int32()),
        ("cigar_mismatch", pa.int32()),
        ("cigar_del", pa.int32()),
        ("cigar_ins", pa.int32()),
        ("qual0", pa.int32()),
        ("qual1", pa.int32()),
        ("qual2", pa.int32()),
        ("qual3", pa.int32()),
        ("aligned_cov", pa.int32()),
        ("gc_pct", pa.float32()),
    ])

    tsv_path = os.path.join(ver_dir, "adaptive_all.tsv")
    gz_path = os.path.join(repo_dir, "base_profiler_exact.tsv.gz")
    parquet_path = os.path.join(repo_dir, "base_profiler_exact.parquet")

    writer = pq.ParquetWriter(parquet_path, schema, compression="snappy")
    for chunk in pd.read_csv(
        tsv_path, sep="\t", header=None, names=cols, dtype=dtypes, chunksize=500000
    ):
        table = pa.Table.from_pandas(chunk, schema=schema, preserve_index=False)
        writer.write_table(table)
    writer.close()

    raw_sz = os.path.getsize(tsv_path)
    gz_sz = os.path.getsize(gz_path)
    pq_sz = os.path.getsize(parquet_path)

    storage_info = {
        "raw_tsv_bytes": raw_sz,
        "gzip_tsv_bytes": gz_sz,
        "parquet_snappy_bytes": pq_sz,
        "snappy_compression_ratio": round(raw_sz / pq_sz, 2) if pq_sz else 0,
    }
    with open(os.path.join(rec_dir, "storage_compression.json"), "w", encoding="utf-8", newline="\n") as f:
        json.dump(storage_info, f, indent=2)

    print(f"  Raw TSV size        : {raw_sz / (1024 * 1024):.2f} MB")
    print(f"  TSV.GZ size         : {gz_sz / (1024 * 1024):.2f} MB")
    print(f"  Parquet+Snappy size : {pq_sz / (1024 * 1024):.2f} MB ({storage_info['snappy_compression_ratio']}x compression)")


def main():
    parser = argparse.ArgumentParser(description="Build Snappy Parquet repository for Stage 1.6.")
    parser.add_argument("--ver", required=True, help="Local verify directory.")
    parser.add_argument("--repo", required=True, help="Local repo directory.")
    parser.add_argument("--rec", required=True, help="Local records directory.")
    args = parser.parse_args()
    build_parquet(args.ver, args.repo, args.rec)


if __name__ == "__main__":
    main()
