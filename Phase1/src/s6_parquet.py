#!/usr/bin/env python3
"""
s6_parquet.py — GenoBalance Stage 1.6 Reusable Columnar Parquet Repository Builder.

Streams `adaptive_all.tsv` in bounded 500k-row chunks into Snappy or Zstd
Parquet (`base_profiler_exact.parquet`) atomically via `.tmp` + `os.replace()`,
verifies row count against input, and records compression metrics.
"""

import argparse
import csv
import json
import os
import subprocess
import sys


SUPPORTED_COMPRESSIONS = ("snappy", "zstd")

COLS = [
    "chrom", "pos", "sample_id", "base_cov", "A_cov", "T_cov", "C_cov", "G_cov",
    "cigar_match", "cigar_mismatch", "cigar_del", "cigar_ins",
    "qual0", "qual1", "qual2", "qual3", "aligned_cov", "gc_pct",
]

DTYPES = {
    "chrom": str,
    "pos": "int64",
    "sample_id": str,
    **{c: "int32" for c in COLS[3:17]},
    "gc_pct": "float64",
}


def ensure_parquet_deps(install_deps=False):
    """Import pandas + pyarrow; only install via `sys.executable -m pip` if explicitly requested."""
    try:
        import pandas as pd
        import pyarrow as pa
        import pyarrow.parquet as pq
    except ImportError as exc:
        if not install_deps:
            raise ImportError(
                "Missing required dependencies for Parquet export (pandas and/or pyarrow). "
                f"Install them with `{sys.executable} -m pip install pandas pyarrow` "
                "or pass `--install-deps`."
            ) from exc
        print("  Installing pandas + pyarrow via python -m pip...")
        subprocess.check_call([sys.executable, "-m", "pip", "install", "-q", "pandas", "pyarrow"])
        import pandas as pd
        import pyarrow as pa
        import pyarrow.parquet as pq
    return pd, pa, pq


def iter_tsv_chunks(tsv_path, chunksize=500000, pd_mod=None):
    """Stream TSV chunks preserving literal string values like 'NA' and handling 0-row files."""
    if pd_mod is None:
        import pandas as pd_mod

    if not os.path.exists(tsv_path):
        raise FileNotFoundError(f"Input TSV not found: {tsv_path}")

    if os.path.getsize(tsv_path) == 0:
        return

    try:
        reader = pd_mod.read_csv(
            tsv_path,
            sep="\t",
            header=None,
            names=COLS,
            dtype=DTYPES,
            chunksize=chunksize,
            keep_default_na=False,
            na_filter=False,
            index_col=False,
            quoting=csv.QUOTE_NONE,
        )
        for chunk in reader:
            if len(chunk) > 0:
                yield chunk
    except pd_mod.errors.EmptyDataError:
        return


def build_parquet(
    ver_dir,
    repo_dir,
    rec_dir,
    install_deps=False,
    chunksize=500000,
    compression="snappy",
):
    if compression not in SUPPORTED_COMPRESSIONS:
        raise ValueError(
            f"Unsupported compression '{compression}'; expected one of {SUPPORTED_COMPRESSIONS}"
        )

    pd, pa, pq = ensure_parquet_deps(install_deps=install_deps)

    os.makedirs(repo_dir, exist_ok=True)
    os.makedirs(rec_dir, exist_ok=True)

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
        ("gc_pct", pa.float64()),
    ])

    tsv_path = os.path.join(ver_dir, "adaptive_all.tsv")
    gz_path = os.path.join(repo_dir, "base_profiler_exact.tsv.gz")
    parquet_path = os.path.join(repo_dir, "base_profiler_exact.parquet")
    tmp_parquet_path = parquet_path + ".tmp"

    rows_written = 0
    wrote_any = False
    try:
        with pq.ParquetWriter(tmp_parquet_path, schema, compression=compression) as writer:
            for chunk in iter_tsv_chunks(tsv_path, chunksize=chunksize, pd_mod=pd):
                table = pa.Table.from_pandas(chunk, schema=schema, preserve_index=False)
                writer.write_table(table)
                rows_written += len(chunk)
                wrote_any = True
            if not wrote_any:
                empty_table = pa.Table.from_pydict({c: [] for c in COLS}, schema=schema)
                writer.write_table(empty_table)

        if hasattr(pq, "ParquetFile"):
            pf = pq.ParquetFile(tmp_parquet_path)
            actual_rows = pf.metadata.num_rows
            if actual_rows != rows_written:
                raise RuntimeError(
                    f"Parquet row-count mismatch: wrote {rows_written} rows from TSV "
                    f"but Parquet metadata reports {actual_rows} rows"
                )

        os.replace(tmp_parquet_path, parquet_path)
    except Exception:
        if os.path.exists(tmp_parquet_path):
            os.remove(tmp_parquet_path)
        raise

    raw_sz = os.path.getsize(tsv_path)
    gz_sz = os.path.getsize(gz_path) if os.path.exists(gz_path) else 0
    pq_sz = os.path.getsize(parquet_path)
    pq_ratio = round(raw_sz / pq_sz, 2) if pq_sz else 0.0

    storage_info = {
        "raw_tsv_bytes": raw_sz,
        "gzip_tsv_bytes": gz_sz,
        "parquet_compression": compression,
        "parquet_bytes": pq_sz,
        "parquet_compression_ratio": pq_ratio,
        "gzip_compression_ratio": round(raw_sz / gz_sz, 2) if gz_sz else 0.0,
        "row_count": rows_written,
    }
    if compression == "snappy":
        storage_info["parquet_snappy_bytes"] = pq_sz
        storage_info["snappy_compression_ratio"] = pq_ratio
    elif compression == "zstd":
        storage_info["parquet_zstd_bytes"] = pq_sz
        storage_info["zstd_compression_ratio"] = pq_ratio

    with open(os.path.join(rec_dir, "storage_compression.json"), "w", encoding="utf-8", newline="\n") as f:
        json.dump(storage_info, f, indent=2)

    print(f"  Raw TSV size        : {raw_sz / (1024 * 1024):.2f} MB ({rows_written:,} rows)")
    if gz_sz:
        print(
            f"  TSV.GZ size         : {gz_sz / (1024 * 1024):.2f} MB "
            f"({storage_info['gzip_compression_ratio']}x compression)"
        )
    else:
        print("  TSV.GZ size         : not present (standalone run)")
    print(
        f"  Parquet+{compression:<6} size : {pq_sz / (1024 * 1024):.2f} MB "
        f"({pq_ratio}x compression)"
    )

    return storage_info


def main():
    parser = argparse.ArgumentParser(
        description="Build columnar Parquet repository for GenoBalance Stage 1.6."
    )
    parser.add_argument("--ver", required=True, help="Local verify directory.")
    parser.add_argument("--repo", required=True, help="Local repo directory.")
    parser.add_argument("--rec", required=True, help="Local records directory.")
    parser.add_argument(
        "--compression",
        choices=list(SUPPORTED_COMPRESSIONS),
        default="snappy",
        help="Parquet compression codec: snappy (default) or zstd.",
    )
    parser.add_argument(
        "--install-deps",
        action="store_true",
        default=False,
        help="Install pandas and pyarrow via python -m pip if absent.",
    )
    args = parser.parse_args()
    build_parquet(
        args.ver,
        args.repo,
        args.rec,
        install_deps=args.install_deps,
        compression=args.compression,
    )


if __name__ == "__main__":
    main()
