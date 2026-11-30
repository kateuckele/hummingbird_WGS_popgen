#!/usr/bin/env python3
"""Genome-wide Hudson FST (sum num/sum den), window filters, 99th-pct outliers."""
from __future__ import annotations

import argparse
import glob
import os
import sys

import numpy as np
import pandas as pd


def read_concat(pattern: str) -> pd.DataFrame:
    files = sorted(glob.glob(pattern))
    if not files:
        raise SystemExit(f"No files matched: {pattern}")
    frames = []
    for f in files:
        df = pd.read_csv(f, sep="\t")
        df["_source"] = os.path.basename(f)
        frames.append(df)
    return pd.concat(frames, ignore_index=True)


def main() -> None:
    p = argparse.ArgumentParser()
    p.add_argument("--pixy-10kb-dir", required=True)
    p.add_argument("--pixy-500kb-dir", required=True)
    p.add_argument("--outdir", required=True)
    p.add_argument("--min-snps", type=int, default=10)
    p.add_argument("--min-callable-frac", type=float, default=0.10)
    p.add_argument("--window-size-10kb", type=int, default=10000)
    p.add_argument("--outlier-quantile", type=float, default=0.99)
    args = p.parse_args()
    os.makedirs(args.outdir, exist_ok=True)

    fst = read_concat(os.path.join(args.pixy_10kb_dir, "*_10kb_fst.txt"))
    dxy = read_concat(os.path.join(args.pixy_10kb_dir, "*_10kb_dxy.txt"))
    pi = read_concat(os.path.join(args.pixy_10kb_dir, "*_10kb_pi.txt"))

    # Prefer city-forest contrast if multiple pop pairs somehow appear
    if {"pop1", "pop2"}.issubset(fst.columns):
        pair = ((fst["pop1"] == "city") & (fst["pop2"] == "forest")) | (
            (fst["pop1"] == "forest") & (fst["pop2"] == "city")
        )
        fst = fst.loc[pair].copy()
    if {"pop1", "pop2"}.issubset(dxy.columns):
        pair = ((dxy["pop1"] == "city") & (dxy["pop2"] == "forest")) | (
            (dxy["pop1"] == "forest") & (dxy["pop2"] == "city")
        )
        dxy = dxy.loc[pair].copy()

    need = {"hudson_fst_num", "hudson_fst_den", "no_snps"}
    missing = need - set(fst.columns)
    if missing:
        raise SystemExit(f"FST table missing columns {missing}; have {list(fst.columns)}")

    # SNP filter for FST windows
    fst["no_snps"] = pd.to_numeric(fst["no_snps"], errors="coerce")
    fst["hudson_fst_num"] = pd.to_numeric(fst["hudson_fst_num"], errors="coerce")
    fst["hudson_fst_den"] = pd.to_numeric(fst["hudson_fst_den"], errors="coerce")
    if "avg_wc_fst" in fst.columns:
        fst.rename(columns={"avg_wc_fst": "avg_fst_legacy"}, inplace=True)
    # hudson avg often named avg_hudson_fst or similar
    fst_col = None
    for c in ("avg_hudson_fst", "avg_fst", "hudson_fst"):
        if c in fst.columns:
            fst_col = c
            break
    if fst_col is None:
        # derive per-window fst from components when den>0
        fst["avg_hudson_fst"] = np.where(
            fst["hudson_fst_den"] > 0,
            fst["hudson_fst_num"] / fst["hudson_fst_den"],
            np.nan,
        )
        fst_col = "avg_hudson_fst"

    fst_keep = fst[fst["no_snps"] >= args.min_snps].copy()

    # Genome-wide FST = sum(num)/sum(den) over retained windows (Bhatia et al.)
    num_sum = fst_keep["hudson_fst_num"].sum(skipna=True)
    den_sum = fst_keep["hudson_fst_den"].sum(skipna=True)
    gw_fst = float(num_sum / den_sum) if den_sum and den_sum > 0 else float("nan")

    # Dxy callable filter: prefer explicit site counts
    dxy_keep = dxy.copy()
    callable_col = None
    for c in ("no_sites", "count_comparisons", "n_sites", "sites"):
        if c in dxy.columns:
            callable_col = c
            break
    if callable_col is not None:
        dxy_keep[callable_col] = pd.to_numeric(dxy_keep[callable_col], errors="coerce")
        min_sites = args.min_callable_frac * args.window_size_10kb
        # If count_comparisons is pairwise counts, scale roughly; for no_sites it's site count
        if callable_col == "count_comparisons":
            # fallback: require comparisons implying >=10% sites roughly is messy; use no_sites if present
            pass
        dxy_keep = dxy_keep[dxy_keep[callable_col] >= min_sites].copy()

    # Outliers: 99th percentile of retained windowed FST
    vals = pd.to_numeric(fst_keep[fst_col], errors="coerce").dropna()
    thr = float(vals.quantile(args.outlier_quantile)) if len(vals) else float("nan")
    outliers = fst_keep[pd.to_numeric(fst_keep[fst_col], errors="coerce") >= thr].copy()

    # Write outputs
    summary_path = os.path.join(args.outdir, "genome_wide_fst_summary.txt")
    with open(summary_path, "w") as fh:
        fh.write(f"n_fst_windows_raw\t{len(fst)}\n")
        fh.write(f"n_fst_windows_ge_{args.min_snps}_snps\t{len(fst_keep)}\n")
        fh.write(f"sum_hudson_fst_num\t{num_sum}\n")
        fh.write(f"sum_hudson_fst_den\t{den_sum}\n")
        fh.write(f"genome_wide_hudson_fst\t{gw_fst}\n")
        fh.write(f"fst_column\t{fst_col}\n")
        fh.write(f"outlier_quantile\t{args.outlier_quantile}\n")
        fh.write(f"outlier_threshold\t{thr}\n")
        fh.write(f"n_outliers\t{len(outliers)}\n")
        fh.write(f"n_dxy_windows_raw\t{len(dxy)}\n")
        fh.write(f"n_dxy_windows_retained\t{len(dxy_keep)}\n")
        fh.write(f"dxy_callable_col\t{callable_col}\n")

    fst_keep.to_csv(os.path.join(args.outdir, "fst_10kb_retained.tsv"), sep="\t", index=False)
    dxy_keep.to_csv(os.path.join(args.outdir, "dxy_10kb_retained.tsv"), sep="\t", index=False)
    pi.to_csv(os.path.join(args.outdir, "pi_10kb_all.tsv"), sep="\t", index=False)
    outliers.to_csv(os.path.join(args.outdir, "fst_10kb_outliers_q99.tsv"), sep="\t", index=False)

    # BED for outliers (0-based half-open if window_pos_1 is 1-based inclusive)
    bed = outliers.copy()
    if {"chromosome", "window_pos_1", "window_pos_2"}.issubset(bed.columns):
        with open(os.path.join(args.outdir, "fst_10kb_outliers_q99.bed"), "w") as fh:
            for _, r in bed.iterrows():
                start = int(r["window_pos_1"]) - 1
                end = int(r["window_pos_2"])
                name = f"{r['chromosome']}:{int(r['window_pos_1'])}-{int(r['window_pos_2'])}"
                score = r[fst_col]
                fh.write(f"{r['chromosome']}\t{start}\t{end}\t{name}\t{score}\n")

    # Also concat 500kb for plotting convenience
    try:
        fst500 = read_concat(os.path.join(args.pixy_500kb_dir, "*_500kb_fst.txt"))
        fst500.to_csv(os.path.join(args.outdir, "fst_500kb_all.tsv"), sep="\t", index=False)
    except SystemExit as e:
        print(f"WARNING: {e}", file=sys.stderr)

    print(f"genome_wide_hudson_fst\t{gw_fst}")
    print(f"outlier_threshold_q99\t{thr}")
    print(f"n_outliers\t{len(outliers)}")
    print(f"Wrote summary to {summary_path}")


if __name__ == "__main__":
    main()
