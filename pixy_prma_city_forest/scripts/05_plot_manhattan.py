#!/usr/bin/env python3
"""Manhattan (10 kb) + 500 kb FST tracks; annotate outliers with pi/dxy."""
from __future__ import annotations

import glob
import os
import sys

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

OUT = "/mnt/beegfs/cluster/scratch/kuckele/hummingbird_WGS/pixy_prma_city_forest"
RES = os.path.join(OUT, "results")
PLOT = os.path.join(RES, "plots")
os.makedirs(PLOT, exist_ok=True)


def read_concat(pattern: str) -> pd.DataFrame:
    files = sorted(glob.glob(pattern))
    if not files:
        raise SystemExit(f"No files: {pattern}")
    return pd.concat([pd.read_csv(f, sep="\t") for f in files], ignore_index=True)


def city_forest(df: pd.DataFrame) -> pd.DataFrame:
    if "pop1" not in df.columns:
        return df
    m = ((df["pop1"] == "city") & (df["pop2"] == "forest")) | (
        (df["pop1"] == "forest") & (df["pop2"] == "city")
    )
    return df.loc[m].copy()


def add_genome_coords(df: pd.DataFrame, chrom_order: list[str]) -> pd.DataFrame:
    df = df.copy()
    df["chromosome"] = df["chromosome"].astype(str)
    df["mid"] = (df["window_pos_1"].astype(float) + df["window_pos_2"].astype(float)) / 2.0
    offsets = {}
    cursor = 0.0
    chrom_spans = []
    for c in chrom_order:
        sub = df.loc[df["chromosome"] == c, "window_pos_2"]
        maxlen = float(sub.max()) if len(sub) else 0.0
        offsets[c] = cursor
        chrom_spans.append((c, cursor, cursor + maxlen))
        cursor += maxlen
    df["gpos"] = df.apply(lambda r: offsets.get(r["chromosome"], np.nan) + r["mid"], axis=1)
    return df, chrom_spans, cursor


def main() -> None:
    fst10 = pd.read_csv(os.path.join(RES, "fst_10kb_retained.tsv"), sep="\t")
    dxy10 = pd.read_csv(os.path.join(RES, "dxy_10kb_retained.tsv"), sep="\t")
    pi10 = pd.read_csv(os.path.join(RES, "pi_10kb_all.tsv"), sep="\t")
    outliers = pd.read_csv(os.path.join(RES, "fst_10kb_outliers_q99.tsv"), sep="\t")
    summary = {}
    with open(os.path.join(RES, "genome_wide_fst_summary.txt")) as fh:
        for line in fh:
            k, v = line.rstrip("\n").split("\t", 1)
            summary[k] = v
    thr = float(summary.get("outlier_threshold", "nan"))
    gw = float(summary.get("genome_wide_hudson_fst", "nan"))

    # 500 kb from results or concat
    fst500_path = os.path.join(RES, "fst_500kb_all.tsv")
    if os.path.exists(fst500_path):
        fst500 = pd.read_csv(fst500_path, sep="\t")
    else:
        fst500 = read_concat(os.path.join(OUT, "pixy/500kb/*_500kb_fst.txt"))
    fst500 = city_forest(fst500)
    dxy500 = city_forest(read_concat(os.path.join(OUT, "pixy/500kb/*_500kb_dxy.txt")))
    pi500 = read_concat(os.path.join(OUT, "pixy/500kb/*_500kb_pi.txt"))

    chrom_order = list(
        pd.read_csv(os.path.join(OUT, "chroms/autosomes.txt"), header=None)[0].astype(str)
    )

    # Join pi/dxy onto 10kb FST / outliers
    key = ["chromosome", "window_pos_1", "window_pos_2"]
    dxy_j = dxy10[key + ["avg_dxy", "no_sites"]].drop_duplicates(key)
    pi_city = pi10.loc[pi10["pop"] == "city", key + ["avg_pi", "no_sites"]].rename(
        columns={"avg_pi": "avg_pi_city", "no_sites": "no_sites_pi_city"}
    )
    pi_for = pi10.loc[pi10["pop"] == "forest", key + ["avg_pi", "no_sites"]].rename(
        columns={"avg_pi": "avg_pi_forest", "no_sites": "no_sites_pi_forest"}
    )

    def annotate(df: pd.DataFrame) -> pd.DataFrame:
        out = df.merge(dxy_j, on=key, how="left")
        out = out.merge(pi_city, on=key, how="left")
        out = out.merge(pi_for, on=key, how="left")
        return out

    fst10_ann = annotate(fst10)
    outliers_ann = annotate(outliers)
    outliers_ann.to_csv(
        os.path.join(RES, "fst_10kb_outliers_q99_annotated.tsv"), sep="\t", index=False
    )
    # also write a lean plot-ready 10kb table
    fst10_ann.to_csv(os.path.join(RES, "fst_10kb_retained_annotated.tsv"), sep="\t", index=False)

    # Flag multi-window support: consecutive outlier windows on same chrom
    o = outliers_ann.sort_values(["chromosome", "window_pos_1"]).copy()
    o["cluster_id"] = 0
    cid = 0
    prev_c, prev_end = None, None
    clusters = []
    for _, r in o.iterrows():
        if prev_c == r["chromosome"] and prev_end is not None and int(r["window_pos_1"]) <= int(prev_end) + 1:
            pass
        else:
            cid += 1
        clusters.append(cid)
        prev_c = r["chromosome"]
        prev_end = int(r["window_pos_2"])
    o["cluster_id"] = clusters
    cl_sizes = o.groupby("cluster_id").size().rename("cluster_n_windows")
    o = o.merge(cl_sizes, left_on="cluster_id", right_index=True)
    o.to_csv(os.path.join(RES, "fst_10kb_outliers_q99_annotated.tsv"), sep="\t", index=False)

    # ---- plots ----
    fst10_g, spans10, xmax10 = add_genome_coords(fst10_ann, chrom_order)
    out_g, _, _ = add_genome_coords(outliers_ann, chrom_order)
    fst500_g, spans500, xmax500 = add_genome_coords(fst500, chrom_order)

    # Panel figure: 10kb manhattan + 500kb track
    fig, axes = plt.subplots(
        2, 1, figsize=(14, 7), sharex=False, gridspec_kw={"height_ratios": [2.2, 1.2]}
    )

    # 10 kb
    ax = axes[0]
    colors = ["#4C78A8", "#72B7B2"]
    for i, c in enumerate(chrom_order):
        sub = fst10_g.loc[fst10_g["chromosome"] == c]
        ax.scatter(
            sub["gpos"],
            sub["avg_hudson_fst"],
            s=2,
            c=colors[i % 2],
            linewidths=0,
            alpha=0.55,
            rasterized=True,
        )
    ax.scatter(
        out_g["gpos"],
        out_g["avg_hudson_fst"],
        s=8,
        c="#E45756",
        linewidths=0,
        alpha=0.85,
        label=f"99th pct outliers (n={len(out_g)})",
        zorder=3,
        rasterized=True,
    )
    ax.axhline(thr, color="#E45756", ls="--", lw=0.9, alpha=0.9, label=f"q99 = {thr:.3f}")
    ax.axhline(0, color="grey", lw=0.6, alpha=0.7)
    ax.set_ylabel("Hudson FST (10 kb)")
    ax.set_title(
        f"PRMA city vs forest — windowed Hudson FST\n"
        f"genome-wide Σnum/Σden = {gw:.4g}; red = 99th-percentile outliers"
    )
    ax.set_xlim(0, xmax10)
    ax.legend(loc="upper right", frameon=False, fontsize=8)
    # chrom ticks
    xticks, xlabels = [], []
    for c, start, end in spans10:
        mid = (start + end) / 2
        if end - start > 5e6:  # label larger chroms only
            xticks.append(mid)
            # short label: last digits of accession
            xlabels.append(c.replace("NC_044", "").replace(".1", ""))
    ax.set_xticks(xticks)
    ax.set_xticklabels(xlabels, fontsize=7)
    ax.set_xlabel("Chromosome (NC_044###)")

    # 500 kb track
    ax = axes[1]
    for i, c in enumerate(chrom_order):
        sub = fst500_g.loc[fst500_g["chromosome"] == c].sort_values("gpos")
        ax.plot(sub["gpos"], sub["avg_hudson_fst"], color=colors[i % 2], lw=0.9, alpha=0.9)
    ax.axhline(0, color="grey", lw=0.6, alpha=0.7)
    ax.set_ylabel("Hudson FST (500 kb)")
    ax.set_xlabel("Genomic position (concatenated autosomes)")
    ax.set_xlim(0, xmax500)
    ax.set_title("500 kb window track (same city–forest contrast)")

    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(os.path.join(PLOT, f"fst_manhattan_10kb_and_500kb.{ext}"), dpi=200)
    plt.close(fig)

    # Separate cleaner 10kb-only and 500kb-only
    fig, ax = plt.subplots(figsize=(14, 3.8))
    for i, c in enumerate(chrom_order):
        sub = fst10_g.loc[fst10_g["chromosome"] == c]
        ax.scatter(sub["gpos"], sub["avg_hudson_fst"], s=2, c=colors[i % 2], linewidths=0, alpha=0.55, rasterized=True)
    ax.scatter(out_g["gpos"], out_g["avg_hudson_fst"], s=8, c="#E45756", linewidths=0, alpha=0.85, zorder=3, rasterized=True)
    ax.axhline(thr, color="#E45756", ls="--", lw=0.9, alpha=0.9)
    ax.axhline(0, color="grey", lw=0.6, alpha=0.7)
    ax.set_ylabel("Hudson FST")
    ax.set_title("10 kb Hudson FST Manhattan (PRMA city vs forest)")
    ax.set_xlim(0, xmax10)
    ax.set_xticks(xticks)
    ax.set_xticklabels(xlabels, fontsize=7)
    ax.set_xlabel("Chromosome (NC_044###)")
    fig.tight_layout()
    fig.savefig(os.path.join(PLOT, "fst_manhattan_10kb.png"), dpi=200)
    fig.savefig(os.path.join(PLOT, "fst_manhattan_10kb.pdf"))
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(14, 3.2))
    for i, c in enumerate(chrom_order):
        sub = fst500_g.loc[fst500_g["chromosome"] == c].sort_values("gpos")
        ax.plot(sub["gpos"], sub["avg_hudson_fst"], color=colors[i % 2], lw=1.0, alpha=0.95)
    ax.axhline(0, color="grey", lw=0.6, alpha=0.7)
    ax.set_ylabel("Hudson FST")
    ax.set_title("500 kb Hudson FST track (PRMA city vs forest)")
    ax.set_xlim(0, xmax500)
    ax.set_xlabel("Genomic position (concatenated autosomes)")
    fig.tight_layout()
    fig.savefig(os.path.join(PLOT, "fst_track_500kb.png"), dpi=200)
    fig.savefig(os.path.join(PLOT, "fst_track_500kb.pdf"))
    plt.close(fig)

    n_clust = int((o["cluster_n_windows"] >= 2).sum())
    n_single = int((o["cluster_n_windows"] == 1).sum())
    print(f"Wrote plots to {PLOT}")
    print(f"Annotated outliers: {len(outliers_ann)}")
    print(f"Outlier windows in multi-window clusters: {n_clust}")
    print(f"Singleton outlier windows: {n_single}")
    print(f"Pi/Dxy already computed by PIXY in same windows: YES")


if __name__ == "__main__":
    main()
