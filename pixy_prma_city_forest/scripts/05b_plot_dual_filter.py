#!/usr/bin/env python3
"""Manhattan with dual filter: FST>=0.2 AND multi-window (>=2 adjacent 10kb)."""
from __future__ import annotations

import os
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

OUT = "/mnt/beegfs/cluster/scratch/kuckele/hummingbird_WGS/pixy_prma_city_forest"
RES = os.path.join(OUT, "results")
PLOT = os.path.join(RES, "plots")
os.makedirs(PLOT, exist_ok=True)

FST_MIN = 0.2
MIN_WINDOWS = 2


def add_genome_coords(df: pd.DataFrame, chrom_order: list[str]):
    df = df.copy()
    df["chromosome"] = df["chromosome"].astype(str)
    df["mid"] = (df["window_pos_1"].astype(float) + df["window_pos_2"].astype(float)) / 2.0
    offsets = {}
    cursor = 0.0
    spans = []
    for c in chrom_order:
        sub = df.loc[df["chromosome"] == c, "window_pos_2"]
        maxlen = float(sub.max()) if len(sub) else 0.0
        offsets[c] = cursor
        spans.append((c, cursor, cursor + maxlen))
        cursor += maxlen
    df["gpos"] = df.apply(lambda r: offsets.get(r["chromosome"], np.nan) + r["mid"], axis=1)
    return df, spans, cursor


def cluster_adjacent(df: pd.DataFrame) -> pd.DataFrame:
    df = df.sort_values(["chromosome", "window_pos_1"]).copy()
    cid = 0
    prev_c, prev_end = None, None
    ids = []
    for _, r in df.iterrows():
        if prev_c == r["chromosome"] and prev_end is not None and int(r["window_pos_1"]) <= int(prev_end) + 1:
            pass
        else:
            cid += 1
        ids.append(cid)
        prev_c = r["chromosome"]
        prev_end = int(r["window_pos_2"])
    df["cluster_id"] = ids
    sizes = df.groupby("cluster_id").size().rename("cluster_n_windows")
    return df.merge(sizes, left_on="cluster_id", right_index=True)


def main() -> None:
    ann_path = os.path.join(RES, "fst_10kb_retained_annotated.tsv")
    if os.path.exists(ann_path):
        fst10 = pd.read_csv(ann_path, sep="\t")
    else:
        fst10 = pd.read_csv(os.path.join(RES, "fst_10kb_retained.tsv"), sep="\t")
        # join pi/dxy if present
        dxy = pd.read_csv(os.path.join(RES, "dxy_10kb_retained.tsv"), sep="\t")
        pi = pd.read_csv(os.path.join(RES, "pi_10kb_all.tsv"), sep="\t")
        key = ["chromosome", "window_pos_1", "window_pos_2"]
        fst10 = fst10.merge(dxy[key + ["avg_dxy", "no_sites"]].drop_duplicates(key), on=key, how="left")
        pc = pi.loc[pi["pop"] == "city", key + ["avg_pi"]].rename(columns={"avg_pi": "avg_pi_city"})
        pf = pi.loc[pi["pop"] == "forest", key + ["avg_pi"]].rename(columns={"avg_pi": "avg_pi_forest"})
        fst10 = fst10.merge(pc, on=key, how="left").merge(pf, on=key, how="left")

    fst500 = pd.read_csv(os.path.join(RES, "fst_500kb_all.tsv"), sep="\t")
    if {"pop1", "pop2"}.issubset(fst500.columns):
        fst500 = fst500[
            ((fst500["pop1"] == "city") & (fst500["pop2"] == "forest"))
            | ((fst500["pop1"] == "forest") & (fst500["pop2"] == "city"))
        ].copy()

    chrom_order = list(pd.read_csv(os.path.join(OUT, "chroms/autosomes.txt"), header=None)[0].astype(str))

    # Dual filter candidates: FST>=0.2, then keep only windows in clusters with >=2
    hi = fst10[fst10["avg_hudson_fst"] >= FST_MIN].copy()
    hi = cluster_adjacent(hi)
    dual = hi[hi["cluster_n_windows"] >= MIN_WINDOWS].copy()
    dual.to_csv(os.path.join(RES, "fst_10kb_dual_filter_fst0.2_multiwindow.tsv"), sep="\t", index=False)

    # cluster summary
    cl = (
        dual.groupby("cluster_id")
        .agg(
            n_windows=("cluster_n_windows", "first"),
            chrom=("chromosome", "first"),
            start=("window_pos_1", "min"),
            end=("window_pos_2", "max"),
            max_fst=("avg_hudson_fst", "max"),
            mean_fst=("avg_hudson_fst", "mean"),
            mean_dxy=("avg_dxy", "mean") if "avg_dxy" in dual.columns else ("avg_hudson_fst", "mean"),
        )
        .reset_index()
    )
    if "avg_dxy" in dual.columns:
        cl = (
            dual.groupby("cluster_id")
            .agg(
                n_windows=("cluster_n_windows", "first"),
                chrom=("chromosome", "first"),
                start=("window_pos_1", "min"),
                end=("window_pos_2", "max"),
                max_fst=("avg_hudson_fst", "max"),
                mean_fst=("avg_hudson_fst", "mean"),
                mean_dxy=("avg_dxy", "mean"),
                mean_pi_city=("avg_pi_city", "mean"),
                mean_pi_forest=("avg_pi_forest", "mean"),
            )
            .reset_index()
        )
    cl["span_bp"] = cl["end"] - cl["start"] + 1
    cl = cl.sort_values(["n_windows", "max_fst"], ascending=[False, False])
    cl.to_csv(os.path.join(RES, "fst_10kb_dual_filter_clusters.tsv"), sep="\t", index=False)

    with open(os.path.join(RES, "fst_10kb_dual_filter_summary.txt"), "w") as fh:
        fh.write(f"fst_min\t{FST_MIN}\n")
        fh.write(f"min_adjacent_windows\t{MIN_WINDOWS}\n")
        fh.write(f"n_windows_fst_ge_{FST_MIN}\t{len(hi)}\n")
        fh.write(f"n_windows_dual_filter\t{len(dual)}\n")
        fh.write(f"n_clusters_dual_filter\t{dual['cluster_id'].nunique()}\n")
        fh.write(f"singleton_fst_ge_{FST_MIN}_excluded\t{int((hi['cluster_n_windows']==1).sum())}\n")

    fst10_g, spans10, xmax10 = add_genome_coords(fst10, chrom_order)
    dual_g, _, _ = add_genome_coords(dual, chrom_order)
    fst500_g, _, xmax500 = add_genome_coords(fst500, chrom_order)

    colors = ["#4C78A8", "#72B7B2"]
    xticks, xlabels = [], []
    for c, start, end in spans10:
        if end - start > 5e6:
            xticks.append((start + end) / 2)
            xlabels.append(c.replace("NC_044", "").replace(".1", ""))

    fig, axes = plt.subplots(2, 1, figsize=(14, 7), gridspec_kw={"height_ratios": [2.2, 1.2]})

    ax = axes[0]
    for i, c in enumerate(chrom_order):
        sub = fst10_g.loc[fst10_g["chromosome"] == c]
        ax.scatter(sub["gpos"], sub["avg_hudson_fst"], s=2, c=colors[i % 2], linewidths=0, alpha=0.45, rasterized=True)
    # faint: all FST>=0.2 singletons excluded
    sing = hi[hi["cluster_n_windows"] == 1]
    if len(sing):
        sing_g, _, _ = add_genome_coords(sing, chrom_order)
        ax.scatter(sing_g["gpos"], sing_g["avg_hudson_fst"], s=6, c="#F2C14E", linewidths=0, alpha=0.35, zorder=2, rasterized=True, label=f"FST≥{FST_MIN} singletons (excluded, n={len(sing)})")
    ax.scatter(
        dual_g["gpos"],
        dual_g["avg_hudson_fst"],
        s=14,
        c="#E45756",
        linewidths=0,
        alpha=0.95,
        zorder=3,
        rasterized=True,
        label=f"dual filter: FST≥{FST_MIN} & ≥{MIN_WINDOWS} adjacent (n={len(dual_g)}, clusters={dual['cluster_id'].nunique()})",
    )
    ax.axhline(FST_MIN, color="#E45756", ls="--", lw=0.9, alpha=0.9)
    ax.axhline(0, color="grey", lw=0.6, alpha=0.7)
    ax.set_ylabel("Hudson FST (10 kb)")
    ax.set_title(
        "PRMA city vs forest — dual-filter outliers\n"
        f"red = FST≥{FST_MIN} in ≥{MIN_WINDOWS} adjacent windows; yellow = FST≥{FST_MIN} singletons (dropped)"
    )
    ax.set_xlim(0, xmax10)
    ax.set_xticks(xticks)
    ax.set_xticklabels(xlabels, fontsize=7)
    ax.set_xlabel("Chromosome (NC_044###)")
    ax.legend(loc="upper right", frameon=False, fontsize=8)

    ax = axes[1]
    for i, c in enumerate(chrom_order):
        sub = fst500_g.loc[fst500_g["chromosome"] == c].sort_values("gpos")
        ax.plot(sub["gpos"], sub["avg_hudson_fst"], color=colors[i % 2], lw=0.9, alpha=0.9)
    ax.axhline(0, color="grey", lw=0.6, alpha=0.7)
    ax.set_ylabel("Hudson FST (500 kb)")
    ax.set_xlabel("Genomic position (concatenated autosomes)")
    ax.set_xlim(0, xmax500)
    ax.set_title("500 kb track (unchanged; for context)")

    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(os.path.join(PLOT, f"fst_manhattan_dual_filter_0.2_multiwindow.{ext}"), dpi=200)
    plt.close(fig)

    # 10kb-only version
    fig, ax = plt.subplots(figsize=(14, 3.8))
    for i, c in enumerate(chrom_order):
        sub = fst10_g.loc[fst10_g["chromosome"] == c]
        ax.scatter(sub["gpos"], sub["avg_hudson_fst"], s=2, c=colors[i % 2], linewidths=0, alpha=0.45, rasterized=True)
    if len(sing):
        ax.scatter(sing_g["gpos"], sing_g["avg_hudson_fst"], s=6, c="#F2C14E", linewidths=0, alpha=0.35, zorder=2, rasterized=True)
    ax.scatter(dual_g["gpos"], dual_g["avg_hudson_fst"], s=14, c="#E45756", linewidths=0, alpha=0.95, zorder=3, rasterized=True)
    ax.axhline(FST_MIN, color="#E45756", ls="--", lw=0.9, alpha=0.9)
    ax.axhline(0, color="grey", lw=0.6, alpha=0.7)
    ax.set_ylabel("Hudson FST")
    ax.set_title(f"10 kb Hudson FST — dual filter (FST≥{FST_MIN} & ≥{MIN_WINDOWS} adjacent windows)")
    ax.set_xlim(0, xmax10)
    ax.set_xticks(xticks)
    ax.set_xticklabels(xlabels, fontsize=7)
    ax.set_xlabel("Chromosome (NC_044###)")
    fig.tight_layout()
    fig.savefig(os.path.join(PLOT, "fst_manhattan_dual_filter_0.2_multiwindow_10kb.png"), dpi=200)
    fig.savefig(os.path.join(PLOT, "fst_manhattan_dual_filter_0.2_multiwindow_10kb.pdf"))
    plt.close(fig)

    print(open(os.path.join(RES, "fst_10kb_dual_filter_summary.txt")).read())
    print(cl.to_string(index=False))
    print(f"Wrote plots under {PLOT}")


if __name__ == "__main__":
    main()
