#!/usr/bin/env python3
"""FST outliers at 99.5 / 99.8 / 99.9th percentiles (no multi-window filter)."""
from __future__ import annotations

import os
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

OUT = "/mnt/beegfs/cluster/scratch/kuckele/hummingbird_WGS/pixy_prma_city_forest"
RES = os.path.join(OUT, "results")
PLOT = os.path.join(RES, "plots")
os.makedirs(PLOT, exist_ok=True)

PERCENTILES = (99.5, 99.8, 99.9)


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


def ensure_annotated(fst10: pd.DataFrame) -> pd.DataFrame:
    need = {"avg_dxy", "avg_pi_city", "avg_pi_forest"}
    if need.issubset(fst10.columns):
        return fst10
    key = ["chromosome", "window_pos_1", "window_pos_2"]
    dxy = pd.read_csv(os.path.join(RES, "dxy_10kb_retained.tsv"), sep="\t")
    pi = pd.read_csv(os.path.join(RES, "pi_10kb_all.tsv"), sep="\t")
    out = fst10.merge(dxy[key + ["avg_dxy", "no_sites"]].drop_duplicates(key), on=key, how="left")
    pc = pi.loc[pi["pop"] == "city", key + ["avg_pi"]].rename(columns={"avg_pi": "avg_pi_city"})
    pf = pi.loc[pi["pop"] == "forest", key + ["avg_pi"]].rename(columns={"avg_pi": "avg_pi_forest"})
    return out.merge(pc, on=key, how="left").merge(pf, on=key, how="left")


def main() -> None:
    ann = os.path.join(RES, "fst_10kb_retained_annotated.tsv")
    if os.path.exists(ann):
        fst10 = pd.read_csv(ann, sep="\t")
    else:
        fst10 = pd.read_csv(os.path.join(RES, "fst_10kb_retained.tsv"), sep="\t")
    fst10 = ensure_annotated(fst10)

    fst500 = pd.read_csv(os.path.join(RES, "fst_500kb_all.tsv"), sep="\t")
    if {"pop1", "pop2"}.issubset(fst500.columns):
        fst500 = fst500[
            ((fst500["pop1"] == "city") & (fst500["pop2"] == "forest"))
            | ((fst500["pop1"] == "forest") & (fst500["pop2"] == "city"))
        ].copy()

    chrom_order = list(pd.read_csv(os.path.join(OUT, "chroms/autosomes.txt"), header=None)[0].astype(str))
    vals = pd.to_numeric(fst10["avg_hudson_fst"], errors="coerce").dropna()

    thresholds = {}
    outlier_sets = {}
    summary_lines = [
        "filter\tno multi-window / contiguous-size requirement",
        f"n_fst_windows_retained\t{len(fst10)}",
        f"genome_wide_note\tpercentile thresholds on avg_hudson_fst among retained 10kb windows",
    ]

    keep_cols = [
        c
        for c in [
            "pop1",
            "pop2",
            "chromosome",
            "window_pos_1",
            "window_pos_2",
            "avg_hudson_fst",
            "no_snps",
            "hudson_fst_num",
            "hudson_fst_den",
            "avg_dxy",
            "no_sites",
            "avg_pi_city",
            "avg_pi_forest",
        ]
        if c in fst10.columns
    ]

    for p in PERCENTILES:
        thr = float(np.quantile(vals, p / 100.0))
        thresholds[p] = thr
        out = fst10.loc[fst10["avg_hudson_fst"] >= thr, keep_cols].copy()
        out = out.sort_values(["avg_hudson_fst", "chromosome", "window_pos_1"], ascending=[False, True, True])
        out["percentile_threshold"] = p
        out["fst_threshold"] = thr
        tag = str(p).replace(".", "p")
        path = os.path.join(RES, f"fst_10kb_outliers_q{tag}.tsv")
        out.to_csv(path, sep="\t", index=False)
        # BED
        with open(os.path.join(RES, f"fst_10kb_outliers_q{tag}.bed"), "w") as fh:
            for _, r in out.iterrows():
                fh.write(
                    f"{r['chromosome']}\t{int(r['window_pos_1'])-1}\t{int(r['window_pos_2'])}\t"
                    f"{r['chromosome']}:{int(r['window_pos_1'])}-{int(r['window_pos_2'])}\t{r['avg_hudson_fst']}\n"
                )
        outlier_sets[p] = out
        summary_lines.append(f"q{p}_threshold\t{thr}")
        summary_lines.append(f"q{p}_n_outliers\t{len(out)}")

    # Combined nested table: each window labeled with highest percentile tier it meets
    tier = fst10[keep_cols].copy()
    tier["outlier_tier"] = "none"
    # assign from most stringent down
    for p in sorted(PERCENTILES, reverse=True):
        thr = thresholds[p]
        mask = tier["avg_hudson_fst"] >= thr
        # only upgrade from none or lower tier
        tier.loc[mask, "outlier_tier"] = f"q{p}"
    tier_out = tier[tier["outlier_tier"] != "none"].sort_values(
        ["avg_hudson_fst", "chromosome", "window_pos_1"], ascending=[False, True, True]
    )
    tier_out.to_csv(os.path.join(RES, "fst_10kb_outliers_q99p5_q99p8_q99p9_combined.tsv"), sep="\t", index=False)

    with open(os.path.join(RES, "fst_10kb_percentile_outlier_summary.txt"), "w") as fh:
        fh.write("\n".join(summary_lines) + "\n")

    # ---- plots ----
    fst10_g, spans10, xmax10 = add_genome_coords(fst10, chrom_order)
    fst500_g, _, xmax500 = add_genome_coords(fst500, chrom_order)

    # colors: milder -> stronger
    style = {
        99.5: dict(c="#F2C14E", s=8, alpha=0.7, label=None),
        99.8: dict(c="#F58518", s=11, alpha=0.85, label=None),
        99.9: dict(c="#E45756", s=14, alpha=0.95, label=None),
    }
    for p in PERCENTILES:
        style[p]["label"] = f"≥q{p} (n={len(outlier_sets[p])}, thr={thresholds[p]:.3f})"

    colors = ["#4C78A8", "#72B7B2"]
    xticks, xlabels = [], []
    for c, start, end in spans10:
        if end - start > 5e6:
            xticks.append((start + end) / 2)
            xlabels.append(c.replace("NC_044", "").replace(".1", ""))

    fig, axes = plt.subplots(2, 1, figsize=(14, 7.2), gridspec_kw={"height_ratios": [2.3, 1.2]})
    ax = axes[0]
    for i, c in enumerate(chrom_order):
        sub = fst10_g.loc[fst10_g["chromosome"] == c]
        ax.scatter(sub["gpos"], sub["avg_hudson_fst"], s=2, c=colors[i % 2], linewidths=0, alpha=0.4, rasterized=True)

    # plot nested: first all q99.5, then q99.8, then q99.9 on top
    for p in PERCENTILES:
        og, _, _ = add_genome_coords(outlier_sets[p], chrom_order)
        ax.scatter(og["gpos"], og["avg_hudson_fst"], linewidths=0, zorder=2 + int(p), rasterized=True, **style[p])

    for p in PERCENTILES:
        ax.axhline(thresholds[p], color=style[p]["c"], ls="--", lw=0.8, alpha=0.85)
    ax.axhline(0, color="grey", lw=0.6, alpha=0.7)
    ax.set_ylabel("Hudson FST (10 kb)")
    ax.set_title(
        "PRMA city vs forest — percentile FST outliers (no multi-window filter)\n"
        "yellow ≥q99.5, orange ≥q99.8, red ≥q99.9"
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
    ax.set_title("500 kb track (context)")
    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(os.path.join(PLOT, f"fst_manhattan_percentiles_q99p5_q99p8_q99p9.{ext}"), dpi=200)
    plt.close(fig)

    # 10kb-only
    fig, ax = plt.subplots(figsize=(14, 4))
    for i, c in enumerate(chrom_order):
        sub = fst10_g.loc[fst10_g["chromosome"] == c]
        ax.scatter(sub["gpos"], sub["avg_hudson_fst"], s=2, c=colors[i % 2], linewidths=0, alpha=0.4, rasterized=True)
    for p in PERCENTILES:
        og, _, _ = add_genome_coords(outlier_sets[p], chrom_order)
        ax.scatter(og["gpos"], og["avg_hudson_fst"], linewidths=0, zorder=2 + int(p), rasterized=True, **style[p])
    for p in PERCENTILES:
        ax.axhline(thresholds[p], color=style[p]["c"], ls="--", lw=0.8, alpha=0.85)
    ax.axhline(0, color="grey", lw=0.6, alpha=0.7)
    ax.set_ylabel("Hudson FST")
    ax.set_title("10 kb Hudson FST — q99.5 / q99.8 / q99.9 outliers (no size filter)")
    ax.set_xlim(0, xmax10)
    ax.set_xticks(xticks)
    ax.set_xticklabels(xlabels, fontsize=7)
    ax.set_xlabel("Chromosome (NC_044###)")
    ax.legend(loc="upper right", frameon=False, fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(PLOT, "fst_manhattan_percentiles_q99p5_q99p8_q99p9_10kb.png"), dpi=200)
    fig.savefig(os.path.join(PLOT, "fst_manhattan_percentiles_q99p5_q99p8_q99p9_10kb.pdf"))
    plt.close(fig)

    print("\n".join(summary_lines))
    print(f"Wrote plots to {PLOT}")


if __name__ == "__main__":
    main()
