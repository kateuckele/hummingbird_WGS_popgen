#!/usr/bin/env python3
"""Flag FST outliers for elevated Dxy / reduced pi vs genome-wide background.

Primary: Dxy >= q95, pi <= q5
Sensitivity: Dxy >= q90, pi <= q10
"""
from __future__ import annotations

import os
import pandas as pd
import numpy as np

OUT = "/mnt/beegfs/cluster/scratch/kuckele/hummingbird_WGS/pixy_prma_city_forest"
RES = os.path.join(OUT, "results")


def pct_rank(series: pd.Series, background: pd.Series) -> pd.Series:
    """Empirical percentile rank of each value within background (0-1)."""
    bg = pd.to_numeric(background, errors="coerce").dropna().sort_values().to_numpy()
    x = pd.to_numeric(series, errors="coerce").to_numpy()
    # fraction of bg strictly < x, plus half ties ~ midrank via searchsorted
    left = np.searchsorted(bg, x, side="left")
    right = np.searchsorted(bg, x, side="right")
    # mid-rank percentile
    ranks = (left + right) / 2.0 / len(bg)
    return pd.Series(ranks, index=series.index)


def annotate(df: pd.DataFrame, bg: pd.DataFrame, thr: dict) -> pd.DataFrame:
    out = df.copy()
    out["dxy_pct_rank"] = pct_rank(out["avg_dxy"], bg["avg_dxy"])
    out["pi_city_pct_rank"] = pct_rank(out["avg_pi_city"], bg["avg_pi_city"])
    out["pi_forest_pct_rank"] = pct_rank(out["avg_pi_forest"], bg["avg_pi_forest"])

    # Primary thresholds
    out["elevated_dxy_q95"] = out["avg_dxy"] >= thr["dxy_q95"]
    out["reduced_pi_city_q05"] = out["avg_pi_city"] <= thr["pi_city_q05"]
    out["reduced_pi_forest_q05"] = out["avg_pi_forest"] <= thr["pi_forest_q05"]
    out["reduced_pi_either_q05"] = out["reduced_pi_city_q05"] | out["reduced_pi_forest_q05"]
    out["reduced_pi_both_q05"] = out["reduced_pi_city_q05"] & out["reduced_pi_forest_q05"]

    # Sensitivity
    out["elevated_dxy_q90"] = out["avg_dxy"] >= thr["dxy_q90"]
    out["reduced_pi_city_q10"] = out["avg_pi_city"] <= thr["pi_city_q10"]
    out["reduced_pi_forest_q10"] = out["avg_pi_forest"] <= thr["pi_forest_q10"]
    out["reduced_pi_either_q10"] = out["reduced_pi_city_q10"] | out["reduced_pi_forest_q10"]
    out["reduced_pi_both_q10"] = out["reduced_pi_city_q10"] & out["reduced_pi_forest_q10"]

    def driver(row, dxy_col, pi_c_col, pi_f_col) -> str:
        d = bool(row[dxy_col])
        c = bool(row[pi_c_col])
        f = bool(row[pi_f_col])
        parts = []
        if d:
            parts.append("dxy")
        if c:
            parts.append("pi_city")
        if f:
            parts.append("pi_forest")
        if not parts:
            return "unclear"
        if len(parts) == 1:
            return parts[0]
        return "mixed:" + "+".join(parts)

    out["fst_driver_primary"] = out.apply(
        lambda r: driver(r, "elevated_dxy_q95", "reduced_pi_city_q05", "reduced_pi_forest_q05"),
        axis=1,
    )
    out["fst_driver_sensitivity"] = out.apply(
        lambda r: driver(r, "elevated_dxy_q90", "reduced_pi_city_q10", "reduced_pi_forest_q10"),
        axis=1,
    )
    return out


def summarize(df: pd.DataFrame, label: str) -> pd.DataFrame:
    n = len(df)
    rows = []

    def add(name, mask):
        rows.append({"outlier_set": label, "metric": name, "n": int(mask.sum()), "frac": float(mask.mean()) if n else np.nan})

    add("n_windows", pd.Series([True] * n))
    add("elevated_dxy_q95", df["elevated_dxy_q95"])
    add("reduced_pi_city_q05", df["reduced_pi_city_q05"])
    add("reduced_pi_forest_q05", df["reduced_pi_forest_q05"])
    add("reduced_pi_either_q05", df["reduced_pi_either_q05"])
    add("elevated_dxy_q95_only", df["elevated_dxy_q95"] & ~df["reduced_pi_either_q05"])
    add("reduced_pi_forest_q05_no_high_dxy", df["reduced_pi_forest_q05"] & ~df["elevated_dxy_q95"])
    add("elevated_dxy_q90", df["elevated_dxy_q90"])
    add("reduced_pi_city_q10", df["reduced_pi_city_q10"])
    add("reduced_pi_forest_q10", df["reduced_pi_forest_q10"])
    add("reduced_pi_either_q10", df["reduced_pi_either_q10"])
    add("elevated_dxy_q90_only", df["elevated_dxy_q90"] & ~df["reduced_pi_either_q10"])
    # driver tallies primary
    for k, v in df["fst_driver_primary"].value_counts().items():
        rows.append({"outlier_set": label, "metric": f"driver_primary:{k}", "n": int(v), "frac": float(v) / n})
    for k, v in df["fst_driver_sensitivity"].value_counts().items():
        rows.append({"outlier_set": label, "metric": f"driver_sensitivity:{k}", "n": int(v), "frac": float(v) / n})
    return pd.DataFrame(rows)


def main() -> None:
    bg = pd.read_csv(os.path.join(RES, "fst_10kb_retained_annotated.tsv"), sep="\t")
    thr = {
        "dxy_q95": float(bg["avg_dxy"].quantile(0.95)),
        "dxy_q90": float(bg["avg_dxy"].quantile(0.90)),
        "pi_city_q05": float(bg["avg_pi_city"].quantile(0.05)),
        "pi_city_q10": float(bg["avg_pi_city"].quantile(0.10)),
        "pi_forest_q05": float(bg["avg_pi_forest"].quantile(0.05)),
        "pi_forest_q10": float(bg["avg_pi_forest"].quantile(0.10)),
    }

    with open(os.path.join(RES, "dxy_pi_flag_thresholds.txt"), "w") as fh:
        fh.write("background\tfst_10kb_retained_annotated windows\n")
        fh.write("primary_elevated_dxy\t>= genome-wide q95\n")
        fh.write("primary_reduced_pi\t<= genome-wide q05\n")
        fh.write("sensitivity_elevated_dxy\t>= genome-wide q90\n")
        fh.write("sensitivity_reduced_pi\t<= genome-wide q10\n")
        for k, v in thr.items():
            fh.write(f"{k}\t{v}\n")

    inputs = {
        "q99p5": "fst_10kb_outliers_q99p5.tsv",
        "q99p8": "fst_10kb_outliers_q99p8.tsv",
        "q99p9": "fst_10kb_outliers_q99p9.tsv",
        "combined": "fst_10kb_outliers_q99p5_q99p8_q99p9_combined.tsv",
    }

    summaries = []
    for label, fname in inputs.items():
        path = os.path.join(RES, fname)
        df = pd.read_csv(path, sep="\t")
        ann = annotate(df, bg, thr)
        out_name = fname.replace(".tsv", "_dxy_pi_flags.tsv")
        ann.to_csv(os.path.join(RES, out_name), sep="\t", index=False)
        # also overwrite/update the main outlier tables in place? keep separate flagged copies + replace originals with flagged
        # User asked to add columns to the table — write flagged as canonical update of the tier tables
        ann.to_csv(path, sep="\t", index=False)
        summaries.append(summarize(ann, label))
        print(f"{label}: n={len(ann)} wrote {path}")

    summ = pd.concat(summaries, ignore_index=True)
    summ.to_csv(os.path.join(RES, "fst_outlier_dxy_pi_flag_summary.tsv"), sep="\t", index=False)

    # Pretty print primary summary
    print("\nThresholds:")
    for k, v in thr.items():
        print(f"  {k}={v:.6g}")
    print("\nPrimary flag counts:")
    for label in ["q99p5", "q99p8", "q99p9"]:
        sub = summ[summ.outlier_set == label]
        print(f"--- {label} ---")
        for m in [
            "n_windows",
            "elevated_dxy_q95",
            "reduced_pi_city_q05",
            "reduced_pi_forest_q05",
            "reduced_pi_either_q05",
            "elevated_dxy_q95_only",
            "reduced_pi_forest_q05_no_high_dxy",
        ]:
            r = sub[sub.metric == m].iloc[0]
            if m == "n_windows":
                print(f"  {m}: {r['n']}")
            else:
                print(f"  {m}: {r['n']} ({r['frac']:.1%})")


if __name__ == "__main__":
    main()
