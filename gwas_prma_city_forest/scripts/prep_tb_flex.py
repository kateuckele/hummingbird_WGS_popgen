#!/usr/bin/env python3
"""Add Tb_flex (temp flexibility) to PRMA phenotype tables.

Per-bird OLS slope of cloacal Tb ~ chamber trial_temp for rows with
non-missing numeric Tb and trial_temp (fallback: temp). Requires ≥2 trials.
Tb_flex = residuals of lm(slope ~ mass + sex_M + year) on sequenced birds
with a slope (no habitat). Writes yQuant_Tb_flex{,_noPRMA10}.txt.
"""
from __future__ import annotations

import csv
import math
from collections import defaultdict
from pathlib import Path

import numpy as np

REPO_PHENO = Path(__file__).resolve().parents[1] / "phenotypes"
DEFAULT_CSV = Path(
    "/Users/kathrynuckele/Library/Application Support/Cursor/AgentStores/"
    "cursor_agent_stores/bc-56eda6c8-1d7a-4028-8d18-0740feaaafa5/files/"
    "docs/phenotypes/bird_analysis_2023-24.csv"
)


def ols_slope(pairs):
    if len(pairs) < 2:
        return None
    x = np.array([p[0] for p in pairs], dtype=float)
    y = np.array([p[1] for p in pairs], dtype=float)
    if np.unique(x).size < 2:
        return None
    X = np.column_stack([np.ones(len(x)), x])
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    return float(beta[1])


def main(csv_path: Path = DEFAULT_CSV, pheno_dir: Path = REPO_PHENO):
    master_path = pheno_dir / "prma_pheno_master.tsv"
    with master_path.open() as f:
        hdr = f.readline().rstrip("\n").split("\t")
        records = [dict(zip(hdr, line.rstrip("\n").split("\t"))) for line in f]

    by = defaultdict(list)
    with csv_path.open(newline="") as f:
        for r in csv.DictReader(f):
            if r.get("species") != "PRMA":
                continue
            bid = f"{int(float(r['birdID'])):02d}"
            tb = (r.get("Tb") or "").strip()
            if tb in ("", "NA", "NaN"):
                continue
            try:
                tbv = float(tb)
            except ValueError:
                continue
            ta_raw = (r.get("trial_temp") or "").strip()
            if ta_raw in ("", "NA", "NaN"):
                ta_raw = (r.get("temp") or "").strip()
            if ta_raw in ("", "NA", "NaN"):
                continue
            try:
                tav = float(ta_raw)
            except ValueError:
                continue
            by[bid].append((tav, tbv))

    slopes = {}
    for rec in records:
        sid = rec["birdID"]
        pairs = by.get(sid, [])
        rec["Tb_flex_n_trials"] = str(len(pairs))
        s = ols_slope(pairs)
        slopes[sid] = s
        rec["Tb_flex_slope"] = "NA" if s is None else str(s)

    y, X, idx_ok = [], [], []
    for i, rec in enumerate(records):
        s = slopes[rec["birdID"]]
        if s is None:
            continue
        try:
            mass = float(rec["mass"])
            sex_m = float(rec["sex_M"])
            year = float(rec["year"])
        except ValueError:
            continue
        if not all(map(math.isfinite, [s, mass, sex_m, year])):
            continue
        y.append(s)
        X.append([1.0, mass, sex_m, year])
        idx_ok.append(i)

    y = np.array(y, dtype=float)
    X = np.array(X, dtype=float)
    resid_map = {}
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    res = y - X @ beta
    for j, i in enumerate(idx_ok):
        resid_map[records[i]["birdID"]] = float(res[j])

    for rec in records:
        sid = rec["birdID"]
        rec["Tb_flex"] = "NA" if sid not in resid_map else str(resid_map[sid])

    base = [c for c in hdr if c not in ("Tb_flex_n_trials", "Tb_flex_slope", "Tb_flex")]
    cols = base + ["Tb_flex_n_trials", "Tb_flex_slope", "Tb_flex"]
    with master_path.open("w") as f:
        f.write("\t".join(cols) + "\n")
        for rec in records:
            f.write("\t".join(rec.get(c, "NA") for c in cols) + "\n")

    id_to_flex = {f"PRMA_{r['birdID']}": r["Tb_flex"] for r in records}
    for suffix, bamlist in [("", "bamlist_prma16.txt"), ("_noPRMA10", "bamlist_prma15_noPRMA10.txt")]:
        out = pheno_dir / f"yQuant_Tb_flex{suffix}.txt"
        with (pheno_dir / bamlist).open() as bf, out.open("w") as of:
            for line in bf:
                if not line.strip():
                    continue
                pid = Path(line.strip()).name.split(".")[0]
                of.write(id_to_flex.get(pid, "NA") + "\n")

    notes = pheno_dir / "phenotype_prep_notes.txt"
    with notes.open("a") as f:
        f.write(
            f"\nTb_flex: OLS Tb~trial_temp (≥2 trials; temp fallback); "
            f"resid lm(slope~mass+sex+year) sequenced-only n={len(y)} beta={beta.tolist()}\n"
        )
    print(f"Tb_flex n={len(y)} beta={beta.tolist()}")
    print(f"updated {master_path}")


if __name__ == "__main__":
    main()
