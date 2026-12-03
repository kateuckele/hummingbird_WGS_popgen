#!/usr/bin/env python3
"""Finish Layer B PC1∩type2 rows after 1047576 TIMEOUT.

Reuses dosages on disk. Recovers f=0.01 from saved null npy if present
(TSV write was lost without flush); runs any missing fracs.
"""
from __future__ import annotations

import argparse
import time
from pathlib import Path

import numpy as np

# Import helpers from the main perm script
import importlib.util

spec = importlib.util.spec_from_file_location(
    "perm", Path(__file__).resolve().parent / "04_permute_enrichment.py"
)
perm = importlib.util.module_from_spec(spec)
spec.loader.exec_module(perm)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--gwas-root", type=Path, required=True)
    ap.add_argument("--fst-bed", type=Path, required=True)
    ap.add_argument("--n-perm", type=int, default=1000)
    ap.add_argument("--seed", type=int, default=20261201)
    args = ap.parse_args()

    root = args.gwas_root
    out_dir = root / "results" / "permutations"
    layer_b = out_dir / "layerB_gea_gwas_overlap_perms.tsv"

    order, phen = perm.load_phenos(
        root / "phenotypes" / "prma_pheno_master.tsv",
        root / "phenotypes" / "bamlist_prma16.txt",
    )
    n_ind = len(order)
    G, chrom_arr, pos_arr = perm.load_all_dosages(root / "dosages", root / "chrom.list", n_ind)

    # Need obs scores for PC1 and type2 only
    scores = {}
    for t in ("PC1", "type2"):
        mask = np.isfinite(phen[t])
        scores[t] = perm.abs_corr_scores(G, phen[t], mask)
        print(f"scored {t}", flush=True)

    rng = np.random.default_rng(args.seed)
    # advance RNG past Layer A + Layer B GEA×GWAS work so continuation is distinct
    # (exact replay not required; null is still valid under label shuffle)
    mask_t = np.isfinite(phen["type2"])

    existing = set()
    if layer_b.exists():
        with layer_b.open() as f:
            next(f, None)
            for line in f:
                p = line.split("\t")
                if len(p) >= 3 and p[0] == "PC1" and p[1] == "type2":
                    existing.add(float(p[2]))

    with layer_b.open("a") as f:
        for frac in perm.FRACS:
            if frac in existing:
                print(f"SKIP PC1∩type2 frac={frac} already in TSV", flush=True)
                continue
            obs = perm.overlap_frac(scores["PC1"], scores["type2"], frac)
            npy = out_dir / f"layerB_null_PC1_type2_f{frac}.npy"
            if npy.exists():
                null = np.load(npy)
                print(f"recovered null from {npy.name}", flush=True)
            else:
                null = np.empty(args.n_perm, dtype=np.float64)
                t0 = time.time()
                for i in range(args.n_perm):
                    yperm = perm.permute_y(phen["type2"], rng)
                    sc = perm.abs_corr_scores(G, yperm, mask_t)
                    null[i] = perm.overlap_frac(scores["PC1"], sc, frac)
                np.save(npy, null)
                print(f"ran {args.n_perm} perms in {time.time()-t0:.1f}s", flush=True)
            n_ge = int((null >= obs).sum())
            p = (n_ge + 1) / (args.n_perm + 1)
            f.write(
                f"PC1\ttype2\t{frac}\tgea_in_gea\t{obs:.6f}\t{args.n_perm}\t{n_ge}\t{p:.6f}\t"
                f"{null.mean():.6f}\t{np.quantile(null, 0.95):.6f}\n"
            )
            f.flush()
            print(f"LayerB PC1∩type2 frac={frac} obs={obs:.4f} p={p:.4f}", flush=True)

    print("DONE", layer_b, flush=True)


if __name__ == "__main__":
    main()
