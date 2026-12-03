#!/usr/bin/env python3
"""Label-permutation enrichment for PRMA GWAS/GEA (1000 perms).

Layer A: FST q99 ∩ top 1% / 0.1% association scores (dosage |r|).
Layer B: GEA ∩ GWAS top-set overlap (PC1/type2 × tail/Tb/MR).

Observed and null use the same dosage-correlation score. Phenotype labels are
shuffled only among birds with non-missing values for that trait. Residual
vectors are shuffled as-is (habitat never entered residualization).
"""
from __future__ import annotations

import argparse
import bisect
import gzip
import time
from pathlib import Path

import numpy as np


TRAITS = ["PC1", "type2", "tail_resid", "MR_masscorr", "Tb_resid"]
GEA = ["PC1", "type2"]
GWAS = ["tail_resid", "MR_masscorr", "Tb_resid"]
FRACS = (0.01, 0.001)


def open_maybe(path: Path):
    return gzip.open(path, "rt") if str(path).endswith(".gz") else path.open()


def load_bed_index(path: Path):
    by = {}
    with path.open() as f:
        for line in f:
            if not line.strip() or line.startswith(("#", "track")):
                continue
            c, a, b, *_ = line.split()
            by.setdefault(c, []).append((int(a), int(b)))
    idx = {}
    for c, ivs in by.items():
        ivs.sort()
        idx[c] = ([a for a, _ in ivs], ivs)
    return idx


def in_bed(idx, chrom: str, pos: int) -> bool:
    if chrom not in idx:
        return False
    starts, ivs = idx[chrom]
    x = pos - 1
    i = bisect.bisect_right(starts, x) - 1
    if i < 0:
        return False
    a, b = ivs[i]
    return a <= x < b


def load_phenos(path: Path, bamlist: Path):
    """Return dict trait -> float array in BAM order; NaN if missing."""
    order = []
    with bamlist.open() as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            # .../PRMA_01.marked.bam
            stem = Path(line).name.split(".")[0]
            order.append(stem)

    rows = {}
    with path.open() as f:
        hdr = f.readline().rstrip("\n").split("\t")
        for line in f:
            parts = line.rstrip("\n").split("\t")
            d = dict(zip(hdr, parts))
            rows[d["ID"]] = d

    def col(name: str):
        out = np.empty(len(order), dtype=np.float64)
        for i, sid in enumerate(order):
            d = rows[sid]
            if name == "type2":
                v = d.get("type2_bin", "")
            else:
                v = d.get(name, "")
            if v in ("", "NA", "NaN", "nan"):
                out[i] = np.nan
            else:
                out[i] = float(v)
        return out

    phen = {t: col(t) for t in TRAITS}
    return order, phen


def beagle_to_dosage_chunk(path: Path, n_ind: int):
    """Yield (chrom, pos, dosage float32[n_ind]) from ANGSD beagle.gz."""
    with gzip.open(path, "rt") as f:
        hdr = f.readline().split()
        # marker allele1 allele2 Ind0 Ind0 Ind0 ...
        assert (len(hdr) - 3) // 3 == n_ind, (len(hdr), n_ind)
        for line in f:
            p = line.split()
            marker = p[0]
            if "_" in marker:
                # sometimes marker is chr_pos
                chrom, pos_s = marker.rsplit("_", 1)
                pos = int(pos_s)
            else:
                # ANGSD often writes chrom_pos in first field already as NC_xxx.1_123
                chrom, pos_s = marker.rsplit("_", 1)
                pos = int(float(pos_s))
            doses = np.empty(n_ind, dtype=np.float32)
            for i in range(n_ind):
                o = 3 + 3 * i
                p0, p1, p2 = float(p[o]), float(p[o + 1]), float(p[o + 2])
                doses[i] = p1 + 2.0 * p2
            yield chrom, pos, doses


def load_all_dosages(dose_dir: Path, chrom_list: Path, n_ind: int):
    chroms = [c.strip() for c in chrom_list.read_text().splitlines() if c.strip()]
    blocks_g = []
    blocks_chr = []
    blocks_pos = []
    blocks_fst = None  # filled after bed known — caller sets via positions
    n_sites = 0
    t0 = time.time()
    for chrom in chroms:
        fp = dose_dir / f"{chrom}.beagle.gz"
        if not fp.exists() or fp.stat().st_size == 0:
            raise SystemExit(f"missing/empty dosage beagle: {fp}")
        gs = []
        chrs = []
        poss = []
        for c, pos, d in beagle_to_dosage_chunk(fp, n_ind):
            gs.append(d)
            chrs.append(c)
            poss.append(pos)
        if not gs:
            continue
        G = np.vstack(gs)
        blocks_g.append(G)
        blocks_chr.append(np.array(chrs))
        blocks_pos.append(np.array(poss, dtype=np.int32))
        n_sites += G.shape[0]
        print(f"  loaded {chrom}: {G.shape[0]} sites", flush=True)
    G = np.vstack(blocks_g)
    chrom_arr = np.concatenate(blocks_chr)
    pos_arr = np.concatenate(blocks_pos)
    print(f"total sites={G.shape[0]} inds={G.shape[1]} load_s={time.time()-t0:.1f}", flush=True)
    return G, chrom_arr, pos_arr


def fst_mask(chrom_arr, pos_arr, bed_idx):
    m = np.zeros(len(pos_arr), dtype=bool)
    for chrom in np.unique(chrom_arr):
        if chrom not in bed_idx:
            continue
        starts, ivs = bed_idx[chrom]
        idx = np.where(chrom_arr == chrom)[0]
        xs = pos_arr[idx] - 1
        # for each SNP, find rightmost interval start <= x
        j = np.searchsorted(starts, xs, side="right") - 1
        hit = np.zeros(idx.size, dtype=bool)
        ok = j >= 0
        for k in np.where(ok)[0]:
            a, b = ivs[int(j[k])]
            x = int(xs[k])
            if a <= x < b:
                hit[k] = True
        m[idx] = hit
    return m


def abs_corr_scores(G: np.ndarray, y: np.ndarray, mask: np.ndarray) -> np.ndarray:
    """|Pearson r| of each SNP dosage with y among mask; NaN SNPs -> 0."""
    yy = y[mask]
    if yy.size < 3 or np.nanstd(yy) == 0:
        return np.zeros(G.shape[0], dtype=np.float64)
    yc = yy - yy.mean()
    denom_y = np.sqrt((yc * yc).sum())
    if denom_y == 0:
        return np.zeros(G.shape[0], dtype=np.float64)
    X = G[:, mask].astype(np.float64, copy=False)
    # center columns? center each SNP
    Xc = X - X.mean(axis=1, keepdims=True)
    num = Xc @ yc
    den = np.sqrt((Xc * Xc).sum(axis=1)) * denom_y
    with np.errstate(invalid="ignore", divide="ignore"):
        r = num / den
    r = np.nan_to_num(r, nan=0.0, posinf=0.0, neginf=0.0)
    return np.abs(r)


def top_frac_indices(scores: np.ndarray, frac: float) -> np.ndarray:
    n = scores.size
    k = max(1, int(n * frac))
    # argpartition for top-k
    if k >= n:
        return np.arange(n)
    idx = np.argpartition(scores, -k)[-k:]
    return idx


def enrichment_frac(scores: np.ndarray, fst: np.ndarray, frac: float) -> float:
    idx = top_frac_indices(scores, frac)
    return float(fst[idx].mean()) if idx.size else 0.0


def overlap_frac(scores_a: np.ndarray, scores_b: np.ndarray, frac: float) -> float:
    """Fraction of A's top set that is also in B's top set (same size)."""
    ia = set(top_frac_indices(scores_a, frac).tolist())
    ib = set(top_frac_indices(scores_b, frac).tolist())
    if not ia:
        return 0.0
    return len(ia & ib) / len(ia)


def permute_y(y: np.ndarray, rng: np.random.Generator) -> np.ndarray:
    out = y.copy()
    ok = np.isfinite(out)
    vals = out[ok].copy()
    rng.shuffle(vals)
    out[ok] = vals
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--gwas-root", type=Path, required=True)
    ap.add_argument("--fst-bed", type=Path, required=True)
    ap.add_argument("--n-perm", type=int, default=1000)
    ap.add_argument("--seed", type=int, default=20261201)
    args = ap.parse_args()

    root = args.gwas_root
    dose_dir = root / "dosages"
    out_dir = root / "results" / "permutations"
    out_dir.mkdir(parents=True, exist_ok=True)

    order, phen = load_phenos(root / "phenotypes" / "prma_pheno_master.tsv", root / "phenotypes" / "bamlist_prma16.txt")
    n_ind = len(order)
    print("samples:", order, flush=True)
    for t, v in phen.items():
        print(f"  {t}: n_nonmiss={np.isfinite(v).sum()}", flush=True)

    G, chrom_arr, pos_arr = load_all_dosages(dose_dir, root / "chrom.list", n_ind)
    bed_idx = load_bed_index(args.fst_bed)
    print("indexing FST membership...", flush=True)
    fst = fst_mask(chrom_arr, pos_arr, bed_idx)
    print(f"FST outlier sites: {fst.sum()} / {fst.size} ({fst.mean():.4f})", flush=True)

    rng = np.random.default_rng(args.seed)

    # Precompute observed scores
    obs_scores = {}
    for t in TRAITS:
        mask = np.isfinite(phen[t])
        obs_scores[t] = abs_corr_scores(G, phen[t], mask)
        print(f"scored {t}", flush=True)

    # Layer A observed + null
    layer_a_path = out_dir / "layerA_fst_overlap_perms.tsv"
    with layer_a_path.open("w") as f:
        f.write(
            "trait\tfrac\tobserved\tfrac_genome_fst\tn_perm\tn_ge_obs\tp_emp\tnull_mean\tnull_p95\n"
        )
        for t in TRAITS:
            mask = np.isfinite(phen[t])
            for frac in FRACS:
                obs = enrichment_frac(obs_scores[t], fst, frac)
                null = np.empty(args.n_perm, dtype=np.float64)
                t0 = time.time()
                for i in range(args.n_perm):
                    yperm = permute_y(phen[t], rng)
                    sc = abs_corr_scores(G, yperm, mask)
                    null[i] = enrichment_frac(sc, fst, frac)
                n_ge = int((null >= obs).sum())
                p = (n_ge + 1) / (args.n_perm + 1)
                f.write(
                    f"{t}\t{frac}\t{obs:.6f}\t{fst.mean():.6f}\t{args.n_perm}\t{n_ge}\t{p:.6f}\t"
                    f"{null.mean():.6f}\t{np.quantile(null, 0.95):.6f}\n"
                )
                f.flush()
                np.save(out_dir / f"layerA_null_{t}_f{frac}.npy", null)
                print(
                    f"LayerA {t} frac={frac} obs={obs:.4f} p={p:.4f} "
                    f"({time.time()-t0:.1f}s)",
                    flush=True,
                )

    # Layer B: fix GEA observed tops; permute GWAS phenotype
    layer_b_path = out_dir / "layerB_gea_gwas_overlap_perms.tsv"
    with layer_b_path.open("w") as f:
        f.write(
            "gea\tgwas\tfrac\toverlap_side\tobserved\tn_perm\tn_ge_obs\tp_emp\tnull_mean\tnull_p95\n"
        )
        for gea in GEA:
            for gwas in GWAS:
                mask_g = np.isfinite(phen[gwas])
                for frac in FRACS:
                    # overlap as fraction of GEA top also in GWAS top (Winchell-style shared candidates)
                    obs = overlap_frac(obs_scores[gea], obs_scores[gwas], frac)
                    null = np.empty(args.n_perm, dtype=np.float64)
                    t0 = time.time()
                    for i in range(args.n_perm):
                        yperm = permute_y(phen[gwas], rng)
                        sc = abs_corr_scores(G, yperm, mask_g)
                        null[i] = overlap_frac(obs_scores[gea], sc, frac)
                    n_ge = int((null >= obs).sum())
                    p = (n_ge + 1) / (args.n_perm + 1)
                    f.write(
                        f"{gea}\t{gwas}\t{frac}\tgea_in_gwas\t{obs:.6f}\t{args.n_perm}\t{n_ge}\t{p:.6f}\t"
                        f"{null.mean():.6f}\t{np.quantile(null, 0.95):.6f}\n"
                    )
                    f.flush()
                    np.save(out_dir / f"layerB_null_{gea}_{gwas}_f{frac}.npy", null)
                    print(
                        f"LayerB {gea}∩{gwas} frac={frac} obs={obs:.4f} p={p:.4f} "
                        f"({time.time()-t0:.1f}s)",
                        flush=True,
                    )

    # Also PC1 ∩ type2 (GEA∩GEA); permute type2 labels
    with layer_b_path.open("a") as f:
        for frac in FRACS:
            obs = overlap_frac(obs_scores["PC1"], obs_scores["type2"], frac)
            mask_t = np.isfinite(phen["type2"])
            null = np.empty(args.n_perm, dtype=np.float64)
            t0 = time.time()
            for i in range(args.n_perm):
                yperm = permute_y(phen["type2"], rng)
                sc = abs_corr_scores(G, yperm, mask_t)
                null[i] = overlap_frac(obs_scores["PC1"], sc, frac)
            n_ge = int((null >= obs).sum())
            p = (n_ge + 1) / (args.n_perm + 1)
            f.write(
                f"PC1\ttype2\t{frac}\tgea_in_gea\t{obs:.6f}\t{args.n_perm}\t{n_ge}\t{p:.6f}\t"
                f"{null.mean():.6f}\t{np.quantile(null, 0.95):.6f}\n"
            )
            f.flush()
            np.save(out_dir / f"layerB_null_PC1_type2_f{frac}.npy", null)
            print(
                f"LayerB PC1∩type2 frac={frac} obs={obs:.4f} p={p:.4f} "
                f"({time.time()-t0:.1f}s)",
                flush=True,
            )

    print("DONE", layer_a_path, layer_b_path, flush=True)


if __name__ == "__main__":
    main()
