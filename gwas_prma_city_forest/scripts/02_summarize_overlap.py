#!/usr/bin/env python3
"""Concatenate ANGSD -doAsso outputs, rank sites, intersect with PIXY FST outliers.

Memory-conscious: stores only (chrom, pos, p); uses bisect for BED hits.
Does not materialize a full genome-wide ranked TSV (tops only).
"""
from __future__ import annotations

import argparse
import bisect
import gzip
from pathlib import Path


def open_maybe(path: Path):
    if str(path).endswith(".gz"):
        return gzip.open(path, "rt")
    return path.open()


def load_asso(results_dir: Path):
    """Return list of (chrom, pos, p) sorted by ascending p."""
    rows = []
    files = sorted(results_dir.glob("*.lrt0.gz")) + sorted(results_dir.glob("*.lrt0"))
    for fp in files:
        with open_maybe(fp) as f:
            hdr = f.readline().strip().split()
            # map columns
            try:
                i_chr = hdr.index("Chromosome")
            except ValueError:
                i_chr = 0
            try:
                i_pos = hdr.index("Position")
            except ValueError:
                i_pos = 1
            try:
                i_p = hdr.index("P")
            except ValueError:
                i_p = hdr.index("p") if "p" in hdr else None
            if i_p is None:
                raise SystemExit(f"No P column in {fp}: {hdr}")
            for line in f:
                parts = line.split()
                if len(parts) <= max(i_chr, i_pos, i_p):
                    continue
                try:
                    p = float(parts[i_p])
                    if p < 0:  # ANGSD uses -999 for failed fits
                        continue
                    pos = int(float(parts[i_pos]))
                except ValueError:
                    continue
                rows.append((parts[i_chr], pos, p))
    rows.sort(key=lambda x: x[2])
    return rows


def load_bed_index(path: Path):
    """chrom -> (starts[], ends[]) sorted by start for bisect."""
    by = {}
    with path.open() as f:
        for line in f:
            if not line.strip() or line.startswith("#") or line.startswith("track"):
                continue
            c, a, b, *rest = line.split()
            by.setdefault(c, []).append((int(a), int(b)))
    idx = {}
    for c, ivs in by.items():
        ivs.sort()
        idx[c] = ([a for a, _ in ivs], [b for _, b in ivs], ivs)
    return idx


def in_bed(idx, chrom, pos):
    """BED half-open [a,b); SNP 1-based pos -> 0-based x=pos-1."""
    if chrom not in idx:
        return False
    starts, ends, ivs = idx[chrom]
    x = pos - 1
    i = bisect.bisect_right(starts, x) - 1
    if i < 0:
        return False
    a, b = ivs[i]
    return a <= x < b


def write_top(rows, out: Path, frac: float, bed_idx):
    n_total = len(rows)
    n = max(1, int(n_total * frac)) if n_total else 0
    top = rows[:n]
    n_in = 0
    with out.open("w") as f:
        f.write("chrom\tpos\tpvalue\tin_fst_outlier\n")
        for chrom, pos, p in top:
            hit = in_bed(bed_idx, chrom, pos)
            if hit:
                n_in += 1
            f.write(f"{chrom}\t{pos}\t{p}\t{1 if hit else 0}\n")
    return n_total, n, n_in


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--gwas-root", type=Path, required=True)
    ap.add_argument("--fst-bed", type=Path, required=True)
    ap.add_argument(
        "--traits",
        nargs="+",
        default=["PC1", "type2", "tail_resid", "MR_masscorr", "Tb_resid", "Tb_flex"],
    )
    ap.add_argument("--panels", nargs="+", default=["", "_noPRMA10"])
    args = ap.parse_args()

    bed_idx = load_bed_index(args.fst_bed)
    summary = args.gwas_root / "results" / "overlap_summary.tsv"
    lines = [
        "panel\ttrait\tn_tested\tn_top1pct\tn_top1pct_in_fst\t"
        "n_top0.1pct\tn_top0.1pct_in_fst\t"
        "frac_top1pct_in_fst\tfrac_top0.1pct_in_fst\n"
    ]

    for panel in args.panels:
        label = "full" if panel == "" else panel.lstrip("_")
        for trait in args.traits:
            rdir = args.gwas_root / "results" / f"{trait}{panel}"
            if not rdir.exists():
                print(f"SKIP missing {rdir}")
                continue
            print(f"loading {label} {trait} ...", flush=True)
            rows = load_asso(rdir)
            if not rows:
                print(f"SKIP empty {rdir}")
                continue
            out1 = rdir / "top_1pct.tsv"
            out01 = rdir / "top_0.1pct.tsv"
            n, n1, n1f = write_top(rows, out1, 0.01, bed_idx)
            _, n01, n01f = write_top(rows, out01, 0.001, bed_idx)
            f1 = (n1f / n1) if n1 else 0.0
            f01 = (n01f / n01) if n01 else 0.0
            lines.append(
                f"{label}\t{trait}\t{n}\t{n1}\t{n1f}\t{n01}\t{n01f}\t{f1:.6f}\t{f01:.6f}\n"
            )
            print(
                f"{label} {trait}: N={n} top1%={n1} inFST={n1f} ({f1:.4f}) "
                f"top0.1%={n01} inFST={n01f} ({f01:.4f})",
                flush=True,
            )
            del rows

    summary.write_text("".join(lines))
    print(f"wrote {summary}")


if __name__ == "__main__":
    main()
