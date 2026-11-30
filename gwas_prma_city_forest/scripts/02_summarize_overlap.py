#!/usr/bin/env python3
"""Concatenate ANGSD -doAsso outputs, rank sites, intersect with PIXY FST outliers."""
from __future__ import annotations

import argparse
import gzip
from pathlib import Path


def open_maybe(path: Path):
    if str(path).endswith(".gz"):
        return gzip.open(path, "rt")
    return path.open()


def load_asso(results_dir: Path):
    rows = []
    files = sorted(results_dir.glob("*.lrt0.gz")) + sorted(results_dir.glob("*.lrt0"))
    header = None
    for fp in files:
        with open_maybe(fp) as f:
            hdr = f.readline().strip().split()
            if header is None:
                header = hdr
            for line in f:
                parts = line.strip().split()
                if len(parts) < len(header):
                    continue
                d = dict(zip(header, parts))
                try:
                    p = float(d.get("P", d.get("p", "nan")))
                except ValueError:
                    continue
                chrom = d.get("Chromosome", d.get("chr", d.get("Chrom", "?")))
                pos = int(float(d.get("Position", d.get("pos", d.get("Pos", 0)))))
                rows.append((chrom, pos, p, d))
    rows.sort(key=lambda x: x[2])
    return header, rows


def load_bed(path: Path):
    intervals = []
    with path.open() as f:
        for line in f:
            if not line.strip() or line.startswith("#") or line.startswith("track"):
                continue
            c, a, b, *rest = line.split()
            intervals.append((c, int(a), int(b)))
    # index by chrom
    by = {}
    for c, a, b in intervals:
        by.setdefault(c, []).append((a, b))
    for c in by:
        by[c].sort()
    return by


def in_bed(by, chrom, pos):
    # BED half-open; treat SNP pos as 1-based point -> check a < pos <= b or a <= pos-1 < b
    ivs = by.get(chrom)
    if not ivs:
        return False
    x = pos - 1  # 0-based
    for a, b in ivs:
        if a <= x < b:
            return True
        if a > x:
            break
    return False


def write_top(rows, out: Path, frac: float, bed_by=None):
    n = max(1, int(len(rows) * frac))
    top = rows[:n]
    with out.open("w") as f:
        f.write("chrom\tpos\tpvalue\tin_fst_outlier\n")
        for chrom, pos, p, _ in top:
            flag = "NA" if bed_by is None else ("1" if in_bed(bed_by, chrom, pos) else "0")
            f.write(f"{chrom}\t{pos}\t{p}\t{flag}\n")
    n_in = sum(1 for chrom, pos, p, _ in top if bed_by and in_bed(bed_by, chrom, pos))
    return len(rows), n, n_in


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--gwas-root", type=Path, required=True)
    ap.add_argument("--fst-bed", type=Path, required=True)
    ap.add_argument("--traits", nargs="+", default=["PC1", "type2", "tail_resid", "MR_masscorr", "Tb_resid"])
    ap.add_argument("--panels", nargs="+", default=["", "_noPRMA10"])
    args = ap.parse_args()

    bed = load_bed(args.fst_bed)
    summary = args.gwas_root / "results" / "overlap_summary.tsv"
    lines = ["panel\ttrait\tn_tested\tn_top1pct\tn_top1pct_in_fst\tn_top0.1pct\tn_top0.1pct_in_fst\n"]

    for panel in args.panels:
        label = "full" if panel == "" else panel.lstrip("_")
        for trait in args.traits:
            rdir = args.gwas_root / "results" / f"{trait}{panel}"
            if not rdir.exists():
                continue
            header, rows = load_asso(rdir)
            if not rows:
                continue
            out1 = rdir / "top_1pct.tsv"
            out01 = rdir / "top_0.1pct.tsv"
            n, n1, n1f = write_top(rows, out1, 0.01, bed)
            _, n01, n01f = write_top(rows, out01, 0.001, bed)
            # also write full ranked thin file (chrom pos p)
            with (rdir / "all_sites_p.tsv.gz").open("wb") as raw:
                with gzip.open(raw, "wt") as f:
                    f.write("chrom\tpos\tpvalue\n")
                    for chrom, pos, p, _ in rows:
                        f.write(f"{chrom}\t{pos}\t{p}\n")
            lines.append(f"{label}\t{trait}\t{n}\t{n1}\t{n1f}\t{n01}\t{n01f}\n")
            print(f"{label} {trait}: N={n} top1%={n1} inFST={n1f} top0.1%={n01} inFST={n01f}")

    summary.write_text("".join(lines))
    print(f"wrote {summary}")


if __name__ == "__main__":
    main()
