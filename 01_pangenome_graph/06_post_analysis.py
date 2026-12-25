#!/usr/bin/env python3
"""
Script 06: Window-Level Chromosome, TE-Family, and Within-Individual NCD Summaries

Purpose:
  Aggregates 100-kb merged window statistics into per-chromosome means/medians,
  TE-family enrichment ratios comparing top-10% core vs. bottom-10% variable
  windows, top-100 most diverse windows, and mean within/between-individual NCD.

Manuscript Mapping:
  Results Section 3 and Table S1.

Inputs:
  - $PGCORE_ROOT/annotation/windows_merged.tsv

Outputs:
  - $PGCORE_ROOT/tables/chrom_summary.tsv
  - $PGCORE_ROOT/tables/te_family_summary.tsv
  - $PGCORE_ROOT/tables/top_variable_windows.tsv
  - $PGCORE_ROOT/tables/ncd_individual_summary.tsv

Usage:
  PGCORE_ROOT=/path/to/pgcore_out python3 06_post_analysis.py
"""
from __future__ import annotations

import os
import sys
from collections import defaultdict

ROOT = os.environ.get("PGCORE_ROOT", os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..")))
MERGED = os.path.join(ROOT, "annotation", "windows_merged.tsv")
OUT = os.path.join(ROOT, "tables")


def read_tsv(path):
    with open(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            if not line.strip():
                continue
            vals = line.rstrip("\n").split("\t")
            yield dict(zip(header, vals))


def fnum(v, default=0.0):
    try:
        return float(v)
    except (TypeError, ValueError):
        return default


def rank(x):
    order = sorted(range(len(x)), key=lambda i: x[i])
    r = [0.0] * len(x)
    i = 0
    while i < len(x):
        j = i
        while j + 1 < len(x) and x[order[j + 1]] == x[order[i]]:
            j += 1
        avg = (i + j) / 2.0
        for k in range(i, j + 1):
            r[order[k]] = avg
        i = j + 1
    return r


def pearson(a, b):
    n = len(a)
    if n < 3:
        return float("nan")
    ma, mb = sum(a) / n, sum(b) / n
    va = sum((x - ma) ** 2 for x in a)
    vb = sum((x - mb) ** 2 for x in b)
    if va <= 0 or vb <= 0:
        return float("nan")
    return sum((x - ma) * (y - mb) for x, y in zip(a, b)) / (va * vb) ** 0.5


def spearman(a, b):
    return pearson(rank(a), rank(b))


def main():
    rows = list(read_tsv(MERGED))
    if not rows:
        sys.exit(f"empty table: {MERGED}")
    os.makedirs(OUT, exist_ok=True)
    cols = set(rows[0])
    te_cols = sorted(c for c in cols if c.startswith("te_") and c != "te_frac")

    # ------------------------------------------------------------ per chrom
    by = defaultdict(list)
    for r in rows:
        by[r["contig"]].append(r)
    key = lambda c: int(c[3:]) if c[3:].isdigit() else 10 ** 6

    with open(os.path.join(OUT, "chrom_summary.tsv"), "w") as out:
        out.write("contig\tn_windows\twin_bp\tncd_mean\tncd_median\t"
                  "core_frac_mean\tte_frac_mean\tgene_density_mean\t"
                  "gc_frac_mean\tn_hap_covered_mean\trefgap_frac_mean\n")
        for contig in sorted(by, key=key):
            g = by[contig]
            n = len(g)
            def mean(col):
                v = [fnum(r.get(col, "")) for r in g if r.get(col, "") != ""]
                return sum(v) / len(v) if v else 0.0
            ncd = sorted(fnum(r["ncd"]) for r in g)
            med = ncd[len(ncd) // 2] if ncd else 0.0
            out.write(f"{contig}\t{n}\t{sum(fnum(r['win_len']) for r in g):.0f}\t"
                      f"{mean('ncd'):.5f}\t{med:.5f}\t{mean('core_frac'):.5f}\t"
                      f"{mean('te_frac'):.5f}\t{mean('gene_density'):.4f}\t"
                      f"{mean('gc_frac'):.5f}\t{mean('n_hap_covered'):.3f}\t"
                      f"{mean('refgap_frac'):.5f}\n")

    # ------------------------------------------------------- TE by NCD class
    cf = sorted(fnum(r.get("core_frac", "")) for r in rows)
    q_hi = cf[int(len(cf) * 0.9)]
    q_lo = cf[int(len(cf) * 0.1)]
    core = [r for r in rows if fnum(r.get("core_frac", "")) >= q_hi]
    var = [r for r in rows if fnum(r.get("core_frac", "")) <= q_lo]
    with open(os.path.join(OUT, "te_family_summary.tsv"), "w") as out:
        out.write("te_class\tmean_core_top10\tmean_zero_core\tfold_change\t"
                  "spearman_with_ncd\tn_core_windows\tn_variable_windows\n")
        ncd_all = [fnum(r["ncd"]) for r in rows]
        def frac(r, c):
            wl = fnum(r.get("win_len", ""), 1.0) or 1.0
            return fnum(r.get(c, "")) / wl
        for c in te_cols:
            cv = [frac(r, c) for r in core]
            vv = [frac(r, c) for r in var]
            mc = sum(cv) / len(cv) if cv else 0.0
            mv = sum(vv) / len(vv) if vv else 0.0
            fc = (mv / mc) if mc > 0 else float("inf") if mv > 0 else 0.0
            rho = spearman([frac(r, c) for r in rows], ncd_all)
            out.write(f"{c}\t{mc:.6f}\t{mv:.6f}\t{fc:.4f}\t{rho:.4f}\t"
                      f"{len(core)}\t{len(var)}\n")

    # --------------------------------------------------------- top variable
    ok_rows = [r for r in rows
               if fnum(r.get("refgap_frac", "")) <= 0.5
               and fnum(r.get("n_hap_covered", "")) >= 16]
    top = sorted(ok_rows, key=lambda r: fnum(r["ncd"]), reverse=True)[:100]
    extra = ["ncd", "bp_hap_total", "n_hap_covered", "core_frac", "te_frac",
             "gene_density", "gc_frac", "refgap_frac"]
    extra = [c for c in extra if c in cols]
    with open(os.path.join(OUT, "top_variable_windows.tsv"), "w") as out:
        out.write("rank\tcontig\tstart\tend\t" + "\t".join(extra) + "\n")
        for i, r in enumerate(top, 1):
            out.write(f"{i}\t{r['contig']}\t{r['start']}\t{r['end']}\t" +
                      "\t".join(r.get(c, "") for c in extra) + "\n")

    # ------------------------------------------------- individual NCD comps
    comp = [c for c in cols if c.startswith("ncd_within_") or c == "ncd_between"]
    if comp:
        with open(os.path.join(OUT, "ncd_individual_summary.tsv"), "w") as out:
            out.write("component\tmean\tn_windows\n")
            for c in comp:
                v = [fnum(r.get(c, "")) for r in rows if r.get(c, "") != ""]
                out.write(f"{c}\t{sum(v)/len(v) if v else 0:.6f}\t{len(v)}\n")

    print(f"windows={len(rows)} contigs={len(by)} core_windows={len(core)} "
          f"variable_windows={len(var)} te_classes={len(te_cols)}")


if __name__ == "__main__":
    sys.exit(main())
