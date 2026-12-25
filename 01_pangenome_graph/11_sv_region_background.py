#!/usr/bin/env python3
"""
Script 11: Genomic Context Background Base Proportions and SV Depletion

Purpose:
  Computes exact non-redundant reference base-pair coverage across exons,
  introns, 2-kb promoters, and intergenic sequence from Sdav.gene.gff, and
  compares observed SV start distributions to genomic expectation.

Manuscript Mapping:
  Results Section 3, Fig. S2a, and Table S4.

Inputs:
  - $GENE_GFF (Sdav.gene.gff), $PGCORE_ROOT/meta/contig_alias.tsv, sv/sv_by_region.tsv

Outputs:
  - $PGCORE_ROOT/tables/sv_region_background.tsv
  - $PGCORE_ROOT/tables/sv_region_enrichment.tsv

Usage:
  PGCORE_ROOT=/path/to/pgcore_out python3 11_sv_region_background.py
"""
from __future__ import annotations

import csv
import os
import sys

sys.path.insert(0, os.path.join(ROOT, "pgcore_dev"))
sys.path.insert(0, os.path.join(ROOT, "pgcore_dev", "pgcore"))

from pgcore.sv import read_contig_map, read_gff_features  # noqa: E402

ROOT = os.environ.get("PGCORE_ROOT", os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..")))
GFF = os.environ.get("GENE_GFF", os.path.join(ROOT, "raw_inputs", "Sdav.gene.gff"))
ALIAS = os.path.join(ROOT, "meta", "contig_alias.tsv")
SV = os.path.join(ROOT, "sv")
TAB = os.path.join(ROOT, "tables")


def merge_len(intervals):
    if not intervals:
        return 0
    intervals = sorted(intervals)
    total = 0
    cs, ce = intervals[0]
    for s, e in intervals[1:]:
        if s <= ce:
            ce = max(ce, e)
        else:
            total += ce - cs
            cs, ce = s, e
    return total + ce - cs


def main():
    feats = read_gff_features(GFF, read_contig_map(ALIAS), promoter_bp=2000)
    stats = {}
    for contig, cf in feats.items():
        if not contig.startswith("chr") or not contig[3:].isdigit():
            continue
        exons, genes, promoters = [], [], []
        for g in cf.genes:
            genes.append((g.start, g.end))
            for (s, e, _k) in g.exons:
                exons.append((s, e))
            ps, pe = g.promoter
            if pe > ps:
                promoters.append((ps, pe))
        gene_bp = merge_len(genes)
        exon_bp = merge_len(exons)
        # promoters outside genes only
        gene_iv = sorted(genes)
        prom_bp = 0
        for ps, pe in promoters:
            # subtract overlap with gene intervals
            pieces = [(ps, pe)]
            for gs, ge in gene_iv:
                new = []
                for a, b in pieces:
                    if ge <= a or gs >= b:
                        new.append((a, b))
                    else:
                        if a < gs:
                            new.append((a, min(gs, b)))
                        if b > ge:
                            new.append((max(ge, a), b))
                pieces = new
                if not pieces:
                    break
            prom_bp += merge_len(pieces)
        intr_bp = gene_bp - exon_bp
        stats[contig] = (gene_bp, exon_bp, intr_bp, prom_bp)

    total = {
        "exon": sum(v[1] for v in stats.values()),
        "intron": sum(v[2] for v in stats.values()),
        "promoter": sum(v[3] for v in stats.values()),
    }
    genome = 964_300_122
    total["intergenic"] = genome - sum(total.values())
    print("background:", total, "sum", sum(total.values()))

    with open(os.path.join(TAB, "sv_region_background.tsv"), "w") as out:
        out.write("region\tbp\tfrac\n")
        for r in ("exon", "intron", "promoter", "intergenic"):
            out.write(f"{r}\t{total[r]}\t{total[r]/genome:.5f}\n")

    # observed SV starts per region and per class
    obs = {}
    with open(os.path.join(SV, "sv_by_region.tsv")) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r["scope"] == "sv":
                obs[(r["class"], r["region"])] = obs.get((r["class"], r["region"]), 0) + int(r["n"])
    with open(os.path.join(TAB, "sv_region_enrichment.tsv"), "w") as out:
        out.write("class\tregion\tn_obs\tobs_frac\texp_frac\tenrichment\n")
        for cls in ("INS", "DEL", "INV", "DUP", "COMPLEX"):
            tot = sum(obs.get((cls, r), 0) for r in total)
            if not tot:
                continue
            for r in ("exon", "intron", "promoter", "intergenic"):
                n = obs.get((cls, r), 0)
                exp = total[r] / genome
                out.write(f"{cls}\t{r}\t{n}\t{n/tot:.5f}\t{exp:.5f}\t"
                          f"{(n/tot)/exp if exp else 0:.3f}\n")
    print("wrote sv_region_background.tsv / sv_region_enrichment.tsv")


if __name__ == "__main__":
    main()
