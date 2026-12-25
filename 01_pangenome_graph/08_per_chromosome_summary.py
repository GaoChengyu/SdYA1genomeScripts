#!/usr/bin/env python3
"""
Script 08: Consolidated Per-Chromosome Graph Composition Summary

Purpose:
  Combines chromosome-level pangenome compartment percentages, haplotype counts,
  mean/median NCD, TE fraction, gene density, GC content, and reference gaps.

Manuscript Mapping:
  Table S1 (Per_chromosome section) and Fig. S1d.

Inputs:
  - $PGCORE_ROOT/scan/chromosomes.tsv, tables/chrom_summary.tsv, meta/chrom_haplotype_coverage.tsv

Outputs:
  - $PGCORE_ROOT/tables/per_chromosome_summary.tsv

Usage:
  PGCORE_ROOT=/path/to/pgcore_out python3 08_per_chromosome_summary.py
"""
import csv
import os

ROOT = os.environ.get("PGCORE_ROOT", os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..")))


def rd(p):
    with open(p) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def main():
    chrom = {r["contig"]: r for r in rd(os.path.join(ROOT, "scan", "chromosomes.tsv"))}
    summ = {r["contig"]: r for r in rd(os.path.join(ROOT, "tables", "chrom_summary.tsv"))}
    cov = {r["ref_chrom"]: r for r in rd(os.path.join(ROOT, "meta", "chrom_haplotype_coverage.tsv"))}
    out = os.path.join(ROOT, "tables", "per_chromosome_summary.tsv")
    with open(out, "w") as fh:
        fh.write("contig\tlength_bp\tn_haplotypes\tcore_pct\tsoftcore_pct\tshared_pct\t"
                 "private_pct\tindividual_core_pct\tncd_mean\tncd_median\tte_frac\t"
                 "gene_density\tgc_frac\trefgap_frac\n")
        for i in range(1, 26):
            c = f"chr{i}"
            ch, s, v = chrom[c], summ[c], cov[c]
            ref = int(ch["ref_bp"])
            pct = lambda k: f"{100*float(ch[k])/ref:.2f}"
            fh.write("\t".join([
                c, str(ref), v["n_haplotypes"], pct("core_bp"), pct("softcore_bp"),
                pct("shared_bp"), pct("private_bp"), pct("relaxed_core_bp"),
                f"{float(s['ncd_mean']):.4f}", f"{float(s['ncd_median']):.4f}",
                f"{float(s['te_frac_mean']):.4f}", f"{float(s['gene_density_mean']):.2f}",
                f"{float(s['gc_frac_mean']):.4f}", f"{float(s['refgap_frac_mean']):.4f}"]) + "\n")
    print("wrote", out)


if __name__ == "__main__":
    main()
