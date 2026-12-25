#!/usr/bin/env python3
"""
Script 09: Headline Pangenome Metrics Collector

Purpose:
  Collects key global graph statistics (nodes, edges, core/dispensable/private
  spans, rarefaction endpoints, window counts, Spearman correlations, and
  chr24/chr25 completeness metrics) into one audit table.

Manuscript Mapping:
  Results Section 3 and Table S1.

Inputs:
  - Outputs from Scripts 01-08 under $PGCORE_ROOT

Outputs:
  - $PGCORE_ROOT/tables/key_metrics.tsv

Usage:
  PGCORE_ROOT=/path/to/pgcore_out python3 09_key_metrics.py
"""
from __future__ import annotations

import csv
import json
import os

ROOT = os.environ.get("PGCORE_ROOT", os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..")))


def rd(path):
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def main():
    stats = json.load(open(os.path.join(ROOT, "scan", "graph_stats.json")))
    comp = {(r["scope"], r["category"]): r for r in
            rd(os.path.join(ROOT, "scan", "tables", "composition.tsv"))}
    chrom = rd(os.path.join(ROOT, "scan", "chromosomes.tsv"))
    growth = rd(os.path.join(ROOT, "scan", "tables", "growth.tsv"))
    ncds = json.load(open(os.path.join(ROOT, "ncd", "ncd_summary.json")))
    corr = {r["feature"]: r for r in
            rd(os.path.join(ROOT, "stats", "correlation_results.tsv"))}
    genes = {r["class"]: r for r in rd(os.path.join(ROOT, "tables", "genes_by_class.tsv"))}
    te = {r["class"]: r for r in rd(os.path.join(ROOT, "tables", "te_by_class.tsv"))}
    cov = rd(os.path.join(ROOT, "meta", "chrom_haplotype_coverage.tsv"))
    comp25 = {r["contig"]: r for r in
              rd(os.path.join(ROOT, "supplementary", "chr24_25_completeness.tsv"))}
    merged = rd(os.path.join(ROOT, "annotation", "windows_merged.tsv"))
    chromean = rd(os.path.join(ROOT, "tables", "chrom_summary.tsv"))

    ref_bp = int(stats["reference_stats"]["ref_bp"])
    total = int(stats["graph_total_bp"])
    relaxed = int(stats["reference_stats"]["relaxed_core_bp"])
    ncd_vals = sorted(float(r["ncd"]) for r in merged)
    n_zero = sum(1 for r in merged if float(r["core_frac"]) <= 0.001)
    te_bp_total = sum(int(te[k]["te_bp"]) for k in ("core", "softcore", "shared", "private"))

    rows = []
    def add(k, v, note=""):
        rows.append((k, v, note))

    add("graph_nodes", stats["n_nodes"])
    add("graph_edges", stats["n_edges"])
    add("graph_bp", total)
    add("reference_sample", f'{stats["reference"]["sample"]}#{stats["reference"]["hap"]}')
    add("reference_bp", ref_bp)
    add("haplotypes", stats["n_haplotypes"])
    add("individuals", stats["n_individuals"])
    add("pangenome_reference_ratio", round(total / ref_bp, 3))
    add("core_bp", comp[("Reference", "Core")]["bp"],
        f'{100*float(comp[("Reference","Core")]["pct"]):.2f}% of reference')
    add("softcore_bp", comp[("Reference", "Softcore")]["bp"],
        f'{100*float(comp[("Reference","Softcore")]["pct"]):.2f}% of reference')
    add("shared_bp", comp[("Reference", "Shared")]["bp"],
        f'{100*float(comp[("Reference","Shared")]["pct"]):.2f}% of reference')
    add("private_bp", comp[("Reference", "Private")]["bp"],
        f'{100*float(comp[("Reference","Private")]["pct"]):.2f}% of reference')
    add("individual_level_core_bp", relaxed,
        f"{100*relaxed/ref_bp:.2f}% of reference")
    add("pan_bp_at_1_hap", growth[0]["pan"])
    add("pan_bp_at_16_hap", growth[-1]["pan"])
    add("growth_core_bp_at_k1", growth[0]["core"])
    add("growth_core_bp_at_k16", growth[-1]["core"],
        "presence-based rarefaction (global definition; see core_bp for per-contig)")
    add("pan_gain_last_step_bp", int(float(growth[-1]["pan"]) - float(growth[-2]["pan"])))
    add("windows_100kb", len(merged))
    add("windows_core_frac_zero", n_zero, f"{100*n_zero/len(merged):.1f}% of windows")
    add("windows_with_core_ge_90pct", sum(1 for r in merged if float(r["core_frac"]) >= 0.9))
    add("ncd_mean_bp_weighted", round(ncds["mean_ncd_bp_weighted"], 4))
    add("ncd_median_window", round(ncd_vals[len(ncd_vals)//2], 4))
    lo = min(chromean, key=lambda r: float(r["ncd_mean"]))
    hi = max(chromean, key=lambda r: float(r["ncd_mean"]))
    add("ncd_chrom_lowest", f'{lo["contig"]}={float(lo["ncd_mean"]):.4f}')
    add("ncd_chrom_highest", f'{hi["contig"]}={float(hi["ncd_mean"]):.4f}')
    for feat in ("te_frac", "gene_density", "exon_frac", "gc_frac"):
        r = corr[feat]
        add(f"spearman_ncd_{feat}", round(float(r["spearman"]), 4),
            f'95%CI {float(r["ci_low"]):.3f}..{float(r["ci_high"]):.3f}, n={r["n"]}')
    for k in ("core", "softcore", "shared", "private"):
        add(f"genes_{k}", genes[k]["n_genes"],
            f'{float(genes[k]["pct_genes"]):.2f}% of genes')
    for k in ("core", "softcore", "shared", "private"):
        add(f"te_frac_{k}", round(float(te[k]["te_frac"]), 2), "percent of region bp")
    add("te_fraction_reference", round(100 * te_bp_total / ref_bp, 2), "percent of reference bp")
    for r in cov:
        if r["ref_chrom"] in ("chr24", "chr25"):
            add(f'{r["ref_chrom"]}_haplotypes', r["n_haplotypes"],
                "missing: " + (r["missing_haplotypes"] or "-"))
    for c in ("chr24", "chr25"):
        r = comp25[c]
        add(f"{c}_local_core_pct",
            round(100 * int(r["local_core_bp"]) / int(r["ref_bp"]), 2),
            f'local haplotypes={r["n_haplotypes_local"]}')

    out = os.path.join(ROOT, "tables", "key_metrics.tsv")
    os.makedirs(os.path.dirname(out), exist_ok=True)
    with open(out, "w") as fh:
        fh.write("metric\tvalue\tnote\n")
        for k, v, note in rows:
            fh.write(f"{k}\t{v}\t{note}\n")
    print(f"wrote {out} ({len(rows)} metrics)")


if __name__ == "__main__":
    main()
