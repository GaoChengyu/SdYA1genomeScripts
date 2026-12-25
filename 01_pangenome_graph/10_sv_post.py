#!/usr/bin/env python3
"""
Script 10: Structural Variant Summary and TE Breakpoint Enrichment

Purpose:
  Summarizes the 512,460 pangenome structural variants (sv_events.tsv.gz),
  computes TE superfamily enrichment at SV breakpoints relative to genome-wide
  TE span, and exports high-impact exon/splice-disrupting SV tracks.

Manuscript Mapping:
  Results Section 3, Fig. 3c, and Table S4.

Inputs:
  - $PGCORE_ROOT/sv/sv_events.tsv.gz, sv_affected_genes.tsv, sv_summary.tsv,
    sv_by_region.tsv, sv_te_summary.tsv, TE.merge.bed

Outputs:
  - $PGCORE_ROOT/tables/sv_te_enrichment.tsv
  - $PGCORE_ROOT/tables/sv_high_impact_genes.tsv
  - $PGCORE_ROOT/tables/sv_key_metrics.tsv
  - $PGCORE_ROOT/sv/sv_high_impact.bed

Usage:
  PGCORE_ROOT=/path/to/pgcore_out python3 10_sv_post.py
"""
from __future__ import annotations

import csv
import gzip
import os
import sys
from collections import Counter, defaultdict

ROOT = os.environ.get("PGCORE_ROOT", os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..")))
SV = os.path.join(ROOT, "sv")
TAB = os.path.join(ROOT, "tables")
TE_BED = os.environ.get("TE_BED", os.path.join(ROOT, "raw_inputs", "TE.merge.bed"))
ALIAS = os.path.join(ROOT, "meta", "contig_alias.tsv")


def read_alias(path):
    out = {}
    with open(path) as fh:
        next(fh)
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) >= 2:
                out[f[0]] = f[1]
    return out


def read_tsv(path):
    with open(path) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            yield r


def te_background(alias):
    """TE bp per level-2 class on the reference contigs (chr*A)."""
    bp = Counter()
    with open(TE_BED) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 4:
                continue
            if alias.get(f[0]) is None:
                continue
            try:
                s, e = int(f[1]), int(f[2])
            except ValueError:
                continue
            name = f[3].split("|")[0]
            parts = name.replace("|", "/").split("/")
            cls = "/".join(parts[:2]) if len(parts) > 1 else parts[0]
            bp[cls] += max(0, e - s)
    return bp


def main():
    os.makedirs(TAB, exist_ok=True)
    alias = read_alias(ALIAS)

    # ---------------------------------------------------------- SV events --
    events_path = os.path.join(SV, "sv_events.tsv.gz")
    if not os.path.exists(events_path):
        sys.exit("missing sv_events.tsv.gz")
    te_bp = te_background(alias)
    total_te = sum(te_bp.values())
    bp_frac = {k: v / total_te for k, v in te_bp.items()}

    brk = Counter()            # TE class at the SV start breakpoint
    n_sv = 0
    n_te = 0
    high = []
    gene_high_te = Counter()
    gene_high = Counter()
    with gzip.open(events_path, "rt") as fh:
        header = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            f = line.rstrip("\n").split("\t")
            r = dict(zip(header, f))
            n_sv += 1
            t = r.get("te_start", "")
            if t:
                brk[t] += 1
                n_te += 1
            if r.get("severity") == "high":
                high.append((r["contig"], int(r["pos"]), int(r["end"]),
                             r["type"], r.get("genes", ""), t, r["sv_len"]))
                te_rel = r.get("te_related", "0") == "1"
                for g in (r.get("genes") or "").split(","):
                    if not g:
                        continue
                    gene_high[g] += 1
                    if te_rel:
                        gene_high_te[g] += 1

    with open(os.path.join(TAB, "sv_te_enrichment.tsv"), "w") as out:
        out.write("te_class\tte_bp\tte_bp_frac\tbreakpoints\tbrk_frac\t"
                  "enrichment\n")
        for cls, n in brk.most_common():
            exp = bp_frac.get(cls, 0)
            obs = n / n_te if n_te else 0
            out.write(f"{cls}\t{te_bp.get(cls,0)}\t{exp:.5f}\t{n}\t{obs:.5f}\t"
                      f"{(obs/exp) if exp else 0:.3f}\n")
        out.write(f"TOTAL\t{total_te}\t1\t{n_te}\t1\t1\n")

    # ------------------------------------------------------ high-impact SV --
    high.sort(key=lambda x: (x[0], x[1]))
    with open(os.path.join(SV, "sv_high_impact.bed"), "w") as out:
        out.write("#chrom\tstart\tend\ttype\tgenes\tte_class\tsv_len\n")
        for c, p, e, t, g, te, L in high:
            out.write(f"{c}\t{p-1}\t{e}\t{t}\t{g or '.'}\t{te or '.'}\t{L}\n")

    # ------------------------------------------------------------ genes ----
    rows = list(read_tsv(os.path.join(SV, "sv_affected_genes.tsv")))
    hi = [r for r in rows if int(r["n_high"]) > 0]
    hi.sort(key=lambda r: (-int(r["n_high"]), -int(r["n_sv"])))
    with open(os.path.join(TAB, "sv_high_impact_genes.tsv"), "w") as out:
        cols = ["gene_id", "contig", "start", "end", "strand", "n_variants",
                "n_snp", "n_sv", "n_high", "n_moderate", "n_low"]
        out.write("\t".join(cols) + "\tn_high_te\n")
        for r in hi:
            out.write("\t".join(r[c] for c in cols) +
                      f"\t{gene_high_te.get(r['gene_id'], 0)}\n")

    # ------------------------------------------------------- key metrics ---
    summ = {r["class"]: r for r in read_tsv(os.path.join(SV, "sv_summary.tsv"))}
    reg = list(read_tsv(os.path.join(SV, "sv_by_region.tsv")))
    te_sum = {r["class"]: r for r in read_tsv(os.path.join(SV, "sv_te_summary.tsv"))
              if r["scope"] == "sv"}
    sv_reg = defaultdict(lambda: defaultdict(int))
    for r in reg:
        if r["scope"] == "sv":
            sv_reg[r["class"]][r["region"]] += int(r["n"])
    all_reg = defaultdict(lambda: defaultdict(int))
    for r in reg:
        if r["scope"] == "all":
            all_reg[r["class"]][r["region"]] += int(r["n"])

    def pct(n, total):
        return f"{100*n/total:.2f}" if total else "0"

    with open(os.path.join(TAB, "sv_key_metrics.tsv"), "w") as out:
        out.write("metric\tvalue\n")
        out.write(f"sv_records_total\t{n_sv}\n")
        for cls in ("INS", "DEL", "INV", "DUP", "COMPLEX"):
            r = summ.get(cls, {})
            out.write(f"sv_{cls}_n\t{r.get('n_sv','0')}\n")
        out.write(f"sv_te_related\t{n_te}\t\n")
        out.write(f"sv_te_related_frac\t{n_te/n_sv:.4f}\n")
        for cls in ("INS", "DEL", "COMPLEX", "DUP"):
            d = sv_reg.get(cls, {})
            tot = sum(d.values())
            if not tot:
                continue
            for regn in ("exon", "splice", "promoter", "intron", "intergenic"):
                out.write(f"sv_{cls}_pct_{regn}\t{pct(d.get(regn,0), tot)}\n")
        for cls in ("SNP", "MNP", "INS", "DEL"):
            d = all_reg.get(cls, {})
            tot = sum(d.values())
            if not tot:
                continue
            out.write(f"all_{cls}_pct_exon\t{pct(d.get('exon',0), tot)}\n")
            out.write(f"all_{cls}_pct_promoter\t{pct(d.get('promoter',0), tot)}\n")
        out.write(f"affected_genes\t{len(rows)}\n")
        out.write(f"high_impact_genes\t{len(hi)}\n")
        out.write(f"high_impact_svs\t{len(high)}\n")
        out.write(f"genes_with_sv\t{sum(1 for r in rows if int(r['n_sv'])>0)}\n")
        out.write(f"genes_with_high_te_sv\t{len(gene_high_te)}\n")
        for cls in ("INS", "DEL", "COMPLEX", "DUP", "INV"):
            r = te_sum.get(cls)
            if r:
                out.write(f"sv_{cls}_te_frac\t{r['frac_related']}\n")

    print(f"SVs={n_sv} TE-related={n_te} high-impact={len(high)} "
          f"affected genes={len(rows)} high-impact genes={len(hi)}")
    print(f"wrote {TAB}/sv_te_enrichment.tsv, sv_high_impact_genes.tsv, sv_key_metrics.tsv")
    print(f"wrote {SV}/sv_high_impact.bed")


if __name__ == "__main__":
    main()
