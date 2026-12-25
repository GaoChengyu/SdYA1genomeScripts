#!/usr/bin/env python3
"""
Script 07: Assignment of Reference Genes and TEs to Pangenome Compartments

Purpose:
  Intersects reference haplotype-A gene models (Sdav.gene.gff) and merged TE
  annotations (TE.merge.bed) against pgcore scan compartment segments
  (core, softcore, shared, private) on chr1A-chr25A.

Manuscript Mapping:
  Results Section 3 and Table S1.

Inputs:
  - $PGCORE_ROOT/scan/regions.bed, meta/contig_alias.tsv
  - $RAW_INPUT_DIR/Sdav.gene.gff, $RAW_INPUT_DIR/TE.merge.bed

Outputs:
  - $PGCORE_ROOT/tables/genes_by_class.tsv
  - $PGCORE_ROOT/tables/te_by_class.tsv
  - $PGCORE_ROOT/tables/gene_class_by_chrom.tsv

Usage:
  PGCORE_ROOT=/path/to/pgcore_out RAW_INPUT_DIR=/path/to/raw_inputs python3 07_gene_te_by_class.py
"""
from __future__ import annotations

import bisect
import gc
import os
import sys
from collections import defaultdict

ALIAS_DIR = os.environ.get("PGCORE_ROOT", os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..")))
META = os.path.join(ALIAS_DIR, "meta")
SCAN = os.path.join(ALIAS_DIR, "scan")
TAB = os.path.join(ALIAS_DIR, "tables")
ROOT = os.environ.get("RAW_INPUT_DIR", os.path.join(os.environ.get("PGCORE_ROOT", "."), "raw_inputs"))

LABELS = {3: "core", 2: "softcore", 1: "shared", 0: "private"}


def read_alias(path):
    m = {}
    with open(path) as fh:
        next(fh)
        for line in fh:
            a, b = line.rstrip("\n").split("\t")[:2]
            m[a] = b
    return m


def read_regions(path):
    by = defaultdict(list)
    with open(path) as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            c, s, e, _label, code = line.rstrip("\n").split("\t")[:5]
            by[c].append((int(s), int(e), int(code)))
    for c in by:
        by[c].sort()
    return by


def classify_span(by, starts_by, contig, s, e):
    """Return (class of largest overlap, bp per class, fully-contained class)."""
    segs = by.get(contig)
    if not segs:
        return None, {}, None
    starts = starts_by[contig]
    i = max(0, bisect.bisect_right(starts, s) - 1)
    bp = defaultdict(int)
    seq = []
    while i < len(segs) and segs[i][0] < e:
        a, b, code = segs[i]
        ov = min(e, b) - max(s, a)
        if ov > 0:
            bp[code] += ov
            seq.append((max(s, a), min(e, b), code))
        i += 1
    if not bp:
        return None, {}, None
    major = max(bp, key=lambda k: (bp[k], -k))
    # fully contained: every base of the span covered by one single class
    covered = sum(bp.values())
    full = major if (covered == e - s and len(set(c for c in bp)) == 1) else None
    return major, dict(bp), full


def main():
    gc.disable()
    alias = read_alias(os.path.join(META, "contig_alias.tsv"))
    regions = read_regions(os.path.join(SCAN, "regions.bed"))
    starts_by = {c: [x[0] for x in segs] for c, segs in regions.items()}
    os.makedirs(TAB, exist_ok=True)

    # ---------------------------------------------------------------- genes
    gene_rows = []
    with open(os.path.join(ROOT, "Sdav.gene.gff")) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] != "gene":
                continue
            contig = alias.get(f[0])
            if not contig:
                continue
            s, e = int(f[3]) - 1, int(f[4])
            gene_rows.append((contig, s, e, f[8]))

    n_by_class = defaultdict(int)
    bp_by_class = defaultdict(int)
    full_by_class = defaultdict(int)
    per_chrom = defaultdict(lambda: defaultdict(int))
    unassigned = 0
    for contig, s, e, _attr in gene_rows:
        major, bp, full = classify_span(regions, starts_by, contig, s, e)
        if major is None:
            unassigned += 1
            per_chrom[contig]["unassigned"] += 1
            continue
        lab = LABELS[major]
        n_by_class[lab] += 1
        bp_by_class[lab] += e - s
        if full is not None:
            full_by_class[lab] += 1
        per_chrom[contig][lab] += 1

    total = sum(n_by_class.values())
    with open(os.path.join(TAB, "genes_by_class.tsv"), "w") as out:
        out.write("class\tn_genes\tpct_genes\tgene_bp\tmean_gene_len\t"
                  "n_fully_contained\n")
        for lab in ("core", "softcore", "shared", "private"):
            n = n_by_class[lab]
            out.write(f"{lab}\t{n}\t{100*n/total if total else 0:.3f}\t"
                      f"{bp_by_class[lab]}\t"
                      f"{(bp_by_class[lab]/n) if n else 0:.2f}\t"
                      f"{full_by_class[lab]}\n")
        out.write(f"unassigned\t{unassigned}\t0\t0\t0\t0\n")

    with open(os.path.join(TAB, "gene_class_by_chrom.tsv"), "w") as out:
        out.write("contig\tcore\tsoftcore\tshared\tprivate\tunassigned\ttotal\n")
        for contig in sorted(per_chrom, key=lambda c: int(c[3:])):
            d = per_chrom[contig]
            tot = sum(d.values())
            out.write(f"{contig}\t{d['core']}\t{d['softcore']}\t{d['shared']}\t"
                      f"{d['private']}\t{d['unassigned']}\t{tot}\n")

    # ------------------------------------------------------------------ TEs
    # Merge TE intervals per reference contig, then intersect with class segments.
    te_iv = defaultdict(list)
    with open(os.path.join(ROOT, "TE.merge.bed")) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 3:
                continue
            contig = alias.get(f[0])
            if not contig:
                continue
            try:
                s, e = int(f[1]), int(f[2])
            except ValueError:
                continue
            if e > s:
                te_iv[contig].append((s, e, f[3].split("|")[0]))

    class_bp = defaultdict(int)
    chrom_total = defaultdict(int)
    for contig, ivs in te_iv.items():
        ivs.sort()
        merged = []
        for s, e, _cls in ivs:
            if merged and s <= merged[-1][1]:
                merged[-1][1] = max(merged[-1][1], e)
            else:
                merged.append([s, e])
        chrom_total[contig] = sum(e - s for s, e in merged)
        segs = regions.get(contig, [])
        j = 0
        for s, e, code in segs:
            while j < len(merged) and merged[j][1] <= s:
                j += 1
            k = j
            while k < len(merged) and merged[k][0] < e:
                a, b = merged[k]
                class_bp[code] += max(0, min(e, b) - max(s, a))
                k += 1

    ref_bp = {code: sum(e - s for s, e, c in segs) for code in LABELS
              for segs in [regions.get(c, []) for c in regions]}
    # recompute cleanly
    ref_bp = defaultdict(int)
    for segs in regions.values():
        for s, e, code in segs:
            ref_bp[code] += e - s
    with open(os.path.join(TAB, "te_by_class.tsv"), "w") as out:
        out.write("class\tregion_bp\tte_bp\tte_frac\n")
        for code in (3, 2, 1, 0):
            r = ref_bp[code]
            t = class_bp[code]
            out.write(f"{LABELS[code]}\t{r}\t{t}\t{100*t/r if r else 0:.4f}\n")

    print("genes:", dict(n_by_class), "unassigned:", unassigned)
    print("TE class bp:", {LABELS[c]: class_bp[c] for c in (3, 2, 1, 0)})


if __name__ == "__main__":
    sys.exit(main())
