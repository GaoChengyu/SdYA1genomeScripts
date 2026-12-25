#!/usr/bin/env python3
"""
Script 02: Per-Chromosome Haplotype Coverage Audit from Cactus Partitioning

Purpose:
  Parses the Minigraph-Cactus chromosome partitioning log (minigraph.split.log)
  to build the haplotype-to-reference-chromosome lookup table and summarize how
  many of the 16 phased haplotypes enter each chromosome subgraph (identifying
  partial exclusion of fused chromosomes chr24 [14/16] and chr25 [10/16]).

Manuscript Mapping:
  Results Section 2, Table S1, and Table S2.

Inputs:
  - $MINIGRAPH_SPLIT_LOG (default: $PGCORE_ROOT/raw_inputs/minigraph.split.log)

Outputs:
  - $PGCORE_ROOT/meta/chrom_haplotype_coverage.tsv
  - $PGCORE_ROOT/meta/path_to_refchrom.tsv

Usage:
  PGCORE_ROOT=/path/to/pgcore_out python3 02_build_refcoverage.py
"""
from __future__ import annotations

import collections
import os
import re

ROOT = os.environ.get("PGCORE_ROOT", os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..")))
SPLIT = os.environ.get("MINIGRAPH_SPLIT_LOG", os.path.join(ROOT, "raw_inputs", "minigraph.split.log"))
REF = "Sd_hapA"
OUT = os.path.join(ROOT, "meta", "chrom_haplotype_coverage.tsv")
MAP = os.path.join(ROOT, "meta", "path_to_refchrom.tsv")


def main():
    mapping = {}
    ambiguous = []
    with open(SPLIT) as fh:
        for line in fh:
            m = re.match(r"Assigned contig to (chr\d+): id=([^|]+)\|(\S+)", line)
            if m:
                mapping[(m.group(2), m.group(3))] = m.group(1)
                continue
            m = re.search(r"ambiguous.*id=([^|]+)\|(\S+)", line)
            if m:
                ambiguous.append((m.group(1), m.group(2)))

    cov = collections.defaultdict(set)
    for (sample, contig), chrom in mapping.items():
        cov[chrom].add(sample)
    for i in range(1, 26):
        cov[f"chr{i}"].add(REF)          # reference backbone path

    with open(OUT, "w") as out:
        out.write("ref_chrom\tn_haplotypes\tfrac_of_16\tmissing_haplotypes\n")
        for i in range(1, 26):
            c = f"chr{i}"
            have = cov.get(c, set())
            missing = sorted({s for s, _ in mapping} | {REF} - have) if False else \
                sorted(({s for s, _ in mapping} | {REF}) - have)
            out.write(f"{c}\t{len(have)}\t{len(have)/16:.3f}\t{','.join(missing)}\n")

    with open(MAP, "w") as out:
        out.write("sample\tinput_contig\tref_chrom\n")
        for (s, c), r in sorted(mapping.items()):
            out.write(f"{s}\t{c}\t{r}\n")

    print(f"assigned={len(mapping)} ambiguous={ambiguous}")
    for i in (1, 24, 25):
        c = f"chr{i}"
        print(c, len(cov[c]), sorted(cov[c]))


if __name__ == "__main__":
    main()
