#!/usr/bin/env python3
"""
Script 04: Merge 100-kb Pangenome Compartment, Annotation, and Diversity Tables

Purpose:
  Performs an inner-checked relational merge of 100-kb genomic windows across
  pangenome compartments (core/softcore/shared/private bp), genomic annotations
  (TEs, gene density, exon fraction, GC, reference gaps), and non-core
  diversity (ncd_within and ncd_between), asserting identical window grids.

Manuscript Mapping:
  Upstream master window table feeding Results Sections 2-5, Fig. S1c-d, and Fig. S4b.

Inputs:
  - $PGCORE_ROOT/scan/windows_100000.tsv
  - $PGCORE_ROOT/annotation/annotation_windows.tsv
  - $PGCORE_ROOT/ncd/ncd_100000.tsv

Outputs:
  - $PGCORE_ROOT/annotation/windows_merged.tsv

Usage:
  PGCORE_ROOT=/path/to/pgcore_out python3 04_merge_windows.py
"""
from __future__ import annotations

import os
import sys

if os.environ.get("PGCORE_PKG"):
    sys.path.insert(0, os.environ["PGCORE_PKG"])

from pgcore.pipeline import merge_tables  # noqa: E402

ROOT = os.environ.get("PGCORE_ROOT", os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..")))


def main():
    win = os.path.join(ROOT, "scan", "windows_100000.tsv")
    ann = os.path.join(ROOT, "annotation", "annotation_windows.tsv")
    ncd = os.path.join(ROOT, "ncd", "ncd_100000.tsv")
    out = os.path.join(ROOT, "annotation", "windows_merged.tsv")

    tmp = os.path.join(ROOT, "annotation", "_scan_ann.tsv")
    merge_tables(win, ann, tmp)
    merge_tables(tmp, ncd, out)
    os.remove(tmp)

    # QC: identical window grid on both sides
    import csv
    def grid(path):
        with open(path) as fh:
            r = csv.DictReader(fh, delimiter="\t")
            return {(x["contig"], int(x["start"])) for x in r}
    g1, g2 = grid(win), grid(ncd)
    print(f"windows: scan={len(g1)} ncd={len(g2)} "
          f"shared={len(g1 & g2)} out={len(grid(out))}")
    if g1 != g2:
        sys.exit("ERROR: window grids differ between scan and ncd")


if __name__ == "__main__":
    main()
