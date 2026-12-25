#!/usr/bin/env python3
"""
Script 05: Completeness-Aware Classification of Partition-Excluded Chromosomes

Purpose:
  Re-classifies nodes on chromosomes with incomplete haplotype representation in
  the variation graph (chr24: 14/16 haplotypes; chr25: 10/16 haplotypes) relative
  to the locally present haplotype count rather than the global H = 16 cutoff.

Manuscript Mapping:
  Results Section 2 and Fig. S1d (chr24/chr25 partitioning boundary).

Inputs:
  - --gfa      : Renamed Minigraph-Cactus graph (sdavPan.renamed.gfa.gz)
  - --scan-dir : pgcore scan directory (node_len.npy, node_mask.npy)

Outputs:
  - chr24_25.local_regions.bed and chr24_25_completeness.tsv

Usage:
  python3 05_chr_completeness.py --gfa sdavPan.renamed.gfa.gz --scan-dir $PGCORE_ROOT/scan --outdir $PGCORE_ROOT/supplementary
"""
from __future__ import annotations

import argparse
import json
import os
import subprocess

import numpy as np

TRANS = bytes.maketrans(b"><+-,", b"     ")
CLASS = {3: "core", 2: "softcore", 1: "shared", 0: "private"}


def classify(cnt, n_local, private_max=1):
    codes = np.ones(cnt.shape[0], dtype=np.uint8)
    soft_min = max(1, n_local - 1)
    if soft_min < n_local:
        codes[cnt >= soft_min] = 2
    codes[cnt >= n_local] = 3
    codes[(cnt >= 1) & (cnt <= private_max) & (cnt < n_local)] = 0
    return codes


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--gfa", required=True)
    ap.add_argument("--scan-dir", required=True)
    ap.add_argument("--reference", default="Sd_hapA")
    ap.add_argument("--contigs", default="chr24,chr25")
    ap.add_argument("--outdir", required=True)
    args = ap.parse_args()
    wanted = set(args.contigs.split(","))
    os.makedirs(args.outdir, exist_ok=True)

    node_len = np.load(os.path.join(args.scan_dir, "node_len.npy"))
    mask = np.load(os.path.join(args.scan_dir, "node_mask.npy"))[:, 0]
    with open(os.path.join(args.scan_dir, "graph_stats.json")) as fh:
        H = int(json.load(fh)["n_haplotypes"])

    proc = subprocess.Popen(["pigz", "-dc", args.gfa], stdout=subprocess.PIPE,
                            bufsize=1 << 24)
    rows = []
    bed_path = os.path.join(args.outdir, "chr24_25.local_regions.bed")
    with open(bed_path, "w") as bed:
        bed.write("#chrom\tstart\tend\tclass\tclass_code\tlength\tn_nodes\t"
                  "n_haplotypes_local\n")
        for raw in proc.stdout:
            if raw[:1] != b"W":
                continue
            f = raw.rstrip(b"\n").split(b"\t")
            if len(f) < 7:
                continue
            if f[1].decode() != args.reference:
                continue
            contig = f[3].decode()
            if contig not in wanted:
                continue
            toks = f[6].translate(TRANS).split()
            idx = np.fromiter((int(t) - 1 for t in toks), dtype=np.int64,
                              count=len(toks))
            L = node_len[idx].astype(np.int64)
            cnt = np.bitwise_count(mask[idx]).astype(np.int64)
            span = int(L.sum())
            n_local = int(cnt.max())
            codes = classify(cnt, n_local)
            strict = classify(cnt, H)

            cum = np.concatenate(([0], np.cumsum(L)))
            for label, cc in (("local", codes), ("strict", strict)):
                change = np.flatnonzero(np.diff(cc) != 0) + 1
                bound = np.concatenate(([0], change, [idx.size]))
                for a, b in zip(bound[:-1], bound[1:]):
                    if b <= a:
                        continue
                    s, e = int(cum[a]), int(cum[b])
                    if label == "local":
                        bed.write(f"{contig}\t{s}\t{e}\t{CLASS[int(cc[a])]}\t"
                                  f"{int(cc[a])}\t{e-s}\t{b-a}\t{n_local}\n")
            row = {"contig": contig, "ref_bp": span, "n_haplotypes_local": n_local,
                   "global_H": H}
            for label, cc in (("strict", strict), ("local", codes)):
                for code, name in CLASS.items():
                    row[f"{label}_{name}_bp"] = int(L[cc == code].sum())
            rows.append(row)
            print(f"{contig}: ref {span/1e6:.1f} Mb, local haplotypes={n_local}, "
                  f"local core={row['local_core_bp']/1e6:.1f} Mb "
                  f"({100*row['local_core_bp']/span:.1f}%)", flush=True)

    cols = ["contig", "ref_bp", "n_haplotypes_local", "global_H"]
    cols += [f"{lab}_{n}_bp" for lab in ("strict", "local")
             for n in ("core", "softcore", "shared", "private")]
    with open(os.path.join(args.outdir, "chr24_25_completeness.tsv"), "w") as out:
        out.write("\t".join(cols) + "\n")
        for r in rows:
            out.write("\t".join(str(r.get(c, 0)) for c in cols) + "\n")
    print("wrote", os.path.join(args.outdir, "chr24_25_completeness.tsv"))


if __name__ == "__main__":
    main()
