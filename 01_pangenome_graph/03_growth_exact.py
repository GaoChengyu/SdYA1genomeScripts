#!/usr/bin/env python3
"""
Script 03: Analytical Hypergeometric Pangenome Rarefaction Curve

Purpose:
  Computes the exact expected pangenome growth trajectory (pan, core, softcore,
  shell, and cloud compartments) across all C(16, k) haplotype subsets for k = 1
  to 16 using hypergeometric weights over unique node presence bitmasks, paired
  with Monte-Carlo standard deviations over <= 1,000 random subsets per k.

Manuscript Mapping:
  Results Section 3, Fig. 3a, and Table S1 (Growth_curve_1_16).

Inputs:
  - --scan-dir : pgcore scan directory containing node_len.npy, node_mask.npy,
                 and graph_stats.json

Outputs:
  - --out      : Tab-delimited rarefaction curve (growth.tsv)

Usage:
  python3 03_growth_exact.py --scan-dir $PGCORE_ROOT/scan --out $PGCORE_ROOT/scan/tables/growth.tsv --mc 1000
"""
from __future__ import annotations

import argparse
import json
import math
import os

import numpy as np


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--scan-dir", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--mc", type=int, default=1000)
    ap.add_argument("--seed", type=int, default=1)
    args = ap.parse_args()

    node_len = np.load(os.path.join(args.scan_dir, "node_len.npy"))
    mask = np.load(os.path.join(args.scan_dir, "node_mask.npy"))[:, 0]
    with open(os.path.join(args.scan_dir, "graph_stats.json")) as fh:
        stats = json.load(fh)
    H = int(stats["n_haplotypes"])

    pat, inv = np.unique(mask, return_inverse=True)
    bp = np.bincount(inv, weights=node_len.astype(np.float64),
                     minlength=pat.size)
    keep = bp > 0
    pat, bp = pat[keep], bp[keep]
    m = np.bitwise_count(pat).astype(np.int64)
    print(f"H={H}, distinct presence patterns with bp={pat.size}")

    rng = np.random.default_rng(args.seed)
    rows = []
    for k in range(1, H + 1):
        total = math.comb(H, k)
        pan = np.zeros_like(bp)
        core = np.zeros_like(bp)
        soft = np.zeros_like(bp)
        shell = np.zeros_like(bp)
        cloud = np.zeros_like(bp)
        for i in range(pat.size):
            mm = int(m[i])
            nj = np.array([math.comb(mm, j) * math.comb(H - mm, k - j)
                           for j in range(0, k + 1)], dtype=np.int64)
            if mm > 0:
                pan[i] = bp[i] * (total - math.comb(H - mm, k))
            if k <= mm:
                core[i] = bp[i] * nj[k]
            if k >= 3 and k - 1 <= mm:
                soft[i] = bp[i] * nj[k - 1]
            if k >= 4:
                shell[i] = bp[i] * nj[2:max(2, k - 1)].sum() if k > 3 else 0
            if k >= 2 and mm >= 1 and k - 1 <= H - mm:
                cloud[i] = bp[i] * nj[1]

        # Monte-Carlo SD over random subsets
        n_mc = min(args.mc, total)
        combos = np.array([rng.choice(H, size=k, replace=False)
                           for _ in range(n_mc)], dtype=np.uint64)
        words = np.zeros(n_mc, dtype=np.uint64)
        for b in range(H):
            words |= ((combos == b).any(axis=1)).astype(np.uint64) << np.uint64(b)
        counts = np.bitwise_count(pat[None, :] & words[:, None])
        bp_row = bp[None, :]
        pan_mc = (bp_row * (counts > 0)).sum(axis=1)
        core_mc = (bp_row * (counts == k)).sum(axis=1)
        if k >= 3:
            soft_mc = (bp_row * (counts == k - 1)).sum(axis=1)
        else:
            soft_mc = np.zeros(n_mc)
        if k >= 4:
            shell_mc = (bp_row * ((counts >= 2) & (counts <= k - 2))).sum(axis=1)
        else:
            shell_mc = np.zeros(n_mc)
        if k >= 2:
            cloud_mc = (bp_row * (counts == 1)).sum(axis=1)
        else:
            cloud_mc = np.zeros(n_mc)

        rows.append((k,
                     pan.sum() / total, pan_mc.std(ddof=1) if n_mc > 1 else 0.0,
                     core.sum() / total, core_mc.std(ddof=1) if n_mc > 1 else 0.0,
                     soft.sum() / total, shell.sum() / total, cloud.sum() / total))

    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
    with open(args.out, "w") as out:
        out.write("haplotypes\tpan\tpan_sd\tcore\tcore_sd\tsoftcore\tshell\tcloud\n")
        for r in rows:
            out.write("\t".join(f"{x:.6f}" if isinstance(x, float) else str(x)
                                for x in r) + "\n")
    for r in rows:
        print(f"k={r[0]:2d} pan={r[1]/1e6:9.2f} Mb core={r[3]/1e6:9.2f} Mb "
              f"soft={r[5]/1e6:8.2f} cloud={r[7]/1e6:8.2f}")


if __name__ == "__main__":
    main()
