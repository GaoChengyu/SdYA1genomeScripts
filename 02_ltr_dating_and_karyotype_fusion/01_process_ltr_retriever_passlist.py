#!/usr/bin/env python3
"""
Script 01: Recalibrate Native LTR_retriever Intact LTR Insertion Ages (SdYA1)

Purpose:
  Parses all 9,300 structurally intact LTR retrotransposons (`Category = pass`
  with canonical TG..CA terminal motifs and target site duplications) identified
  by LTR_retriever across all four phased haplotypes of SdYA1 (chr1A-D to chr25A-D).
  Recalibrates raw LTR_retriever Jukes-Cantor insertion times (plant default
  rate 1.3e-8 /site/yr) to the teleost neutral substitution rate (3.5e-9 /site/yr).

Manuscript Mapping:
  Results Section 1, Fig. 1d, Fig. S4d, and Table S5.

Inputs:
  - $PGCORE_ROOT/raw_inputs/HIC.review.genome.chr.only.fa.mod.pass.list

Outputs:
  - $PGCORE_ROOT/p0_endangerment/tables/te_ltr_insertion_ages.tsv

Usage:
  PGCORE_ROOT=/path/to/pgcore_out python3 01_process_ltr_retriever_passlist.py
"""
import math
import os

ROOT = os.environ.get("PGCORE_ROOT", os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..")))
PASS_PATH = os.path.join(ROOT, "raw_inputs", "HIC.review.genome.chr.only.fa.mod.pass.list")
OUT_PATH = os.path.join(ROOT, "p0_endangerment", "tables", "te_ltr_insertion_ages.tsv")

LTR_R_MU = 1.3e-8
TELEOST_MU = 3.5e-9
SCALE = LTR_R_MU / TELEOST_MU

rows_out = []
with open(PASS_PATH, "r", encoding="utf-8") as f:
    header = f.readline()
    for line in f:
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        cols = line.split("\t")
        if len(cols) < 12:
            continue
        loc, cat, motif, tsd, tsd5, tsd3, internal, ident_s, strand, sf, tetype, itime_s = cols[:12]
        if cat != "pass":
            continue
        full_contig, span = loc.split(":")
        a, b = (int(x) for x in span.split(".."))
        s1, e1 = min(a, b), max(a, b)
        start_0 = s1 - 1
        end_0 = e1
        length = end_0 - start_0

        in_a, in_b = (int(x) for x in internal.replace("IN:", "").split(".."))
        in_s, in_e = min(in_a, in_b), max(in_a, in_b)
        ltr_5p = in_s - s1
        ltr_3p = e1 - in_e
        ltr_len = int(round(0.5 * (ltr_5p + ltr_3p)))

        hap = full_contig[-1] if full_contig[-1] in ("A", "B", "C", "D") else "UNK"
        contig = full_contig[:-1] if hap != "UNK" else full_contig

        te_class = f"LTR/{sf}" if sf != "unknown" else "LTR/unknown"
        ident = float(ident_s)
        d = max(0.0, 1.0 - ident)
        k_jc = (-0.75 * math.log(1.0 - 4.0 / 3.0 * d)) if (0.0 < d < 0.75) else 0.0
        t_raw_yr = float(itime_s)
        age_raw_mya = t_raw_yr / 1e6
        age_mya = t_raw_yr * SCALE / 1e6

        motif_clean = motif.replace("motif:", "")
        tsd_clean = tsd.replace("TSD:", "")

        rows_out.append((
            contig, hap, full_contig, start_0, end_0, length,
            te_class, tetype, ltr_len, f"{ident:.4f}", f"{k_jc:.6f}",
            f"{age_raw_mya:.6f}", f"{age_mya:.6f}",
            motif_clean, tsd_clean, strand
        ))

with open(OUT_PATH, "w", encoding="utf-8") as out:
    out.write(
        "contig\thaplotype\tfull_contig\tstart\tend\tlength\tte_class\tte_type\t"
        "ltr_len\tidentity\tk2p\tage_raw_1.3e8_mya\tage_mya\tmotif\ttsd\tstrand\n"
    )
    for r in rows_out:
        out.write("\t".join(str(x) for x in r) + "\n")

print(f"Wrote {len(rows_out)} intact LTR_retriever pass elements to {OUT_PATH}")
