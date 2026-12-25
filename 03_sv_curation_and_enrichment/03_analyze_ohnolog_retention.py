#!/usr/bin/env python3
"""
Script 03: Tetraploid Subgenome (A-D) KEGG Orthology Copy-Retention Audit

Purpose:
  Parses functional annotations (all_annotation.xls) and haplotype assignments
  from Sdav.gene.gff across all four phased haplotypes (A, B, C, D) to map each
  reference haplotype-A gene to its tetraploid KEGG Orthology (KO) copy counts
  (identifying redundant 4-haplotype ohnologs vs. partial-loss 2-3 haplotype genes).

Manuscript Mapping:
  Results Sections 2 & 5, Fig. 5d, and Table S12.

Usage:
  PGCORE_ROOT=/path/to/pgcore_out python3 03_analyze_ohnolog_retention.py
"""
import os
import re
from collections import defaultdict

ROOT = os.environ.get("PGCORE_ROOT", os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..")))
GFF = os.path.join(ROOT, "raw_inputs", "Sdav.gene.gff")
ANN = os.path.join(ROOT, "raw_inputs", "all_annotation.xls")
OUT_MAP = os.path.join(ROOT, "p0_endangerment", "tables", "gene_functional_map.tsv")
OUT_KO = os.path.join(ROOT, "p0_endangerment", "tables", "ohnolog_ko_copy_audit.tsv")


def main():
    # 1. Read all gene IDs and haplotype (A/B/C/D) from Sdav.gene.gff
    gene_hap = {}
    gene_chr = {}
    with open(GFF, errors="replace") as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] != "gene":
                continue
            c = f[0]
            if not c.startswith("chr") or c[-1] not in ("A", "B", "C", "D"):
                continue
            m = re.search(r"(?:^|;)ID=([^;]+)", f[8])
            if m:
                gid = m.group(1)
                gene_hap[gid] = c[-1]
                gene_chr[gid] = c[:-1]

    print(f"GFF chr*[A-D] genes: {len(gene_hap)}")

    # 2. Parse all_annotation.xls (keep primary transcript .1 or longest/first per gene)
    ann_by_gene = {}
    ko_haps = defaultdict(lambda: {"A": set(), "B": set(), "C": set(), "D": set()})
    with open(ANN, errors="replace") as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 8:
                continue
            seqid = f[0]
            gid = seqid.rsplit(".", 1)[0]
            hap = gene_hap.get(gid)
            if hap is None:
                continue
            kegg_raw = f[1]
            ko = ""
            sym = ""
            if kegg_raw != "None" and "//" in kegg_raw:
                ko, sym = kegg_raw.split("//", 1)
                ko = ko.split(";")[0].strip()
                sym = sym.split(";")[0].strip()
            pathway = "" if f[2] == "None" else f[2]
            nr = "" if f[3] == "None" else f[3]
            uni = "" if f[4] == "None" else f[4].split(";")[0]
            pfam = "" if f[7] == "None" else f[7]

            if ko:
                ko_haps[ko][hap].add(gid)

            if gid not in ann_by_gene or seqid.endswith(".1"):
                ann_by_gene[gid] = (ko, sym, pathway, nr, uni, pfam)

    # 3. Write functional map for all chr*A genes (27,592)
    with open(OUT_MAP, "w") as out:
        out.write("gene_id\tcontig\tko\tsymbol\tpathways\tnr_desc\tuniprot_desc\tpfam\t"
                  "ko_n_A\tko_n_B\tko_n_C\tko_n_D\tko_total_copies\tko_n_haps_present\n")
        for gid in sorted(gene_hap):
            if gene_hap[gid] != "A":
                continue
            ko, sym, pw, nr, uni, pfam = ann_by_gene.get(gid, ("", "", "", "", "", ""))
            if ko and ko in ko_haps:
                d = ko_haps[ko]
                na, nb, nc, nd = len(d["A"]), len(d["B"]), len(d["C"]), len(d["D"])
                nh = int(na > 0) + int(nb > 0) + int(nc > 0) + int(nd > 0)
            else:
                na = nb = nc = nd = nh = 0
            # sanitize tabs/newlines
            pw = pw.replace("\t", " ")
            nr = nr.replace("\t", " ")
            uni = uni.replace("\t", " ")
            pfam = pfam.replace("\t", " ")
            out.write(f"{gid}\t{gene_chr[gid]}\t{ko}\t{sym}\t{pw}\t{nr}\t{uni}\t{pfam}\t"
                      f"{na}\t{nb}\t{nc}\t{nd}\t{na+nb+nc+nd}\t{nh}\n")

    # 4. Write KO copy audit across A/B/C/D
    with open(OUT_KO, "w") as out:
        out.write("ko\tn_A\tn_B\tn_C\tn_D\ttotal_copies\tn_haps_present\n")
        for ko, d in sorted(ko_haps.items()):
            na, nb, nc, nd = len(d["A"]), len(d["B"]), len(d["C"]), len(d["D"])
            nh = int(na > 0) + int(nb > 0) + int(nc > 0) + int(nd > 0)
            out.write(f"{ko}\t{na}\t{nb}\t{nc}\t{nd}\t{na+nb+nc+nd}\t{nh}\n")

    print(f"Wrote {OUT_MAP} and {OUT_KO} (unique KOs={len(ko_haps)})")


if __name__ == "__main__":
    main()
