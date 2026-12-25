#!/usr/bin/env python3
"""
Script 01: Reference Haplotype-A Coding Sequence & Protein Reconstruction

Purpose:
  Extracts phase-aware spliced coding sequences (CDS) and translates protein
  sequences (.pep.fa) for all 27,592 gene models on reference haplotype A
  (chr1A-chr25A) from Sdav.gene.gff and Sd_hapA.fasta.gz, validating start
  codon presence and absence of internal stop codons.

Manuscript Mapping:
  Upstream coding gene audit enabling TE-ORF removal (Results Section 3, Fig. S5c)
  and cross-species coding variant annotation (Results Section 5).

Usage:
  PGCORE_ROOT=/path/to/pgcore_out python3 01_extract_pep_cds.py
"""
import gzip
import re
import os
from collections import defaultdict

ROOT = os.environ.get("PGCORE_ROOT", os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..")))
FASTA = os.path.join(ROOT, "raw_inputs", "Sd_hapA.fasta.gz")
GFF = os.path.join(ROOT, "raw_inputs", "Sdav.gene.gff")
OUT_PEP = os.path.join(ROOT, "p0_endangerment", "Sdav_hapA.pep.fa")
OUT_CDS = os.path.join(ROOT, "p0_endangerment", "Sdav_hapA.cds.fa")

CODON = {
    'TTT':'F','TTC':'F','TTA':'L','TTG':'L','CTT':'L','CTC':'L','CTA':'L','CTG':'L',
    'ATT':'I','ATC':'I','ATA':'I','ATG':'M','GTT':'V','GTC':'V','GTA':'V','GTG':'V',
    'TCT':'S','TCC':'S','TCA':'S','TCG':'S','CCT':'P','CCC':'P','CCA':'P','CCG':'P',
    'ACT':'T','ACC':'T','ACA':'T','ACG':'T','GCT':'A','GCC':'A','GCA':'A','GCG':'A',
    'TAT':'Y','TAC':'Y','TAA':'*','TAG':'*','CAT':'H','CAC':'H','CAA':'Q','CAG':'Q',
    'AAT':'N','AAC':'N','AAA':'K','AAG':'K','GAT':'D','GAC':'D','GAA':'E','GAG':'E',
    'TGT':'C','TGC':'C','TGA':'*','TGG':'W','CGT':'R','CGC':'R','CGA':'R','CGG':'R',
    'AGT':'S','AGC':'S','AGA':'R','AGG':'R','GGT':'G','GGC':'G','GGA':'G','GGG':'G',
}
COMP = str.maketrans("ACGTacgtNn", "TGCAtgcaNn")

def revcomp(s: str) -> str:
    return s.translate(COMP)[::-1]

def translate_cds(seq: str) -> str:
    aa = []
    for i in range(0, len(seq) - 2, 3):
        cod = seq[i:i+3].upper()
        aa.append(CODON.get(cod, 'X'))
    p = "".join(aa)
    if p.endswith("*"):
        p = p[:-1]
    return p

def main():
    print("Loading FASTA...")
    seqs = {}
    cur_name = None
    buf = []
    with gzip.open(FASTA, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                if cur_name is not None:
                    seqs[cur_name] = "".join(buf)
                hdr = line[1:].strip().split()[0]
                # Sd#hap1#chr1 -> chr1
                cur_name = hdr.split("#")[-1]
                buf = []
            else:
                buf.append(line.strip())
        if cur_name is not None:
            seqs[cur_name] = "".join(buf)
    print(f"Loaded {len(seqs)} chromosomes")

    print("Parsing GFF...")
    mrna_info = {}
    cds_by_mrna = defaultdict(list)
    with open(GFF, errors="replace") as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9:
                continue
            chrom_raw = f[0]
            if not (chrom_raw.startswith("chr") and chrom_raw.endswith("A")):
                continue
            chrom = chrom_raw[:-1]
            if chrom not in seqs:
                continue
            ftype = f[2]
            if ftype == "mRNA":
                m = re.search(r"(?:^|;)ID=([^;]+)", f[8])
                p = re.search(r"(?:^|;)Parent=([^;]+)", f[8])
                if m and p:
                    mrna_info[m.group(1)] = (p.group(1), chrom, f[6])
            elif ftype == "CDS":
                p = re.search(r"(?:^|;)Parent=([^;]+)", f[8])
                if p:
                    phase = int(f[7]) if f[7] in ("0", "1", "2") else 0
                    cds_by_mrna[p.group(1)].append((int(f[3]) - 1, int(f[4]), phase))

    n_mrna = 0
    n_internal_stop = 0
    n_valid_start = 0
    with open(OUT_PEP, "w") as fpep, open(OUT_CDS, "w") as fcds:
        for mid in sorted(mrna_info):
            gid, chrom, strand = mrna_info[mid]
            exons = cds_by_mrna.get(mid)
            if not exons:
                continue
            gseq = seqs[chrom]
            if strand == "+":
                exons.sort(key=lambda x: x[0])
                first_phase = exons[0][2]
                pieces = [gseq[s:e] for (s, e, _ph) in exons]
                cds = "".join(pieces)[first_phase:]
            else:
                exons.sort(key=lambda x: -x[0])
                first_phase = exons[0][2]
                pieces = [revcomp(gseq[s:e]) for (s, e, _ph) in exons]
                cds = "".join(pieces)[first_phase:]
            if len(cds) < 3:
                continue
            pep = translate_cds(cds)
            n_mrna += 1
            if "*" in pep:
                n_internal_stop += 1
            if pep.startswith("M"):
                n_valid_start += 1
            fcds.write(f">{mid} gene={gid} loc={chrom}:{strand}\n{cds}\n")
            fpep.write(f">{mid} gene={gid} loc={chrom}:{strand}\n{pep}\n")

    print(f"Extracted {n_mrna} mRNAs: valid_M_start={n_valid_start} ({100*n_valid_start/n_mrna:.2f}%), internal_stop={n_internal_stop} ({100*n_internal_stop/n_mrna:.2f}%)")

if __name__ == "__main__":
    main()
