#!/usr/bin/env python3
"""
Script 08: Junction Window Audit, Core-Feature Correlations & Global SV Metrics

Purpose:
  Computes three exact metric sets required by Results Sections 2 and 3:
    1) Gene count (n = 4) and repeat composition (69.30% TE, 82.4 kb LTRs)
       inside the 200-kb fusion junction window (chr24: 34.677-34.877 Mb);
    2) Pearson correlations across 7,146 quality-filtered chr1-23 windows between
       core fraction, gene density (r = +0.1225), and TE content (r = -0.5274);
    3) Exact type breakdown, bimodal length distribution, genomic partitioning,
       and 6.8-fold coding depletion across all 512,460 SVs (>= 50 bp).

Manuscript Mapping:
  Results Sections 2 & 3, Fig. 3c, Fig. S1c, Fig. S2a, and Table S4.

Usage:
  PGCORE_ROOT=/path/to/pgcore_out python3 08_compute_draft_remaining_metrics.py
"""
import os
import gzip, math, csv
from collections import Counter, defaultdict

root = os.environ.get("PGCORE_ROOT", os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..")))

# 1. chr24: 34.777 Mb +/- 100 kb (34,677,000 - 34,877,000) genes & TE%
junc_s, junc_e = 34677000, 34877000
junc_genes = []
cds_intervals = defaultdict(list)
gene_intervals = defaultdict(list)
with open(f"{root}/raw_inputs/Sdav.gene.gff") as f:
    for line in f:
        if not line or line[0] == "#": continue
        p = line.rstrip("\n").split("\t")
        if len(p) < 9: continue
        seqid, _, feat, st, en, _, _, _, attr = p
        if not seqid.endswith("A"): continue
        ch = seqid[:-1]
        st, en = int(st), int(en)
        if feat == "gene":
            gid = [x[3:] for x in attr.split(";") if x.startswith("ID=")][0]
            gene_intervals[ch].append((st, en, gid))
            if ch == "chr24" and not (en < junc_s or st > junc_e):
                junc_genes.append((gid, st, en))
        elif feat == "CDS":
            cds_intervals[ch].append((st, en))

def merge_len(ivs):
    if not ivs: return 0
    ivs = sorted(ivs)
    tot = 0
    cs, ce = ivs[0]
    for s, e in ivs[1:]:
        if s <= ce + 1:
            if e > ce: ce = e
        else:
            tot += ce - cs + 1
            cs, ce = s, e
    tot += ce - cs + 1
    return tot

junc_te_ivs = []
junc_te_by_cls = defaultdict(list)
with open(f"{root}/raw_inputs/TE.merge.bed") as f:
    for line in f:
        p = line.rstrip("\n").split("\t")
        if len(p) < 4: continue
        ch = p[0]
        if ch.endswith("A"): ch = ch[:-1]
        if ch != "chr24": continue
        st, en = int(p[1]), int(p[2])
        if en < junc_s or st > junc_e: continue
        os_, oe_ = max(st, junc_s), min(en, junc_e)
        junc_te_ivs.append((os_, oe_))
        cls = p[3].split("/")[0]
        junc_te_by_cls[cls].append((os_, oe_))

junc_te_bp = merge_len(junc_te_ivs)
junc_te_pct = 100.0 * junc_te_bp / (junc_e - junc_s)

# 2. Core vs Dispensable/Private gene density & TE content from windows_merged.tsv (chr1-chr23 clean)
core_hi_g, core_hi_te = [], []
core_lo_g, core_lo_te = [], []
xs_core, ys_gene, ys_te = [], [], []
with open(f"{root}/annotation/windows_merged.tsv") as f:
    r = csv.DictReader(f, delimiter="\t")
    for row in r:
        ch = row["contig"]
        if ch in ("chr24", "chr25"): continue
        if float(row["refgap_frac"]) > 0.5 or float(row["min_hap_bp"]) < 5000: continue
        cf = float(row["core_frac"])
        gd = float(row["gene_density"])
        tf = float(row["te_frac"])
        xs_core.append(cf); ys_gene.append(gd); ys_te.append(tf)
        if cf >= 0.5:
            core_hi_g.append(gd); core_hi_te.append(tf)
        elif cf <= 0.2:
            core_lo_g.append(gd); core_lo_te.append(tf)

def pearson(x, y):
    n = len(x)
    mx, my = sum(x)/n, sum(y)/n
    num = sum((a-mx)*(b-my) for a,b in zip(x,y))
    den = math.sqrt(sum((a-mx)**2 for a in x) * sum((b-my)**2 for b in y))
    return num / den if den else 0.0

# 3. SV length distribution & TE superfamily & CDS depletion (all 512,460 SVs)
sv_types = Counter()
te_super = Counter()
n_sv_total = 0
n_sv_te = 0
n_sv_cds_exon = 0
n_sv_promoter = 0
n_sv_intron = 0
n_sv_intergenic = 0
n_sv_utr = 0
len_bins_fine = Counter()
sv_genes_all = set()
sv_genes_cds = set()

with gzip.open(f"{root}/sv/sv_events.tsv.gz", "rt") as f:
    r = csv.DictReader(f, delimiter="\t")
    for row in r:
        n_sv_total += 1
        t = row["type"]
        sv_types[t] += 1
        L = int(row["sv_len"])
        if L < 100: len_bins_fine["50-99"] += 1
        elif L < 200: len_bins_fine["100-199"] += 1
        elif L < 300: len_bins_fine["200-299"] += 1
        elif L < 500: len_bins_fine["300-499"] += 1
        elif L < 1000: len_bins_fine["500-999"] += 1
        elif L < 2000: len_bins_fine["1k-2k"] += 1
        elif L < 5000: len_bins_fine["2k-5k"] += 1
        elif L < 10000: len_bins_fine["5k-10k"] += 1
        else: len_bins_fine[">=10k"] += 1

        if row["te_related"] == "1":
            n_sv_te += 1
            te_s = row["te_start"] or row["te_end"]
            if te_s:
                sup = te_s.split("/")[0]
                te_super[sup] += 1
        reg = row["region"]
        if reg in ("exon", "splice"): n_sv_cds_exon += 1
        elif reg in ("5UTR", "3UTR"): n_sv_utr += 1
        elif reg == "promoter": n_sv_promoter += 1
        elif reg == "intron": n_sv_intron += 1
        elif reg == "intergenic": n_sv_intergenic += 1

        gstr = row["genes"].strip()
        if gstr:
            for g in gstr.split(","):
                if g:
                    sv_genes_all.add(g)
                    if reg in ("exon", "splice"):
                        sv_genes_cds.add(g)

# Genome CDS bp across chr1-25A
tot_cds_bp = sum(merge_len(v) for v in cds_intervals.values())
ref_bp = 964300122
cds_genome_frac = tot_cds_bp / ref_bp
sv_cds_frac = n_sv_cds_exon / n_sv_total
cds_depletion_ratio = sv_cds_frac / cds_genome_frac

out_path = f"{root}/p0_endangerment/tables/draft_integration_remaining_metrics.tsv"
with open(out_path, "w") as out:
    out.write("section\tmetric\tvalue\n")
    out.write(f"Result2_junction\tjunction_100kb_window\tchr24:{junc_s}-{junc_e}\n")
    out.write(f"Result2_junction\tjunction_100kb_n_genes\t{len(junc_genes)}\n")
    out.write(f"Result2_junction\tjunction_100kb_genes\t{','.join(g[0] for g in junc_genes)}\n")
    out.write(f"Result2_junction\tjunction_100kb_te_bp\t{junc_te_bp}\n")
    out.write(f"Result2_junction\tjunction_100kb_te_pct\t{junc_te_pct:.2f}\n")
    for k, v in sorted(junc_te_by_cls.items()):
        out.write(f"Result2_junction\tjunction_100kb_te_{k}_bp\t{merge_len(v)}\n")
    out.write(f"Result3_core\tr_core_vs_gene_density\t{pearson(xs_core, ys_gene):.4f}\n")
    out.write(f"Result3_core\tr_core_vs_te_frac\t{pearson(xs_core, ys_te):.4f}\n")
    out.write(f"Result3_core\tcore_ge50_mean_gene_density\t{sum(core_hi_g)/len(core_hi_g):.2f}\n")
    out.write(f"Result3_core\tcore_le20_mean_gene_density\t{sum(core_lo_g)/len(core_lo_g):.2f}\n")
    out.write(f"Result3_core\tcore_ge50_mean_te_pct\t{100*sum(core_hi_te)/len(core_hi_te):.2f}\n")
    out.write(f"Result3_core\tcore_le20_mean_te_pct\t{100*sum(core_lo_te)/len(core_lo_te):.2f}\n")
    out.write(f"Result3_sv\ttotal_sv\t{n_sv_total}\n")
    for k, v in sv_types.most_common():
        out.write(f"Result3_sv\ttype_{k}\t{v} ({100*v/n_sv_total:.2f}%)\n")
    out.write(f"Result3_sv\tte_overlap_n\t{n_sv_te} ({100*n_sv_te/n_sv_total:.2f}%)\n")
    for k, v in te_super.most_common(8):
        out.write(f"Result3_sv\tte_super_{k}\t{v} ({100*v/n_sv_te:.2f}% of TE-SVs; {100*v/n_sv_total:.2f}% of all SVs)\n")
    for k in ["50-99","100-199","200-299","300-499","500-999","1k-2k","2k-5k","5k-10k",">=10k"]:
        out.write(f"Result3_sv\tlen_bin_{k}\t{len_bins_fine[k]} ({100*len_bins_fine[k]/n_sv_total:.2f}%)\n")
    out.write(f"Result3_sv\treg_exon_splice\t{n_sv_cds_exon} ({100*sv_cds_frac:.3f}%)\n")
    out.write(f"Result3_sv\treg_UTR\t{n_sv_utr} ({100*n_sv_utr/n_sv_total:.2f}%)\n")
    out.write(f"Result3_sv\treg_promoter\t{n_sv_promoter} ({100*n_sv_promoter/n_sv_total:.2f}%)\n")
    out.write(f"Result3_sv\treg_intron\t{n_sv_intron} ({100*n_sv_intron/n_sv_total:.2f}%)\n")
    out.write(f"Result3_sv\treg_intergenic\t{n_sv_intergenic} ({100*n_sv_intergenic/n_sv_total:.2f}%)\n")
    out.write(f"Result3_sv\tn_genes_any_sv\t{len(sv_genes_all)}\n")
    out.write(f"Result3_sv\tn_genes_exon_splice_sv\t{len(sv_genes_cds)}\n")
    out.write(f"Result3_sv\tgenome_cds_bp\t{tot_cds_bp} ({100*cds_genome_frac:.3f}%)\n")
    out.write(f"Result3_sv\tcds_sv_depletion_ratio\t{cds_depletion_ratio:.3f}x\n")

print("Wrote", out_path)
with open(out_path) as f:
    print(f.read())
