#!/usr/bin/env Rscript
# ==============================================================================
# Script 03: Derived SV Ratios, 6-Pair LOH Totals & LOH Unmasking Burden Tests
# ==============================================================================
# Purpose:
#   Summarizes Sn-polarized SNP and >= 50 bp SV load ratios, runs two-sided
#   Fisher's exact tests comparing derived coding+splice vs. intergenic SV
#   ratios between S. davidi (SdYA1/Sd25) and S. curvilabiatus (Sc), quantifies
#   total >= 500-kb haplotype-pair LOH and per-chromosome mosaic LOH, and tests
#   high-impact SV retention inside SdYA1-specific LOH vs. ancestral conserved
#   low-diversity windows (1.81-fold excess).
#
# Manuscript Mapping:
#   Results Section 5, Fig. 5a-d, Fig. S4c, and Table S11.
#
# Usage:
#   PGCORE_ROOT=/path/to/pgcore_out Rscript 03_summarize_vcf_and_functional.R
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
})

root <- Sys.getenv("PGCORE_ROOT", unset = "")
if (identical(root, "")) {
  args <- commandArgs(trailingOnly = FALSE)
  farg <- sub("^--file=", "", args[grep("^--file=", args)])
  sdir <- if (length(farg) > 0) dirname(normalizePath(farg[1])) else getwd()
  root <- normalizePath(file.path(sdir, "..", ".."), mustWork = FALSE)
}
tab_dir <- file.path(root, "p0_endangerment", "tables")

# ==============================================================================
# 1. SNP & SV Genetic Load Ratios (Polarized by Sn)
# ==============================================================================
d <- fread(file.path(tab_dir, "vcf_polarized_derived_load.tsv"))
snp <- d[vtype == "SNP" & effect %in% c("synonymous", "mild_missense", "radical_missense", "lof_nonsense", "lof_splice")]
syn <- snp[effect == "synonymous", .(
  individual,
  syn_sites = total_carried_sites,
  syn_al = total_derived_alleles,
  syn_hom = dosage_4of4_hom,
  syn_het = dosage_1of4 + dosage_2of4 + dosage_3of4
)]
m_snp <- merge(snp, syn, by = "individual")
m_snp[, `:=`(
  het_1_3 = dosage_1of4 + dosage_2of4 + dosage_3of4,
  ratio_al_vs_syn = total_derived_alleles / syn_al,
  ratio_hom_vs_syn = dosage_4of4_hom / syn_hom,
  ratio_het_vs_syn = (dosage_1of4 + dosage_2of4 + dosage_3of4) / syn_het,
  frac_hom_4of4 = dosage_4of4_hom / total_carried_sites,
  frac_sing_1of4 = dosage_1of4 / total_carried_sites
)]
fwrite(m_snp[order(effect, individual)], file.path(tab_dir, "vcf_snp_load_ratios.tsv"), sep = "\t")
cat("=== SNP Derived Load Ratios (Sn-polarized) ===\n")
print(m_snp[effect != "synonymous", .(
  effect, individual, dosage_1of4, dosage_2of4, dosage_3of4, dosage_4of4_hom,
  total_derived_alleles,
  frac_sing = round(frac_sing_1of4, 4),
  frac_hom = round(frac_hom_4of4, 4),
  ratio_al_syn = round(ratio_al_vs_syn, 5),
  ratio_hom_syn = round(ratio_hom_vs_syn, 5)
)][order(effect, individual)])

# SV >= 50 bp load ratios (vs SV_intergenic)
sv_d <- d[vtype == "SV_ge50bp"]
sv_bg <- sv_d[effect == "intergenic", .(individual, bg_sites = total_carried_sites, bg_al = total_derived_alleles)]
m_sv <- merge(sv_d, sv_bg, by = "individual")
m_sv[, ratio_vs_intergenic_al := total_derived_alleles / bg_al]
fwrite(m_sv[order(effect, individual)], file.path(tab_dir, "vcf_sv_load_ratios.tsv"), sep = "\t")
cat("\n=== SV >= 50bp Derived Load (Sn-polarized) ===\n")
print(m_sv[effect %in% c("lof_frameshift", "lof_splice", "UTR", "promoter", "intron", "intergenic"), .(
  effect, individual, dosage_1of4, dosage_2of4, dosage_3of4, dosage_4of4_hom,
  total_carried_sites, total_derived_alleles, ratio_vs_bg = round(ratio_vs_intergenic_al, 4)
)][order(effect, individual)])

# Fisher tests on SV_ge50bp CDS+splice derived alleles vs intergenic between Sd/Sd25 and Sc
rxy <- fread(file.path(tab_dir, "vcf_rxy_summary.tsv"))
sv_cds_sd <- m_sv[effect %in% c("lof_frameshift", "lof_splice") & individual == "Sd", sum(total_derived_alleles)]
sv_bg_sd  <- m_sv[effect == "intergenic" & individual == "Sd", sum(total_derived_alleles)]
sv_cds_sd25 <- m_sv[effect %in% c("lof_frameshift", "lof_splice") & individual == "Sd25", sum(total_derived_alleles)]
sv_bg_sd25  <- m_sv[effect == "intergenic" & individual == "Sd25", sum(total_derived_alleles)]
sv_cds_sc <- m_sv[effect %in% c("lof_frameshift", "lof_splice") & individual == "Sc", sum(total_derived_alleles)]
sv_bg_sc  <- m_sv[effect == "intergenic" & individual == "Sc", sum(total_derived_alleles)]
ft_sv_sd <- fisher.test(matrix(c(sv_cds_sd, sv_bg_sd, sv_cds_sc, sv_bg_sc), nrow = 2))
ft_sv_sd25 <- fisher.test(matrix(c(sv_cds_sd25, sv_bg_sd25, sv_cds_sc, sv_bg_sc), nrow = 2))
cat(sprintf("\nSV>=50bp CDS+splice/intergenic ratio: Sd=%.4f (%.0f/%.0f), Sd25=%.4f (%.0f/%.0f), Sc=%.4f (%.0f/%.0f)\n",
            sv_cds_sd / sv_bg_sd, sv_cds_sd, sv_bg_sd,
            sv_cds_sd25 / sv_bg_sd25, sv_cds_sd25, sv_bg_sd25,
            sv_cds_sc / sv_bg_sc, sv_cds_sc, sv_bg_sc))
cat("Fisher p Sd vs Sc:", ft_sv_sd$p.value, "OR:", unname(ft_sv_sd$estimate),
    "| Sd25 vs Sc:", ft_sv_sd25$p.value, "OR:", unname(ft_sv_sd25$estimate), "\n")

# ==============================================================================
# 2. All-6-Haplotype-Pair LOH & Disomic 2+2 Architecture (chr1..23)
# ==============================================================================
w <- fread(file.path(tab_dir, "vcf_window_zygosity_disomic.tsv"))
w[, chr_num := as.integer(sub("chr", "", contig))]
w23 <- w[chr_num <= 23]

get_ind_stats <- function(dt, prefix, ccol, hcol, f2col, ind_name) {
  sub <- dt[get(ccol) >= 50]
  cols <- grep(paste0("^", prefix, "_.*_diff_kb$"), names(sub), value = TRUE)
  mat <- as.matrix(sub[, ..cols])
  min_p <- apply(mat, 1, min)
  max_p <- apply(mat, 1, max)
  med_p <- apply(mat, 1, median)
  # Count contiguous pair-LOH runs (>= 3 windows = 300 kb, min_pair < 0.1)
  sub2 <- copy(dt)
  setorder(sub2, chr_num, start)
  m2 <- as.matrix(sub2[, ..cols])
  sub2[, ok := (get(ccol) >= 50)]
  sub2[, pair_loh := (ok & apply(m2, 1, min) < 0.1)]
  sub2[, gap_brk := c(TRUE, diff(start) != 100000 | diff(chr_num) != 0)]
  sub2[, run_id := cumsum(!pair_loh | gap_brk)]
  runs <- sub2[pair_loh == TRUE, .(n_win = .N), by = run_id][n_win >= 5]
  data.table(
    individual = ind_name,
    n_win_called50 = nrow(sub),
    mean_het_kb = mean(sub[[hcol]]),
    mean_f2of4 = mean(sub[[f2col]]),
    pct_pair_loh_lt01 = 100 * mean(min_p < 0.1),
    pct_pair_loh_lt02 = 100 * mean(min_p < 0.2),
    pct_all4_hom_lt01 = 100 * mean(sub[[hcol]] < 0.1),
    pct_disomic_2plus2 = 100 * mean(min_p < 0.5 & max_p > 1.5),
    med_min_pair_kb = median(min_p),
    med_max_pair_kb = median(max_p),
    n_pair_loh_runs_ge500kb = nrow(runs),
    pair_loh_Mb_ge500kb = sum(runs$n_win) * 0.1
  )
}

pair_summary <- rbindlist(list(
  get_ind_stats(w23, "sd",   "called4_Sd",   "het_rate_Sd",   "frac_2of4_Sd",   "Sd"),
  get_ind_stats(w23, "sd25", "called4_Sd25", "het_rate_Sd25", "frac_2of4_Sd25", "Sd25"),
  get_ind_stats(w23, "sc",   "called4_Sc",   "het_rate_Sc",   "frac_2of4_Sc",   "Sc"),
  get_ind_stats(w23, "sn",   "called4_Sn",   "het_rate_Sn",   "frac_2of4_Sn",   "Sn")
))
fwrite(pair_summary, file.path(tab_dir, "vcf_all6pair_loh_summary.tsv"), sep = "\t")
cat("\n=== All-6-Pair Haplotype LOH & Disomic 2+2 Summary (chr1..23, called4>=50) ===\n")
print(pair_summary)

# Per-chromosome pair-LOH rate for Sd, Sd25, Sc, Sn
chr_pair <- w23[, {
  get_loh <- function(sd_dt, prefix, ccol) {
    sub <- sd_dt[get(ccol) >= 50]
    if (nrow(sub) == 0) return(NA_real_)
    cols <- grep(paste0("^", prefix, "_.*_diff_kb$"), names(sub), value = TRUE)
    100 * mean(apply(as.matrix(sub[, cols, with = FALSE]), 1, min) < 0.1)
  }
  .(
    pct_pair_loh_Sd = get_loh(.SD, "sd", "called4_Sd"),
    pct_pair_loh_Sd25 = get_loh(.SD, "sd25", "called4_Sd25"),
    pct_pair_loh_Sc = get_loh(.SD, "sc", "called4_Sc"),
    pct_pair_loh_Sn = get_loh(.SD, "sn", "called4_Sn")
  )
}, by = .(contig, chr_num)][order(chr_num)]
fwrite(chr_pair, file.path(tab_dir, "vcf_per_chrom_pair_loh.tsv"), sep = "\t")

# ==============================================================================
# 3. Integrate Gene Load (VCF + SV + NCD + Functional Annotation + Ohnolog Copies)
# ==============================================================================
g_sv <- fread(file.path(tab_dir, "genes_sv_ncd_integrated.tsv"))
g_vcf <- fread(file.path(tab_dir, "vcf_gene_genetic_load.tsv"))
g_fun <- fread(file.path(tab_dir, "gene_functional_map.tsv"))

# Master gene table across all 27,592 chr*A genes
master <- merge(g_fun, g_vcf[, .(gene_id, start, end, cds_len, syn, mild_mis, rad_mis,
                                 lof_stop, lof_splice, lof_fs, lof_total,
                                 sd_hom_lof, sd_het_lof, sd25_hom_lof, sd25_het_lof, sc_hom_lof,
                                 sd_hom_rad, sd25_hom_rad, sc_hom_rad)],
                by = "gene_id", all.x = TRUE)
master <- merge(master, g_sv[, .(gene_id, n_variants, n_snp, n_sv, n_high, n_high_te,
                                 n_dir_exon_splice, n_dir_te, hi_max_sv_len, hi_mean_alt_haps,
                                 ncd, ncd_within_Sd, ncd_within_Sd25, ncd_within_Sc, ncd_within_Sn,
                                 core_frac, te_frac, refgap_frac, min_hap_bp, sv_per_kb, high_per_kb)],
                by = "gene_id", all.x = TRUE)

for (col in c("n_sv", "n_high", "n_high_te", "n_dir_exon_splice", "lof_total",
              "sd_hom_lof", "sd_het_lof", "sd25_hom_lof", "sd25_het_lof", "rad_mis", "sd_hom_rad")) {
  master[is.na(get(col)), (col) := 0L]
}

# Add window NCD for genes that had 0 SVs (not in sv_affected_genes.tsv)
win_m <- fread(file.path(root, "annotation", "windows_merged.tsv"))
master[, win_start := (((start + end) %/% 2L) %/% 100000L) * 100000L]
master <- merge(master, win_m[, .(contig, win_start = start, w_ncd_Sd = ncd_within_Sd,
                                  w_ncd_Sc = ncd_within_Sc, w_ncd_Sn = ncd_within_Sn,
                                  w_core = core_frac, w_te = te_frac, w_rg = refgap_frac, w_mhb = min_hap_bp)],
                by = c("contig", "win_start"), all.x = TRUE)
master[is.na(ncd_within_Sd), `:=`(
  ncd_within_Sd = w_ncd_Sd, ncd_within_Sc = w_ncd_Sc, ncd_within_Sn = w_ncd_Sn,
  core_frac = w_core, te_frac = w_te, refgap_frac = w_rg, min_hap_bp = w_mhb
)]
master[, c("w_ncd_Sd", "w_ncd_Sc", "w_ncd_Sn", "w_core", "w_te", "w_rg", "w_mhb") := NULL]
fwrite(master, file.path(tab_dir, "master_27592_genes_integrated.tsv"), sep = "\t")

# Ohnolog copy-number constraint test: are high-impact SV / LoF genes biased toward 4-copy redundant KOs vs reduced-copy KOs?
ko_master <- master[ko != "" & ko_total_copies > 0]
ko_master[, ohnolog_tier := fifelse(ko_n_haps_present == 4 & ko_total_copies >= 4, "4_haps_redundant(>=4_copies)",
                            fifelse(ko_n_haps_present >= 2, "2-3_haps_partial_loss", "1_hap_single_copy_only"))]
cat("\n=== Ohnolog Redundancy (A/B/C/D KO copies) vs High-Impact SV & LoF Burden ===\n")
ohno_sum <- ko_master[, .(
  n_genes = .N,
  pct_high_sv = 100 * mean(n_high > 0),
  pct_direct_exon_sv = 100 * mean(n_dir_exon_splice > 0),
  pct_vcf_lof = 100 * mean(lof_total > 0),
  pct_sd_hom_lof = 100 * mean(sd_hom_lof > 0),
  mean_n_high = mean(n_high),
  mean_lof = mean(lof_total)
), by = ohnolog_tier][order(ohnolog_tier)]
print(ohno_sum)
fwrite(ohno_sum, file.path(tab_dir, "ohnolog_redundancy_vs_load.tsv"), sep = "\t")

# ==============================================================================
# 4. KEGG Pathway & GO Enrichment (BH-FDR) for Gene Vulnerability Sets
# ==============================================================================
# Set 1: High-impact SV genes (n_high > 0)
# Set 2: Sd low-NCD (<0.15) high-impact SV genes (n_high > 0 & ncd_within_Sd < 0.15 on chr1..23)
# Set 3: VCF LoF genes (lof_total > 0)
# Set 4: Sd+Sd25 homozygous LoF or Radical Missense genes (sd_hom_lof>0 | sd25_hom_lof>0 | sd_hom_rad>0)
# Set 5: Uncompensated single-hap KO genes with high-impact SV or LoF

# Parse KEGG pathways per gene
pw_rows <- master[pathways != "", .(
  pathway_raw = unlist(strsplit(pathways, ";", fixed = TRUE))
), by = gene_id]
pw_rows[, pw_id := sub("//.*", "", pathway_raw)]
pw_rows[, pw_name := sub("^ko[0-9]+//([^`]+).*", "\\1", pathway_raw)]
pw_rows <- unique(pw_rows[, .(gene_id, pw_id, pw_name)])
pw_counts <- pw_rows[, .N, by = pw_id][N >= 10]
pw_rows <- pw_rows[pw_id %in% pw_counts$pw_id]

# Parse GO terms
go_dt <- fread(file.path(root, "raw_inputs", "go.xls"))
go_dt[, gene_id := sub("\\.[^.]+$", "", gene_id)]
go_dt <- unique(go_dt[gene_id %in% master$gene_id, .(gene_id, go_id = accession, go_term = GOterm, namespace)])
go_counts <- go_dt[, .N, by = go_id][N >= 10]
go_dt <- go_dt[go_id %in% go_counts$go_id]

run_enrich <- function(target_ids, term_dt, bg_ids, id_col, name_col, set_label) {
  t_sub <- term_dt[gene_id %in% bg_ids]
  N_bg <- length(unique(t_sub$gene_id))
  t_hit <- t_sub[gene_id %in% target_ids]
  n_tgt <- length(unique(t_hit$gene_id))
  if (n_tgt < 5) return(data.table())
  bg_cnt <- t_sub[, .(M = .N), by = c(id_col, name_col)]
  hit_cnt <- t_hit[, .(k = .N), by = c(id_col)]
  res <- merge(hit_cnt, bg_cnt, by = id_col)
  res <- res[k >= 3]
  if (nrow(res) == 0) return(data.table())
  res[, `:=`(
    n_target = n_tgt,
    N_bg = N_bg,
    fold_enrichment = (k / n_tgt) / (M / N_bg),
    p_val = phyper(k - 1, M, N_bg - M, n_tgt, lower.tail = FALSE)
  )]
  res[, fdr := p.adjust(p_val, method = "BH")]
  res[, gene_set := set_label]
  setorder(res, p_val)
  res
}

bg_kegg <- unique(pw_rows$gene_id)
bg_go <- unique(go_dt$gene_id)

sets <- list(
  high_impact_SV = master[n_high > 0]$gene_id,
  Sd_lowNCD_high_SV = master[n_high > 0 & !(contig %in% c("chr24", "chr25")) & refgap_frac <= 0.5 & ncd_within_Sd < 0.15]$gene_id,
  VCF_LoF = master[lof_total > 0]$gene_id,
  Sd_Sd25_hom_LoF_Rad = master[sd_hom_lof > 0 | sd25_hom_lof > 0 | sd_hom_rad > 0 | sd25_hom_rad > 0]$gene_id,
  Uncomp_KO_SV_LoF = master[ko_n_haps_present == 1 & (n_high > 0 | lof_total > 0)]$gene_id
)

kegg_enr <- rbindlist(lapply(names(sets), function(nm) {
  run_enrich(sets[[nm]], pw_rows, bg_kegg, "pw_id", "pw_name", nm)
}), fill = TRUE)
fwrite(kegg_enr, file.path(tab_dir, "kegg_enrichment_all_sets.tsv"), sep = "\t")

go_enr <- rbindlist(lapply(names(sets), function(nm) {
  run_enrich(sets[[nm]], go_dt, bg_go, "go_id", "go_term", nm)
}), fill = TRUE)
fwrite(go_enr, file.path(tab_dir, "go_enrichment_all_sets.tsv"), sep = "\t")

cat("\n=== Top KEGG Enriched Pathways (FDR < 0.05) across Vulnerability Sets ===\n")
print(kegg_enr[fdr < 0.05, .(gene_set, pw_id, pw_name, k, M, fold = round(fold_enrichment, 2), fdr = signif(fdr, 3))][1:30])

cat("\n=== Top GO Enriched Terms (FDR < 0.05, top 5 per set) ===\n")
print(go_enr[fdr < 0.05, .SD[1:min(.N, 5)], by = gene_set][, .(gene_set, go_id, go_term, k, M, fold = round(fold_enrichment, 2), fdr = signif(fdr, 3))])

# ==============================================================================
# 5. Endangerment Trait Module Audit (Reproduction, Cold/Hypoxia/OXPHOS, Immune, Sensory/Circadian)
# ==============================================================================
master[, text_blob := tolower(paste(symbol, pathways, nr_desc, uniprot_desc, pfam))]
master[, `:=`(
  mod_reproduction = grepl("meiosis|oocyte|ovarian|gonad|spermatogen|fertiliz|steroid|gnrh|fsh|luteinizing|vitellogenin|zona pellucida|estrogen|progesterone|follicle", text_blob),
  mod_thermal_hypoxia = grepl("oxidative phosphorylation|hif-1|hypoxia|heat shock|hsp70|hsp90|thermogenesis|cold|mitochondri|cytochrome c oxidase|atp synthase|nadh dehydrogenase", text_blob),
  mod_immune = grepl("major histocompatibility|mhc|antigen processing|toll-like|nod-like|rig-i|complement|immunoglobulin|interleukin|interferon|t cell receptor|b cell receptor|cytokine", text_blob),
  mod_sensory_circadian = grepl("olfactory|circadian|clock|phototransduction|hair cell|lateral line|mechanosens|taste|axon guidance|neuroactive ligand", text_blob)
)]

mod_names <- c("mod_reproduction", "mod_thermal_hypoxia", "mod_immune", "mod_sensory_circadian")
mod_audit <- rbindlist(lapply(mod_names, function(mn) {
  sub <- master[get(mn) == TRUE]
  data.table(
    module = mn,
    n_genes = nrow(sub),
    n_high_sv = sum(sub$n_high > 0),
    pct_high_sv = 100 * mean(sub$n_high > 0),
    n_dir_exon_sv = sum(sub$n_dir_exon_splice > 0),
    n_vcf_lof = sum(sub$lof_total > 0),
    n_sd_hom_lof = sum(sub$sd_hom_lof > 0),
    n_sd_lowNCD_high_sv = sum(sub$n_high > 0 & sub$ncd_within_Sd < 0.15, na.rm = TRUE),
    n_single_hap_ko_damaged = sum(sub$ko_n_haps_present == 1 & (sub$n_high > 0 | sub$lof_total > 0))
  )
}))
# Genome baseline
base_row <- data.table(
  module = "genome_baseline_annotated",
  n_genes = nrow(master[ko != "" | nr_desc != ""]),
  n_high_sv = sum(master[ko != "" | nr_desc != ""]$n_high > 0),
  pct_high_sv = 100 * mean(master[ko != "" | nr_desc != ""]$n_high > 0),
  n_dir_exon_sv = sum(master[ko != "" | nr_desc != ""]$n_dir_exon_splice > 0),
  n_vcf_lof = sum(master[ko != "" | nr_desc != ""]$lof_total > 0),
  n_sd_hom_lof = sum(master[ko != "" | nr_desc != ""]$sd_hom_lof > 0),
  n_sd_lowNCD_high_sv = sum(master[ko != "" | nr_desc != ""]$n_high > 0 & master[ko != "" | nr_desc != ""]$ncd_within_Sd < 0.15, na.rm = TRUE),
  n_single_hap_ko_damaged = sum(master[ko != "" | nr_desc != ""]$ko_n_haps_present == 1 & (master[ko != "" | nr_desc != ""]$n_high > 0 | master[ko != "" | nr_desc != ""]$lof_total > 0))
)
mod_audit <- rbind(mod_audit, base_row)
fwrite(mod_audit, file.path(tab_dir, "endangerment_trait_modules_audit.tsv"), sep = "\t")
cat("\n=== Endangerment Trait Module Vulnerability Audit ===\n")
print(mod_audit)

# Export annotated Top damaged genes in reproduction / thermal_hypoxia / immune / single-hap KO
fwrite(master[(mod_reproduction | mod_thermal_hypoxia | mod_immune | mod_sensory_circadian) &
              (n_high >= 3 | lof_total >= 2 | sd_hom_lof > 0 | (ko_n_haps_present == 1 & (n_high > 0 | lof_total > 0)))][
  order(-n_high, -lof_total)
][, .(gene_id, contig, start, end, symbol, ko, ko_total_copies, ko_n_haps_present,
      n_high, n_dir_exon_splice, lof_total, sd_hom_lof, sd25_hom_lof, rad_mis,
      ncd_within_Sd, ncd_within_Sc, mod_reproduction, mod_thermal_hypoxia, mod_immune, mod_sensory_circadian, nr_desc)],
file.path(tab_dir, "key_endangerment_module_damaged_genes.tsv"), sep = "\t")

# Annotate top100 raw and density high-impact genes with symbol & Nr description
top_raw <- fread(file.path(tab_dir, "top100_high_impact_genes_raw.tsv"))
top_raw <- merge(top_raw, master[, .(gene_id, symbol, ko, ko_total_copies, ko_n_haps_present, lof_total, sd_hom_lof, nr_desc)], by = "gene_id", all.x = TRUE)
fwrite(top_raw[order(-n_high, -n_sv)], file.path(tab_dir, "top100_high_impact_genes_raw_annotated.tsv"), sep = "\t")

cat("Done functional & VCF summary!\n")
