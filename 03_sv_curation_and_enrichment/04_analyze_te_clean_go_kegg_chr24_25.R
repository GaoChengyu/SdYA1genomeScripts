#!/usr/bin/env Rscript
# ==============================================================================
# Script 04: TE-ORF Removal, Clean Host Enrichment, Trait Modules & LTR Coupling
# ==============================================================================
# Purpose:
#   1) Summarizes all 9,300 native LTR_retriever intact elements across SdYA1
#      and tests haplotype-A LTR insertion-age enrichment at biallelic SVs,
#      polymorphic LTR deletions, and LOH vs. normal windows (Fig. 1d, Fig. S4d);
#   2) Filters 1,330 transposon-derived open reading frames (TE-ORFs) from the
#      27,592 gene models, yielding 26,262 curated clean host genes (Fig. S5c);
#   3) Evaluates hypergeometric GO and KEGG pathway enrichment (BH-FDR < 0.05)
#      for high-impact SV, LoF, and LOH-exposed host genes (Fig. 3f, Fig. S5d, Table S7);
#   4) Audits ohnolog copy-loss vulnerability, four endangerment trait modules
#      (Immunity, Reproduction, Sensory/Circadian, Cold/Hypoxia; Fig. 5d-f, Table S12),
#      and the 104 hemizygous clean host genes across the chr24 deletion band (Table S2).
#
# Usage:
#   PGCORE_ROOT=/path/to/pgcore_out Rscript 04_analyze_te_clean_go_kegg_chr24_25.R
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
# 1. LTR Insertion Age Distribution (LTR_retriever pass.list) & SV/LOH Coupling
# ==============================================================================
ltr <- fread(file.path(tab_dir, "te_ltr_insertion_ages.tsv"))
cat("=== Intact LTR_retriever Elements Summary (N =", nrow(ltr), ") ===\n")
ltr_sum <- ltr[, .(
  scope = "All_4_haps",
  n = .N,
  median_mya = median(age_mya),
  mean_mya = mean(age_mya),
  q25_mya = quantile(age_mya, 0.25),
  q75_mya = quantile(age_mya, 0.75),
  pct_recent_lt1Mya = 100 * mean(age_mya < 1.0),
  pct_recent_lt2Mya = 100 * mean(age_mya < 2.0),
  pct_young_lt5Mya = 100 * mean(age_mya < 5.0),
  pct_exact_0Mya = 100 * mean(age_mya == 0)
), by = te_class][order(-n)]
ltr_all <- ltr[, .(
  te_class = "ALL_INTACT_LTR",
  scope = "All_4_haps",
  n = .N,
  median_mya = median(age_mya),
  mean_mya = mean(age_mya),
  q25_mya = quantile(age_mya, 0.25),
  q75_mya = quantile(age_mya, 0.75),
  pct_recent_lt1Mya = 100 * mean(age_mya < 1.0),
  pct_recent_lt2Mya = 100 * mean(age_mya < 2.0),
  pct_young_lt5Mya = 100 * mean(age_mya < 5.0),
  pct_exact_0Mya = 100 * mean(age_mya == 0)
)]
ltr_hapA_row <- ltr[haplotype == "A", .(
  te_class = "HapA_INTACT_LTR",
  scope = "HapA_only",
  n = .N,
  median_mya = median(age_mya),
  mean_mya = mean(age_mya),
  q25_mya = quantile(age_mya, 0.25),
  q75_mya = quantile(age_mya, 0.75),
  pct_recent_lt1Mya = 100 * mean(age_mya < 1.0),
  pct_recent_lt2Mya = 100 * mean(age_mya < 2.0),
  pct_young_lt5Mya = 100 * mean(age_mya < 5.0),
  pct_exact_0Mya = 100 * mean(age_mya == 0)
)]
ltr_sum_full <- rbind(ltr_all, ltr_sum, ltr_hapA_row)
print(ltr_sum_full)
fwrite(ltr_sum_full, file.path(tab_dir, "te_ltr_age_summary.tsv"), sep = "\t")
wt_gypsy_unk <- wilcox.test(age_mya ~ te_class, data = ltr[te_class %in% c("LTR/Gypsy", "LTR/unknown")])
cat("Wilcoxon LTR/Gypsy vs LTR/unknown age p =", wt_gypsy_unk$p.value, "\n")

# Restrict coordinate joins to haplotype A (reference backbone of windows_merged & sv_events)
ltrA <- copy(ltr[haplotype == "A"])
win_m <- fread(file.path(root, "annotation", "windows_merged.tsv"))
ltrA[, win_start := (((start + end) %/% 2L) %/% 100000L) * 100000L]
ltr_win <- merge(ltrA, win_m[, .(contig, win_start = start, ncd_within_Sd, ncd_within_Sd25, ncd_within_Sc, ncd_within_Sn, refgap_frac, min_hap_bp)],
                 by = c("contig", "win_start"), all.x = TRUE)
ltr_clean <- ltr_win[!(contig %in% c("chr24", "chr25")) & !is.na(ncd_within_Sd) & refgap_frac <= 0.5 & min_hap_bp >= 5000]
ltr_clean[, sd_region := fifelse(ncd_within_Sd < 0.15, "Sd_LOH_lowNCD(<0.15)", "Sd_Normal(>=0.15)")]
cat("\n=== HapA Intact LTR Age inside Sd Low-NCD vs Normal Windows (chr1..23 clean) ===\n")
ltr_loh_sum <- ltr_clean[, .(
  n = .N,
  median_mya = median(age_mya),
  mean_mya = mean(age_mya),
  pct_lt1Mya = 100 * mean(age_mya < 1.0),
  pct_exact0 = 100 * mean(age_mya == 0)
), by = sd_region]
print(ltr_loh_sum)
wt_ltr <- wilcox.test(age_mya ~ sd_region, data = ltr_clean)
cat("Wilcoxon LTR age Sd_LOH vs Normal p =", wt_ltr$p.value, "\n")

# Overlap HapA intact LTR elements with SV intervals in sv_events.tsv.gz
sv <- fread(cmd = paste("gzip -dc", shQuote(file.path(root, "sv", "sv_events.tsv.gz"))),
            select = c("contig", "pos", "end", "type", "lv", "multiallelic", "sv_len", "te_related", "te_start", "te_end"))
sv[, start := pos]
sv[end < start, end := start]
setkey(sv, contig, start, end)
ltrA[, `:=`(ltr_id = .I)]
setkey(ltrA, contig, start, end)
ov_sv <- foverlaps(ltrA, sv, by.x = c("contig", "start", "end"), by.y = c("contig", "start", "end"), type = "any", nomatch = NULL)
ltr_has_bi_sv <- unique(ov_sv[lv == 0 & multiallelic == 0]$ltr_id)
ltr_has_bi_del <- unique(ov_sv[lv == 0 & multiallelic == 0 & type == "DEL"]$ltr_id)
ltrA[, has_lv0_bi_sv := ltr_id %in% ltr_has_bi_sv]
ltrA[, has_lv0_bi_del := ltr_id %in% ltr_has_bi_del]
cat("\n=== HapA Intact LTR Age by Biallelic LV=0 SV Overlap Status ===\n")
ltr_sv_sum <- ltrA[, .(
  n = .N,
  median_mya = median(age_mya),
  mean_mya = mean(age_mya),
  pct_lt1Mya = 100 * mean(age_mya < 1.0),
  pct_exact0 = 100 * mean(age_mya == 0)
), by = has_lv0_bi_sv]
print(ltr_sv_sum)
wt_sv <- wilcox.test(age_mya ~ has_lv0_bi_sv, data = ltrA)
cat("Wilcoxon LTR age (has_lv0_bi_sv TRUE vs FALSE) p =", wt_sv$p.value, "\n")
wt_del <- wilcox.test(age_mya ~ has_lv0_bi_del, data = ltrA)
cat("Wilcoxon LTR age (has_lv0_bi_del TRUE vs FALSE) p =", wt_del$p.value, "\n")

# ==============================================================================
# 2. Clean Non-TE Host Gene Identification & KEGG/GO Re-Enrichment
# ==============================================================================
master <- fread(file.path(tab_dir, "master_27592_genes_integrated.tsv"))
go_raw <- fread(file.path(root, "raw_inputs", "go.xls"))
go_raw[, gene_id := sub("\\.[^.]+$", "", gene_id)]
te_go_ids <- unique(go_raw[accession %in% c("GO:0015074", "GO:0006313", "GO:0003964", "GO:0004803")]$gene_id)

master[, text_blob := tolower(paste(symbol, pathways, nr_desc, uniprot_desc, pfam))]
master[, is_te_orf := grepl("transposon|gag-pol|transposase|integrase|reverse transcriptase|retrovirus|polyprotein.*pol|rnase h|pol polyprotein|endonuclease-reverse transcriptase", text_blob) |
           (gene_id %in% te_go_ids)]

cat("\n=== TE-ORF Gene Models Audit (N = 27,592 chr*A genes) ===\n")
cat(sprintf("TE-ORF models: %d (%.2f%%); Clean host models: %d (%.2f%%)\n",
            sum(master$is_te_orf), 100 * mean(master$is_te_orf),
            sum(!master$is_te_orf), 100 * mean(!master$is_te_orf)))
cat(sprintf("Among TE-ORF models: n_high>0 = %d (%.1f%%), lof_total>0 = %d (%.1f%%)\n",
            sum(master$is_te_orf & master$n_high > 0), 100 * mean(master$n_high[master$is_te_orf] > 0),
            sum(master$is_te_orf & master$lof_total > 0), 100 * mean(master$lof_total[master$is_te_orf] > 0)))

host <- master[is_te_orf == FALSE]
fwrite(master[, .(gene_id, is_te_orf)], file.path(tab_dir, "gene_te_orf_flags.tsv"), sep = "\t")

# Ohnolog redundancy re-check on CLEAN host genes
ko_host <- host[ko != "" & ko_total_copies > 0]
ko_host[, ohnolog_tier := fifelse(ko_n_haps_present == 4 & ko_total_copies >= 4, "4_haps_redundant(>=4_copies)",
                          fifelse(ko_n_haps_present >= 2, "2-3_haps_partial_loss", "1_hap_single_copy_only"))]
cat("\n=== Clean Host Ohnolog Redundancy vs High-Impact SV & LoF Burden ===\n")
ohno_host_sum <- ko_host[, .(
  n_genes = .N,
  pct_high_sv = 100 * mean(n_high > 0),
  pct_direct_exon_sv = 100 * mean(n_dir_exon_splice > 0),
  pct_vcf_lof = 100 * mean(lof_total > 0),
  pct_sd_hom_lof = 100 * mean(sd_hom_lof > 0),
  mean_n_high = mean(n_high),
  mean_lof = mean(lof_total)
), by = ohnolog_tier][order(ohnolog_tier)]
print(ohno_host_sum)
fwrite(ohno_host_sum, file.path(tab_dir, "ohnolog_redundancy_vs_load_clean_host.tsv"), sep = "\t")

# Clean KEGG & GO Enrichment on non-TE host genes
pw_rows <- host[pathways != "", .(
  pathway_raw = unlist(strsplit(pathways, ";", fixed = TRUE))
), by = gene_id]
pw_rows[, pw_id := sub("//.*", "", pathway_raw)]
pw_rows[, pw_name := sub("^ko[0-9]+//([^`]+).*", "\\1", pathway_raw)]
pw_rows <- unique(pw_rows[, .(gene_id, pw_id, pw_name)])
pw_counts <- pw_rows[, .N, by = pw_id][N >= 10]
pw_rows <- pw_rows[pw_id %in% pw_counts$pw_id]

go_dt <- unique(go_raw[gene_id %in% host$gene_id, .(gene_id, go_id = accession, go_term = GOterm, namespace)])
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

sets_host <- list(
  high_impact_SV = host[n_high > 0]$gene_id,
  Sd_lowNCD_high_SV = host[n_high > 0 & !(contig %in% c("chr24", "chr25")) & refgap_frac <= 0.5 & ncd_within_Sd < 0.15]$gene_id,
  VCF_LoF = host[lof_total > 0]$gene_id,
  Sd_Sd25_hom_LoF_Rad = host[sd_hom_lof > 0 | sd25_hom_lof > 0 | sd_hom_rad > 0 | sd25_hom_rad > 0]$gene_id,
  Uncomp_KO_SV_LoF = host[ko_n_haps_present == 1 & (n_high > 0 | lof_total > 0)]$gene_id
)

kegg_clean <- rbindlist(lapply(names(sets_host), function(nm) {
  run_enrich(sets_host[[nm]], pw_rows, unique(pw_rows$gene_id), "pw_id", "pw_name", nm)
}), fill = TRUE)
fwrite(kegg_clean, file.path(tab_dir, "kegg_enrichment_clean_host.tsv"), sep = "\t")

go_clean <- rbindlist(lapply(names(sets_host), function(nm) {
  run_enrich(sets_host[[nm]], go_dt, unique(go_dt$gene_id), "go_id", "go_term", nm)
}), fill = TRUE)
fwrite(go_clean, file.path(tab_dir, "go_enrichment_clean_host.tsv"), sep = "\t")

cat("\n=== Clean Host KEGG Enriched Pathways (FDR < 0.05) ===\n")
print(kegg_clean[fdr < 0.05, .(gene_set, pw_id, pw_name, k, M, fold = round(fold_enrichment, 2), fdr = signif(fdr, 3))][1:min(.N, 35)])

cat("\n=== Clean Host GO Enriched Terms (FDR < 0.05, top 5 per set) ===\n")
print(go_clean[fdr < 0.05, .SD[1:min(.N, 5)], by = gene_set][, .(gene_set, go_id, go_term, k, M, fold = round(fold_enrichment, 2), fdr = signif(fdr, 3))])

# ==============================================================================
# 3. Inspect Key Damaged Host Genes by Endangerment Module & chr24/chr25
# ==============================================================================
host[, `:=`(
  mod_reproduction = grepl("meiosis|oocyte|ovarian|gonad|spermatogen|fertiliz|steroid|gnrh|fsh|luteinizing|vitellogenin|zona pellucida|estrogen|progesterone|follicle", text_blob),
  mod_thermal_hypoxia = grepl("oxidative phosphorylation|hif-1|hypoxia|heat shock|hsp70|hsp90|thermogenesis|cold|mitochondri|cytochrome c oxidase|atp synthase|nadh dehydrogenase", text_blob),
  mod_immune = grepl("major histocompatibility|mhc|antigen processing|toll-like|nod-like|rig-i|complement|immunoglobulin|interleukin|interferon|t cell receptor|b cell receptor|cytokine", text_blob),
  mod_sensory_circadian = grepl("olfactory|circadian|clock|phototransduction|hair cell|lateral line|mechanosens|taste|axon guidance|neuroactive ligand", text_blob)
)]

mod_names <- c("mod_reproduction", "mod_thermal_hypoxia", "mod_immune", "mod_sensory_circadian")
mod_clean <- rbindlist(lapply(mod_names, function(mn) {
  sub <- host[get(mn) == TRUE]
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
cat("\n=== Clean Host Trait Modules Audit ===\n")
print(mod_clean)
fwrite(mod_clean, file.path(tab_dir, "endangerment_trait_modules_clean_host.tsv"), sep = "\t")

# Extract top damaged non-TE genes per module (prioritizing Sd hom LoF, Sd low-NCD, single-hap KO, high SV + LoF)
top_mod <- rbindlist(lapply(mod_names, function(mn) {
  sub <- host[get(mn) == TRUE & (n_high > 0 | lof_total > 0)]
  sub[, score := 20 * sd_hom_lof + 15 * sd25_hom_lof + 10 * as.integer(ko_n_haps_present == 1) +
        5 * as.integer(!is.na(ncd_within_Sd) & ncd_within_Sd < 0.15) + 2 * lof_total + n_high]
  setorder(sub, -score, -n_high, -lof_total)
  sub[1:min(.N, 20), .(module = mn, gene_id, contig, start, end, symbol, ko, ko_n_haps_present,
                        ncd_within_Sd = round(ncd_within_Sd, 3), n_high, n_dir_exon_splice,
                        lof_total, sd_hom_lof, sd25_hom_lof, sd_hom_rad,
                        nr_desc = substr(nr_desc, 1, 90))]
}))
fwrite(top_mod, file.path(tab_dir, "key_endangerment_module_clean_host_genes.tsv"), sep = "\t")

# chr24 & chr25 audit (since Sd_hapC/D chr24+chr25 fusion contigs dropped in minigraph!)
chr24_25_sum <- host[contig %in% c("chr24", "chr25"), .(
  n_host_genes = .N,
  n_ko = sum(ko != ""),
  n_single_hap_ko = sum(ko_n_haps_present == 1),
  n_repro = sum(mod_reproduction),
  n_thermal = sum(mod_thermal_hypoxia),
  n_immune = sum(mod_immune),
  n_sensory = sum(mod_sensory_circadian),
  chr_len_max_end_Mb = max(end) / 1e6
), by = contig]
cat("\n=== chr24 & chr25 Clean Host Gene Content & Uncompensated Genes ===\n")
print(chr24_25_sum)
fwrite(chr24_25_sum, file.path(tab_dir, "chr24_chr25_gene_audit.tsv"), sep = "\t")

# Also check genes on chr24 > 32 Mb (fusion breakpoint region from minigraph.split.log: ~33.8-35.4 Mb)
chr24_fuse <- host[contig == "chr24" & end >= 32000000, .(gene_id, start, end, symbol, ko, ko_n_haps_present, nr_desc = substr(nr_desc, 1, 80))]
cat("chr24 distal (>=32 Mb) fusion-junction genes:", nrow(chr24_fuse), "\n")
fwrite(chr24_fuse, file.path(tab_dir, "chr24_distal_fusion_region_genes.tsv"), sep = "\t")
