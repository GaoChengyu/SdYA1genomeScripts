#!/usr/bin/env Rscript
# ==============================================================================
# Script 01: Within-Individual Non-Core Diversity (NCD) & LOH Window Extraction
# ==============================================================================
# Purpose:
#   Computes paired-Wilcoxon diversity comparisons and spatial correlations
#   across 7,146 quality-filtered chr1-chr23 100-kb windows (refgap <= 0.5,
#   min_hap_bp >= 5,000), delineates contiguous >= 500-kb low-diversity runs,
#   and separates S. davidi-specific LOH windows (ncd_within_Sd < 0.15 while Sc
#   and Sn >= 0.25) from ancestral conserved low-diversity regions.
#
# Manuscript Mapping:
#   Results Section 5, Fig. 5d, and Fig. S4b.
#
# Usage:
#   PGCORE_ROOT=/path/to/pgcore_out Rscript 01_analyze_ncd_loh.R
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
out_tab <- file.path(root, "p0_endangerment", "tables")
dir.create(out_tab, recursive = TRUE, showWarnings = FALSE)

w <- fread(file.path(root, "annotation", "windows_merged.tsv"))
w[, chr_num := as.integer(sub("chr", "", contig))]
setorder(w, chr_num, start)

# Clean filter: refgap_frac <= 0.5 and all haplotypes present with min_hap_bp >= 5000
w_clean <- w[refgap_frac <= 0.5 & min_hap_bp >= 5000]
w_c1_23 <- w_clean[!(contig %in% c("chr24", "chr25"))]

cat("All windows:", nrow(w), "\n")
cat("Clean windows (refgap<=0.5 & min_hap_bp>=5000):", nrow(w_clean), "\n")
cat("chr1..23 clean windows:", nrow(w_c1_23), "\n")

# 1. Per-chromosome within-individual NCD comparison (both clean and refgap<=0.5 na.rm)
pc <- w[refgap_frac <= 0.5, .(
  n_win_rg = .N,
  n_win_mhb5k = sum(min_hap_bp >= 5000),
  Sd_all = mean(ncd_within_Sd, na.rm = TRUE),
  Sd25_all = mean(ncd_within_Sd25, na.rm = TRUE),
  Sc_all = mean(ncd_within_Sc, na.rm = TRUE),
  Sn_all = mean(ncd_within_Sn, na.rm = TRUE),
  Sd_mhb5k = mean(ncd_within_Sd[min_hap_bp >= 5000], na.rm = TRUE),
  Sd25_mhb5k = mean(ncd_within_Sd25[min_hap_bp >= 5000], na.rm = TRUE),
  Sc_mhb5k = mean(ncd_within_Sc[min_hap_bp >= 5000], na.rm = TRUE),
  Sn_mhb5k = mean(ncd_within_Sn[min_hap_bp >= 5000], na.rm = TRUE),
  Sd_med_mhb5k = median(ncd_within_Sd[min_hap_bp >= 5000], na.rm = TRUE),
  Sd25_med_mhb5k = median(ncd_within_Sd25[min_hap_bp >= 5000], na.rm = TRUE),
  Sc_med_mhb5k = median(ncd_within_Sc[min_hap_bp >= 5000], na.rm = TRUE),
  Sn_med_mhb5k = median(ncd_within_Sn[min_hap_bp >= 5000], na.rm = TRUE),
  frac_Sd_lt_015 = mean(ncd_within_Sd[min_hap_bp >= 5000] < 0.15, na.rm = TRUE),
  frac_Sd25_lt_015 = mean(ncd_within_Sd25[min_hap_bp >= 5000] < 0.15, na.rm = TRUE),
  frac_Sc_lt_015 = mean(ncd_within_Sc[min_hap_bp >= 5000] < 0.15, na.rm = TRUE),
  frac_Sn_lt_015 = mean(ncd_within_Sn[min_hap_bp >= 5000] < 0.15, na.rm = TRUE),
  te_frac_mean = mean(te_frac[min_hap_bp >= 5000], na.rm = TRUE),
  gene_dens_mean = mean(gene_density[min_hap_bp >= 5000], na.rm = TRUE)
), by = .(contig, chr_num)]
pc[, `:=`(
  delta_Sc_Sd = Sc_mhb5k - Sd_mhb5k,
  delta_Sn_Sd = Sn_mhb5k - Sd_mhb5k,
  delta_Sc_Sd25 = Sc_mhb5k - Sd25_mhb5k,
  delta_Sn_Sd25 = Sn_mhb5k - Sd25_mhb5k,
  delta_Sd25_Sd = Sd25_mhb5k - Sd_mhb5k
)]
setorder(pc, chr_num)
fwrite(pc, file.path(out_tab, "per_chrom_ncd_within_clean.tsv"), sep = "\t")

# Paired Wilcoxon tests across windows on chr1..23
wt_Sd_Sc <- wilcox.test(w_c1_23$ncd_within_Sd, w_c1_23$ncd_within_Sc, paired = TRUE)
wt_Sd_Sn <- wilcox.test(w_c1_23$ncd_within_Sd, w_c1_23$ncd_within_Sn, paired = TRUE)
wt_Sd25_Sc <- wilcox.test(w_c1_23$ncd_within_Sd25, w_c1_23$ncd_within_Sc, paired = TRUE)
wt_Sd25_Sn <- wilcox.test(w_c1_23$ncd_within_Sd25, w_c1_23$ncd_within_Sn, paired = TRUE)
wt_Sd_Sd25 <- wilcox.test(w_c1_23$ncd_within_Sd, w_c1_23$ncd_within_Sd25, paired = TRUE)

cat("\n=== chr1..23 clean (n =", nrow(w_c1_23), ") mean/median ===\n")
for (col in c("ncd_within_Sd", "ncd_within_Sd25", "ncd_within_Sc", "ncd_within_Sn", "ncd_between")) {
  v <- w_c1_23[[col]]
  cat(sprintf("%-16s mean=%.5f  median=%.5f  q10=%.5f  q90=%.5f  frac<0.15=%.4f  frac<0.10=%.4f\n",
              col, mean(v), median(v), quantile(v, 0.1), quantile(v, 0.9),
              mean(v < 0.15), mean(v < 0.10)))
}
cat("Wilcoxon p-values: Sd vs Sc =", wt_Sd_Sc$p.value,
    "Sd vs Sn =", wt_Sd_Sn$p.value,
    "Sd25 vs Sc =", wt_Sd25_Sc$p.value,
    "Sd25 vs Sn =", wt_Sd25_Sn$p.value,
    "Sd vs Sd25 =", wt_Sd_Sd25$p.value, "\n")

# Spatial correlation across windows on chr1..23
cor_dt <- data.table(
  pair = c("Sd_vs_Sd25", "Sd_vs_Sc", "Sd_vs_Sn", "Sd25_vs_Sc", "Sd25_vs_Sn", "Sc_vs_Sn"),
  spearman = c(
    cor(w_c1_23$ncd_within_Sd, w_c1_23$ncd_within_Sd25, method = "spearman"),
    cor(w_c1_23$ncd_within_Sd, w_c1_23$ncd_within_Sc, method = "spearman"),
    cor(w_c1_23$ncd_within_Sd, w_c1_23$ncd_within_Sn, method = "spearman"),
    cor(w_c1_23$ncd_within_Sd25, w_c1_23$ncd_within_Sc, method = "spearman"),
    cor(w_c1_23$ncd_within_Sd25, w_c1_23$ncd_within_Sn, method = "spearman"),
    cor(w_c1_23$ncd_within_Sc, w_c1_23$ncd_within_Sn, method = "spearman")
  ),
  pearson = c(
    cor(w_c1_23$ncd_within_Sd, w_c1_23$ncd_within_Sd25),
    cor(w_c1_23$ncd_within_Sd, w_c1_23$ncd_within_Sc),
    cor(w_c1_23$ncd_within_Sd, w_c1_23$ncd_within_Sn),
    cor(w_c1_23$ncd_within_Sd25, w_c1_23$ncd_within_Sc),
    cor(w_c1_23$ncd_within_Sd25, w_c1_23$ncd_within_Sn),
    cor(w_c1_23$ncd_within_Sc, w_c1_23$ncd_within_Sn)
  )
)
fwrite(cor_dt, file.path(out_tab, "window_ncd_within_correlations.tsv"), sep = "\t")
print(cor_dt)

# 2. Identify contiguous low-diversity / candidate LOH/ROH runs (>= 500 kb)
# Define a window as low-diversity in an individual if ncd_within < 0.15
find_runs <- function(dt, col, thresh = 0.15, min_win = 5) {
  d <- copy(dt)
  setorder(d, chr_num, start)
  d[, low := (get(col) < thresh & refgap_frac <= 0.5 & min_hap_bp >= 5000)]
  d[is.na(low), low := FALSE]
  # break runs on non-adjacent windows or chromosome boundaries
  d[, gap_break := c(TRUE, diff(start) != 100000 | diff(chr_num) != 0)]
  d[, run_id := cumsum(!low | gap_break)]
  runs <- d[low == TRUE, .(
    individual = sub("ncd_within_", "", col),
    contig = contig[1],
    chr_num = chr_num[1],
    start = min(start),
    end = max(end),
    n_windows = .N,
    length_bp = sum(win_len),
    mean_ncd = mean(get(col)),
    mean_Sc_ncd = mean(ncd_within_Sc, na.rm = TRUE),
    mean_Sn_ncd = mean(ncd_within_Sn, na.rm = TRUE),
    mean_gene_dens = mean(gene_density),
    mean_te_frac = mean(te_frac),
    total_genes = sum(gene_n)
  ), by = run_id][n_windows >= min_win]
  runs[, run_id := NULL]
  setorder(runs, -length_bp, chr_num, start)
  runs
}

w1_23_all <- w[!(contig %in% c("chr24", "chr25"))]
runs_all <- rbindlist(list(
  find_runs(w1_23_all, "ncd_within_Sd", 0.15, 5),
  find_runs(w1_23_all, "ncd_within_Sd25", 0.15, 5),
  find_runs(w1_23_all, "ncd_within_Sc", 0.15, 5),
  find_runs(w1_23_all, "ncd_within_Sn", 0.15, 5)
))
fwrite(runs_all, file.path(out_tab, "candidate_loh_roh_runs_500kb.tsv"), sep = "\t")

cat("\n=== Candidate low-diversity runs (>=500 kb, ncd_within < 0.15) on chr1..23 ===\n")
print(runs_all[, .(
  n_runs = .N,
  total_Mb = sum(length_bp) / 1e6,
  max_Mb = max(length_bp) / 1e6,
  total_genes = sum(total_genes),
  mean_ncd = mean(mean_ncd),
  mean_te_frac = mean(mean_te_frac)
), by = individual])

# Also summarize Sd-specific depleted windows (ncd_within_Sd < 0.15 & ncd_within_Sc >= 0.25 & ncd_within_Sn >= 0.25)
w_c1_23[, `:=`(
  Sd_specific_low = (ncd_within_Sd < 0.15 & ncd_within_Sc >= 0.25 & ncd_within_Sn >= 0.25),
  Sdavidi_both_low = (ncd_within_Sd < 0.15 & ncd_within_Sd25 < 0.15 & ncd_within_Sc >= 0.25),
  Sd_high_gene_outlier = (ncd_within_Sd >= quantile(ncd_within_Sd, 0.90) & gene_density >= 30 & te_frac <= 0.50)
)]
cat("\nSd-specific low windows (<0.15 while Sc>=0.25 & Sn>=0.25):", sum(w_c1_23$Sd_specific_low), "\n")
cat("Both Sd & Sd25 low (<0.15 while Sc>=0.25):", sum(w_c1_23$Sdavidi_both_low), "\n")
cat("Sd high-diversity gene-rich low-TE outlier windows:", sum(w_c1_23$Sd_high_gene_outlier), "\n")

fwrite(w_c1_23[Sd_high_gene_outlier == TRUE, .(
  contig, start, end, ncd_within_Sd, ncd_within_Sd25, ncd_within_Sc, ncd_within_Sn,
  ncd_between, core_frac, te_frac, gene_density, exon_frac, gene_n
)][order(-ncd_within_Sd)], file.path(out_tab, "sd_high_diversity_gene_rich_windows.tsv"), sep = "\t")

# 3. TE family & genomic feature regression on ncd_within_Sd vs ncd_within_Sc vs ncd_within_Sn
te_cols <- c("te_frac", grep("^te_(DNA|LINE|LTR|Satellite|Simple_repeat|Unknown)", names(w_c1_23), value = TRUE))
te_corr <- rbindlist(lapply(te_cols, function(tc) {
  x <- w_c1_23[[tc]] / ifelse(tc == "te_frac", 1.0, w_c1_23$win_len)
  data.table(
    feature = tc,
    rho_Sd = cor(x, w_c1_23$ncd_within_Sd, method = "spearman"),
    rho_Sd25 = cor(x, w_c1_23$ncd_within_Sd25, method = "spearman"),
    rho_Sc = cor(x, w_c1_23$ncd_within_Sc, method = "spearman"),
    rho_Sn = cor(x, w_c1_23$ncd_within_Sn, method = "spearman"),
    rho_between = cor(x, w_c1_23$ncd_between, method = "spearman")
  )
}))
fwrite(te_corr[order(-abs(rho_Sd))], file.path(out_tab, "te_family_ncd_within_correlations.tsv"), sep = "\t")
print(te_corr[order(-abs(rho_Sd))])
