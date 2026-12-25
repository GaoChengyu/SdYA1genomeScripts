#!/usr/bin/env Rscript
# ==============================================================================
# Figure Script 02: Wide Fig. 1d & Supplementary Figures S3 to S8 (JGG final order)
# ==============================================================================
# Purpose:
#   Generates standalone wide-format Fig. 1d (183 x 58 mm, 9,300 intact LTR ages)
#   and all six multi-panel supplementary figures (183 mm width, JGG sequential order):
#     - Fig. 1d : Post-WGD Quaternary Ty3/Gypsy intact LTR insertion-age burst
#     - Fig. S3 : Core-gene/TE coupling, per-chrom composition, 16-hap phylogeny & private contraction
#     - Fig. S4 : Per-haplotype SV counts, genomic context/CDS depletion & biallelic SV LTR ages
#     - Fig. S5 : TE-ORF removal audit, S. davidi-specific SVs & clean host GO/KEGG enrichment
#     - Fig. S6 : ADMIXTURE CV (K=1-8), unrooted ML tree (Fujiang/Pingtong), recomb & LD decay
#     - Fig. S7 : Wild-cohort deleterious SNP density vs. FROH & coverage-independent SNP ratios
#     - Fig. S8 : Cross-species within-individual diversity, LOH tracts & Sd25 1-bp indel QC
#
# Dependencies:
#   data.table, ggplot2, patchwork, ggrepel, scales, ape, ggtree, ragg
#
# Usage:
#   PGCORE_ROOT=/path/to/pgcore_out OUT_FIG_DIR=/path/to/out_figs Rscript 02_plot_fig1d_and_supplementary_figures.R
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
  library(ggrepel)
  library(scales)
  library(ape)
  library(ggtree)
  library(ragg)
})

root <- Sys.getenv("PGCORE_ROOT", unset = "")
if (identical(root, "")) {
  args <- commandArgs(trailingOnly = FALSE)
  farg <- sub("^--file=", "", args[grep("^--file=", args)])
  sdir <- if (length(farg) > 0) dirname(normalizePath(farg[1])) else getwd()
  root <- normalizePath(file.path(sdir, "..", ".."), mustWork = FALSE)
}
tab_dir <- file.path(root, "p0_endangerment", "tables")
r4_dir  <- file.path(tab_dir, "result4_snp")
fig_dir <- Sys.getenv("OUT_FIG_DIR", unset = file.path(root, "p0_endangerment", "figures"))
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

PAL_IND <- c("SdYA1" = "#D55E00", "Sd25" = "#CC79A7", "Sn" = "#0072B2", "Sc" = "#009E73")
PAL_BATCH <- c("Fujiang (2lfy)" = "#0072B2", "Pingtong (LFY)" = "#D55E00")
PAL_SUB   <- c("A" = "#0072B2", "B" = "#009E73", "C" = "#E69F00", "D" = "#CC79A7")

theme_nature <- function(font_family = "Helvetica", grid = FALSE) {
  th <- theme_classic(base_size = 7, base_family = font_family) +
    theme(
      axis.text        = element_text(size = 5.8, colour = "black"),
      axis.title       = element_text(size = 6.8, colour = "black"),
      axis.line        = element_line(linewidth = 0.35, colour = "black"),
      axis.ticks       = element_line(linewidth = 0.35, colour = "black"),
      strip.background = element_blank(),
      strip.text       = element_text(size = 6.2, face = "bold", colour = "black"),
      legend.title     = element_text(size = 6.0, face = "bold", colour = "black"),
      legend.text      = element_text(size = 5.5, colour = "black"),
      legend.key.size  = unit(2.6, "mm"),
      legend.background = element_rect(fill = alpha("white", 0.85), colour = NA),
      plot.title       = element_text(size = 6.9, face = "bold", hjust = 0, colour = "black", margin = margin(b = 2)),
      plot.margin      = margin(3, 4, 2, 2)
    )
  if (isTRUE(grid)) th <- th + theme(panel.grid.major = element_line(colour = "#EEEEEE", linewidth = 0.2))
  th
}

tag_theme <- theme(plot.tag = element_text(size = 8, face = "bold", family = "Helvetica", colour = "black"))

save_nature <- function(plot_obj, name, width_mm = 183, height_mm = 148, dpi = 300) {
  pdf_path <- file.path(fig_dir, paste0(name, ".pdf"))
  png_path <- file.path(fig_dir, paste0(name, ".png"))
  ggsave(pdf_path, plot_obj, width = width_mm, height = height_mm, units = "mm", device = "pdf", useDingbats = FALSE)
  ggsave(png_path, plot_obj, width = width_mm, height = height_mm, units = "mm", dpi = dpi, device = ragg::agg_png)
  cat(sprintf("Wrote %s (.pdf & .png, %.0fx%.0f mm)\n", name, width_mm, height_mm))
}

# ==============================================================================
# STANDALONE PANEL Fig. 1d (Result 1): Native LTR_retriever Intact LTR Burst
# ==============================================================================
ltr <- fread(file.path(tab_dir, "te_ltr_insertion_ages.tsv"))
ltr[, grp := fifelse(
  te_class == "LTR/Gypsy",
  "Ty3/Gypsy (n=4,962; med 0.53 Mya)",
  "Unclassified & other LTRs (n=4,338; med 1.20 Mya)"
)]
ltr_plot <- copy(ltr)

fig1d <- ggplot(ltr_plot, aes(x = age_mya, fill = grp)) +
  annotate("rect", xmin = 0.68, xmax = 1.23, ymin = 0, ymax = Inf, fill = "#FDE0DD", alpha = 0.85) +
  geom_histogram(binwidth = 0.20, boundary = 0, alpha = 0.82, position = "identity", colour = "white", linewidth = 0.15) +
  geom_vline(xintercept = 0.52845, linetype = "dashed", linewidth = 0.45, colour = "#9E0142") +
  geom_vline(xintercept = 1.20941, linetype = "dotted", linewidth = 0.45, colour = "#006837") +
  annotate("text", x = 1.48, y = 1380,
           label = "Post-WGD Ty3/Gypsy burst: median 0.53 Mya (68.1% < 1 Mya; 29.2% identical)\nUnclassified LTRs: median 1.21 Mya (P = 5.3e-124 vs. Ty3/Gypsy)\nPink shading: ~0.68-1.23 Mya Schizothorax WGD window",
           hjust = 0, vjust = 1, size = 2.05, family = "Helvetica", fontface = "bold", colour = "#333333", lineheight = 1.25) +
  scale_fill_manual(values = c(
    "Ty3/Gypsy (n=4,962; med 0.53 Mya)" = "#CC79A7",
    "Unclassified & other LTRs (n=4,338; med 1.20 Mya)" = "#009E73"
  ), name = NULL) +
  coord_cartesian(xlim = c(0, 8.0)) +
  scale_x_continuous(breaks = 0:8, expand = c(0.01, 0)) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.14))) +
  labs(title = "Intact LTR retrotransposon insertion-age spectrum across SdYA1 (n=9,300)",
       x = expression("Insertion age (Mya; JC, " * mu == 3.5 %*% 10^-9 * ")"),
       y = "Intact LTR count", tag = "d") +
  theme_nature() +
  tag_theme +
  theme(legend.position = c(0.79, 0.84), legend.text = element_text(size = 5.6))

save_nature(fig1d, "Fig1d_ltr_insertion_age_burst", width_mm = 183, height_mm = 58)

# ==============================================================================
# SUPPLEMENTARY FIGURE 1 (Result 3): 16-Hap Phylogeny, Private Seq & Core vs TE
# ==============================================================================
pw <- fread(file.path(tab_dir, "haplotype_pairwise_distance.tsv"))
mat_dt <- dcast(pw, hap1 ~ hap2, value.var = "jaccard_dist")
rn <- mat_dt$hap1; mat <- as.matrix(mat_dt[, -1]); rownames(mat) <- rn
hc <- hclust(as.dist(mat), method = "average")
dend_order <- hc$labels[hc$order]; n_h <- length(dend_order)
pos_y <- setNames(seq_len(n_h), dend_order)
merges <- hc$merge; heights <- hc$height
node_y <- numeric(nrow(merges)); node_x <- heights; seg_list <- list()
for (i in seq_len(nrow(merges))) {
  get_x <- function(idx) if (idx < 0) 0 else node_x[idx]
  get_y <- function(idx) if (idx < 0) as.numeric(pos_y[hc$labels[-idx]]) else node_y[idx]
  x1 <- get_x(merges[i, 1]); y1 <- get_y(merges[i, 1])
  x2 <- get_x(merges[i, 2]); y2 <- get_y(merges[i, 2])
  ny <- 0.5 * (y1 + y2); nx <- node_x[i]; node_y[i] <- ny
  seg_list[[length(seg_list) + 1]] <- data.table(x = x1, xend = nx, y = y1, yend = y1)
  seg_list[[length(seg_list) + 1]] <- data.table(x = x2, xend = nx, y = y2, yend = y2)
  seg_list[[length(seg_list) + 1]] <- data.table(x = nx, xend = nx, y = y1, yend = y2)
}
segs <- rbindlist(seg_list)
tips <- data.table(
  hap = dend_order, y = seq_len(n_h),
  ind = fifelse(sub("_.*", "", dend_order) == "Sd", "SdYA1", sub("_.*", "", dend_order)),
  hap_disp = sub("^Sd_", "SdYA1_", dend_order),
  fused = fifelse(dend_order %in% c("Sd_hapC","Sd_hapD","Sd25_hap1","Sd25_hap2","Sc_Hap3","Sc_Hap4"), " (fused)",
          fifelse(dend_order %in% c("Sn_hapA","Sn_hapB"), " (split-fused)", ""))
)
tips[, label := paste0(hap_disp, fused)]

ps1a <- ggplot() +
  geom_segment(data = segs, aes(x = -x, xend = -xend, y = y, yend = yend), linewidth = 0.38, colour = "#333333") +
  geom_point(data = tips, aes(x = 0, y = y, colour = ind), size = 1.4) +
  geom_text(data = tips, aes(x = 0.015, y = y, label = label, colour = ind), hjust = 0, size = 1.72, family = "Helvetica") +
  scale_colour_manual(values = PAL_IND, guide = "none") +
  scale_x_continuous(limits = c(-max(heights) * 1.06, 0.35),
                     breaks = seq(-0.5, 0, by = 0.1), labels = c("0.5", "0.4", "0.3", "0.2", "0.1", "0.0")) +
  scale_y_continuous(expand = expansion(add = 0.6)) +
  labs(title = "16-haplotype pangenome phylogeny", x = "Pairwise Jaccard distance", y = NULL) +
  theme_nature() +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), axis.line.y = element_blank())

ip <- fread(file.path(tab_dir, "individual_presence_patterns.tsv"))
ind_sum <- rbind(
  data.table(Individual = "Sc", Class = "Lineage-private", Mb = ip[pattern == "Sc"]$bp / 1e6),
  data.table(Individual = "Sn", Class = "Lineage-private", Mb = ip[pattern == "Sn"]$bp / 1e6),
  data.table(Individual = "Sd25", Class = "Lineage-private", Mb = ip[pattern == "Sd25"]$bp / 1e6),
  data.table(Individual = "SdYA1", Class = "Lineage-private", Mb = ip[pattern == "Sd"]$bp / 1e6),
  data.table(Individual = c("Sc","Sn","Sd25","SdYA1"), Class = "S. davidi shared",
             Mb = c(0, 0, ip[pattern == "Sd25+Sd"]$bp / 1e6, ip[pattern == "Sd25+Sd"]$bp / 1e6))
)
ind_sum[, Individual := factor(Individual, levels = c("Sc", "Sn", "Sd25", "SdYA1"))]
ind_sum[, Class := factor(Class, levels = c("S. davidi shared", "Lineage-private"))]

ps1b <- ggplot(ind_sum, aes(x = Individual, y = Mb, fill = Individual, alpha = Class)) +
  geom_col(position = "stack", width = 0.6) +
  geom_text(data = ind_sum[Class == "Lineage-private"], aes(x = Individual, y = Mb + 26, label = sprintf("%.0f Mb", Mb)),
            inherit.aes = FALSE, size = 1.75, family = "Helvetica") +
  scale_fill_manual(values = PAL_IND, guide = "none") +
  scale_alpha_manual(values = c("Lineage-private" = 0.95, "S. davidi shared" = 0.42), name = NULL) +
  scale_y_continuous(limits = c(0, 920), expand = c(0, 0)) +
  labs(title = "Individual-private sequence contraction", x = NULL, y = "Pangenome sequence (Mb)") +
  theme_nature() +
  theme(legend.position = c(0.68, 0.85))

win <- fread(file.path(root, "annotation", "windows_merged.tsv"))
w_clean <- win[!(contig %in% c("chr24", "chr25")) & refgap_frac <= 0.5 & min_hap_bp >= 5000]
w_clean[, core_tier := cut(core_frac, breaks = c(-0.01, 0.2, 0.35, 0.5, 1.01),
                           labels = c("<=20%\n(Dispensable)", "20-35%", "35-50%", ">=50%\n(Core-rich)"))]
ct_sum <- rbind(
  w_clean[, .(Metric = "TE content (%)", mean_v = 100 * mean(te_frac), se = 100 * sd(te_frac) / sqrt(.N)), by = core_tier],
  w_clean[, .(Metric = "Gene density (/Mb)", mean_v = mean(gene_density), se = sd(gene_density) / sqrt(.N)), by = core_tier]
)

ps1c <- ggplot(ct_sum, aes(x = core_tier, y = mean_v, fill = Metric)) +
  geom_col(width = 0.62, show.legend = FALSE) +
  geom_errorbar(aes(ymin = mean_v - 1.96 * se, ymax = mean_v + 1.96 * se), width = 0.2, linewidth = 0.35) +
  geom_text(aes(y = mean_v + 1.96 * se, label = sprintf("%.1f", mean_v)), vjust = -0.45, size = 1.65, family = "Helvetica") +
  facet_wrap(~Metric, scales = "free_y", ncol = 2) +
  scale_fill_manual(values = c("TE content (%)" = "#D55E00", "Gene density (/Mb)" = "#0072B2")) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.25))) +
  labs(title = "Core enrichment for genes & depletion of TEs (7,146 windows)", x = "Window core sequence fraction", y = "Mean (±95% CI)") +
  theme_nature() +
  theme(axis.text.x = element_text(size = 4.9))

ch_comp <- fread(file.path(root, "scan", "chromosomes.tsv"))[contig != "TOTAL"]
ch_comp[, chr_n := as.integer(sub("chr", "", contig))]
ch_comp <- ch_comp[order(chr_n)]
ch_comp[, contig := factor(contig, levels = contig)]
ch_m <- melt(ch_comp[, .(contig, Core = 100 * core_bp / ref_bp, Softcore = 100 * softcore_bp / ref_bp,
                         Shared = 100 * shared_bp / ref_bp, Private = 100 * private_bp / ref_bp)],
             id.vars = "contig", variable.name = "Class", value.name = "pct")
ch_m[, Class := factor(Class, levels = rev(c("Core", "Softcore", "Shared", "Private")))]

ps1d <- ggplot(ch_m, aes(x = contig, y = pct, fill = Class)) +
  geom_col(width = 0.78) +
  annotate("segment", x = 25, xend = 25, y = 103, yend = 99, arrow = arrow(length = unit(1.3, "mm"), type = "closed"), colour = "#D55E00") +
  annotate("text", x = 24.5, y = 106, label = "chr25 fusion drop (5.7% core)", hjust = 1, size = 1.62, fontface = "bold", colour = "#B33900") +
  scale_fill_manual(values = c("Core" = "#0072B2", "Softcore" = "#56B4E9", "Shared" = "#E69F00", "Private" = "#D55E00"), name = NULL) +
  scale_y_continuous(limits = c(0, 112), breaks = c(0, 25, 50, 75, 100), expand = c(0, 0)) +
  labs(title = "Per-chromosome pangenome composition (chr1-chr25)", x = NULL, y = "% of SdYA1_hapA") +
  theme_nature() +
  theme(axis.text.x = element_text(angle = 50, hjust = 1, size = 4.8), legend.position = "bottom")

# (Assembled below as Fig_S3)

# ==============================================================================
# SUPPLEMENTARY FIGURE 2 (Result 3): SV Context, Per-Hap Counts & S. davidi SVs
# ==============================================================================
ctx_dt <- data.table(
  Region = factor(c("Intron", "Intergenic", "Promoter", "Exon/splice\n(SVs)", "Genome CDS\n(Expected)", "UTR"),
                  levels = c("Intron", "Intergenic", "Promoter", "Genome CDS\n(Expected)", "Exon/splice\n(SVs)", "UTR")),
  Pct = c(55.83, 37.75, 5.39, 0.744, 5.046, 0.29),
  Col = c("#56B4E9", "#999999", "#E69F00", "#D55E00", "#009E73", "#CC79A7")
)
ps2a <- ggplot(ctx_dt, aes(x = Region, y = Pct, fill = Col)) +
  geom_col(width = 0.62, show.legend = FALSE) +
  geom_text(aes(label = sprintf("%.2f%%", Pct)), vjust = -0.35, size = 1.65, family = "Helvetica") +
  annotate("segment", x = 4, xend = 5, y = 14, yend = 14, linewidth = 0.35, colour = "#B33900") +
  annotate("text", x = 4.5, y = 18.5, label = "6.8-fold CDS\ndepletion (0.147x)", size = 1.65, fontface = "bold", colour = "#B33900") +
  scale_fill_identity() +
  scale_y_continuous(limits = c(0, 64), expand = c(0, 0)) +
  labs(title = "SV genomic context & CDS depletion (n=512,460)", x = NULL, y = "Percentage (%)") +
  theme_nature() +
  theme(axis.text.x = element_text(angle = 30, hjust = 1, size = 5.1))

s3_sum <- fread(file.path(tab_dir, "draft_section3_sv_summary.tsv"))
ph <- s3_sum[grepl("^per_hap_lv0_sv_", metric) & !grepl("MINIGRAPH", metric)]
ph[, hap := sub("^per_hap_lv0_sv_", "", metric)]
ph[, hap_disp := sub("^Sd_", "SdYA1_", hap)]
ph[, ind := fifelse(grepl("^SdYA1", hap_disp), "SdYA1", sub("_.*", "", hap_disp))]
ph[, val_k := as.numeric(value) / 1e3]
ph <- ph[order(val_k)]
ph[, hap_disp := factor(hap_disp, levels = hap_disp)]

ps2b <- ggplot(ph, aes(x = val_k, y = hap_disp, fill = ind)) +
  geom_col(width = 0.7) +
  geom_vline(xintercept = mean(ph$val_k), linetype = "dashed", linewidth = 0.35, colour = "#333333") +
  geom_text(aes(label = sprintf("%.1fk", val_k)), hjust = -0.1, size = 1.55, family = "Helvetica") +
  annotate("text", x = mean(ph$val_k) + 2, y = 2.0, label = sprintf("Mean: %.1fk", mean(ph$val_k)),
           hjust = 0, size = 1.65, fontface = "bold", colour = "#333333") +
  scale_fill_manual(values = PAL_IND, name = NULL) +
  scale_x_continuous(limits = c(0, 205), expand = c(0, 0)) +
  labs(title = "Per-haplotype LV=0 SVs (chr1-chr23 vs. SdYA1_hapA)", x = "SV count (thousands)", y = NULL) +
  theme_nature() +
  theme(legend.position = c(0.84, 0.25), axis.text.y = element_text(size = 5.0))

sp_dt <- data.table(
  Tier = rep(c("Shared by both\n(n=4,166)", "High-freq >=4/8\n(n=1,295)", "Near-fixed >=6/8\n(n=471)"), each = 2),
  Type = rep(c("INS", "DEL"), 3),
  Count = c(3826, 340, 1061, 234, 318, 153)
)
sp_dt[, Tier := factor(Tier, levels = unique(Tier))]
ps2c <- ggplot(sp_dt, aes(x = Tier, y = Count, fill = Type)) +
  geom_col(position = position_dodge(width = 0.7), width = 0.62) +
  geom_text(aes(label = comma(Count)), position = position_dodge(width = 0.7), vjust = -0.35, size = 1.65, family = "Helvetica") +
  annotate("text", x = 2.1, y = 3400, label = "11.3:1 INS bias\n(active TE insertions)\n36 CDS SVs (24 host genes):\ncd22, tank, fanci, gabrr",
           hjust = 0.5, size = 1.62, fontface = "bold", colour = "#9E2A00") +
  scale_fill_manual(values = c("INS" = "#D55E00", "DEL" = "#0072B2"), name = NULL) +
  scale_y_continuous(limits = c(0, 4400), expand = c(0, 0)) +
  labs(title = "S. davidi-specific SVs (0/8 in Sc & Sn)", x = NULL, y = "SV count") +
  theme_nature() +
  theme(legend.position = c(0.85, 0.85))

go_sb <- fread(file.path(tab_dir, "go_enr_sdavidi_spec_both.tsv"))[fdr < 0.05][1:8]
go_sb[, short_t := fcase(
  grepl("positive regulation of GTPase", go_term), "Positive reg. of GTPase activity",
  grepl("guanyl-nucleotide exchange", go_term), "Guanyl-GEF activity",
  default = go_term
)]
go_sb[, lbl := sprintf("%s (%d/%d)", short_t, k, M)]
go_sb <- go_sb[order(fold)]
go_sb[, lbl := factor(lbl, levels = unique(lbl))]
ps2d <- ggplot(go_sb, aes(x = fold, y = lbl)) +
  geom_vline(xintercept = 1.0, linetype = "dashed", linewidth = 0.3, colour = "#777777") +
  geom_segment(aes(x = 1.0, xend = fold, y = lbl, yend = lbl), linewidth = 0.32, colour = "#CCCCCC") +
  geom_point(aes(size = k, colour = -log10(fdr))) +
  scale_colour_gradient(low = "#9ECAE1", high = "#08519C", name = expression(-log[10](FDR))) +
  scale_size_continuous(range = c(1.5, 3.4), name = "Genes") +
  scale_x_continuous(limits = c(0.95, 3.7)) +
  labs(title = "Clean host GO: all 4,166 S. davidi-specific SVs", x = "Fold enrichment (BH-FDR < 0.05)", y = NULL) +
  theme_nature() +
  theme(axis.text.y = element_text(size = 5.0), legend.position = "right")

# (Panels assembled below into Fig_S4 and Fig_S5)

# ==============================================================================
# SUPPLEMENTARY FIGURE 3 (Result 4a): ADMIXTURE CV, ML Tree, LD Decay & Recomb
# ==============================================================================
cv_df  <- fread(file.path(r4_dir, "admixture", "admixture.cv.tsv"))
cv_sum <- cv_df[, .(mean_cv = mean(cv_error), sd_cv = sd(cv_error)), by = K]
ps3a <- ggplot(cv_sum, aes(x = K, y = mean_cv)) +
  geom_ribbon(aes(ymin = mean_cv - sd_cv, ymax = mean_cv + sd_cv), fill = "#0072B2", alpha = 0.16) +
  geom_line(colour = "#0072B2", linewidth = 0.55) +
  geom_point(data = cv_df, aes(x = K, y = cv_error), colour = "#777777", size = 0.85, alpha = 0.7) +
  geom_point(colour = "#0072B2", size = 1.6) +
  geom_point(data = cv_sum[K == 1], colour = "#D55E00", shape = 8, size = 2.6, stroke = 0.8) +
  annotate("text", x = 1.4, y = max(cv_df$cv_error) * 0.92,
           label = "Optimal K = 1\nCV = 0.765 ± 0.003\n(panmictic population)", hjust = 0, size = 1.72,
           fontface = "bold", colour = "#D55E00") +
  scale_x_continuous(breaks = 1:8) +
  labs(title = "ADMIXTURE cross-validation (31,665 SNPs)", x = "Assumed clusters (K)", y = "5-fold CV error") +
  theme_nature()

tr <- read.tree(file.path(r4_dir, "tree.treefile"))
tip_meta <- data.frame(label = tr$tip.label,
                       batch = ifelse(grepl("^2lfy", tr$tip.label), "Fujiang (2lfy)", "Pingtong (LFY)"))
ps3b <- ggtree(tr, layout = "daylight", linewidth = 0.38, colour = "#333333") %<+% tip_meta +
  geom_tippoint(aes(colour = batch, shape = batch), size = 1.55) +
  geom_tiplab(aes(colour = batch), size = 1.60, offset = 0.028, show.legend = FALSE) +
  scale_colour_manual(values = PAL_BATCH, name = NULL) +
  scale_shape_manual(values = c(16, 17), name = NULL) +
  scale_x_continuous(expand = expansion(mult = 0.22)) +
  scale_y_continuous(expand = expansion(mult = 0.20)) +
  labs(title = "Unrooted ML phylogeny (139,895 SNPs)") +
  theme_void(base_size = 7, base_family = "Helvetica") +
  theme(plot.title = element_text(size = 6.9, face = "bold", hjust = 0),
        legend.position = "bottom", legend.text = element_text(size = 5.2))

ld_r4 <- fread(file.path(r4_dir, "recomb.ld_decay.tsv"))[!is.na(mean_r2) & n_pairs >= 100]
ps3c <- ggplot(ld_r4, aes(x = mean_dist_kb, y = mean_r2)) +
  geom_hline(yintercept = 0.025, linetype = "dashed", colour = "#D55E00", linewidth = 0.4) +
  geom_line(colour = "#0072B2", linewidth = 0.6) +
  geom_point(colour = "#0072B2", size = 1.5) +
  annotate("text", x = 140, y = 0.042, label = "Finite-sample expectation (1/n = 0.025)",
           hjust = 1, size = 1.65, fontface = "bold", colour = "#D55E00") +
  annotate("text", x = 25, y = 0.185, label = "Slow LD decay: 0.193 -> 0.131\n(8.49M neutral SNP pairs)",
           hjust = 0, size = 1.65, colour = "#222222") +
  scale_x_log10(breaks = c(1.5, 5, 15, 50, 150)) +
  scale_y_continuous(limits = c(0, 0.22)) +
  labs(title = "Population LD decay (n=20)", x = "Physical distance (kb, log scale)", y = expression(Mean~italic(r)^2)) +
  theme_nature()

re_chr <- fread(file.path(r4_dir, "recomb.per_chrom.tsv"))
re_chr[, is_fus := fifelse(grepl("^chr24[CD]", chrom), "Fused chr24C/D", "Other chroms")]
ps3d <- ggplot(re_chr, aes(x = recomb_cM_Mb, y = mean_r2, colour = subgenome, shape = is_fus)) +
  geom_point(size = 1.75, alpha = 0.9) +
  geom_text_repel(data = re_chr[chrom %in% c("chr24C","chr24D","chr24A","chr25B","chr22C")],
                  aes(label = chrom), size = 1.65, show.legend = FALSE, box.padding = 0.2) +
  scale_colour_manual(values = PAL_SUB, name = "Subgenome") +
  scale_shape_manual(values = c("Other chroms" = 16, "Fused chr24C/D" = 17), name = NULL) +
  labs(title = "Per-chromosome recombination vs. mean LD", x = "Sved recombination rate (cM/Mb)", y = expression(Chromosome~mean~italic(r)^2)) +
  theme_nature() +
  theme(legend.position = c(0.80, 0.33), legend.text = element_text(size = 4.9), legend.key.height = unit(2.3, "mm"))

# (Assembled below as Fig_S6)

# ==============================================================================
# SUPPLEMENTARY FIGURE 4 (Methods & Result 4b): Indel QC, Diversity & LTR-LOH
# ==============================================================================
rxy <- fread(file.path(tab_dir, "vcf_rxy_summary.tsv"))
ind_r <- rxy[vtype == "Indel_1_49bp" & effect %in% c("intergenic","intron","promoter","UTR","inframe_indel","lof_splice","lof_frameshift")]
ind_l <- melt(ind_r[, .(effect, SdYA1 = norm_Sd_vs_Sc, Sd25 = norm_Sd25_vs_Sc)],
              id.vars = "effect", variable.name = "Individual", value.name = "Norm_Rxy")
ind_l[, eff_lbl := factor(effect, levels = c("intergenic","intron","promoter","UTR","inframe_indel","lof_splice","lof_frameshift"))]

ps4a <- ggplot(ind_l, aes(x = Norm_Rxy, y = eff_lbl, colour = Individual)) +
  geom_vline(xintercept = 1.0, linetype = "dashed", linewidth = 0.35, colour = "#555555") +
  geom_segment(aes(x = 1.0, xend = Norm_Rxy, y = eff_lbl, yend = eff_lbl),
               position = position_dodge(width = 0.5), linewidth = 0.45, alpha = 0.65) +
  geom_point(position = position_dodge(width = 0.5), size = 1.7) +
  annotate("text", x = 2.95, y = 5.5,
           label = "Sd25 1-bp homopolymer artifact:\n3,217 private 1-bp singletons\n(895/976/925/739 across hap1-4)\n-> Small indels excluded from Rxy",
           hjust = 1, size = 1.55, fontface = "bold", colour = "#8E0152") +
  scale_colour_manual(values = PAL_IND[c("SdYA1","Sd25")], name = NULL) +
  scale_x_continuous(limits = c(0.65, 3.25)) +
  labs(title = "QC audit: 1-49 bp indel artifact in Sd25", x = "Normalized Rxy (vs. Sc)", y = NULL) +
  theme_nature() +
  theme(legend.position = c(0.82, 0.22))

ncd_long <- melt(w_clean[, .(Sc = ncd_within_Sc, Sn = ncd_within_Sn, Sd25 = ncd_within_Sd25, SdYA1 = ncd_within_Sd)],
                 measure.vars = c("Sc", "Sn", "Sd25", "SdYA1"), variable.name = "Individual", value.name = "ncd_within")
ncd_long[, Individual := factor(Individual, levels = c("Sc", "Sn", "Sd25", "SdYA1"))]
ncd_sum <- ncd_long[, .(pct_lt15 = 100 * mean(ncd_within < 0.15)), by = Individual]

ps4b <- ggplot(ncd_long, aes(x = Individual, y = ncd_within, fill = Individual)) +
  geom_violin(alpha = 0.35, colour = NA, scale = "width") +
  geom_boxplot(width = 0.22, outlier.shape = NA, linewidth = 0.35, colour = "black") +
  geom_hline(yintercept = 0.15, linetype = "dashed", linewidth = 0.35, colour = "#555555") +
  geom_text(data = ncd_sum, aes(x = Individual, y = 0.96, label = sprintf("%.1f%%\n<0.15", pct_lt15)),
            inherit.aes = FALSE, size = 1.72, family = "Helvetica") +
  scale_fill_manual(values = PAL_IND, guide = "none") +
  scale_y_continuous(limits = c(0, 1.06)) +
  labs(title = "Within-individual diversity (7,146 clean windows)", x = NULL, y = expression(italic(ncd)[within]~"(chr1-chr23)")) +
  theme_nature()

loh_sum <- fread(file.path(tab_dir, "vcf_all6pair_loh_summary.tsv"))
loh_sum[, Individual := factor(fifelse(individual == "Sd", "SdYA1", individual), levels = c("Sc", "Sn", "SdYA1", "Sd25"))]
loh_m <- rbind(
  loh_sum[, .(Individual, metric = "Pair-LOH (%)", val = pct_pair_loh_lt01)],
  loh_sum[, .(Individual, metric = "2+2 LOH (%)", val = pct_disomic_2plus2)],
  loh_sum[, .(Individual, metric = ">=500kb LOH (Mb)", val = pair_loh_Mb_ge500kb)]
)
loh_m[, metric := factor(metric, levels = c("Pair-LOH (%)", "2+2 LOH (%)", ">=500kb LOH (Mb)"))]

ps4c <- ggplot(loh_m, aes(x = Individual, y = val, fill = Individual)) +
  geom_col(width = 0.62, show.legend = FALSE) +
  geom_text(aes(label = sprintf("%.1f", val)), vjust = -0.35, size = 1.60, family = "Helvetica") +
  facet_wrap(~metric, scales = "free_y", ncol = 3) +
  scale_fill_manual(values = PAL_IND) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.22))) +
  labs(title = "Cross-species haplotype-pair LOH & >=500 kb tracts", x = NULL, y = "Percentage or Mb") +
  theme_nature() +
  theme(axis.text.x = element_text(angle = 35, hjust = 1, size = 5.0))

ltrA <- copy(ltr[haplotype == "A"])
sv_raw <- fread(cmd = paste("gzip -dc", shQuote(file.path(root, "sv", "sv_events.tsv.gz"))),
                select = c("contig", "pos", "end", "type", "lv", "multiallelic"))
sv_raw[, start := pos]; sv_raw[end < start, end := start]; setkey(sv_raw, contig, start, end)
ltrA[, ltr_id := .I]; setkey(ltrA, contig, start, end)
ov <- foverlaps(ltrA, sv_raw, by.x = c("contig", "start", "end"), by.y = c("contig", "start", "end"), type = "any", nomatch = NULL)
bi_ov <- ov[lv == 0 & multiallelic == 0]
ltrA[, grp_bi := fifelse(ltr_id %in% unique(bi_ov$ltr_id), "Biallelic SV\n(n=138)", "No bi-SV\n(n=2,233)")]
ltrA[, grp_del := fifelse(ltr_id %in% unique(bi_ov[type == "DEL"]$ltr_id), "Poly. LTR\n(n=109)", "Fixed LTR\n(n=2,262)")]
box_dt <- rbind(
  ltrA[, .(Comparison = "All biallelic SVs (P = 5.5e-6)", Group = grp_bi, age = age_mya)],
  ltrA[, .(Comparison = "Polymorphic LTR DEL (P = 1.0e-15)", Group = grp_del, age = age_mya)]
)
box_dt[, Group := factor(Group, levels = c("Biallelic SV\n(n=138)", "No bi-SV\n(n=2,233)", "Poly. LTR\n(n=109)", "Fixed LTR\n(n=2,262)"))]

ps4d <- ggplot(box_dt, aes(x = Group, y = age, fill = Group)) +
  geom_boxplot(width = 0.52, outlier.shape = NA, linewidth = 0.35, show.legend = FALSE) +
  stat_summary(fun = median, geom = "text", aes(label = sprintf("%.2f Mya", after_stat(y))),
               vjust = -0.6, size = 1.65, family = "Helvetica") +
  facet_wrap(~Comparison, scales = "free_x", ncol = 2) +
  scale_fill_manual(values = c("Biallelic SV\n(n=138)" = "#D55E00", "No bi-SV\n(n=2,233)" = "#56B4E9",
                               "Poly. LTR\n(n=109)" = "#CC79A7", "Fixed LTR\n(n=2,262)" = "#009E73")) +
  coord_cartesian(ylim = c(0, 6.2)) +
  labs(title = "Younger intact LTR enrichment at biallelic SVs (HapA)", x = NULL, y = "LTR insertion age (Mya)") +
  theme_nature() +
  theme(axis.text.x = element_text(size = 5.0))

# (Panels assembled below into Fig_S4 and Fig_S8)

# ==============================================================================
# SUPPLEMENTARY FIGURE 5 (Result 4a & 4b): SNP Purging Diagnostics & TE-ORF QC
# ==============================================================================
froh <- fread(file.path(r4_dir, "froh.per_sample.tsv"))
del_s <- fread(file.path(r4_dir, "deleterious.by_sample.tsv"))
m_r4  <- merge(del_s, froh[, .(sample, froh)], by = "sample")
m_r4[, batch := fifelse(grepl("^2lfy", sample), "Fujiang (2lfy)", "Pingtong (LFY)")]
m_r4[, del_syn := n_deleterious_alt / n_synonymous_alt]
m_r4[, lof_syn := n_lof_alt / n_synonymous_alt]

ps5a <- ggplot(m_r4, aes(x = froh, y = n_deleterious_alt_per_mb, colour = batch, shape = batch)) +
  geom_smooth(data = m_r4[batch == "Fujiang (2lfy)"], method = "lm", formula = y ~ x, se = TRUE,
              colour = "#0072B2", fill = "#0072B2", alpha = 0.12, linewidth = 0.5) +
  geom_point(size = 1.7, alpha = 0.9) +
  annotate("text", x = 0.37, y = 11.4, label = "All (n=20): rho = -0.892, P = 1.3e-7\nFujiang (n=13): rho = -0.626, P = 0.022",
           hjust = 1, vjust = 1, size = 1.62, colour = "#111111") +
  scale_colour_manual(values = PAL_BATCH, name = NULL) +
  scale_shape_manual(values = c(16, 17), name = NULL) +
  labs(title = "Deleterious SNP density vs. FROH", x = expression(Uncalibrated~italic(F)[ROH]), y = "Deleterious alleles / callable Mb") +
  theme_nature() +
  theme(legend.position = c(0.72, 0.62))

rat_m <- melt(m_r4[, .(sample, batch, froh, `del / syn (mean 0.281)` = del_syn, `lof / syn (mean 0.026)` = lof_syn)],
              id.vars = c("sample", "batch", "froh"), variable.name = "Ratio", value.name = "val")
ps5b <- ggplot(rat_m, aes(x = froh, y = val, colour = batch, shape = batch)) +
  geom_smooth(data = rat_m[batch == "Fujiang (2lfy)"], method = "lm", formula = y ~ x, se = TRUE,
              colour = "#0072B2", fill = "#0072B2", alpha = 0.12, linewidth = 0.45) +
  geom_point(size = 1.5, alpha = 0.9) +
  facet_wrap(~Ratio, scales = "free_y", ncol = 2) +
  scale_colour_manual(values = PAL_BATCH, name = NULL) +
  scale_shape_manual(values = c(16, 17), name = NULL) +
  labs(title = "Coverage-independent SNP ratios (Fujiang P=0.354 / 0.394, NS)",
       x = expression(Uncalibrated~italic(F)[ROH]), y = "Ratio to synonymous alleles") +
  theme_nature() +
  theme(legend.position = "bottom")

te_qc <- data.table(
  Class = rep(c("TE-ORF models\n(n=1,330; excluded)", "Clean host genes\n(n=26,262; retained)"), each = 3),
  Metric = rep(c("High-impact SV", "Direct exon SV", "VCF LoF"), 2),
  Pct = c(66.24, 18.87, 12.48, 30.75, 8.27, 22.42)
)
ps5c <- ggplot(te_qc, aes(x = Class, y = Pct, fill = Metric)) +
  geom_col(position = position_dodge(width = 0.72), width = 0.64) +
  geom_text(aes(label = sprintf("%.1f%%", Pct)), position = position_dodge(width = 0.72), vjust = -0.35, size = 1.62, family = "Helvetica") +
  scale_fill_manual(values = c("High-impact SV" = "#D55E00", "Direct exon SV" = "#56B4E9", "VCF LoF" = "#0072B2"), name = NULL) +
  scale_y_continuous(limits = c(0, 76), expand = c(0, 0)) +
  labs(title = "TE-ORF contamination removal audit", x = NULL, y = "% Gene models affected") +
  theme_nature() +
  theme(legend.position = "bottom")

kegg_c <- fread(file.path(tab_dir, "kegg_enrichment_clean_host.tsv"))[fdr < 0.05]
kegg_c[, lbl := fcase(
  pw_id == "ko04512", "ECM-receptor interaction [Sd/25 Hom]",
  pw_id == "ko00982", "Cytochrome P450 metab. [High-SV]",
  pw_id == "ko00562", "Inositol phosphate metab. [VCF-LoF]",
  pw_id == "ko00830", "Retinol metabolism [High-SV]",
  pw_id == "ko05330", "Allograft rejection [High-SV]",
  pw_id == "ko05150", "S. aureus / Immune [High-SV]",
  pw_id == "ko05416", "Viral myocarditis [High-SV]",
  pw_id == "ko04640", "Hematopoietic lineage [High-SV]",
  pw_id == "ko05168", "HSV-1 / Immune ZNF [High-SV]",
  pw_id == "ko04514", "Cell adhesion molecules [High-SV]",
  default = paste0(pw_name, " [", gene_set, "]")
)]
kegg_c <- kegg_c[order(fdr)][!duplicated(pw_id)][1:min(.N, 9)]
kegg_c <- kegg_c[order(fold_enrichment)]
kegg_c[, lbl := factor(lbl, levels = unique(lbl))]

ps5d <- ggplot(kegg_c, aes(x = fold_enrichment, y = lbl)) +
  geom_vline(xintercept = 1.0, linetype = "dashed", linewidth = 0.3, colour = "#777777") +
  geom_segment(aes(x = 1.0, xend = fold_enrichment, y = lbl, yend = lbl), linewidth = 0.32, colour = "#CCCCCC") +
  geom_point(aes(size = k, colour = -log10(fdr))) +
  scale_colour_gradient(low = "#FDBE85", high = "#A63603", name = expression(-log[10](FDR))) +
  scale_size_continuous(range = c(1.5, 3.4), name = "Genes") +
  scale_x_continuous(limits = c(0.95, 2.7)) +
  labs(title = "Clean host KEGG enrichment (n=26,262)", x = "Fold enrichment (BH-FDR < 0.05)", y = NULL) +
  theme_nature() +
  theme(axis.text.y = element_text(size = 5.0), legend.position = "right")

# ==============================================================================
# ASSEMBLE & EXPORT JGG SEQUENTIAL SUPPLEMENTARY FIGURES (Fig_S3 to Fig_S8)
# ==============================================================================
fig_s3 <- (ps1c | ps1d) / (ps1a | ps1b) +
  plot_layout(widths = c(1.05, 1.0), heights = c(1.05, 1.0)) +
  plot_annotation(tag_levels = "A", theme = tag_theme)
save_nature(fig_s3, "Fig_S3", width_mm = 183, height_mm = 148)

fig_s4 <- (ps2b | ps2a) / (ps4d | plot_spacer()) +
  plot_layout(widths = c(1.05, 1.0), heights = c(1.0, 0.95)) +
  plot_annotation(tag_levels = "A", theme = tag_theme)
save_nature(fig_s4, "Fig_S4", width_mm = 183, height_mm = 148)

fig_s5 <- (ps5c | ps2c) / (ps2d | ps5d) +
  plot_layout(widths = c(1.0, 1.0), heights = c(1.0, 1.05)) +
  plot_annotation(tag_levels = "A", theme = tag_theme)
save_nature(fig_s5, "Fig_S5", width_mm = 183, height_mm = 148)

fig_s6 <- (ps3a | ps3b) / (ps3d | ps3c) +
  plot_layout(heights = c(1.05, 1.0)) +
  plot_annotation(tag_levels = "A", theme = tag_theme)
save_nature(fig_s6, "Fig_S6", width_mm = 183, height_mm = 148)

fig_s7 <- (ps5a | ps5b) +
  plot_layout(widths = c(0.92, 1.15)) +
  plot_annotation(tag_levels = "A", theme = tag_theme)
save_nature(fig_s7, "Fig_S7", width_mm = 183, height_mm = 82)

fig_s8 <- (ps4b | ps4c) / (ps4a | plot_spacer()) +
  plot_layout(heights = c(1.0, 0.95)) +
  plot_annotation(tag_levels = "A", theme = tag_theme)
save_nature(fig_s8, "Fig_S8", width_mm = 183, height_mm = 148)

