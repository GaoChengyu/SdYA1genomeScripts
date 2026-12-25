#!/usr/bin/env Rscript
# ==============================================================================
# Figure Script 01: Publication Multi-Panel Figures 2 to 6 (Vector PDF & 300 dpi PNG)
# ==============================================================================
# Purpose:
#   Generates double-column (183 mm) Nature/JGG-style figures with colorblind-safe
#   Okabe-Ito palettes and Helvetica typography:
#     - Fig. 2 : Conserved chr24+chr25 unbalanced fusion & hemizygous loss (183 x 158 mm)
#     - Fig. 3 : 16-haplotype pangenome, dosage decay, SV/TEs & GO targets (183 x 162 mm)
#     - Fig. 4 : Wild demography (PSMC), ROH, Sved recombination & SNP load (183 x 162 mm)
#     - Fig. 5 : Cross-species mosaic LOH, SNP-vs-SV Rxy & trait modules (183 x 168 mm)
#     - Fig. 6 : Conceptual four-hit endangerment & genomic rescue model (183 x 116 mm)
#
# Dependencies:
#   data.table, ggplot2, patchwork, ggrepel, scales, ragg
#
# Usage:
#   PGCORE_ROOT=/path/to/pgcore_out OUT_FIG_DIR=/path/to/out_figs Rscript 01_plot_main_figures_2_to_6.R
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
  library(ggrepel)
  library(scales)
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

# CVD-safe Okabe-Ito palettes
PAL_IND <- c(
  "SdYA1" = "#D55E00",
  "Sd25"  = "#CC79A7",
  "Sn"    = "#0072B2",
  "Sc"    = "#009E73",
  "Sd"    = "#D55E00"
)
PAL_BATCH <- c("Minjiang (2lfy)" = "#0072B2", "Jialing (LFY)" = "#D55E00")
PAL_ROH <- c(
  "0.1-0.5 Mb" = "#9ECAE1",
  "0.5-2 Mb"   = "#4292C6",
  "2-5 Mb"     = "#2171B5",
  ">5 Mb"      = "#08306B"
)
PAL_SUB <- c("A" = "#0072B2", "B" = "#009E73", "C" = "#E69F00", "D" = "#CC79A7")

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
  if (isTRUE(grid)) {
    th <- th + theme(panel.grid.major = element_line(colour = "#EEEEEE", linewidth = 0.2))
  }
  th
}

tag_theme <- theme(
  plot.tag = element_text(size = 8, face = "bold", family = "Helvetica", colour = "black")
)

save_nature <- function(plot_obj, name, width_mm = 183, height_mm = 155, dpi = 300) {
  pdf_path <- file.path(fig_dir, paste0(name, ".pdf"))
  png_path <- file.path(fig_dir, paste0(name, ".png"))
  ggsave(pdf_path, plot_obj, width = width_mm, height = height_mm, units = "mm", device = "pdf", useDingbats = FALSE)
  ggsave(png_path, plot_obj, width = width_mm, height = height_mm, units = "mm", dpi = dpi, device = ragg::agg_png)
  cat(sprintf("Wrote %s (.pdf & .png, %.0fx%.0f mm)\n", name, width_mm, height_mm))
}

# ==============================================================================
# FIGURE 2 (Result 2): Conserved Unbalanced chr24+chr25 Fusion & Hemizygous Loss
# ==============================================================================
m16 <- fread(file.path(tab_dir, "chr24_25_16hap_master_audit.tsv"))
m16[, hap_disp := sub("^Sd_", "SdYA1_", hap)]
hap_ord <- rev(c("SdYA1_hapA","SdYA1_hapB","SdYA1_hapC","SdYA1_hapD",
                 "Sd25_hap1","Sd25_hap2","Sd25_hap3","Sd25_hap4",
                 "Sc_Hap1","Sc_Hap2","Sc_Hap3","Sc_Hap4",
                 "Sn_hapA","Sn_hapB","Sn_hapC","Sn_hapD"))
m16[, hap_disp := factor(hap_disp, levels = hap_ord)]
m16[, status_lbl := fcase(
  mg_c24_action == "Dropped_ambiguous", "Fused (dropped, uf<2)",
  gfa_c24_nonref_Mb >= 30 & gfa_c25_shared_Mb == 0, sprintf("Fused (uf=%s)", mg_c24_uf),
  gfa_c24_nonref_Mb >= 30 & gfa_c25_shared_Mb > 0, sprintf("Split-fused (c25=%.1fMb)", mg_c25_len_Mb),
  default = sprintf("Unfused (c25=%.1fMb)", mg_c25_len_Mb)
)]
bar_dt <- rbind(
  m16[mg_c24_action != "Dropped_ambiguous", .(hap_disp, comp = "chr24 ref-aligned", mb = gfa_c24_shared_Mb)],
  m16[mg_c24_action != "Dropped_ambiguous", .(hap_disp, comp = "chr24 non-ref / fused arm", mb = gfa_c24_nonref_Mb)],
  m16[mg_c24_action != "Dropped_ambiguous" & mg_c25_len_Mb > 0, .(hap_disp, comp = "Separate chr25", mb = mg_c25_len_Mb)],
  m16[mg_c24_action == "Dropped_ambiguous", .(hap_disp, comp = "Fused (excluded in split)", mb = mg_c24_len_Mb)]
)
bar_dt[, comp := factor(comp, levels = c("chr24 ref-aligned", "chr24 non-ref / fused arm", "Separate chr25", "Fused (excluded in split)"))]

p2a <- ggplot(bar_dt, aes(x = mb, y = hap_disp, fill = comp)) +
  geom_col(width = 0.72) +
  geom_text(data = m16, aes(x = pmax(gfa_c24_shared_Mb + gfa_c24_nonref_Mb + mg_c25_len_Mb, mg_c24_len_Mb) + 1.5,
                            y = hap_disp, label = status_lbl), inherit.aes = FALSE, hjust = 0, size = 1.72, family = "Helvetica") +
  scale_fill_manual(values = c(
    "chr24 ref-aligned" = "#0072B2", "chr24 non-ref / fused arm" = "#E69F00",
    "Separate chr25" = "#009E73", "Fused (excluded in split)" = "#D55E00"
  ), name = NULL) +
  scale_x_continuous(limits = c(0, 122), breaks = seq(0, 100, 20), expand = c(0, 0)) +
  labs(title = "Conserved 25+25+24+24 fusion across 16 haplotypes", x = "Contig span (Mb)", y = NULL) +
  theme_nature() +
  theme(legend.position = "bottom", axis.text.y = element_text(size = 5.4)) +
  guides(fill = guide_legend(nrow = 2))

rc <- fread(file.path(tab_dir, "chr24_25_ref_100kb_walk_coverage.tsv"))
c24 <- rc[ref_chr == "chr24" & bin_start >= 33500000 & bin_start <= 41100000]
cols24 <- grep("[|]chr24$", names(c24), value = TRUE)
c24_m <- melt(c24[, c("bin_start", cols24), with = FALSE], id.vars = "bin_start", variable.name = "walk", value.name = "bp")
c24_m[, hap_disp := sub("^Sd_", "SdYA1_", sub("[|]chr24$", "", walk))]
c24_m[, hap_disp := factor(hap_disp,
                           levels = rev(c("SdYA1_hapA","SdYA1_hapB","Sd25_hap3","Sd25_hap4","Sc_Hap1","Sc_Hap2","Sn_hapC","Sn_hapD",
                                          "Sd25_hap1","Sd25_hap2","Sc_Hap3","Sc_Hap4","Sn_hapA","Sn_hapB")))]
c24_m[, cov_kb := pmin(100, bp / 1000)]

p2b <- ggplot(c24_m, aes(x = bin_start / 1e6, y = hap_disp, fill = cov_kb)) +
  geom_tile() +
  geom_vline(xintercept = c(34.78, 38.90, 39.35), linetype = "dashed", colour = "#D55E00", linewidth = 0.35) +
  annotate("rect", xmin = 34.78, xmax = 38.90, ymin = 0.5, ymax = 6.5, fill = NA, colour = "#D55E00", linewidth = 0.48) +
  annotate("text", x = 36.84, y = 3.5,
           label = "0 bp in all 6 fused haps\n4.12 Mb hemizygous loss\n(104 host genes: ZP1,\nSPACA4/Bouncer, THRB)",
           size = 1.72, fontface = "bold", family = "Helvetica", colour = "#9E2A00") +
  scale_fill_gradientn(colors = c("#F7FBFF", "#C6DBEF", "#6BAED6", "#08519C"), limits = c(0, 100), name = "kb/100kb") +
  labs(title = "Shared 34.78 Mb breakpoint & hemizygous gap", x = "SdYA1_hapA chr24 (Mb)", y = NULL) +
  theme_nature() +
  theme(axis.text.y = element_text(size = 5.4))

c25 <- rc[ref_chr == "chr25"]
c25[, bin500 := (bin_start %/% 500000L) * 500000L]
cols25 <- grep("[|]chr25$", names(c25), value = TRUE)
c25_agg <- c25[, lapply(.SD, sum), by = bin500, .SDcols = cols25]
c25_m <- melt(c25_agg, id.vars = "bin500", variable.name = "walk", value.name = "bp")
c25_m[, hap_disp := sub("^Sd_", "SdYA1_", sub("[|]chr25$", "", walk))]
c25_m[, hap_disp := factor(hap_disp,
                           levels = rev(c("SdYA1_hapA","SdYA1_hapB","Sd25_hap4","Sd25_hap3","Sc_Hap1","Sc_Hap2","Sn_hapC","Sn_hapD","Sn_hapB","Sn_hapA")))]
c25_m[, cov_pct := pmin(100, 100 * bp / 500000)]

p2c <- ggplot(c25_m, aes(x = bin500 / 1e6, y = hap_disp, fill = cov_pct)) +
  geom_tile() +
  geom_vline(xintercept = c(10.0, 26.2), linetype = "dashed", colour = "#4C78A8", linewidth = 0.35) +
  annotate("text", x = 33.0, y = 2.0, label = "Sn distal mini-chr\n(26.2-39.7 Mb)", size = 1.65,
           fontface = "bold", family = "Helvetica", colour = "#003C30") +
  scale_fill_gradientn(colors = c("#F7F4F9", "#DFC27D", "#80CDC1", "#018571"), limits = c(0, 100), name = "% cov") +
  labs(title = "Retained chr25 span & Sn split-fused precursor", x = "SdYA1_hapA chr25 (Mb)", y = NULL) +
  theme_nature() +
  theme(axis.text.y = element_text(size = 5.4))

te_mb <- fread(file.path(tab_dir, "chr24_25_te_1mb.tsv"))
sv_mb <- fread(file.path(tab_dir, "chr24_25_sv_1mb.tsv"))
comb <- merge(te_mb, sv_mb, by = c("contig", "mb_bin"), all.x = TRUE)
comb[is.na(n_sv), n_sv := 0L]
comb[, LTR_all := LTR_Gypsy + LTR_other]
d_long <- rbind(
  comb[, .(contig, mb_bin, feature = "LTR (kb/Mb; 69.3% TE at ±100kb)", val = LTR_all)],
  comb[, .(contig, mb_bin, feature = "Satellite (kb/Mb; chr25 315 kb/Mb)", val = Satellite)],
  comb[, .(contig, mb_bin, feature = "SV count (/Mb; chr24 peak 805)", val = as.numeric(n_sv))]
)
d_long[, feature := factor(feature, levels = unique(feature))]

p2d <- ggplot(d_long, aes(x = mb_bin + 0.5, y = val, colour = contig)) +
  geom_line(linewidth = 0.5) +
  facet_wrap(~feature, scales = "free_y", ncol = 1) +
  scale_colour_manual(values = c("chr24" = "#0072B2", "chr25" = "#D55E00"), name = NULL) +
  labs(title = "Repeat & SV drivers at fusion boundaries", x = "Chromosome position (Mb)", y = NULL) +
  theme_nature() +
  theme(legend.position = "bottom")

fig2 <- (p2a | p2b) / (p2c | p2d) +
  plot_layout(heights = c(1.12, 1.0)) +
  plot_annotation(tag_levels = "a", theme = tag_theme)

save_nature(fig2, "Fig2_karyotype_fusion_evolution", width_mm = 183, height_mm = 158)

# ==============================================================================
# FIGURE 3 (Result 3): 16-Hap Graph Pangenome, Dosage Decay, TE Burst & SVs
# ==============================================================================
gr <- fread(file.path(root, "scan", "tables", "growth.tsv"))
gr_m <- rbind(
  gr[, .(haplotypes, Class = "Pan-genome", gb = pan / 1e9, sd = pan_sd / 1e9)],
  gr[, .(haplotypes, Class = "Core (all haps)", gb = core / 1e9, sd = core_sd / 1e9)]
)
p3a <- ggplot(gr_m, aes(x = haplotypes, y = gb, colour = Class, fill = Class)) +
  geom_ribbon(aes(ymin = gb - sd, ymax = gb + sd), alpha = 0.16, colour = NA) +
  geom_line(linewidth = 0.6) +
  geom_point(size = 1.1) +
  annotate("text", x = 1.5, y = 3.15,
           label = "Graph: 3.29 Gb\n138.7M nodes · 191.7M edges\nCore: r(TE) = -0.53, r(gene) = +0.12",
           hjust = 0, vjust = 1, size = 1.65, family = "Helvetica", colour = "#222222") +
  scale_colour_manual(values = c("Pan-genome" = "#D55E00", "Core (all haps)" = "#0072B2"), name = NULL) +
  scale_fill_manual(values = c("Pan-genome" = "#D55E00", "Core (all haps)" = "#0072B2"), guide = "none") +
  scale_x_continuous(breaks = c(1, 4, 8, 12, 16)) +
  scale_y_continuous(limits = c(0, 3.5)) +
  labs(title = "16-haplotype pangenome openness", x = "Number of haplotypes", y = "Sequence length (Gb)") +
  theme_nature() +
  theme(legend.position = c(0.65, 0.34))

pol <- fread(file.path(tab_dir, "polarization_dosage_summary.tsv"))
dos_dt <- data.table(
  Individual = rep(c("SdYA1", "Sd25"), each = 4),
  Dosage = rep(c("0/4 (Lost)", "1/4", "2/4", "3/4"), 2),
  Mb = c(
    pol[metric == "ancestral_Sc4_Sn4_Sd_0copy_bp"]$bp / 1e6,
    pol[metric == "ancestral_Sc4_Sn4_Sd_1copy_bp"]$bp / 1e6,
    pol[metric == "ancestral_Sc4_Sn4_Sd_2copy_bp"]$bp / 1e6,
    pol[metric == "ancestral_Sc4_Sn4_Sd_3copy_bp"]$bp / 1e6,
    pol[metric == "ancestral_Sc4_Sn4_Sd25_0copy_bp"]$bp / 1e6,
    pol[metric == "ancestral_Sc4_Sn4_Sd25_1copy_bp"]$bp / 1e6,
    pol[metric == "ancestral_Sc4_Sn4_Sd25_2copy_bp"]$bp / 1e6,
    pol[metric == "ancestral_Sc4_Sn4_Sd25_3copy_bp"]$bp / 1e6
  )
)
dos_dt[, Dosage := factor(Dosage, levels = c("0/4 (Lost)", "1/4", "2/4", "3/4"))]

p3b <- ggplot(dos_dt, aes(x = Dosage, y = Mb, fill = Individual)) +
  geom_col(position = position_dodge(width = 0.72), width = 0.64) +
  geom_text(aes(label = sprintf("%.1f", Mb)), position = position_dodge(width = 0.72),
            vjust = -0.35, size = 1.65, family = "Helvetica") +
  annotate("text", x = 0.55, y = 42.5,
           label = "Shared 0/4 loss: 3.56 Mb\nShared <4/4 decay: 19.40 Mb\n(out of 388.7 Mb Sc4&Sn4)\nPrivate: 415/503 vs Sc 803 Mb",
           hjust = 0, vjust = 1, size = 1.55, family = "Helvetica", colour = "#222222") +
  scale_fill_manual(values = PAL_IND[c("SdYA1", "Sd25")], name = NULL) +
  scale_y_continuous(limits = c(0, 44), expand = c(0, 0)) +
  labs(title = "Ancestral 4-copy dosage decay", x = "Observed dosage in S. davidi", y = "Conserved sequence (Mb)") +
  theme_nature() +
  theme(legend.position = c(0.24, 0.56))

# Panel c: Bimodal SV size spectrum (512,460 SVs) with TE overlap & CDS depletion
sv_ev <- fread(cmd = paste("gzip -dc", shQuote(file.path(root, "sv", "sv_events.tsv.gz"))),
               select = c("sv_len", "te_related"))
sv_ev[, len_bin := cut(sv_len,
                       breaks = c(49, 99, 199, 299, 499, 999, 1999, 4999, 9999, Inf),
                       labels = c("50-99", "100-199", "200-299", "300-499", "500-999", "1-2k", "2-5k", "5-10k", ">=10k"))]
sv_ev[, te_grp := fifelse(te_related == 1L, "TE-overlapping (70.7%)", "Non-TE (29.3%)")]
sv_sz <- sv_ev[, .(n = .N / 1e3), by = .(len_bin, te_grp)]

p3c <- ggplot(sv_sz, aes(x = len_bin, y = n, fill = te_grp)) +
  geom_col(width = 0.72) +
  annotate("text", x = 5.6, y = 104, label = "1-2 kb LTR\npeak (18.1%)", size = 1.60,
           fontface = "bold", family = "Helvetica", colour = "#9E2A00") +
  annotate("text", x = 9.4, y = 122, label = "512,460 SVs\nCDS: 0.74% (0.147x)",
           hjust = 1, vjust = 1, size = 1.55, family = "Helvetica", colour = "#222222") +
  scale_fill_manual(values = c("TE-overlapping (70.7%)" = "#D55E00", "Non-TE (29.3%)" = "#56B4E9"), name = NULL) +
  scale_y_continuous(limits = c(0, 126), expand = c(0, 0)) +
  labs(title = "Bimodal SV size & TE overlap", x = "SV length (bp)", y = "SV count (thousands)") +
  theme_nature() +
  theme(axis.text.x = element_text(angle = 38, hjust = 1, size = 5.1),
        legend.position = c(0.68, 0.56), legend.text = element_text(size = 4.9))

# Panel d: Biallelic SV purifying selection AFS (n=109,896; Fig. 1d now holds LTR burst!)
sv_afs <- fread(file.path(tab_dir, "sv_biallelic_purifying_selection.tsv"))
sv_afs_sub <- sv_afs[hi_sub %in% c("nonhigh_intergenic", "nonhigh_intron", "nonhigh_promoter", "high_UTR_exon", "high_direct_exon_splice")]
sv_afs_sub[, region_lbl := fcase(
  hi_sub == "nonhigh_intergenic", "Intergenic",
  hi_sub == "nonhigh_intron", "Intron",
  hi_sub == "nonhigh_promoter", "Promoter",
  hi_sub == "high_UTR_exon", "UTR",
  hi_sub == "high_direct_exon_splice", "Exon/splice"
)]
sv_afs_sub[, region_lbl := factor(region_lbl, levels = region_lbl[order(frac_singleton)])]
sv_m <- rbind(
  sv_afs_sub[, .(region_lbl, Metric = "Singleton (1/15)", pct = 100 * frac_singleton)],
  sv_afs_sub[, .(region_lbl, Metric = "High-freq (>=12/15)", pct = 100 * frac_highfreq_ge12)]
)

p3d <- ggplot(sv_m, aes(x = region_lbl, y = pct, fill = Metric)) +
  geom_col(width = 0.62, show.legend = FALSE) +
  geom_text(aes(label = sprintf("%.1f", pct)), vjust = -0.32, size = 1.45, family = "Helvetica") +
  facet_wrap(~Metric, scales = "free_y", ncol = 2) +
  scale_fill_manual(values = c("Singleton (1/15)" = "#0072B2", "High-freq (>=12/15)" = "#D55E00")) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.24))) +
  labs(title = "SV purifying selection (n=109,896)", x = NULL, y = "% Biallelic SVs") +
  theme_nature() +
  theme(axis.text.x = element_text(angle = 40, hjust = 1, size = 4.9),
        strip.text = element_text(size = 5.6, face = "bold"))

# Panel e: Exon-breaking TE family enrichment (top 10)
te_dir <- fread(file.path(tab_dir, "sv_te_family_direct_exon_promoter.tsv"))
te_top <- te_dir[n_direct_exon_splice >= 7 & te_start != "Unknown" & te_start != "Low_complexity"]
te_top[, log2_fe := log2(enr_direct_exon_splice)]
te_top[, te_lbl := sprintf("%s (%d)", te_start, n_direct_exon_splice)]
te_top <- te_top[order(-enr_direct_exon_splice)][c(1:8, .N-1, .N)]
te_top[, te_lbl := factor(te_lbl, levels = rev(unique(te_lbl)))]

p3e <- ggplot(te_top, aes(x = log2_fe, y = te_lbl, fill = log2_fe > 0)) +
  geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.32, colour = "#555555") +
  geom_col(width = 0.68, show.legend = FALSE) +
  geom_text(aes(label = sprintf("%.1fx", enr_direct_exon_splice), hjust = ifelse(log2_fe >= 0, -0.15, 1.15)),
            size = 1.65, family = "Helvetica") +
  scale_fill_manual(values = c("TRUE" = "#D55E00", "FALSE" = "#0072B2")) +
  scale_x_continuous(limits = c(-2.2, 5.4)) +
  labs(title = "Exon-breaking TE families", x = "log2(Enrichment vs. background)", y = NULL) +
  theme_nature() +
  theme(axis.text.y = element_text(size = 5.2))

# Panel f: Clean host functional enrichment (High-impact SV + S. davidi-specific >=4/8 SVs)
go_c   <- fread(file.path(tab_dir, "go_enrichment_clean_host.tsv"))
go_sp  <- fread(file.path(tab_dir, "go_enr_sdavidi_spec_ge4.tsv"))
d_hi <- go_c[fdr < 0.05 & go_id %in% c("GO:0032190","GO:0007339","GO:0009617","GO:0002376","GO:0005524") &
             gene_set %in% c("high_impact_SV","VCF_LoF"),
             .(cat = "All high-impact SV/LoF", go_id, term = go_term, k, M, fold = fold_enrichment, fdr)]
d_hi <- d_hi[order(fdr)][!duplicated(go_id)]
d_sp <- go_sp[fdr < 0.05 & go_id %in% c("GO:0035249","GO:0098839","GO:0042734","GO:0005085"),
              .(cat = "S. davidi-specific SV (>=4/8)", go_id, term = go_term, k, M, fold, fdr)]
d_enr <- rbind(d_sp, d_hi)
d_enr[, lbl := fcase(
  go_id == "GO:0035249", "Glutamatergic synapse (9/37)",
  go_id == "GO:0098839", "Postsynaptic membrane (12/52)",
  go_id == "GO:0042734", "Presynaptic membrane (9/45)",
  go_id == "GO:0005085", "Guanyl-GEF activity (25/257)",
  go_id == "GO:0032190", "Acrosin / polyspermy (14/16)",
  go_id == "GO:0007339", "Sperm-ZP binding (21/27)",
  go_id == "GO:0009617", "Defense vs. bacterium (22/31)",
  go_id == "GO:0002376", "Immune system proc. (66/130)",
  go_id == "GO:0005524", "ATP binding (473/1693)"
)]
d_enr[, neglog10 := pmin(8, -log10(fdr))]
d_enr <- d_enr[order(fold)]
d_enr[, lbl := factor(lbl, levels = unique(lbl))]

p3f <- ggplot(d_enr, aes(x = fold, y = lbl)) +
  geom_vline(xintercept = 1.0, linetype = "dashed", linewidth = 0.3, colour = "#777777") +
  geom_segment(aes(x = 1.0, xend = fold, y = lbl, yend = lbl), linewidth = 0.32, colour = "#CCCCCC") +
  geom_point(aes(size = k, colour = cat)) +
  scale_colour_manual(values = c("S. davidi-specific SV (>=4/8)" = "#0072B2", "All high-impact SV/LoF" = "#D55E00"), name = NULL) +
  scale_size_continuous(range = c(1.3, 3.3), breaks = c(15, 60, 300), name = "Genes") +
  scale_x_continuous(limits = c(0.95, 6.4), breaks = c(1, 2, 3, 4, 5, 6)) +
  labs(title = "Clean host GO (n=26,262)", x = "Fold enrichment (BH-FDR < 0.05)", y = NULL) +
  theme_nature() +
  theme(axis.text.y = element_text(size = 5.0), legend.position = "bottom",
        legend.box = "vertical", legend.margin = margin(t = -2)) +
  guides(colour = guide_legend(nrow = 2), size = guide_legend(nrow = 1))

fig3 <- (p3a | p3b | p3c) / (p3d | p3e | p3f) +
  plot_layout(widths = c(1.0, 0.95, 1.05), heights = c(0.95, 1.15)) +
  plot_annotation(tag_levels = "a", theme = tag_theme)

save_nature(fig3, "Fig3_pangenome_sv_te_evolution", width_mm = 183, height_mm = 162)

# ==============================================================================
# FIGURE 4 (Result 4a): 20-Ind Wild Population Structure, PSMC, ROH & SNP Load
# ==============================================================================
evals <- scan(file.path(r4_dir, "pca.eigenval"), quiet = TRUE)
pct   <- evals / sum(evals) * 100
pca   <- fread(file.path(r4_dir, "pca.eigenvec"))
setnames(pca, "IID", "sample")
pca[, batch := fifelse(grepl("^2lfy", sample), "Minjiang (2lfy)", "Jialing (LFY)")]

p4a <- ggplot(pca, aes(x = PC1, y = PC2, colour = batch, shape = batch)) +
  geom_hline(yintercept = 0, linetype = "dotted", colour = "#CCCCCC", linewidth = 0.3) +
  geom_vline(xintercept = 0, linetype = "dotted", colour = "#CCCCCC", linewidth = 0.3) +
  annotate("rect", xmin = -0.175, xmax = -0.105, ymin = 0.14, ymax = 0.32,
           fill = "#0072B2", alpha = 0.08, colour = "#0072B2", linetype = "dashed", linewidth = 0.3) +
  annotate("text", x = -0.09, y = 0.27, label = "Kinship core\n(2lfy-8/12/13)", hjust = 0, size = 1.60,
           colour = "#0072B2", fontface = "italic") +
  annotate("text", x = 0.68, y = -0.25, label = "ADMIXTURE K=1\nCV = 0.765 ± 0.003\n(panmictic)", hjust = 1, size = 1.58,
           colour = "#333333", fontface = "bold") +
  geom_point(size = 1.55, alpha = 0.9) +
  geom_text_repel(aes(label = sample), size = 1.50, max.overlaps = 25, box.padding = 0.16,
                  segment.size = 0.18, segment.colour = "#999999", seed = 42, show.legend = FALSE) +
  scale_colour_manual(values = PAL_BATCH, name = NULL) +
  scale_shape_manual(values = c(16, 17), name = NULL) +
  scale_y_continuous(limits = c(-0.65, 0.36)) +
  labs(title = "PCA & panmictic structure (n=20)",
       x = sprintf("PC1 (%.1f%%)", pct[1]), y = sprintf("PC2 (%.1f%%)", pct[2])) +
  theme_nature() +
  theme(legend.position = c(0.70, 0.13), legend.text = element_text(size = 4.9))

# Panel b: KING Kinship heatmap
kin <- fread(file.path(r4_dir, "kinship.kin0"))
s_ord <- c("2lfy-12","2lfy-13","2lfy-8","2lfy-9","2lfy-11","LFY-2","2lfy-7","LFY-6",
           "2lfy-5","LFY-1","2lfy-1","2lfy-3","2lfy-2","LFY-7","2lfy-6",
           "LFY-3","LFY-5","2lfy-4","2lfy-10","LFY-4")
kin_sym <- rbind(
  kin[, .(s1 = IID1, s2 = IID2, kinship = KINSHIP)],
  kin[, .(s1 = IID2, s2 = IID1, kinship = KINSHIP)],
  data.table(s1 = s_ord, s2 = s_ord, kinship = NA_real_)
)
kin_sym[, `:=`(
  s1 = factor(s1, levels = s_ord),
  s2 = factor(s2, levels = rev(s_ord)),
  k_cl = pmax(kinship, -0.35),
  lbl = ifelse(!is.na(kinship) & kinship > 0.04, sprintf("%.2f", kinship), "")
)]

p4b <- ggplot(kin_sym, aes(x = s1, y = s2, fill = k_cl)) +
  geom_tile(colour = "white", linewidth = 0.15) +
  geom_text(aes(label = lbl), size = 1.35, colour = "white", fontface = "bold") +
  scale_fill_gradient2(low = "#EDF2F7", mid = "#CBD5E1", high = "#B30000",
                       midpoint = 0, limits = c(-0.35, 0.25), na.value = "#F8FAFC",
                       name = "KING", breaks = c(-0.3, 0, 0.2)) +
  coord_fixed() +
  labs(title = "Localized kinship (190 pairs)", x = NULL, y = NULL) +
  theme_nature() +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 4.4),
        axis.text.y = element_text(size = 4.4), axis.line = element_blank(), axis.ticks = element_blank(),
        legend.position = "right", legend.key.height = unit(5.5, "mm"), legend.key.width = unit(2.2, "mm"))

# Panel c: PSMC monotonic contraction (n=20)
parse_psmc_round <- function(path, sample_id, round_target = 20, mu = 1e-8, g = 4.0, s = 100) {
  lines <- readLines(path, warn = FALSE)
  rd_idx <- grep(paste0("^RD\t", round_target, "$"), lines)
  if (length(rd_idx) == 0) return(NULL)
  start_i <- rd_idx[1]
  end_candidates <- grep("^//$", lines)
  end_i <- end_candidates[end_candidates > start_i][1]
  block <- lines[start_i:end_i]
  tr_line <- block[grep("^TR\t", block)][1]
  theta0 <- as.numeric(strsplit(tr_line, "\t")[[1]][2])
  N0 <- theta0 / (4 * mu * s)
  rs_lines <- block[grep("^RS\t", block)]
  mat <- do.call(rbind, lapply(strsplit(rs_lines, "\t"), function(x) as.numeric(x[2:4])))
  dt <- data.table(sample = sample_id,
                   batch = ifelse(grepl("^2lfy", sample_id), "Minjiang (2lfy)", "Jialing (LFY)"),
                   years = 2 * N0 * mat[, 2] * g, ne = N0 * mat[, 3])
  dt[years > 0 & ne > 0]
}
psmc_files <- list.files(file.path(r4_dir, "psmc"), pattern = "\\.psmc$", full.names = TRUE)
psmc_df <- rbindlist(lapply(psmc_files, function(f) parse_psmc_round(f, sub("\\.psmc$", "", basename(f)))))
grid_yr <- 10^seq(log10(2000), log10(350000), length.out = 180)
psmc_grid <- psmc_df[, {
  yi <- approx(x = log10(years), y = ne, xout = log10(grid_yr), method = "constant", rule = 1)$y
  .(yr = grid_yr, ne_i = yi)
}, by = sample][!is.na(ne_i), .(n_s = .N, ne_med = median(ne_i), q25 = quantile(ne_i, 0.25), q75 = quantile(ne_i, 0.75)), by = yr][n_s >= 5]

p4c <- ggplot() +
  geom_vline(xintercept = c(1e4, 1e5, 2e5), linetype = "dotted", colour = "#BBBBBB", linewidth = 0.3) +
  geom_step(data = psmc_df[years >= 1500 & years <= 4e5 & ne >= 300],
            aes(x = years, y = ne, group = sample, colour = batch), linewidth = 0.28, alpha = 0.38) +
  geom_ribbon(data = psmc_grid, aes(x = yr, ymin = q25, ymax = q75), fill = "#111111", alpha = 0.12) +
  geom_line(data = psmc_grid, aes(x = yr, y = ne_med), colour = "#111111", linewidth = 0.7) +
  annotate("text", x = 3500, y = 70000, label = "200 ka -> 10 ka BP:\n52,709 -> 2,530 (-95.2%)",
           hjust = 0, size = 1.65, fontface = "bold", family = "Helvetica", colour = "#111111") +
  scale_colour_manual(values = PAL_BATCH, guide = "none") +
  scale_x_log10(breaks = c(2e3, 1e4, 5e4, 2e5), labels = c("2k", "10k", "50k", "200k")) +
  scale_y_log10(breaks = c(2e3, 1e4, 5e4), labels = c("2k", "10k", "50k")) +
  coord_cartesian(xlim = c(1500, 4e5), ylim = c(1200, 1.2e5)) +
  labs(title = "PSMC monotonic decline (n=20)", x = "Years before present (g=4 yr)", y = expression(Effective~size~italic(N)[e])) +
  theme_nature()

# Panel d: Individual ROH length classes (20 samples)
froh <- fread(file.path(r4_dir, "froh.per_sample.tsv"))
froh <- froh[order(-froh)]
froh[, sample := factor(sample, levels = sample)]
froh_m <- melt(froh[, .(sample, `0.1-0.5 Mb` = `froh_0.1-0.5Mb`, `0.5-2 Mb` = `froh_0.5-2Mb`,
                        `2-5 Mb` = `froh_2-5Mb`, `>5 Mb` = `froh_>5Mb`)],
               id.vars = "sample", variable.name = "Length", value.name = "val")
froh_m[, Length := factor(Length, levels = rev(c("0.1-0.5 Mb", "0.5-2 Mb", "2-5 Mb", ">5 Mb")))]

p4d <- ggplot(froh_m, aes(x = sample, y = val, fill = Length)) +
  geom_col(width = 0.74) +
  annotate("text", x = 20.3, y = 0.39,
           label = "2lfy mean FROH = 0.286\n(callable-adj = 0.633)\nMax tract: 24.9 Mb",
           hjust = 1, vjust = 1, size = 1.62, family = "Helvetica", colour = "#111111") +
  scale_fill_manual(values = PAL_ROH, name = NULL) +
  scale_y_continuous(limits = c(0, 0.42), expand = c(0, 0)) +
  labs(title = "ROH length architecture (59,672 tracts)", x = NULL, y = expression(Uncalibrated~italic(F)[ROH])) +
  theme_nature() +
  theme(axis.text.x = element_text(angle = 55, hjust = 1, size = 4.6),
        legend.position = c(0.74, 0.62), legend.text = element_text(size = 5.0))

# Panel e: Population LD decay & balanced subgenome Sved recombination
re_chr <- fread(file.path(r4_dir, "recomb.per_chrom.tsv"))
re_chr[, is_fus := fifelse(grepl("^chr24[CD]", chrom), "Fused chr24C/D", "Other chroms")]
p4e <- ggplot(re_chr, aes(x = subgenome, y = recomb_cM_Mb, fill = subgenome)) +
  geom_hline(yintercept = 1.40, linetype = "dashed", colour = "#555555", linewidth = 0.32) +
  geom_boxplot(width = 0.5, outlier.shape = NA, alpha = 0.55, linewidth = 0.35, show.legend = FALSE) +
  geom_jitter(aes(shape = is_fus), width = 0.14, size = 1.35, colour = "#222222") +
  annotate("text", x = 0.55, y = 2.08,
           label = "Mean: 1.40 cM/Mb (A-D balanced)\nSlow LD decay: r2 0.193 -> 0.131\n(vs 1/n = 0.025 -> drift/inbreeding)",
           hjust = 0, vjust = 1, size = 1.62, family = "Helvetica", colour = "#222222") +
  scale_fill_manual(values = PAL_SUB, guide = "none") +
  scale_shape_manual(values = c("Other chroms" = 16, "Fused chr24C/D" = 17), name = NULL) +
  scale_y_continuous(limits = c(1.10, 2.15)) +
  labs(title = "Normal recombination across A-D", x = "Subgenome", y = "Sved recomb. rate (cM/Mb)") +
  theme_nature() +
  theme(legend.position = c(0.68, 0.14), legend.text = element_text(size = 5.0))

# Panel f: 20-ind SNP realized load inside ROH (rho=0.907) & flat del/syn
del_s <- fread(file.path(r4_dir, "deleterious.by_sample.tsv"))
m_r4  <- merge(del_s, froh[, .(sample, froh)], by = "sample")
m_r4[, batch := fifelse(grepl("^2lfy", sample), "Minjiang (2lfy)", "Jialing (LFY)")]
m_r4[, pct_in_roh := 100 * n_roh_deleterious_hom / n_deleterious_hom]
m_r4[, del_syn := n_deleterious_alt / n_synonymous_alt]

p4f <- ggplot(m_r4, aes(x = froh, y = pct_in_roh, colour = batch, shape = batch)) +
  geom_smooth(data = m_r4[batch == "Minjiang (2lfy)"], method = "lm", formula = y ~ x, se = TRUE,
              colour = "#0072B2", fill = "#0072B2", alpha = 0.12, linewidth = 0.5) +
  geom_point(size = 1.7, alpha = 0.9) +
  annotate("text", x = 0.03, y = 94,
           label = "58.7% hom. del. SNPs in ROH\n2lfy: rho = 0.907, P = 1.9e-5\ndel/syn (0.281): P = 0.354 (NS)\nlof/syn (0.026): P = 0.394 (NS)",
           hjust = 0, vjust = 1, size = 1.56, family = "Helvetica", colour = "#111111") +
  scale_colour_manual(values = PAL_BATCH, name = NULL) +
  scale_shape_manual(values = c(16, 17), name = NULL) +
  scale_y_continuous(limits = c(25, 96)) +
  labs(title = "SNP realized load concentrated in ROH", x = expression(Uncalibrated~italic(F)[ROH]), y = "% Hom. deleterious SNPs in ROH") +
  theme_nature() +
  theme(legend.position = c(0.72, 0.15), legend.text = element_text(size = 4.9))

fig4 <- (p4a | p4b | p4c) / (p4d | p4e | p4f) +
  plot_layout(widths = c(1.0, 1.0, 1.0), heights = c(1.05, 1.0)) +
  plot_annotation(tag_levels = "a", theme = tag_theme)

save_nature(fig4, "Fig4_population_demography_roh_recomb", width_mm = 183, height_mm = 162)

# ==============================================================================
# FIGURE 5 (Result 4b - Climax): Cross-Species LOH, SNP-vs-SV Rxy & Host Targets
# ==============================================================================
chr_loh <- fread(file.path(tab_dir, "vcf_per_chrom_pair_loh.tsv"))
chr_long <- melt(chr_loh, id.vars = c("contig", "chr_num"),
                 measure.vars = c("pct_pair_loh_Sd25", "pct_pair_loh_Sd", "pct_pair_loh_Sn", "pct_pair_loh_Sc"),
                 variable.name = "ind_col", value.name = "pct_loh")
chr_long[, Individual := fifelse(ind_col == "pct_pair_loh_Sd", "SdYA1 (124 Mb)",
                         fifelse(ind_col == "pct_pair_loh_Sd25", "Sd25 (165 Mb)",
                         fifelse(ind_col == "pct_pair_loh_Sn", "Sn (9.0 Mb)", "Sc (1.0 Mb)")))]
chr_long[, Individual := factor(Individual, levels = c("Sc (1.0 Mb)", "Sn (9.0 Mb)", "SdYA1 (124 Mb)", "Sd25 (165 Mb)"))]
chr_long[, contig := factor(contig, levels = paste0("chr", 1:23))]

p5a <- ggplot(chr_long, aes(x = contig, y = Individual, fill = pct_loh)) +
  geom_tile(colour = "white", linewidth = 0.25) +
  geom_text(aes(label = sprintf("%.0f", pct_loh), colour = pct_loh > 55), size = 1.68, family = "Helvetica", show.legend = FALSE) +
  scale_fill_gradientn(colors = c("#FFF5EB", "#FDBE85", "#FD8D3C", "#D94701", "#7F2704"),
                       limits = c(0, 100), name = "LOH (%)") +
  scale_colour_manual(values = c("FALSE" = "black", "TRUE" = "white")) +
  labs(title = "Cross-species haplotype-pair LOH across chr1-chr23 (S. davidi >=500 kb LOH = 124-165x Sc; complementary mosaic)",
       x = NULL, y = NULL) +
  theme_nature() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 5.3),
        axis.text.y = element_text(size = 5.4), legend.position = "right")

# Panel b: Sn-polarized Rxy (SNP purging vs large-SV runaway)
rxy <- fread(file.path(tab_dir, "vcf_rxy_summary.tsv"))
rxy_sub <- rxy[(vtype == "SNP" & effect %in% c("synonymous", "mild_missense", "radical_missense", "lof_nonsense", "lof_splice")) |
               (vtype == "SV_ge50bp" & effect %in% c("intergenic", "promoter", "lof_frameshift", "lof_splice"))]
rxy_long <- melt(rxy_sub[, .(vtype, effect, SdYA1 = norm_Sd_vs_Sc, Sd25 = norm_Sd25_vs_Sc)],
                 id.vars = c("vtype", "effect"), variable.name = "Individual", value.name = "Norm_Rxy")
rxy_long[, class_lbl := fcase(
  vtype == "SNP" & effect == "synonymous", "SNP: Synonymous",
  vtype == "SNP" & effect == "mild_missense", "SNP: Mild missense",
  vtype == "SNP" & effect == "radical_missense", "SNP: Radical missense",
  vtype == "SNP" & effect == "lof_nonsense", "SNP: LoF nonsense",
  vtype == "SNP" & effect == "lof_splice", "SNP: LoF splice",
  vtype == "SV_ge50bp" & effect == "intergenic", "SV>=50bp: Intergenic",
  vtype == "SV_ge50bp" & effect == "promoter", "SV>=50bp: Promoter",
  vtype == "SV_ge50bp" & effect == "lof_frameshift", "SV>=50bp: CDS frameshift",
  vtype == "SV_ge50bp" & effect == "lof_splice", "SV>=50bp: Splice LoF"
)]
rxy_long[, class_lbl := factor(class_lbl, levels = rev(c(
  "SNP: Synonymous", "SNP: Mild missense", "SNP: Radical missense", "SNP: LoF splice", "SNP: LoF nonsense",
  "SV>=50bp: Intergenic", "SV>=50bp: Promoter", "SV>=50bp: CDS frameshift", "SV>=50bp: Splice LoF"
)))]

p5b <- ggplot(rxy_long, aes(x = Norm_Rxy, y = class_lbl, colour = Individual, shape = vtype)) +
  annotate("rect", xmin = 1.0, xmax = 2.95, ymin = -Inf, ymax = Inf, fill = "#D55E00", alpha = 0.05) +
  geom_vline(xintercept = 1.0, linetype = "dashed", linewidth = 0.35, colour = "#555555") +
  annotate("text", x = 0.96, y = 9.45, label = "Purged", hjust = 1, size = 1.62, family = "Helvetica", colour = "#444444", fontface = "italic") +
  annotate("text", x = 1.04, y = 9.45, label = "Excess SV load", hjust = 0, size = 1.62, family = "Helvetica", colour = "#B33900", fontface = "bold") +
  geom_segment(aes(x = 1.0, xend = Norm_Rxy, y = class_lbl, yend = class_lbl),
               position = position_dodge(width = 0.55), linewidth = 0.42, alpha = 0.65) +
  geom_point(position = position_dodge(width = 0.55), size = 1.55) +
  scale_colour_manual(values = PAL_IND[c("SdYA1", "Sd25")], name = NULL) +
  scale_shape_manual(values = c("SNP" = 16, "SV_ge50bp" = 17), labels = c("SNP" = "SNP", "SV_ge50bp" = "SV (>=50bp)"), name = NULL) +
  scale_x_continuous(limits = c(0.65, 2.95), breaks = c(0.75, 1.0, 1.5, 2.0, 2.5)) +
  scale_y_discrete(expand = expansion(add = c(0.55, 0.95))) +
  labs(title = "SNP purging vs. large-SV excess (Rxy vs. Sc)", x = "Sn-polarized normalized Rxy", y = NULL) +
  theme_nature() +
  theme(legend.position = c(0.76, 0.34), axis.text.y = element_text(size = 5.2))

# Panel c: Derived CDS+splice / intergenic SV ratio + LOH unmasking & Ohnolog fragility combined cleanly
sv_rat <- fread(file.path(tab_dir, "vcf_sv_load_ratios.tsv"))
sv_cds <- sv_rat[effect %in% c("lof_frameshift", "lof_splice"), .(cds_al = sum(total_derived_alleles), bg_al = bg_al[1]), by = individual]
sv_cds[, ratio := cds_al / bg_al]
sv_cds[, Ind := factor(fifelse(individual == "Sd", "SdYA1", individual), levels = c("Sc", "Sd25", "SdYA1"))]

p5c <- ggplot(sv_cds, aes(x = Ind, y = ratio, fill = Ind)) +
  geom_col(width = 0.55, show.legend = FALSE) +
  geom_text(aes(label = sprintf("%.4f\n(%d/%d)", ratio, cds_al, bg_al)), vjust = -0.22, size = 1.62, family = "Helvetica") +
  annotate("text", x = 1.45, y = 0.046, label = "SdYA1 vs Sc: OR=2.07\n(p=7.4e-13)\nSd25 vs Sc: OR=1.60\n(p=1.5e-05)",
           size = 1.56, family = "Helvetica") +
  scale_fill_manual(values = PAL_IND) +
  scale_y_continuous(limits = c(0, 0.053), expand = c(0, 0)) +
  labs(title = "Derived CDS+splice SV ratio", x = NULL, y = "CDS+splice / intergenic SV") +
  theme_nature()

# Panel d: Unmasking in SdYA1 LOH (1.81x) & Ohnolog copy-loss fragility (41.0% vs 29.1%)
ohno_c <- fread(file.path(tab_dir, "ohnolog_redundancy_vs_load_clean_host.tsv"))
g_int  <- fread(file.path(tab_dir, "genes_sv_ncd_integrated.tsv"))
g_chr  <- g_int[!(contig %in% c("chr24", "chr25")) & refgap_frac <= 0.5 & min_hap_bp >= 5000]
unm_dt <- data.table(
  Facet = c("LOH unmasking", "LOH unmasking", "Ohnolog loss", "Ohnolog loss"),
  Group = c("Ancestral\nlow-div.", "SdYA1\nLOH", "4 Haps\n(full)", "2-3 Haps\n(loss)"),
  Pct   = c(
    100 * mean(g_chr[ncd_within_Sd < 0.15 & ncd_within_Sc < 0.15 & ncd_within_Sn < 0.15]$n_high > 0),
    100 * mean(g_chr[ncd_within_Sd < 0.15 & ncd_within_Sc >= 0.25 & ncd_within_Sn >= 0.25]$n_high > 0),
    ohno_c[grepl("^4_", ohnolog_tier)]$pct_high_sv,
    ohno_c[grepl("^2-3", ohnolog_tier)]$pct_high_sv
  ),
  Col   = c("#009E73", "#D55E00", "#0072B2", "#CC79A7")
)
unm_dt[, Group := factor(Group, levels = Group)]

p5d <- ggplot(unm_dt, aes(x = Group, y = Pct, fill = Col)) +
  geom_col(width = 0.56, show.legend = FALSE) +
  geom_text(aes(label = sprintf("%.1f%%", Pct)), vjust = -0.35, size = 1.68, family = "Helvetica") +
  facet_wrap(~Facet, scales = "free_x", ncol = 2) +
  scale_fill_identity() +
  scale_y_continuous(limits = c(0, 50), expand = c(0, 0)) +
  labs(title = "LOH & Ohnolog SV risk", x = NULL, y = "% Genes with high-SV") +
  theme_nature() +
  theme(axis.text.x = element_text(size = 4.9))

# Panel e: Trait modules burden
mod_c <- fread(file.path(tab_dir, "endangerment_trait_modules_clean_host.tsv"))
mod_c[, mod_lbl := fcase(
  module == "mod_immune", sprintf("Immune\n(%s)", comma(n_genes)),
  module == "mod_reproduction", sprintf("Reprod.\n(%s)", comma(n_genes)),
  module == "mod_sensory_circadian", sprintf("Sensory\n(%s)", comma(n_genes)),
  module == "mod_thermal_hypoxia", sprintf("Cold/Hyp.\n(%s)", comma(n_genes))
)]
mod_c[, mod_lbl := factor(mod_lbl, levels = mod_lbl[order(-pct_high_sv)])]
mod_m <- melt(mod_c[, .(mod_lbl, `High-SV` = pct_high_sv, `VCF LoF` = 100 * n_vcf_lof / n_genes,
                        `LOH SV` = 100 * n_sd_lowNCD_high_sv / n_genes)],
              id.vars = "mod_lbl", variable.name = "Metric", value.name = "pct")

p5e <- ggplot(mod_m, aes(x = mod_lbl, y = pct, fill = Metric)) +
  geom_col(position = position_dodge(width = 0.76), width = 0.66) +
  geom_text(aes(label = sprintf("%.1f%%", pct)), position = position_dodge(width = 0.76), vjust = -0.32, size = 1.50, family = "Helvetica") +
  scale_fill_manual(values = c("High-SV" = "#D55E00", "VCF LoF" = "#0072B2", "LOH SV" = "#009E73"), name = NULL) +
  scale_y_continuous(limits = c(0, 48), expand = c(0, 0)) +
  labs(title = "Endangerment trait modules", x = NULL, y = "% Module genes") +
  theme_nature() +
  theme(legend.position = "bottom", axis.text.x = element_text(size = 5.1))

# Panel f: Representative LOH-exposed target genes
master <- fread(file.path(tab_dir, "master_27592_genes_integrated.tsv"))
sel_meta <- data.table(
  gene_id = c("SdavChr23AG0978450", "SdavChr11AG0516470", "SdavChr6AG0308410", "SdavChr7AG0355320",
              "SdavChr20AG0870400", "SdavChr11AG0516380", "SdavChr21AG0908480", "SdavChr22AG0944270",
              "SdavChr1AG0014080", "SdavChr22AG0944750", "SdavChr7AG0354510", "SdavChr13AG0595580"),
  Disp = c("MAP3K14/NIK (chr23)", "ZP4-like A0516470", "PTK2/FAK (chr6)", "SGOL2 (chr7)",
           "SIGLEC5_14 (chr20)", "ZP4-like A0516380", "ADGRG2 (chr21)", "HSP110 (chr22)",
           "ZP3 (chr1, LOH)", "STCH (chr22)", "HSPE1 (chr7)", "EGLN3/PHD3 (chr13)"),
  Module = c("Immune", "Reproduction", "Sensory", "Reproduction",
             "Immune", "Reproduction", "Reproduction", "Cold/Hypoxia",
             "Reproduction", "Cold/Hypoxia", "Cold/Hypoxia", "Cold/Hypoxia")
)
cand_genes <- merge(sel_meta, master, by = "gene_id", sort = FALSE)
cand_genes[, Severity_hits := n_high + lof_total]
cand_genes[, Tag := ifelse(sd_hom_lof > 0,
                           sprintf("homLoF=%d, ncd=%.2f", sd_hom_lof, ncd_within_Sd),
                           sprintf("dirSV=%d, ncd=%.2f", n_dir_exon_splice, ncd_within_Sd))]
cand_genes[, Disp := factor(Disp, levels = rev(Disp))]

p5f <- ggplot(cand_genes, aes(x = Severity_hits, y = Disp, colour = Module)) +
  geom_segment(aes(x = 0, xend = Severity_hits, y = Disp, yend = Disp), linewidth = 0.42, alpha = 0.65) +
  geom_point(size = 1.55) +
  geom_text(aes(label = Tag), hjust = -0.08, size = 1.50, family = "Helvetica", colour = "black") +
  scale_colour_manual(values = c("Reproduction" = "#CC79A7", "Cold/Hypoxia" = "#0072B2", "Immune" = "#D55E00", "Sensory" = "#009E73"), name = NULL) +
  scale_x_continuous(limits = c(0, 39), breaks = c(0, 10, 20, 30), expand = c(0, 0.5)) +
  labs(title = "LOH-exposed target genes", x = "High-SV + VCF LoF hits", y = NULL) +
  theme_nature() +
  theme(legend.position = "bottom", axis.text.y = element_text(size = 4.9)) +
  guides(colour = guide_legend(nrow = 2))

fig5 <- p5a / (p5b | p5c) / (p5d | p5e | p5f) +
  plot_layout(heights = c(0.62, 0.92, 1.12)) +
  plot_annotation(tag_levels = "a", theme = tag_theme)

save_nature(fig5, "Fig5_cross_species_loh_sv_load_targets", width_mm = 183, height_mm = 168)

# ==============================================================================
# FIGURE 6 (Discussion): Unified Evolutionary-to-Conservation Synthesis Model
# ==============================================================================
boxes <- data.table(
  id   = c("evo", "hit1", "hit2", "hit3", "phys", "rescue"),
  xmin = c(0.3,  0.3,  3.7,  7.0,  0.3,  0.3),
  xmax = c(9.7,  3.0,  6.4,  9.7,  9.7,  9.7),
  ymin = c(8.30, 5.10, 5.10, 5.10, 2.25, 0.25),
  ymax = c(9.75, 7.65, 7.65, 7.65, 4.45, 1.55),
  fill = c("#F7F7F7", "#FFF0E6", "#F9EBF4", "#EAF4FB", "#FEF5E7", "#E8F8F2"),
  col  = c("#333333", "#D55E00", "#CC79A7", "#0072B2", "#B35900", "#009E73"),
  title = c(
    "EVOLUTIONARY & DEMOGRAPHIC CONTEXT: Autotetraploid Remodeling + 95.2% Population Decline",
    "HIT 1: Mosaic 2+2 LOH Unmasks Load",
    "HIT 2: Ty3/Gypsy Burst & SV Escape",
    "HIT 3: Redundancy & Karyotype Loss",
    "HIT 4: Realized Fitness Collapse Across Four Life-History Bottlenecks",
    "CONSERVATION GENOMIC RESCUE: Complementary-ROH/LOH Pairing & Habitat Reconnection"
  ),
  body = c(
    "Autotetraploid SdYA1 (3.80 Gb, 4n=98, normal recomb 1.40 cM/Mb) + PSMC monotonic decline (Ne: 52,709 -> 2,530 at 10 ka BP)\nRecent consanguineous mating in panmictic population (K=1, kinship core 2lfy-12/13/8): FROH_callable = 0.633, ROH up to 24.9 Mb",
    "Cross-species >=500 kb LOH: 124-165 Mb\n(124-165x Sc; 30.5-35.6% 2+2 LOH)\n58.7% hom. del. SNPs in ROH (rho=0.907)\nUnmasked high-SV genes in SdYA1 LOH:\n38.0% vs. 21.0% conserved (1.81x)",
    "Quaternary Ty3/Gypsy burst (med 0.53 Mya;\n68.1% <1 Mya) & LTR/Ngaro (20.1x exon)\nSNPs partially purged (nonsense Rxy 0.85),\nbut >=50 bp LoF SVs escape purging\n(frameshift 1.3-1.7x; splice 1.8-2.7x)",
    "Ancestral 4-copy loss: 3.56 Mb (0/4),\n19.40 Mb reduced (<4/4) in SdYA1 & Sd25\nPartial-loss ohnologs (2-3 haps): 41.0% SV\nConserved chr24+25 fusion: 4.12 Mb (4->2)\nhemizygous loss (104 host genes exposed)",
    "Reproduction (33.4% SV; 13 hom LoF): 21/27 ZP genes (2.53x), 14/16 acrosin/polyspermy (2.85x), chr24 ZP1 & SPACA4/Bouncer, chr7 SGOL2\nImmunity (40.3% SV; 40 hom LoF): MAP3K14/NIK, SIGLEC5_14, CD22, TANK, antibacterial defense (22/31) & HSV-1/ZNF (169/425)\nCold/Hypoxia & Synaptic: EGLN3/PHD3, HSPE1, STCH, HSP110, ATP binding (473/1,693) | S. davidi-spec. SVs in synaptic transmission (5.8x)",
    "Exploit non-overlapping mosaic LOH (SdYA1 chr12/22/10 vs. Sd25 chr17/3/20) & avoid kinship cores (2lfy-12/13/8) in hatchery broodstock;\nscreen chr11 ZP2/3/4 & chr24 fusion karyotype stability to safeguard fertilization, and restore Upper Yangtze river connectivity"
  )
)

arrows_dt <- data.table(
  x    = c(2.6, 5.05, 7.5, 1.65, 5.05, 8.35, 5.0),
  xend = c(1.65, 5.05, 8.35, 1.65, 5.05, 8.35, 5.0),
  y    = c(8.30, 8.30, 8.30, 5.10, 5.10, 5.10, 2.25),
  yend = c(7.70, 7.70, 7.70, 4.50, 4.50, 4.50, 1.60),
  col  = c("#555555", "#555555", "#555555", "#D55E00", "#CC79A7", "#0072B2", "#009E73")
)

fig6 <- ggplot() +
  geom_rect(data = boxes, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = fill, colour = col),
            linewidth = 0.65) +
  geom_segment(data = arrows_dt, aes(x = x, xend = xend, y = y, yend = yend, colour = col),
               arrow = arrow(length = unit(2.0, "mm"), type = "closed"), linewidth = 0.55) +
  annotate("segment", x = 3.04, xend = 3.66, y = 6.35, yend = 6.35, colour = "#8E0152",
           arrow = arrow(length = unit(1.5, "mm"), ends = "both", type = "closed"), linewidth = 0.45) +
  annotate("text", x = 3.35, y = 6.72, label = "SV unmasked\nin LOH (1.81x)", size = 1.38, fontface = "bold", family = "Helvetica", colour = "#8E0152") +
  geom_text(data = boxes, aes(x = (xmin + xmax) / 2, y = ymax - 0.23, label = title, colour = col),
            size = 2.02, fontface = "bold", family = "Helvetica", vjust = 1) +
  geom_text(data = boxes, aes(x = (xmin + xmax) / 2, y = (ymin + ymax - 0.34) / 2, label = body),
            size = 1.68, family = "Helvetica", colour = "#1F1F1F", lineheight = 1.22, vjust = 0.5) +
  scale_fill_identity() +
  scale_colour_identity() +
  scale_x_continuous(limits = c(0.08, 9.92), expand = c(0, 0)) +
  scale_y_continuous(limits = c(0.05, 9.95), expand = c(0, 0)) +
  theme_void(base_family = "Helvetica") +
  theme(plot.margin = margin(2, 2, 2, 2))

save_nature(fig6, "Fig6_integrated_endangerment_model", width_mm = 183, height_mm = 116)
