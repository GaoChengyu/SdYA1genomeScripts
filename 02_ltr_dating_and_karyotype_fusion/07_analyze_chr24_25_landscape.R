#!/usr/bin/env Rscript
# ==============================================================================
# Script 07: Chromosomal Repeat, Satellite, and SV Landscape Along chr24 & chr25
# ==============================================================================
# Purpose:
#   Quantifies 1-Mb densities of pericentromeric satellites, LTR retrotransposons
#   (Ty3/Gypsy and other LTRs), LINE/DNA transposons, and structural variants along
#   chr24 and chr25, revealing the chr25 pericentromeric satellite cluster (314.5
#   kb/Mb at 0-1 Mb) and the chr24 breakpoint satellite/Ty3-Gypsy/SV hotspot
#   spanning 33-40 Mb (up to 805 SVs/Mb).
#
# Manuscript Mapping:
#   Results Section 2 and Fig. 2d.
#
# Usage:
#   PGCORE_ROOT=/path/to/pgcore_out Rscript 07_analyze_chr24_25_landscape.R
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

# 1. Windows along chr24 and chr25
win <- fread(file.path(root, "annotation", "windows_merged.tsv"))
w245 <- win[contig %in% c("chr24", "chr25")]
w245[, mb_bin := (start %/% 1000000L)]
mb_sum <- w245[, .(
  n_100kb = .N,
  mean_ncd = mean(ncd, na.rm = TRUE),
  mean_core = mean(core_frac, na.rm = TRUE),
  mean_te = mean(te_frac, na.rm = TRUE),
  mean_sat = mean(te_Satellite, na.rm = TRUE),
  mean_ltr = mean(te_LTR, na.rm = TRUE) + mean(te_LTR_Gypsy, na.rm = TRUE),
  mean_refgap = mean(refgap_frac, na.rm = TRUE),
  genes_sum = sum(gene_n, na.rm = TRUE),
  mean_haps_cov = mean(n_hap_covered, na.rm = TRUE),
  mean_min_hap_bp = mean(min_hap_bp, na.rm = TRUE),
  mean_ncd_Sd = mean(ncd_within_Sd, na.rm = TRUE),
  mean_ncd_Sd25 = mean(ncd_within_Sd25, na.rm = TRUE),
  mean_ncd_Sc = mean(ncd_within_Sc, na.rm = TRUE),
  mean_ncd_Sn = mean(ncd_within_Sn, na.rm = TRUE)
), by = .(contig, mb_bin)][order(contig, mb_bin)]
fwrite(mb_sum, file.path(tab_dir, "chr24_25_1mb_landscape.tsv"), sep = "\t")
cat("=== chr24 1-Mb bins (first 5 Mb + >=28 Mb) ===\n")
print(mb_sum[contig == "chr24" & (mb_bin < 5 | mb_bin >= 28), .(mb_bin, core=round(mean_core,3), te=round(mean_te,3), sat=round(mean_sat,1), genes=genes_sum, haps=round(mean_haps_cov,1), ncd_Sd=round(mean_ncd_Sd,3), ncd_Sd25=round(mean_ncd_Sd25,3), ncd_Sc=round(mean_ncd_Sc,3), ncd_Sn=round(mean_ncd_Sn,3))])
cat("\n=== chr25 1-Mb bins (all Mb) ===\n")
print(mb_sum[contig == "chr25", .(mb_bin, core=round(mean_core,3), te=round(mean_te,3), sat=round(mean_sat,1), genes=genes_sum, haps=round(mean_haps_cov,1), ncd_Sd=round(mean_ncd_Sd,3), ncd_Sd25=round(mean_ncd_Sd25,3), ncd_Sc=round(mean_ncd_Sc,3), ncd_Sn=round(mean_ncd_Sn,3))])

# 2. TE.merge.bed along chr24A..D & chr25A..D (1-Mb Satellite/LTR/LINE/DNA distribution)
te <- fread(file.path(root, "raw_inputs", "TE.merge.bed"), header = FALSE, skip = 1,
            col.names = c("chrom", "start", "end", "name", "score", "strand"))
te[, contig := sub("[A-D]$", "", chrom)]
te[, te_class := sub("\\|.*$", "", name)]
te245 <- te[chrom %in% c("chr24A", "chr25A")]
te245[, mb_bin := ((start + end) %/% 2L) %/% 1000000L]
te245[, len := end - start]
te245[, broad := fcase(
  grepl("Satellite", te_class), "Satellite",
  grepl("Simple_repeat", te_class), "Simple_repeat",
  grepl("Gypsy", te_class), "LTR_Gypsy",
  grepl("^LTR", te_class), "LTR_other",
  grepl("^LINE", te_class), "LINE",
  grepl("^DNA", te_class), "DNA",
  default = "Other_TE"
)]
te_mb <- dcast(te245[, .(kb = sum(len) / 1000), by = .(contig, mb_bin, broad)],
               contig + mb_bin ~ broad, value.var = "kb", fill = 0)
fwrite(te_mb, file.path(tab_dir, "chr24_25_te_1mb.tsv"), sep = "\t")
cat("\n=== Top Satellite / Simple_repeat bins on chr24A & chr25A ===\n")
print(te_mb[order(-Satellite)][1:15])

# 3. SV events on chr24 & chr25
sv <- fread(cmd = paste("gzip -dc", shQuote(file.path(root, "sv", "sv_events.tsv.gz"))))
sv245 <- sv[contig %in% c("chr24", "chr25")]
cat("\n=== SV summary on chr24 vs chr25 ===\n")
print(sv245[, .(
  n_sv = .N,
  n_del = sum(type == "DEL"),
  n_ins = sum(type == "INS"),
  n_inv = sum(type == "INV"),
  n_cpx = sum(type == "COMPLEX"),
  med_len = median(sv_len),
  max_len = max(sv_len),
  n_ge10kb = sum(sv_len >= 10000),
  n_high = sum(severity == "high")
), by = contig])

sv245[, mb_bin := pos %/% 1000000L]
sv_mb <- sv245[, .(
  n_sv = .N,
  n_inv = sum(type == "INV"),
  n_cpx = sum(type == "COMPLEX"),
  n_ge10kb = sum(sv_len >= 10000),
  total_sv_kb = sum(sv_len) / 1000,
  n_high = sum(severity == "high")
), by = .(contig, mb_bin)][order(contig, mb_bin)]
fwrite(sv_mb, file.path(tab_dir, "chr24_25_sv_1mb.tsv"), sep = "\t")
cat("\n=== Largest SVs on chr24 (>=30 Mb) and chr25 (top 15) ===\n")
print(sv245[(contig == "chr24" & pos >= 30000000) | contig == "chr25"][order(-sv_len)][1:15, .(contig, pos, end, type, subtype, sv_len, lv, n_alt_haps, region, te_related, genes)])
