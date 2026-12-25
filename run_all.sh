#!/usr/bin/env bash
# ==============================================================================
# Master Reproducible Analysis Pipeline for Autotetraploid Schizothorax davidi
# ==============================================================================
# Usage:
#   PGCORE_ROOT=/path/to/pgcore_out bash run_all.sh [--compile-only | --figures-only]
#
# Expected Directory Layout under $PGCORE_ROOT:
#   raw_inputs/        : Sd_hapA.fasta.gz, Sdav.gene.gff, TE.merge.bed,
#                        HIC.review.genome.chr.only.fa.mod.pass.list,
#                        sdavPan.full.vcf.gz, sdavPan.renamed.gfa.gz,
#                        minigraph.split.log, all_annotation.xls, go.xls
#   scan/, ncd/, sv/, annotation/, meta/ : Outputs of `01_pangenome_graph/01_run_pgcore_pipeline.sh`
#   p0_endangerment/tables/result4_snp/  : Wild resequencing PSMC/ROH/LD/load tables
# ==============================================================================
set -euo pipefail

CODE_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export PGCORE_ROOT="${PGCORE_ROOT:-$(cd "$CODE_ROOT/../.." && pwd)}"
export RAW_INPUT_DIR="${RAW_INPUT_DIR:-$PGCORE_ROOT/raw_inputs}"
export OUT_FIG_DIR="${OUT_FIG_DIR:-$PGCORE_ROOT/p0_endangerment/figures}"

BUILD_DIR="${BUILD_DIR:-$CODE_ROOT/.bin}"
mkdir -p "$BUILD_DIR" "$PGCORE_ROOT/p0_endangerment/tables" "$OUT_FIG_DIR"

CXX="${CXX:-c++}"
PYTHON="${PYTHON:-python3}"
RSCRIPT="${RSCRIPT:-Rscript}"

echo "[1/5] Compiling C++ genomic stream processors..."
$CXX -O2 -std=c++17 "$CODE_ROOT/01_pangenome_graph/12_analyze_pangenome_masks.cpp" -o "$BUILD_DIR/analyze_pangenome_masks"
$CXX -O2 -std=c++17 "$CODE_ROOT/02_ltr_dating_and_karyotype_fusion/02_inspect_chr24_25_gfa.cpp" -lz -o "$BUILD_DIR/inspect_chr24_25_gfa"
$CXX -O2 -std=c++17 "$CODE_ROOT/02_ltr_dating_and_karyotype_fusion/03_inspect_chr24_25_breakpoints.cpp" -lz -o "$BUILD_DIR/inspect_chr24_25_breakpoints"
$CXX -O2 -std=c++17 "$CODE_ROOT/02_ltr_dating_and_karyotype_fusion/04_inspect_chr24_2zone_sharing.cpp" -lz -o "$BUILD_DIR/inspect_chr24_2zone_sharing"
$CXX -O2 -std=c++17 "$CODE_ROOT/02_ltr_dating_and_karyotype_fusion/05_analyze_chr24_25_vcf.cpp" -lz -o "$BUILD_DIR/analyze_chr24_25_vcf"
$CXX -O2 -std=c++17 "$CODE_ROOT/02_ltr_dating_and_karyotype_fusion/06_inspect_chr24_vcf_lv_and_zones.cpp" -lz -o "$BUILD_DIR/inspect_chr24_vcf_lv_and_zones"
$CXX -O2 -std=c++17 "$CODE_ROOT/03_sv_curation_and_enrichment/02_analyze_draft_sv_specific.cpp" -lz -o "$BUILD_DIR/analyze_draft_sv_specific"
$CXX -O2 -std=c++17 "$CODE_ROOT/04_cross_species_loh_and_load/02_analyze_vcf_load.cpp" -lz -lm -o "$BUILD_DIR/analyze_vcf_load"

if [ "${1:-}" = "--compile-only" ]; then
  echo "Compilation complete: $BUILD_DIR"
  exit 0
fi

if [ "${1:-}" != "--figures-only" ]; then
  echo "[2/5] Running Stage 01 (pangenome bitmask & chromosome summaries)..."
  $PYTHON "$CODE_ROOT/01_pangenome_graph/02_build_refcoverage.py"
  $PYTHON "$CODE_ROOT/01_pangenome_graph/06_post_analysis.py"
  $PYTHON "$CODE_ROOT/01_pangenome_graph/08_per_chromosome_summary.py"
  $PYTHON "$CODE_ROOT/01_pangenome_graph/09_key_metrics.py"
  $PYTHON "$CODE_ROOT/01_pangenome_graph/10_sv_post.py"
  $PYTHON "$CODE_ROOT/01_pangenome_graph/11_sv_region_background.py"
  "$BUILD_DIR/analyze_pangenome_masks" "$PGCORE_ROOT/scan" "$PGCORE_ROOT/p0_endangerment/tables"

  echo "[3/5] Running Stage 02 (intact LTR recalibration & chr24+chr25 fusion audit)..."
  $PYTHON "$CODE_ROOT/02_ltr_dating_and_karyotype_fusion/01_process_ltr_retriever_passlist.py"
  "$BUILD_DIR/inspect_chr24_25_gfa" "$RAW_INPUT_DIR/sdavPan.renamed.gfa.gz" "$PGCORE_ROOT/scan/node_len.npy" "$PGCORE_ROOT/p0_endangerment/tables"
  "$BUILD_DIR/inspect_chr24_25_breakpoints" "$RAW_INPUT_DIR/sdavPan.renamed.gfa.gz" "$PGCORE_ROOT/scan/node_len.npy" "$PGCORE_ROOT/p0_endangerment/tables"
  "$BUILD_DIR/inspect_chr24_2zone_sharing" "$RAW_INPUT_DIR/sdavPan.renamed.gfa.gz" "$PGCORE_ROOT/scan/node_len.npy" "$PGCORE_ROOT/p0_endangerment/tables"
  "$BUILD_DIR/analyze_chr24_25_vcf" "$RAW_INPUT_DIR/sdavPan.full.vcf.gz" "$PGCORE_ROOT/p0_endangerment/tables"
  "$BUILD_DIR/inspect_chr24_vcf_lv_and_zones" "$RAW_INPUT_DIR/sdavPan.full.vcf.gz" "$PGCORE_ROOT/p0_endangerment/tables"
  $RSCRIPT "$CODE_ROOT/02_ltr_dating_and_karyotype_fusion/07_analyze_chr24_25_landscape.R"
  $PYTHON "$CODE_ROOT/02_ltr_dating_and_karyotype_fusion/08_compute_draft_remaining_metrics.py"

  echo "[4/5] Running Stage 03-04 (SV curation, clean host enrichment, LOH & Rxy load)..."
  $PYTHON "$CODE_ROOT/03_sv_curation_and_enrichment/01_extract_pep_cds.py"
  "$BUILD_DIR/analyze_draft_sv_specific" "$RAW_INPUT_DIR/Sdav.gene.gff" "$RAW_INPUT_DIR/sdavPan.full.vcf.gz" "$PGCORE_ROOT/p0_endangerment/tables"
  $PYTHON "$CODE_ROOT/03_sv_curation_and_enrichment/03_analyze_ohnolog_retention.py"
  $RSCRIPT "$CODE_ROOT/04_cross_species_loh_and_load/01_analyze_ncd_loh.R"
  "$BUILD_DIR/analyze_vcf_load" "$RAW_INPUT_DIR/Sd_hapA.fasta.gz" "$RAW_INPUT_DIR/Sdav.gene.gff" "$RAW_INPUT_DIR/sdavPan.full.vcf.gz" "$PGCORE_ROOT/p0_endangerment/tables"
  $RSCRIPT "$CODE_ROOT/03_sv_curation_and_enrichment/04_analyze_te_clean_go_kegg_chr24_25.R"
  $RSCRIPT "$CODE_ROOT/04_cross_species_loh_and_load/03_summarize_vcf_and_functional.R"
fi

echo "[5/5] Generating publication figures (Fig. 1d, Figs. 2-6, Figs. S1-S5)..."
$RSCRIPT "$CODE_ROOT/05_publication_figures/01_plot_main_figures_2_to_6.R"
$RSCRIPT "$CODE_ROOT/05_publication_figures/02_plot_fig1d_and_supplementary_figures.R"
echo "All analyses and figures completed."
