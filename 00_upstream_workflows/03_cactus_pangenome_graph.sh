#!/usr/bin/env bash
# ==============================================================================
# Upstream Workflow Template 03: 16-Haplotype Pangenome Graph Construction
# ==============================================================================
# Status: DOCUMENTED UPSTREAM WORKFLOW TEMPLATE (pseudocode for Materials & Methods)
#         Produces the exact graph inputs consumed by `01_pangenome_graph/`.
#
# Purpose:
#   Constructs the 16-haplotype reference-free variation graph and multi-sample
#   VCF using `cactus-pangenome` across four tetraploid Schizothorax individuals:
#     - SdYA1 (S. davidi, Ya'an; Sd_hapA [backbone], Sd_hapB, Sd_hapC, Sd_hapD)
#     - Sd25  (S. davidi, published assembly; Sd25_hap1..Sd25_hap4)
#     - Sc    (S. curvilabiatus, 4n = 98; Sc_Hap1..Sc_Hap4)
#     - Sn    (S. nukiangensis, 4n = 100 ancestral outgroup; Sn_hapA..Sn_hapD)
#
#   Outputs (`sdavPan.full.gfa.gz`, `sdavPan.full.vcf.gz`, `minigraph.split.log`,
#   and `refgaps.bed.gz`) feed directly into `01_pangenome_graph/01_run_pgcore_pipeline.sh`
#   and all downstream Results Sections 2, 3, and 5 analyses.
#
# Manuscript Mapping:
#   Results Sections 2, 3, and 5; Figs. 2, 3, 5, S1, S2, S4; Tables S1-S4, S6, S11.
#
# Software Versions:
#   - Cactus / cactus-pangenome (Minigraph-Cactus pipeline)
# ==============================================================================
set -euo pipefail

CORES="${CORES:-64}"
JOBSTORE="${JOBSTORE:-./cactus_jobstore}"
OUT_DIR="${OUT_DIR:-./out_dir}"
OUT_NAME="${OUT_NAME:-sdavPan}"
SEQFILE="${SEQFILE:-./sdav_16haps.seqfile}"

mkdir -p "$OUT_DIR"

# ------------------------------------------------------------------------------
# Step 1: Prepare the 16-haplotype seqfile (sample_name <TAB> path/to/haplotype.fa.gz)
# ------------------------------------------------------------------------------
# Chromosome-resolved Sd_hapA serves as the primary linear reference backbone (--reference Sd_hapA).
cat > "$SEQFILE" <<'EOF'
Sd_hapA	<path/to/SdYA1_hapA.chr.fa.gz>
Sd_hapB	<path/to/SdYA1_hapB.chr.fa.gz>
Sd_hapC	<path/to/SdYA1_hapC.chr.fa.gz>
Sd_hapD	<path/to/SdYA1_hapD.chr.fa.gz>
Sd25_hap1	<path/to/Sd25_hap1.chr.fa.gz>
Sd25_hap2	<path/to/Sd25_hap2.chr.fa.gz>
Sd25_hap3	<path/to/Sd25_hap3.chr.fa.gz>
Sd25_hap4	<path/to/Sd25_hap4.chr.fa.gz>
Sc_Hap1	<path/to/Sc_Hap1.chr.fa.gz>
Sc_Hap2	<path/to/Sc_Hap2.chr.fa.gz>
Sc_Hap3	<path/to/Sc_Hap3.chr.fa.gz>
Sc_Hap4	<path/to/Sc_Hap4.chr.fa.gz>
Sn_hapA	<path/to/Sn_hapA.chr.fa.gz>
Sn_hapB	<path/to/Sn_hapB.chr.fa.gz>
Sn_hapC	<path/to/Sn_hapC.chr.fa.gz>
Sn_hapD	<path/to/Sn_hapD.chr.fa.gz>
EOF

# ------------------------------------------------------------------------------
# Step 2: Run cactus-pangenome (Minigraph-Cactus variation graph + VCF pipeline)
# ------------------------------------------------------------------------------
# Generates:
#   - $OUT_DIR/${OUT_NAME}.full.gfa.gz   (3.29 Gb graph: 138,743,719 nodes; 191,652,625 edges)
#   - $OUT_DIR/${OUT_NAME}.full.vcf.gz   (24,952,051 raw multiallelic graph VCF records)
#   - $OUT_DIR/${OUT_NAME}.stats/minigraph.split.log  (uniqueness uf scores for chr24/25)
#   - $OUT_DIR/${OUT_NAME}.stats/refgaps.bed.gz       (reference assembly gap mask)
cactus-pangenome \
  "$JOBSTORE" \
  "$SEQFILE" \
  --outDir "$OUT_DIR" \
  --outName "$OUT_NAME" \
  --reference Sd_hapA \
  --vcf \
  --giraffe \
  --gfa full \
  --gbz \
  --chrom-vg \
  --maxCores "$CORES"
