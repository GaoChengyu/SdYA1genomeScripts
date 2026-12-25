#!/usr/bin/env bash
# ==============================================================================
# Upstream Workflow Template 05: Synteny, Telomere Scan, Functional Annotation,
#                                and PSMC Detailed Parameters
# ==============================================================================
# Purpose:
#   Archives the exact software commands and parameter settings omitted from the
#   concise Materials and Methods text for:
#     1) Genome synteny visualization (GenomeSyn2; Fig. 2A)
#     2) Telomeric repeat scanning (canonical vertebrate TTAGGG arrays)
#     3) Protein-coding gene functional annotation (eggNOG-mapper v2, E-value <= 1e-3)
#     4) Wild population GATK diploid calling (-ploidy 2) on 98 separated
#        pseudochromosomes and PSMC coalescent demographic reconstruction
#        (31 chromosomes chr1A-chr8C totaling 1.47 Gb under a 1.50-Gb cap;
#        100-kb window 30% minimum callability mask; g = 4 yr; mu = 1e-8/gen)
# ==============================================================================
set -euo pipefail

THREADS="${THREADS:-32}"
REF_FA="${REF_FA:-<path/to/SdYA1.98chrom.fa>}"
PEP_FA="${PEP_FA:-<path/to/SdYA1.proteins.fa>}"
COHORT_VCF="${COHORT_VCF:-<path/to/cohort.resolved.vcf.gz>}"
OUT_DIR="${OUT_DIR:-./05_detailed_params_out}"

mkdir -p "$OUT_DIR"/{synteny,telomere,annotation,psmc/{masks,psmcfa,psmc}}

# ------------------------------------------------------------------------------
# 1. Pairwise genome synteny (GenomeSyn2; Fig. 2A)
# ------------------------------------------------------------------------------
# Compare the four phased haplotypes of SdYA1 against Schizothorax macropogon
# and the outgroup Poropuntius huangchuchieni.
# GenomeSyn2 -g1 <hapA.fa> -g2 <S_macropogon.fa> -o "$OUT_DIR/synteny/hapA_vs_Smac"

# ------------------------------------------------------------------------------
# 2. Telomeric repeat identification (custom scan for canonical TTAGGG motif)
# ------------------------------------------------------------------------------
# Scans chromosome ends for canonical vertebrate telomeric repeat arrays
# (TTAGGG / CCCTAA, >= 50 consecutive or high-density terminal copies).
python3 - << 'PYEOF' "$REF_FA" "$OUT_DIR/telomere/telomere_scan.tsv"
import sys, re

ref_fa, out_tsv = sys.argv[1], sys.argv[2]
# Template scanner: counts TTAGGG / CCCTAA repeats in terminal 50-kb windows
# Run on the assembled 98 pseudochromosomes (SdYA1).
PYEOF

# ------------------------------------------------------------------------------
# 3. Functional annotation of predicted proteins (eggNOG-mapper v2, E-value <= 1e-3)
# ------------------------------------------------------------------------------
# Assigns functional annotations across NR, UniProt, Pfam, GO, and KEGG
# using eggNOG-mapper v2 (Cantalapiedra et al., 2021) with E-value <= 1e-3.
emapper.py \
  -i "$PEP_FA" \
  -o SdYA1_eggnog \
  --output_dir "$OUT_DIR/annotation" \
  -m diamond \
  --evalue 1e-3 \
  --cpu "$THREADS"

# ------------------------------------------------------------------------------
# 4. PSMC demographic reconstruction (exact parameters from 15_psmc/psmc.summary.json)
# ------------------------------------------------------------------------------
# Chromosome selection rule:
#   Chromosomes were added sequentially in numerical order up to max_bp = 1.50 Gb,
#   retaining 31 chromosomes (chr1A-chr8C; total 1,467,070,086 bp = 1.47 Gb),
#   which balances computational tractability while excluding fused chr24/chr25.
PSMC_CHROMS="chr1A,chr1B,chr1C,chr1D,chr2A,chr2B,chr2C,chr2D,chr3A,chr3B,chr3C,chr3D,chr4A,chr4B,chr4C,chr4D,chr5A,chr5B,chr5C,chr5D,chr6A,chr6B,chr6C,chr6D,chr7A,chr7B,chr7C,chr7D,chr8A,chr8B,chr8C"

bcftools view \
  -r "$PSMC_CHROMS" \
  -v snps -m2 -M2 \
  -Oz -o "$OUT_DIR/psmc/psmc.vcf.gz" \
  "$COHORT_VCF"
bcftools index -t "$OUT_DIR/psmc/psmc.vcf.gz"

# Masking rule (mask_call_rate = 0.30):
#   Non-overlapping 100-kb windows with per-sample genotype call rate < 30%
#   are written to <sample>.mask.bed and masked as 'N' via bcftools consensus.
#   (Masked window fraction: 15.3%-26.0% in 13 Fujiang fish; 67.5%-73.7% in 7 Pingtong fish.)
# Scaling parameters:
#   generation_time_years = 4.0; mutation_rate_per_gen = 1e-8; psmc_iteration = 20
SAMPLES=(
  2lfy-1 2lfy-2 2lfy-3 2lfy-4 2lfy-5 2lfy-6 2lfy-7 2lfy-8 2lfy-9 2lfy-10 2lfy-11 2lfy-12 2lfy-13
  LFY-1 LFY-2 LFY-3 LFY-4 LFY-5 LFY-6 LFY-7
)

for sample in "${SAMPLES[@]}"; do
  bcftools consensus \
    -s "$sample" -I -M N \
    -f "$OUT_DIR/psmc/psmc.ref.fa" \
    -m "$OUT_DIR/psmc/masks/${sample}.mask.bed" \
    "$OUT_DIR/psmc/psmc.vcf.gz" \
    | fq2psmcfa -q20 - > "$OUT_DIR/psmc/psmcfa/${sample}.psmcfa"

  psmc -N25 -t15 -r5 -p "4+25*2+4+6" \
    -o "$OUT_DIR/psmc/psmc/${sample}.psmc" \
    "$OUT_DIR/psmc/psmcfa/${sample}.psmcfa"
done
