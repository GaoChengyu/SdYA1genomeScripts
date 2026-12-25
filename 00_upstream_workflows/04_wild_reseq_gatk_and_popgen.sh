#!/usr/bin/env bash
# ==============================================================================
# Upstream Workflow Template 04: Wild Resequencing Alignment & GATK SNP Calling
# ==============================================================================
# Status: DOCUMENTED UPSTREAM WORKFLOW TEMPLATE (pseudocode for Materials & Methods)
#         Produces the 13,616,513 genome-wide SNPs and downstream summaries
#         archived in `03_Supplementary_Tables/TableS8-S10`.
#
# Purpose:
#   Maps paired-end Illumina resequencing reads from 20 wild Schizothorax davidi
#   individuals (13 Minjiang River: 2lfy-1..2lfy-13; 7 Jialing River: LFY-1..LFY-7)
#   to the 98-pseudomolecule reference assembly (SdYA1), calls variants per sample
#   and jointly via GATK (v4.2.0), and applies hard quality filters to yield high-
#   confidence SNPs for downstream population structure, demography, ROH, linkage
#   disequilibrium / recombination rate, and deleterious load analyses.
#
# Manuscript Mapping:
#   Results Section 4, Fig. 4, Fig. S3, Fig. S5a-b, and Tables S8-S10.
#
# Software Versions:
#   - BWA-MEM v0.7.17
#   - SAMtools & Picard / GATK v4.2.0
#   - VCFtools / BCFtools, PLINK, ADMIXTURE, KING, IQ-TREE, PSMC, SnpEff
# ==============================================================================
set -euo pipefail

THREADS="${THREADS:-32}"
REF_FA="${REF_FA:-<path/to/SdYA1.98chrom.fa>}"
FQ_DIR="${FQ_DIR:-<path/to/wild_reseq_clean_fastq>}"
OUT_DIR="${OUT_DIR:-./04_wild_population_snp}"

SAMPLES=(
  2lfy-1 2lfy-2 2lfy-3 2lfy-4 2lfy-5 2lfy-6 2lfy-7 2lfy-8 2lfy-9 2lfy-10 2lfy-11 2lfy-12 2lfy-13
  LFY-1 LFY-2 LFY-3 LFY-4 LFY-5 LFY-6 LFY-7
)

mkdir -p "$OUT_DIR"/{bam,gvcf,vcf,popgen}

# Prepare reference indexes required by BWA-MEM and GATK
bwa index "$REF_FA"
samtools faidx "$REF_FA"
gatk CreateSequenceDictionary -R "$REF_FA"

# ------------------------------------------------------------------------------
# Step 1: Read alignment (BWA-MEM v0.7.17), duplicate marking & per-sample HaplotypeCaller
# ------------------------------------------------------------------------------
for sample in "${SAMPLES[@]}"; do
  rg="@RG\tID:${sample}\tSM:${sample}\tPL:ILLUMINA"

  bwa mem -t "$THREADS" -M -R "$rg" \
    "$REF_FA" \
    "$FQ_DIR/${sample}_1.clean.fq.gz" \
    "$FQ_DIR/${sample}_2.clean.fq.gz" \
    | samtools sort -@ "$THREADS" -o "$OUT_DIR/bam/${sample}.sorted.bam" -

  gatk MarkDuplicates \
    -I "$OUT_DIR/bam/${sample}.sorted.bam" \
    -O "$OUT_DIR/bam/${sample}.dedup.bam" \
    -M "$OUT_DIR/bam/${sample}.metrics.txt" \
    --REMOVE_DUPLICATES false

  samtools index "$OUT_DIR/bam/${sample}.dedup.bam"

  # Emit per-sample GVCF in ERC mode (GATK v4.2.0)
  gatk --java-options "-Xmx16g" HaplotypeCaller \
    -R "$REF_FA" \
    -I "$OUT_DIR/bam/${sample}.dedup.bam" \
    -O "$OUT_DIR/gvcf/${sample}.g.vcf.gz" \
    -ERC GVCF \
    --native-pair-hmm-threads "$THREADS"
done

# ------------------------------------------------------------------------------
# Step 2: Joint genotyping & hard quality filtering (GATK v4.2.0)
# ------------------------------------------------------------------------------
GVCF_ARGS=()
for sample in "${SAMPLES[@]}"; do
  GVCF_ARGS+=(-V "$OUT_DIR/gvcf/${sample}.g.vcf.gz")
done

gatk --java-options "-Xmx32g" CombineGVCFs \
  -R "$REF_FA" \
  "${GVCF_ARGS[@]}" \
  -O "$OUT_DIR/gvcf/cohort_20ind.g.vcf.gz"

gatk --java-options "-Xmx32g" GenotypeGVCFs \
  -R "$REF_FA" \
  -V "$OUT_DIR/gvcf/cohort_20ind.g.vcf.gz" \
  -O "$OUT_DIR/vcf/cohort_20ind.raw.vcf.gz"

# Extract SNPs and apply GATK best-practice hard-filtering thresholds
gatk SelectVariants \
  -R "$REF_FA" \
  -V "$OUT_DIR/vcf/cohort_20ind.raw.vcf.gz" \
  --select-type-to-include SNP \
  -O "$OUT_DIR/vcf/cohort_20ind.raw_snps.vcf.gz"

gatk VariantFiltration \
  -R "$REF_FA" \
  -V "$OUT_DIR/vcf/cohort_20ind.raw_snps.vcf.gz" \
  -O "$OUT_DIR/vcf/cohort_20ind.filtered_snps.vcf.gz" \
  --filter-expression "QD < 2.0 || FS > 60.0 || MQ < 40.0 || MQRankSum < -12.5 || ReadPosRankSum < -8.0 || SOR > 3.0" \
  --filter-name "GATK_HARD_FILTER"

# Retain PASS biallelic high-confidence SNPs (13,616,513 SNPs across 20 wild fish)
bcftools view -f PASS -m2 -M2 -v snps \
  "$OUT_DIR/vcf/cohort_20ind.filtered_snps.vcf.gz" \
  -Oz -o "$OUT_DIR/vcf/cohort_20ind.pass_biallelic_snps.vcf.gz"
bcftools index -t "$OUT_DIR/vcf/cohort_20ind.pass_biallelic_snps.vcf.gz"

# ------------------------------------------------------------------------------
# Step 3: Downstream population genomics workflows (summarized in Tables S8-S10)
# ------------------------------------------------------------------------------
# 1) LD pruning & population structure (233,727 neutral SNPs for PCA;
#    31,665 LD-pruned SNPs for ADMIXTURE K=1..8; 139,895 SNPs for IQ-TREE ML phylogeny)
plink --vcf "$OUT_DIR/vcf/cohort_20ind.pass_biallelic_snps.vcf.gz" \
  --allow-extra-chr --double-id --indep-pairwise 50 10 0.2 \
  --out "$OUT_DIR/popgen/pruned"

for K in $(seq 1 8); do
  admixture --cv "$OUT_DIR/popgen/pruned.bed" "$K" -j"$THREADS"
done

# 2) Pairwise kinship across 190 pairs (KING)
king -b "$OUT_DIR/popgen/pruned.bed" --kinship --prefix "$OUT_DIR/popgen/wild20_king"

# 3) Coalescent demographic history (PSMC across 31 chromosomes; g = 4 yr, mu = 1e-8)
#    and runs of homozygosity (ROH >= 100 kb; 59,672 tracts; Tables S8)
# 4) Linkage disequilibrium decay & Sved recombination rate (25 chroms; 8.49M pairs; Table S9)
# 5) Coding variant effect annotation & Grantham >= 100 radical missense load (Table S10)
