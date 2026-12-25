#!/usr/bin/env bash
# ==============================================================================
# Upstream Workflow Template 02: Hi-C Scaffolding to 98 Pseudomolecules (ALLHiC)
# ==============================================================================
# Status: DOCUMENTED UPSTREAM WORKFLOW TEMPLATE (pseudocode for Materials & Methods)
#         Requires assembled contigs and raw Hi-C paired-end reads.
#
# Purpose:
#   Aligns Hi-C paired-end reads to haplotype-resolved primary/phased contigs
#   using BWA-MEM (v0.7.17) and clusters, orders, and orients contigs into
#   k = 98 autotetraploid chromosome groups (25 + 25 + 24 + 24; 4n = 98) using
#   ALLHiC (v0.9.8), followed by Juicebox / manual Hi-C contact-map review
#   yielding the final SdYA1 3.80 Gb chromosome-level assembly (99.51% anchored).
#
# Manuscript Mapping:
#   Results Section 1, Fig. 1b-c, and Table 1.
#
# Software Versions:
#   - BWA-MEM v0.7.17 (https://github.com/lh3/bwa)
#   - SAMtools (for BAM sorting and indexing)
#   - ALLHiC v0.9.8
# ==============================================================================
set -euo pipefail

THREADS="${THREADS:-64}"
WORK_DIR="${WORK_DIR:-./02_allhic_scaffolding}"
CONTIG_FA="${CONTIG_FA:-<path/to/SdYA1.phased_contigs.fa>}"
HIC_R1="${HIC_R1:-<path/to/hic_R1.clean.fq.gz>}"
HIC_R2="${HIC_R2:-<path/to/hic_R2.clean.fq.gz>}"
ENZYME="${ENZYME:-GATC}"                 # Restriction motif (e.g., DpnII/MboI: GATC, HindIII: AAGCTT)
ALLELE_TABLE="${ALLELE_TABLE:-<path/to/Allele.ctg.table>}" # Homologous/allelic contig table for polyploid pruning
N_GROUPS=98                              # Target autotetraploid karyotype count (4n = 98)

mkdir -p "$WORK_DIR" && cd "$WORK_DIR"
ln -sf "$CONTIG_FA" draft.asm.fa

# ------------------------------------------------------------------------------
# Step 1: Index contigs & align Hi-C reads with BWA-MEM (v0.7.17)
# ------------------------------------------------------------------------------
bwa index draft.asm.fa
samtools faidx draft.asm.fa

# Align Hi-C read pairs without pairing rescue (-5SP is recommended for Hi-C)
bwa mem -5SP -t "$THREADS" draft.asm.fa "$HIC_R1" "$HIC_R2" \
  | samtools view -@ "$THREADS" -bS - > hic_raw.bam

# Preprocess aligned BAM for ALLHiC (filter unmapped/low-quality & restriction sites)
PreprocessSAMs.pl hic_raw.bam draft.asm.fa "$ENZYME"
filterBAM_forHiC.pl hic_raw.REduced.paired_only.bam hic_clean.sam
samtools view -@ "$THREADS" -bt draft.asm.fa.fai hic_clean.sam > hic_clean.bam

# ------------------------------------------------------------------------------
# Step 2: Polyploid allelic pruning & partitioning into 98 chromosome groups (ALLHiC v0.9.8)
# ------------------------------------------------------------------------------
# Prune cross-allelic Hi-C signals between the four autotetraploid haplotypes
ALLHiC_prune -i "$ALLELE_TABLE" -b hic_clean.bam -r draft.asm.fa

# Cluster and partition contigs into N_GROUPS = 98 pseudochromosome groups
ALLHiC_partition -b prun.bam -r draft.asm.fa -e "$ENZYME" -k "$N_GROUPS"

# Extract inter-contig Hi-C link counts & optimize contig ordering/orientation
allhic extract prun.bam draft.asm.fa --RE "$ENZYME"
for i in $(seq 1 "$N_GROUPS"); do
  allhic optimize "prun.counts_${ENZYME}.${N_GROUPS}g${i}.txt" prun.clm
done

# Build initial chromosome-scale FASTA & AGP prior to manual Hi-C contact curation
ALLHiC_build draft.asm.fa
# Note: Post-ALLHiC contact-map visualization and manual misjoin/orientation
# inspection were performed to produce the final curated 98-chromosome assembly
# (HIC.review.genome.chr.only.fa; Sd_hapA..Sd_hapD).
