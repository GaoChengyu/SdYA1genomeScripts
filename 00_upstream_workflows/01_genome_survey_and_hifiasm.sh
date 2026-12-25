#!/usr/bin/env bash
# ==============================================================================
# Upstream Workflow Template 01: K-mer Genome Survey & Haplotype-Resolved Assembly
# ==============================================================================
# Status: DOCUMENTED UPSTREAM WORKFLOW TEMPLATE (pseudocode for Materials & Methods)
#         Requires raw sequencing reads (MGI short reads, PacBio HiFi, and
#         Hi-C paired-end reads; no ONT reads used) not bundled in this table release.
#
# Purpose:
#   1) Perform 19-mer frequency profiling using Jellyfish (v2.2.10) to confirm the
#      autotetraploid (4n) peak structure (1x, 2x, dominant 4x peak; Fig. 1A);
#   2) Estimate genome size, heterozygosity, and repeat content using GCE
#      (v1.0.2) and GenomeScope (v2.0, tetraploid mode -p 4);
#   3) Assemble initial haplotype-resolved contigs using Hifiasm (v0.19.9-r616)
#      with default parameters integrating PacBio HiFi and Hi-C paired-end reads.
#
# Manuscript Mapping:
#   Results Section 1, Fig. 1A, and Table 1.
#
# Software Versions:
#   - Jellyfish v2.2.10
#   - GCE v1.0.2
#   - GenomeScope v2.0
#   - Hifiasm v0.19.9-r616
# ==============================================================================
set -euo pipefail

# --- Configurable input read paths (replace placeholders before execution) -----
THREADS="${THREADS:-64}"
WORK_DIR="${WORK_DIR:-./01_assembly}"
MGI_R1="${MGI_R1:-<path/to/mgi_R1.clean.fq.gz>}"
MGI_R2="${MGI_R2:-<path/to/mgi_R2.clean.fq.gz>}"
HIFI_READS="${HIFI_READS:-<path/to/pacbio_hifi.reads.fq.gz>}"
HIC_R1="${HIC_R1:-<path/to/hic_R1.clean.fq.gz>}"
HIC_R2="${HIC_R2:-<path/to/hic_R2.clean.fq.gz>}"

mkdir -p "$WORK_DIR"/{01_kmer_survey,02_hifiasm}

# ------------------------------------------------------------------------------
# Step 1: 19-mer frequency counting (Jellyfish v2.2.10)
# ------------------------------------------------------------------------------
jellyfish count \
  -C -m 19 -s 20G -t "$THREADS" \
  <(gzip -dc "$MGI_R1") \
  <(gzip -dc "$MGI_R2") \
  -o "$WORK_DIR/01_kmer_survey/mer19.jf"

jellyfish histo -t "$THREADS" \
  "$WORK_DIR/01_kmer_survey/mer19.jf" \
  > "$WORK_DIR/01_kmer_survey/mer19.histo"

# ------------------------------------------------------------------------------
# Step 2: Genome size & heterozygosity estimation (GCE v1.0.2 & GenomeScope v2.0)
# ------------------------------------------------------------------------------
gce \
  -f "$WORK_DIR/01_kmer_survey/mer19.histo" \
  -g "<MGI_TOTAL_BASES>" \
  -H 1 \
  -m 1 \
  > "$WORK_DIR/01_kmer_survey/gce_estimate.log"

genomescope2 \
  -i "$WORK_DIR/01_kmer_survey/mer19.histo" \
  -o "$WORK_DIR/01_kmer_survey/genomescope2_p4" \
  -k 19 -p 4

# ------------------------------------------------------------------------------
# Step 3: Haplotype-resolved contig assembly (Hifiasm v0.19.9-r616)
# ------------------------------------------------------------------------------
# Default HiFi + Hi-C phasing (no ONT ultra-long reads used)
hifiasm \
  -t "$THREADS" \
  -o "$WORK_DIR/02_hifiasm/SdYA1.asm" \
  --h1 "$HIC_R1" \
  --h2 "$HIC_R2" \
  "$HIFI_READS"

# Convert haplotype-resolved assembly GFA graphs to FASTA for Hi-C scaffolding
for gfa in "$WORK_DIR"/02_hifiasm/SdYA1.asm*.p_ctg.gfa; do
  [ -e "$gfa" ] || continue
  awk '/^S/{print ">"$2"\n"$3}' "$gfa" > "${gfa%.gfa}.fa"
done
