#!/usr/bin/env bash
# ==============================================================================
# Script 01: Core 16-Haplotype Pangenome Graph Processing Pipeline (pgcore)
# ==============================================================================
# Purpose:
#   Executes downstream pgcore analyses on the Minigraph-Cactus variation graph
#   (sdavPan.full.gfa.gz across 16 phased haplotypes: Sc_Hap1-4, Sd25_hap1-4,
#   Sd_hapA-D, and Sn_hapA-D). Steps include metadata construction, contig path
#   renaming, graph node-mask scanning, exact rarefaction growth estimation,
#   within-individual non-core diversity (NCD) calculation, genomic feature
#   annotation, window merging, and Spearman/covariate correlation testing.
#
# Manuscript Mapping:
#   Results Section 3 (graph architecture & core composition), Fig. 3a,
#   Fig. S1c-d, and Table S1.
#
# Environment Variables (optional overrides):
#   PANGENOME_WORKDIR : Working root containing out_dir/sdavPan.full.gfa.gz
#   PGCORE_ROOT       : Output directory (default: $PANGENOME_WORKDIR/pgcore_out)
#   PGCORE_BIN        : Path to compiled pgcore executable
#   PGCORE_FIG_DIR    : Directory containing baseline pgcore R plotting scripts
#
# Usage:
#   bash 01_run_pgcore_pipeline.sh [step ...]
# ==============================================================================

set -euo pipefail

ROOT="${PANGENOME_WORKDIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)}"
cd "$ROOT"

PG="${PGCORE_BIN:-pgcore}"
FIG="${PGCORE_FIG_DIR:-$ROOT/pgcore_dev/figures}"
OUT="${PGCORE_ROOT:-$ROOT/pgcore_out}"
GFA=out_dir/sdavPan.full.gfa.gz
RENAMED=out_dir/sdavPan.renamed.gfa.gz

mkdir -p "$OUT"/{meta,annotation,figures,export,supplementary,tables,scripts,stats}

steps=("$@")
if [ ${#steps[@]} -eq 0 ]; then
  steps=(meta rename scan growth ncd annotate merge corr export extras figures)
fi
want() { local s; for s in "${steps[@]}"; do [ "$s" = "$1" ] && return 0; done; return 1; }

# --------------------------------------------------------------------- meta --
if want meta; then
  cat > "$OUT/meta/samples.tsv" <<'EOF'
sample	individual
Sc_Hap1	Sc
Sc_Hap2	Sc
Sc_Hap3	Sc
Sc_Hap4	Sc
Sd25_hap1	Sd25
Sd25_hap2	Sd25
Sd25_hap3	Sd25
Sd25_hap4	Sd25
Sd_hapA	Sd
Sd_hapB	Sd
Sd_hapC	Sd
Sd_hapD	Sd
Sn_hapA	Sn
Sn_hapB	Sn
Sn_hapC	Sn
Sn_hapD	Sn
EOF
  python3 - "$OUT" <<'PY'
import sys, os
out = sys.argv[1]
rows = []
for i in range(1, 26):
    rows.append((f"chr{i}A", f"chr{i}"))
    rows.append((f"Sd#hap1#chr{i}", f"chr{i}"))
with open(os.path.join(out, "meta", "contig_alias.tsv"), "w") as fh:
    fh.write("source_contig\tgraph_contig\n")
    for a, b in rows:
        fh.write(f"{a}\t{b}\n")
PY
  python3 "$OUT/scripts/build_refcoverage.py"
fi

# --------------------------------------------------------------------- scan --
if want scan && [ ! -s "$OUT/scan/graph_stats.json" ]; then
  # requires the renamed GFA (step "rename") for per-contig path labels
  $PG scan --gfa "$RENAMED" -o "$OUT/scan" \
    --reference Sd_hapA --reference-hap 0 \
    --individuals "$OUT/meta/samples.tsv" \
    --core-frac 1.0 --soft-core-frac 0.9375 --private-max 1 \
    --core-scope contig \
    --bins 100000,1000000 --skip-rarefaction
fi

# ------------------------------------------------------------------- growth --
if want growth && [ ! -s "$OUT/scan/tables/growth.tsv" ]; then
  python3 "$OUT/scripts/growth_exact.py" --scan-dir "$OUT/scan" \
    --out "$OUT/scan/tables/growth.tsv" --mc 1000
fi

# ------------------------------------------------------------------- rename --
# W-line seqid is the *input* contig name; remap it to the reference chromosome
# assigned by cactus (meta/path_to_refchrom.tsv).  S/L lines are untouched.
if want rename && [ ! -s "$RENAMED" ]; then
  pigz -dc "$GFA" | awk -F'\t' -v mapfile="$OUT/meta/path_to_refchrom.tsv" '
    BEGIN{OFS="\t"; while((getline line < mapfile)>0){n=split(line,a,"\t"); if(n>=3) m[a[1]"|"a[2]]=a[3]}}
    $1=="W"{k=$2"|"$4; if(k in m) $4=m[k]; print; next}
    {print}' | pigz -p 8 > "$RENAMED"
fi

# ---------------------------------------------------------------------- ncd --
if want ncd && [ ! -s "$OUT/ncd/ncd_100000.tsv" ]; then
  $PG ncd --gfa "$RENAMED" --scan-dir "$OUT/scan" -o "$OUT/ncd" --bin 100000
fi

# ----------------------------------------------------------------- annotate --
if want annotate && [ ! -s "$OUT/annotation/annotation_windows.tsv" ]; then
  $PG annotate --windows "$OUT/scan/windows_100000.tsv" \
    -o "$OUT/annotation/annotation_windows.tsv" \
    --te-bed TE.merge.bed --te-class-level 2 --te-max-classes 15 \
    --gff Sdav.gene.gff --fasta Sd_hapA.fasta.gz \
    --refgap-bed out_dir/sdavPan.stats/refgaps.bed.gz \
    --contig-map "$OUT/meta/contig_alias.tsv"
fi

# --------------------------------------------------------------------- merge --
if want merge; then
  python3 "$OUT/scripts/merge_windows.py"
fi

# --------------------------------------------------------------------- corr --
if want corr; then
  $PG correlate --table "$OUT/annotation/windows_merged.tsv" -o "$OUT/stats" \
    --diversity ncd --features te_frac,gene_density,exon_frac,gc_frac \
    --covariates core_frac --filter "refgap_frac:<=:0.5" --min-windows 100
  $PG correlate --table "$OUT/annotation/windows_merged.tsv" \
    -o "$OUT/stats_sens_mhb5k" --diversity ncd \
    --features te_frac,gene_density,exon_frac,gc_frac --covariates core_frac \
    --filter "refgap_frac:<=:0.5" --filter "min_hap_bp:>=:5000" --min-windows 100
fi

# ------------------------------------------------------------------- export --
if want export; then
  $PG export --table "$OUT/annotation/windows_merged.tsv" \
    -o "$OUT/export/windows.tsv" --features te_frac,gene_frac,gc_frac
fi

# ------------------------------------------------------------------- extras --
if want extras; then
  python3 "$OUT/scripts/post_analysis.py"
  python3 "$OUT/scripts/gene_te_by_class.py"
  python3 "$OUT/scripts/chr_completeness.py" --gfa "$GFA" --scan-dir "$OUT/scan" \
    --reference Sd_hapA --contigs chr24,chr25 --outdir "$OUT/supplementary"
  python3 "$OUT/scripts/key_metrics.py"
fi

# ------------------------------------------------------------------ figures --
if want figures; then
  Rscript "$FIG/fig_composition.R" --data "$OUT/scan/tables" \
    --out "$OUT/figures/fig1_composition.pdf"
  Rscript "$FIG/fig_landscape.R" --windows "$OUT/scan/windows_100000.tsv" \
    --chromosomes "$OUT/scan/chromosomes.tsv" --out "$OUT/figures/fig2_landscape.pdf"
  Rscript "$FIG/fig_ncd.R" --ncd "$OUT/ncd/ncd_100000.tsv" \
    --analysis "$OUT/annotation/windows_merged.tsv" \
    --corr "$OUT/stats/correlation_results.tsv" --out "$OUT/figures/fig3_ncd.pdf"
  Rscript "$FIG/fig_binned.R" --data "$OUT/export" \
    --out "$OUT/figures/fig4_binned.pdf" --bins 10
  Rscript "$OUT/figures/fig5_region_summary.R" --data "$OUT" \
    --out "$OUT/figures/fig5_region_summary.pdf"
fi

echo "done: $OUT"
