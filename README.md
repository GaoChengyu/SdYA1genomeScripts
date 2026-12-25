# Public Analysis Code: Autotetraploid Pangenome Evolution and Endangerment Mechanisms of *Schizothorax davidi*

This directory provides the curated, fully documented analysis scripts accompanying the manuscript submitted to *Journal of Genetics and Genomics* (JGG). All personal filesystem paths have been replaced with portable environment variables (`PGCORE_ROOT`, `RAW_INPUT_DIR`, and `OUT_FIG_DIR`), and every module is organized to match the workflow of the five Results subsections, main figures (`Fig. 1D` and `Figs. 2–6`), supplementary figures (`Figs. S1–S8`), and supplementary tables (`Tables S1–S13`).

---

## 1. Directory Structure and Script Inventory

### `00_upstream_workflows/` — Upstream Assembly, Scaffolding, Graph Building & Resequencing Templates (`Methods`, `Results 1, 3, 4`)
> **Note:** Scripts in `00_upstream_workflows/` are documented workflow templates (pseudocode with `<path/to/...>` placeholders) recording exact upstream tools and software versions used prior to downstream graph/table analysis.

| File | Language | Software & Purpose |
| :--- | :--- | :--- |
| `01_genome_survey_and_hifiasm.sh` | Bash template | `Jellyfish` (v2.2.10, `k = 19`), `GCE` (v1.0.2), `GenomeScope` (v2.0, `-p 4`), and `Hifiasm` (v0.19.9-r616, default parameters integrating PacBio HiFi, ONT ultra-long, and Hi-C reads; `Fig. S1`, `Table S1`). |
| `02_allhic_scaffolding.sh` | Bash template | `BWA-MEM` (v0.7.17) Hi-C alignment + `ALLHiC` (v0.9.8) clustering, ordering, and orientation into `98` pseudomolecules. |
| `03_cactus_pangenome_graph.sh` | Bash template | `cactus-pangenome` graph and VCF construction across all `16` tetraploid haplotypes (`Sd_hapA..D`, `Sd25_hap1..4`, `Sc_Hap1..4`, `Sn_hapA..D`). |
| `04_wild_reseq_gatk_and_popgen.sh` | Bash template | `BWA-MEM` (v0.7.17) + `GATK` (v4.2.0) joint SNP calling and hard filtering (`13,616,513` SNPs across 20 wild fish) feeding `Result 4` (`Tables S1, S9–S11`; `Figs. S6–S7`). |

### `01_pangenome_graph/` — 16-Haplotype Variation Graph Processing (`Result 3`, `Fig. 3A–B`, `Fig. S3`, `Fig. S4A–B`, `Tables S4–S6`)
| File | Language | Description |
| :--- | :--- | :--- |
| `01_run_pgcore_pipeline.sh` | Bash | Master `pgcore` execution script (path renaming, node-mask scan, NCD, annotation, correlation). |
| `02_build_refcoverage.py` | Python | Parses `minigraph.split.log` to map contigs and track chromosome-level haplotype counts (`chr24`: 14/16, `chr25`: 10/16). |
| `03_growth_exact.py` | Python | Computes exact analytical hypergeometric rarefaction curves across $k = 1\dots16$ haplotypes (`Table S4`, `Fig. 3A`). |
| `04_merge_windows.py` | Python | Merges 100-kb compartment, annotation, and NCD window tables (`windows_merged.tsv`). |
| `05_chr_completeness.py` | Python | Re-classifies `chr24`/`chr25` relative to locally present haplotypes (`Fig. S3B`). |
| `06_post_analysis.py` | Python | Summarizes per-chromosome metrics, TE-family enrichment in core vs. variable windows, and individual NCD. |
| `07_gene_te_by_class.py` | Python | Intersects reference haplotype-A genes and TEs with pangenome compartments. |
| `08_per_chromosome_summary.py` | Python | Compiles consolidated per-chromosome summary table (`Table S4`). |
| `09_key_metrics.py` | Python | Aggregates headline graph metrics. |
| `10_sv_post.py` | Python | Summarizes `512,460` SVs, TE breakpoint enrichment, and high-impact gene counts (`Table S6`, `Fig. S4A`). |
| `11_sv_region_background.py` | Python | Calculates genomic exon/intron/promoter/intergenic base composition and SV depletion ratios (`Fig. S4B`). |
| `12_analyze_pangenome_masks.cpp` | C++17 | Computes the 16×16 Jaccard distance tree (`Fig. S3C`), private sequence contraction (`Fig. S3D`), and ancestral 4-copy dosage decay (`Fig. 3B`, `Table S5`). |

### `02_ltr_dating_and_karyotype_fusion/` — Intact LTR Dating & Unbalanced `chr24+chr25` Fusion (`Results 1–2`, `Fig. 1D`, `Fig. 2`, `Tables S2–S3`)
| File | Language | Description |
| :--- | :--- | :--- |
| `01_process_ltr_retriever_passlist.py` | Python | Recalibrates `9,300` native `LTR_retriever` intact elements across all 4 phased `SdYA1` haplotypes to the teleost rate (`3.5 × 10^-9 /site/yr`; `Fig. 1D`, `Table S2`). |
| `02_inspect_chr24_25_gfa.cpp` | C++17 | Audits `chr24`/`chr25` GFA walks and partitioning exclusion of `SdYA1` fused haplotypes (`uf < 2.0`). |
| `03_inspect_chr24_25_breakpoints.cpp` | C++17 | Pinpoints the exact `34.777 Mb` collinearity termination and `4.12 Mb` + `1.80 Mb` gaps (`Fig. 2B–C`, `Table S3`). |
| `04_inspect_chr24_2zone_sharing.cpp` | C++17 | Verifies sequence sharing across the transition zone and `44-kb` micro-island among the six fused haplotypes. |
| `05_analyze_chr24_25_vcf.cpp` | C++17 | Profiles per-100-kb VCF missingness and pairwise heterozygosity across `chr24` and `chr25`. |
| `06_inspect_chr24_vcf_lv_and_zones.cpp` | C++17 | Audits `chr24` VCF calls across nesting levels (`LV = 0..>=3`) and the 4 junction zones (`65,262` missing gap sites; `Table S3D`). |
| `07_analyze_chr24_25_landscape.R` | R | Computes 1-Mb satellite, `Ty3/Gypsy`, and SV density tracks along `chr24` and `chr25` (`Fig. 2D`). |
| `08_compute_draft_remaining_metrics.py` | Python | Quantifies 200-kb junction genes (`n = 4`) & TE (`69.30%`), `7,146`-window core-TE correlations (`Fig. S3A`), and `6.8-fold` CDS SV depletion (`Fig. S4B`). |

### `03_sv_curation_and_enrichment/` — TE-ORF Removal, Functional Enrichment & Ohnolog Copy Loss (`Results 3 & 5`, `Fig. 3D–F`, `Fig. 5D–F`, `Fig. S4C`, `Fig. S5A–D`, `Table S3E`, `Tables S7–S8`, `Table S13`)
| File | Language | Description |
| :--- | :--- | :--- |
| `01_extract_pep_cds.py` | Python | Reconstructs phase-aware CDS and peptide models for all `27,592` reference haplotype-A genes. |
| `02_analyze_draft_sv_specific.cpp` | C++17 | Extracts `109,896` unbiased biallelic SVs for AFS (`Fig. 3D`), `4,166` *S. davidi*-specific SVs (`Fig. S5B`, `Table S7`), and exon-breaking TE enrichment (`Fig. 3E`). |
| `03_analyze_ohnolog_retention.py` | Python | Quantifies tetraploid subgenome (`A–D`) KEGG orthology retention per gene. |
| `04_analyze_te_clean_go_kegg_chr24_25.R` | R | Removes `1,330` TE-ORF models (`Fig. S5A`) to retain `26,262` clean host genes; performs clean GO/KEGG enrichment (`Fig. 3F`, `Fig. S5C–D`, `Table S8`), trait module & ohnolog audits (`Fig. 5D–F`, `Table S13`), `104` hemizygous `chr24` gene audit (`Table S3E`), and `HapA` intact LTR vs. biallelic SV tests (`Fig. S4C`). |

### `04_cross_species_loh_and_load/` — Mosaic LOH, Homopolymer QC & Polarized $R_{xy}$ Load (`Result 5`, `Fig. 5A–D`, `Fig. S8A–C`, `Table S12`)
| File | Language | Description |
| :--- | :--- | :--- |
| `01_analyze_ncd_loh.R` | R | Evaluates clean `chr1–chr23` within-individual NCD (`Fig. S8A`), `>= 500-kb` runs, and *S. davidi*-specific LOH windows (`Fig. 5D`). |
| `02_analyze_vcf_load.cpp` | C++17 | Performs all 6 within-individual pairwise LOH comparisons across `12,193,295` sites (`Fig. 5A`), flags `3,217` `Sd25` 1-bp homopolymer artifacts (`Fig. S8C`), and computes *S. nukiangensis*-polarized $R_{xy}$ (`Fig. 5B`). |
| `03_summarize_vcf_and_functional.R` | R | Computes derived CDS+splice/intergenic SV Fisher tests (`Fig. 5C`), total `>= 500-kb` LOH spans (`Fig. S8B`), and `SdYA1` LOH vs. conserved low-diversity SV retention (`Fig. 5D`, `Table S12`). |

### `05_publication_figures/` — Reproducible Figure Generation (`Fig. 1D`, `Figs. 2–6`, `Figs. S3–S8`)
| File | Language | Description |
| :--- | :--- | :--- |
| `01_plot_main_figures_2_to_6.R` | R | Generates main publication figures `Fig. 2` through `Fig. 6` as editable vector `.pdf` and 300 dpi `.png`. |
| `02_plot_fig1d_and_supplementary_figures.R` | R | Generates wide-format `Fig. 1D` (`183 × 58 mm`) and `Supplementary Figs. S3–S8` (`Fig. S1` is plotted by `supplot/plot_figS1_19mer_survey.R`, and `Fig. S2` is provided in `supplot/Fig_S2.pdf`). |

---

## 2. Software Dependencies

- **Upstream Assembly & Resequencing**: `Jellyfish` (v2.2.10), `GCE` (v1.0.2), `GenomeScope` (v2.0), `Hifiasm` (v0.19.9-r616), `BWA-MEM` (v0.7.17), `ALLHiC` (v0.9.8), `SAMtools`, `cactus-pangenome`, `GATK` (v4.2.0), `BCFtools`, `PLINK`, `ADMIXTURE`, `KING`, `PSMC`, `SnpEff`
- **Compilers & Core Graph CLI**: `g++` or `clang++` (`-std=c++17`, `zlib`), `bash`, `pigz`, `LTR_retriever`, `pgcore`
- **Python (`>= 3.9`)**: `numpy` (required by `03_growth_exact.py` and `05_chr_completeness.py`; all other Python scripts use only the Python standard library)
- **R (`>= 4.3`)**: `data.table`, `ggplot2`, `patchwork`, `ggrepel`, `scales`, `ape`, `ggtree`, `ragg`

---

## 3. Quick Start

```bash
# Point PGCORE_ROOT to the workspace containing raw_inputs/, scan/, ncd/, sv/, annotation/, meta/
export PGCORE_ROOT=/path/to/pgcore_out

# 1. Verify compilation of all C++ modules
bash run_all.sh --compile-only

# 2. Regenerate all publication figures from processed tables
bash run_all.sh --figures-only

# 3. Execute full downstream analytical pipeline and plotting
bash run_all.sh
```

> **Note on Upstream Templates (`00_upstream_workflows/`)**: `00_upstream_workflows/01–04` provide documented bash pseudocode templates for raw-read assembly, Hi-C scaffolding, `cactus-pangenome`, and `GATK` (`v4.2.0`) cohort calling, whereas modules `01`–`05` and `run_all.sh` execute directly on the resulting pangenome GFA/VCF and summary tables (`Tables S1–S13`). All code in `05_publication_figures/` directly plots the final validated tables (`Tables S1–S13`).
