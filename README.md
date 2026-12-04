# Comparing gene PAV methods in *Brassica napus* (pilot analysis)

This was a pilot comparison of gene presence-absence variation (PAV) called with orthogroup-based analysis (OrthoFinder) and with graph pangenomes (Minigraph and PGGB). It uses five *Brassica napus* genome assemblies, and its results were used for a project report.

> **Status:** this was a pilot analysis, and the repository is kept as a record of the work behind the report. The full analysis for the manuscript is maintained separately. That analysis adds Minigraph-Cactus, restricts the gene set to the a55015 gene models, and validates calls with synteny-constrained protein alignment.

## Overview

| Item | Details |
|---|---|
| Accessions | a55015, Bristol, DSV-1, DSV-2, ERA3543 (Crucifer Genome Initiative) |
| Annotation | MAKER2 gene models for each accession |
| PAV methods | OrthoFinder orthogroups; Minigraph (reference-based graph); PGGB (reference-free graph) |
| Comparison | Core and variable gene calls, and pairwise PAV concordance between methods |
| Compute | Pawsey Setonix (work partition). OrthoFinder ran on UWA Kaya because of Setonix file-count and memory limits. |

## Workflow

1. **Assembly statistics:** assembly-stats v1.0.1.
   ```bash
   assembly-stats -t *_Genome.fasta > assembly_statistics.txt
   ```
2. **Orthogroups:** OrthoFinder v3.1.3 on proteins of at least 30 aa (`orthofinder/orthofinder_run.sh`). Orthogroup PAV and gene-count tables are built from `Orthogroups.tsv`.
3. **Graph pangenomes:**
   - **Minigraph** v0.21-r606: incremental graph construction, assemblies mapped back to the graph, and gene PAV from segment coverage with Gaftools (`graph_pangenomes/minigraph_pipeline.qmd`).
   - **PGGB** v0.7.5 (`-s 10000 -p 95 -n 16`): gene PAV with `odgi pav -B 0.8` (`graph_pangenomes/pggb_run.sh`).
4. **Combined table:** the per-method PAV tables are merged into a single gene × accession matrix (`pav_tables/build_gene_pav_master_table.py`).
5. **Comparison plots:** core-gene overlap and PAV concordance between methods (`plots/`).

## Repository structure

| Path | Description |
|---|---|
| `orthofinder/orthofinder_run.sh` | OrthoFinder Slurm job (`-t 48 -a 12`) |
| `orthofinder/make_prefixed_orthogroup_pav.py` | Renames genes to `accession\|gene` and builds an orthogroup-level PAV matrix |
| `orthofinder/make_orthogroup_count_matrices.py` | Gene-count (copy-number) matrices per orthogroup |
| `orthofinder/make_a55015_orthogroup_count_table.py` | Orthogroup count table anchored on a55015 genes |
| `graph_pangenomes/minigraph_pipeline.qmd` | Step-by-step Minigraph pipeline: contig renaming, graph construction, mapping, segment and gene PAV, and sanity checks |
| `graph_pangenomes/pggb_run.sh` | PGGB graph construction, gene BED files and ODGI PAV |
| `pav_tables/build_gene_pav_master_table.py` | Merges the Minigraph, PGGB and OrthoFinder PAV tables into `master_pav_matrix.tsv` |
| `plots/plot_core_call_overlap.R` | Overlap of core-gene calls between methods |
| `plots/plot_pav_method_concordance.R` | Pairwise PAV concordance heatmaps |

## Software

assembly-stats 1.0.1 · OrthoFinder 3.1.3 · Minigraph 0.21-r606 · Gaftools 1.3.1 · bedtools 2.30.0 · PGGB 0.7.5 (Singularity) · ODGI · samtools 1.15 · Python 3 (pandas) · R (tidyverse, cowplot)

## Notes

- **Paths:** scripts use paths from the original working directories. `build_gene_pav_master_table.py` expects `data/mitch_pav_tables/`, and the R scripts read `work/orthofinder_plots/new_master_PAV.csv`. Adjust these paths before rerunning.
- **Data:** genome assemblies, annotations and intermediate tables are not included.
