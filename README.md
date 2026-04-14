# scRNA-seq Analysis Code — Tcf21 KO vs Ctrl Kidney

This repository contains the R analysis code accompanying the manuscript:

> **Transcription factor 21 deletion from podocyte precursors as a model for congenital nephrotic syndrome**
> Vidhi Dalal, Yalu Zhou, Dilip K. Deb, Benjamin R. Thomson, Jonathan Nelson, Grace Ledogar, Sol Misener, Hiroshi Maekawa, Anthony Chang, Eunah Chung, Joo-Seop Park, Susan E. Quaggin
> American Journal of Physiology-Renal Physiology, 2026 — DOI: https://doi.org/10.5281/zenodo.19581609

---

## Repository Contents

| File | Description |
|------|-------------|
| `Kidney_Tcf21_Pax8_KO_vs_WT_scRNAseq.R` | Preprocessing pipeline: loads raw Cell Ranger output, QC filtering, doublet removal, integration, clustering, and cell type annotation. Run this script first to generate the Seurat object required by the other two scripts. |
| `Analysis_VD_Tcf21KO_for_manuscript.R` | Main analysis script: differential expression, module scores, and all figure generation (Figures 2–5, Supplemental Figures 1–5). |
| `CellChat_tcf_WT_vs_KO.R` | Cell-cell communication analysis using CellChat; Ctrl vs KO comparison (Supplemental Figure 6). |

---

## System Requirements

- R version ≥ 4.1
- The following R packages are required:

**CRAN packages:**
`Seurat`, `patchwork`, `tidyr`, `tidyverse`, `dplyr`, `ggplot2`, `cowplot`, `RColorBrewer`, `pheatmap`, `ggbreak`, `scales`, `circlize`

**Bioconductor packages:**
`ComplexHeatmap`, `SingleCellExperiment`, `scDblFinder`

**GitHub packages:**
`CellChat` — https://github.com/jinworks/CellChat
`scProportionTest` — https://github.com/rpolicastro/scProportionTest
`presto` — https://github.com/immunogenomics/presto

---

## Input Data

Raw FASTQ files and Cell Ranger count matrices for all four samples are available on GEO (accession: [to be added]).

| GEO sample | Genotype | Files |
|------------|----------|-------|
| Ctrl_Cre_neg | Tcf21 fl/fl, Pax8 WT/WT (Cre negative) | `Ctrl_Cre_neg_I1_001.fastq.gz`, `Ctrl_Cre_neg_I2_001.fastq.gz`, `Ctrl_Cre_neg_R1_001.fastq.gz`, `Ctrl_Cre_neg_R2_001.fastq.gz` |
| Ctrl_Cre_pos | Tcf21 WT/fl, Pax8 WT/Cre (Cre positive control) | `Ctrl_Cre_pos_I1_001.fastq.gz`, `Ctrl_Cre_pos_I2_001.fastq.gz`, `Ctrl_Cre_pos_R1_001.fastq.gz`, `Ctrl_Cre_pos_R2_001.fastq.gz` |
| Tcf21_KO_Rep1 | Tcf21 fl/fl, Pax8 WT/Cre | `Tcf21_KO_Rep1_I1_001.fastq.gz`, `Tcf21_KO_Rep1_I2_001.fastq.gz`, `Tcf21_KO_Rep1_R1_001.fastq.gz`, `Tcf21_KO_Rep1_R2_001.fastq.gz` |
| Tcf21_KO_Rep2 | Tcf21 fl/fl, Pax8 WT/Cre | `Tcf21_KO_Rep2_I1_001.fastq.gz`, `Tcf21_KO_Rep2_I2_001.fastq.gz`, `Tcf21_KO_Rep2_R1_001.fastq.gz`, `Tcf21_KO_Rep2_R2_001.fastq.gz` |

After running Cell Ranger on the FASTQ files, place the output count matrix folders under `./raw_data/` as follows:

```
raw_data/
  Ctrl_Cre_neg/     # barcodes.tsv.gz, features.tsv.gz, matrix.mtx.gz
  Ctrl_Cre_pos/
  Tcf21_KO_Rep1/
  Tcf21_KO_Rep2/
```

The following additional input files are included in this repository:

| File | Description |
|------|-------------|
| `G1_to_S.txt` | Gene list for G1-to-S cell cycle module score |
| `G2_to_M.txt` | Gene list for G2-to-M cell cycle module score |
| `DN_Podo_PEA.csv` | Pathway enrichment results — downregulated podocyte genes |
| `UP_Podo_PEA.csv` | Pathway enrichment results — upregulated podocyte genes |
| `PEC0_PEA.csv` | Pathway enrichment results — PEC subcluster 0 markers |
| `PEC3_PEA.csv` | Pathway enrichment results — PEC subcluster 3 markers |
| `newTAL_UP_PEA.csv` | Pathway enrichment results — upregulated genes in new TAL cluster |

---

## Usage

1. Download or clone this repository.
2. Download the count matrices from GEO and place them under `./raw_data/` as shown above.
3. Run `Kidney_Tcf21_Pax8_KO_vs_WT_scRNAseq.R` in R or RStudio to generate `Kidney_Tcf21_KO_vs_WT_Seurat.rds`.
4. Run `Analysis_VD_Tcf21KO_for_manuscript.R` for differential expression and figure generation. If your input files are in a different folder, update the `data_dir` variable at the top of the script.
5. Run `CellChat_tcf_WT_vs_KO.R` for cell-cell communication analysis.

---

## Reproducibility

All scripts use `set.seed(42)` to ensure that stochastic steps (UMAP layout, graph-based clustering) produce consistent results across runs. Count matrices were processed using Cell Ranger v7.1.0.

---

## Contact

For questions regarding the code, please contact Vidhi Dalal at vdalal@luriechildrens.org.
