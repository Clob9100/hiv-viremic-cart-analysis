# Viremic vs cART vs HIVneg — Spatial Transcriptomics Analysis Pipelines

R pipelines for the analysis of GeoMx DSP spatial transcriptomics data
comparing three donor groups — **Viremic**, **cART**, and **HIVneg** — through
dimensionality reduction, differential gene expression, and Reactome
pathway enrichment.

## Table of contents

- [Overview](#overview)
- [Repository structure](#repository-structure)
- [Requirements](#requirements)
- [Input data](#input-data)
- [Usage](#usage)
- [Outputs](#outputs)
- [Notes](#notes)

## Overview

This repository contains two independent, self-contained pipelines:

1. **`pipeline_projection_SQL.R`** — dimensionality reduction of samples
   using an SQL (supervised) projection, visualized as a 2D scatter plot
   with convex hulls per donor group.
2. **`pipeline_DEG_pathway_analysis.R`** — differential gene expression
   analysis (`limma`) and Reactome pathway enrichment (`limma::fry`) run
   for all three pairwise group comparisons:
   - Viremic vs HIVneg
   - cART vs HIVneg
   - Viremic vs cART

   Each comparison produces a volcano plot (with a curated set of labeled
   genes) and a pathway enrichment dot plot (with a curated set of
   displayed pathways).

## Repository structure

```
.
├── README.md
├── pipeline_projection_SQL.R
└── pipeline_DEG_pathway_analysis.R
```

Running the scripts additionally creates, inside your chosen working
directory:

```
<working_directory>/
├── DEGs_results_<comparison>.xlsx
├── fry_Reactome_pathway_results_<comparison>.xlsx
├── plot.png
└── Figures/
    ├── Volcano_<comparison>.png
    └── Pathway_Enrichment_<comparison>.png
```

## Requirements

- R ≥ 4.0

**CRAN packages**
```r
install.packages(c("dplyr", "tibble", "readxl", "openxlsx", "ggplot2",
                    "ggrepel", "ggforce", "scales", "concaveman"))
```

**Bioconductor packages**
```r
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install(c("limma", "org.Hs.eg.db", "reactome.db", "AnnotationDbi"))
```

**GitHub package** (used only by `pipeline_projection_SQL.R`)
```r
devtools::install_github("jbodelet/SQL/sql")
```

Both scripts check for and install any missing package automatically on
first run, so a manual install isn't strictly required.

## Input data

| Script | Expected input |
|---|---|
| `pipeline_projection_SQL.R` | Excel file with a `Group` column (`HIVneg`, `Viremic`, `cART`) and numeric feature columns. |
| `pipeline_DEG_pathway_analysis.R` | Excel file with a `TargetName` column (gene symbols) and one column per sample (expression values; comma used as decimal separator). |

## Usage

1. Open the script you want to run.
2. Edit the **`TO ADAPT`** section at the top of the file: working
   directory and input file path.
3. For `pipeline_DEG_pathway_analysis.R`, also check/update:
   - `group_info` — sample counts and order per group, must match the
     column order of the expression matrix
   - `genes_to_annotate` — genes labeled on each comparison's volcano
     plot (defined per comparison block)
   - `selected_pathways` — pathways shown on each comparison's
     enrichment dot plot (defined per comparison block)
4. Run the script top to bottom. Excel tables are written to the working
   directory; figures are saved to a `Figures/` subfolder (created
   automatically).

## Outputs

**`pipeline_projection_SQL.R`**

| File | Description |
|---|---|
| `plot.png` | 2D scatter plot of the SQL projection, with convex hulls per donor group |

**`pipeline_DEG_pathway_analysis.R`**, generated for each of the 3 comparisons

| File | Description |
|---|---|
| `DEGs_results_<comparison>.xlsx` | Full differential expression table (logFC, p-values, adjusted p-values) |
| `fry_Reactome_pathway_results_<comparison>.xlsx` | Full Reactome pathway enrichment table (`limma::fry` results) |
| `Figures/Volcano_<comparison>.png` | Volcano plot with labeled genes of interest |
| `Figures/Pathway_Enrichment_<comparison>.png` | Dot plot of selected enriched pathways |

## Notes

- Color conventions are consistent across all figures: **Viremic = red**,
  **cART = blue**, **HIVneg = black**.
- If a `geom_text_repel` viewport error occurs when previewing a plot
  interactively, this is a display/RStudio pane sizing issue, not a data
  or code problem — figures are saved to disk via `ggsave()` regardless.
