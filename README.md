# Viremic vs cART vs HIVneg — Analysis Pipelines

R scripts for the analysis of GeoMx spatial transcriptomics data comparing
three donor groups: **Viremic**, **cART**, and **HIVneg**.

## Contents

| Script | Description |
|---|---|
| `pipeline_projection_SQL.R` | Dimensionality reduction (SQL projection) and visualization of the three donor groups, with convex hulls per group. |
| `pipeline_DEG_pathway_analysis.R` | Differential gene expression (limma) and Reactome pathway enrichment (`limma::fry`) for all three pairwise comparisons: Viremic vs HIVneg, cART vs HIVneg, and Viremic vs cART. Produces volcano plots and pathway enrichment dot plots for each comparison. |

## Requirements

- R (≥ 4.0 recommended)
- CRAN packages: `dplyr`, `tibble`, `readxl`, `openxlsx`, `ggplot2`,
  `ggrepel`, `ggforce`, `scales`, `concaveman`
- Bioconductor packages: `limma`, `org.Hs.eg.db`, `reactome.db`, `AnnotationDbi`
- The [`SQL`](https://github.com/jbodelet/SQL) package (installed from GitHub via `devtools`), used only by `pipeline_projection_SQL.R`

Both scripts install any missing package automatically on first run.

## Input data

- `pipeline_projection_SQL.R` expects an Excel file with a `Group` column
  (values: `HIVneg`, `Viremic`, `cART`) and numeric feature columns.
- `pipeline_DEG_pathway_analysis.R` expects an Excel file with a
  `TargetName` column (gene symbols) and one column per sample
  (expression values, comma as decimal separator).

## Usage

1. Open the script you want to run.
2. Edit the **"TO ADAPT"** section at the top: working directory, input
   file path, and (for the DEG/pathway script) sample counts per group.
3. For the DEG/pathway script, also check the comparison-specific blocks:
   `genes_to_annotate` (volcano plot labels) and `selected_pathways`
   (pathway plot entries) can be adjusted per comparison.
4. Run the script. Excel result tables are written to the working
   directory; figures are saved to a `Figures/` subfolder.

## Outputs

**`pipeline_projection_SQL.R`**
- `plot.png` — scatter plot with convex hulls per group

**`pipeline_DEG_pathway_analysis.R`**, for each comparison:
- `DEGs_results_<comparison>.xlsx` — full differential expression table
- `fry_Reactome_pathway_results_<comparison>.xlsx` — full pathway enrichment table
- `Figures/Volcano_<comparison>.png`
- `Figures/Pathway_Enrichment_<comparison>.png`
