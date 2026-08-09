####################################################################
# DEG + Pathway Enrichment Analysis Pipeline
# Comparisons: Viremic vs HIVneg | cART vs HIVneg | Viremic vs cART
#
# Structure kept close to the original script (no SQL projection here,
# see pipeline_projection_SQL.R for that part).
# Each comparison is written as its own self-contained block, in the
# same order as the original: DE analysis -> volcano plot ->
# pathway enrichment -> pathway plot.
#
# TO ADAPT before use:
#   - WORKING_DIR        : your working directory
#   - EXPR_FILE          : path to your expression Excel file
#   - group_info         : sample counts/order per group
#   - genes_to_annotate  : genes to label per comparison (per block)
#   - selected_pathways  : pathways to display per comparison (per block)
####################################################################

####################
## 1. SETUP
####################

# Working directory (set your own path here)
WORKING_DIR <- "path/to/your/working/directory"
setwd(WORKING_DIR)

# Expression data file (Excel), with a "TargetName" column of gene
# symbols and one column per sample
EXPR_FILE <- file.path(WORKING_DIR, "your_expression_data_file.xlsx")

# New dedicated folder for figures (created if it doesn't exist yet)
FIGURES_DIR <- file.path(WORKING_DIR, "Figures")
dir.create(FIGURES_DIR, showWarnings = FALSE)

save_plots <- TRUE

# NOTE ON A COMMON ggrepel/grid ERROR:
# "Error in grid.Call(C_convert, ...) : Viewport has zero dimension(s)"
# This happens when geom_text_repel() tries to compute label positions
# while the active plotting device (e.g. the RStudio "Plots" pane) is
# collapsed or too small. It is an environment/display issue, not a
# bug in the data or the code. To avoid it:
#   - enlarge the RStudio "Plots" pane before running the script, or
#   - run the script with the pane already at a reasonable size.
# As a safety net, ggsave() is called BEFORE print() below, so the
# figure is still saved to disk even if the on-screen preview fails.

# Check and install required packages
check_and_install <- function(packages) {
  for (pkg in packages) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
      message("Installing ", pkg, "...")
      install.packages(pkg, dependencies = TRUE)
    }
  }
}

# CRAN packages: data handling, Excel I/O, plotting
cran_packages <- c("dplyr", "tibble", "readxl", "openxlsx",
                    "ggplot2", "ggrepel", "scales")
check_and_install(cran_packages)

# Bioconductor packages: differential expression + pathway enrichment
# (ReactomePA removed: it was loaded in the original script but none
# of its functions were actually used)
bioc_packages <- c("limma", "org.Hs.eg.db", "reactome.db", "AnnotationDbi")
missing_bioc <- bioc_packages[!sapply(bioc_packages, requireNamespace, quietly = TRUE)]
if (length(missing_bioc) > 0) {
  if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
  BiocManager::install(missing_bioc)
}

library(dplyr)
library(tibble)
library(readxl)
library(openxlsx)
library(ggplot2)
library(ggrepel)
library(scales)
library(limma)
library(org.Hs.eg.db)
library(reactome.db)
library(AnnotationDbi)


####################
## 2. LOAD AND PREPARE EXPRESSION DATA
####################

expr_df <- readxl::read_excel(EXPR_FILE)

# Build a numeric gene x sample matrix (rows = genes, columns = samples).
# Assumes a "TargetName" column with gene symbols, all other columns
# being per-sample expression values (comma used as decimal separator).
expr_matrix <- expr_df %>%
  mutate(across(-TargetName, ~ as.numeric(gsub(",", ".", .)))) %>%
  as.data.frame() %>%
  `rownames<-`(.$TargetName) %>%
  dplyr::select(-TargetName) %>%
  as.matrix()

# Group label for each sample, in the same column order as expr_matrix
# -> adjust sample counts/order if your dataset changes
group_info <- factor(
  c(rep("HIVneg", 49), rep("Viremic", 79), rep("cART", 60)),
  levels = c("HIVneg", "Viremic", "cART")
)

# NOTE: the genes labeled on each volcano plot are comparison-specific
# (see "genes_to_annotate" defined inside each comparison block below).


####################
## 3. REACTOME PATHWAY INDEX (shared by all 3 comparisons)
####################

# Map gene symbols -> Entrez IDs. Computed once since it only depends
# on the genes present in expr_matrix, not on the comparison.
entrez_ids <- mapIds(
  org.Hs.eg.db,
  keys = rownames(expr_matrix),
  column = "ENTREZID",
  keytype = "SYMBOL",
  multiVals = "first"
)
entrez_ids <- entrez_ids[!is.na(entrez_ids)]
entrez_ids <- entrez_ids[!duplicated(entrez_ids)]

# Reactome pathway -> gene sets, restricted to genes present in our data
reactome_data <- as.list(reactome.db::reactomePATHID2EXTID)
reactome_pathways <- reactome_data[sapply(reactome_data, function(x) any(x %in% entrez_ids))]
pathway_index <- limma::ids2indices(reactome_pathways, entrez_ids)
reactome_names <- as.list(reactome.db::reactomePATHID2NAME)


####################################################################
## 4. COMPARISON 1: Viremic vs HIVneg
####################################################################

## 4.1 Differential expression -----------------------------------------

keep_samples <- group_info %in% c("Viremic", "HIVneg")
expr_filtered <- expr_matrix[, keep_samples]
group_filtered <- droplevels(group_info[keep_samples])

design <- model.matrix(~0 + group_filtered)
colnames(design) <- make.names(levels(group_filtered))

# Positive logFC = higher in Viremic
contrast <- makeContrasts(Viremic - HIVneg, levels = design)

fit <- lmFit(expr_filtered, design)
fit2 <- contrasts.fit(fit, contrast)
fit2 <- eBayes(fit2, robust = TRUE)

deg_results <- topTable(fit2, coef = 1, number = Inf) %>%
  tibble::rownames_to_column("Gene") %>%
  mutate(
    DE = case_when(
      logFC > 0.5 & adj.P.Val < 0.05 ~ "UP (Viremic > HIVneg)",
      logFC < -0.5 & adj.P.Val < 0.05 ~ "DOWN (Viremic < HIVneg)",
      TRUE ~ "Not Significant"
    )
  )

write.xlsx(deg_results,
           file = file.path(WORKING_DIR, "DEGs_results_Viremic_vs_HIVneg.xlsx"),
           asTable = TRUE)

cat("\n--- Differential expression: Viremic vs HIVneg ---\n")
cat("Significant genes (adj.P.Val < 0.05 & |logFC| > 0.5):",
    sum(deg_results$adj.P.Val < 0.05 & abs(deg_results$logFC) > 0.5), "\n")

## 4.2 Volcano plot -------------------------------------------------------

# Genes to label for this comparison
genes_to_annotate <- c(
  "TXNIP", "FCER2", "NFKBIA", "FCRL1", "JUN", "DUSP1", "FOS", "EGR1",
  "EIF2A", "CD8A", "TBX21", "CXCL9", "IRF1", "STAT1", "GBP1", "OAS1",
  "IFITM1", "MX1", "IFIT3", "IFI6", "ISG15",
  "IGHG1", "IGHG3", "IGHG4", "IGKC"
)

volcano_plot <- ggplot(deg_results, aes(x = logFC, y = -log10(adj.P.Val), color = DE)) +
  geom_point(size = 3, alpha = 0.6) +
  geom_text_repel(
    data = dplyr::filter(deg_results, Gene %in% genes_to_annotate),
    aes(label = Gene),
    color = "black", size = 4.5, fontface = "italic",
    box.padding = 0.6, point.padding = 0.3, max.overlaps = 20
  ) +
  scale_color_manual(
    values = c("UP (Viremic > HIVneg)" = "red",
               "DOWN (Viremic < HIVneg)" = "black",
               "Not Significant" = "grey80"),
    name = "Expression"
  ) +
  geom_vline(xintercept = c(-0.5, 0.5), linetype = "dotted", linewidth = 0.7) +
  geom_hline(yintercept = -log10(0.05), linetype = "dotted", linewidth = 0.7) +
  labs(
    title = "Differential Expression: Viremic vs. HIVneg",
    subtitle = "Red: Higher in Viremic | Black: Higher in HIVneg",
    x = expression(log[2]~"Fold Change (Viremic vs. HIVneg)"),
    y = expression(-log[10]~"Adjusted p-value")
  ) +
  theme_minimal(base_size = 14) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 18),
    plot.subtitle = element_text(hjust = 0.5, color = "grey40"),
    legend.position = "right",
    panel.grid.major = element_line(color = "grey90", linewidth = 0.2)
  )

if (save_plots) {
  ggsave(file.path(FIGURES_DIR, "Volcano_Viremic_vs_HIVneg.png"),
         volcano_plot, width = 12, height = 9, dpi = 300)
}

## 4.3 Pathway enrichment --------------------------------------------------

fry_result <- fry(
  expr_filtered,
  index = pathway_index,
  design = design,
  contrast = contrast[, 1]
)

pathway_results <- fry_result %>%
  as.data.frame() %>%
  tibble::rownames_to_column("Pathway_ID") %>%
  mutate(
    Pathway_name = unlist(reactome_names[Pathway_ID]),
    Regulation = case_when(
      Direction == "Up" ~ "Up in Viremic",
      Direction == "Down" ~ "Up in HIVneg",
      TRUE ~ "Mixed/Not significant"
    )
  ) %>%
  arrange(PValue) %>%
  dplyr::select(Pathway_ID, Pathway_name, NGenes, Direction, Regulation, PValue, FDR)

write.xlsx(pathway_results,
           file = file.path(WORKING_DIR, "fry_Reactome_pathway_results_Viremic_vs_HIVneg.xlsx"),
           asTable = TRUE)

cat("Significant pathways (FDR < 0.05):", sum(pathway_results$FDR < 0.05, na.rm = TRUE), "\n")

## 4.4 Pathway plot ---------------------------------------------------------

selected_pathways <- c(
  "OAS antiviral response",
  "Cell-extracellular matrix interactions",
  "ISG15 antiviral mechanism",
  "Antiviral mechanism by IFN-stimulated genes",
  "Activation of the AP-1 family of transcription factors",
  "Inflammasomes",
  "Signaling by the B Cell Receptor (BCR)",
  "Interleukin-2 signaling",
  "Interleukin-4 and Interleukin-13 signaling",
  "Regulation of IFNG signaling",
  "Regulation of IFNA/IFNB signaling"
)

plot_data <- pathway_results %>%
  mutate(
    Pathway_clean = gsub("^Homo sapiens: ", "", Pathway_name),
    NegLogFDR = -log10(FDR),
    Group = ifelse(Direction == "Up", "Viremic", "HIVneg"),
    PlotValue = ifelse(Group == "HIVneg", -NegLogFDR, NegLogFDR)
  ) %>%
  dplyr::filter(Pathway_clean %in% selected_pathways) %>%
  dplyr::select(Pathway_display = Pathway_clean, Group, NegLogFDR, PlotValue, NGenes, FDR) %>%
  arrange(PlotValue) %>%
  mutate(Pathway_display = factor(Pathway_display, levels = unique(Pathway_display)))

pathway_enrichment_plot <- ggplot(plot_data, aes(x = PlotValue, y = Pathway_display)) +
  geom_vline(xintercept = 0, color = "red", linetype = "dotted", linewidth = 1.2) +
  geom_hline(
    yintercept = seq(0.5, length(unique(plot_data$Pathway_display)) + 0.5, 1),
    color = "gray90", linewidth = 0.3, alpha = 0.7
  ) +
  geom_point(aes(fill = Group, size = NGenes), shape = 21, color = "white", stroke = 1.2, alpha = 0.9) +
  scale_fill_manual(
    name = "Group",
    values = c("Viremic" = "red", "HIVneg" = "black"),
    guide = guide_legend(override.aes = list(size = 5, shape = 21, color = "white", stroke = 1.2), order = 1)
  ) +
  scale_size_continuous(
    range = c(4, 10), name = "Gene Count",
    breaks = scales::pretty_breaks(n = 4),
    guide = guide_legend(override.aes = list(fill = "gray50", shape = 21, color = "white", stroke = 1.2), order = 2)
  ) +
  scale_x_continuous(
    name = expression(-log[10]("FDR")),
    breaks = scales::pretty_breaks(n = 8),
    labels = function(x) ifelse(x == 0, "0", sprintf("%.1f", abs(x))),
    expand = expansion(mult = 0.1)
  ) +
  scale_y_discrete(name = NULL, expand = expansion(add = 0.3)) +
  labs(
    title = "Pathway Enrichment Analysis: Viremic vs HIVneg Donors",
    subtitle = "Reactome pathways"
  ) +
  theme_minimal(base_size = 14) +
  theme(
    axis.text.y = element_text(size = 12, color = "black", face = "bold", hjust = 1),
    axis.text.x = element_text(size = 11, color = "black"),
    axis.title.x = element_text(size = 13, face = "bold", margin = margin(t = 10)),
    axis.line.x = element_line(color = "black", linewidth = 0.5),
    panel.grid.major.x = element_line(color = "gray90", linewidth = 0.3),
    panel.grid.minor.x = element_blank(),
    panel.grid.major.y = element_blank(),
    panel.grid.minor.y = element_blank(),
    panel.background = element_rect(fill = "white", color = NA),
    plot.background = element_rect(fill = "white", color = NA),
    plot.title = element_text(face = "bold", hjust = 0.5, size = 18, margin = margin(b = 8)),
    plot.subtitle = element_text(hjust = 0.5, size = 13, color = "gray40", margin = margin(b = 20)),
    legend.position = "right",
    legend.box = "vertical",
    legend.title = element_text(size = 12, face = "bold"),
    legend.text = element_text(size = 11),
    legend.key = element_rect(fill = "white"),
    legend.spacing = unit(0.5, "cm"),
    legend.box.spacing = unit(0.5, "cm"),
    plot.margin = margin(t = 20, r = 20, b = 20, l = 20)
  ) +
  coord_cartesian(
    clip = "off",
    ylim = c(0.5, length(unique(plot_data$Pathway_display)) + 0.2),
    xlim = c(min(plot_data$PlotValue) * 1.1, max(plot_data$PlotValue) * 1.1)
  )

if (save_plots) {
  ggsave(file.path(FIGURES_DIR, "Pathway_Enrichment_Viremic_vs_HIVneg.png"),
         pathway_enrichment_plot, width = 14, height = 10, dpi = 300, bg = "white")
}


####################################################################
## 5. COMPARISON 2: cART vs HIVneg
####################################################################

## 5.1 Differential expression -----------------------------------------

keep_samples <- group_info %in% c("cART", "HIVneg")
expr_filtered <- expr_matrix[, keep_samples]
group_filtered <- droplevels(group_info[keep_samples])

design <- model.matrix(~0 + group_filtered)
colnames(design) <- make.names(levels(group_filtered))

# Positive logFC = higher in cART
contrast <- makeContrasts(cART - HIVneg, levels = design)

fit <- lmFit(expr_filtered, design)
fit2 <- contrasts.fit(fit, contrast)
fit2 <- eBayes(fit2, robust = TRUE)

deg_results <- topTable(fit2, coef = 1, number = Inf) %>%
  tibble::rownames_to_column("Gene") %>%
  mutate(
    DE = case_when(
      logFC > 0.5 & adj.P.Val < 0.05 ~ "UP (cART > HIVneg)",
      logFC < -0.5 & adj.P.Val < 0.05 ~ "DOWN (cART < HIVneg)",
      TRUE ~ "Not Significant"
    )
  )

write.xlsx(deg_results,
           file = file.path(WORKING_DIR, "DEGs_results_cART_vs_HIVneg.xlsx"),
           asTable = TRUE)

cat("\n--- Differential expression: cART vs HIVneg ---\n")
cat("Significant genes (adj.P.Val < 0.05 & |logFC| > 0.5):",
    sum(deg_results$adj.P.Val < 0.05 & abs(deg_results$logFC) > 0.5), "\n")

## 5.2 Volcano plot -------------------------------------------------------

# Genes to label for this comparison
genes_to_annotate <- c(
  "IL4R", "H1-5", "H3C3", "H3C8", "CLU", "FOS", "IGHM", "FDCSP",
  "EGR1", "HLA-DQA2", "CR2", "ADAM15", "CD8A",
  "IGHG1", "IGHG2", "IGHG3", "IGHG4", "IGKC"
)

volcano_plot <- ggplot(deg_results, aes(x = logFC, y = -log10(adj.P.Val), color = DE)) +
  geom_point(size = 3, alpha = 0.6) +
  geom_text_repel(
    data = dplyr::filter(deg_results, Gene %in% genes_to_annotate),
    aes(label = Gene),
    color = "black", size = 4.5, fontface = "italic",
    box.padding = 0.6, point.padding = 0.3, max.overlaps = 20
  ) +
  scale_color_manual(
    values = c("UP (cART > HIVneg)" = "blue",
               "DOWN (cART < HIVneg)" = "black",
               "Not Significant" = "grey80"),
    name = "Expression"
  ) +
  geom_vline(xintercept = c(-0.5, 0.5), linetype = "dotted", linewidth = 0.7) +
  geom_hline(yintercept = -log10(0.05), linetype = "dotted", linewidth = 0.7) +
  labs(
    title = "Differential Expression: cART vs. HIVneg",
    subtitle = "Red: Higher in cART | Black: Higher in HIVneg",
    x = expression(log[2]~"Fold Change (cART vs. HIVneg)"),
    y = expression(-log[10]~"Adjusted p-value")
  ) +
  theme_minimal(base_size = 14) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 18),
    plot.subtitle = element_text(hjust = 0.5, color = "grey40"),
    legend.position = "right",
    panel.grid.major = element_line(color = "grey90", linewidth = 0.2)
  )

if (save_plots) {
  ggsave(file.path(FIGURES_DIR, "Volcano_cART_vs_HIVneg.png"),
         volcano_plot, width = 12, height = 9, dpi = 300)
}

## 5.3 Pathway enrichment --------------------------------------------------

fry_result <- fry(
  expr_filtered,
  index = pathway_index,
  design = design,
  contrast = contrast[, 1]
)

pathway_results <- fry_result %>%
  as.data.frame() %>%
  tibble::rownames_to_column("Pathway_ID") %>%
  mutate(
    Pathway_name = unlist(reactome_names[Pathway_ID]),
    Regulation = case_when(
      Direction == "Up" ~ "Up in cART",
      Direction == "Down" ~ "Up in HIVneg",
      TRUE ~ "Mixed/Not significant"
    )
  ) %>%
  arrange(PValue) %>%
  dplyr::select(Pathway_ID, Pathway_name, NGenes, Direction, Regulation, PValue, FDR)

write.xlsx(pathway_results,
           file = file.path(WORKING_DIR, "fry_Reactome_pathway_results_cART_vs_HIVneg.xlsx"),
           asTable = TRUE)

cat("Significant pathways (FDR < 0.05):", sum(pathway_results$FDR < 0.05, na.rm = TRUE), "\n")

## 5.4 Pathway plot ---------------------------------------------------------

selected_pathways <- c(
  "Eicosanoid ligand-binding receptors",
  "Interleukin-10 signaling",
  "RIP-mediated NFkB activation via ZBP1",
  "Eicosanoids",
  "Interleukin-12 signaling",
  "Interleukin-21 signaling",
  "O-linked glycosylation",
  "Oxidative Stress Induced Senescence",
  "Interleukin-4 and Interleukin-13 signaling",
  "Interleukin-1 signaling",
  "Sensing of DNA Double Strand Breaks"
)

plot_data <- pathway_results %>%
  mutate(
    Pathway_clean = gsub("^Homo sapiens: ", "", Pathway_name),
    NegLogFDR = -log10(FDR),
    Group = ifelse(Direction == "Up", "cART", "HIVneg"),
    PlotValue = ifelse(Group == "HIVneg", -NegLogFDR, NegLogFDR)
  ) %>%
  dplyr::filter(Pathway_clean %in% selected_pathways) %>%
  dplyr::select(Pathway_display = Pathway_clean, Group, NegLogFDR, PlotValue, NGenes, FDR) %>%
  arrange(PlotValue) %>%
  mutate(Pathway_display = factor(Pathway_display, levels = unique(Pathway_display)))

pathway_enrichment_plot <- ggplot(plot_data, aes(x = PlotValue, y = Pathway_display)) +
  geom_vline(xintercept = 0, color = "red", linetype = "dotted", linewidth = 1.2) +
  geom_hline(
    yintercept = seq(0.5, length(unique(plot_data$Pathway_display)) + 0.5, 1),
    color = "gray90", linewidth = 0.3, alpha = 0.7
  ) +
  geom_point(aes(fill = Group, size = NGenes), shape = 21, color = "white", stroke = 1.2, alpha = 0.9) +
  scale_fill_manual(
    name = "Group",
    values = c("cART" = "blue", "HIVneg" = "black"),
    guide = guide_legend(override.aes = list(size = 5, shape = 21, color = "white", stroke = 1.2), order = 1)
  ) +
  scale_size_continuous(
    range = c(4, 10), name = "Gene Count",
    breaks = scales::pretty_breaks(n = 4),
    guide = guide_legend(override.aes = list(fill = "gray50", shape = 21, color = "white", stroke = 1.2), order = 2)
  ) +
  scale_x_continuous(
    name = expression(-log[10]("FDR")),
    breaks = scales::pretty_breaks(n = 8),
    labels = function(x) ifelse(x == 0, "0", sprintf("%.1f", abs(x))),
    expand = expansion(mult = 0.1)
  ) +
  scale_y_discrete(name = NULL, expand = expansion(add = 0.3)) +
  labs(
    title = "Pathway Enrichment Analysis: cART vs HIVneg Donors",
    subtitle = "Reactome pathways"
  ) +
  theme_minimal(base_size = 14) +
  theme(
    axis.text.y = element_text(size = 12, color = "black", face = "bold", hjust = 1),
    axis.text.x = element_text(size = 11, color = "black"),
    axis.title.x = element_text(size = 13, face = "bold", margin = margin(t = 10)),
    axis.line.x = element_line(color = "black", linewidth = 0.5),
    panel.grid.major.x = element_line(color = "gray90", linewidth = 0.3),
    panel.grid.minor.x = element_blank(),
    panel.grid.major.y = element_blank(),
    panel.grid.minor.y = element_blank(),
    panel.background = element_rect(fill = "white", color = NA),
    plot.background = element_rect(fill = "white", color = NA),
    plot.title = element_text(face = "bold", hjust = 0.5, size = 18, margin = margin(b = 8)),
    plot.subtitle = element_text(hjust = 0.5, size = 13, color = "gray40", margin = margin(b = 20)),
    legend.position = "right",
    legend.box = "vertical",
    legend.title = element_text(size = 12, face = "bold"),
    legend.text = element_text(size = 11),
    legend.key = element_rect(fill = "white"),
    legend.spacing = unit(0.5, "cm"),
    legend.box.spacing = unit(0.5, "cm"),
    plot.margin = margin(t = 20, r = 20, b = 20, l = 20)
  ) +
  coord_cartesian(
    clip = "off",
    ylim = c(0.5, length(unique(plot_data$Pathway_display)) + 0.2),
    xlim = c(min(plot_data$PlotValue) * 1.1, max(plot_data$PlotValue) * 1.1)
  )

if (save_plots) {
  ggsave(file.path(FIGURES_DIR, "Pathway_Enrichment_cART_vs_HIVneg.png"),
         pathway_enrichment_plot, width = 14, height = 10, dpi = 300, bg = "white")
}


####################################################################
## 6. COMPARISON 3: Viremic vs cART
####################################################################

## 6.1 Differential expression -----------------------------------------

keep_samples <- group_info %in% c("Viremic", "cART")
expr_filtered <- expr_matrix[, keep_samples]
group_filtered <- droplevels(group_info[keep_samples])

design <- model.matrix(~0 + group_filtered)
colnames(design) <- make.names(levels(group_filtered))

# Positive logFC = higher in Viremic
contrast <- makeContrasts(Viremic - cART, levels = design)

fit <- lmFit(expr_filtered, design)
fit2 <- contrasts.fit(fit, contrast)
fit2 <- eBayes(fit2, robust = TRUE)

deg_results <- topTable(fit2, coef = 1, number = Inf) %>%
  tibble::rownames_to_column("Gene") %>%
  mutate(
    DE = case_when(
      logFC > 0.5 & adj.P.Val < 0.05 ~ "UP (Viremic > cART)",
      logFC < -0.5 & adj.P.Val < 0.05 ~ "DOWN (Viremic < cART)",
      TRUE ~ "Not Significant"
    )
  )

write.xlsx(deg_results,
           file = file.path(WORKING_DIR, "DEGs_results_Viremic_vs_cART.xlsx"),
           asTable = TRUE)

cat("\n--- Differential expression: Viremic vs cART ---\n")
cat("Significant genes (adj.P.Val < 0.05 & |logFC| > 0.5):",
    sum(deg_results$adj.P.Val < 0.05 & abs(deg_results$logFC) > 0.5), "\n")

## 6.2 Volcano plot -------------------------------------------------------

# Genes to label for this comparison
genes_to_annotate <- c(
  "TXNIP", "RGS5", "STAB1", "SUPT7L", "C7", "RNASE1", "CCL21", "HMGB1",
  "IRF1", "H1-4", "H1-2", "STAT1", "IFI44", "MX1", "CXCL9", "IFI6",
  "ISG15", "IFITM1", "IFIT3", "GBP1"
)

volcano_plot <- ggplot(deg_results, aes(x = logFC, y = -log10(adj.P.Val), color = DE)) +
  geom_point(size = 3, alpha = 0.6) +
  geom_text_repel(
    data = dplyr::filter(deg_results, Gene %in% genes_to_annotate),
    aes(label = Gene),
    color = "black", size = 4.5, fontface = "italic",
    box.padding = 0.6, point.padding = 0.3, max.overlaps = 20
  ) +
  scale_color_manual(
    values = c("UP (Viremic > cART)" = "red",
               "DOWN (Viremic < cART)" = "blue",
               "Not Significant" = "grey80"),
    name = "Expression"
  ) +
  geom_vline(xintercept = c(-0.5, 0.5), linetype = "dotted", linewidth = 0.7) +
  geom_hline(yintercept = -log10(0.05), linetype = "dotted", linewidth = 0.7) +
  labs(
    title = "Differential Expression: Viremic vs. cART",
    subtitle = "Red: Higher in Viremic | Black: Higher in cART",
    x = expression(log[2]~"Fold Change (Viremic vs. cART)"),
    y = expression(-log[10]~"Adjusted p-value")
  ) +
  theme_minimal(base_size = 14) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 18),
    plot.subtitle = element_text(hjust = 0.5, color = "grey40"),
    legend.position = "right",
    panel.grid.major = element_line(color = "grey90", linewidth = 0.2)
  )

if (save_plots) {
  ggsave(file.path(FIGURES_DIR, "Volcano_Viremic_vs_cART.png"),
         volcano_plot, width = 12, height = 9, dpi = 300)
}

## 6.3 Pathway enrichment --------------------------------------------------

fry_result <- fry(
  expr_filtered,
  index = pathway_index,
  design = design,
  contrast = contrast[, 1]
)

pathway_results <- fry_result %>%
  as.data.frame() %>%
  tibble::rownames_to_column("Pathway_ID") %>%
  mutate(
    Pathway_name = unlist(reactome_names[Pathway_ID]),
    Regulation = case_when(
      Direction == "Up" ~ "Up in Viremic",
      Direction == "Down" ~ "Up in cART",
      TRUE ~ "Mixed/Not significant"
    )
  ) %>%
  arrange(PValue) %>%
  dplyr::select(Pathway_ID, Pathway_name, NGenes, Direction, Regulation, PValue, FDR)

write.xlsx(pathway_results,
           file = file.path(WORKING_DIR, "fry_Reactome_pathway_results_Viremic_vs_cART.xlsx"),
           asTable = TRUE)

cat("Significant pathways (FDR < 0.05):", sum(pathway_results$FDR < 0.05, na.rm = TRUE), "\n")

## 6.4 Pathway plot ---------------------------------------------------------

selected_pathways <- c(
  "Eicosanoid ligand-binding receptors",
  "Eicosanoids",
  "Arachidonic acid metabolism",
  "Regulation of IFNA/IFNB signaling",
  "GPCR ligand binding",
  "Diseases associated with glycosaminoglycan metabolism",
  "Signaling by WNT",
  "Transcriptional regulation of granulopoiesis",
  "Antigen processing-Cross presentation",
  "Apoptosis induced DNA fragmentation",
  "Interleukin-18 signaling",
  "Degradation of the extracellular matrix",
  "Glycosaminoglycan metabolism"
)

plot_data <- pathway_results %>%
  mutate(
    Pathway_clean = gsub("^Homo sapiens: ", "", Pathway_name),
    NegLogFDR = -log10(FDR),
    Group = ifelse(Direction == "Up", "Viremic", "cART"),
    PlotValue = ifelse(Group == "cART", -NegLogFDR, NegLogFDR)
  ) %>%
  filter(Pathway_clean %in% selected_pathways) %>%
  dplyr::select(Pathway_display = Pathway_clean, Group, NegLogFDR, PlotValue, NGenes, FDR) %>%
  arrange(PlotValue) %>%
  mutate(Pathway_display = factor(Pathway_display, levels = unique(Pathway_display)))

pathway_enrichment_plot <- ggplot(plot_data, aes(x = PlotValue, y = Pathway_display)) +
  geom_vline(xintercept = 0, color = "red", linetype = "dotted", linewidth = 1.2) +
  geom_hline(
    yintercept = seq(0.5, length(unique(plot_data$Pathway_display)) + 0.5, 1),
    color = "gray90", linewidth = 0.3, alpha = 0.7
  ) +
  geom_point(aes(fill = Group, size = NGenes), shape = 21, color = "white", stroke = 1.2, alpha = 0.9) +
  scale_fill_manual(
    name = "Group",
    values = c("Viremic" = "red", "cART" = "blue"),
    guide = guide_legend(override.aes = list(size = 5, shape = 21, color = "white", stroke = 1.2), order = 1)
  ) +
  scale_size_continuous(
    range = c(4, 10), name = "Gene Count",
    breaks = scales::pretty_breaks(n = 4),
    guide = guide_legend(override.aes = list(fill = "gray50", shape = 21, color = "white", stroke = 1.2), order = 2)
  ) +
  scale_x_continuous(
    name = expression(-log[10]("FDR")),
    breaks = scales::pretty_breaks(n = 8),
    labels = function(x) ifelse(x == 0, "0", sprintf("%.1f", abs(x))),
    expand = expansion(mult = 0.1)
  ) +
  scale_y_discrete(name = NULL, expand = expansion(add = 0.3)) +
  labs(
    title = "Pathway Enrichment Analysis: Viremic vs cART Donors",
    subtitle = "Reactome pathways"
  ) +
  theme_minimal(base_size = 14) +
  theme(
    axis.text.y = element_text(size = 12, color = "black", face = "bold", hjust = 1),
    axis.text.x = element_text(size = 11, color = "black"),
    axis.title.x = element_text(size = 13, face = "bold", margin = margin(t = 10)),
    axis.line.x = element_line(color = "black", linewidth = 0.5),
    panel.grid.major.x = element_line(color = "gray90", linewidth = 0.3),
    panel.grid.minor.x = element_blank(),
    panel.grid.major.y = element_blank(),
    panel.grid.minor.y = element_blank(),
    panel.background = element_rect(fill = "white", color = NA),
    plot.background = element_rect(fill = "white", color = NA),
    plot.title = element_text(face = "bold", hjust = 0.5, size = 18, margin = margin(b = 8)),
    plot.subtitle = element_text(hjust = 0.5, size = 13, color = "gray40", margin = margin(b = 20)),
    legend.position = "right",
    legend.box = "vertical",
    legend.title = element_text(size = 12, face = "bold"),
    legend.text = element_text(size = 11),
    legend.key = element_rect(fill = "white"),
    legend.spacing = unit(0.5, "cm"),
    legend.box.spacing = unit(0.5, "cm"),
    plot.margin = margin(t = 20, r = 20, b = 20, l = 20)
  ) +
  coord_cartesian(
    clip = "off",
    ylim = c(0.5, length(unique(plot_data$Pathway_display)) + 0.2),
    xlim = c(min(plot_data$PlotValue) * 1.1, max(plot_data$PlotValue) * 1.1)
  )

if (save_plots) {
  ggsave(file.path(FIGURES_DIR, "Pathway_Enrichment_Viremic_vs_cART.png"),
         pathway_enrichment_plot, width = 14, height = 10, dpi = 300, bg = "white")
}


####################
## 7. DONE
####################

cat("\n", strrep("=", 60), "\n", sep = "")
cat("ANALYSIS COMPLETE\n")
cat("Excel files saved in:", WORKING_DIR, "\n")
cat("Figures saved in:", FIGURES_DIR, "\n")
cat(strrep("=", 60), "\n", sep = "")
