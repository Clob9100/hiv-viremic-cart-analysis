####################################################################
# SQL Projection Pipeline (dimensionality reduction)
# Comparison: Viremic vs cART vs HIVneg
#
# This script:
#   1. Installs/loads only the packages needed for the SQL projection
#      and its visualization
#   2. Loads data from an Excel file
#   3. Computes the SQL projection (factors 1 and 2)
#   4. Produces ONE final figure: scatter plot + convex hulls per
#      group, saved as a PNG
#
# TO ADAPT before use:
#   - INPUT_FILE  : path to the input Excel file
#   - OUTPUT_DIR  : folder where the figure should be saved
####################################################################

## ---- 1. Paths to adapt ---------------------------------------------

# Working directory
WORKING_DIR <- "C:/Users/clob9/Desktop/Academic/PhD/Spyro - CHUV/Viremic-Aviremic-Control-V2"
setwd(WORKING_DIR)

# Excel file containing the data (columns: metadata + numeric values)
# The script assumes the first 2 columns are metadata
# (e.g. sample ID, Group) and the rest are numeric variables.
INPUT_FILE <- file.path(WORKING_DIR, "projection_GeoMx batchcorrected-control_HIV_cART.xlsx")

# Folder where the final figure will be saved
OUTPUT_DIR <- WORKING_DIR
OUTPUT_FILE <- file.path(OUTPUT_DIR, "plot.png")


## ---- 2. Package installation / loading ------------------------------

# Helper function: installs a package if it is not already available
check_and_install <- function(packages) {
  for (pkg in packages) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
      message("Installing ", pkg, "...")
      install.packages(pkg, dependencies = TRUE)
    }
  }
}

# CRAN packages needed only for:
#   - data manipulation (dplyr)
#   - reading Excel files (openxlsx)
#   - visualization + hulls (ggplot2, ggrepel, ggforce, grid, concaveman)
required_packages <- c("dplyr", "openxlsx", "ggplot2",
                        "ggrepel", "ggforce", "concaveman")
check_and_install(required_packages)

# SQL package (projection method): only available on GitHub
if (!requireNamespace("sql", quietly = TRUE)) {
  if (!requireNamespace("devtools", quietly = TRUE)) {
    install.packages("devtools")
  }
  devtools::install_github("jbodelet/SQL/sql", force = TRUE)
}

library(dplyr)
library(openxlsx)
library(ggplot2)
library(ggrepel)
library(ggforce)
library(grid)
library(concaveman)
library(sql)


## ---- 3. Data loading --------------------------------------------------

data <- read.xlsx(INPUT_FILE)

cat("Data structure:\n")
str(data)
cat("\nNumber of samples:", nrow(data), "\n")
cat("Groups:", unique(data$Group), "\n")


## ---- 4. SQL projection -------------------------------------------------

# Assumes columns 1 and 2 are metadata (e.g. sample ID, Group)
# -> adjust if your data structure differs
numeric_data <- data.frame(lapply(data[, -c(1, 2)], as.numeric))
cell_data <- as.matrix(numeric_data)

set.seed(1234)  # reproducibility

# q = number of candidate latent variables, d = retained dimension
# -> adjust according to your dataset
sql_result <- SQL(cell_data, q = 10, d = 4)

if (is.null(sql_result$factor) || ncol(sql_result$factor) < 2) {
  stop("SQL projection did not return the expected factors.")
}

sql_factors <- sql_result$factor[, 1:2]
colnames(sql_factors) <- c("Factor1", "Factor2")


## ---- 5. Preparing data for the plot -------------------------------------

df <- data.frame(
  sql_factors,
  Group = recode_factor(data$Group,
                         "HIVneg"  = "HIVneg",
                         "Viremic" = "Viremic",
                         "cART"    = "cART")
)

df <- na.omit(df)  # drop rows with missing group

# Group colors (adjust if group names change)
group_colors <- c(
  "HIVneg"  = "#353839",
  "Viremic" = "#EE0000",
  "cART"    = "#3B4992"
)


## ---- 6. Final figure: scatter plot + convex hulls -----------------------

plot <- ggplot(df, aes(x = Factor1, y = Factor2, color = Group, fill = Group)) +
  geom_point(size = 5, shape = 21, stroke = 1.5, alpha = 0.9) +
  geom_mark_hull(aes(fill = Group), concavity = 4, expand = unit(2, "mm"), alpha = 0.1) +
  scale_color_manual(values = group_colors) +
  scale_fill_manual(values = group_colors) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray40", alpha = 0.7) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray40", alpha = 0.7) +
  labs(
    x = "Factor 1",
    y = "Factor 2",
    title = "SQL Dimensionality Reduction Projection",
    subtitle = "Visualization of HIVneg vs. Viremic vs. cART Groups",
    caption = paste0("Total samples: HIVneg n=", sum(df$Group == "HIVneg"),
                      " | Viremic n=", sum(df$Group == "Viremic"),
                      " | cART n=", sum(df$Group == "cART"))
  ) +
  theme_minimal(base_size = 14) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 20,
                               margin = ggplot2::margin(t = 0, r = 0, b = 10, l = 0)),
    plot.subtitle = element_text(hjust = 0.5, size = 14, color = "gray30"),
    plot.caption = element_text(hjust = 0.5, size = 12,
                                 margin = ggplot2::margin(t = 10, r = 0, b = 0, l = 0)),
    axis.title = element_text(face = "bold", size = 14),
    axis.text = element_text(size = 12),
    legend.title = element_text(face = "bold", size = 14),
    legend.text = element_text(size = 12),
    panel.grid.major = element_line(color = "grey90"),
    panel.grid.minor = element_blank(),
    panel.background = element_rect(fill = "white", color = NA),
    plot.background = element_rect(fill = "white", color = NA),
    legend.position = "right",
    legend.key = element_rect(fill = "white")
  ) +
  coord_fixed(ratio = 1)

print(plot)

ggsave(filename = OUTPUT_FILE, plot = plot, width = 10, height = 8, dpi = 300)
