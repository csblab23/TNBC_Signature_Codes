# =============================================================================
#      UpSet Analysis of Signature Overlap Across Scoring Methods
# =============================================================================
# Description:
# This script compares significant TNBC prognostic signatures identified
# using SingScore and ssGSEA for both event-free survival (EFS) and
# overall survival (OS).
#
# Signature overlap is visualized using an UpSet plot, and intersecting
# signatures are exported for downstream analyses.
#
# Workflow:
#   1. Load significant signatures
#   2. Construct UpSet matrix
#   3. Generate UpSet plot
#   4. Export overlapping signature lists
#
# Inputs:
#   - Significant signatures from SingScore and ssGSEA analyses
#
# Outputs:
#   - UpSet plot
#   - Overlapping signature tables
#
# Manuscript:
#   - Supplementary Figure S6D
#
# =============================================================================

library(tidyverse)
library(ComplexHeatmap)
library(grid)
library(ComplexHeatmap)


# Dataset paths
dataset_info <- list(
  SingScore_EFS = '5_significant_signatures_meta_FDR.csv',
  SingScore_OS = '2_significant_signatures_meta_FDR.csv',
  ssGSEA_EFS = "4_significant_signatures_meta_FDR.csv",
  ssGSEA_OS = '2_significant_signatures_meta_FDR.csv'
  
)

# Read in each dataset
SingScore_EFS <- read.csv(dataset_info$SingScore_EFS)
SingScore_EFS$Signature <- gsub("\\.", "-", SingScore_EFS$Signature)
SingScore_OS <- read.csv(dataset_info$SingScore_OS)
SingScore_OS$Signature <- gsub("\\.", "-", SingScore_OS$Signature)
ssGSEA_EFS <- read.csv(dataset_info$ssGSEA_EFS)
ssGSEA_EFS$Signature <- gsub("\\.", "-", ssGSEA_EFS$Signature)
ssGSEA_OS <- read.csv(dataset_info$ssGSEA_OS)
ssGSEA_OS$Signature <- gsub("\\.", "-", ssGSEA_OS$Signature)


# Assuming 'combine_list_up' is defined and clean_combine_list is created
clean_combine_list <- list("SingScore EFS"=SingScore_EFS$Signature,
                           "SingScore OS"=SingScore_OS$Signature,
                           "ssGSEA EFS"=ssGSEA_EFS$Signature,
                           "ssGSEA OS"=ssGSEA_OS$Signature)

# Loading required libraries
library(ComplexHeatmap)

# Create upset matrix
combine_upset_matrix <- list_to_matrix(clean_combine_list)
m = make_comb_mat(combine_upset_matrix)

# Define your intersection colors based on degree
deg <- comb_degree(m)
comb_col <- ifelse(deg >= 4, "#654321", "#B98663")

# Set size bar colors (one per dataset)
set_colors <- c(
  "ssGSEA EFS" = "#44948C",
  "SingScore EFS" = "#44948C",
  "ssGSEA OS" = "rosybrown",
  "SingScore OS" = "rosybrown"
)

# Top annotation with intersection-specific colors
top_anno <- HeatmapAnnotation(
  "Intersection Size" = anno_barplot(
    comb_size(m),
    add_numbers = TRUE,
    border = FALSE,
    height = unit(4, "cm"),
    bar_width = 0.6,
    numbers_rot = 0,
    numbers_gp = gpar(fontsize = 14),
    gp = gpar(fill = comb_col, col = NA),  # Use comb_col for bar colors
    axis_param = list(gp = gpar(fontsize = 8))
  ),
  annotation_name_side = "left"
)

# Create right annotation with colored set size bars
right_anno <- upset_right_annotation(
  m,
  add_numbers = TRUE,
  numbers_gp = gpar(fontsize = 14),
  gp = gpar(fill = set_colors[names(set_size(m))], col = NA)  # Match fill to set names
)

png("Figure_S6D.png", width = 5, height = 3.5, units = "in", res = 300)
# Final plot
UpSet(m,
      set_order = c("ssGSEA EFS", "SingScore EFS", "ssGSEA OS", "SingScore OS"),
      top_annotation = top_anno,
      right_annotation = right_anno,
      row_split = ifelse(grepl("EFS", names(set_size(m))), "EFS", "OS"),
      pt_size = unit(3, "mm"),
      comb_col = comb_col,  # Intersection point color
      # column_title = "Signature Overlap Across\nSurvival Types and Scoring Methods",
      column_title_gp = gpar(fontsize = 11, fontface = "bold", hjust = 0.5),
      height = unit(2.5, "cm"),
      row_names_gp = gpar(fontsize = 13),
      bg_col = "white"
)
dev.off()

