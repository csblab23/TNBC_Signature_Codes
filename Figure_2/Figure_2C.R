# =============================================================================
#                Correlation Analysis of Signature Scoring Methods
# =============================================================================
# Description:
# This script computes and visualizes correlations between:
#
#   1. ssGSEA vs RiskScore
#   2. SingScore vs RiskScore
#
# using correlation heatmaps generated with corrplot.
#
# Manuscript:
#   - Figure 1C
#
# =============================================================================

# ----------------------------- Load Libraries ------------------------------ #

library(readr)
library(dplyr)
library(tibble)
library(corrplot)


# ------------------------------- Set Seed --------------------------------- #

set.seed(12345678.9)


# --------------------------- Corrplot Colors ------------------------------- #

corr_colors <- colorRampPalette(
  c(
    "mediumvioletred",
    "orchid2",
    "pink",
    "orange",
    "salmon",
    "firebrick",
    "grey50",
    "black"
  )
)(n = 8)


# =============================================================================
#                   Function: Generate Correlation Plot
# =============================================================================

generate_corrplot <- function(
    score_file_1,
    score_file_2,
    output_file,
    replace_char = "_",
    reverse_matrix = FALSE,
    png_width = 2900,
    png_height = 2900,
    suppress_labels = FALSE
) {
  
  score_mat_1 <- read_csv(score_file_1) %>%
    tibble::column_to_rownames("...1")
  
  score_mat_2 <- read_csv(score_file_2) %>%
    tibble::column_to_rownames("...1")
  
  colnames(score_mat_1) <- gsub(
    "\\.",
    replace_char,
    colnames(score_mat_1)
  )
  
  colnames(score_mat_2) <- gsub(
    "\\.",
    replace_char,
    colnames(score_mat_2)
  )
  
  samples <- intersect(
    rownames(score_mat_1),
    rownames(score_mat_2)
  )
  
  signs <- intersect(
    colnames(score_mat_1),
    colnames(score_mat_2)
  )
  
  score_mat_1 <- score_mat_1[samples, signs]
  score_mat_2 <- score_mat_2[samples, signs]
  
  cor_mat <- cor(
    score_mat_1,
    score_mat_2
  )
  
  if (reverse_matrix) {
    
    cor_mat <- cor_mat[
      rev(rownames(cor_mat)),
      rev(colnames(cor_mat))
    ]
  }
  
  png(
    output_file,
    width = png_width,
    height = png_height,
    res = 600,
    bg = "transparent"
  )
  
  par(font = 1)
  
  corrplot(
    cor_mat,
    method = "circle",
    type = "lower",
    col = corr_colors,
    bg = "lemonchiffon1",
    tl.col = "black",
    tl.pos = ifelse(suppress_labels, "n", "l"),
    tl.cex = 1,
    cl.cex = 1.5,
    tl.srt = 90,
    mar = c(0, 0, 0, 0)
  )
  
  # Add manual labels for reversed matrix plot
  if (suppress_labels) {
    
    text(
      x = rep(0.5, nrow(cor_mat)),
      y = nrow(cor_mat):1,
      labels = rownames(cor_mat),
      srt = 180,
      adj = c(-0.1, 0.5),
      xpd = TRUE,
      cex = 1,
      col = "black"
    )
  }
  
  dev.off()
}


# -------------------- ssGSEA vs RiskScore Plot ----------------------------- #

generate_corrplot(
  
  score_file_1 =
    "Discovery_ssgsea_62sig_scaled.csv",
  
  score_file_2 =
    "Discovery_riskscore_scaled_38sig.csv",
  
  output_file =
    "Figure_1C_ssGSEA.png",
  
  replace_char = "_",
  
  reverse_matrix = FALSE,
  
  png_width = 5800,
  png_height = 5800,
  
  suppress_labels = FALSE
)


# ------------------- SingScore vs RiskScore Plot --------------------------- #

generate_corrplot(
  
  score_file_1 =
    "Discovery_singscore_62sig_scaled.csv",
  
  score_file_2 =
    "Discovery_riskscore_scaled_38sig.csv",
  
  output_file =
    "Figure_1C_SingScore.png", 
  
  replace_char = "-",
  
  reverse_matrix = TRUE,
  
  png_width = 7200,
  png_height = 5800,
  
  suppress_labels = TRUE
)
