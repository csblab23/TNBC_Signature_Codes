# =============================================================================
#          PCA Visualization Before and After Dataset-wise Scaling
# =============================================================================
# Description:
# This script evaluates the effect of dataset-wise scaling on signature
# enrichment scores by visualizing sample distributions using principal
# component analysis (PCA).
#
# PCA is performed on the signature score matrix before and after
# scaling, allowing assessment of cohort-specific batch effects and the
# effectiveness of normalization.
#
# Manuscript:
#   - Supplementary Figure S4
#     • Figure S4A: PCA before scaling - ssGSEA
#     • Figure S4B: PCA after scaling - ssGSEA
#     • Figure S4C: PCA before scaling - SingScore
#     • Figure S4D: PCA after scaling - SingScore
#
# Inputs:
#   - Signature score matrix (before scaling)
#   - Signature score matrix (after scaling)
#   - Sample metadata
#
# Outputs:
#   - PCA plot before scaling
#   - PCA plot after scaling
#
# =============================================================================


# ----------------------------- Load Libraries ------------------------------ #

library(readr)
library(dplyr)
library(ggplot2)
library(ggfortify)


# ------------------------------- Set Seed --------------------------------- #

set.seed(12345678.9)


# --------------------------- Define Plot Colors ---------------------------- #

batch_colors <- c(
  "FUSCC"    = "lightcoral",
  "GSE21653" = "#01665E",
  "GSE58812" = "chocolate3",
  "METABRIC" = "navyblue",
  "SCAN-B"   = "darkkhaki",
  "TCGA"     = "darkmagenta"
)


# ------------------------------ Load Metadata ------------------------------ #

meta <- read_csv(
  "Metadata/combined_metadata_all6_tpm.csv"
)
rownames(meta) <- meta$PATIENT_ID


# =============================================================================
#                    Function: Generate PCA Visualization
# =============================================================================

generate_pca_plot <- function(
    score_file,
    output_file,
    legend_position = "right"
) {
  
  score_mat <- read_csv(score_file) %>%
    tibble::column_to_rownames("...1")
  
  # Keep common samples
  common_ids <- intersect(
    rownames(score_mat),
    rownames(meta)
  )
  
  score_use <- score_mat[
    common_ids,
    !(colnames(score_mat) %in% "cohort"),
    drop = FALSE
  ]
  
  meta_use <- meta[
    common_ids,
    ,
    drop = FALSE
  ]
  
  # PCA
  pca_res <- prcomp(
    score_use,
    scale. = TRUE
  )
  
  p <- autoplot(
    pca_res,
    data = meta_use,
    colour = "Dataset",
    size = 3,
    alpha = 0.9
  ) +
    
    scale_colour_manual(
      values = batch_colors
    ) +
    
    theme_bw(base_size = 16) +
    
    guides(
      colour = guide_legend(
        override.aes = list(size = 6),
        title.position = "top"
      )
    ) +
    
    theme(
      
      plot.title = element_blank(),
      
      axis.title = element_text(
        face = "bold",
        size = 16
      ),
      
      axis.text = element_text(
        size = 13,
        color = "black"
      ),
      
      legend.title = element_text(
        face = "bold",
        size = 15
      ),
      
      legend.text = element_text(
        size = 13
      ),
      
      legend.position = legend_position,
      
      legend.box = "horizontal",
      
      panel.grid.major = element_line(
        color = "grey90",
        linewidth = 0.4
      ),
      
      panel.grid.minor = element_blank(),
      
      plot.margin = margin(
        10,
        10,
        10,
        10
      )
    )
  
  ggsave(
    output_file,
    plot = p,
    width = 10,
    height = 8,
    dpi = 600
  )
}


# =============================================================================
#                           PCA Before Scaling
# =============================================================================

generate_pca_plot(
  
  score_file =
    "Processed_Data/Scoring_Matrices/ssGSEA/Discovery_ssgsea_62sigs.csv",
  
  output_file =
    "Supplementary_Figure_S4/Figure_S4A.png",
  
  legend_position = "right"
)


# =============================================================================
#                            PCA After Scaling
# =============================================================================

generate_pca_plot(
  
  score_file =
    "Processed_Data/Scoring_Matrices/ssGSEA/Discovery_ssgsea_62sigs_scaled.csv",
  
  output_file =
    "Supplementary_Figure_S4/Figure_S4B.png",
  
  legend_position = "bottom"
)

