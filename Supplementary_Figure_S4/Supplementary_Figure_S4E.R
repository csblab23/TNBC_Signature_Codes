# =============================================================================
#      Evaluation of Signature Robustness Across Discovery Cohorts
# =============================================================================
# Description:
# This script evaluates the robustness of published TNBC prognostic
# signatures across independent discovery cohorts using a composite
# goodness score.
#
# The goodness score integrates four metrics:
#   - Percentage of signature genes present in the dataset
#   - Percentage of non-zero signature gene expression
#   - Correlation between signature score and total sample expression
#   - Correlation between signature score and the proportion of zero-valued genes
#
# Goodness scores are calculated independently for each discovery cohort
# and visualized as stacked bar plots to facilitate comparison of
# signature performance across datasets.
#
# Inputs:
#   - Prognostic signature GMT file
#   - Gene expression matrices
#   - Signature score matrices
#
# Outputs:
#   - Multi-panel goodness score comparison plot
#   - Legend for goodness score components
#
# Manuscript:
#   - Supplementary Figure S3
#
# =============================================================================

# ----------------------------- Load Libraries ------------------------------ #
library(readr)
library(dplyr)
library(tidyr)
library(tibble)
library(ggplot2)
library(cowplot)
library(qusage)
library(grid)

# -------------------------- Load Gene Signatures --------------------------- #

signatures <- read.gmt("Data/prognostic_gmt_file_62.gmt")

# ------------------------- Define Helper Functions ------------------------- #

evaluate_signatures <- function(exp_data, ssgsea_score, signatures, signature_order = NULL, show_ylab = TRUE) {
  dataset_genes <- rownames(exp_data)
  signature_names <- names(signatures)
  
  res <- lapply(signature_names, function(sig_name) {
    signature_genes <- signatures[[sig_name]]
    shared_genes <- intersect(dataset_genes, signature_genes)
    n_shared <- length(shared_genes)
    n_total <- length(signature_genes)
    perc_genes <- n_shared / n_total * 100
    
    if (n_shared == 1) {
      perc_zero <- ifelse(exp_data[shared_genes, ] == 0, 100, 0)
    } else {
      perc_zero <- (apply(exp_data[shared_genes, ] == 0, 2, sum)/n_shared) * 100
    }
    
    total_expression <- colSums(exp_data)
    zeros_percentage <- colSums(exp_data == 0) / nrow(exp_data) * 100
    ssgsea_sig <- ssgsea_score[, sig_name]
    
    coverage_cor <- cor(total_expression, ssgsea_sig, use = "complete.obs")
    if (var(zeros_percentage) == 0) {
      zeros_cor <- 0  # or 0 if you want to treat it as neutral
    } else {
      zeros_cor <- cor(zeros_percentage, ssgsea_sig, use = "complete.obs")
    }
    
    goodness <- (2 * perc_genes + 2 * (100 - median(perc_zero, na.rm = TRUE)) +
                   (1 - abs(coverage_cor)) * 100 + (1 - abs(zeros_cor)) * 100) / 6
    good_tab <- c(perc_genes, 100 - median(perc_zero, na.rm = TRUE),
                  (1 - abs(coverage_cor)) * 50, (1 - abs(zeros_cor)) * 50)
    list(perc_genes, perc_zero, coverage_cor, zeros_cor, goodness, good_tab)
  })
  names(res) <- signature_names
  goodness <- unlist(lapply(res, function(x) round(x[[5]], 1)))
  
  # Signature order
  if (is.null(signature_order)) {
    signature_order <- names(sort(goodness))
  }
  
  good_tab <- do.call(rbind, lapply(seq_along(res), function(x) {
    data.frame(class = c("perc_genes", "perc_zero", "cov_cor", "zero_cor"),
               signature = rep(signature_names[x], 4), len = res[[x]][[6]] / 3)
  }))
  
  good_tab$signature <- factor(good_tab$signature, levels = signature_order)
  good_tab$class <- factor(good_tab$class, levels = c("zero_cor", "cov_cor", "perc_zero", "perc_genes"))
  plot_goodness <- ggplot(good_tab, aes(x = len, y = signature)) +
    geom_bar(aes(fill = class), stat = "identity", show.legend = FALSE) +
    geom_text(data = data.frame(signature = signature_order,
                                goodness = goodness[signature_order]),
              aes(x = goodness + 0.1, y = signature, label = paste0(goodness, "  ")), 
              inherit.aes = FALSE, hjust = 0, size = 9) +
    xlim(0, 130) +
    scale_fill_manual(values = c(perc_genes = "khaki2", perc_zero = "rosybrown3",
                                 cov_cor = "burlywood4", zero_cor = "lightsteelblue")) +
    scale_x_continuous(
      limits = c(0, 130),
      breaks = seq(0, 100, by = 20),  # Adjust based on your data
      expand = c(0, 0)
    ) +
    labs(x = NULL) +
    theme_linedraw() +
    theme(axis.title.y = element_blank(),
          axis.text.y = if (show_ylab) element_text(size = 26, colour = 'black') else element_blank(),
          axis.ticks.y = element_blank(),
          axis.text.x = element_text(size = 22, face = 'bold'),
          axis.title.x = element_blank())

  return(list(plot = plot_goodness, order = signature_order))
}

# Convert expression and scores to rownames
prep_data <- function(exp_path, ssgsea_path) {
  exp_data <- read_csv(exp_path)
  exp_data <- column_to_rownames(exp_data, var = "...1")
  ssgsea_score <- read_csv(ssgsea_path)
  ssgsea_score <- column_to_rownames(ssgsea_score, var = "...1")
  list(exp = exp_data, ssgsea = ssgsea_score)
}

# --------------------------- Define Input Files ---------------------------- #

paths <- list(
  METABRIC = c("Processed_Data/Processed_Individual_Datasets/METABRIC_expression_mat_scaled.csv",
               "Processed_Data/Scoring_Matrices/ssGSEA/METABRIC_ssgsea_62sigs_scaled.csv"),
  FUSCC = c("Processed_Data/Processed_Individual_Datasets/FUSCC_expression_mat_scaled.csv",
            "Processed_Data/Scoring_Matrices/ssGSEA/FUSCC_ssgsea_62sigs_scaled.csv"),
  TCGA = c("Processed_Data/Processed_Individual_Datasets/TCGA_expression_mat_scaled.csv",
           "Processed_Data/Scoring_Matrices/ssGSEA/TCGA_ssgsea_62sigs_scaled.csv"),
  `SCAN-B` = c("Processed_Data/Processed_Individual_Datasets/SCANB_expression_mat_scaled.csv",
            "Processed_Data/Scoring_Matrices/ssGSEA/SCANB_ssgsea_62sigs_scaled.csv"),
  GSE58812 = c("Processed_Data/Processed_Individual_Datasets/GSE58812_expression_mat_scaled.csv",
               "Processed_Data/Scoring_Matrices/ssGSEA/GSE58812_ssgsea_62sigs_scaled.csv"),
  GSE21653 = c("Processed_Data/Processed_Individual_Datasets/GSE21653_expression_mat_scaled.csv",
               "Processed_Data/Scoring_Matrices/ssGSEA/GSE21653_ssgsea_62sigs_scaled.csv")
)

# ------------------------ Calculate Goodness Scores ------------------------ #

plots <- list()
shared_order <- NULL
i <- 1

for (ds in names(paths)) {
  cat("Processing", ds, "\n")
  d <- prep_data(paths[[ds]][1], paths[[ds]][2])
  show_ylab <- i == 1
  res <- evaluate_signatures(d$exp, d$ssgsea, signatures,
                             signature_order = shared_order,
                             show_ylab = show_ylab)
  
  p <- res$plot + ggtitle(ds) + 
    theme(plot.title = element_text(size = 24, face = "bold", hjust = 0.5))
  
  
  # Reduce width of non-first plots by adding plot margins
  if (!show_ylab) {
    p <- p + theme(plot.margin = margin(l = -30, r = 40, t = 5, b = 5))
  } else {
    p <- p + theme(plot.margin = margin(l = 30, r = 40, t = 5, b = 5))  # Extra left space
  }
  
  
  plots[[i]] <- p
  shared_order <- res$order
  i <- i + 1
}

# Define relative widths: first plot gets more space for y-axis
rel_w <- c(1.45, rep(0.60, length(plots) - 1))

# Combine plots
final_plot <- plot_grid(plotlist = plots, nrow = 1, rel_widths = rel_w, align = "h", axis = "tb")

# Save the final plot
ggsave(
  "Supplementary_Figure_S4/Figure_S4E.png",
  final_plot,
  width = 30,
  height = 26,
  dpi = 400
)

# ---------------------------- Generate Legend ----------------------------- #
# Define the legend entries
labels <- c("% of genes\npresent", "% of zero\nvalue genes", 
            "correlation with\ntotal expression", "correlation with\nzero expression genes")
colors <- c("khaki2", "rosybrown3", "burlywood4", "lightsteelblue")

# Start PNG device
png("Supplementary_Figure_S4/Figure_S4E_legend.png", width = 2200, height = 400, res = 300)

# Create empty plot space
grid.newpage()

# Define positions
n <- length(labels)
x_start <- 0.1
x_gap <- 0.25
box_width <- 0.1
box_height <- 0.2

# Draw boxes and labels
for (i in seq_along(labels)) {
  x <- x_start + (i - 1) * x_gap
  
  # Colored box
  grid.rect(x = x, y = 0.6, width = box_width, height = box_height,
            gp = gpar(fill = colors[i], col = "black"))
  
  # Label beside box
  grid.text(labels[i], x = x, y = 0.3, gp = gpar(fontsize = 14))
}

# Close device
dev.off()


