# =============================================================================
#       Meta-analysis Heatmap of Prognostic Signature Performance - EFS
# =============================================================================
# Description:
# This script visualizes the prognostic performance of published TNBC
# signatures across six independent cohorts using hazard ratios derived
# from meta-analysis.
#
# Cohort-specific hazard ratios are displayed as a heatmap, with
# significant associations (FDR < 0.05) indicated by asterisks.
# Signatures are ranked according to the number of cohorts in which
# they show significant prognostic associations.
#
# Manuscript:
#   - Supplementary Figure S5
#     • Figure S5A: ssGSEA-EFS
#     • Figure S5B: SingScore-EFS
#
# Inputs:
#   - Meta-analysis result tables from individual cohorts
#
# Outputs:
#   - Heatmap of log-transformed hazard ratios
#
# =============================================================================

# ----------------------------- Load Libraries ------------------------------ #

library(readr)
library(circlize)
library(ComplexHeatmap)
library(grid)
library(dplyr)

# ------------------------- Load Meta-analysis Results ------------------------- #

fuscc <- read_csv("Meta_Analysis_Results_Cutoff_Set_FUSCC.csv")
gse21653 <- read_csv("Meta_Analysis_Results_Cutoff_Set_GSE21653.csv")
gse58812 <- read_csv("Meta_Analysis_Results_Cutoff_Set_GSE58812.csv")
scanb <- read_csv("Meta_Analysis_Results_Cutoff_Set_SCANB.csv")
tcga <- read_csv("Meta_Analysis_Results_Cutoff_Set_TCGA.csv")
metabric <- read_csv("Meta_Analysis_Results_Cutoff_Set_METABRIC.csv")

# ------------------------ Align Signature Ordering ------------------------- #

fix_sig <- function(df) {
  df %>%
    mutate(Signature = gsub("\\.", "-", Signature))
}

fuscc     <- fix_sig(fuscc)
gse58812  <- fix_sig(gse58812)
gse21653  <- fix_sig(gse21653)
scanb     <- fix_sig(scanb)
tcga      <- fix_sig(tcga)
metabric  <- fix_sig(metabric)

sig_order <- fuscc$Signature

align_signatures <- function(df, sig_order) {
  df %>%
    mutate(Signature = factor(Signature, levels = sig_order)) %>%
    arrange(Signature)
}

fuscc     <- align_signatures(fuscc, sig_order)
gse21653  <- align_signatures(gse21653, sig_order)
gse58812  <- align_signatures(gse58812, sig_order)
scanb     <- align_signatures(scanb, sig_order)
tcga      <- align_signatures(tcga, sig_order)
metabric  <- align_signatures(metabric, sig_order)

# ------------------------- Build Hazard Ratio Matrix ----------------------- #

hazard_ratios <- data.frame(
  Signature = fuscc$Signature,
  FUSCC = fuscc$HR,
  GSE21653 = gse21653$HR,
  GSE58812 = gse58812$HR,
  SCANB = scanb$HR,
  METABRIC = metabric$HR,
  TCGA = tcga$HR
)
rownames(hazard_ratios) <- hazard_ratios$Signature
hazard_ratios <- hazard_ratios[, -1]
log_hazard_ratios_matrix <- as.matrix(log(hazard_ratios))
colnames(log_hazard_ratios_matrix)[colnames(log_hazard_ratios_matrix) == "SCANB"] <- "SCAN-B"
# Reorder columns in both matrices
col_order <- c("TCGA", "FUSCC", "SCAN-B", "METABRIC", "GSE58812", "GSE21653" )
log_hazard_ratios_matrix <- log_hazard_ratios_matrix[, col_order]

# ------------------------- Build Significance Matrix ----------------------- #

pval_matrix <- data.frame(
  FUSCC = fuscc$FDR,
  GSE21653 = gse21653$FDR,
  GSE58812 = gse58812$FDR,
  SCANB = scanb$FDR,
  METABRIC = metabric$FDR,
  TCGA = tcga$FDR
)
rownames(pval_matrix) <- fuscc$Signature
pval_matrix <- as.matrix(pval_matrix)

# --- Convert significant p-values into stars ---
stars_matrix <- ifelse(pval_matrix < 0.05, "*", "")
colnames(pval_matrix)[colnames(pval_matrix) == "SCANB"] <- "SCAN-B"
colnames(stars_matrix)[colnames(stars_matrix) == "SCANB"] <- "SCAN-B"

# --- Count number of significant datasets per signature ---
sig_count <- rowSums(pval_matrix < 0.05)

# --- Determine if signature is significant in all datasets ---
sig_all <- sig_count == ncol(pval_matrix)

n_sig_all <- sum(sig_all)

# --- Order signatures ---
ordered_index <- order(-as.numeric(sig_all), -sig_count)
log_hazard_ratios_matrix <- log_hazard_ratios_matrix[ordered_index, ]
stars_matrix <- stars_matrix[ordered_index, ]
sig_all <- sig_all[ordered_index]

# --- Colors ---
col_fun <- colorRamp2(
  c(min(log_hazard_ratios_matrix), -0.3, 0, 0.3, 0.5, max(log_hazard_ratios_matrix)),
  c("#2166AC", "#67A9CF", "#F7F7F7", "#F4A582", "#D6604D", "darkred")
)


png("Figure_S5A", width = 3.9, height = 8, units = "in", res = 600)

Heatmap(
  log_hazard_ratios_matrix,
  name = "log(HR)",
  col = col_fun,
  row_names_side = "right",
  column_names_side = "bottom",
  cluster_rows = FALSE,   # <-- disable clustering
  cluster_columns = FALSE, # keep clustering on columns if desired
  show_row_dend = FALSE,  # optional, since no row clustering
  row_names_gp = gpar(fontsize = 7,
                      fontface = ifelse(sig_all, "bold", "plain"),
                      col = ifelse(sig_all, "firebrick", "black")),
  column_names_gp = gpar(fontsize = 14),
  heatmap_legend_param = list(
    title_gp = gpar(fontsize = 10),
    labels_gp = gpar(fontsize = 12),
    legend_width = unit(2, "cm"),
    legend_height = unit(4, "cm"),
    title_position = "topcenter",
    title_gap = unit(0.5, "cm")
  ),
  cell_fun = function(j, i, x, y, w, h, col) {
    if (stars_matrix[i, j] == "*") {
      grid.text("*", x, y, gp = gpar(col = "black", fontsize = 16, fontface = "bold"), vjust = 0.7)
    }
  }
)

dev.off()

