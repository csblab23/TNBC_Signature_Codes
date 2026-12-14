# =============================================================================
#        Meta-analysis Heatmap of Prognostic Signature Performance - EFS
# =============================================================================
# Description:
# This script visualizes the prognostic performance of published TNBC
# signatures across multiple independent cohorts using meta-analysis
# results derived from Cox proportional hazards models.
#
# Hazard ratios (HRs) from cohort-specific cutoff analyses are displayed as a
# heatmap, with significant associations (FDR < 0.05) highlighted.
# Signatures are ranked according to the number of cohorts in which they
# demonstrate significant prognostic value.
#
# To assess cutoff robustness, the variance of median MaxStat-derived
# cutoffs across cohorts is calculated and displayed as a side barplot.
#
# Manuscript:
#   - Supplementary Figure S6
#     • Figure S6A: SingScore-EFS
#
# Inputs:
#   - Meta-analysis result tables from individual cutoff sources
#   - Median MaxStat cutoff summary table
#
# Outputs:
#   - Meta-analysis heatmap of log(HR) values
#   - Hazard ratio legend
#
# =============================================================================

library(tidyverse)
library(ComplexHeatmap)
library(circlize)
library(grid)
library(gridExtra)
library(readr)
library(dplyr)

# -------------------------
#   PART 1: BOXPLOT DATA
# -------------------------

ssgsea_efs <- read_csv(
  "~/SSD_1TB/FINAL_SIGNATURE_SCRIPTS/MetaAnalysis/median_cutoff_62sig_riskscore_EFS.csv"
)

ssgsea_long <- ssgsea_efs %>%
  pivot_longer(
    cols = starts_with("median_maxstat"),
    names_to = "dataset",
    values_to = "maxstat"
  ) %>%
  mutate(dataset = toupper(str_remove(dataset, "median_maxstat_")))

custom_colors <- c(
  "TCGA" = "darkmagenta",
  "FUSCC" = "lightcoral",
  "SCANB" = "darkkhaki",
  "METABRIC" = "navyblue",
  "GSE21653" = "#01665E",
  "GSE58812" = "chocolate3"
)

# -------------------------
#   PART 2: HEATMAP DATA
# -------------------------

fuscc <- read_csv("Meta_Analysis_Results_Cutoff_Set_FUSCC.csv")
gse21653 <- read_csv("Meta_Analysis_Results_Cutoff_Set_GSE21653.csv")
gse58812 <- read_csv("Meta_Analysis_Results_Cutoff_Set_GSE58812.csv")
scanb <- read_csv("Meta_Analysis_Results_Cutoff_Set_SCANB.csv")
tcga <- read_csv("Meta_Analysis_Results_Cutoff_Set_TCGA.csv")
metabric <- read_csv("Meta_Analysis_Results_Cutoff_Set_METABRIC.csv")

fix_sig <- function(df) {
  df %>%
    mutate(Signature = gsub("\\.", "-", Signature))
}

fuscc     <- fix_sig(fuscc)
gse21653  <- fix_sig(gse21653)
gse58812  <- fix_sig(gse58812)
scanb     <- fix_sig(scanb)
tcga      <- fix_sig(tcga)
metabric  <- fix_sig(metabric)

sig_order <- fuscc$Signature

align_sig <- function(df) {
  df %>%
    mutate(Signature = factor(Signature, levels = sig_order)) %>%
    arrange(Signature)
}

fuscc <- align_sig(fuscc)
gse21653 <- align_sig(gse21653)
gse58812 <- align_sig(gse58812)
scanb <- align_sig(scanb)
tcga <- align_sig(tcga)
metabric <- align_sig(metabric)

# -------------------------
#   HR + PVAL MATRICES
# -------------------------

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
log_hr <- log(as.matrix(hazard_ratios[, -1]))
colnames(log_hr)[colnames(log_hr) == "SCANB"] <- "SCAN-B"

col_order <- c("TCGA", "FUSCC", "SCAN-B", "METABRIC", "GSE58812", "GSE21653")
log_hr <- log_hr[, col_order]

pval_matrix <- as.matrix(data.frame(
  FUSCC = fuscc$FDR,
  GSE21653 = gse21653$FDR,
  GSE58812 = gse58812$FDR,
  SCANB = scanb$FDR,
  METABRIC = metabric$FDR,
  TCGA = tcga$FDR
))
rownames(pval_matrix) <- fuscc$Signature
 
stars_matrix <- ifelse(pval_matrix < 0.05, "*", "")
colnames(pval_matrix)[colnames(pval_matrix) == "SCANB"] <- "SCAN-B"
colnames(stars_matrix)[colnames(stars_matrix) == "SCANB"] <- "SCAN-B"

sig_count <- rowSums(pval_matrix < 0.05)
sig_all <- sig_count == ncol(pval_matrix)
sig_4plus <- sig_count >= 4 & !sig_all #for highlighting these rows also
row_label_colors <- ifelse(
  sig_all, 
  "firebrick",
  ifelse(sig_4plus, "darkorange3", "black")
)
row_label_face <- ifelse(sig_count >= 4, "bold", "plain")

ordered_index <- order(-as.numeric(sig_all), -sig_count)

log_hr <- log_hr[ordered_index, ]
stars_matrix <- stars_matrix[ordered_index, ]
sig_all <- sig_all[ordered_index]

row_label_colors <- row_label_colors[ordered_index]
row_label_face <- row_label_face[ordered_index]

ordered_signatures <- rownames(log_hr)

# -------------------------
#   PART 3: ALIGN BOXPLOT ORDER
# -------------------------

var_df <- ssgsea_long %>%
  group_by(Gene) %>%
  summarise(var_maxstat = var(maxstat, na.rm = TRUE)) %>%
  ungroup()

var_vec <- var_df %>%
  mutate(Gene = factor(Gene, levels = ordered_signatures)) %>%
  arrange(Gene) %>%
  pull(var_maxstat)


row_anno <- rowAnnotation(
  `Variance` = anno_barplot(
    var_vec,
    gp = gpar(fill = "burlywood3", col = NA),
    border = TRUE,
    bar_width = 0.8,
    axis = TRUE,
    axis_param = list(
      side = "bottom",
      direction = "reverse",
      gp = gpar(fontsize = 20)
    ),
    width = unit(4, "cm")
  ),
  annotation_name_side = "bottom",
  annotation_name_gp = gpar(fontsize = 20)
)


# -------------------------
#   HEATMAP
# -------------------------

col_fun <- colorRamp2(
  c(-1, -0.3, 0, 0.3, 0.5, 1),
  c("#2166AC", "#67A9CF", "#F7F7F7", "#F4A582", "#D6604D", "darkred")
)


ht <- row_anno + Heatmap(
  log_hr,
  name = "log(HR)",
  col = col_fun,
  row_names_side = "right",
  row_names_max_width = unit(12, "cm"),
  column_names_side = "bottom",
  cluster_rows = FALSE,   # <-- disable clustering
  cluster_columns = FALSE, # keep clustering on columns if desired
  show_row_dend = FALSE,  # optional, since no row clustering
  # row_names_gp = gpar(fontsize = 7,
  #                     fontface = ifelse(sig_all, "bold", "plain"),
  #                     col = ifelse(sig_all, "firebrick", "black")),
  row_names_gp = gpar(
    fontsize = 14,
    fontface = row_label_face,
    col = row_label_colors
  ),
  column_names_gp = gpar(fontsize = 20),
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
      grid.text("*", x, y, gp = gpar(col = "black", fontsize = 30, fontface = "bold"), vjust = 0.8)
    }
  }
)


# ------------------------
#   COMBINE INTO ONE FIGURE
# -------------------------

# png("meta_analysis_HR_Heatmap.png", width = 6.9, height = 14, units = "in", res = 600)
png("meta_analysis_HR_Heatmap.png", width = 7, height = 10, units = "in", res = 600)  #for riskscore


# draw(ht,
#      heatmap_legend_side = "right",
#      annotation_legend_side = "right")

draw(ht,
     show_heatmap_legend = FALSE,
     show_annotation_legend = FALSE)

dev.off()

lgd <- Legend(
  title = "log(HR)",
  col_fun = col_fun,
  direction = "vertical",
  legend_height = unit(4, "cm"),
  grid_width = unit(0.5, "cm"),
  title_position = "topcenter",
  title_gp = gpar(fontsize = 10),
  labels_gp = gpar(fontsize = 12)
)

png("meta_analysis_HR_legend.png", width = 1, height = 2, units = "in", res = 600)

grid.newpage()
draw(lgd)
dev.off()
