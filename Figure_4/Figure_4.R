# =============================================================================
#          Figure 3. Cross-Cohort Performance Comparison of TNBC Signatures
# =============================================================================
# Description:
# This script generates the composite performance summary for the
# 62 published TNBC prognostic signatures evaluated across the six
# discovery cohorts.
#
# The figure combines:
#   1. Variance of optimal MaxStat cutoffs
#   2. Hazard ratio heatmap with significance annotations
#   3. Mean C-index and time-dependent AUC summary
#   4. Signature labels highlighting consistently significant signatures
#
# Workflow:
#   1. Load meta-analysis results
#   2. Construct hazard ratio heatmap
#   3. Calculate variance of MaxStat cutoffs
#   4. Summarize C-index and AUC performance
#   5. Assemble composite publication figure
#
# Inputs:
#   - Meta-analysis results for six discovery cohorts (ssGSEA-EFS)
#   - Median MaxStat cutoffs
#   - C-index summary
#   - Time-dependent AUC summary
#
# Outputs:
#   - Composite performance summary figure
#
# Manuscript:
#   - Figure 3
#
# =============================================================================

library(tidyverse)
library(patchwork)
library(scales)

# ------------------------- Load Meta-analysis Results ---------------------- #

fix_sig <- function(df) df %>% mutate(Signature = gsub("\\.", "-", Signature))

#Load ssGSEA-EFS Meta-Analysis Results
fuscc    <- fix_sig(read_csv("Meta_Analysis_Results_Cutoff_Set_FUSCC.csv"))
gse21653 <- fix_sig(read_csv("Meta_Analysis_Results_Cutoff_Set_GSE21653.csv"))
gse58812 <- fix_sig(read_csv("Meta_Analysis_Results_Cutoff_Set_GSE58812.csv"))
scanb    <- fix_sig(read_csv("Meta_Analysis_Results_Cutoff_Set_SCANB.csv"))
tcga     <- fix_sig(read_csv("Meta_Analysis_Results_Cutoff_Set_TCGA.csv"))
metabric <- fix_sig(read_csv("Meta_Analysis_Results_Cutoff_Set_METABRIC.csv"))

sig_order <- fuscc$Signature
align_sig <- function(df) {
  df %>% mutate(Signature = factor(Signature, levels = sig_order)) %>% arrange(Signature)
}
fuscc    <- align_sig(fuscc);  gse21653 <- align_sig(gse21653)
gse58812 <- align_sig(gse58812); scanb  <- align_sig(scanb)
tcga     <- align_sig(tcga);   metabric <- align_sig(metabric)

# --- HR matrix (log scale) ---
col_order <- c("TCGA", "FUSCC", "SCANB", "METABRIC", "GSE58812", "GSE21653")

log_hr <- log(as.matrix(data.frame(
  row.names = fuscc$Signature,
  FUSCC    = fuscc$HR,
  GSE21653 = gse21653$HR,
  GSE58812 = gse58812$HR,
  SCANB    = scanb$HR,
  METABRIC = metabric$HR,
  TCGA     = tcga$HR
)))[, col_order]

colnames(log_hr)[colnames(log_hr) == "SCANB"] <- "SCAN-B"

# --- P-value / stars matrix ---
pval_matrix <- as.matrix(data.frame(
  row.names = fuscc$Signature,
  FUSCC    = fuscc$FDR,
  GSE21653 = gse21653$FDR,
  GSE58812 = gse58812$FDR,
  SCANB    = scanb$FDR,
  METABRIC = metabric$FDR,
  TCGA     = tcga$FDR
))
stars_matrix <- ifelse(pval_matrix < 0.05, "*", "")
colnames(pval_matrix)[colnames(pval_matrix) == "SCANB"] <- "SCAN-B"
colnames(stars_matrix)[colnames(stars_matrix) == "SCANB"] <- "SCAN-B"
col_order <- c("TCGA", "FUSCC", "SCAN-B", "METABRIC", "GSE58812", "GSE21653")


# --- Row ordering & label styling ---
sig_count      <- rowSums(pval_matrix < 0.05)
sig_all        <- sig_count == ncol(pval_matrix)
sig_4plus      <- sig_count >= 4 & !sig_all
row_label_col  <- ifelse(sig_all, "firebrick", ifelse(sig_4plus, "darkorange3", "black"))
row_label_face <- ifelse(sig_count >= 4, "bold", "plain")

ordered_index  <- order(-as.numeric(sig_all), -sig_count)
log_hr         <- log_hr[ordered_index, ]
stars_matrix   <- stars_matrix[ordered_index, ]
row_label_col  <- row_label_col[ordered_index]
row_label_face <- row_label_face[ordered_index]

ordered_signatures <- rownames(log_hr)   # top → bottom in heatmap

sig_levels <- rev(ordered_signatures)

# ------------------------- Variance Analysis ------------------------------- #

ssgsea_efs <- read_csv(
  "median_cutoff_62sig_ssgsea_EFS.csv"
)

ssgsea_long <- ssgsea_efs %>%
  pivot_longer(
    cols      = starts_with("median_maxstat"),
    names_to  = "dataset",
    values_to = "maxstat"
  ) %>%
  mutate(dataset = toupper(str_remove(dataset, "median_maxstat_")))

var_df <- ssgsea_long %>%
  group_by(Gene) %>%
  summarise(var_maxstat = var(maxstat, na.rm = TRUE), .groups = "drop") %>%
  rename(Signature = Gene) %>%
  mutate(Signature = factor(Signature, levels = sig_levels)) %>%
  filter(!is.na(Signature))

p_var <- ggplot(var_df, aes(x = var_maxstat, y = Signature)) +
  geom_bar(stat = "identity", fill = "burlywood3", width = 0.72) +
  scale_x_reverse(name = "Variance") +
  scale_y_discrete(limits = sig_levels) +
  theme_minimal(base_size = 11) +
  labs(y = NULL) +
  theme(
    axis.text.y        = element_blank(),
    axis.ticks.y       = element_blank(),
    axis.text.x        = element_text(size = 16, color = "black", angle = 90, vjust = 0.5, hjust = 1),
    axis.title.x       = element_text(size = 16, margin = margin(t = -30)),
    panel.border       = element_rect(color = "black", fill = NA, linewidth = 0.7),
    panel.grid.major.y = element_blank(),
    plot.margin        = margin(5, 1, 5, 5)
  )

# ------------------------- Prepare HR Heatmap ------------------------------ #

# Colour scale matching the original colorRamp2
col_breaks <- c(-1, -0.3, 0, 0.3, 0.5, 1)
col_colors  <- c("#2166AC", "#67A9CF", "#F7F7F7", "#F4A582", "#D6604D", "darkred")

log_hr_long <- as.data.frame(log_hr) %>%
  rownames_to_column("Signature") %>%
  pivot_longer(-Signature, names_to = "Dataset", values_to = "logHR") %>%
  left_join(
    as.data.frame(stars_matrix) %>%
      rownames_to_column("Signature") %>%
      pivot_longer(-Signature, names_to = "Dataset", values_to = "Star"),
    by = c("Signature", "Dataset")
  ) %>%
  mutate(
    Signature = factor(Signature, levels = sig_levels),
    Dataset   = factor(Dataset,   levels = col_order)
  )

p_heatmap <- ggplot(log_hr_long, aes(x = Dataset, y = Signature, fill = logHR)) +
  geom_tile(color = "white", linewidth = 0.25) +
  geom_text(aes(label = Star), size = 7, vjust = 0.75,
            color = "black", fontface = "bold") +
  scale_fill_gradientn(
    colors = col_colors,
    values = rescale(col_breaks),
    limits = c(-1, 1),
    oob    = squish,
    name   = "log(HR)"
  ) +
  scale_y_discrete(limits = sig_levels) +
  scale_x_discrete(position = "bottom") +
  guides(fill = guide_colorbar(
    title.position = "top",
    title.hjust    = 0.5,
    barwidth       = unit(0.7, "cm"),
    barheight      = unit(5,   "cm")
  )) +
  theme_minimal(base_size = 14) +
  labs(x = NULL, y = NULL) +
  theme(
    axis.text.y  = element_blank(),
    axis.ticks.y = element_blank(),
    axis.text.x  = element_text(size = 16, color = "black",
                                angle = 90, hjust = 1),
    panel.grid   = element_blank(),
    legend.position = "right",
    legend.text = element_text(size = 16),
    legend.title = element_text(size = 18),
    plot.margin  = margin(5, 4, 5, 4)
  )

# --------------------- C-index and AUC Performance ------------------------- #
# Load per dataset cindex/auc for the 62 signatures

cindex <- read_csv(
  "all62_sigs_cindex.csv"
)
auc <- read_csv(
  "all62_sigs_auc.csv"
)

cindex_summary <- cindex %>%
  group_by(Signature) %>%
  summarise(mean = mean(`C-index`, na.rm = TRUE),
            min  = min(`C-index`,  na.rm = TRUE),
            max  = max(`C-index`,  na.rm = TRUE),
            .groups = "drop") %>%
  mutate(Metric = "C_index")


auc_summary <- auc %>%
  filter(Metric %in% c("AUC_3yr", "AUC_5yr")) %>%
  group_by(Signature, Metric) %>%
  summarise(mean = mean(AUC, na.rm = TRUE),
            min  = min(AUC,  na.rm = TRUE),
            max  = max(AUC,  na.rm = TRUE),
            .groups = "drop")

plot_df <- bind_rows(
  cindex_summary %>% select(Signature, Metric, mean, min, max),
  auc_summary    %>% select(Signature, Metric, mean, min, max)
) %>%
  mutate(
    Signature = gsub("\\.", "-", Signature),
    Signature = factor(Signature, levels = sig_levels),
    Metric    = factor(Metric, levels = c("C_index", "AUC_3yr", "AUC_5yr"))
  )

vline_df <- data.frame(
  Metric = factor(c("C_index","AUC_3yr","AUC_5yr"),
                  levels = c("C_index","AUC_3yr","AUC_5yr")),
  vline  = 0.5
)

p_metrics <- ggplot(plot_df, aes(x = mean, y = Signature)) +
  geom_vline(data = vline_df, aes(xintercept = vline),
             linetype = "dashed", color = "darkorange", linewidth = 0.7) +
  geom_errorbarh(aes(xmin = min, xmax = max, color = Metric),
                 height = 0.3, linewidth = 0.7) +
  geom_point(aes(color = Metric), size = 3) +
  facet_wrap(~Metric, scales = "free_x", nrow = 1,
             labeller = labeller(Metric = c(
               C_index = "C-index", AUC_3yr = "AUC 3yr", AUC_5yr = "AUC 5yr"
             ))) +
  scale_x_continuous(breaks = seq(0.3, 0.8, by = 0.1)) +
  scale_y_discrete(limits = sig_levels) +
  scale_color_manual(values = c(
    "C_index" = "#CC79A7",
    "AUC_3yr" = "#377EB8",
    "AUC_5yr" = "#1B9E77"
  ), guide = "none") +
  theme_minimal(base_size = 11) +
  labs(x = NULL, y = NULL) +
  theme(
    panel.border       = element_rect(color = "black", fill = NA, linewidth = 0.7),
    axis.text.y        = element_blank(),
    axis.ticks.y       = element_blank(),
    axis.text.x        = element_text(size = 16, color = "black", angle = 90),
    axis.title.x       = element_text(size = 14, face = "bold"),
    strip.text         = element_text(size = 16),
    panel.grid.major.y = element_blank(),
    legend.position    = "none",
    plot.margin        = margin(5, 0, 5, 4)
  )

# ------------------------- Signature Labels ------------------------------- #

label_df <- tibble(
  Signature = factor(ordered_signatures, levels = sig_levels),
  col       = row_label_col,
  face      = row_label_face
)

p_labels <- ggplot(label_df, aes(x = 0, y = Signature, label = Signature,
                                 color = col, fontface = face)) +
  geom_text(hjust = 0, size = 5.5) +
  scale_color_identity() +
  scale_y_discrete(limits = sig_levels) +
  xlim(0, 4) +
  theme_void() +
  theme(plot.margin = margin(5, 2, 5, 0))

# -------------------------- Assemble Figure ------------------------------- #
combined <- p_var + p_heatmap + p_metrics + p_labels +
  plot_layout(
    nrow   = 1,
    widths = c(0.5, 0.5, 1.5, 0.8),
    guides = "collect"
  ) &
  theme(legend.position = "right")

# ---------------------------- Save Figure -------------------------------- #
ggsave(
  "Figure_3.png",
  plot   = combined,
  width  = 14,
  height = 15,
  units  = "in",
  dpi    = 600
)

message("Saved → Figure_3.png")

