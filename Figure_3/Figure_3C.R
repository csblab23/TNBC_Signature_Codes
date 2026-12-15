# =============================================================================
#          Association of Signature Clusters with TNBC Subtype Systems
# =============================================================================
# Description:
# This script visualizes the enrichment patterns of published TNBC
# prognostic signatures across multiple molecular subtype classification
# systems.
#
# Signatures are grouped according to consensus K-means clusters and
# their mean ssGSEA enrichment scores are calculated within each subtype.
# Results are displayed as a dot plot where color represents the mean
# signature enrichment score and point size represents the number of
# patients within each subtype.
#
# Subtype classification systems evaluated:
#   - PAM50
#   - TNBCtype-4
#   - TNBCtype-6
#   - Burstein
#
# Inputs:
#   - ssGSEA signature enrichment matrix
#   - Consensus cluster assignments
#   - TNBC subtype annotations
#
# Outputs:
#   - Clustered signature-subtype association dot plot
#
# Manuscript:
#   - Figure 2C
#
# =============================================================================

# ----------------------------- Load Libraries ------------------------------ #

library(readr)
library(dplyr)
library(tidyr)
library(ggplot2)
library(scales)
library(ggh4x)

set.seed(12345678.9)

# ------------------------------ Load Data --------------------------------- #

exp   <- read_csv("combined_ssgsea_62sig_scaled.csv")
exp   <- tibble::column_to_rownames(exp, "...1")
meta1 <- read_csv("discovery_combined_metadata_all6.csv")


cluster_sig <- read_csv(
  "Kmeans_Consensus_Clustering_Combined_discovery.csv"
) %>%
  dplyr::select(Sig, Cluster_3)

cluster_1 <- cluster_sig %>%
  filter(Cluster_3 == 1) %>%
  pull(Sig)

cluster_2 <- cluster_sig %>%
  filter(Cluster_3 == 2) %>%
  pull(Sig)

cluster_3 <- cluster_sig %>%
  filter(Cluster_3 == 3) %>%
  pull(Sig)

# --------------------------- Align Samples -------------------------------- #

keep  <- intersect(meta1$PATIENT_ID, rownames(exp))
exp   <- exp[rownames(exp) %in% keep, ]
meta1 <- meta1[meta1$PATIENT_ID %in% keep, ]
exp   <- exp[match(meta1$PATIENT_ID, rownames(exp)), ]
meta1 <- tibble::column_to_rownames(meta1, var = "PATIENT_ID")
meta1 <- meta1[, c("Dataset", "PAM50_SUBTYPE", "TNBC_TYPE_4", "TNBC_TYPE_6", "BURSTEIN")]
colnames(meta1) <- c("Dataset", "PAM50", "TNBCtype4", "TNBCtype6", "Burstein")

# ---------------------- Calculate Subtype Averages ------------------------ #

exp_long <- exp %>%
  tibble::rownames_to_column("sample") %>%
  pivot_longer(-sample, names_to = "signature", values_to = "ssgsea") %>%
  left_join(meta1 %>% tibble::rownames_to_column("sample"), by = "sample")

summarise_subtype <- function(data, subtype_col, subtype_label) {
  data %>%
    group_by(signature, subtype = .data[[subtype_col]]) %>%
    summarise(
      mean_ssgsea = mean(ssgsea, na.rm = TRUE),
      n_patients  = n_distinct(sample),
      .groups     = "drop"
    ) %>%
    filter(!is.na(subtype), subtype != "UNS") %>%
    mutate(subtype_class = subtype_label)
}

dot_data <- bind_rows(
  summarise_subtype(exp_long, "PAM50",     "PAM50"),
  summarise_subtype(exp_long, "TNBCtype4", "TNBCtype-4"),
  summarise_subtype(exp_long, "TNBCtype6", "TNBCtype-6"),
  summarise_subtype(exp_long, "Burstein",  "Burstein")
)

dot_data <- dot_data %>%
  left_join(cluster_sig, by = c("signature" = "Sig")) %>%
  mutate(
    Cluster_3 = factor(
      Cluster_3,
      levels = c(1,2,3),
      labels = c("Cluster 1","Cluster 2","Cluster 3")
    )
  )

# ------------------------ Order Signatures -------------------------------- #

sig_mat    <- as.matrix(exp)
sig_levels <- cluster_sig %>%
  arrange(Cluster_3, Sig) %>%
  pull(Sig)
dot_data$signature <- factor(dot_data$signature, levels = rev(sig_levels))

dot_data$subtype_class <- factor(dot_data$subtype_class,
                                 levels = c("TNBCtype-4","TNBCtype-6","Burstein", "PAM50"))

# Prefix subtype with class so e.g. BL1 in TNBCtype-4 and BL1 in TNBCtype-6
# are treated as completely separate factor levels by ggplot2.
# We strip the prefix back off in scale_x_discrete(labels=...) for display.

dot_data <- dot_data %>%
  mutate(
    subtype_uid = paste0(as.character(subtype_class), ".", subtype)
  )

# Build ordered levels in the exact column order we want left-to-right
uid_levels <- c(
  paste0("TNBCtype-4.",  c("BL1","BL2","LAR","M")),
  paste0("TNBCtype-6.",  c("BL1","BL2","IM","LAR","M","MSL")),
  paste0("Burstein.",    c("BLIA","BLIS","LAR","MES")),
  paste0("PAM50.",       c("Basal","Her2","LumA","LumB","Normal"))
)

dot_data$subtype_uid <- factor(dot_data$subtype_uid, levels = uid_levels)

# Drop anything that didn't match (safety net)
dot_data <- dot_data %>% filter(!is.na(subtype_uid))

# Label map: strip prefix for display
uid_labels <- setNames(sub("^[^.]+\\.", "", uid_levels), uid_levels)

shade_data <- dot_data %>%
  distinct(signature, subtype_uid, subtype_class, Cluster_3) %>%
  mutate(
    row_num = as.numeric(signature),
    fill_color = ifelse(row_num %% 2 == 0, "#F5F0EB", "#FAFAFA")
  )

# ----------------------- Configure Plot Scales ---------------------------- #

score_min <- floor(min(dot_data$mean_ssgsea,   na.rm = TRUE) * 4) / 4
score_max <- ceiling(max(dot_data$mean_ssgsea, na.rm = TRUE) * 4) / 4

pal_colors <- c("#1B4F72","#2980B9","#7FB3D3","#D6EAF8",
                "#FDFEFE",
                "#FADBD8","#E74C3C","#922B21","#641E16")
pal_vals   <- rescale(c(score_min, score_min*0.6, score_min*0.3, score_min*0.1,
                        0,
                        score_max*0.1, score_max*0.4, score_max*0.7, score_max))

score_breaks <- pretty(c(score_min, score_max), n = 8)
score_labels <- formatC(score_breaks, digits = 2, format = "f")

n_max    <- max(dot_data$n_patients)
n_breaks <- c(10, 25, 50, 100, 200, 350, 500)
n_breaks <- n_breaks[n_breaks <= n_max * 1.2]

cluster_colors <- c(
  "Cluster 1" = "tan4",   # muted teal-blue
  "Cluster 2" = "darkkhaki",   # soft burnt orange
  "Cluster 3" = "pink3"    # dusty purple
)


subtype_colors <- c(
  "TNBCtype-4" = "#6B9C8E",
  "TNBCtype-6" = "darkslategrey",
  "Burstein"   = "#A08FBF",
  "PAM50"      = "#C08A5A"
)

# --------------------------- Generate Plot ------------------------------- #

p <- ggplot(dot_data,
            aes(x     = subtype_uid,
                y     = signature,
                size  = n_patients,
                color = mean_ssgsea)) +
  
  # Alternating row shading — width = 1 to avoid panel distortion
  geom_tile(data = shade_data,
            aes(x = subtype_uid, y = signature, fill = fill_color),
            color  = NA,
            width  = 1,
            height = 0.92,
            inherit.aes = FALSE) +
  scale_fill_identity() +
  
  # Dots
  geom_point(alpha = 0.93, stroke = 0.25) +
  
  # Strip prefix from x-axis labels
  scale_x_discrete(labels = uid_labels) +
  
  # ── Color bar ──
  scale_color_gradientn(
    colours = pal_colors,
    values  = pal_vals,
    limits  = c(score_min, score_max),
    breaks  = score_breaks,
    labels  = score_labels,
    name    = "Mean ssGSEA\nZ-Score",
    guide   = guide_colorbar(
      title.position  = "top",
      title.hjust     = 0.5,
      barwidth        = unit(0.8, "cm"),
      barheight       = unit(7,   "cm"),
      ticks.linewidth = 1,
      ticks.colour    = "grey25",
      frame.colour    = "grey25",
      frame.linewidth = 0.7
    )
  ) +
  
  # ── Size legend ──
  scale_size_area(
    max_size = 14,
    breaks   = n_breaks,
    labels   = as.character(n_breaks),
    name     = "Patients (n)",
    guide    = guide_legend(
      title.position = "top",
      title.hjust    = 0.5,
      override.aes   = list(color = "grey35", alpha = 0.85, fill = NA),
      keyheight      = unit(1.1, "cm"),
      byrow          = TRUE
    )
  ) +
  
  # ── Facets ──
  facet_grid2(
    rows = vars(Cluster_3),
    cols = vars(subtype_class),
    scales = "free",
    space  = "free",
    strip = strip_themed(
      
      # Row strips (clusters)
      background_y = elem_list_rect(
        fill = cluster_colors
      ),
      
      text_y = elem_list_text(
        colour = "white",
        face = "bold",
        size = 30
      ),
      
      # Column strips (subtype systems)
      background_x = elem_list_rect(
        fill = subtype_colors
      ),
      
      text_x = elem_list_text(
        colour = "white",
        face = "bold",
        size = 30
      )
      
    )
  ) +
  
  # ── Theme ──
  theme_minimal(base_size = 14) +
  theme(
    panel.background = element_rect(fill = "#FAFAFA", color = NA),
    panel.grid       = element_blank(),
    panel.border     = element_rect(color = "grey75", fill = NA, linewidth = 0.6),
    panel.spacing.x  = unit(1.0, "lines"),
    panel.spacing.y = unit(2.0, "lines"),
    
    strip.background = element_rect(fill = "grey12", color = NA),
    strip.text.x     = element_text(color  = "white",
                                    face   = "bold",
                                    size   = 30,
                                    margin = margin(t = 7, b = 7)),
    
    strip.text.y = element_text(color = "white", face  = "bold",size  = 30, angle = 90),
    
    axis.text.x  = element_text(angle  = 35,
                                hjust  = 1,
                                vjust  = 1,
                                size   = 28,
                                # face   = "bold",
                                color  = "grey15"),
    axis.ticks.x = element_line(color = "grey60", linewidth = 0.4),
    
    axis.text.y  = element_text(size   = 28,
                                # face   = "bold",
                                color  = "grey10",
                                margin = margin(r = 3)),
    axis.ticks.y = element_blank(),
    axis.title   = element_blank(),
     
    legend.position   = "right",
    legend.box        = "vertical",
    legend.spacing.y  = unit(0.9, "cm"),
    legend.title      = element_text(size = 26, color = "grey10"),
    legend.text       = element_text(size = 24, color = "grey20"),
    legend.margin     = margin(l = 8),
    plot.margin   = margin(18, 18, 12, 18)
  ) 
# ---------------------------- Save Figure -------------------------------- #

ggsave(
  "Figure_2C.png",
  plot   = p,
  width  = 30,
  height = 29,
  dpi    = 600,
  bg     = "transparent"
)
message("✓  Saved: Dotplot_ssgsea_62sig_ALL.png")

