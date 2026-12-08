# =============================================================================
#          Hallmark Pathway Enrichment of Signature Clusters
# =============================================================================
# Description:
# This script characterizes the biological programs represented by
# consensus clusters of published TNBC prognostic signatures.
#
# Signature clusters derived from consensus K-means clustering are
# decomposed into their constituent upregulated and downregulated genes.
# Over-representation analysis (ORA) is then performed against Hallmark
# gene sets using clusterProfiler to identify pathways enriched within
# each signature cluster.
#
# Enrichment results are visualized separately for upregulated and
# downregulated gene components, allowing comparison of the dominant
# biological processes associated with each signature cluster.
#
# Inputs:
#   - Consensus clustering assignments of prognostic signatures
#   - Upregulated signature gene sets
#   - Downregulated signature gene sets
#   - Hallmark gene sets (MSigDB)
#   - Discovery cohort expression matrix (background universe)
#
# Outputs:
#   - Hallmark enrichment results table
#   - Cluster-level Hallmark enrichment dot plot
#
# Manuscript:
#   - Figure 2B
#
# =============================================================================

# ----------------------------- Load Libraries ------------------------------ #

library(readr)
library(qusage)
library(dplyr)
library(ggplot2)

set.seed(12345678.9)

# ------------------------------ Load Data --------------------------------- #

upreg    <- read.gmt("high_risk_gene_62_sigs.gmt")
downreg  <- read.gmt("low_risk_genes_62_sigs.gmt")

cluster_sig <- read_csv(
  "Kmeans_Consensus_Clustering_Combined_discovery.csv"
) %>%
  dplyr::select(Sig, Cluster_3)

cluster_1 <- cluster_sig %>% filter(Cluster_3 == "1")
cluster_2 <- cluster_sig %>% filter(Cluster_3 == "2")
cluster_3 <- cluster_sig %>% filter(Cluster_3 == "3")

# ------------------------ Extract Cluster Genes --------------------------- #

get_genes_for_cluster <- function(sig_names, gmt) {
  present <- intersect(sig_names, names(gmt))
  if (length(present) == 0) {
    warning("No matching signatures found in GMT.")
    return(character(0))
  }
  unique(unlist(gmt[present], use.names = FALSE))
}

genes_c1_up   <- get_genes_for_cluster(cluster_1$Sig, upreg)
genes_c1_down <- get_genes_for_cluster(cluster_1$Sig, downreg)

genes_c2_up   <- get_genes_for_cluster(cluster_2$Sig, upreg)
genes_c2_down <- get_genes_for_cluster(cluster_2$Sig, downreg)

genes_c3_up   <- get_genes_for_cluster(cluster_3$Sig, upreg)
genes_c3_down <- get_genes_for_cluster(cluster_3$Sig, downreg)

cat("Cluster 1 UP:", length(genes_c1_up),  " DOWN:", length(genes_c1_down), "\n")
cat("Cluster 2 UP:", length(genes_c2_up),  " DOWN:", length(genes_c2_down), "\n")
cat("Cluster 3 UP:", length(genes_c3_up),  " DOWN:", length(genes_c3_down), "\n")

library(clusterProfiler)

# ------------------------- Load Hallmark Pathways ------------------------- #

hallmark <- read.gmt("h.all.v2025.1.Hs.symbols.gmt")

# term2gene for enricher
term2gene <- hallmark[, c("term", "gene")]
colnames(term2gene) <- c("term", "gene")

# ---------------------- Define Background Universe ------------------------ #

exp <- read_csv("Discovery_combined_expression_scaled.csv") 
exp <- tibble::column_to_rownames(exp, "...1")
universe <- rownames(exp)

cat("Universe size:", length(universe), "\n")

# Pathway sizes: total genes per hallmark pathway
# Used later to compute hits / pathway_size
hallmark_sizes <- term2gene %>%
  filter(gene %in% universe) %>%          # only genes measurable in your data
  group_by(term) %>%
  summarise(pathway_size = n_distinct(gene), .groups = "drop")

# --------------------- Run Over-Representation Analysis ------------------- #

run_ora <- function(genes, cluster_label, direction) {
  
  if (length(genes) == 0) {
    message("No genes for ", cluster_label, " ", direction)
    return(NULL)
  }
  
  enrich <- enricher(
    gene          = genes,
    TERM2GENE     = term2gene,
    universe      = universe,      # <-- custom background
    pAdjustMethod = "fdr",
    pvalueCutoff  = 1,
    qvalueCutoff  = 1
  )
  
  if (is.null(enrich)) return(NULL)
  
  df <- as.data.frame(enrich)
  if (nrow(df) == 0) return(NULL)
  
  # Parse clusterProfiler's Count column (= n genes from input in pathway)
  # and join pathway_size to compute hits / pathway_size
  df %>%
    left_join(hallmark_sizes, by = c("Description" = "term")) %>%
    mutate(
      cluster        = cluster_label,
      direction      = direction,
      # hits / total genes in that pathway
      GeneRatio_calc = Count / pathway_size
    ) %>%
    rename(
      pathway = Description,
      p_value = pvalue
    )
}

ora_c1_up   <- run_ora(genes_c1_up,   "Cluster_1", "UP")
ora_c1_down <- run_ora(genes_c1_down, "Cluster_1", "DOWN")

ora_c2_up   <- run_ora(genes_c2_up,   "Cluster_2", "UP")
ora_c2_down <- run_ora(genes_c2_down, "Cluster_2", "DOWN")

ora_c3_up   <- run_ora(genes_c3_up,   "Cluster_3", "UP")
ora_c3_down <- run_ora(genes_c3_down, "Cluster_3", "DOWN")

ora_all <- bind_rows(
  ora_c1_up, ora_c1_down,
  ora_c2_up, ora_c2_down,
  ora_c3_up, ora_c3_down
) %>%
  mutate(
    pathway    = gsub("HALLMARK_", "", pathway),
    pathway    = gsub("_", " ", pathway),
    Cluster    = gsub("_", " ", cluster),
    logPvalue  = -log10(p_value)
  ) %>%
  filter(p_value < 0.05) %>%
  filter(!pathway %in% c(
    "ALLOGRAFT REJECTION",
    "XENOBIOTIC METABOLISM",
    "APICAL JUNCTION",
    "SPERMATOGENESIS",
    "UV RESPONSE UP",
    "UV RESPONSE DN",
    "COAGULATION"
  ))

ora_all$direction <- factor(ora_all$direction, levels = c("UP", "DOWN"))

write.csv(ora_all,"ora_between_clusters_result.csv", row.names = F)

ora_all$pathway <- dplyr::recode(
  ora_all$pathway,
  "EPITHELIAL MESENCHYMAL TRANSITION" = "EMT",
  "IL6 JAK STAT3 SIGNALING" = "IL6/JAK/STAT3",
  "TGF BETA SIGNALING" = "TGFβ",
  "IL2 STAT5 SIGNALING" = "IL2/STAT5",
  "INTERFERON GAMMA RESPONSE" = "IFNγ RESPONSE",
  "PI3K AKT MTOR SIGNALING" = "PI3K/AKT/MTOR"
)

# shape map: UP = filled triangle up (24), DOWN = filled triangle down (25)
direction_shapes <- c("UP" = 24, "DOWN" = 25)

cluster_colors <- c(
  "Cluster 1" = "tan4",
  "Cluster 2" = "darkkhaki",
  "Cluster 3" = "pink3"
)

# -------------------------- Generate Dot Plot ----------------------------- #

ggplot(ora_all,
       aes(x     = Cluster,
           y     = reorder(pathway, logPvalue),
           fill  = Cluster,          # fill drives cluster colour on triangles
           shape = direction)) +     # shape drives UP/DOWN
  
  geom_point(aes(size = GeneRatio_calc),
             color = "grey20",       # thin dark stroke around every point
             stroke = 0.4) +
  
  facet_wrap(~direction, labeller = labeller(direction = c(
    UP   = "High-Risk genes",
    DOWN = "Low-Risk genes"
  ))) +
  
  scale_fill_manual(
    values = cluster_colors,
    name   = "Cluster"
  ) +
  
  scale_shape_manual(
    values = direction_shapes,
    guide  = "none"                  # direction already shown in facet label
  ) +
  
  scale_size(
    range  = c(1, 3),
    name   = "Gene ratio"
  ) +
  
  labs(x = NULL, y = NULL) +
  
  theme_classic(base_size = 13) +
  
  theme(
    # facet labels
    strip.text       = element_text(size = 11),
    strip.background = element_rect(fill = "grey95", color = "black", linewidth = 0.8),
    
    # axes
    axis.text.x  = element_text(size = 11,
                                angle = 90, hjust = 1, vjust = 1),
    axis.text.y  = element_text(size = 9, color = "black"),
    
    # panel border
    panel.border = element_rect(color = "black", fill = NA, linewidth = 1),
    panel.spacing = unit(0.2, "cm"),   # breathing room between UP / DOWN panels
    
    # legend — compact spacing
    legend.position   = "right",
    legend.title      = element_text(size = 10),
    legend.text       = element_text(size = 9),
    legend.key.height = unit(0.4, "cm"),   # tighten vertical gap between entries
    legend.spacing.y  = unit(0.2, "cm"),
    legend.box.spacing = unit(0.3, "cm"),
    
    plot.margin = margin(10, 5, 10, 5)
  ) +
  
  guides(
    fill = guide_legend(
      override.aes = list(shape = 21, size = 5),   # show circle in cluster legend
      byrow = TRUE
    ),
    size = guide_legend(
      override.aes = list(shape = 21),
      byrow = TRUE
    )
  )

ggsave(
  "Figure_2B.png",
  width  = 5.2,
  height = 4,
  dpi    = 600
)

