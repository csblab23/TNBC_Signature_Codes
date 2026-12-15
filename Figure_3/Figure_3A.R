# =============================================================================
#              Consensus K-means Clustering of Prognostic Signatures
# =============================================================================
# Description:
# This script performs consensus K-means clustering of prognostic
# signature enrichment scores derived from ssGSEA, SingScore, or
# RiskScore matrices.
#
# Workflow:
#   1. Perform consensus K-means clustering (K = 2–5)
#   2. Generate consensus clustering diagnostics:
#        - Cumulative Distribution Function (CDF) plots
#        - Delta area plots
#        - Silhouette plots
#   3. Extract cluster assignments for each signature
#   4. Visualize clustering structure using PCA
#
# Inputs:
#   - Signature score matrix (signatures × samples)
#
# Outputs:
#   - Consensus clustering results
#   - Cluster assignment tables
#   - CDF and Delta area plots
#   - Silhouette plots
#   - PCA visualizations of consensus clusters
#
# Manuscript:
#   - Figure 2A
#
# =============================================================================

# ----------------------------- Load Libraries ------------------------------ #

library(GEOquery)
library(limma)
library(tidyverse)
library(readr)
library(readxl)
library(data.table)
library(dplyr)
library(edgeR)
library(ggfortify)
library(sva)
library(factoextra)
library(ggforce)
library(ConsensusClusterPlus)
library(cluster)

set.seed(12345678.9)
setwd("~/SIGNATURE_SCRIPTS_GITHUB/Supplementary_Figure_4")

cluster_colors <- c("tan4","darkkhaki","pink3","cadetblue3","mediumpurple")


# =============================================================================
#                              Load Input Data
# =============================================================================

# Name of dataframe (used in output filenames)
Dataframe <- "Combined_discovery"

# read the score matrix 
us_mat <- read_csv('combined_ssgsea_62sig_scaled.csv')
us_mat <- tibble::column_to_rownames(us_mat,"...1")

# =============================================================================
#                             Consesnus Kmean Clustering
# =============================================================================

## tutorial referenced
## https://github.com/hamidghaedi/Unsupervised_Clustering_for_Gene_Expression_data

matrix <- t(us_mat)
consensus_mat <- matrix

km_consensus_clusters = ConsensusClusterPlus(
  t(consensus_mat),
  maxK=5,
  reps=100,
  pItem=0.8,
  pFeature=1,
  title="Kmeans_Consensus/",
  clusterAlg="km",
  distance="euclidean",
  seed=12345678.9,
  plot="png"
)

#  Extract CDF data
cdf_list <- lapply(2:5, function(K) {
  
  cm <- km_consensus_clusters[[K]]$consensusMatrix
  
  # take upper triangle (avoid duplicates)
  vals <- cm[upper.tri(cm)]
  
  # compute CDF
  ecdf_fun <- ecdf(vals)
  
  x <- seq(0, 1, length.out = 100)
  y <- ecdf_fun(x)
  
  data.frame(
    ConsensusIndex = x,
    CDF = y,
    K = paste0("K=", K)
  )
})

cdf_df <- dplyr::bind_rows(cdf_list)

# CDF Plot 

p_cdf <- ggplot(cdf_df, aes(x = ConsensusIndex, y = CDF, color = K)) +
  
  geom_line(size = 1.5) +
  
  scale_color_manual(values = cluster_colors[2:5]) +
  
  labs(
    # title = "Consensus Clustering CDF",
    x = "Consensus Index",
    y = "CDF",
    color = "Cluster"
  ) +
  
  theme_classic(base_size = 20) +
  
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 26),
    axis.title = element_text(face = "bold", size = 22),
    axis.text = element_text(size = 18, color = "black"),
    legend.title = element_text(face = "bold", size = 14),
    legend.text = element_text(size = 12),
    legend.position = "bottom",
    axis.line = element_line(linewidth = 1),
    axis.ticks = element_line(linewidth = 1)
  )

# Delta Area Calculation

area_df <- cdf_df %>%
  group_by(K) %>%
  arrange(ConsensusIndex) %>%
  summarise(area = sum(diff(ConsensusIndex) * (CDF[-1] + CDF[-length(CDF)]) / 2))

# Compute delta
area_df <- area_df %>%
  arrange(K) %>%
  mutate(
    delta = c(area[1], diff(area))   
  )

#  Delta Area Plot

p_delta <- ggplot(area_df, aes(x = K, y = delta, group = 1)) +
  
  geom_line(color = "black", linewidth = 1.2) +
  
  geom_point(
    aes(color = K),
    size = 5
  ) +
  
  scale_color_manual(values = cluster_colors[2:5]) +
  
  labs(
    x = "Number of Clusters (K)",
    y = "Delta Area"
  ) +
  
  theme_classic(base_size = 20) +
  
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 26),
    axis.title = element_text(face = "bold", size = 22),
    axis.text = element_text(size = 18, color = "black"),
    legend.position = "none",
    axis.line = element_line(linewidth = 1),
    axis.ticks = element_line(linewidth = 1)
  )

# =============================================================================
#                              Extract Kmeans Cluster Labels
# =============================================================================

kmeans_cc2_clusters <- km_consensus_clusters[[2]][["consensusClass"]]
kmeans_cc3_clusters <- km_consensus_clusters[[3]][["consensusClass"]]
kmeans_cc4_clusters <- km_consensus_clusters[[4]][["consensusClass"]]
kmeans_cc5_clusters <- km_consensus_clusters[[5]][["consensusClass"]]

sig_names <- names(kmeans_cc2_clusters)

df_clusters_km_consensus <- data.frame(
  Sig = sig_names,
  Cluster_2 = kmeans_cc2_clusters,
  Cluster_3 = kmeans_cc3_clusters,
  Cluster_4 = kmeans_cc4_clusters,
  Cluster_5 = kmeans_cc5_clusters
)

print(df_clusters_km_consensus)

filename <- paste(
  "Kmeans_Consensus_Clustering_",
  Dataframe,
  ".csv",
  sep=""
)

write.csv(df_clusters_km_consensus, filename)

# =============================================================================
#                              SILHOUETTE PLOTS
# =============================================================================

plot_list_kmeans <- list()

for (K in 2:5) {
  
  clustering_result <- km_consensus_clusters[[K]]
  
  cluster_assignments <- clustering_result[[3]]
  
  distance_matrix <- as.matrix(1 - clustering_result[[4]])
  
  silhouette_values <- silhouette(cluster_assignments, dist = distance_matrix)
  
  avg_sil_width <- mean(silhouette_values[, "sil_width"])
  
  plot_title <- paste(
    "Silhouette Plot for K =", K,
    "\nAvg Silhouette Width =", round(avg_sil_width, 3)
  )
  
  plot_list_kmeans[[K - 1]] <- fviz_silhouette(
    silhouette_values,
    palette=cluster_colors,
    ggtheme=theme_classic(),
    main=plot_title
  )
}


sil_kmeans_plot <- grid.arrange(grobs = plot_list_kmeans, ncol = 2, nrow = 2)

# =============================================================================
#                              PCA PLOTS - KMEANS CONSENSUS
# =============================================================================

pca <- prcomp(t(us_mat))

pca_data_base <- data.frame(pca$x)

pc1_variance <- round(100 * summary(pca)$importance[2,1],1)
pc2_variance <- round(100 * summary(pca)$importance[2,2],1)

# cluster_colors <- c("red","dodgerblue1","seagreen","palevioletred1","orange")
cluster_colors <- c("tan4","darkkhaki","pink3","cadetblue3","mediumpurple")


pca_plots_kmeans <- list()

# ---- Loop through K ----
for (K in 2:5) {
  
  cluster_obj <- km_consensus_clusters[[K]]
  
  cluster_assignments <- cluster_obj$consensusClass
  
  cluster_assignments <- cluster_assignments[rownames(pca_data_base)]
  
  pca_data <- pca_data_base
  pca_data$Cluster <- factor(cluster_assignments)
  
  p <- ggplot(pca_data, aes(x = PC1, y = PC2)) +
    
    geom_mark_ellipse(
      aes(fill = Cluster, color = Cluster),
      expand = unit(1.5,"mm"),
      alpha = 0.15,
      linewidth = 1.2,
      show.legend = FALSE
    ) +
    
    geom_point(
      aes(color = Cluster),
      size = 6,
      stroke = 0.6
    ) +
    
    scale_color_manual(values = cluster_colors) +
    scale_fill_manual(values = cluster_colors) +
    
    labs(
      title = paste0("Consensus K-means clustering (K = ", K, ")"),
      x = paste0("PC1 (", pc1_variance, "% variance)"),
      y = paste0("PC2 (", pc2_variance, "% variance)"),
      color = "Cluster"
    ) +
    
    theme_classic(base_size = 18) +
    
    theme(
      plot.title = element_text(
        hjust = 0.5,
        size = 24
      ),
      
      axis.title = element_text(
        size = 20
      ),
      
      axis.text = element_text(
        size = 20,
        color = "black"
      ),
      
      legend.title = element_text(
        size = 20
      ),
      
      legend.text = element_text(
        size = 18
      ),
      
      legend.position = "right",
      
      axis.line = element_line(
        linewidth = 1
      ),
      
      axis.ticks = element_line(
        linewidth = 0.8
      )
    )
  
  pca_plots_kmeans[[paste0("K",K)]] <- p
}

combined_pca <- gridExtra::grid.arrange(
  grobs = pca_plots_kmeans,
  nrow = 2
)

ggsave(
  paste0("Consensus_Kmeans_PCA_",Dataframe,".png"),
  combined_pca,
  width = 16,
  height = 14,
  dpi = 600
)

