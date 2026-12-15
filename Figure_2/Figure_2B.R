# =============================================================================
#               Frequency Analysis of Prognostic Signature Genes
# =============================================================================
# Description:
# This script identifies the most frequently occurring genes across
# the 62 published prognostic signatures and generates a horizontal bar plot.
#
# Manuscript:
#   - Figure 1B
#
# =============================================================================

# ----------------------------- Load Libraries ------------------------------ #

library(readxl)
library(dplyr)
library(ggplot2)

# ------------------------------- Set Seed --------------------------------- #

set.seed(12345678.9)

# ----------------------- Load Signature Table ----------------------------- #

signatures <- read_excel(
  "FINAL_SIGNATURES_TABLES.xlsx"
) %>%
  dplyr::select(
    Prognostic_ID,
    Gene_names
  )

all_genes_flat <- unlist(
  strsplit(
    signatures$Gene_names,
    ",\\s*"
  )
)
all_genes_flat <- gsub(
  "[^A-Za-z0-9_]",
  "",
  all_genes_flat
)

# Compute gene frequencies
gene_freq <- as.data.frame(
  table(all_genes_flat)
)

colnames(gene_freq) <- c(
  "Gene",
  "Frequency"
)

# Select Top Frequent Genes
n <- 38

top_genes <- gene_freq %>%
  arrange(
    desc(Frequency)
  ) %>%
  slice_head(n = n)


# Order Genes for Plotting
top_genes$Gene <- factor(
  top_genes$Gene,
  levels = top_genes$Gene[
    order(-top_genes$Frequency)
  ]
)

# Define Colors
freq_colors <- c(
  "7" = "#4A90A4",
  "4" = "tomato4",
  "3" = "#E76F51",
  "2" = "#F9C74F"
)

top_genes$Frequency_f <- factor(
  top_genes$Frequency
)

# Generate Plot
p <- ggplot(
  top_genes,
  aes(
    x = Gene,
    y = Frequency,
    fill = Frequency_f
  )
) +
  
  geom_bar(
    stat = "identity",
    width = 0.8
  ) +
  
  scale_fill_manual(
    values = freq_colors,
    guide = "none",
    drop = FALSE
  ) +
  
  theme_classic(
    base_size = 10
  ) +
  
  labs(
    x = "Gene",
    y = "Number of Signatures"
  ) +
  
  scale_y_continuous(
    breaks = seq(
      0,
      max(top_genes$Frequency) + 1,
      by = 1
    )
  ) +
  
  expand_limits(
    y = max(top_genes$Frequency) + 1
  ) +
  
  coord_flip() +
  
  theme(
    
    axis.text.x = element_text(
      hjust = 1,
      colour = "grey0",
      vjust = 0.5
    ),
    
    axis.text.y = element_text(
      colour = "grey0",
      face = "italic"
    ),
    
    axis.title.y = element_text(
      colour = "grey0",
      size = 10
    ),
    
    axis.title.x = element_text(
      colour = "grey0",
      size = 10
    )
  )


# Save PNG Plot
ggsave(
  "Figure_1B.png",
  plot = p,
  width = 3,
  height = 5,
  dpi = 600
)
