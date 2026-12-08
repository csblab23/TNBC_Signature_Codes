# =============================================================================
#              Overview Heatmap for Published TNBC Signatures
# =============================================================================
# Description:
# This script generates a ComplexHeatmap visualization showing:
#
#   1. Dataset usage across prognostic signatures
#   2. Discovery vs validation cohort usage
#   3. Number of genes per signature
#   4. Survival endpoint categories
#
# Outputs:
#   - Heatmap PNG
#   - Combined legend PNG
#   - Ordered signature list
#
# Manuscript:
#   - Figure 1A
#
# =============================================================================


# ----------------------------- Load Libraries ------------------------------ #

library(readxl)
library(dplyr)
library(tidyr)
library(stringr)
library(purrr)
library(tibble)
library(ComplexHeatmap)
library(circlize)
library(grid)


# =============================================================================
#                              Load Input Data
# =============================================================================

signatures <- read_excel(
  "FINAL_SIGNATURES_TABLES.xlsx"
) %>%
  mutate(
    Prognostic_ID = as.character(Prognostic_ID)
  )


# =============================================================================
#                    Define Survival Endpoint Categories
# =============================================================================

signatures <- signatures %>%
  mutate(
    
    has_OS = grepl(
      "\\bOS\\b",
      Survival_info_developed
    ),
    
    has_other = grepl(
      "\\b(DFS|RFS|DMFS|PFS|MFS|DFI|EFS|PFI)\\b",
      Survival_info_developed
    ),
    
    Survival_Group = case_when(
      has_OS & has_other ~ "OS, EFS",
      has_OS & !has_other ~ "OS",
      !has_OS ~ "EFS"
    )
  ) %>%
  dplyr::select(
    -has_OS,
    -has_other
  )


# =============================================================================
#                        Compute Gene Counts per Signature
# =============================================================================

gene_counts <- signatures %>%
  transmute(
    Signature = Prognostic_ID,
    Gene_Count = sapply(
      strsplit(Gene_names, ",\\s*"),
      length
    )
  )

gene_count_vec <- gene_counts$Gene_Count
names(gene_count_vec) <- gene_counts$Signature


# =============================================================================
#                          Define Allowed Datasets
# =============================================================================

allowed_Dataset_info_bulk <- c(
  "TCGA",
  "FUSCC",
  "METABRIC",
  "GSE58812",
  "GSE103091",
  "GSE21653",
  "SCANB",
  "GSE81540",
  "SRR8518252",
  "SRP157974",
  "GSE96058"
)


# =============================================================================
#                       Helper Functions
# =============================================================================

# ---------------------- Standardize Dataset Names -------------------------- #

standardize_dataset_names <- function(x) {
  
  x <- gsub(
    "SRP157974|SRR8518252",
    "FUSCC",
    x
  )
  
  x <- gsub(
    "GSE103091",
    "GSE58812",
    x
  )
  
  x <- gsub(
    "GSE81540|GSE96058",
    "SCANB",
    x
  )
  
  return(x)
}


# -------------------- Extract Allowed/Other Datasets ---------------------- #

extract_allowed_or_other <- function(
    text,
    allowed
) {
  
  text <- gsub("[()]", "", text)
  
  parts <- unlist(
    strsplit(text, "[, ]+")
  )
  
  parts <- trimws(parts)
  
  parts <- parts[parts != ""]
  
  allowed_found <- parts[
    toupper(parts) %in% toupper(allowed)
  ]
  
  other_found <- parts[
    !toupper(parts) %in% toupper(allowed)
  ]
  
  if (length(other_found) > 0) {
    
    allowed_found <- c(
      allowed_found,
      "OTHERS"
    )
  }
  
  unique(allowed_found)
}


# =============================================================================
#                         Standardize Dataset Columns
# =============================================================================

signatures <- signatures %>%
  mutate(
    Dataset_info_bulk = standardize_dataset_names(
      Dataset_info_bulk
    ),
    
    Validation_Dataset = standardize_dataset_names(
      Validation_Dataset
    )
  )


# =============================================================================
#                        Discovery Dataset Matrix
# =============================================================================

df_discovery <- signatures %>%
  mutate(
    Dataset_info_bulk = map(
      Dataset_info_bulk,
      extract_allowed_or_other,
      allowed = allowed_Dataset_info_bulk
    )
  ) %>%
  unnest(Dataset_info_bulk) %>%
  transmute(
    Signature = Prognostic_ID,
    Dataset = Dataset_info_bulk,
    UsedFor = 1
  )


# =============================================================================
#                        Validation Dataset Matrix
# =============================================================================

df_validation <- signatures %>%
  mutate(
    Validation_Dataset = map(
      Validation_Dataset,
      extract_allowed_or_other,
      allowed = allowed_Dataset_info_bulk
    )
  ) %>%
  unnest(Validation_Dataset) %>%
  transmute(
    Signature = Prognostic_ID,
    Dataset = Validation_Dataset,
    UsedFor = 2
  )


# =============================================================================
#                     Combine Discovery + Validation Usage
# =============================================================================

combined_usage <- bind_rows(
  df_discovery,
  df_validation
) %>%
  group_by(
    Signature,
    Dataset
  ) %>%
  summarise(
    UsedFor = sum(UsedFor),
    .groups = "drop"
  ) %>%
  mutate(
    UsedFor = case_when(
      UsedFor == 3 ~ 3,
      UsedFor == 2 ~ 2,
      UsedFor == 1 ~ 1,
      TRUE ~ 0
    )
  )


# =============================================================================
#                            Dataset Display Order
# =============================================================================

dataset_order <- c(
  "TCGA",
  "FUSCC",
  "SCANB",
  "METABRIC",
  "GSE58812",
  "GSE21653",
  "OTHERS"
)


# =============================================================================
#                          Build Usage Matrix
# =============================================================================

usage_mat <- expand_grid(
  Signature = signatures$Prognostic_ID,
  Dataset = dataset_order
) %>%
  left_join(
    combined_usage,
    by = c("Signature", "Dataset")
  ) %>%
  replace_na(
    list(UsedFor = 0)
  ) %>%
  pivot_wider(
    names_from = Dataset,
    values_from = UsedFor
  ) %>%
  column_to_rownames("Signature") %>%
  as.matrix()


# =============================================================================
#                             Define Colors
# =============================================================================

usage_cols <- c(
  "0" = "ivory1",
  "1" = "chocolate4",
  "2" = "rosybrown",
  "3" = "khaki3"
)

surv_colors <- c(
  "OS" = "pink",
  "EFS" = "#B07AA1",
  "OS, EFS" = "#76B7B2"
)


# =============================================================================
#                      Order Signatures by Gene Count
# =============================================================================

sig_order <- names(
  sort(
    gene_count_vec,
    decreasing = TRUE
  )
)

sig_order <- sig_order[
  sig_order %in% rownames(usage_mat)
]

usage_mat <- usage_mat[
  sig_order,
  ,
  drop = FALSE
]


# =============================================================================
#                         Create Survival Annotation
# =============================================================================

survival_vector <- signatures$Survival_Group

names(survival_vector) <- signatures$Prognostic_ID

survival_vector <- survival_vector[
  rownames(usage_mat)
]


# =============================================================================
#                           Final Matrix Formatting
# =============================================================================

usage_mat <- t(usage_mat)

rownames(usage_mat)[
  rownames(usage_mat) == "SCANB"
] <- "SCAN-B"


# =============================================================================
#                             Create Heatmap
# =============================================================================

# Top annotation (gene count only)
top_anno <- HeatmapAnnotation(
  
  `No. of genes` = anno_barplot(
    
    gene_count_vec[colnames(usage_mat)],
    
    gp = gpar(fill = "slategray2"),
    
    border = FALSE,
    
    add_numbers = TRUE,
    
    numbers_rot = 0,
    
    numbers_gp = gpar(
      fontsize = 8,
      fontface = "bold",
      col = "black"
    ),
    
    axis_param = list(
      gp = gpar(
        col = "white",
        lwd = 1.2
      )
    ),
    
    height = unit(3, "cm")
  ),
  
  show_annotation_name = FALSE
)


bottom_anno <- HeatmapAnnotation(
  
  Survival = survival_vector[
    colnames(usage_mat)
  ],
  
  col = list(
    Survival = surv_colors
  ),
  
  simple_anno_size = unit(8, "mm"),
  
  annotation_name_gp = gpar(
    fontsize = 12
  ),
  
  border = TRUE,
  
  show_legend = FALSE
)

# heatmap
ht <- Heatmap(
  usage_mat,
  name = "Usage",
  col = usage_cols,
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  rect_gp = gpar(
    col = "white",
    lwd = 0.6
  ),
  show_column_names = TRUE,
  show_row_names = TRUE,
  row_names_gp = gpar(
    fontsize = 12
  ),
  column_names_gp = gpar(
    fontsize = 8
  ),
  column_names_rot = 90,
  show_heatmap_legend = FALSE,
  top_annotation = top_anno,
  bottom_annotation = bottom_anno,
  gap = unit(5, "mm")
)


# Save Heatmap
png(
  "Figure_1A.png",
  width = 2800,
  height = 1600,
  res = 300,
  bg = "transparent",
  type = "cairo"
)

grid.newpage()

draw(ht)

decorate_heatmap_body("Usage", {
  
  grid.rect(
    gp = gpar(
      col = "black",
      fill = NA,
      lwd = 2
    )
  )
})

dev.off()

# Create Legends
lgd_survival <- Legend(
  
  at = names(surv_colors),
  
  labels = names(surv_colors),
  
  title = "Survival Endpoint",
  
  type = "grid",
  
  legend_gp = gpar(
    fill = surv_colors,
    col = "black"
  ),
  
  direction = "horizontal",
  
  nrow = 1,
  
  title_position = "topcenter",
  
  labels_gp = gpar(
    fontsize = 12
  ),
  
  title_gp = gpar(
    fontsize = 14
  ),
  
  gap = unit(4, "mm")
)


lgd_usage <- Legend(
  
  at = c(0, 1, 2, 3),
  
  labels = c(
    "Not used",
    "Discovery",
    "Validation",
    "Discovery + Validation"
  ),
  
  title = "Dataset usage",
  
  type = "grid",
  
  legend_gp = gpar(
    fill = usage_cols[c("0", "1", "2", "3")],
    col = "black"
  ),
  
  direction = "horizontal",
  
  nrow = 2,
  
  by_row = TRUE,
  
  title_position = "topcenter",
  
  labels_gp = gpar(
    fontsize = 12
  ),
  
  title_gp = gpar(
    fontsize = 14
  ),
  
  gap = unit(2, "mm")
)

# Combine and Save Legends
combined_lgd <- packLegend(
  lgd_usage,
  lgd_survival,
  direction = "horizontal",
  gap = unit(15, "mm")
)

png(
  "Figure_1A_legend.png",
  width = 2000,
  height = 450,
  res = 300,
  bg = "transparent",
  type = "cairo"
)

grid.newpage()

draw(combined_lgd)

dev.off()

