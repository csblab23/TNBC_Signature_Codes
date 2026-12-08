# =============================================================================
#                   Repeated MaxStat Cutoff Estimation
# =============================================================================
# Description:
# This script performs repeated MaxStat-based cutoff estimation for
# Survival (EFS) data, and directly computes the per-dataset median
# cutoff 
#
# Workflow:
#   1. Load metadata and score matrices
#   2. Construct EFS variables from RFS/MFS information
#   3. Perform repeated subsampling (1000 iterations) per dataset
#   4. Compute optimal MaxStat cutoffs for each signature, per iteration
#   5. Directly summarise to per-dataset median cutoffs (in memory)
#   6. Merge across datasets and compute the final consensus median cutoff
#
# Survival Endpoint:
#   EFS = RFS if available, otherwise MFS
#
# Output:
#   A single combined table with one row per Gene/Signature, containing
#   median_maxstat_<dataset> for each cohort plus a final_cutoff column
#
# Used for Cutoff of ssGSEA, SingScore and RiskScore - EFS
# =============================================================================


# ----------------------------- Load Libraries ------------------------------ #
library('tidyverse')
library('maxstat')
library('dplyr')
library('data.table')
library('readr')
library('ggfortify')
library('ComplexHeatmap')
library('survival')
library('survminer')

# ------------------------------- Set Seed --------------------------------- #
set.seed(12345678.9)

# ----------------------------- Load Metadata ------------------------------- #
full_meta <- read_csv('Metadata/discovery_combined_metadata_all6.csv')
full_meta <- as.data.frame(full_meta)
rownames(full_meta) <- full_meta$PATIENT_ID

full_meta <- full_meta[!is.na(full_meta$EFS_STATUS) & !is.na(full_meta$EFS_TIME), ]
full_meta <- full_meta[,c("PATIENT_ID","EFS_STATUS","EFS_TIME","Dataset")]

# --------------------------- Load Score Matrix ------------------------- #
score_result <- read_csv('Discovery_ssgsea_62sigs_scaled.csv') #change according to score type
score_result <- tibble::column_to_rownames(score_result, var = "...1")

# Get all unique datasets
all_datasets <- unique(full_meta$Dataset)

# =============================================================================
#      Run Dataset-wise MaxStat Analysis and Directly Summarise to Medians
# =============================================================================

cutoff_tables <- list()

for (Dataset in all_datasets) {
  cat("\nProcessing dataset:", Dataset, "\n")
  
  # Filter for current dataset
  meta <- full_meta[full_meta$Dataset == Dataset, ]
  
  # Overlapping samples
  keep_samps <- intersect(meta$PATIENT_ID, rownames(score_result))
  meta <- meta[meta$PATIENT_ID %in% keep_samps, ]
  ssgsea <- score_result[keep_samps, ]
  rownames(meta) <- meta$PATIENT_ID
  
  # Merge
  mm <- merge(meta, ssgsea, by = 0)
  rownames(mm) <- mm$Row.names
  mm$EFS_STATUS <- as.numeric(mm$EFS_STATUS)
  mm$EFS_TIME <- as.numeric(mm$EFS_TIME)
  gene_names <- colnames(mm)[6:ncol(mm)]
  
  # Init cutoff DF (kept in memory only -- not written to disk)
  gene_cutoff_df <- data.frame(Gene = character(), Maxstat_Cutoff = numeric(), Run = numeric(), stringsAsFactors = FALSE)
  
  # Repeat 1000 times
  for(run in 1:1000) {
    n_total_target <- floor(nrow(mm) * 0.5)
    min_sample <- mm %>% group_by(Dataset) %>% slice_sample(prop = 0.1) %>% ungroup()
    remaining_pool <- mm[!(mm$Row.names %in% min_sample$Row.names), ]
    n_remaining <- n_total_target - nrow(min_sample)
    remaining_sample <- remaining_pool %>% slice_sample(n = n_remaining)
    mm_sample <- bind_rows(min_sample, remaining_sample)
    rownames(mm_sample) <- mm_sample$Row.names
    
    for (gene in gene_names) {
      tryCatch({
        gene_expr <- mm_sample[, gene]
        gene_expr <- unlist(gene_expr)
        mod_maxstat <- maxstat.test(Surv(mm_sample$EFS_TIME, mm_sample$EFS_STATUS) ~ gene_expr, data = mm_sample, smethod = "LogRank")
        new_row <- data.frame(Gene = gene, Maxstat_Cutoff = mod_maxstat$estimate, Run = run, stringsAsFactors = FALSE)
        gene_cutoff_df <- rbind(gene_cutoff_df, new_row)
      }, error = function(e) {
        cat(sprintf("Error in run %d for gene %s: %s\n", run, gene, e$message))
      })
    }
  }
  
  # ---- Directly summarise to per-dataset median (no intermediate CSV) ---- #
  median_col_name <- paste0("median_maxstat_", tolower(Dataset))
  
  dataset_median_df <- gene_cutoff_df %>%
    group_by(Gene) %>%
    summarise(
      median_maxstat = median(Maxstat_Cutoff),
      .groups = "drop"
    ) %>%
    rename(!!median_col_name := median_maxstat)
  
  cutoff_tables[[Dataset]] <- dataset_median_df
}

# =============================================================================
#                       Merge Cutoff Summary Tables
# =============================================================================

combined_data <- Reduce(
  function(x, y) merge(
    x,
    y,
    by = "Gene",
    all = TRUE
  ),
  cutoff_tables
)

# =============================================================================
#                     Calculate Consensus Median Cutoff
# =============================================================================

combined_data$final_cutoff <- apply(
  combined_data[, -1],
  1,
  median,
  na.rm = TRUE
)

# =============================================================================
#                             Save Output Table
# =============================================================================

write.csv(
  combined_data,
  "median_cutoff_62sig_ssgsea_EFS.csv",
  row.names = FALSE
)