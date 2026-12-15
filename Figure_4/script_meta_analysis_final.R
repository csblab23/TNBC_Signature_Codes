# =======================================================================================
#                       Meta-analysis with Random Effects Model
# =======================================================================================
# Description:
# This script performs random-effects meta-analysis across multiple
# TNBC cohorts using multivariate Cox regression outputs.
#
# Features:
#   - Automatically loops through all cutoff datasets
#   - Skips missing or incomplete datasets gracefully
#   - Performs random-effects meta-analysis
#   - Computes pooled HR, CI, p-values, FDR, and heterogeneity
#
# Outputs:
#   Meta-analysis summary tables for each cutoff dataset
#
# !!! Please change input_dir and dataset_names_all according to the score/survival type
# Used for Univariate and Multivariate analysis of ssGSEA, SingScore and RiskScore
#
# =======================================================================================

# ----------------------------- Load Libraries ------------------------------ #

library(meta)
library(dplyr)
library(readr)
library(ggplot2)
library(tidyr)
library(tibble)


# ------------------------------- Set Seed --------------------------------- #

set.seed(12345678.9)


# -------------------------- Define Cutoff Sets ----------------------------- #

cutoff_sets <- c(
  "GSE58812",
  "FUSCC",
  "TCGA",
  "SCANB",
  "METABRIC",
  "GSE21653"
)


# ---------------------------- Define Input Path ---------------------------- #
# !!!!!! change according to score/survival type
input_dir <- "/ssGSEA/EFS_Cutoffs"


# =============================================================================
#                     Loop Through All Cutoff Datasets
# =============================================================================

for (Cutoff_Set in cutoff_sets) {
  
  cat("\n====================================================\n")
  cat("Running Meta-analysis for Cutoff Set:", Cutoff_Set, "\n")
  cat("====================================================\n")
  
  
  # -------------------------------------------------------------------------
  # Find Matching Files
  # -------------------------------------------------------------------------
  
  file_paths <- list.files(
    path = input_dir,
    pattern = paste0(Cutoff_Set, ".csv"),
    full.names = TRUE
  )
  
  
  # -------------------------------------------------------------------------
  # Skip if No Files Found
  # -------------------------------------------------------------------------
  
  if (length(file_paths) == 0) {
    
    cat("No files found for:", Cutoff_Set, "- Skipping\n")
    
    next
  }
  
  
  # -------------------------------------------------------------------------
  # Extract Dataset Names
  # -------------------------------------------------------------------------
  
  # !!!!!! change according to score/survival type
  dataset_names_all <- gsub(
    paste0(
      ".*Multivariable_62sigs_EFS_ssGSEA_|_",
      Cutoff_Set,
      ".csv"
    ),
    "",
    basename(file_paths)
  )
  
  
  # -------------------------------------------------------------------------
  # Read Input Files Safely
  # -------------------------------------------------------------------------
  
  all_data <- lapply(file_paths, function(f) {
    
    tryCatch({
      
      read.csv(f)
      
    }, error = function(e) {
      
      cat("Error reading file:", f, "\n")
      
      return(NULL)
    })
  })
  
  
  # Remove failed files
  valid_idx <- !sapply(all_data, is.null)
  
  all_data <- all_data[valid_idx]
  dataset_names_all <- dataset_names_all[valid_idx]
  
  
  # -------------------------------------------------------------------------
  # Skip if No Valid Files
  # -------------------------------------------------------------------------
  
  if (length(all_data) == 0) {
    
    cat("No valid files available for:", Cutoff_Set, "- Skipping\n")
    
    next
  }
  
  
  # -------------------------------------------------------------------------
  # Extract Signature Names
  # -------------------------------------------------------------------------
  
  signatures <- unique(all_data[[1]]$Gene)
  
  
  # -------------------------------------------------------------------------
  # Initialize Results Table
  # -------------------------------------------------------------------------
  
  result_table <- data.frame(
    Signature = character(),
    HR = numeric(),
    CI_Lower = numeric(),
    CI_Upper = numeric(),
    p_value = numeric(),
    I2 = numeric(),
    N_datasets = numeric(),
    Model = character()
  )
  
  meta_results <- list()
  
  
  # =========================================================================
  #                    Loop Through Each Signature
  # =========================================================================
  
  for (sig in signatures) {
    
    hr_values <- c()
    se_values <- c()
    dataset_names <- c()
    
    
    # -----------------------------------------------------------------------
    # Collect HR and SE Across Datasets
    # -----------------------------------------------------------------------
    
    for (j in seq_along(all_data)) {
      
      subset_data <- all_data[[j]][
        all_data[[j]]$Gene == sig,
      ]
      
      
      # Skip missing signatures
      if (nrow(subset_data) == 0) {
        next
      }
      
      
      # Skip missing HR or SE
      if (
        is.na(subset_data$hazard_ratio[1]) |
        is.na(subset_data$standard_error[1])
      ) {
        next
      }
      
      
      # Skip invalid HR values
      if (
        subset_data$hazard_ratio[1] <= 0
      ) {
        next
      }
      
      
      hr_values <- c(
        hr_values,
        subset_data$hazard_ratio[1]
      )
      
      se_values <- c(
        se_values,
        subset_data$standard_error[1]
      )
      
      dataset_names <- c(
        dataset_names,
        dataset_names_all[j]
      )
    }
    
    
    # -----------------------------------------------------------------------
    # Skip if Too Few Datasets
    # -----------------------------------------------------------------------
    
    if (length(hr_values) < 2) {
      
      cat(
        "Skipping signature:",
        sig,
        "- insufficient datasets\n"
      )
      
      next
    }
    
    
    # -----------------------------------------------------------------------
    # Run Random-effects Meta-analysis
    # -----------------------------------------------------------------------
    
    meta_res <- tryCatch({
      
      metagen(
        TE = log(hr_values),
        seTE = se_values,
        studlab = dataset_names,
        common = TRUE,
        random = TRUE,
        method.tau = "DL"
      )
      
    }, error = function(e) {
      
      cat(
        "Meta-analysis failed for:",
        sig,
        "\n"
      )
      
      return(NULL)
    })
    
    
    # Skip failed meta-analysis
    if (is.null(meta_res)) {
      next
    }
    
    
    meta_results[[sig]] <- meta_res
    
    
    # -----------------------------------------------------------------------
    # Store Results
    # -----------------------------------------------------------------------
    
    result_table <- rbind(
      result_table,
      data.frame(
        Signature = sig,
        HR = exp(meta_res$TE.random),
        CI_Lower = exp(meta_res$lower.random),
        CI_Upper = exp(meta_res$upper.random),
        p_value = meta_res$pval.random,
        I2 = meta_res$I2,
        N_datasets = length(hr_values),
        Model = "Random"
      )
    )
  }
  
  
  # -------------------------------------------------------------------------
  # Skip Empty Results
  # -------------------------------------------------------------------------
  
  if (nrow(result_table) == 0) {
    
    cat("No valid meta-analysis results for:", Cutoff_Set, "\n")
    
    next
  }
  
  
  # -------------------------------------------------------------------------
  # Multiple Testing Correction
  # -------------------------------------------------------------------------
  
  result_table$FDR <- p.adjust(
    result_table$p_value,
    method = "fdr"
  )
  
  
  # -------------------------------------------------------------------------
  # Sort Results
  # -------------------------------------------------------------------------
  
  result_table <- result_table[
    order(
      result_table$p_value,
      result_table$HR
    ),
  ]
  
  
  # -------------------------------------------------------------------------
  # Save Results
  # -------------------------------------------------------------------------
  
  out_file <- file.path(
    input_dir,
    paste0(
      "Meta_Analysis_Results_Cutoff_Set_",
      Cutoff_Set,
      ".csv"
    )
  )
  
  write.csv(
    result_table,
    out_file,
    row.names = FALSE
  )
  
  cat("Saved:", out_file, "\n")
}

cat("\nAll meta-analyses completed successfully.\n")
