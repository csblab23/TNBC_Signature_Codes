# =============================================================================
#              Univariate Survival Analysis Across TNBC Cohorts
# =============================================================================
# Description:
# This script performs univariate Cox survival analysis using:
#
#   1. SingScore signatures
#   2. ssGSEA signatures
#
# Median MaxStat cutoffs are directly loaded from summary cutoff tables
# and applied across datasets.
#
# Outputs:
#   - Univariate Cox regression result tables (OS and EFS)
#
# =============================================================================


# ----------------------------- Load Libraries ------------------------------ #

library(tidyverse)
library(readr)
library(dplyr)
library(survival)


# ------------------------------- Set Seed --------------------------------- #

set.seed(12345678.9)


# ----------------------------- Load Metadata ------------------------------- #

meta_all <- read_csv(
  "Metadata/combined_metadata_all6_tpm.csv"
) %>%
  as.data.frame()

rownames(meta_all) <- meta_all$PATIENT_ID

meta_all$EFS_STATUS <- ifelse(is.na(meta_all$RFS_STATUS), meta_all$MFS_STATUS, meta_all$RFS_STATUS)
meta_all$EFS_TIME   <- ifelse(is.na(meta_all$RFS_TIME),   meta_all$MFS_TIME,   meta_all$RFS_TIME)

meta_EFS <- meta_all[
  !is.na(meta_all$EFS_STATUS) & !is.na(meta_all$EFS_TIME),
  c("PATIENT_ID", "EFS_STATUS", "EFS_TIME", "Dataset")
]

meta_OS <- meta_all[
  !is.na(meta_all$OS_STATUS),
  c("PATIENT_ID", "OS_STATUS", "OS_TIME", "Dataset")
]


# ----------------------------- Dataset Names ------------------------------- #

datasets_OS <- c(
  "FUSCC",
  "GSE58812",
  "METABRIC",
  "SCANB",
  "TCGA"
)

datasets_EFS <- c(
  "FUSCC",
  "GSE58812",
  "METABRIC",
  "SCANB",
  "TCGA",
  "GSE21653"          # EFS-only dataset
)


# =============================================================================
#                     Function: Run Univariate Cox Analysis
# =============================================================================

run_univariate_analysis <- function(
    score_matrix,
    cutoff_summary_file,
    output_dir,
    score_type,
    survival_type = c("OS", "EFS")
) {
  
  survival_type <- match.arg(survival_type)
  
  if (survival_type == "OS") {
    meta_surv  <- meta_OS
    time_col   <- "OS_TIME"
    status_col <- "OS_STATUS"
    datasets   <- datasets_OS
  } else {
    meta_surv  <- meta_EFS
    time_col   <- "EFS_TIME"
    status_col <- "EFS_STATUS"
    datasets   <- datasets_EFS
  }
  
  cutoff_df <- read_csv(cutoff_summary_file)
  rownames(cutoff_df) <- cutoff_df$Gene
  
  cutoff_col_map <- list(
    "FUSCC"    = "median_maxstat_fuscc",
    "TCGA"     = "median_maxstat_tcga",
    "SCANB"    = "median_maxstat_scanb",
    "METABRIC" = "median_maxstat_metabric",
    "GSE58812" = "median_maxstat_gse58812",
    "GSE21653" = "median_maxstat_gse21653"
  )
  
  for (cutoff_source in datasets) {
    
    cat("\nUsing cutoff from:", cutoff_source, "\n")
    
    cutoff_col <- cutoff_col_map[[cutoff_source]]
    
    if (!cutoff_col %in% colnames(cutoff_df)) {
      warning("Cutoff column missing for ", cutoff_source, " - skipping.")
      next
    }
    
    for (data_target in datasets) {
      
      cat("  Applying on dataset:", data_target, "\n")
      
      meta <- meta_surv[meta_surv$Dataset == data_target, ]
      
      common_samples <- intersect(meta$PATIENT_ID, rownames(score_matrix))
      
      if (length(common_samples) < 10) {
        warning("Not enough samples in dataset: ", data_target, " - skipping.")
        next
      }
      
      meta   <- meta[meta$PATIENT_ID %in% common_samples, ]
      scores <- score_matrix[common_samples, , drop = FALSE]
      scores <- scores[, intersect(colnames(scores), rownames(cutoff_df)), drop = FALSE]
      
      scores_binary <- scores
      
      for (gene in colnames(scores_binary)) {
        cutoff_val <- cutoff_df[match(gene, cutoff_df$Gene), cutoff_col] %>%
          as.numeric()
        scores_binary[, gene] <- ifelse(scores_binary[, gene] > cutoff_val, "high", "low")
      }
      
      mm <- cbind(meta, scores_binary)
      
      for (gene in colnames(scores_binary)) {
        mm[[gene]] <- factor(mm[[gene]], levels = c("low", "high"))
      }
      
      gene_names <- colnames(scores_binary)
      
      cox_p <- logrank_p <- HR <- SE <- cindex <- rep(NA, length(gene_names))
      
      for (i in seq_along(gene_names)) {
        
        surv_obj <- Surv(
          time  = mm[[time_col]],
          event = mm[[status_col]]
        )
        
        expr <- relevel(mm[[gene_names[i]]], ref = "low")
        
        fit <- tryCatch(coxph(surv_obj ~ expr), error = function(e) NULL)
        
        if (!is.null(fit)) {
          
          summary_fit <- summary(fit)
          
          cox_p[i]  <- summary_fit$coefficients[, "Pr(>|z|)"]
          HR[i]     <- summary_fit$coefficients[, "exp(coef)"]
          SE[i]     <- summary_fit$coefficients[, "se(coef)"]
          cindex[i] <- summary_fit$concordance[1]
          
          survdiff_test <- survdiff(surv_obj ~ expr)
          logrank_p[i]  <- 1 - pchisq(
            survdiff_test$chisq,
            df = length(survdiff_test$n) - 1
          )
        }
      }
      
      result_df <- data.frame(
        Gene            = gene_names,
        cox_p_value     = cox_p,
        logrank_p_value = logrank_p,
        fdr_cox         = p.adjust(cox_p,     method = "fdr"),
        fdr_logrank     = p.adjust(logrank_p, method = "fdr"),
        hazard_ratio    = HR,
        standard_error  = SE,
        cindex          = cindex
      )
      
      out_file <- paste0(
        output_dir,
        "/Univariate_62sigs_", survival_type, "_",
        score_type, "_",
        data_target, "_",
        cutoff_source, ".csv"
      )
      
      write_csv(result_df, out_file)
      cat("Saved:", out_file, "\n")
    }
  }
}


# =============================================================================
#                         SingScore Univariate Analysis
# =============================================================================

singscore_all <- read_csv(
  "Processed_Data/Scoring_Matrices/singscore/Discovery_singscore_62sig_scaled.csv"
) %>%
  column_to_rownames(var = "...1")

# OS
run_univariate_analysis(
  score_matrix       = singscore_all,
  cutoff_summary_file = "MetaAnalysis/median_cutoff_62sig_singscore_OS.csv",
  output_dir         = "MetaAnalysis/Univariate_MetaAnalysis/singscore/OS",
  score_type         = "singscore",
  survival_type      = "OS"
)

# EFS
run_univariate_analysis(
  score_matrix       = singscore_all,
  cutoff_summary_file = "MetaAnalysis/median_cutoff_62sig_singscore_EFS.csv",
  output_dir         = "MetaAnalysis/Univariate_MetaAnalysis/SingScore/EFS",
  score_type         = "singscore",
  survival_type      = "EFS"
)


# =============================================================================
#                           ssGSEA Univariate Analysis
# =============================================================================

ssgsea_all <- read_csv(
  "Processed_Data/Scoring_Matrices/ssgsea/Discovery_ssgsea_62sig_scaled.csv"
) %>%
  column_to_rownames(var = "...1")

# OS
run_univariate_analysis(
  score_matrix       = ssgsea_all,
  cutoff_summary_file = "MetaAnalysis/median_cutoff_62sig_ssgsea_OS.csv",
  output_dir         = "MetaAnalysis/Univariate_MetaAnalysis/ssGSEA/OS",
  score_type         = "ssgsea",
  survival_type      = "OS"
)

# EFS
run_univariate_analysis(
  score_matrix       = ssgsea_all,
  cutoff_summary_file = "MetaAnalysis/median_cutoff_62sig_ssgsea_EFS.csv",
  output_dir         = "MetaAnalysis/Univariate_MetaAnalysis/ssGSEA/EFS",
  score_type         = "ssgsea",
  survival_type      = "EFS"
)