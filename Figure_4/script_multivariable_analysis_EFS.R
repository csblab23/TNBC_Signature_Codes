# =============================================================================
#       Multivariate Cox Survival Analysis Across TNBC Cohorts - EFS
# =============================================================================
# Description:
# This script performs multivariate Cox proportional hazards analysis
# across multiple TNBC cohorts using different signature scoring methods:
#
#   1. SingScore
#   2. ssGSEA
#   3. RiskScore
#
# The analysis:
#   - Applies cohort-specific optimal cutoffs
#   - Dichotomizes signature scores into High vs Low groups
#   - Adjusts for clinical covariates:
#         • Age
#         • Lymph Node Status (optional)
#         • Tumor Size (optional)
#   - Computes:
#         • Cox p-values
#         • Log-rank p-values
#         • Hazard Ratios
#         • Standard Errors
#         • Concordance Index (C-index)
#         • FDR-adjusted p-values
#
# Outputs:
#   CSV files containing multivariate survival statistics for each:
#       - Target dataset
#       - Cutoff source dataset
#       - Scoring method
#
# =============================================================================

# ----------------------------- Libraries ----------------------------- #
library(tidyverse)
library(readr)
library(dplyr)
library(survival)

# ----------------------------- Load Metadata ----------------------------- #
meta_all <- read_csv('discovery_combined_metadata_all6.csv') %>%
  as.data.frame()
rownames(meta_all) <- meta_all$PATIENT_ID

meta_all <- meta_all[!is.na(meta_all$EFS_STATUS) & !is.na(meta_all$EFS_TIME), ]

# Keep AGE, LN_STATUS, SIZE_T if present
cols_keep <- c("PATIENT_ID","EFS_STATUS","EFS_TIME","Dataset","AGE")
if("LN_STATUS" %in% colnames(meta_all)) cols_keep <- c(cols_keep, "LN_STATUS")
if("SIZE_T" %in% colnames(meta_all)) cols_keep <- c(cols_keep, "SIZE_T")
meta_all <- meta_all[, cols_keep]

# ----------------------------- Load Scores ----------------------------- #
singscore_all <- read_csv('Discovery_singscore_62sig_scaled.csv') %>%
  column_to_rownames(var = "...1")

ssgsea_all <- read_csv('Discovery_ssgsea_62sigs_scaled.csv') %>%
  column_to_rownames(var = "...1")

riskscore_all <- read_csv('Discovery_riskscore_38sigs_scaled.csv') %>%
  column_to_rownames(var = "...1")

# ----------------------------- Dataset Names & AGE cutoffs ----------------------------- #
datasets <- c("FUSCC", "GSE58812", "METABRIC", "SCANB", "TCGA","GSE21653")
AGE_cutoffs <- c(
  "TCGA" = 55,
  "FUSCC" = 54,
  "SCANB" = 65,
  "METABRIC" = 55.64,
  "GSE21653" = 56,
  "GSE58812" = 57.34155
)

# ------------------------- Load Cutoff Summary Tables ---------------------- #

#SingScore - EFS
gene_summary_singscore <- read_csv("median_cutoff_62sig_singscore_EFS.csv") %>% as.data.frame()
rownames(gene_summary_singscore) <- gene_summary_singscore$Gene

#ssGSEA - EFS
gene_summary_ssgsea <- read_csv("median_cutoff_62sig_ssgsea_EFS.csv") %>% as.data.frame()
rownames(gene_summary_ssgsea) <- gene_summary_ssgsea$Gene

#Riskscore - EFS
gene_summary_riskscore <- read_csv("median_cutoff_62sig_riskscore_EFS.csv") %>% as.data.frame()
rownames(gene_summary_riskscore) <- gene_summary_riskscore$Gene

# ----------------------------- Function to Run Multivariate Cox ----------------------------- #
run_cox <- function(meta_all, scores_all, gene_summary_df, score_type){
  
  for (cutoff_source in datasets) {
    cat("\nUsing cutoff from:", cutoff_source, "\n")
    col_map <- list(
      "FUSCC" = paste0("median_maxstat_fuscc"),
      "TCGA" = paste0("median_maxstat_tcga"),
      "SCANB" = paste0("median_maxstat_scanb"),
      "METABRIC" = paste0("median_maxstat_metabric"),
      "GSE58812" = paste0("median_maxstat_gse58812"),
      "GSE21653" = paste0("median_maxstat_gse21653")
    )
    cutoff_col <- col_map[[cutoff_source]]
    AGE_cutoff_val <- AGE_cutoffs[cutoff_source]
    
    for (data_target in datasets) {
      cat("  Applying on dataset:", data_target, "\n")
      meta <- meta_all[meta_all$Dataset == data_target, ]
      common_samples <- intersect(meta$PATIENT_ID, rownames(scores_all))
      if (length(common_samples) < 10) {
        warning("  Not enough samples in dataset:", data_target)
        next
      }
      
      meta <- meta[meta$PATIENT_ID %in% common_samples, ]
      scores <- scores_all[common_samples, ]
      scores <- scores[, intersect(colnames(scores), rownames(gene_summary_df))]
      
      # Apply cutoff_source’s cutoff to target data
      scores_binary <- scores
      for (gene in colnames(scores_binary)) {
        cutoff_val <- gene_summary_df[gene, cutoff_col]
        scores_binary[, gene] <- ifelse(scores_binary[, gene] > cutoff_val, "high", "low")
      }
      
      # AGE group
      meta$AGE_group <- factor(ifelse(meta$AGE > AGE_cutoff_val, "old", "young"), levels = c("young","old"))
      
      # Prepare covariates dynamically
      covariates <- c("AGE_group")
      if("LN_STATUS" %in% colnames(meta)) covariates <- c(covariates, "LN_STATUS")
      if("SIZE_T" %in% colnames(meta)) covariates <- c(covariates, "SIZE_T")
      
      # Merge meta and scores
      mm <- cbind(meta, scores_binary)
      for (gene in colnames(scores_binary)) mm[[gene]] <- factor(mm[[gene]], levels = c("low","high"))
      
      # Multivariate Cox
      gene_names <- colnames(scores_binary)
      cox_p <- logrank_p <- HR <- SE <- cindex <- rep(NA, length(gene_names))
      
      for (i in seq_along(gene_names)) {
        surv_obj <- Surv(time = mm$EFS_TIME, event = mm$EFS_STATUS)
        expr <- relevel(mm[[gene_names[i]]], ref = "low")
        cov_formula <- paste(c("expr", covariates), collapse = " + ")
        fit <- tryCatch(coxph(as.formula(paste("surv_obj ~", cov_formula)), data = mm), error = function(e) NULL)
        if (!is.null(fit)) {
          summary_fit <- summary(fit)
          cox_p[i] <- summary_fit$coefficients["exprhigh","Pr(>|z|)"]
          HR[i] <- summary_fit$coefficients["exprhigh","exp(coef)"]
          SE[i] <- summary_fit$coefficients["exprhigh","se(coef)"]
          cindex[i] <- summary_fit$concordance[1]
          
          survdiff_test <- survdiff(surv_obj ~ expr)
          logrank_p[i] <- 1 - pchisq(survdiff_test$chisq, df = length(survdiff_test$n) - 1)
        }
      }
      
      result_df <- data.frame(
        Gene = gene_names,
        cox_p_value = cox_p,
        logrank_p_value = logrank_p,
        fdr_cox = p.adjust(cox_p, method = "fdr"),
        fdr_logrank = p.adjust(logrank_p, method = "fdr"),
        hazard_ratio = HR,
        standard_error = SE,
        cindex = cindex
      )
      
      #specify output folder
      out_file <- paste0(score_type, "/EFS_Cutoffs/",
                         "Multivariable_62sigs_EFS_", score_type, "_", data_target, "_", cutoff_source, ".csv")
      write_csv(result_df, out_file)
      cat("Saved:", out_file, "\n")
    }
  }
}

# ----------------------------- Run ----------------------------- #
run_cox(meta_all, singscore_all, gene_summary_singscore, "SingScore")
run_cox(meta_all, ssgsea_all, gene_summary_ssgsea, "ssGSEA")
run_cox(meta_all, riskscore_all, gene_summary_riskscore, "riskscore")
