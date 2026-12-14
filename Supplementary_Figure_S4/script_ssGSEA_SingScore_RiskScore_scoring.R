# =============================================================================
#                     ssGSEA Pipeline for Signature Scoring
# =============================================================================
# Description:
# This script performs:
#  1. Riskscore 
#  2. single-sample Gene Set Enrichment Analysis (ssGSEA)
#  3. SingScore 
# using gene signatures across combined expression datasets.
# It also performs per-cohort z-score scaling of scores.
#
# Inputs:
#   1. Gene expression matrix (genes × samples)
#   2. Gene signature gmt files (upregulated and downregulate gmts)
#   3. Gene weights file for riskscores
#
# Outputs: Raw and scaled enrichment scores

#
# =============================================================================

# ----------------------------- Libraries ----------------------------- #
suppressPackageStartupMessages({
  library(dplyr)
  library(tibble)
  library(readr)
  library(GSVA)
  library(singscore)
  library(qusage)
})

set.seed(12345678.9)

# ----------------------------- Load Weights ----------------------------- #
weights <- read_csv("Data/signs_for_weights.csv")

# ----------------------------- Functions ----------------------------- #

# ---- Risk Score Calculation ---- #
calculate_risk_scores <- function(expression_file, weights) {
  expression_df <- as.data.frame(expression_file) |> rownames_to_column("gene")
  
  df_list <- lapply(seq_len(nrow(weights)), function(i) {
    coeffs <- strsplit(weights$Coeff_Clean[i], "\n")[[1]]
    coeff_split <- strsplit(coeffs, "_")
    tibble(
      gene = trimws(sapply(coeff_split, `[`, 2)),
      coefficient = sapply(coeff_split, `[`, 1)
    )
  })
  names(df_list) <- weights$Prognostic_ID
  
  risk_scores_df <- NULL
  for (sig_name in names(df_list)) {
    signature_df <- df_list[[sig_name]]
    combined <- merge(signature_df, expression_df, by = "gene")
    rownames(combined) <- combined$gene
    combined$coefficient <- gsub("−", "-", combined$coefficient)
    beta <- as.numeric(combined$coefficient)
    combined <- combined[, !(colnames(combined) %in% c("gene", "coefficient"))]
    scores <- apply(combined, 2, function(x) sum(x * beta, na.rm = TRUE))
    
    if (is.null(risk_scores_df)) {
      risk_scores_df <- data.frame(matrix(NA, nrow = length(scores), ncol = length(df_list)))
      rownames(risk_scores_df) <- names(scores)
      colnames(risk_scores_df) <- names(df_list)
    }
    
    risk_scores_df[, sig_name] <- scores
  }
  
  return(risk_scores_df)
}

# ---- ssGSEA Calculation ---- #
calculate_ssgsea_scores <- function(expression_file) {
  
  expr <- as.matrix(expression_file)
  gmt_up <- read.gmt("genes15_ML_models/GMTs/Combined_Risky_all_EFS.gmt") |> lapply(trimws)
  gmt_down <- read.gmt("genes15_ML_models/GMTs/Combined_Protective_all_EFS.gmt") |> lapply(trimws)
  
  gmt_up <- gmt_up[!sapply(gmt_up, function(x) any(x %in% c("NA", "")))]
  gmt_down <- gmt_down[!sapply(gmt_down, function(x) any(x %in% c("NA", "")))]
  
  all_sigs <- union(names(gmt_up), names(gmt_down))
  
  result <- list()
  
  for (sig in all_sigs) {
    
    cat("Calculating ssGSEA for:", sig, "\n")
    
    up_score <- NULL
    down_score <- NULL
    
    # -------- UP --------
    if (sig %in% names(gmt_up)) {
      genes_up <- intersect(gmt_up[[sig]], rownames(expr))
      if (length(genes_up) > 0) {
        up_set <- list(sig = genes_up)
        up_score <- gsva(ssgseaParam(expr, up_set, minSize = 1), verbose = FALSE)
      } else {
        cat(" No UP overlap:", sig, "\n")
      }
    }
    
    # -------- DOWN --------
    if (sig %in% names(gmt_down)) {
      genes_down <- intersect(gmt_down[[sig]], rownames(expr))
      if (length(genes_down) > 0) {
        down_set <- list(sig = genes_down)
        down_score <- gsva(ssgseaParam(expr, down_set, minSize = 1), verbose = FALSE)
      } else {
        cat("No DOWN overlap:", sig, "\n")
      }
    }
    
    # -------- Combine --------
    up_vec <- if (!is.null(up_score)) as.numeric(up_score[1, ]) else 0
    down_vec <- if (!is.null(down_score)) as.numeric(down_score[1, ]) else 0
    
    result[[sig]] <- up_vec - down_vec
  }
  
  result_df <- as.data.frame(result)
  rownames(result_df) <- colnames(expr)
  
  return(result_df)
}
# ---- SingScore Calculation ---- #
calculate_singscore_scores <- function(expression_file) {
  ranked_expr <- rankGenes(expression_file)
  gmt_up <- read.gmt("genes15_ML_models/GMTs/Combined_Risky_all_EFS.gmt") |> lapply(trimws)
  gmt_down <- read.gmt("genes15_ML_models/GMTs/Combined_Protective_all_EFS.gmt") |> lapply(trimws)
  
  gmt_up <- gmt_up[!sapply(gmt_up, function(x) any(x %in% c("NA", "")))]
  gmt_down <- gmt_down[!sapply(gmt_down, function(x) any(x == "NA"))]
  
  all_sigs <- union(names(gmt_up), names(gmt_down))
  score_list <- list()
  
  for (sig in all_sigs) {
    up <- intersect(gmt_up[[sig]], rownames(expression_file))
    down <- intersect(gmt_down[[sig]], rownames(expression_file))
    common <- intersect(up, down)
    up <- setdiff(up, common)
    down <- setdiff(down, common)
    
    cat("Calculating score for:", sig, "\n")
    
    score <- tryCatch({
      if (length(up) > 0 && length(down) > 0) {
        simpleScore(ranked_expr, upSet = up, downSet = down)
      } else if (length(up) > 0) {
        simpleScore(ranked_expr, upSet = up)
      } else if (length(down) > 0) {
        simpleScore(ranked_expr, upSet = down) * -1
      } else {
        stop("No up/down genes after filtering.")
      }
    }, error = function(e) {
      cat("Error in", sig, ":", e$message, "\n")
      return(NULL)
    })
    
    if (!is.null(score)) {
      score_list[[sig]] <- score$TotalScore
    }
  }
  
  score_df <- as.data.frame(score_list)
  rownames(score_df) <- colnames(expression_file)
  return(score_df)
}

# ----------------------------- Main Execution ----------------------------- #

expression_file <- read_csv("~/SSD_1TB/indian/indian_ruviii_commonGenes.csv") |>
  as.data.frame()
expression_file <- tibble::column_to_rownames(expression_file, "...1")

# -- Risk Score --
risk_scores_df <- calculate_risk_scores(expression_file, weights)
write.csv(risk_scores_df, "Processed_Data/Scoring_Matrices/riskscore/GSE86166_riskscore_38sigs_scaled_2.csv")
risk_scores_df_scaled <- scale(risk_scores_df)
range(risk_scores_df_scaled)
write.csv(risk_scores_df_scaled, "~/SSD_1TB/indian/Indian_TPM_riskscore_38sigs_scaled.csv")

# -- ssGSEA --
ssgsea_df <- calculate_ssgsea_scores(expression_file)
range(ssgsea_df)
write.csv(ssgsea_df, "Processed_Data/Scoring_Matrices_16sept/GSE25066_ssgsea_wo_fsqn_62sigs.csv")
ssgsea_df_scaled <- scale(ssgsea_df)
range(ssgsea_df_scaled)
write.csv(ssgsea_df_scaled, "~/SSD_1TB/indian/Indian_TPM_ssgsea_own_sigs_scaled.csv")

# -- SingScore --
singscore_df <- calculate_singscore_scores(expression_file)
range(singscore_df)
write.csv(singscore_df, "singscore/all_EFS_sigs_singscore_JBordet.csv")
singscore_df_scaled <- scale(singscore_df)
range(singscore_df_scaled)
write.csv(singscore_df_scaled, "~/SSD_1TB/indian/Indian_TPM_singscore_62sigs_scaled.csv")
