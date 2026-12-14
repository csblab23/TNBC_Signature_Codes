##############################
### Jules Bordet TNBC Data ###
### PMID: 39592577         ###
### Source: Zenodo (14204217)
##############################

# Load required libraries
suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(tibble)
  library(tidyr)
  library(ggplot2)
  library(ggfortify)
  library(limma)
  library(preprocessCore)
  library(FSQN)
  library(variancePartition)
  library(sva)
  library(readr)
  library(readxl)
  library(stringr)
  library(purrr)
  library(tidyverse)
  library(treemap)
  library(corrplot)
  library(circlize)
  library(paletteer)
  library(gprofiler2)
  library(GSEABase)
  library(GSVA)
  library(qusage)
  library(ActivePathways)
  library(singscore)
  library(survival)
  library(survminer)
  library(maxstat)
  library(edgeR)
  library(ConsensusClusterPlus)
  library(cluster)
  library(factoextra)
  library(NbClust)
  library(ggalluvial)
  library(ComplexHeatmap)
  library(genekitr)
})
### Step 1: Extract and Load Clinical Data ###
untar("Metadata/Validation_metas/Clinical.tar")
clinical_data <- read_excel("Metadata/Validation_metas/Clinical/Clinical.xlsx")
clinical_ids <- clinical_data$ST_TNBC_ID

### Step 2: Load Raw Count Matrix ###
bulk_count <- readRDS("Raw_Data/Raw_Expmat/Jules_bordet/bulk_count.RDS")
cat("Raw count matrix dimensions:", dim(bulk_count), "\n")

### Step 3: Match Clinical IDs with Expression Matrix ###
matched_ids <- intersect(colnames(bulk_count), clinical_ids)
bulk_matched <- bulk_count[, matched_ids]
clinical_matched <- clinical_data[clinical_data$ST_TNBC_ID %in% matched_ids, ]

# Ensure sample order consistency
bulk_matched <- bulk_matched[, clinical_matched$ST_TNBC_ID]
bulk_matched <- as.matrix(bulk_matched)

### Step 4: Voom Normalization (TMM + voom) ###
dge <- DGEList(counts = bulk_matched)
dge <- calcNormFactors(dge, method = "TMM")
v <- voom(dge, plot = FALSE)
vMat <- v$E
cat("Voom-normalized matrix dimensions:", dim(vMat), "\n")

# Save voom-normalized expression and matched clinical metadata
write.csv(vMat, "Processed_Data/Processed_Individual_Datasets/jules_bordet_voom_normalised.csv")
write.csv(clinical_matched, "Metadata/Validation_metas/jules_bordet_clinical_data.csv")

### Step 5: Load Reference (Training) Matrix for Quantile Normalization ###
training_set <- readRDS("Processed_Data/Quantile_Normalized/TCGA_FSQN_to_TCGA.rds")
cat("Training matrix dimensions:", dim(training_set), "\n")

### Step 6: Filter Common Genes ###
gene_variances <- apply(vMat, 1, var)
vMat_filtered <- vMat[gene_variances > 0, ]

common_genes <- intersect(rownames(vMat_filtered), rownames(training_set))
jules_bordet_filtered <- vMat_filtered[common_genes, ]
training_filtered <- training_set[common_genes, ]
cat("Number of common genes:", length(common_genes), "\n")

### Step 7: Prepare Matrices for Feature-wise Quantile Normalization ###
jules_mat <- t(jules_bordet_filtered)
training_mat <- t(training_filtered)

# Ensure same gene order
jules_mat <- jules_mat[, order(colnames(training_mat))]

### Step 8: Feature-wise Quantile Normalization using FSQN ###
fsqn_result <- quantileNormalizeByFeature(jules_mat, training_mat)
jules_bordet_fsqn <- t(fsqn_result)
cat("FSQN-normalized matrix dimensions:", dim(jules_bordet_fsqn), "\n")

### Step 9: Density Comparison Plots ###
par(mfrow = c(1, 2))
plot(density(as.vector(training_mat)), main = "Pre-normalization", lwd = 2)
lines(density(as.vector(jules_mat)), col = "red", lwd = 2)
legend("topright", legend = c("Training", "Jules Bordet"), col = c("black", "red"), lty = 1)

plot(density(as.vector(training_mat)), main = "Post-normalization", lwd = 2)
lines(density(as.vector(fsqn_result)), col = "red", lwd = 2)
legend("topright", legend = c("Training", "Jules Bordet FSQN"), col = c("black", "red"), lty = 1)
mtext("Density Comparison: Before vs After FSQN (Jules Bordet)", outer = TRUE, cex = 1, line = -1.2)

### Step 10: Save Final Output ###
write_rds(jules_bordet_fsqn, "Processed_Data/Quantile_Normalized/Jbordet_FSQN_to_TCGA_only.rds")


# ---- ssGSEA Calculation ---- #
calculate_ssgsea_scores <- function(expression_file) {
  expr <- as.matrix(expression_file)
  gmt_up <- read.gmt("./Data_Figure2/upregulated_gmt_file_62.gmt") |> lapply(trimws)
  gmt_down <- read.gmt("./Data_Figure2/downregulated_gmt_file_62.gmt") |> lapply(trimws)
  
  gmt_up <- gmt_up[!sapply(gmt_up, function(x) any(x %in% c("NA", "")))]
  gmt_down <- gmt_down[!sapply(gmt_down, function(x) any(x == "NA"))]
  
  up_df <- as.data.frame(t(gsva(ssgseaParam(expr, gmt_up, minSize = 1), verbose = TRUE)))
  down_df <- as.data.frame(t(gsva(ssgseaParam(expr, gmt_down, minSize = 1), verbose = TRUE)))
  
  result <- data.frame(row.names = rownames(up_df))
  common_names <- union(colnames(up_df), colnames(down_df))
  
  for (name in common_names) {
    up <- up_df[[name]]
    down <- down_df[[name]]
    result[[name]] <- coalesce(up, 0) - coalesce(down, 0)
  }
  
  return(result)
}

# ---- SingScore Calculation ---- #

calculate_singscore_scores <- function(expression_file) {
  ranked_expr <- rankGenes(expression_file)
  gmt_up <- read.gmt("./Data_Figure2/upregulated_gmt_file_62.gmt") |> lapply(trimws)
  gmt_down <- read.gmt("./Data_Figure2/downregulated_gmt_file_62.gmt") |> lapply(trimws)
  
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
    
    cat("✅ Calculating score for:", sig, "\n")
    
    score <- tryCatch({
      if (length(up) > 0 && length(down) > 0) {
        simpleScore(ranked_expr, upSet = up, downSet = down)
      } else if (length(up) > 0) {
        simpleScore(ranked_expr, upSet = up)
      } else if (length(down) > 0) {
        simpleScore(ranked_expr, upSet = down) * -1
      } else {
        stop("❌ No up/down genes after filtering.")
      }
    }, error = function(e) {
      cat("⚠️ Error in", sig, ":", e$message, "\n")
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

expression_file <- readRDS("Processed_Data/Quantile_Normalized/Jbordet_FSQN_to_TCGA_only.rds") |>
  as.data.frame()

# -- ssGSEA --
ssgsea_df <- calculate_ssgsea_scores(expression_file)
write.csv(ssgsea_df, "Processed_Data/Scoring_Matrices/combined_ssgsea_62sigs_Jbordet.csv")

# -- SingScore --
singscore_df <- calculate_singscore_scores(expression_file)
write.csv(singscore_df, "Processed_Data/Scoring_Matrices/combined_singscore_62sigs_Jbordet.csv")

cat("✅ All scoring matrices calculated and saved.\n")
