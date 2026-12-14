library(readr)
library(sva)
library(dplyr)
library(variancePartition)
library(limma)
library(ggplot2)
library(reformulas)

# Load merged log2 expression matrix (genes x patients)
expr <- read_csv("Processed_Data/Processed_Individual_Datasets/Combined_expression_commonGenes.csv")
expr <- tibble::column_to_rownames(expr, "...1")
meta <- read_csv("Metadata/combined_metadata_all6_tpm.csv")
meta <- tibble::column_to_rownames(meta, "PATIENT_ID")

print(head(expr))
print(head(meta))

# Align patients
common_pts <- intersect(colnames(expr), rownames(meta))
print(length(common_pts))

expr <- expr[, common_pts]
meta <- meta[common_pts, ]

# Run ComBat — batch = cohort identity
meta$Dataset <- as.factor(meta$Dataset)
meta$TNBC_TYPE_6 <- as.factor(meta$TNBC_TYPE_6)

#variance plot before
form <- ~ Dataset + TNBC_TYPE_6
expr <- as.matrix(expr)
varPart_raw <- fitExtractVarPartModel(expr, form, meta)
varPart_raw <- sortCols(varPart_raw)
plotVarPart(varPart_raw)+
  scale_fill_manual(values = c(
    "Dataset" = "tomato",
    "TNBC_TYPE_6" = "steelblue",
    "Residuals" = "grey70"
  )) + ggtitle("Before ComBat")

batch <- meta$Dataset
combat_expr <- ComBat(dat=as.matrix(expr), batch=batch,
                      mod=NULL, par.prior=TRUE, prior.plots=FALSE)

#variance plot after combat
combat_expr <- as.matrix(combat_expr)
varPart_combat <- fitExtractVarPartModel(combat_expr, form, meta)
varPart_combat <- sortCols(varPart_combat)
plotVarPart(varPart_combat)+
  scale_fill_manual(values = c(
    "Dataset" = "tomato",
    "TNBC_TYPE_6" = "steelblue",
    "Residuals" = "grey70"
  )) + ggtitle("After ComBat")

# Global z-score per gene (not per cohort)
combat_z <- t(scale(t(combat_expr)))

#variance plot after combat
combat_z <- as.matrix(combat_z)
varPart_combat_z <- fitExtractVarPartModel(combat_z, form, meta)
varPart_combat_z <- sortCols(varPart_combat_z)
plotVarPart(varPart_combat_z)+
  scale_fill_manual(values = c(
    "Dataset" = "tomato",
    "TNBC_TYPE_6" = "steelblue",
    "Residuals" = "grey70"
  )) + ggtitle("After ComBat + Scale")

# Save training matrix (patients x genes)
out_train <- as.data.frame(t(combat_z))
out_train <- cbind(PATIENT_ID=rownames(out_train), out_train)
# write.csv(out_train, "training_combat_globalz.csv", row.names=FALSE)

# Save scaling parameters for validation cohorts
gene_means <- rowMeans(combat_expr)
gene_sds   <- apply(combat_expr, 1, sd)
write.csv(data.frame(gene=names(gene_means), mean=gene_means, sd=gene_sds),
          "training_gene_scaling_params.csv", row.names=FALSE)

# Scale each validation cohort using training parameters
scale_val <- function(val_log2, params) {
  rownames(params) <- params$gene
  common <- intersect(rownames(val_log2), rownames(params))
  val_z  <- (val_log2[common,] - params[common,"mean"]) / params[common,"sd"]
  out    <- as.data.frame(t(val_z))
  cbind(PATIENT_ID=rownames(out), out)
}

params <- read.csv("training_gene_scaling_params.csv", row.names=1)

raw_gse19615 <- read.csv("GSE19615_log2_commonGenes.csv", row.names = 1)

scaled_gse19615 <- scale_val(raw_gse19615, params)

write.csv(scaled_gse19615,
          "GSE19615_combat_globalz_scaled.csv",
          row.names = FALSE)

raw_jbordet <- read.csv("JBordet_voom_normalised_commonGenes.csv", row.names = 1)

scaled_jbordet <- scale_val(raw_jbordet, params)

write.csv(scaled_jbordet,
          "JBordet_combat_globalz_scaled.csv",
          row.names = FALSE)

raw_gse86166 <- read.csv("GSE86166_log2_commonGenes_2.csv", row.names = 1)

scaled_gse86166 <- scale_val(raw_gse86166, params)

write.csv(scaled_gse86166,
          "GSE86166_combat_globalz_scaled.csv",
          row.names = FALSE)