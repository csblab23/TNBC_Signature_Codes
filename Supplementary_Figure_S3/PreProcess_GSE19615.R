# ----------------------------- Libraries ----------------------------- #
library(data.table)
library(dplyr)
library(tibble)
library(tidyr)
library(ggplot2)
library(ggfortify)
library(variancePartition)
library(sva)
library(readr)
library(colorspace)
library(genekitr)
library(readxl)
library(GEOquery)
library(biomaRt)

# ----------------------------- Set Seed ----------------------------- #
set.seed(12345678.9)

# ----------------------------- Helper Functions ----------------------------- #

# Annotate Affymetrix probe IDs with gene symbols
annotate_affy_probes <- function(expr_df) {
  mart <- useEnsembl(
    biomart = "ensembl",
    dataset = "hsapiens_gene_ensembl",
    mirror = "useast"
  )
  
  annot <- getBM(
    mart = mart,
    attributes = c("affy_hg_u133_plus_2", "ensembl_gene_id", "gene_biotype", "external_gene_name"),
    filter = "affy_hg_u133_plus_2",
    values = rownames(expr_df),
    uniqueRows = TRUE
  )
  
  annot <- annot[annot$external_gene_name != "", ]
  expr_df <- as.data.frame(expr_df) %>%
    rownames_to_column("affy_hg_u133_plus_2")
  
  merged <- merge(annot, expr_df, by = "affy_hg_u133_plus_2")
  return(merged)
}

# Select most variable probe per gene
collapse_to_genes <- function(df) {
  df$Variance <- apply(df[, 5:ncol(df)], 1, var)
  
  result <- df %>%
    group_by(external_gene_name) %>%
    arrange(desc(Variance)) %>%
    dplyr::slice(1) %>%
    ungroup()
  
  result <- as.data.frame(result)
  rownames(result) <- result$external_gene_name
  result <- result[, !colnames(result) %in% c(
    "affy_hg_u133_plus_2", "ensembl_gene_id", 
    "gene_biotype", "external_gene_name", "Variance")]
  
  return(result)
}

# ----------------------------- GSE19615 ----------------------------- #

# Load data
gset_19615 <- getGEO("GSE19615", GSEMatrix = TRUE, getGPL = FALSE)
meta_19615 <- pData(gset_19615[[1]])
expr_19615 <- exprs(gset_19615[[1]])

expr_19615 <- expr_19615[, meta_19615$geo_accession]
expr_19615 <- log2(expr_19615 + 1)

# Annotate and collapse
annot_19615 <- annotate_affy_probes(expr_19615)
result_19615 <- collapse_to_genes(annot_19615)

meta_19615$TNBC <- ifelse(
  meta_19615$`er:ch1`  == "neg" &
    meta_19615$`pr:ch1`  == "neg" &
    meta_19615$`her.2:ch1` == "neg",
  "YES", "NO"
)

table(meta_19615$TNBC)

meta_tnbc <- meta_19615[meta_19615$TNBC == "YES",]

write.csv(meta_tnbc, "Metadata/Validation_metas/GSE19615_metadata_28TNBCs.csv")

########### keeping TNBCs

result_19615 <- result_19615[,meta_tnbc$geo_accession]

########### keeping comon genes with discovery

discovery <- read_csv("Processed_Data/Processed_Individual_Datasets_16sept/Combined_expression_commonGenes_scaled.csv")
common <- intersect(rownames(result_19615), discovery$...1)
result_19615 <- result_19615[common,]
dim(result_19615) #16868    84

write.csv(result_19615, "Processed_Data/Processed_Individual_Datasets_16sept/GSE19615_log2_commonGenes.csv")

result_19615_scaled <- t(scale(t(result_19615)))

write.csv(result_19615_scaled, "Processed_Data/Processed_Individual_Datasets_16sept/GSE19615_log2_commonGenes_scaled.csv")
