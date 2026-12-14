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
    slice(1) %>%
    ungroup()
  
  result <- as.data.frame(result)
  rownames(result) <- result$external_gene_name
  result <- result[, !colnames(result) %in% c(
    "affy_hg_u133_plus_2", "ensembl_gene_id", 
    "gene_biotype", "external_gene_name", "Variance")]
  
  return(result)
}

# ----------------------------- GSE21653 ----------------------------- #

# Load data
gset_21653 <- getGEO("GSE21653", GSEMatrix = TRUE, getGPL = FALSE)
meta_21653 <- pData(gset_21653[[1]])
expr_21653 <- exprs(gset_21653[[1]])
expr_21653 <- expr_21653[, meta_21653$geo_accession]

# Annotate and collapse
annot_21653 <- annotate_affy_probes(expr_21653)
result_21653 <- collapse_to_genes(annot_21653)

# Save outputs
write.csv(result_21653, "Processed_Data/Processed_Individual_Datasets/GSE21653_exp_data_266.csv")

meta_21653$TNBC <- ifelse(
  meta_21653$`er ihc:ch1` == "0" &
    meta_21653$`pr ihc:ch1` == "0" &
    meta_21653$`erbb2:ch1` == "0",
  "YES", "NO"
)
write.csv(meta_21653, "Metadata/GSE21653_metadata_266tumors.csv")

# ----------------------------- GSE58812 ----------------------------- #

# Load data
gset_58812 <- getGEO("GSE58812", GSEMatrix = TRUE, getGPL = FALSE)
meta_58812 <- pData(gset_58812[[1]])
expr_58812 <- exprs(gset_58812[[1]])
expr_58812 <- log2(expr_58812 + 1)  # log2 transform

# Annotate and collapse
annot_58812 <- annotate_affy_probes(expr_58812)
result_58812 <- collapse_to_genes(annot_58812)

# Save outputs
write.csv(result_58812, "Processed_Data/Processed_Individual_Datasets/GSE58812_exp_data_107.csv")

meta_58812$TNBC <- ifelse(
  meta_58812$`er-ihc:ch1` == "0" &
    meta_58812$`pr-ihc:ch1` == "0" &
    meta_58812$`her2-ihc:ch1` == "0",
  "YES", "NO"
)
write.csv(meta_58812, "Metadata/GSE58812_metadata_107TNBCs.csv")


