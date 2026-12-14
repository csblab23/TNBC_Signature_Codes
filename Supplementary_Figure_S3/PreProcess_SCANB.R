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
set.seed(12345678)

# ------------------------- Load & Clean TPM -------------------------- #
tpm_scanb <- readRDS("Raw_Data/Raw_Expmat/SCANB_TPM_DF.rds")
tpm_scanb <- tibble::rownames_to_column(tpm_scanb,"gene")
tpm_scanb$gene <- gsub("\\..*", "", tpm_scanb$gene)

# Map Ensembl to gene symbols
id <- tpm_scanb$gene
genes <- transId(id, transTo = "symbol")
tpm_merged <- merge(tpm_scanb, genes, by.x = "gene", by.y = "input_id") |> 
  dplyr::select(-gene) |> relocate(symbol, .before = 1)

# Remove duplicates based on max variance per gene symbol
tpm_merged$Variance <- apply(tpm_merged[, -1], 1, var)
tpm_dedup <- tpm_merged |> 
  group_by(symbol) |> 
  arrange(desc(Variance)) |> 
  dplyr::slice(1) |> 
  ungroup() |> 
  column_to_rownames("symbol") |> 
  dplyr::select(-Variance)

# ----------------------- Load & Merge Metadata ----------------------- #
metadata <- read_excel('Metadata/SCANB_Supplementary Data Table 1 - 2023-01-13.xlsx')
treatment_status <- fread('Metadata/treatment_status_sweden.tsv')
colnames(treatment_status)
#table(treatment_status$Adjuvant_No_Systemic)
#treatment_status_subset <- treatment_status[treatment_status$Adjuvant_No_Systemic=="1",]
metadata <- metadata[metadata$Merged %in% treatment_status$SAMPLE,]
table(duplicated(metadata$Merged))
table(metadata$ClinGroup) 
# ERpHER2nLNn ERpHER2nLNp    HER2pERn    HER2pERp        TNBC 
# 1491         845         126         288         326 
metadata <- metadata[!is.na(metadata$ClinGroup),]
#metadata <- metadata[!metadata$LibraryBatchNo=="Batch52",] # remove the sample which has one sample per batch
# metadata <- metadata[metadata$Follow.up.cohort=="TRUE",]
metadata_tnbc <- metadata[metadata$ER=="Negative" & metadata$PR=="Negative" & metadata$HER2=="Negative",]
metadata_tnbc <- metadata_tnbc[!is.na(metadata_tnbc$Merged),]
metadata_tnbc <- metadata_tnbc[metadata_tnbc$ClinGroup=="TNBC",]
metadata_tnbc <- metadata_tnbc[!is.na(metadata_tnbc$ClinGroup),]
table(metadata_tnbc$DRFi_event)
table(metadata_tnbc$OS_event)


# ------------------------ Format Expression -------------------------- #
log2_tpm <- log2(tpm_dedup + 1)
common_samples <- intersect(colnames(log2_tpm), metadata_tnbc$GEX.assay)
log2_tpm <- log2_tpm[, common_samples]
metadata_tnbc <- metadata_tnbc[metadata_tnbc$GEX.assay %in% common_samples, ]

# Remove zero-variance genes
var_check <- apply(log2_tpm, 1, var)
log2_tpm <- log2_tpm[var_check > 0, ]
meta_merge <- metadata_tnbc
# ---------------------------- PCA Pre-Batch --------------------------- #
meta_merge$TNBC <- factor("TNBC")

pca_pre <- prcomp(t(log2_tpm), center = TRUE, scale. = TRUE)
batch_colors <- qualitative_hcl(57, palette = "Dark 3")
meta_merge$LibraryBatchNo <- as.factor(meta_merge$LibraryBatchNo)
p_pca_pre <- autoplot(pca_pre, data = meta_merge, colour = "LibraryBatchNo", shape = "TNBC") +
  ggtitle("Sweden TNBCs\nPre-Batch Corrected PCA") +
  scale_colour_manual(values = batch_colors) +
  guides(
    shape = guide_legend(override.aes = list(size = 5)),
    colour = guide_legend(override.aes = list(size = 5))
  ) +
  theme_classic(base_size = 14) +
  theme(
    plot.title = element_text(face = "bold", color = "black", hjust = 0.5),
    axis.title = element_text(face = "bold", color = "black"),
    axis.text = element_text(face = "bold", color = "black"),
    legend.text = element_text(face = "bold"),
    legend.title = element_text(face = "bold")
  )

ggsave("Processed_Data/Batcheffects_Plots/PCAs/Sweden_PCA_withoutBatchadjust.pdf", p_pca_pre, width = 7, height = 6)
ggsave("Processed_Data/Batcheffects_Plots/PCAs/Sweden_PCA_withoutBatchadjust.png", p_pca_pre, width = 7, height = 6, dpi = 300)

# ---------------------- Variance Partition Pre ----------------------- #
meta_merge <- meta_merge |> mutate(
  LibraryBatchNo = factor(LibraryBatchNo),
  AGE = as.numeric(`Age (5-year range, e.g., 35(31-35), 40(36-40), 45(41-45) etc.)`)
)
meta_merge <- as.data.frame(meta_merge)
rownames(meta_merge) <- meta_merge$GEX.assay
meta_merge <- meta_merge[colnames(log2_tpm), ]

form <- ~ AGE + (1 | LibraryBatchNo) 
vp_pre <- fitExtractVarPartModel(log2_tpm, form, meta_merge)
vp_pre <- sortCols(vp_pre)

vp_colors <- c(
  "AGE" = "#A6611A",
  "LibraryBatchNo" = "#018571",
  "Residuals" = "#999999"
)

p_vp_pre <- plotVarPart(vp_pre, col = vp_colors) +
  ggtitle("Sweden\nPre-Batch Variance Decomposition") +
  theme_classic(base_size = 14) +
  guides(
    shape = guide_legend(override.aes = list(size = 5)),
    colour = guide_legend(override.aes = list(size = 5))
  ) +
  theme(
    plot.title = element_text(face = "bold", color = "black", hjust = 0.5),
    axis.title = element_text(face = "bold", color = "black"),
    axis.text = element_text(face = "bold", color = "black"),
    legend.text = element_text(face = "bold"),
    legend.title = element_text(face = "bold")
  )

ggsave("Processed_Data/Batcheffects_Plots/VariancePartition/Sweden_VarPart_withoutBatchadjust.pdf", p_vp_pre, width = 7, height = 5)
ggsave("Processed_Data/Batcheffects_Plots/VariancePartition/Sweden_VarPart_withoutBatchadjust.png", p_vp_pre, width = 7, height = 5, dpi = 300)

# --------------------------- Batch Correction ------------------------- #
meta_merge$LibraryBatchNo <- as.factor(meta_merge$LibraryBatchNo)
batch_corrected <- ComBat(as.matrix(log2_tpm), batch = meta_merge$LibraryBatchNo)

# --------------------------- PCA Post-Batch --------------------------- #
pca_post <- prcomp(t(batch_corrected), center = TRUE, scale. = TRUE)
p_pca_post <- autoplot(pca_post, data = meta_merge, colour = "LibraryBatchNo", shape = "TNBC") +
  scale_colour_manual(values = batch_colors) +
  guides(
    shape = guide_legend(override.aes = list(size = 5)),
    colour = guide_legend(override.aes = list(size = 5))
  ) +
  ggtitle("Sweden TNBCs\nPost-Batch Corrected PCA") +
  theme_classic(base_size = 14) +
  theme(
    plot.title = element_text(face = "bold", color = "black", hjust = 0.5),
    axis.title = element_text(face = "bold", color = "black"),
    axis.text = element_text(face = "bold", color = "black"),
    legend.text = element_text(face = "bold"),
    legend.title = element_text(face = "bold")
  )

ggsave("Processed_Data/Batcheffects_Plots/PCAs/Sweden_PCA_Batchadjust.pdf", p_pca_post, width = 6.5, height = 6)
ggsave("Processed_Data/Batcheffects_Plots/PCAs/Sweden_PCA_Batchadjust.png", p_pca_post, width = 6.5, height = 6, dpi = 300)

# ----------------------- Variance Partition Post ---------------------- #
vp_post <- fitExtractVarPartModel(batch_corrected, form, meta_merge)
vp_post <- sortCols(vp_post)

p_vp_post <- plotVarPart(vp_post, col = vp_colors) +
  ggtitle("Sweden\nPost-Batch Variance Decomposition") +
  theme_classic(base_size = 14) +
  theme(
    plot.title = element_text(face = "bold", color = "black", hjust = 0.5),
    axis.title = element_text(face = "bold", color = "black"),
    axis.text = element_text(face = "bold", color = "black"),
    legend.text = element_text(face = "bold"),
    legend.title = element_text(face = "bold")
  )

ggsave("Processed_Data/Batcheffects_Plots/VariancePartition/Sweden_VarPart_Batchadjust.pdf", p_vp_post, width = 7, height = 5)
ggsave("Processed_Data/Batcheffects_Plots/VariancePartition/Sweden_VarPart_Batchadjust.png", p_vp_post, width = 7, height = 5, dpi = 300)

# ------------------------ Save Corrected Matrix ------------------------ #
write.csv(batch_corrected, "Processed_Data/Processed_Individual_Datasets/Sweden_RNAseq_TPM_log2_BatchAdjusted.csv")
