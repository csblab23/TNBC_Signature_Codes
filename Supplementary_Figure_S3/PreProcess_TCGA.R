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
set.seed(12345678)

# ------------------------- Load & Clean TPM -------------------------- #
tpm_tcga <- fread("Raw_Data/Raw_Expmat/tcga_brca_matrix_tpm_raw.tsv")
tpm_tcga$gene <- gsub("\\..*", "", tpm_tcga$gene)

# Map Ensembl to gene symbols
id <- tpm_tcga$gene
genes <- transId(id, transTo = "symbol")
tpm_merged <- merge(tpm_tcga, genes, by.x = "gene", by.y = "input_id") |> 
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
meta_main <- fread("Metadata/TCGA_complete_metafile.tsv") |> as.data.frame()
meta_tnbc <- read_csv("Metadata/combined_metadata_all6.csv") |> filter(Dataset == "TCGA")

meta_main$TNBC <- ifelse(
  meta_main$sample_type == "Solid Tissue Normal", "Normal",
  ifelse(meta_main$complete_name %in% meta_tnbc$PATIENT_ID, "TNBC", "NON_TNBC")
)

meta_merge <- merge(
  meta_tnbc[, c("PATIENT_ID", "AGE", "TNBC_TYPE_4")],
  meta_main[, c("complete_name", "plate")],
  by.x = "PATIENT_ID", by.y = "complete_name"
)
colnames(meta_merge)[1] <- "complete_name"
meta_merge <- meta_merge[meta_merge$complete_name %in% meta_tnbc$PATIENT_ID,]
dim(meta_merge)
# ------------------------ Format Expression -------------------------- #
log2_tpm <- log2(tpm_dedup + 1)
common_samples <- intersect(colnames(log2_tpm), meta_merge$complete_name)
log2_tpm <- log2_tpm[, common_samples]
meta_merge <- meta_merge[meta_merge$complete_name %in% common_samples, ]

# Remove zero-variance genes
var_check <- apply(log2_tpm, 1, var)
log2_tpm <- log2_tpm[var_check > 0, ]

# ---------------------------- PCA Pre-Batch --------------------------- #
meta_merge$TNBC <- factor("TNBC")

pca_pre <- prcomp(t(log2_tpm), center = TRUE, scale. = TRUE)
plate_colors <- qualitative_hcl(45, palette = "Dark 3")
p_pca_pre <- autoplot(pca_pre, data = meta_merge, colour = "plate", shape = "TNBC") +
  ggtitle("TCGA TNBCs\nPre-Batch Corrected PCA") +
  scale_colour_manual(values = plate_colors) +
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

ggsave("Processed_Data/Batcheffects_Plots/PCAs/TCGA_PCA_withoutBatchadjust.pdf", p_pca_pre, width = 6, height = 6)
ggsave("Processed_Data/Batcheffects_Plots/PCAs/TCGA_PCA_withoutBatchadjust.png", p_pca_pre, width = 6, height = 6, dpi = 300)

# ---------------------- Variance Partition Pre ----------------------- #
meta_merge <- meta_merge |> mutate(
  plate = factor(plate),
  AGE = as.numeric(AGE)
)
rownames(meta_merge) <- meta_merge$complete_name
meta_merge <- meta_merge[colnames(log2_tpm), ]

form <- ~ AGE + (1 | plate) 
vp_pre <- fitExtractVarPartModel(log2_tpm, form, meta_merge)
vp_pre <- sortCols(vp_pre)

vp_colors <- c(
  "AGE" = "#A6611A",
  "plate" = "#018571",
  "Residuals" = "#999999"
)

p_vp_pre <- plotVarPart(vp_pre, col = vp_colors) +
  ggtitle("TCGA\nPre-Batch Variance Decomposition") +
  theme_classic(base_size = 14) +
  theme(
    plot.title = element_text(face = "bold", color = "black", hjust = 0.5),
    axis.title = element_text(face = "bold", color = "black"),
    axis.text = element_text(face = "bold", color = "black"),
    legend.text = element_text(face = "bold"),
    legend.title = element_text(face = "bold")
  )

ggsave("Processed_Data/Batcheffects_Plots/VariancePartition/TCGA_VarPart_withoutBatchadjust.pdf", p_vp_pre, width = 7, height = 5)
ggsave("Processed_Data/Batcheffects_Plots/VariancePartition/TCGA_VarPart_withoutBatchadjust.png", p_vp_pre, width = 7, height = 5, dpi = 300)

# --------------------------- Batch Correction ------------------------- #
batch_corrected <- ComBat(as.matrix(log2_tpm), batch = meta_merge$plate)

# --------------------------- PCA Post-Batch --------------------------- #
pca_post <- prcomp(t(batch_corrected), center = TRUE, scale. = TRUE)
p_pca_post <- autoplot(pca_post, data = meta_merge, colour = "plate", shape = "TNBC") +
  scale_colour_manual(values = plate_colors) +
  ggtitle("TCGA TNBCs\nPost-Batch Corrected PCA") +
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

ggsave("Processed_Data/Batcheffects_Plots/PCAs/TCGA_PCA_Batchadjust.pdf", p_pca_post, width = 6.5, height = 6)
ggsave("Processed_Data/Batcheffects_Plots/PCAs/TCGA_PCA_Batchadjust.png", p_pca_post, width = 6.5, height = 6, dpi = 300)

# ----------------------- Variance Partition Post ---------------------- #
vp_post <- fitExtractVarPartModel(batch_corrected, form, meta_merge)
vp_post <- sortCols(vp_post)

p_vp_post <- plotVarPart(vp_post, col = vp_colors) +
  ggtitle("TCGA\nPost-Batch Variance Decomposition") +
  theme_classic(base_size = 14) +
  theme(
    plot.title = element_text(face = "bold", color = "black", hjust = 0.5),
    axis.title = element_text(face = "bold", color = "black"),
    axis.text = element_text(face = "bold", color = "black"),
    legend.text = element_text(face = "bold"),
    legend.title = element_text(face = "bold")
  )

ggsave("Processed_Data/Batcheffects_Plots/VariancePartition/TCGA_VarPart_Batchadjust.pdf", p_vp_post, width = 7, height = 5)
ggsave("Processed_Data/Batcheffects_Plots/VariancePartition/TCGA_VarPart_Batchadjust.png", p_vp_post, width = 7, height = 5, dpi = 300)

# ------------------------ Save Corrected Matrix ------------------------ #
write.csv(batch_corrected, "Processed_Data/Processed_Individual_Datasets/TCGA_RNAseq_TPM_log2_BatchAdjusted.csv")
