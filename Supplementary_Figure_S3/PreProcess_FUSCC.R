# ----------------------------- Libraries ----------------------------- #
library(readxl)
library(dplyr)
library(tibble)
library(stringr)
library(tidyr)
library(purrr)
library(data.table)
library(ggplot2)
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
library(ggfortify)
library(ggpubr)
library(variancePartition)
library(sva)

set.seed(12345678.9)

# ------------------------ Load & Process TPM ------------------------ #
tpm_fuscc <- read_csv('Raw_Data/Raw_Expmat/DF_TPM_fuscc.csv') %>%
  dplyr::select(-1)
tpm_fuscc$gene_id <- gsub("\\..*", "", tpm_fuscc$gene_id)

genes <- transId(tpm_fuscc$gene_id, transTo = 'symbol')
tpm_merged <- merge(tpm_fuscc, genes, by.x = "gene_id", by.y = "input_id") %>%
  dplyr::select(-gene_id)

data <- tpm_merged[, c(ncol(tpm_merged), 1:(ncol(tpm_merged) - 1))]

# ------------------------ Remove Duplicates by Variance ------------------------ #
data$Variance <- apply(data[, -1], 1, var)

result <- data %>%
  group_by(symbol) %>%
  arrange(desc(Variance)) %>%
  dplyr::slice(1) %>%
  ungroup() %>%
  column_to_rownames(var = "symbol") %>%
  dplyr::select(-Variance)

# ------------------------ Metadata ------------------------ #
meta2 <- read_csv('Metadata/FUSCC_meta_with_batchinfo.csv') %>%
  mutate(
    TNBC = ifelse(Tumor_Normal %in% c("TumorTissue", "TumorTissue.2018", "TumorTissue.rep"), "TNBC", "NORMAL")
  ) %>%
  filter(TNBC == "TNBC")

# ------------------------ Prepare Expression Matrix ------------------------ #
colnames(result) <- gsub(".genes.results", "", colnames(result))
log2_tpm <- log2(result + 1)[, meta2$Run]

# ------------------------ Filter Zero-Variance Genes ------------------------ #
var_genes <- apply(log2_tpm, 1, var)
tpm_filtered <- log2_tpm[var_genes > 0, ]

# ------------------------ PCA Before Batch Correction ------------------------ #
meta2 <- meta2 %>%
  mutate(
    batch = as.factor(batch),
    TNBC = as.factor(TNBC),
    mRNA_Subtype = as.factor(mRNA_Subtype),
    Age_at_surgery = as.numeric(Age_at_surgery)
  ) %>%
  column_to_rownames(var = "Run")

pca_pre <- prcomp(t(tpm_filtered), center = TRUE, scale. = TRUE)
batch_colors <-c("batch1" = "#E69F00",  # orange
                 "batch2" = "#56B4E9",  # light blue
                 "batch3" = "#009E73")  # bluish green
p_fuscc_pre <- autoplot(pca_pre, data = meta2, colour = "batch", shape = "TNBC") +
  scale_colour_manual(values = batch_colors) +
  guides(
    shape = guide_legend(override.aes = list(size = 5)),
    colour = guide_legend(override.aes = list(size = 5))
  ) +
  ggtitle("FUSCC TNBCs\nPre-Batch Corrected PCA") +
  theme_classic(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold", color = "black", hjust = 0.5, size = 14),
    axis.title = element_text(face = "bold", color = "black"),
    axis.text = element_text(face = "bold", color = "black"),
    axis.line = element_line(color = "black"),
    axis.ticks = element_line(color = "black"),
    legend.title = element_text(face = "bold", color = "black"),
    legend.text = element_text(face = "bold", color = "black")
  )


ggsave("Processed_Data/Batcheffects_Plots/PCAs/Fuscc_PCA_withoutBatchadjust.pdf", p_fuscc_pre, width = 4, height = 4)
ggsave("Processed_Data/Batcheffects_Plots/PCAs/Fuscc_PCA_withoutBatchadjust.png", p_fuscc_pre, width = 4, height = 4, dpi = 300,bg = "white")
# ------------------------ Variance Partition Before Batch Adjustment ------------------------ #
meta2 <- meta2 |> mutate(
  Batch = factor(batch),
  AGE = as.numeric(Age_at_surgery),
  mRNA_Subtype=mRNA_Subtype
)


form <- ~ AGE + (1 | Batch) + (1 | mRNA_Subtype)
vp_pre <- fitExtractVarPartModel(tpm_filtered, form, meta2) %>% sortCols()

pdf("Processed_Data/Batcheffects_Plots/VariancePartition/Fuscc_VarPart_withoutBatchadjust.pdf", width = 8, height = 6)
vp_colors <- c(
  "AGE" = "brown",    # orange
  "Batch" = "#018571",             # light blue
  "mRNA_Subtype" = "skyblue",     # bluish green
  "Residuals" = "#999999"          # grey
)

# Plot with fixed colors
vp_plot <- plotVarPart(vp_pre, col = vp_colors) +
  ggtitle("FUSCC\nPre-Batch Variance Decomposition") +
  theme_classic(base_size = 14) +
  theme(
    plot.title = element_text(face = "bold", color = "black", hjust = 0.5),
    axis.title = element_text(face = "bold", color = "black"),
    axis.text = element_text(face = "bold", color = "black",angle = 90),
    legend.title = element_text(face = "bold", color = "black"),
    legend.text = element_text(face = "bold", color = "black")
  )
ggsave("Processed_Data/Batcheffects_Plots/VariancePartition/Fuscc_VarPart_withoutBatchadjust.pdf",
       vp_plot, width = 7, height = 5)
ggsave("Processed_Data/Batcheffects_Plots/VariancePartition/Fuscc_VarPart_withoutBatchadjust.png",
       vp_plot, width = 7, height = 5, dpi = 300)

# ------------------------ ComBat Batch Adjustment ------------------------ #
tpm_batch <- ComBat(as.matrix(tpm_filtered), batch = meta2$Batch)

# ------------------------ Variance Partition After Batch Adjustment ------------------------ #
vp_post <- fitExtractVarPartModel(tpm_batch, form, meta2) %>% sortCols()
pdf("Processed_Data/Batcheffects_Plots/VariancePartition/Fuscc_VarPart_Batchadjust.pdf", width = 8, height = 6)
vp_colors <- c(
  "Age_at_surgery" = "brown",    # orange
  "batch" = "#018571",             # light blue
  "mRNA_Subtype" = "skyblue",     # bluish green
  "Residuals" = "#999999"          # grey
)

# Plot with fixed colors
vp_plot <- plotVarPart(vp_post, col = vp_colors) +
  ggtitle("FUSCC\nPost-Batch Variance Decomposition") +
  theme_classic(base_size = 14) +
  theme(
    plot.title = element_text(face = "bold", color = "black", hjust = 0.5),
    axis.title = element_text(face = "bold", color = "black"),
    axis.text = element_text(face = "bold", color = "black",angle = 90),
    legend.title = element_text(face = "bold", color = "black"),
    legend.text = element_text(face = "bold", color = "black")
  )
ggsave("Processed_Data/Batcheffects_Plots/VariancePartition/Fuscc_VarPart_Batchadjust.pdf",
       vp_plot, width = 7, height = 5)
ggsave("Processed_Data/Batcheffects_Plots/VariancePartition/Fuscc_VarPart_Batchadjust.png",
       vp_plot, width = 7, height = 5, dpi = 300)

# ------------------------ PCA After Batch Correction ------------------------ #
pca_post <- prcomp(t(tpm_batch), center = TRUE, scale. = TRUE)
p_fuscc_post <- autoplot(pca_post, data = meta2, colour = "batch", shape = "TNBC") +
  scale_colour_manual(values = batch_colors) +
  guides(
    shape = guide_legend(override.aes = list(size = 5)),
    colour = guide_legend(override.aes = list(size = 5))
  ) +
  ggtitle("FUSCC TNBCs\nPost-Batch Corrected PCA") +
  theme_classic(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold", color = "black", hjust = 0.5, size = 14),
    axis.title = element_text(face = "bold", color = "black"),
    axis.text = element_text(face = "bold", color = "black"),
    axis.line = element_line(color = "black"),
    axis.ticks = element_line(color = "black"),
    legend.title = element_text(face = "bold", color = "black"),
    legend.text = element_text(face = "bold", color = "black")
  )

ggsave("Processed_Data/Batcheffects_Plots/PCAs/Fuscc_PCA_Batchadjust.pdf", p_fuscc_post, width = 4, height = 4)
ggsave("Processed_Data/Batcheffects_Plots/PCAs/Fuscc_PCA_Batchadjust.png", p_fuscc_post, width = 4, height = 4, dpi = 300,bg = "white")

# ------------------------ Save Final Output ------------------------ #
write.csv(tpm_batch, "Processed_Data/Processed_Individual_Datasets/FUSCC_RNAseq_TPM_log2_BatchAdjusted.csv")
