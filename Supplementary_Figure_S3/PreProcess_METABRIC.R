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

# Took the METABRIC Data -> https://www.cbioportal.org/study/summary?id=brca_metabric
# mentioned its log2 normalised -> meta_mrna_illumina_microarray.txt

metafile1 <- fread("Metadata/Metabric_data_clinical_patient.txt")
metafile1 <- as.data.frame(metafile1)
colnames(metafile1) <- metafile1[4,]
metafile1 <- metafile1[-c(1:4),]
dim(metafile1)  #2509   24
metafile2 <- fread("Metadata/Metabric_meta_clinical_sample.txt")
metafile2 <- as.data.frame(metafile2)
colnames(metafile2) <- metafile2[4,]
metafile2 <- metafile2[-c(1:4),]
dim(metafile2)  # 2509   13
metafile <- merge(metafile1,metafile2,by="PATIENT_ID")
metafile$TNBC <- ifelse(metafile$HER2_STATUS == "Negative" &
                          metafile$PR_STATUS == "Negative" &
                          metafile$ER_STATUS == "Negative",
                        "YES", "NO")
write.csv(metafile,"Metadata/Full_Metabric_Metadata.csv")
metafile <- metafile[metafile$TNBC=="YES",]
exp_mat <- fread('Raw_Data/Raw_Expmat/METABRIC_data_mrna_illumina_microarray.txt')
exp_mat <- as.data.frame(exp_mat)
table(duplicated(exp_mat$Hugo_Symbol))
exp_mat <- exp_mat[,!colnames(exp_mat) %in% c("Entrez_Gene_Id")]
exp_mat[1:5,1:5]
exp_mat$Variance <- apply(exp_mat[,2: dim(exp_mat)[2]], 1, var)
result <- exp_mat %>%
  group_by(Hugo_Symbol) %>%
  arrange(desc(Variance)) %>%
  dplyr::slice(1) %>%
  ungroup()

dim(result) #20385  1982

result <- tibble::column_to_rownames(result, var = "Hugo_Symbol")
result[1:5,1:5]
result <- result[,!colnames(result) %in% c("Variance")]
result <- result[,metafile$PATIENT_ID]
result <- result[complete.cases(result),]

pca_pre <- prcomp(t(result), center = TRUE, scale. = TRUE)
table(metafile$COHROT)
metafile$TNBC <- "TNBC"
batch_colors <- qualitative_hcl(5, palette = "Dark 3")
metafile <- as.data.frame(metafile)
metafile$COHORT <- as.factor(metafile$COHORT)
p_pca_pre <- autoplot(pca_pre, data = metafile, colour = "COHORT", shape = "TNBC") +
  ggtitle("METABRIC TNBCs\nPre-Batch Corrected PCA") +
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

ggsave("Processed_Data/Batcheffects_Plots/PCAs/METABRIC_PCA_withoutBatchadjust.pdf", p_pca_pre, width = 7, height = 6)
ggsave("Processed_Data/Batcheffects_Plots/PCAs/METABRIC_PCA_withoutBatchadjust.png", p_pca_pre, width = 7, height = 6, dpi = 300)

# ---------------------- Variance Partition Pre ----------------------- #
metafile <- metafile |> mutate(
  COHORT = factor(COHORT),
  AGE = as.numeric(AGE_AT_DIAGNOSIS)
)
metafile <- as.data.frame(metafile)
rownames(metafile) <- metafile$PATIENT_ID
metafile <- metafile[colnames(result), ]

form <- ~ AGE + (1 | COHORT) 
vp_pre <- fitExtractVarPartModel(result, form, metafile)
vp_pre <- sortCols(vp_pre)

vp_colors <- c(
  "AGE" = "#A6611A",
  "COHORT" = "#018571",
  "Residuals" = "#999999"
)

p_vp_pre <- plotVarPart(vp_pre, col = vp_colors) +
  ggtitle("METABRIC\nPre-Batch Variance Decomposition") +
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

ggsave("Processed_Data/Batcheffects_Plots/VariancePartition/METABRIC_VarPart_withoutBatchadjust.pdf", p_vp_pre, width = 7, height = 5)
ggsave("Processed_Data/Batcheffects_Plots/VariancePartition/METABRIC_VarPart_withoutBatchadjust.png", p_vp_pre, width = 7, height = 5, dpi = 300)

# --------------------------- Batch Correction ------------------------- #
metafile$COHORT <- as.factor(metafile$COHORT)
batch_corrected <- ComBat(as.matrix(result), batch = metafile$COHORT)

# --------------------------- PCA Post-Batch --------------------------- #
pca_post <- prcomp(t(batch_corrected), center = TRUE, scale. = TRUE)
p_pca_post <- autoplot(pca_post, data = metafile, colour = "COHORT", shape = "TNBC") +
  scale_colour_manual(values = batch_colors) +
  guides(
    shape = guide_legend(override.aes = list(size = 5)),
    colour = guide_legend(override.aes = list(size = 5))
  ) +
  ggtitle("METABRIC TNBCs\nPost-Batch Corrected PCA") +
  theme_classic(base_size = 14) +
  theme(
    plot.title = element_text(face = "bold", color = "black", hjust = 0.5),
    axis.title = element_text(face = "bold", color = "black"),
    axis.text = element_text(face = "bold", color = "black"),
    legend.text = element_text(face = "bold"),
    legend.title = element_text(face = "bold")
  )

ggsave("Processed_Data/Batcheffects_Plots/PCAs/METABRIC_PCA_Batchadjust.pdf", p_pca_post, width = 6.5, height = 6)
ggsave("Processed_Data/Batcheffects_Plots/PCAs/METABRIC_PCA_Batchadjust.png", p_pca_post, width = 6.5, height = 6, dpi = 300)

# ----------------------- Variance Partition Post ---------------------- #
vp_post <- fitExtractVarPartModel(batch_corrected, form, metafile)
vp_post <- sortCols(vp_post)

p_vp_post <- plotVarPart(vp_post, col = vp_colors) +
  ggtitle("METABRIC\nPost-Batch Variance Decomposition") +
  theme_classic(base_size = 14) +
  theme(
    plot.title = element_text(face = "bold", color = "black", hjust = 0.5),
    axis.title = element_text(face = "bold", color = "black"),
    axis.text = element_text(face = "bold", color = "black"),
    legend.text = element_text(face = "bold"),
    legend.title = element_text(face = "bold")
  )

ggsave("Processed_Data/Batcheffects_Plots/VariancePartition/METABRIC_VarPart_Batchadjust.pdf", p_vp_post, width = 7, height = 5)
ggsave("Processed_Data/Batcheffects_Plots/VariancePartition/METABRIC_VarPart_Batchadjust.png", p_vp_post, width = 7, height = 5, dpi = 300)

# ------------------------ Save Corrected Matrix ------------------------ #
write.csv(batch_corrected, "Processed_Data/Processed_Individual_Datasets/METABRIC_logintensity_BatchAdjusted.csv")
