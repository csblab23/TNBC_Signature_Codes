# =============================================================================
#     Hallmark Pathway Enrichment between MetaSig Risk Groups per TNBC Subtype
# =============================================================================
# Description:
# This script compares MetaSig high- and low-risk tumours within each
# TNBCtype-4 subtype (BL1, BL2, M, LAR) of the pooled discovery cohorts, for
# EFS and OS (MetaSig = "DCGS__DeepSurv__w-none" in the model output files;
# risk groups at the frozen discovery Q3 cutoff). For each subtype, genes are
# tested with a Wilcoxon rank-sum test (FDR), ranked by the difference in mean
# z-scored expression (high - low), and tested for Hallmark enrichment with
# GSEA (clusterProfiler). Pathways with FDR < 0.05 in at least one subtype are
# plotted; non-significant subtype-pathway pairs are marked "ns".
#
# Inputs:
#   - MetaSig predictions and Q3 cutoffs (Model_Results/<EP>/)
#   - Discovery metadata (combined_metadata_all6_tpm.csv): TNBC_TYPE_4
#   - Per-cohort z-scored expression (Discovery_combined_expression_scaled.csv)
#   - Hallmark gene sets (h.all.v2025.1.Hs.symbols.gmt)
#
# Outputs:
#   - Hallmark NES figure, EFS (A) and OS (B) (Plots/)
#   - Per-subtype GSEA and Wilcoxon tables, group sizes, pathway order
#
# Manuscript:
#   - Supplementary Figure S15A (EFS)
#   - Supplementary Figure S15B (OS)
#
# =============================================================================

suppressPackageStartupMessages({
  library(readr); library(dplyr); library(tibble); library(ggplot2); library(patchwork)
  library(clusterProfiler); library(GSEABase)
})

# -------------------- Settings --------------------
RESULTS   <- "Figure_5_and_S8/Model_Results"
META_CSV  <- file.path("Metadata", "combined_metadata_all6_tpm.csv")
EXPR_CSV  <- file.path("Processed_Data", "Processed_Individual_Datasets",
                       "Discovery_combined_expression_scaled.csv")
GMT       <- file.path("Data", "h.all.v2025.1.Hs.symbols.gmt")
OUT       <- "Plots"
TAB       <- file.path(OUT, "Figure_S15_tables")
MODEL_ID  <- "DCGS__DeepSurv__w-none"       # MetaSig
FIG       <- "Figure_S15"
PANEL     <- c(EFS = "A", OS = "B")
SUBTYPES  <- c("BL1", "BL2", "M", "LAR")
FDR_CUT   <- 0.05
dir.create(TAB, recursive = TRUE, showWarnings = FALSE)

remove_paths <- c(
  "HALLMARK_UNFOLDED_PROTEIN_RESPONSE", "HALLMARK_ALLOGRAFT_REJECTION", "HALLMARK_XENOBIOTIC_METABOLISM",
  "HALLMARK_PANCREAS_BETA_CELLS", "HALLMARK_UV_RESPONSE_DN", "HALLMARK_UV_RESPONSE_UP",
  "HALLMARK_SPERMATOGENESIS", "HALLMARK_KRAS_SIGNALING_DN", "HALLMARK_APICAL_JUNCTION", "HALLMARK_APICAL_SURFACE"
)
pathway_short <- c(
  "EPITHELIAL MESENCHYMAL TRANSITION" = "EMT",
  "INTERFERON GAMMA RESPONSE" = "IFNγ RESPONSE",
  "INTERFERON ALPHA RESPONSE" = "IFNα RESPONSE",
  "IL6 JAK STAT3 SIGNALING" = "IL6/JAK/STAT3",
  "IL2 STAT5 SIGNALING" = "IL2/STAT5"
)

# -------------------- Load metadata, expression, Hallmark --------------------
metadata <- as.data.frame(read_csv(META_CSV, show_col_types = FALSE))
metadata$PATIENT_ID <- trimws(as.character(metadata$PATIENT_ID))

expr <- as.data.frame(read_csv(EXPR_CSV, show_col_types = FALSE))
expr <- as.matrix(column_to_rownames(expr, names(expr)[1]))   # first column = gene symbols
colnames(expr) <- trimws(colnames(expr))
message("expression: ", nrow(expr), " genes x ", ncol(expr), " samples")

hallmark_gmt <- getGmt(GMT)
term2gene <- do.call(rbind, lapply(hallmark_gmt, function(gs)
  data.frame(term = gs@setName, gene = geneIds(gs))))

# -------------------- MetaSig scores + Q3 groups --------------------
get_risk <- function(ep) {
  root <- file.path(RESULTS, ep)
  disc <- if (ep == "OS") c("TCGA", "FUSCC", "SCANB", "METABRIC", "GSE58812") else
    c("TCGA", "FUSCC", "SCANB", "METABRIC", "GSE21653", "GSE58812")
  sc <- do.call(rbind, lapply(disc, function(co) {
    x <- read.csv(file.path(root, "predictions", "final", co, paste0(MODEL_ID, ".csv")), check.names = FALSE)
    data.frame(PATIENT_ID = trimws(as.character(x$patient_id)), cohort = co, risk_score = x$risk_score)
  }))
  cuts <- read_csv(file.path(root, "metrics", "q3_cutoffs_from_training_scores.csv"), show_col_types = FALSE)
  q3   <- cuts$Q3[cuts$design == "final" & cuts$config == MODEL_ID]
  stopifnot(length(q3) == 1)
  sc$risk_group <- factor(ifelse(sc$risk_score > q3, "High", "Low"), levels = c("Low", "High"))
  message(sprintf("%s | Q3 cutoff = %.6f | High = %d, Low = %d", ep, q3,
                  sum(sc$risk_group == "High"), sum(sc$risk_group == "Low")))
  attr(sc, "Q3") <- q3
  sc
}

# -------------------- One subtype: Wilcoxon + GSEA --------------------
run_gsea <- function(sc, subtype, ep) {
  ids <- metadata$PATIENT_ID[!is.na(metadata$TNBC_TYPE_4) & metadata$TNBC_TYPE_4 == subtype]
  ids <- intersect(intersect(ids, colnames(expr)), sc$PATIENT_ID)
  conditions <- droplevels(sc$risk_group[match(ids, sc$PATIENT_ID)]); names(conditions) <- ids
  n_low <- sum(conditions == "Low"); n_high <- sum(conditions == "High")
  message(sprintf("  %s %s: %d patients (Low %d, High %d)", ep, subtype, length(ids), n_low, n_high))
  if (min(n_low, n_high) < 3) { message("    skipped: fewer than 3 patients in a group"); return(NULL) }
  
  x <- expr[, ids, drop = FALSE]
  pvalues <- apply(x, 1, function(v) suppressWarnings(wilcox.test(v ~ conditions)$p.value))
  fold_change <- rowMeans(x[, conditions == "High", drop = FALSE]) - rowMeans(x[, conditions == "Low", drop = FALSE])
  de <- data.frame(gene = rownames(x), foldChange = fold_change, pValue = pvalues,
                   FDR = p.adjust(pvalues, method = "fdr"))
  de <- de[!is.na(de$foldChange), ]
  write.csv(de[order(de$pValue), ], file.path(TAB, sprintf("%s_%s_%s_DE_wilcoxon.csv", FIG, ep, subtype)), row.names = FALSE)
  
  gene_list <- de$foldChange; names(gene_list) <- de$gene
  gene_list <- sort(gene_list[!duplicated(names(gene_list))], decreasing = TRUE)
  
  set.seed(123)
  g <- GSEA(geneList = gene_list, TERM2GENE = term2gene, pvalueCutoff = 1, pAdjustMethod = "fdr",
            minGSSize = 10, eps = 0, nPermSimple = 10000, verbose = FALSE)@result
  g$Subtype <- subtype; g$n_high <- n_high; g$n_low <- n_low
  write.csv(g, file.path(TAB, sprintf("%s_%s_%s_gsea_hallmark.csv", FIG, ep, subtype)), row.names = FALSE)
  message(sprintf("    significant Hallmark sets (FDR < %.2f): %d", FDR_CUT, sum(g$p.adjust < FDR_CUT)))
  g
}

clean_names <- function(x) {
  x <- gsub("_", " ", gsub("^HALLMARK_", "", x))
  recode(x, !!!pathway_short, .default = x)
}

# -------------------- NES panel --------------------
nes_plot <- function(all_gsea, ep) {
  all_gsea <- all_gsea %>% filter(!Description %in% remove_paths)
  keep <- all_gsea %>% group_by(Description) %>% summarise(sig = any(p.adjust < FDR_CUT)) %>%
    filter(sig) %>% pull(Description)
  plot_df <- all_gsea %>% filter(Description %in% keep)
  
  # "ns": pathway not significant in a subtype, or subtype not tested
  ns_df <- bind_rows(
    expand.grid(Description = keep, Subtype = SUBTYPES, stringsAsFactors = FALSE) %>%
      anti_join(plot_df %>% select(Description, Subtype), by = c("Description", "Subtype")),
    plot_df %>% filter(p.adjust >= FDR_CUT) %>% select(Description, Subtype))
  
  plot_df$Status <- ifelse(plot_df$NES > 0, "High", "Low")
  plot_df$Description <- clean_names(plot_df$Description)
  ns_df$Description   <- clean_names(ns_df$Description)
  
  path_order <- plot_df %>% filter(p.adjust < FDR_CUT) %>%    # alphabetical (dplyr C locale), as submitted
    group_by(Description) %>% summarise(.groups = "drop") %>% pull(Description)
  write.csv(data.frame(endpoint = ep, pathway = path_order),
            file.path(TAB, sprintf("%s_%s_pathway_order.csv", FIG, ep)), row.names = FALSE)
  lv <- rev(path_order)
  plot_df <- plot_df %>% mutate(Description = factor(Description, levels = lv),
                                Subtype = factor(Subtype, levels = SUBTYPES))
  ns_df   <- ns_df %>% mutate(Description = factor(Description, levels = lv),
                              Subtype = factor(Subtype, levels = SUBTYPES))
  
  ggplot() +
    geom_col(data = filter(plot_df, p.adjust < FDR_CUT), aes(x = NES, y = Description, fill = Status), width = 0.8) +
    geom_text(data = ns_df, aes(x = 0.35, y = Description), label = "ns",
              size = 4, colour = "black", fontface = "italic") +
    geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.6) +
    facet_wrap(~ Subtype, nrow = 1, drop = FALSE) +
    scale_y_discrete(drop = FALSE) +
    scale_fill_manual(name = "Risk group", values = c(Low = "#6BBFC3", High = "#C65AA0"),
                      breaks = c("Low", "High"), labels = c(Low = "Low-risk", High = "High-risk"),
                      drop = FALSE) +
    labs(x = "Normalized Enrichment Score (NES)", y = NULL, tag = PANEL[[ep]]) +
    theme_classic(base_size = 18) +
    theme(strip.text = element_text(size = 18), axis.text.y = element_text(size = 12),
          axis.title.x = element_text(size = 18), legend.title = element_text(size = 16),
          legend.text = element_text(size = 14), panel.spacing = unit(1, "cm"),
          plot.tag = element_text(face = "bold", size = 24))
}

# -------------------- Run --------------------
panels <- list(); sizes <- list()
for (ep in names(PANEL)) {
  sc <- get_risk(ep)
  g  <- bind_rows(lapply(SUBTYPES, function(s) run_gsea(sc, s, ep)))
  sizes[[ep]] <- g %>% distinct(Subtype, n_low, n_high) %>% mutate(endpoint = ep, Q3_cutoff = attr(sc, "Q3"))
  if (!any(g$p.adjust < FDR_CUT)) { message(ep, ": no pathway with FDR < ", FDR_CUT, " - no panel"); next }
  panels[[ep]] <- nes_plot(g, ep)
}
write.csv(bind_rows(sizes), file.path(TAB, paste0(FIG, "_group_sizes.csv")), row.names = FALSE)
print(bind_rows(sizes))

fig <- wrap_plots(panels, ncol = 1) + plot_layout(guides = "collect") &
  theme(legend.position = "top")
ggsave(file.path(OUT, paste0(FIG, "_hallmark_NES.png")), fig,
       width = 20, height = 11 * length(panels), dpi = 600, bg = "white")
message("Output: ", normalizePath(OUT))