# =============================================================================
#        TNBCtype-4 Subtype Distribution Across MetaSig Risk Groups
# =============================================================================
# Description:
# This script compares TNBCtype-4 subtypes between MetaSig high- and low-risk
# patients in the discovery cohorts. Risk groups use the frozen Q3 cutoff of
# the discovery risk scores (MetaSig = "DCGS__DeepSurv__w-none" in the model
# output files).
#
# Inputs:
#   - MetaSig predictions and Q3 cutoffs (Model_Results/<EP>/)
#   - Discovery metadata with TNBC_TYPE_4 (combined_metadata_all6_tpm.csv)
#
# Outputs:
#   - Stacked bar plot and legend (Plots/)
#   - Subtype counts and chi-square / Fisher / Cramer's V tables
#
# Manuscript:
#   - Figure 4F (EFS)
#   - Supplementary Figure S8E (OS)
#
# =============================================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(readr)
  library(grid)
})

# -------------------- Settings --------------------
RESULTS  <- "Model_Results"
META_CSV <- file.path("..", "Metadata", "combined_metadata_all6_tpm.csv")
OUT      <- "Plots"
MODEL_ID <- "DCGS__DeepSurv__w-none"        # MetaSig
PANEL    <- c(EFS = "Figure_4F", OS = "Figure_S8E")
DISC     <- list(EFS = c("TCGA", "FUSCC", "SCANB", "METABRIC", "GSE21653", "GSE58812"),
                 OS  = c("TCGA", "FUSCC", "SCANB", "METABRIC", "GSE58812"))
PLOT_W   <- 11
PLOT_H   <- 5.5

subtype_colors <- c(BL1 = "sandybrown", BL2 = "wheat1", LAR = "lightskyblue1", M = "pink", UNS = "gray")
subtype_order  <- c("UNS", "M", "LAR", "BL2", "BL1")    # stacking order, bottom to top

dir.create(OUT, showWarnings = FALSE)
stopifnot(file.exists(META_CSV))
meta <- read_csv(META_CSV, show_col_types = FALSE) %>% mutate(PATIENT_ID = trimws(as.character(PATIENT_ID)))

# percentages rounded so that each risk group sums to exactly 100 (largest remainder)
round_preserve_sum <- function(pct) {
  floors <- floor(pct)
  need   <- round(100 - sum(floors))
  idx    <- order(pct - floors, decreasing = TRUE)
  if (need > 0) floors[idx[seq_len(need)]] <- floors[idx[seq_len(need)]] + 1
  floors
}

# subtype x risk group: chi-square, simulated Fisher, Cramer's V
assoc_stats <- function(df) {
  tb <- table(df$risk_group, df$TNBC_TYPE_4)
  tb <- tb[, colSums(tb) > 0, drop = FALSE]
  ch <- suppressWarnings(chisq.test(tb))
  set.seed(2026)
  fi <- fisher.test(tb, simulate.p.value = TRUE, B = 1e5)
  data.frame(n = sum(tb), chi_sq = unname(ch$statistic), df = unname(ch$parameter), p_chisq = ch$p.value,
             p_fisher_sim = fi$p.value,
             cramers_v = sqrt(unname(ch$statistic) / (sum(tb) * (min(dim(tb)) - 1))),
             min_expected = min(ch$expected))
}

# legend saved as its own file, one subtype per line
save_legend <- function(p, outfile) {
  g   <- ggplotGrob(p + theme(legend.position = "right", legend.direction = "vertical") +
                      guides(fill = guide_legend(ncol = 1)))
  leg <- g$grobs[grep("guide-box", g$layout$name)]
  leg <- leg[!vapply(leg, inherits, logical(1), "zeroGrob")][[1]]
  w <- convertWidth(sum(leg$widths), "in", valueOnly = TRUE) + 0.2
  h <- convertHeight(sum(leg$heights), "in", valueOnly = TRUE) + 0.2
  png(paste0(outfile, ".png"), width = w, height = h, units = "in", res = 300, bg = "white")
  grid.newpage(); grid.draw(leg); dev.off()
}

stacked_bar <- function(df, outfile, subtitle) {
  d <- df %>%
    filter(!is.na(TNBC_TYPE_4), !is.na(risk_group)) %>%
    count(risk_group, subtype = TNBC_TYPE_4) %>%
    group_by(risk_group) %>%
    mutate(total = sum(n), pct_raw = n / total * 100, pct = round_preserve_sum(pct_raw)) %>%
    ungroup() %>%
    mutate(label      = paste0("N=", n, "\n(", pct, "%)"),
           risk_label = paste0(risk_group, "-risk\n(N=", total, ")"),
           subtype    = factor(subtype, levels = subtype_order),
           label_size = ifelse(pct > 10, 7, 5.5))
  d$risk_label <- factor(d$risk_label, levels = c(unique(d$risk_label[d$risk_group == "High"]),
                                                  unique(d$risk_label[d$risk_group == "Low"])))
  
  p <- ggplot(d, aes(x = risk_label, y = pct, fill = subtype)) +
    geom_col(width = 0.75, color = "white", linewidth = 0.4) +
    geom_text(data = filter(d, pct >= 2), aes(label = label, size = label_size),
              position = position_stack(vjust = 0.5), lineheight = 0.9) +
    scale_size_identity() +
    scale_fill_manual(values = subtype_colors, name = "TNBCType4", breaks = rev(subtype_order)) +
    scale_y_continuous(expand = c(0, 0), limits = c(0, 105), labels = function(x) paste0(x, "%")) +
    scale_x_discrete(limits = rev) +
    coord_flip(clip = "off") +
    labs(x = NULL, y = "Proportion (%)", subtitle = subtitle) +
    theme_classic(base_size = 14) +
    theme(axis.text = element_text(size = 18, color = "black"), axis.title = element_text(size = 18),
          legend.text = element_text(size = 19), legend.title = element_text(size = 19),
          legend.key.size = unit(0.5, "cm"), legend.position = "top",
          plot.subtitle = element_text(size = 15, colour = "#4A4A4A"),
          axis.line = element_line(linewidth = 0.4), axis.ticks = element_line(linewidth = 0.4))
  
  save_legend(p, paste0(outfile, "_legend"))
  p <- p + theme(legend.position = "none")
  ggsave(paste0(outfile, ".png"), p, width = PLOT_W, height = PLOT_H, dpi = 300, bg = "white")
  d
}

# =============================================================================
for (EP in names(PANEL)) {
  root <- file.path(RESULTS, EP)
  fs   <- file.path(root, "predictions", "final", DISC[[EP]], paste0(MODEL_ID, ".csv"))
  if (!all(file.exists(fs))) stop("missing prediction files:\n  ", paste(fs[!file.exists(fs)], collapse = "\n  "))
  sc <- bind_rows(lapply(fs, function(f)
    read_csv(f, show_col_types = FALSE) %>%
      transmute(PATIENT_ID = trimws(as.character(patient_id)), risk_score, cohort = basename(dirname(f)))))
  
  cuts <- read_csv(file.path(root, "metrics", "q3_cutoffs_from_training_scores.csv"), show_col_types = FALSE)
  q3   <- cuts$Q3[cuts$design == "final" & cuts$config == MODEL_ID]
  stopifnot(length(q3) == 1)
  sc$risk_group <- ifelse(sc$risk_score > q3, "High", "Low")
  
  df <- inner_join(sc, meta, by = "PATIENT_ID")
  message(EP, ": ", nrow(sc), " discovery patients, Q3 cutoff = ", signif(q3, 5),
          ", matched to metadata ", nrow(df), ", with TNBC_TYPE_4 ", sum(!is.na(df$TNBC_TYPE_4)))
  
  st  <- assoc_stats(filter(df, !is.na(TNBC_TYPE_4)))
  sub <- sprintf("%s | MetaSig, Q3 cutoff | chi-sq = %.1f (df %d), p = %s | Cramer's V = %.2f",
                 EP, st$chi_sq, st$df, format.pval(st$p_chisq, digits = 2, eps = 1e-4), st$cramers_v)
  
  base   <- file.path(OUT, paste0(PANEL[[EP]], "_", EP, "_TNBCtype4"))
  counts <- stacked_bar(df, base, sub)
  write.csv(select(counts, risk_group, subtype, n, total, pct_raw, pct), paste0(base, "_counts.csv"), row.names = FALSE)
  write.csv(cbind(endpoint = EP, model = "MetaSig", q3_cutoff = q3, st), paste0(base, "_stats.csv"), row.names = FALSE)
  message("saved ", base, ".png")
}