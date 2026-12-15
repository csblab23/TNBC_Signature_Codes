# =============================================================================
#        Kaplan-Meier Curves of MetaSig Risk Groups
# =============================================================================
# Description:
# This script compares survival between MetaSig high- and low-risk patients in
# the pooled discovery cohorts and in the external validation cohorts
# (JBordet and GSE19615 for EFS; JBordet for OS). Risk groups use the frozen
# Q3 cutoff of the discovery risk scores, applied unchanged to every cohort
# (MetaSig = "DCGS__DeepSurv__w-none" in the model output files).
#
# Inputs:
#   - MetaSig predictions with survival time and event, and Q3 cutoffs (Model_Results/<EP>/)
#
# Outputs:
#   - One Kaplan-Meier panel per cohort and a shared legend (Plots/)
#   - Log-rank p, hazard ratio and group sizes per panel
#
# Manuscript:
#   - Figure 5D (EFS)
#   - Supplementary Figure S8D (OS)
#
# =============================================================================

suppressPackageStartupMessages({
  library(survival)
  library(survminer)
  library(ggplot2)
  library(cowplot)
})

# -------------------- Settings --------------------
RESULTS  <- "Figure_4_S8/Model_Results"
OUT      <- "Figure_4_S8/Plots"
MODEL_ID <- "DCGS__DeepSurv__w-none"        # MetaSig
PANEL    <- c(EFS = "Figure_5D", OS = "Figure_S8D")
YLAB     <- c(EFS = "Event-Free Survival", OS = "Overall Survival")
DISC     <- list(EFS = c("TCGA", "FUSCC", "SCANB", "METABRIC", "GSE21653", "GSE58812"),
                 OS  = c("TCGA", "FUSCC", "SCANB", "METABRIC", "GSE58812"))
VALID    <- list(EFS = c("JBordet (Val-01)" = "JBordet", "GSE19615 (Val-02)" = "GSE19615"),
                 OS  = c("JBordet (Val-01)" = "JBordet"))
PAL      <- c("#6BBFC3", "#C65AA0")         # Low, High

dir.create(OUT, showWarnings = FALSE)

read_pred <- function(root, cohorts) {
  fs <- file.path(root, "predictions", "final", cohorts, paste0(MODEL_ID, ".csv"))
  if (!all(file.exists(fs))) stop("missing prediction files:\n  ", paste(fs[!file.exists(fs)], collapse = "\n  "))
  d <- do.call(rbind, lapply(fs, read.csv))
  data.frame(time = d$time_years * 12, event = d$event, risk = d$risk_score)   # months
}

km_panel <- function(d, title, ylab) {
  d <- d[is.finite(d$time) & d$time > 0 & !is.na(d$event), ]
  d$risk_group <- factor(d$group, levels = c("Low", "High"), labels = c("Low-risk", "High-risk"))
  fit <- survfit(Surv(time, event) ~ risk_group, data = d)
  hr  <- summary(coxph(Surv(time, event) ~ risk_group, data = d))$conf.int[1, c(1, 3, 4)]
  g <- ggsurvplot(fit, data = d, pval = TRUE, color = "risk_group", palette = PAL, conf.int = FALSE,
                  risk.table = FALSE, surv.median.line = "hv", title = title, legend = "none",
                  xlab = "Time (months)", ylab = ylab,
                  ggtheme = theme_classic() + theme(plot.title = element_text(size = 14, hjust = 0.5),
                                                    axis.line = element_line(colour = "black"),
                                                    panel.grid.major = element_line(colour = "grey90"),
                                                    panel.grid.minor = element_blank(),
                                                    axis.text = element_text(size = 12),
                                                    panel.border = element_rect(colour = "black", linewidth = 1, fill = NA)))
  n_low <- sum(d$risk_group == "Low-risk"); n_high <- sum(d$risk_group == "High-risk")
  # "N = " beside each curve: right-aligned at the end of its follow-up, just above the curve near its end
  lab <- do.call(rbind, lapply(levels(d$risk_group), function(gr) {
    xm <- max(d$time[d$risk_group == gr])
    s1 <- survfit(Surv(time, event) ~ 1, data = d[d$risk_group == gr, ])
    data.frame(group = gr, x = xm, y = min(1, summary(s1, times = 0.9 * xm, extend = TRUE)$surv + 0.08))
  }))
  if (abs(diff(lab$y)) < 0.08) lab$y[2] <- lab$y[2] - 0.17          # keep the two labels apart
  plt <- g$plot +
    annotate("text", x = lab$x, y = lab$y, label = paste0("N = ", c(n_low, n_high)), colour = PAL,
             hjust = 1, size = 4)
  list(plot = plt, row = data.frame(panel = title, n = nrow(d), events = sum(d$event), n_low = n_low, n_high = n_high,
                                    HR = hr[1], HR_lo = hr[2], HR_hi = hr[3], logrank_p = surv_pvalue(fit, data = d)$pval))
}

# shared legend: Risk group  - Low-risk  - High-risk
legend_dummy <- ggplot(data.frame(x = 1:2, y = 1:2, g = factor(c("Low-risk", "High-risk"), levels = c("Low-risk", "High-risk"))),
                       aes(x, y, colour = g)) +
  geom_line(linewidth = 1) + geom_point(shape = 3, size = 3) +
  scale_colour_manual(values = PAL, name = "Risk group") +
  theme_classic() + theme(legend.position = "bottom", legend.text = element_text(size = 12),
                          legend.title = element_text(size = 12))
ggsave(file.path(OUT, "Figure_5D_S8D_legend.png"), cowplot::get_legend(legend_dummy),
       width = 4, height = 0.4, dpi = 600, bg = "white")

# =============================================================================
rows <- list()
for (EP in names(PANEL)) {
  root <- file.path(RESULTS, EP)
  cuts <- read.csv(file.path(root, "metrics", "q3_cutoffs_from_training_scores.csv"))
  q3   <- cuts$Q3[cuts$design == "final" & cuts$config == MODEL_ID]
  stopifnot(length(q3) == 1)
  
  sets <- c(list(Discovery = read_pred(root, DISC[[EP]])),
            lapply(VALID[[EP]], function(co) read_pred(root, co)))
  for (title in names(sets)) {
    d <- sets[[title]]; d$group <- ifelse(d$risk > q3, "High", "Low")
    res <- km_panel(d, title, YLAB[[EP]])
    tag <- gsub("[^A-Za-z0-9]+", "_", sub(" \\(.*", "", title))
    f <- file.path(OUT, paste0(PANEL[[EP]], "_", EP, "_KM_", tag, ".png"))
    ggsave(f, res$plot, width = 3, height = 3, dpi = 600, bg = "white")
    rows[[length(rows) + 1]] <- cbind(endpoint = EP, q3_cutoff = q3, res$row)
    message(sprintf("%s %s: n = %d, high = %d, log-rank p = %.2g", EP, title, res$row$n, res$row$n_high, res$row$logrank_p))
  }
}
write.csv(do.call(rbind, rows), file.path(OUT, "Figure_5D_S8D_KM_summary.csv"), row.names = FALSE)