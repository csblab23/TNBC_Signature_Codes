# =============================================================================
#     MetaSig in Clinical and Molecular Subgroups of the Discovery Cohorts
# =============================================================================
# Description:
# This script tests whether MetaSig risk groups (MetaSig = "DCGS__DeepSurv__w-none"
# in the model output files; high vs low risk at the frozen discovery Q3
# cutoff) separate survival independently of clinical variables and within
# TNBC molecular subtypes, in the pooled discovery cohorts (apparent,
# in-sample performance).
#   Multivariable Cox model: Score_group + age group (above/below cohort median)
#   + nodal status + tumour size; missing nodal status / size (e.g. GSE58812)
#   kept as an "NA" level.
#   Kaplan-Meier curves (log-rank p) within clinical subgroups (nodal status,
#   tumour size, age) and within Burstein, TNBCtype-4 and TNBCtype-6 subtypes
#   (UNS and IM removed). Subgroup hazard ratios (Cox stratified by cohort) and
#   interaction p-values are saved as a table.
#
# Inputs:
#   - MetaSig predictions and Q3 cutoffs (Model_Results/<EP>/)
#   - Discovery metadata (combined_metadata_all6_tpm.csv): AGE, LN_STATUS,
#     SIZE_T, BURSTEIN, TNBC_TYPE_4, TNBC_TYPE_6, EFS/OS time and status
#
# Outputs:
#   - Multivariable forest + clinical-subgroup KM figure (Plots/)
#   - Molecular-subtype KM figures, EFS and OS (Plots/)
#   - Forest hazard ratios, subgroup statistics
#
# Manuscript:
#   - Supplementary Figure S10 (EFS A-D, OS E-H)
#   - Supplementary Figure S13 (EFS, subtypes)
#   - Supplementary Figure S14 (OS, subtypes)
#
# =============================================================================

suppressPackageStartupMessages({
  library(survival); library(ggplot2); library(patchwork); library(dplyr); library(readr)
  library(forestplot); library(grid); library(png)
})

# -------------------- Settings --------------------
RESULTS  <- "Figure_5_and_S8/Model_Results"
META_CSV <- file.path("Metadata", "combined_metadata_all6_tpm.csv")
OUT      <- "Plots"
PANELS   <- file.path(OUT, "Figure_S10_panels")      # forest PNGs used inside Figure S10
MODEL_ID <- "DCGS__DeepSurv__w-none"                 # MetaSig
FIG_SUB  <- c(EFS = "Figure_S13", OS = "Figure_S14")
PAL      <- c("#6BBFC3", "#C65AA0")                  # Low, High
AGE_MEDIAN <- c(TCGA = 55, FUSCC = 54, SCANB = 65, METABRIC = 55.64,
                GSE21653 = 56, GSE58812 = 57.34155)   # cohort medians (Table 1)
CLIN_VARS <- list(list(var = "LN_STATUS", drop = character(0)),
                  list(var = "SIZE_T",    drop = character(0)),
                  list(var = "AGE_group", drop = character(0)))
SUB_VARS  <- list(list(var = "BURSTEIN",    drop = character(0)),
                  list(var = "TNBC_TYPE_4", drop = "UNS"),
                  list(var = "TNBC_TYPE_6", drop = c("UNS", "IM")))
dir.create(PANELS, recursive = TRUE, showWarnings = FALSE)

# -------------------- Helpers --------------------
fmt_p <- function(p) if (is.na(p)) "p = NA" else if (p < 1e-4) "p < 0.0001" else
  paste0("p = ", format(signif(p, 2), scientific = FALSE))

# KM curves of one subgroup level
km_level <- function(s, lab) {
  f   <- survfit(Surv(time, event) ~ risk_group, data = s)
  grp <- if (is.null(f$strata)) as.character(unique(s$risk_group)) else sub("^risk_group=", "", names(f$strata))
  g   <- if (is.null(f$strata)) rep(grp, length(f$time)) else rep(grp, f$strata)
  cur <- rbind(data.frame(time = 0, surv = 1, n.censor = 0, risk_group = grp),
               data.frame(time = f$time, surv = f$surv, n.censor = f$n.censor, risk_group = g))
  cur$facet <- lab
  med <- do.call(rbind, lapply(split(cur, cur$risk_group), function(z) {
    t50 <- z$time[which(z$surv <= 0.5)[1]]
    if (length(t50) && !is.na(t50)) data.frame(risk_group = z$risk_group[1], median = t50, facet = lab) else NULL
  }))
  p <- if (length(unique(s$risk_group)) == 2 && sum(s$event) > 0)
    pchisq(survdiff(Surv(time, event) ~ risk_group, data = s)$chisq, 1, lower.tail = FALSE) else NA
  list(curve = cur, med = med, pv = data.frame(facet = lab, lab = fmt_p(p)),
       n = data.frame(facet = lab, Low = sum(s$risk_group == "Low"), High = sum(s$risk_group == "High")))
}

sub_data <- function(df, v, drop) {
  d <- df[!is.na(df[[v]]) & !(as.character(df[[v]]) %in% drop), ]
  d[[v]] <- droplevels(factor(d[[v]]))
  d
}

# one row of KM panels, strip "VARIABLE: level"
km_facet <- function(df, v, drop, ylab) {
  d    <- sub_data(df, v, drop); levs <- levels(d[[v]])
  labs <- paste0(v, ": ", levs)
  res  <- lapply(seq_along(levs), function(i) km_level(d[d[[v]] == levs[i], ], labs[i]))
  get  <- function(k) { x <- do.call(rbind, lapply(res, `[[`, k)); if (!is.null(x)) x$facet <- factor(x$facet, labs); x }
  cd <- get("curve"); md <- get("med"); pv <- get("pv"); nn <- get("n")
  cd$risk_group <- factor(cd$risk_group, c("Low", "High"))
  
  p <- ggplot(cd, aes(time, surv, colour = risk_group)) +
    geom_step(linewidth = 1) +
    geom_point(data = cd[cd$n.censor > 0, ], shape = "+", size = 4.5, show.legend = FALSE)
  if (!is.null(md)) p <- p +
    geom_segment(data = md, aes(x = 0, xend = median, y = 0.5, yend = 0.5), linetype = "dashed", colour = "black", inherit.aes = FALSE) +
    geom_segment(data = md, aes(x = median, xend = median, y = 0, yend = 0.5), linetype = "dashed", colour = "black", inherit.aes = FALSE)
  p + geom_text(data = pv, aes(x = 0, y = 0.08, label = lab), hjust = 0, size = 6, inherit.aes = FALSE) +
    geom_text(data = nn, aes(x = Inf, y = 1.00, label = paste0("N = ", Low)), colour = PAL[1],
              hjust = 1.08, vjust = 0.8, size = 4, fontface = "bold", inherit.aes = FALSE) +
    geom_text(data = nn, aes(x = Inf, y = 0.90, label = paste0("N = ", High)), colour = PAL[2],
              hjust = 1.08, vjust = 0.8, size = 4, fontface = "bold", inherit.aes = FALSE) +
    facet_wrap(~ facet, ncol = 4) +
    scale_colour_manual(values = c(Low = PAL[1], High = PAL[2]), labels = c("Low-risk", "High-risk"),
                        name = "Risk group", drop = FALSE) +
    scale_y_continuous(limits = c(0, 1)) +
    labs(x = "Time (months)", y = ylab) +
    theme_classic() +
    theme(axis.line = element_line(colour = "black"),
          axis.text = element_text(size = 12), axis.title = element_text(size = 13),
          panel.border = element_rect(color = "black", linewidth = 1, fill = NA),
          strip.background = element_rect(fill = "white", color = "black"),
          strip.text = element_text(size = 12, face = "bold"),
          legend.position = "top",
          legend.title = element_text(size = 12, face = "bold"), legend.text = element_text(size = 11),
          plot.tag = element_text(size = 16))
}

# subgroup HR (Cox stratified by cohort), log-rank p and interaction p
lrt_p <- function(f0, f1) {
  k <- sum(!is.na(coef(f1))) - sum(!is.na(coef(f0)))
  if (k < 1) NA_real_ else pchisq(2 * (f1$loglik[2] - f0$loglik[2]), k, lower.tail = FALSE)
}
sub_stats <- function(df, v, drop) {
  d <- sub_data(df, v, drop)
  p_int <- tryCatch(lrt_p(
    coxph(as.formula(sprintf("Surv(time, event) ~ risk_group + %s + strata(cohort)", v)), data = d),
    coxph(as.formula(sprintf("Surv(time, event) ~ risk_group * %s + strata(cohort)", v)), data = d)),
    error = function(e) NA_real_)
  do.call(rbind, lapply(levels(d[[v]]), function(l) {
    s <- d[d[[v]] == l, ]; multi <- length(unique(s$cohort)) > 1
    out <- data.frame(variable = v, level = l, n = nrow(s), events = sum(s$event),
                      n_high = sum(s$risk_group == "High"), events_high = sum(s$event[s$risk_group == "High"]),
                      HR = NA_real_, lo = NA_real_, hi = NA_real_, p_logrank = NA_real_,
                      p_logrank_strat = NA_real_, p_interaction = p_int)
    if (length(unique(s$risk_group)) < 2 || sum(s$event) < 2) return(out)
    fr <- if (multi) Surv(time, event) ~ risk_group + strata(cohort) else Surv(time, event) ~ risk_group
    cf <- tryCatch(summary(coxph(fr, data = s))$conf.int, error = function(e) NULL)
    if (!is.null(cf)) { out$HR <- cf[1, 1]; out$lo <- cf[1, 3]; out$hi <- cf[1, 4] }
    out$p_logrank <- pchisq(survdiff(Surv(time, event) ~ risk_group, data = s)$chisq, 1, lower.tail = FALSE)
    if (multi) out$p_logrank_strat <- tryCatch(pchisq(survdiff(Surv(time, event) ~ risk_group + strata(cohort),
                                                               data = s)$chisq, 1, lower.tail = FALSE), error = function(e) NA_real_)
    out
  }))
}

# multivariable Cox forest (forestplot layout of the submitted figure)
make_forest <- function(fd, section_label, out_png) {
  fit <- coxph(Surv(TIME, STATUS) ~ Score_group + AGE_group + LN_STATUS + SIZE_T, data = fd)
  s <- summary(fit); mf <- model.frame(fit); cn_all <- rownames(s$coefficients)
  hr <- setNames(s$coefficients[, "exp(coef)"], cn_all); pv <- setNames(s$coefficients[, "Pr(>|z|)"], cn_all)
  lo <- setNames(s$conf.int[, "lower .95"], cn_all);     up <- setNames(s$conf.int[, "upper .95"], cn_all)
  var_rows <- function(var) {
    lv <- levels(mf[[var]]); cn <- paste0(var, lv); ref <- seq_along(lv) == 1
    data.frame(variable = paste0(lv, " (n=", as.integer(table(mf[[var]])[lv]), ")"),
               HR = ifelse(ref, 1, unname(hr[cn])), lower = ifelse(ref, 1, unname(lo[cn])),
               upper = ifelse(ref, 1, unname(up[cn])), pval = ifelse(ref, NA, unname(pv[cn])))
  }
  sections <- list(list(section_label, var_rows("Score_group")), list("Age group", var_rows("AGE_group")),
                   list("Tumor Size", var_rows("SIZE_T")), list("LN Status", var_rows("LN_STATUS")))
  fmt_ci <- function(r) if (is.na(r$upper)) sprintf("%.2f (%.2f-NA)", r$HR, r$lower) else
    if (r$upper > 100) sprintf("%.2f (%.2f->100)", r$HR, r$lower) else sprintf("%.2f (%.2f-%.2f)", r$HR, r$lower, r$upper)
  fmt_pv <- function(p) if (is.na(p)) "" else if (p < 0.001) "<0.001" else sprintf("%.3f", p)
  
  txt <- list(c("Variable", "HR (95% CI)", "p-value")); m <- NA; l <- NA; u <- NA; head_rows <- 1
  for (sct in sections) {
    txt[[length(txt) + 1]] <- c(sct[[1]], "", ""); m <- c(m, NA); l <- c(l, NA); u <- c(u, NA)
    head_rows <- c(head_rows, length(txt))
    for (j in seq_len(nrow(sct[[2]]))) {
      r <- sct[[2]][j, ]
      txt[[length(txt) + 1]] <- c(paste0("  ", r$variable), fmt_ci(r), fmt_pv(r$pval))
      m <- c(m, r$HR); l <- c(l, r$lower); u <- c(u, ifelse(is.na(r$upper) | r$upper > 1000, 1000, r$upper))
    }
  }
  tt <- do.call(rbind, txt)
  clip <- function(x) pmin(pmax(x, 0.2), 8)
  is_sum <- seq_len(nrow(tt)) %in% head_rows
  hl <- setNames(rep(list(gpar(lwd = 1.5, col = "black")), length(head_rows) - 1), as.character(head_rows[-1] + 1))
  
  graph_mm <- 85
  png(out_png, width = 4600 + round((graph_mm - 50) / 25.4 * 600) + 110 * max(0, nchar(section_label) - 12),
      height = max(2400, 250 * nrow(tt)), res = 600)
  print(forestplot(labeltext = tt, mean = clip(m), lower = clip(l), upper = clip(u),
                   is.summary = is_sum, zero = 1, boxsize = 0.2, title = "Discovery",
                   col = fpColors(box = "black", line = "maroon", summary = "black"),
                   xlab = "Hazard Ratio", xlog = TRUE,
                   xticks = structure(c(0.25, 0.5, 1, 2, 4, 8), labels = c("0.25", "0.5", "1", "2", "4", "8")),
                   lwd.zero = 1, graph.pos = 3, colgap = unit(4, "mm"), graphwidth = unit(graph_mm, "mm"),
                   txt_gp = fpTxtGp(label = gpar(cex = 1.1), summary = gpar(fontface = "bold", cex = 1.1),
                                    ticks = gpar(cex = 0.95), xlab = gpar(cex = 1.1),
                                    title = gpar(cex = 1.2, fontface = "bold")),
                   hrzl_lines = hl))
  dev.off()
  sg <- sections[[1]][[2]]
  data.frame(n = nrow(mf), events = sum(mf[[1]][, "status"]),
             n_low = sum(mf$Score_group == "Low-risk"), n_high = sum(mf$Score_group == "High-risk"),
             HR = sg$HR[2], lower = sg$lower[2], upper = sg$upper[2], p = sg$pval[2])
}

png_panel <- function(f) wrap_elements(full = rasterGrob(readPNG(f), interpolate = TRUE))

# -------------------- Metadata --------------------
meta <- as.data.frame(read_csv(META_CSV, show_col_types = FALSE))
meta$PATIENT_ID <- trimws(as.character(meta$PATIENT_ID))
meta$Dataset[meta$Dataset %in% c("SCAN-B", "SCAN_B")] <- "SCANB"
meta <- meta[!duplicated(meta$PATIENT_ID), ]

# -------------------- Main --------------------
s10 <- list(); forest_tab <- list(); stats_tab <- list()

for (EP in c("EFS", "OS")) {
  message("\n==================== ", EP, " ====================")
  ROOT <- file.path(RESULTS, EP)
  DISC <- if (EP == "OS") c("TCGA", "FUSCC", "SCANB", "METABRIC", "GSE58812") else
    c("TCGA", "FUSCC", "SCANB", "METABRIC", "GSE21653", "GSE58812")
  YLAB <- if (EP == "EFS") "Event-Free Survival" else "Overall Survival"
  
  sc <- do.call(rbind, lapply(DISC, function(co) {
    x <- read.csv(file.path(ROOT, "predictions", "final", co, paste0(MODEL_ID, ".csv")), check.names = FALSE)
    data.frame(PATIENT_ID = trimws(as.character(x$patient_id)), cohort = co,
               time = x$time_years * 12, event = x$event, risk_score = x$risk_score)
  }))
  sc <- sc[is.finite(sc$time) & !is.na(sc$event) & is.finite(sc$risk_score), ]
  cuts <- read_csv(file.path(ROOT, "metrics", "q3_cutoffs_from_training_scores.csv"), show_col_types = FALSE)
  Q3   <- cuts$Q3[cuts$design == "final" & cuts$config == MODEL_ID]
  stopifnot(length(Q3) == 1)
  sc$risk_group <- factor(ifelse(sc$risk_score > Q3, "High", "Low"), levels = c("Low", "High"))
  message(sprintf("Q3 cutoff = %.6f | High = %d, Low = %d", Q3, sum(sc$risk_group == "High"), sum(sc$risk_group == "Low")))
  
  # ---- multivariable forest (outcome from metadata, months) ----
  mo <- meta
  if (EP == "OS") {
    tcol <- intersect(c("OS_TIME", "OS_MONTHS", "OS_time", "OS.time", "OS_Time"), names(mo))[1]
    ecol <- intersect(c("OS_STATUS", "OS_EVENT", "OS_status", "OS.event", "OS_Status"), names(mo))[1]
    ev <- mo[[ecol]]
    if (!is.numeric(ev)) ev <- suppressWarnings(as.numeric(sub(":.*", "", as.character(ev))))
    mo$TIME <- as.numeric(mo[[tcol]]); mo$STATUS <- ev
  } else {
    mo$STATUS <- ifelse(is.na(mo$RFS_STATUS), mo$MFS_STATUS, mo$RFS_STATUS)
    mo$TIME   <- ifelse(is.na(mo$RFS_TIME),   mo$MFS_TIME,   mo$RFS_TIME)
  }
  mo <- mo[!is.na(mo$STATUS) & !is.na(mo$TIME), c("PATIENT_ID", "Dataset", "AGE", "STATUS", "TIME", "LN_STATUS", "SIZE_T")]
  fd <- merge(mo, data.frame(PATIENT_ID = sc$PATIENT_ID,
                             Score_group = ifelse(sc$risk_score > Q3, "High-risk", "Low-risk")), by = "PATIENT_ID")
  fd$Score_group <- factor(fd$Score_group, levels = c("Low-risk", "High-risk"))
  fd$AGE_group   <- factor(ifelse(fd$AGE > AGE_MEDIAN[fd$Dataset], ">Median", "<Median"), levels = c("<Median", ">Median"))
  ol <- function(x, ref) { lv <- unique(x); factor(x, levels = c(ref, sort(setdiff(lv, c(ref, "NA"))), if ("NA" %in% lv) "NA")) }
  fd$SIZE_T    <- ol(ifelse(is.na(fd$SIZE_T), "NA", as.character(fd$SIZE_T)), "T1")
  fd$LN_STATUS <- ol(ifelse(is.na(fd$LN_STATUS), "NA", as.character(fd$LN_STATUS)), "0")
  f_png <- file.path(PANELS, sprintf("Figure_S10_forest_%s.png", EP))
  forest_tab[[EP]] <- cbind(endpoint = EP, Q3_cutoff = Q3, make_forest(fd, paste0("MetaSig-", EP), f_png))
  print(forest_tab[[EP]])
  
  # ---- KM data: prediction times, subgroup variables from metadata ----
  keep <- intersect(c("PATIENT_ID", "AGE", "LN_STATUS", "SIZE_T", "BURSTEIN", "TNBC_TYPE_4", "TNBC_TYPE_6"), names(meta))
  df <- inner_join(sc, meta[, keep], by = "PATIENT_ID")
  df$AGE_group <- factor(ifelse(is.na(df$AGE), NA, ifelse(df$AGE > AGE_MEDIAN[df$cohort], ">Median", "<Median")),
                         levels = c("<Median", ">Median"))
  message("patients without metadata: ", nrow(sc) - nrow(df))
  
  # Figure S10: forest | LN, then size | age
  km <- lapply(CLIN_VARS, function(v) km_facet(df, v$var, v$drop, YLAB))
  s10[[EP]] <- list(png_panel(f_png),
                    km[[1]],
                    km[[2]] + theme(legend.position = "none"),
                    km[[3]] + theme(legend.position = "none"))
  
  # Figure S13 / S14: Burstein, TNBCtype-4, TNBCtype-6
  rows <- lapply(SUB_VARS, function(v) km_facet(df, v$var, v$drop, YLAB))
  nr   <- vapply(SUB_VARS, function(v) ceiling(nlevels(sub_data(df, v$var, v$drop)[[v$var]]) / 4), numeric(1))
  hts  <- 0.75 + 2.375 * nr
  fig  <- wrap_plots(rows, ncol = 1, heights = hts) +
    plot_layout(guides = "collect") + plot_annotation(tag_levels = "A") &
    theme(legend.position = "top", plot.tag = element_text(size = 16))
  ggsave(file.path(OUT, paste0(FIG_SUB[[EP]], "_subtype_KM.png")), fig,
         width = 9, height = sum(hts) + 0.4, dpi = 600, bg = "white")
  
  stats_tab[[EP]] <- cbind(endpoint = EP, Q3_cutoff = Q3,
                           do.call(rbind, lapply(c(CLIN_VARS, SUB_VARS), function(v) sub_stats(df, v$var, v$drop))))
}

# -------------------- Figure S10 --------------------
fig10 <- wrap_plots(c(s10$EFS, s10$OS), ncol = 2, heights = rep(3.25, 4)) +
  plot_annotation(tag_levels = "A") & theme(plot.tag = element_text(size = 16))
ggsave(file.path(OUT, "Figure_S10_clinical_subgroups.png"), fig10, width = 10, height = 13.5, dpi = 600, bg = "white")

write.csv(do.call(rbind, forest_tab), file.path(OUT, "Figure_S10_forest_HR.csv"), row.names = FALSE)
st <- do.call(rbind, stats_tab)
write.csv(st, file.path(OUT, "Figure_S10_S13_S14_subgroup_stats.csv"), row.names = FALSE)
print(st, digits = 3, row.names = FALSE)
message("Output: ", normalizePath(OUT))