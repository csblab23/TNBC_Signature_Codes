# =============================================================================
#     Calibration and Proportional-Hazards Assessment of MetaSig (EFS, OS)
# =============================================================================
# Description:
# This script checks two assumptions behind the MetaSig risk groups
# (MetaSig = "DCGS__DeepSurv__w-none" in the model output files; high vs low
# risk at the frozen discovery Q3 cutoff).
#   Calibration: predicted vs observed (Kaplan-Meier) survival at 3 and 5 years
#   by risk tertile (halves for cohorts under 60 patients). Predicted survival
#   uses the Breslow baseline hazard of the pooled discovery cohorts with the
#   MetaSig log-risk as a fixed offset. Calibration slopes are also saved.
#   Proportional hazards: scaled Schoenfeld residuals (cox.zph) for the
#   univariable model (all scored patients) and the multivariable model
#   (discovery: age, nodal status, tumour size, missing = "NA" level;
#   JBordet: complete cases). Follow-up of violations is saved as tables:
#   discovery model with age and nodal status as strata, and the JBordet EFS
#   hazard ratio split at 3 years.
#
# Inputs:
#   - MetaSig predictions and Q3 cutoffs (Model_Results/<EP>/)
#   - Discovery metadata (combined_metadata_all6_tpm.csv): AGE, LN_STATUS, SIZE_T
#   - JBordet clinical data (jules_bordet_clinical_data.csv)
#
# Outputs:
#   - Calibration figure and proportional-hazards figure (Plots/)
#   - Calibration slopes and points, Schoenfeld tests, stratified and
#     time-split hazard ratios
#
# Manuscript:
#   - Supplementary Figure S9  (calibration; EFS A-C, OS D-E)
#   - Supplementary Figure S12 (Schoenfeld residuals; EFS A-B, OS D-E)
#
# =============================================================================

suppressPackageStartupMessages({
  library(survival); library(ggplot2); library(patchwork); library(readr)
})

# -------------------- Settings --------------------
RESULTS  <- "Figure_5_and_S8/Model_Results"
META_CSV <- file.path("Metadata", "combined_metadata_all6_tpm.csv")
JB_CSV   <- file.path("Metadata", "jules_bordet_clinical_data.csv")
OUT      <- "Plots"
MODEL_ID <- "DCGS__DeepSurv__w-none"        # MetaSig
FIG_CAL  <- "Figure_S9"
FIG_PH   <- "Figure_S12"
TAG_CAL  <- list(EFS = c("A", "B", "C"), OS = c("D", "E"))
TAG_PH   <- list(EFS = c("A", "B"),      OS = c("D", "E"))
CAL_TIMES    <- c(3, 5)                     # years
CAL_AXIS_MIN <- 0.4
COL <- "#B03060"
COHORT_LAB <- c("Discovery pooled" = "Discovery", JBordet = "JBordet", GSE19615 = "GSE19615")
AGE_cutoffs <- c(TCGA = 55, FUSCC = 54, SCANB = 65, METABRIC = 55.64,
                 GSE21653 = 56, GSE58812 = 57.34155)
dir.create(OUT, showWarnings = FALSE)

# -------------------- Helpers --------------------
read_pred <- function(root, cohorts) {
  fs <- file.path(root, "predictions", "final", cohorts, paste0(MODEL_ID, ".csv"))
  fs <- fs[file.exists(fs)]
  do.call(rbind, lapply(fs, function(f) {
    x <- read.csv(f, check.names = FALSE)
    data.frame(PATIENT_ID = trimws(as.character(x$patient_id)), cohort = basename(dirname(f)),
               time = x$time_years, event = x$event, risk_score = x$risk_score)
  }))
}

ph_table <- function(fit, model_name) {
  t <- as.data.frame(cox.zph(fit)$table)
  data.frame(model = model_name, term = rownames(t), chisq = t$chisq, df = t$df, p = t$p,
             n = fit$n, events = fit$nevent, row.names = NULL)
}

theme_pub <- function() theme_classic(base_size = 15) +
  theme(strip.background = element_blank(), strip.text = element_text(face = "bold", size = 15),
        axis.text = element_text(size = 13, colour = "grey15"),
        plot.title = element_text(face = "bold", size = 17, hjust = 0),
        plot.tag = element_text(size = 22),
        panel.spacing = unit(1.6, "lines"), plot.margin = margin(8, 16, 6, 6))

block_title <- function(txt) ggplot() + theme_void() +
  annotate("text", x = 0.5, y = 0.5, label = txt, fontface = "bold", size = 7.5)

# Schoenfeld residuals + smooth with 95% band, as survival::plot.cox.zph
# (natural spline, df = 4, on the KM-transformed time axis used by the test)
zph_curve <- function(fit, time_div = 1, df = 4, ng = 200) {
  z  <- cox.zph(fit)
  jy <- which(colnames(z$y) == "Score_group")
  x  <- as.numeric(z$x); y <- as.numeric(z$y[, jy]); tt <- as.numeric(z$time) / time_div
  basis <- splines::ns(x, df = df, intercept = TRUE)
  qmat  <- qr(basis)
  grid  <- seq(min(x), max(x), length.out = ng)
  pred  <- predict(basis, grid)
  yhat  <- drop(pred %*% qr.coef(qmat, y))
  bk    <- backsolve(qmat$qr[1:df, 1:df], diag(df))
  se    <- 2 * sqrt(z$var[jy, jy] * rowSums((pred %*% (bk %*% t(bk))) * pred))
  br    <- pretty(range(x), 6); br <- br[br >= min(x) & br <= max(x)]
  lab   <- signif(approx(x, tt, xout = br, ties = mean, rule = 2)$y, 2)
  keep  <- !duplicated(lab)
  list(pts = data.frame(x = x, y = y),
       line = data.frame(x = grid, fit = yhat, lo = yhat - se, hi = yhat + se),
       beta = unname(coef(fit)["Score_groupHigh-risk"]), breaks = br[keep], labels = lab[keep])
}

# one cohort = one row: univariable | multivariable
ph_row <- function(m, cohort, tag) {
  parts <- list(Univariable = m$uni, Multivariable = m$multi)
  parts <- parts[!vapply(parts, is.null, logical(1))]
  stack <- function(what) do.call(rbind, Map(function(cv, nm)
    cbind(cv[[what]], model = factor(nm, levels = names(parts))), parts, names(parts)))
  pts <- stack("pts"); ln <- stack("line")
  bt  <- data.frame(model = factor(names(parts), levels = names(parts)),
                    beta = vapply(parts, function(cv) cv$beta, numeric(1)))
  ref <- parts[[1]]
  ggplot() +
    geom_hline(data = bt, aes(yintercept = beta), linetype = 2, colour = "grey45") +
    geom_point(data = pts, aes(x, y), shape = 1, size = 1.5, colour = "grey15") +
    geom_line(data = ln, aes(x, lo), colour = COL, linetype = 2, linewidth = 0.6) +
    geom_line(data = ln, aes(x, hi), colour = COL, linetype = 2, linewidth = 0.6) +
    geom_line(data = ln, aes(x, fit), colour = COL, linewidth = 1) +
    facet_wrap(~ model, nrow = 1, scales = "free_y") +
    scale_x_continuous(breaks = ref$breaks, labels = ref$labels) +
    labs(x = "Time (years)", y = "Beta(t), MetaSig high vs low",
         title = COHORT_LAB[[cohort]], tag = tag) +
    theme_pub()
}

cal_gg <- function(pp, cohort, ep, tag) {
  pp$time_lab <- factor(paste0(pp$time, "-year"), levels = paste0(CAL_TIMES, "-year"))
  brk <- seq(CAL_AXIS_MIN, 1, 0.2)
  ggplot(pp, aes(predicted, observed)) +
    geom_abline(slope = 1, intercept = 0, linetype = 2, colour = "grey50") +
    geom_errorbar(aes(ymin = obs_lower, ymax = obs_upper), width = 0.015, colour = COL) +
    geom_line(colour = COL) + geom_point(size = 2.6, colour = COL) +
    geom_text(aes(label = paste0("n=", n)), hjust = 1, nudge_x = -0.03, size = 4.3) +
    facet_wrap(~ time_lab, nrow = 1) +
    scale_x_continuous(breaks = brk, labels = function(b) format(b, drop0trailing = TRUE),
                       expand = expansion(mult = 0.02)) +
    scale_y_continuous(breaks = brk, labels = function(b) format(b, drop0trailing = TRUE),
                       expand = expansion(mult = 0.02)) +
    coord_equal(xlim = c(CAL_AXIS_MIN, 1), ylim = c(CAL_AXIS_MIN, 1), clip = "off") +
    labs(x = paste0("Predicted ", ep, " probability"), y = paste0("Observed ", ep, " (Kaplan-Meier)"),
         title = COHORT_LAB[[cohort]], tag = tag) +
    theme_pub()
}

# Breslow baseline cumulative hazard with eta as fixed offset
breslow_H0 <- function(time, event, eta) {
  ut <- sort(unique(time[event == 1]))
  r  <- exp(eta)
  dH <- vapply(ut, function(t) sum(event[time == t]) / sum(r[time >= t]), 0)
  stepfun(ut, c(0, cumsum(dH)))
}

km_at <- function(time, event, t) {
  if (max(time) < t) return(c(NA, NA, NA))
  s <- summary(survfit(Surv(time, event) ~ 1), times = t, extend = TRUE)
  c(s$surv, s$lower, s$upper)
}

# -------------------- Main --------------------
cal_blocks <- list(); ph_cols <- list(); n_ph <- 0

for (EP in c("EFS", "OS")) {
  message("\n==================== ", EP, " ====================")
  ROOT <- file.path(RESULTS, EP)
  DISC <- if (EP == "OS") c("TCGA", "FUSCC", "SCANB", "METABRIC", "GSE58812") else
    c("TCGA", "FUSCC", "SCANB", "METABRIC", "GSE21653", "GSE58812")
  VAL  <- if (EP == "OS") "JBordet" else c("JBordet", "GSE19615")
  
  disc_sc <- read_pred(ROOT, DISC)
  val_sc  <- read_pred(ROOT, VAL)
  cuts <- read_csv(file.path(ROOT, "metrics", "q3_cutoffs_from_training_scores.csv"), show_col_types = FALSE)
  Q3   <- cuts$Q3[cuts$design == "final" & cuts$config == MODEL_ID]
  stopifnot(length(Q3) == 1)
  message(sprintf("Q3 cutoff = %.5f | discovery n = %d | validation n = %d", Q3, nrow(disc_sc), nrow(val_sc)))
  grp <- function(s) factor(ifelse(s > Q3, "High-risk", "Low-risk"), levels = c("Low-risk", "High-risk"))
  ph_store <- list()
  
  # ---- PH 1: pooled discovery multivariable model ----
  meta <- as.data.frame(read_csv(META_CSV, show_col_types = FALSE))
  meta$PATIENT_ID <- trimws(as.character(meta$PATIENT_ID))
  if (EP == "OS") {
    tcol <- intersect(c("OS_TIME", "OS_MONTHS", "OS_time", "OS.time", "OS_Time"), names(meta))[1]
    ecol <- intersect(c("OS_STATUS", "OS_EVENT", "OS_status", "OS.event", "OS_Status"), names(meta))[1]
    ev <- meta[[ecol]]
    if (!is.numeric(ev)) ev <- suppressWarnings(as.numeric(sub(":.*", "", as.character(ev))))
    meta$TIME <- as.numeric(meta[[tcol]]); meta$STATUS <- ev
  } else {
    meta$STATUS <- ifelse(is.na(meta$RFS_STATUS), meta$MFS_STATUS, meta$RFS_STATUS)
    meta$TIME   <- ifelse(is.na(meta$RFS_TIME),   meta$MFS_TIME,   meta$RFS_TIME)
  }
  meta <- meta[!is.na(meta$STATUS) & !is.na(meta$TIME),
               c("PATIENT_ID", "Dataset", "AGE", "STATUS", "TIME", "LN_STATUS", "SIZE_T")]
  meta$Dataset[meta$Dataset %in% c("SCAN-B", "SCAN_B")] <- "SCANB"
  
  d <- merge(meta, disc_sc[, c("PATIENT_ID", "risk_score")], by = "PATIENT_ID")
  d$Score_group <- grp(d$risk_score)
  d$AGE_group   <- factor(ifelse(d$AGE > AGE_cutoffs[d$Dataset], ">Median", "<Median"), levels = c("<Median", ">Median"))
  ol <- function(x, ref) { lv <- unique(x); factor(x, levels = c(ref, sort(setdiff(lv, c(ref, "NA"))), if ("NA" %in% lv) "NA")) }
  d$SIZE_T    <- ol(ifelse(is.na(d$SIZE_T), "NA", as.character(d$SIZE_T)), "T1")
  d$LN_STATUS <- ol(ifelse(is.na(d$LN_STATUS), "NA", as.character(d$LN_STATUS)), "0")
  d <- d[!is.na(d$AGE_group), ]
  
  fit_disc <- coxph(Surv(TIME, STATUS) ~ Score_group + AGE_group + LN_STATUS + SIZE_T, data = d)
  message(sprintf("Discovery multivariable: n = %d, events = %d, HR = %.2f",
                  fit_disc$n, fit_disc$nevent, exp(coef(fit_disc)["Score_groupHigh-risk"])))
  ph <- ph_table(fit_disc, "Discovery pooled (multivariable)")
  ph_store[["Discovery pooled"]]$multi <- zph_curve(fit_disc, time_div = 12)   # metadata times in months
  
  # ---- PH 2: JBordet multivariable model (complete cases) ----
  jb <- read.csv(JB_CSV, check.names = FALSE)
  AGE_MED <- median(jb$Age_at_diagnosis, na.rm = TRUE)
  cov <- data.frame(ID = trimws(as.character(jb$ST_TNBC_ID)),
                    rowid = trimws(as.character(jb[[1]])),
                    AGE_group = ifelse(jb$Age_at_diagnosis > AGE_MED, ">Median", "<Median"),
                    LN_STATUS = ifelse(is.na(jb$LN.status), NA, ifelse(jb$LN.status >= 1, "Positive", "Negative")),
                    SIZE_T    = ifelse(is.na(jb$T_TNM), NA, ifelse(jb$T_TNM >= 2, "T2+", "T1")))
  jsc <- val_sc[val_sc$cohort == "JBordet", ]
  digits <- function(x) sub("^0+", "", gsub("[^0-9]", "", x))
  m <- c(ID = sum(jsc$PATIENT_ID %in% cov$ID), rowid = sum(jsc$PATIENT_ID %in% cov$rowid),
         digits = sum(digits(jsc$PATIENT_ID) %in% digits(cov$ID)))
  mode <- names(which.max(m))
  if (max(m) < 0.9 * nrow(jsc)) stop("JBordet IDs do not match the clinical file (", paste(m, collapse = "/"), ")")
  cov$KEY <- switch(mode, ID = cov$ID, rowid = cov$rowid, digits = digits(cov$ID))
  jsc$KEY <- if (mode == "digits") digits(jsc$PATIENT_ID) else jsc$PATIENT_ID
  j <- merge(jsc, cov, by = "KEY")
  j$Score_group <- grp(j$risk_score)
  j$AGE_group   <- factor(j$AGE_group, levels = c("<Median", ">Median"))
  j$LN_STATUS   <- factor(j$LN_STATUS, levels = c("Negative", "Positive"))
  j$SIZE_T      <- factor(j$SIZE_T, levels = c("T1", "T2+"))
  j <- j[complete.cases(j[, c("time", "event", "Score_group", "AGE_group", "LN_STATUS", "SIZE_T")]), ]
  
  fit_jb <- coxph(Surv(time, event) ~ Score_group + AGE_group + LN_STATUS + SIZE_T, data = j)
  message(sprintf("JBordet multivariable: n = %d, events = %d, HR = %.2f",
                  fit_jb$n, fit_jb$nevent, exp(coef(fit_jb)["Score_groupHigh-risk"])))
  ph <- rbind(ph, ph_table(fit_jb, "JBordet (multivariable, complete cases)"))
  ph_store[["JBordet"]]$multi <- zph_curve(fit_jb)
  
  # ---- PH 3: univariable models (all scored patients; skipped if < 10 events) ----
  uni <- function(dd, label) {
    dd$Score_group <- grp(dd$risk_score)
    if (sum(dd$event) < 10 || length(unique(dd$Score_group)) < 2) {
      message(sprintf("  %s: %d events - too few for a Schoenfeld test, skipped", label, sum(dd$event)))
      return(NULL)
    }
    f <- coxph(Surv(time, event) ~ Score_group, data = dd)
    message(sprintf("  %s univariable: n = %d, events = %d, HR = %.2f", label, f$n, f$nevent, exp(coef(f))))
    ph_store[[label]]$uni <<- zph_curve(f)
    ph_table(f, paste0(label, " (univariable)"))
  }
  ph <- rbind(ph, uni(disc_sc, "Discovery pooled"))
  for (v in VAL) ph <- rbind(ph, uni(val_sc[val_sc$cohort == v, ], v))
  write.csv(ph, file.path(OUT, sprintf("%s_%s_schoenfeld_tests.csv", FIG_PH, EP)), row.names = FALSE)
  print(ph)
  
  # ---- PH 4: follow-up of violations ----
  # discovery: age and nodal status as strata
  fs <- coxph(Surv(TIME, STATUS) ~ Score_group + strata(AGE_group) + strata(LN_STATUS) + SIZE_T, data = d)
  ci <- exp(confint(fs)["Score_groupHigh-risk", ])
  strat <- data.frame(endpoint = EP, model = "Discovery multivariable, strata(age) + strata(LN)",
                      n = fs$n, events = fs$nevent, HR = exp(coef(fs)["Score_groupHigh-risk"]),
                      lower = ci[1], upper = ci[2],
                      PH_p_MetaSig = cox.zph(fs)$table["Score_group", "p"],
                      HR_main_model = exp(coef(fit_disc)["Score_groupHigh-risk"]), row.names = NULL)
  write.csv(strat, file.path(OUT, sprintf("%s_%s_stratified_discovery_HR.csv", FIG_PH, EP)), row.names = FALSE)
  print(strat, digits = 3)
  
  # JBordet EFS: MetaSig HR for 0-3 years and > 3 years
  if (EP == "EFS") {
    tsplit <- function(dd, covs, label) {
      dd$high <- as.integer(dd$Score_group == "High-risk")
      s <- survSplit(as.formula(paste("Surv(time, event) ~ high", covs)), data = dd, cut = 3, episode = "period")
      s$high_0_3 <- s$high * (s$period == 1)
      s$high_gt3 <- s$high * (s$period == 2)
      f <- coxph(as.formula(paste("Surv(tstart, time, event) ~ high_0_3 + high_gt3", covs)), data = s)
      k <- c("high_0_3", "high_gt3")
      data.frame(model = label, period = c("0-3 y", "> 3 y"),
                 events = c(sum(s$event[s$period == 1]), sum(s$event[s$period == 2])),
                 HR = exp(coef(f)[k]), lower = exp(confint(f)[k, 1]), upper = exp(confint(f)[k, 2]),
                 p = summary(f)$coefficients[k, "Pr(>|z|)"], row.names = NULL)
    }
    jsc$Score_group <- grp(jsc$risk_score)
    ts <- rbind(tsplit(jsc, "", "JBordet univariable"),
                tsplit(j, "+ AGE_group + LN_STATUS + SIZE_T", "JBordet multivariable (complete cases)"))
    write.csv(ts, file.path(OUT, sprintf("%s_EFS_JBordet_timesplit_HR.csv", FIG_PH)), row.names = FALSE)
    print(ts, digits = 3)
  }
  
  ph_rows <- Map(function(co, tg) ph_row(ph_store[[co]], co, tg),
                 names(ph_store), TAG_PH[[EP]][seq_along(ph_store)])
  n_ph <- max(n_ph, length(ph_rows))
  ph_cols[[EP]] <- wrap_plots(c(list(block_title(paste0("MetaSig-", EP))), unname(ph_rows)),
                              ncol = 1, heights = c(0.5, rep(4.8, length(ph_rows))))
  
  # ---- Calibration slope (risk_score = log-risk) ----
  slope_row <- function(dd, label, type) {
    f <- coxph(Surv(time, event) ~ risk_score, data = dd)
    ci <- confint(f)
    data.frame(endpoint = EP, cohort = label, type = type, n = f$n, events = f$nevent,
               slope = unname(coef(f)), lower = ci[1, 1], upper = ci[1, 2],
               p_vs_0 = summary(f)$coefficients[1, "Pr(>|z|)"],
               p_vs_1 = 2 * pnorm(-abs((coef(f) - 1) / sqrt(vcov(f)[1, 1]))))
  }
  sl <- slope_row(disc_sc, "Discovery pooled", "apparent (in-sample)")
  for (v in VAL) {
    vv <- val_sc[val_sc$cohort == v, ]
    if (sum(vv$event) >= 3) sl <- rbind(sl, slope_row(vv, v, "external"))
  }
  write.csv(sl, file.path(OUT, sprintf("%s_%s_calibration_slope.csv", FIG_CAL, EP)), row.names = FALSE)
  print(sl)
  
  # ---- Calibration points at 3 and 5 years ----
  H0 <- breslow_H0(disc_sc$time, disc_sc$event, disc_sc$risk_score)
  pts <- list()
  for (v in c("Discovery pooled", VAL)) {
    vv <- if (v == "Discovery pooled") disc_sc else val_sc[val_sc$cohort == v, ]
    ng <- if (nrow(vv) >= 60) 3 else 2                       # tertiles; halves for small cohorts
    vv$grp <- cut(rank(vv$risk_score, ties.method = "first"), ng, labels = FALSE)
    for (t in CAL_TIMES) {
      pred <- exp(-H0(t) * exp(vv$risk_score))
      for (g in 0:ng) {
        k <- if (g == 0) rep(TRUE, nrow(vv)) else vv$grp == g  # group 0 = whole cohort
        o <- km_at(vv$time[k], vv$event[k], t)
        pts[[length(pts) + 1]] <- data.frame(endpoint = EP, cohort = v, time = t, group = g, n = sum(k),
                                             predicted = mean(pred[k]), observed = o[1],
                                             obs_lower = o[2], obs_upper = o[3])
      }
    }
  }
  pts <- do.call(rbind, pts)
  write.csv(pts, file.path(OUT, sprintf("%s_%s_calibration_points.csv", FIG_CAL, EP)), row.names = FALSE)
  
  cal_rows <- list()
  for (v in unique(pts$cohort)) {
    pp <- pts[pts$cohort == v & pts$group > 0 & !is.na(pts$observed), ]
    if (!nrow(pp)) { message("  no calibration points for ", v, " (follow-up too short)"); next }
    cal_rows[[v]] <- cal_gg(pp, v, EP, TAG_CAL[[EP]][length(cal_rows) + 1])
  }
  # title row, then A | B (and C centred below for EFS)
  nc <- length(cal_rows)
  plots <- c(list(block_title(paste0("MetaSig-", EP))), unname(cal_rows))
  cal_blocks[[EP]] <- if (nc == 3) {
    wrap_plots(plots, design = "AAAA\nBBCC\n#DD#", heights = c(0.5, 4.2, 4.2))
  } else {
    wrap_plots(plots, design = "AA\nBC", heights = c(0.5, 4.2))
  }
}

# -------------------- Figures --------------------
h_cal <- c(EFS = 8.9, OS = 4.7)[names(cal_blocks)]
ggsave(file.path(OUT, paste0(FIG_CAL, "_calibration.png")),
       wrap_plots(cal_blocks, ncol = 1, heights = h_cal),
       width = 13, height = sum(h_cal) + 0.4, dpi = 600, bg = "white")

ggsave(file.path(OUT, paste0(FIG_PH, "_schoenfeld.png")),
       wrap_plots(ph_cols, nrow = 1),
       width = 20, height = 0.5 + 4.8 * n_ph, dpi = 600, bg = "white")
message("Output: ", normalizePath(OUT))