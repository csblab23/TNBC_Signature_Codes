# =============================================================================
#        Multivariable Cox Forest Plot of MetaSig in the JBordet Cohort
# =============================================================================
# Description:
# This script tests whether the MetaSig risk group stays prognostic in the
# external JBordet cohort after adjusting for age, tumour size and lymph-node
# status. Risk groups use the frozen Q3 cutoff of the discovery risk scores,
# applied unchanged to JBordet (MetaSig = "DCGS__DeepSurv__w-none" in the
# model output files).
#
# Inputs:
#   - MetaSig JBordet predictions and Q3 cutoffs (Model_Results/<EP>/)
#   - JBordet clinical data (jules_bordet_clinical_data.csv)
#
# Outputs:
#   - Forest plot (Plots/)
#   - Adjusted hazard ratio table
#
# Manuscript:
#   - Figure 5E (EFS)
#   - Supplementary Figure S8E (OS)
#
# =============================================================================

suppressPackageStartupMessages({
  library(survival)
  library(forestplot)
  library(grid)
})

# -------------------- Settings --------------------
RESULTS  <- "Model_Results"
JB_CSV   <- file.path("..", "Metadata", "jules_bordet_clinical_data.csv")
OUT      <- "Plots"
MODEL_ID <- "DCGS__DeepSurv__w-none"        # MetaSig
PANEL    <- c(EFS = "Figure_5E", OS = "Figure_S8E")
MIN_EVENTS_PER_GROUP <- 2
FP_BASE_W   <- 3600                         # image width in px at 600 dpi
FP_GRAPH_MM <- 50                           # width of the HR panel

dir.create(OUT, showWarnings = FALSE)
stopifnot(file.exists(JB_CSV))

# -------------------- JBordet clinical covariates --------------------
jb <- read.csv(JB_CSV, check.names = FALSE)
AGE_MED <- median(jb$Age_at_diagnosis, na.rm = TRUE)
cov <- data.frame(
  ID        = trimws(as.character(jb$ST_TNBC_ID)),
  rowid     = trimws(as.character(jb[[1]])),
  AGE_group = ifelse(jb$Age_at_diagnosis > AGE_MED, ">Median", "<Median"),
  LN_STATUS = ifelse(is.na(jb$LN.status), NA, ifelse(jb$LN.status >= 1, "Positive", "Negative")),
  SIZE_T    = ifelse(is.na(jb$T_TNM), NA, ifelse(jb$T_TNM >= 2, "T2+", "T1")))
message("JBordet age median = ", AGE_MED)

SECTION <- c(AGE_group = "Age group", SIZE_T = "Tumor Size", LN_STATUS = "LN Status")
REF     <- c(SIZE_T = "T1", LN_STATUS = "Negative")

# match prediction IDs to the clinical file (by ID, row number or the digits of the ID)
digits <- function(x) sub("^0+", "", gsub("[^0-9]", "", x))
match_ids <- function(ids) {
  hits <- c(ID = sum(ids %in% cov$ID), rowid = sum(ids %in% cov$rowid), digits = sum(digits(ids) %in% digits(cov$ID)))
  if (max(hits) < 0.9 * length(ids)) stop("fewer than 90% of JBordet patients match the clinical file")
  mode <- names(which.max(hits))
  list(pred = if (mode == "digits") digits(ids) else ids,
       clin = switch(mode, ID = cov$ID, rowid = cov$rowid, digits = digits(cov$ID)))
}

# Cox model with the covariates that are usable in the cohort
fit_cohort <- function(df) {
  df$Score_group <- factor(df$Score_group, levels = c("Low-risk", "High-risk"))
  df$AGE_group   <- factor(df$AGE_group, levels = c("<Median", ">Median"))
  vars <- "Score_group"
  for (v in c("AGE_group", "SIZE_T", "LN_STATUS")) {
    x <- df[[v]]
    if (sum(!is.na(x)) >= 10 && length(unique(na.omit(x))) >= 2) vars <- c(vars, v)
  }
  df <- df[complete.cases(df[, c("TIME", "STATUS", vars)]), ]
  for (v in intersect(vars, names(REF))) df[[v]] <- relevel(factor(df[[v]]), ref = REF[[v]])
  df <- droplevels(df)
  vars <- vars[vapply(vars, function(v) nlevels(df[[v]]) >= 2, logical(1))]
  ev <- tapply(df$STATUS, df$Score_group, sum)
  if (any(ev < MIN_EVENTS_PER_GROUP)) stop(sprintf("too few events (Low %d, High %d)", ev[1], ev[2]))
  list(fit = coxph(as.formula(paste("Surv(TIME, STATUS) ~", paste(vars, collapse = " + "))), data = df),
       vars = vars, n = nrow(df), events = sum(df$STATUS))
}

format_pval <- function(p) if (is.na(p)) "" else if (p < 0.001) "<0.001" else sprintf("%.3f", p)
format_ci <- function(hr, lo, up) {
  if (is.na(up)) sprintf("%.2f (%.2f-NA)", hr, lo)
  else if (up > 100) sprintf("%.2f (%.2f->100)", hr, lo)
  else sprintf("%.2f (%.2f-%.2f)", hr, lo, up)
}

draw_forest <- function(res, section_label, out_png) {
  s  <- summary(res$fit); mf <- model.frame(res$fit)
  hr <- s$coefficients[, "exp(coef)"]; pv <- s$coefficients[, "Pr(>|z|)"]
  lo <- s$conf.int[, "lower .95"];     up <- s$conf.int[, "upper .95"]
  
  tt <- list(c("Variable", "HR (95% CI)", "p-value")); mn <- NA; lw <- NA; upv <- NA; heading_rows <- 1
  for (v in res$vars) {
    lv <- levels(mf[[v]]); cnt <- table(mf[[v]])[lv]
    tt[[length(tt) + 1]] <- c(if (v == "Score_group") section_label else SECTION[[v]], "", "")
    mn <- c(mn, NA); lw <- c(lw, NA); upv <- c(upv, NA); heading_rows <- c(heading_rows, length(tt))
    for (j in seq_along(lv)) {
      cn <- paste0(v, lv[j])
      if (j == 1) { h <- 1; l <- 1; u <- 1; p <- NA } else { h <- hr[cn]; l <- lo[cn]; u <- up[cn]; p <- pv[cn] }
      tt[[length(tt) + 1]] <- c(paste0("  ", lv[j], " (n=", cnt[j], ")"), format_ci(h, l, u), format_pval(p))
      mn <- c(mn, h); lw <- c(lw, l); upv <- c(upv, ifelse(is.na(u) | u > 1000, 1000, u))
    }
  }
  tabletext <- do.call(rbind, tt)
  mn <- pmin(pmax(mn, 0.2), 8); lw <- pmin(pmax(lw, 0.2), 8); upv <- pmin(pmax(upv, 0.2), 8)
  is_summary <- rep(FALSE, nrow(tabletext)); is_summary[heading_rows] <- TRUE
  hrzl <- list(); for (r in heading_rows[-1]) hrzl[[as.character(r + 1)]] <- gpar(lwd = 1.5, col = "black")
  
  png(out_png, width = FP_BASE_W + 110 * max(0, nchar(section_label) - 12),
      height = max(2400, 280 * nrow(tabletext)), res = 600)
  print(forestplot(
    labeltext = tabletext, mean = mn, lower = lw, upper = upv,
    is.summary = is_summary, zero = 1, boxsize = 0.2,
    col = fpColors(box = "black", line = "maroon", summary = "black"),
    xlab = "Hazard Ratio", xlog = TRUE,
    xticks = structure(c(0.25, 0.5, 1, 2, 4, 8), labels = c("0.25", "0.5", "1", "2", "4", "8")),
    lwd.zero = 1, graph.pos = 3, colgap = unit(4, "mm"), graphwidth = unit(FP_GRAPH_MM, "mm"),
    txt_gp = fpTxtGp(label = gpar(cex = 1.1), summary = gpar(fontface = "bold", cex = 1.1),
                     ticks = gpar(cex = 0.95), xlab = gpar(cex = 1.1)),
    hrzl_lines = hrzl))
  dev.off()
}

# =============================================================================
rows <- list()
for (EP in names(PANEL)) {
  root <- file.path(RESULTS, EP)
  pf   <- file.path(root, "predictions", "final", "JBordet", paste0(MODEL_ID, ".csv"))
  if (!file.exists(pf)) stop("missing input: ", pf)
  sc <- read.csv(pf, check.names = FALSE)
  sc$PATIENT_ID <- trimws(as.character(sc$patient_id))
  
  cuts <- read.csv(file.path(root, "metrics", "q3_cutoffs_from_training_scores.csv"))
  q3   <- cuts$Q3[cuts$design == "final" & cuts$config == MODEL_ID]
  stopifnot(length(q3) == 1)
  sc$Score_group <- ifelse(sc$risk_score > q3, "High-risk", "Low-risk")
  
  ids <- match_ids(sc$PATIENT_ID)
  sc$KEY <- ids$pred; cov$KEY <- ids$clin
  df <- merge(sc, cov, by = "KEY")
  df$TIME <- df$time_years; df$STATUS <- df$event        # endpoint as used by the model
  
  res <- fit_cohort(df)
  draw_forest(res, paste0("MetaSig-", EP), file.path(OUT, paste0(PANEL[[EP]], "_", EP, "_JBordet_forest.png")))
  
  s <- summary(res$fit)
  rows[[EP]] <- data.frame(endpoint = EP, q3_cutoff = q3, n = res$n, events = res$events,
                           covariates = paste(setdiff(res$vars, "Score_group"), collapse = "+"),
                           HR = s$coefficients["Score_groupHigh-risk", "exp(coef)"],
                           lower = s$conf.int["Score_groupHigh-risk", "lower .95"],
                           upper = s$conf.int["Score_groupHigh-risk", "upper .95"],
                           p = s$coefficients["Score_groupHigh-risk", "Pr(>|z|)"])
  message(sprintf("%s: n = %d, events = %d, HR = %.2f (%.2f-%.2f)", EP, res$n, res$events,
                  rows[[EP]]$HR, rows[[EP]]$lower, rows[[EP]]$upper))
}
write.csv(do.call(rbind, rows), file.path(OUT, "Figure_5E_S8E_JBordet_multivariable_HR.csv"), row.names = FALSE)