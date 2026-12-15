# =============================================================================
#        Decision-Curve Analysis of MetaSig with Clinical Variables
# =============================================================================
# Description:
# This script compares the net benefit of three Cox-based predictions of an
# event by 3 and 5 years: clinical variables alone (age, nodal status, tumour
# size), MetaSig alone, and clinical variables plus MetaSig, against treat-all
# and treat-none, in the external JBordet cohort and the pooled discovery
# cohorts (apparent, complete cases). MetaSig probabilities come from the
# frozen model (MetaSig = "DCGS__DeepSurv__w-none" in the model output files);
# the clinical models are fitted once on the discovery cohorts and applied
# unchanged to JBordet. Bootstrap differences in net benefit (JBordet) are
# saved for the pre-specified thresholds.
#
# Inputs:
#   - MetaSig predictions with 3- and 5-year event probabilities (Model_Results/<EP>/)
#   - Discovery metadata (combined_metadata_all6_tpm.csv): AGE, LN_STATUS, SIZE_T
#   - JBordet clinical data (jules_bordet_clinical_data.csv)
#
# Outputs:
#   - Decision-curve figure (Plots/)
#   - Net-benefit table, panel summary, discovery Cox models, bootstrap differences
#
# Manuscript:
#   - Supplementary Figure S11A (EFS)
#   - Supplementary Figure S11B (OS)
#
# =============================================================================

suppressPackageStartupMessages({
  library(survival); library(dcurves); library(ggplot2); library(dplyr); library(readr)
})

# -------------------- Settings --------------------
RESULTS  <- "Figure_5_and_S8/Model_Results"
META_CSV <- file.path("Metadata", "combined_metadata_all6_tpm.csv")
JB_CSV   <- file.path("Metadata", "jules_bordet_clinical_data.csv")
OUT      <- "Plots"
MODEL_ID <- "DCGS__DeepSurv__w-none"        # MetaSig
PANEL    <- c(EFS = "Figure_S11A", OS = "Figure_S11B")
DISC     <- list(EFS = c("TCGA", "FUSCC", "SCANB", "METABRIC", "GSE21653", "GSE58812"),
                 OS  = c("TCGA", "FUSCC", "SCANB", "METABRIC", "GSE58812"))
HORIZONS <- c(3, 5)
TH       <- seq(0, 0.60, by = 0.01)
TH_BOOT  <- c(0.10, 0.20, 0.30, 0.40)       # pre-specified thresholds reported in the text
N_BOOT   <- 1000
ADJ      <- c("age10", "LN_POS", "SIZE_T2")
set.seed(2026)

BASE <- 15; LWD <- 1.4
PANEL_COL_W <- 4.6; FIG_H <- 9.5; LEG_W <- 3.2
MODS <- c("p_clin", "p_sig", "p_both")
SET_LAB <- c(JBordet = "JBordet (external)", Discovery = "Discovery (apparent, in-sample)")

dir.create(OUT, showWarnings = FALSE)
stopifnot(file.exists(META_CSV), file.exists(JB_CSV))

# -------------------- Helpers --------------------
num <- function(x) suppressWarnings(as.numeric(as.character(x)))
ln_pos <- function(x) {
  x <- trimws(as.character(x)); n <- num(x)
  ifelse(!is.na(n), as.integer(n >= 1),
         ifelse(grepl("^(pos|yes|n[1-3])", x, ignore.case = TRUE), 1L,
                ifelse(grepl("^(neg|no|n0)", x, ignore.case = TRUE), 0L, NA_integer_)))
}
size_t2 <- function(x) {
  x <- toupper(trimws(as.character(x))); n <- num(sub("^T", "", x))
  ifelse(!is.na(n), as.integer(n >= 2),
         ifelse(grepl("^T?1", x), 0L, ifelse(grepl("^T?[2-4]", x), 1L, NA_integer_)))
}
read_pred <- function(ep, cohort) {
  f <- file.path(RESULTS, ep, "predictions", "final", cohort, paste0(MODEL_ID, ".csv"))
  if (!file.exists(f)) stop("missing input: ", f)
  x <- read.csv(f, check.names = FALSE)
  data.frame(PATIENT_ID = trimws(as.character(x$patient_id)), cohort = cohort, time = x$time_years, event = x$event,
             score = x$risk_score, prob3 = x$pred_event_prob_3y, prob5 = x$pred_event_prob_5y)
}
risk_at <- function(fit, nd, t) 1 - as.numeric(summary(survfit(fit, newdata = nd), times = t, extend = TRUE)$surv)
keep_complete <- function(df) {
  df <- df[complete.cases(df[, c("time", "event", "score", "prob3", "prob5", "age", "LN_POS", "SIZE_T2")]) & df$time > 0, ]
  df$age10 <- df$age / 10
  df
}

# Kaplan-Meier survival at t, and net benefit of "treat if p >= threshold" (Vickers 2008)
km_at <- function(time, event, t) {
  s <- 1
  for (u in sort(unique(time[event == 1 & time <= t]))) s <- s * (1 - sum(time == u & event == 1) / sum(time >= u))
  s
}
nb_grid <- function(time, event, p, t) vapply(TH, function(pt) {
  hi <- p >= pt; ph <- mean(hi)
  if (ph == 0) return(0)
  s <- km_at(time[hi], event[hi], t)
  (1 - s) * ph - s * ph * pt / (1 - pt)
}, 0)

# -------------------- Clinical covariates --------------------
meta <- read_csv(META_CSV, show_col_types = FALSE) %>% as.data.frame()
disc_clin <- data.frame(PATIENT_ID = trimws(as.character(meta$PATIENT_ID)), age = num(meta$AGE),
                        LN_POS = ln_pos(meta$LN_STATUS), SIZE_T2 = size_t2(meta$SIZE_T))
jb <- read.csv(JB_CSV, check.names = FALSE)
jb_clin <- data.frame(ID = trimws(as.character(jb$ST_TNBC_ID)), rowid = trimws(as.character(jb[[1]])),
                      age = num(jb$Age_at_diagnosis), LN_POS = ln_pos(jb$LN.status), SIZE_T2 = size_t2(jb$T_TNM))
digits <- function(x) sub("^0+", "", gsub("[^0-9]", "", x))
match_jb <- function(pred) {                 # match by ID, row number or the digits of the ID
  m <- c(ID = sum(pred$PATIENT_ID %in% jb_clin$ID), rowid = sum(pred$PATIENT_ID %in% jb_clin$rowid),
         digits = sum(digits(pred$PATIENT_ID) %in% digits(jb_clin$ID)))
  mode <- names(which.max(m))
  key <- switch(mode, ID = jb_clin$ID, rowid = jb_clin$rowid, digits = digits(jb_clin$ID))
  pk  <- if (mode == "digits") digits(pred$PATIENT_ID) else pred$PATIENT_ID
  cbind(pred, jb_clin[match(pk, key), c("age", "LN_POS", "SIZE_T2")])
}

# -------------------- Net benefit, bootstrap, figure --------------------
dca_tab <- function(df, t, setting, LAB) {
  d  <- dca(Surv(time, event) ~ p_clin + p_sig + p_both, data = df, time = t, thresholds = TH, label = as.list(LAB))
  km <- summary(survfit(Surv(time, event) ~ 1, data = df), times = t, extend = TRUE)$surv
  tb <- as_tibble(d) %>%
    mutate(strategy = case_when(tolower(label) == "treat all" ~ "Treat all",
                                tolower(label) == "treat none" ~ "Treat none", TRUE ~ as.character(label)),
           setting = setting, horizon = t)
  list(tab = tb, info = data.frame(setting = setting, horizon = t, n = nrow(df), events = sum(df$event),
                                   observed = 1 - km, predicted = mean(df$p_sig)))
}

boot_delta <- function(df, t, ep, LAB) {
  point <- sapply(MODS, function(m) nb_grid(df$time, df$event, df[[m]], t))
  arr <- array(NA_real_, c(N_BOOT, length(TH), length(MODS)))
  for (b in seq_len(N_BOOT)) {
    x <- df[sample.int(nrow(df), replace = TRUE), ]
    for (k in seq_along(MODS)) arr[b, , k] <- nb_grid(x$time, x$event, x[[MODS[k]]], t)
  }
  q <- function(m, pr) apply(m, 2, quantile, pr, na.rm = TRUE)
  dl <- function(k, name) {
    d <- arr[, , k] - arr[, , 1]
    data.frame(endpoint = ep, horizon = t, comparison = name, threshold = TH, delta_NB = point[, k] - point[, 1],
               lo = q(d, .025), hi = q(d, .975))
  }
  out <- rbind(dl(3, paste(LAB[["p_both"]], "vs Clinical")), dl(2, paste(LAB[["p_sig"]], "vs Clinical")))
  out[round(out$threshold, 4) %in% round(TH_BOOT, 4), ]
}

plot_dca <- function(tb, info, ep, LAB, file) {
  STRAT <- unname(c("Treat all", "Treat none", LAB))
  COL <- setNames(c("grey55", "black", "#D9822B", "#7E3FBF", "#1E9C98"), STRAT)
  LTY <- setNames(c("22", "solid", "solid", "solid", "solid"), STRAT)
  LW  <- setNames(c(0.8, 0.6, LWD, LWD, LWD), STRAT)
  settings <- names(SET_LAB)
  hz <- function(h) sprintf("%d-year %s", h, ep)
  fac <- function(d) d %>% mutate(col_f = factor(SET_LAB[setting], SET_LAB[settings]),
                                  row_f = factor(hz(horizon), hz(HORIZONS)))
  tb <- fac(tb %>% filter(!is.na(net_benefit))); info <- fac(info)
  tb$strategy <- factor(tb$strategy, STRAT)
  lim <- info %>% mutate(ymax = observed * 1.08, ymin = -0.02 * pmax(1, observed / 0.15))
  tb <- tb %>% left_join(lim[, c("setting", "horizon", "ymin", "ymax")], by = c("setting", "horizon")) %>%
    filter(net_benefit >= ymin)
  info$lab <- sprintf("n = %d, events = %d\nObserved risk %.0f%%\nPredicted (%s) %.0f%%",
                      info$n, info$events, 100 * info$observed, LAB[["p_sig"]], 100 * info$predicted)
  info$ymax <- info$observed * 1.08
  
  p <- ggplot(tb) +
    geom_blank(data = lim, aes(x = 0, y = ymax)) + geom_blank(data = lim, aes(x = 0, y = ymin)) +
    geom_line(aes(threshold, net_benefit, colour = strategy, linetype = strategy, linewidth = strategy)) +
    geom_label(data = info, aes(x = Inf, y = ymax, label = lab), hjust = 1.03, vjust = 1.05, size = BASE / 3.6,
               label.size = 0.25, label.r = unit(0.08, "lines"), fill = "white", lineheight = 1.05, inherit.aes = FALSE) +
    facet_grid(row_f ~ col_f, scales = "free_y") +
    scale_colour_manual(values = COL, breaks = STRAT, name = NULL, drop = FALSE) +
    scale_linetype_manual(values = LTY, breaks = STRAT, name = NULL, drop = FALSE) +
    scale_linewidth_manual(values = LW, breaks = STRAT, name = NULL, drop = FALSE) +
    scale_x_continuous(labels = function(x) paste0(round(100 * x), "%"), breaks = seq(0, 0.6, 0.1),
                       expand = expansion(mult = c(0.01, 0.02))) +
    scale_y_continuous(labels = function(y) sprintf("%.2f", y), expand = expansion(mult = c(0, 0.02))) +
    labs(x = "Threshold probability", y = "Net benefit") +
    guides(colour = guide_legend(ncol = 1, override.aes = list(linewidth = c(0.8, 0.6, LWD, LWD, LWD)))) +
    theme_classic(base_size = BASE) +
    theme(legend.position = "right", legend.text = element_text(size = BASE - 1),
          legend.key.width = unit(1.4, "cm"), legend.key.spacing.y = unit(0.25, "cm"),
          strip.background = element_rect(fill = "grey92", colour = NA),
          strip.text = element_text(face = "bold", size = BASE),
          panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.6),
          panel.spacing = unit(1.1, "lines"),
          axis.text = element_text(colour = "black", size = BASE - 2), axis.title = element_text(size = BASE + 1),
          panel.grid.major = element_line(colour = "grey92", linewidth = 0.4))
  ggsave(file, p, width = 0.8 + PANEL_COL_W * length(settings) + LEG_W, height = FIG_H, dpi = 600, bg = "white")
}

# =============================================================================
for (ep in names(PANEL)) {
  LAB <- c(p_clin = "Clinical", p_sig = paste0("MetaSig-", ep), p_both = paste0("Clinical + MetaSig-", ep))
  
  dsc <- keep_complete(merge(do.call(rbind, lapply(DISC[[ep]], function(co) read_pred(ep, co))), disc_clin, by = "PATIENT_ID"))
  jbd <- keep_complete(match_jb(read_pred(ep, "JBordet")))
  
  # clinical models fitted once on the discovery complete cases, applied unchanged to JBordet
  fml    <- function(extra = NULL) as.formula(paste("Surv(time, event) ~", paste(c(ADJ, extra), collapse = " + ")))
  f_clin <- coxph(fml(), data = dsc)
  f_both <- coxph(fml("score"), data = dsc)
  coefs <- do.call(rbind, lapply(c(Clinical = "f_clin", Combined = "f_both"), function(nm) {
    s <- summary(get(nm)); data.frame(model = LAB[[if (nm == "f_clin") "p_clin" else "p_both"]], term = rownames(s$conf.int),
                                      HR = s$conf.int[, 1], lo = s$conf.int[, 3], hi = s$conf.int[, 4], p = s$coefficients[, 5]) }))
  
  tabs <- list(); infos <- list(); deltas <- list()
  for (t in HORIZONS) for (st in names(SET_LAB)) {
    df <- if (st == "Discovery") dsc else jbd
    df$p_clin <- risk_at(f_clin, df, t)
    df$p_sig  <- if (t == 3) df$prob3 else df$prob5
    df$p_both <- risk_at(f_both, df, t)
    r <- dca_tab(df, t, st, LAB)
    tabs[[length(tabs) + 1]] <- r$tab; infos[[length(infos) + 1]] <- r$info
    if (st == "JBordet") deltas[[length(deltas) + 1]] <- boot_delta(df, t, ep, LAB)
  }
  tb <- bind_rows(tabs); info <- bind_rows(infos)
  
  base <- file.path(OUT, paste0(PANEL[[ep]], "_", ep, "_DCA"))
  plot_dca(tb, info, ep, LAB, paste0(base, ".png"))
  write.csv(tb %>% select(setting, horizon, strategy, threshold, net_benefit), paste0(base, "_net_benefit.csv"), row.names = FALSE)
  write.csv(info, paste0(base, "_panel_info.csv"), row.names = FALSE)
  write.csv(coefs, paste0(base, "_cox_models_discovery.csv"), row.names = FALSE)
  write.csv(bind_rows(deltas), paste0(base, "_delta_net_benefit_JBordet.csv"), row.names = FALSE)
  message(sprintf("%s: discovery n = %d, JBordet n = %d; saved %s.png", ep, nrow(dsc), nrow(jbd), base))
}