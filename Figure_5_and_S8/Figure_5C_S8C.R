# =============================================================================
#        Discovery versus Validation C-index of All Benchmarked Models
# =============================================================================
# Description:
# This script compares every model's mean apparent C-index in the discovery
# cohorts with its mean C-index in the external validation cohorts: MetaSig and
# the other FRG-based models, published signatures refitted as CoxPH and
# DeepSurv, published risk scores, and ssGSEA / singscore scores. The right
# panel enlarges the top-performing region and labels the FRG models and the
# best published signatures. Unweighted fitted models only. FRG is called
# "DCGS" in the model output files.
#
# Inputs:
#   - Unified benchmark metrics (Model_Results/<EP>/benchmark/unified_metrics.csv)
#
# Outputs:
#   - Scatter plot with zoom panel (Plots/)
#   - Table of every plotted model with its discovery and validation C-index
#
# Manuscript:
#   - Figure 5C (EFS)
#   - Supplementary Figure S8C (OS)
#
# =============================================================================

options(stringsAsFactors = FALSE)

# -------------------- Settings --------------------
RESULTS <- "Figure_4_S8/Model_Results"
OUT     <- "Figure_4_S8/Plots"
PANEL   <- c(EFS = "Figure_5C", OS = "Figure_S8C")
WT      <- "none"                       # unweighted fitted models
ZOOM_START <- 0.65; ZOOM_MIN_POINTS <- 6; ZOOM_LABEL_OTHERS <- 5

MODEL_LEVELS <- c("CoxPH", "DeepSurv", "Published risk score", "singscore", "ssGSEA score")
MODEL_LABEL  <- c("CoxPH", "DL Model", "Published risk score", "singscore", "ssGSEA score")
MODEL_PCH    <- setNames(c(21, 23, 22, 24, 25), MODEL_LEVELS)
MODEL_COL    <- setNames(c("#8DC8E8", "#7E3FBF", "#A8AA4B", "#F08A80", "#F5EB6E"), MODEL_LEVELS)
SCORER_LABEL <- c(RiskScore = "Published risk score", SingScore = "singscore", ssGSEA = "ssGSEA score")
VAL_ORDER    <- c("JBordet", "GSE19615", "GSE86166")

dir.create(OUT, showWarnings = FALSE)

# -------------------- Helpers --------------------
rd <- function(f) if (requireNamespace("data.table", quietly = TRUE)) as.data.frame(data.table::fread(f)) else read.csv(f, check.names = FALSE)
darken <- function(cols, f = 0.55) vapply(cols, function(cc) { v <- col2rgb(cc)[, 1] * f; rgb(v[1], v[2], v[3], maxColorValue = 255) },
                                          character(1), USE.NAMES = FALSE)
label_for <- function(sig) {                     # DCGS -> FRG, DCGS_LS -> FRG-LS, XX_Sig12 -> Sig12
  out <- sub(".*_(Sig[0-9]+)$", "\\1", sig)
  h <- grepl("^DCGS", sig)
  out[h] <- sub("^DCGS_?", "", sig[h]); out[h & out == ""] <- "FRG"
  out[h & out != "FRG"] <- paste0("FRG-", out[h & out != "FRG"]); out
}
std <- function(x) {
  x$signature <- gsub(".", "-", x$signature, fixed = TRUE)
  w <- sub("^w-", "", as.character(x$weighting))
  x$wt  <- ifelse(is.na(w) | w %in% c("NA", ""), "", w)
  sc    <- ifelse(x$model == "published_score", x$family, x$model)
  x$mdl <- ifelse(x$model %in% c("CoxPH", "DeepSurv"), x$model, unname(SCORER_LABEL[sc]))
  x$key <- paste(x$signature, x$mdl, x$wt, sep = "|")
  x
}

# one row per model: mean discovery (apparent) and mean validation C-index
build_tab <- function(d, VAL, FRG_SIGS) {
  h  <- aggregate(c_index ~ key + signature + model + wt, d[d$role == "Discovery", ], mean); names(h)[5] <- "disc"
  v  <- d[d$role == "Validation" & !is.na(d$c_index), ]
  vm <- aggregate(c_index ~ key, v, mean);   names(vm)[2] <- "val"
  vn <- aggregate(c_index ~ key, v, length); names(vn)[2] <- "n_val"
  p  <- merge(merge(h, vm, by = "key", all.x = TRUE), vn, by = "key", all.x = TRUE); p$n_val[is.na(p$n_val)] <- 0
  p$is_dcgs <- p$signature %in% FRG_SIGS
  p <- p[p$n_val == length(VAL) | (p$is_dcgs & p$n_val > 0), ]
  p <- p[p$wt %in% c("", WT), ]
  sfx <- c(CoxPH = " Cox", DeepSurv = " DL")
  p$label <- paste0(label_for(p$signature), ifelse(p$model %in% names(sfx), sfx[p$model], ""))
  p[!is.na(p$val), ]
}

# -------------------- Zoom window and label placement --------------------
zoom_box <- function(p) {
  thr <- ZOOM_START
  repeat { z <- p$disc >= thr & p$val >= thr; if (sum(z) >= ZOOM_MIN_POINTS || thr <= 0.50) break; thr <- round(thr - 0.01, 2) }
  if (!any(z)) { s <- pmin(p$disc, p$val); z <- rank(-s, ties.method = "first") <= ZOOM_MIN_POINTS; thr <- floor(min(s[z]) * 100) / 100 }
  zx <- range(p$disc[z]); zy <- range(p$val[z]); rx <- max(diff(zx), 0.01); ry <- max(diff(zy), 0.01)
  list(thr = thr, x = c(thr - 0.03 * rx, zx[2] + 0.15 * rx), y = c(thr - 0.03 * ry, zy[2] + 0.15 * ry))
}
in_zoom <- function(p, zb) p[p$disc >= zb$x[1] & p$disc <= zb$x[2] & p$val >= zb$y[1] & p$val <= zb$y[2], ]
top_others <- function(p, zb) {
  o <- in_zoom(p, zb); o <- o[!o$is_dcgs, ]
  if (ZOOM_LABEL_OTHERS <= 0 || !nrow(o)) return(o[0, ])
  o <- o[order(-(o$disc + o$val) / 2), ]; head(o[!duplicated(o$signature), ], ZOOM_LABEL_OTHERS)
}
place_labels <- function(px, py, lab, cex, ax, ay) {
  usr <- par("usr"); pw <- diff(usr[1:2]) * 0.016; ph <- diff(usr[3:4]) * 0.028
  w <- strwidth(lab, cex = cex) * 1.25 + pw; h <- strheight(lab, cex = cex) * 2.3
  ov <- function(x1, y1, w1, h1, x2, y2, w2, h2) pmax(0, (w1 + w2) / 2 - abs(x1 - x2)) * pmax(0, (h1 + h2) / 2 - abs(y1 - y2))
  n <- length(lab); lx <- px; ly <- py; qx <- qy <- qw <- qh <- numeric(0)
  angs <- seq(0, 2 * pi, length.out = 17)[-17]
  for (i in order(py, decreasing = TRUE)) {
    best <- Inf
    for (k in 0:7) for (a in angs) {
      cx <- px[i] + cos(a) * (w[i] / 2 + pw * 1.6 + k * w[i] * 0.45); cy <- py[i] + sin(a) * (h[i] / 2 + ph * 1.6 + k * h[i] * 0.9)
      out <- (max(0, usr[1] - (cx - w[i] / 2)) + max(0, (cx + w[i] / 2) - usr[2])) / w[i] +
        (max(0, usr[3] - (cy - h[i] / 2)) + max(0, (cy + h[i] / 2) - usr[4])) / h[i]
      c_pt  <- sum(ov(cx, cy, w[i], h[i], ax, ay, 2 * pw, 2 * ph)) / (w[i] * h[i])
      c_lab <- if (length(qx)) sum(ov(cx, cy, w[i], h[i], qx, qy, qw, qh)) / (w[i] * h[i]) else 0
      cost  <- 10 * c_pt + 10 * c_lab + 50 * out + 0.3 * k + 0.05 * (sin(a) < 0)
      if (cost < best) { best <- cost; lx[i] <- cx; ly[i] <- cy }
    }
    qx <- c(qx, lx[i]); qy <- c(qy, ly[i]); qw <- c(qw, w[i]); qh <- c(qh, h[i])
  }
  data.frame(lx = lx, ly = ly, w = w, h = h)
}
draw_points <- function(p, big = FALSE) {
  p <- p[order(p$is_dcgs), ]; emph <- p$is_dcgs & big
  points(p$disc, p$val, pch = MODEL_PCH[p$model], bg = adjustcolor(MODEL_COL[p$model], 0.9), col = "black",
         cex = ifelse(emph, 1.9, 1.25), lwd = ifelse(emph, 1.4, 0.6))
}

draw_scatter <- function(p, xl) {
  zb <- zoom_box(p); fx <- range(c(p$disc, zb$x)) + c(-0.02, 0.02); fy <- range(c(p$val, zb$y)) + c(-0.02, 0.02)
  layout(matrix(1:2, nrow = 1), widths = c(1, 1.2)); par(oma = c(0.5, 0, 1, 0), las = 1, mgp = c(3.4, 0.8, 0))
  
  # full view
  par(mar = c(5.5, 5.5, 1.5, 1))
  plot(NA, xlim = fx, ylim = fy, xaxs = "i", yaxs = "i", xlab = xl, ylab = "Mean C-index\n(Validation cohorts)", cex.lab = 1.1)
  abline(a = 0, b = 1, lty = 2, col = "grey70"); abline(v = zb$thr, h = zb$thr, lty = 2, col = "grey70")
  rect(zb$x[1], zb$y[1], zb$x[2], zb$y[2], col = adjustcolor("grey55", 0.35), border = "black", lwd = 1.5)
  draw_points(p)
  legend("bottomright", title = "Model", legend = MODEL_LABEL, pch = MODEL_PCH, pt.bg = MODEL_COL, col = "black",
         pt.cex = 1.3, bg = "white", box.col = "grey80", cex = 0.85)
  bx <- grconvertX(zb$x[2], "user", "ndc"); by1 <- grconvertY(zb$y[2], "user", "ndc"); by0 <- grconvertY(zb$y[1], "user", "ndc")
  
  # zoom
  par(mar = c(5.5, 1.5, 1.5, 7.5))
  plot(NA, xlim = zb$x, ylim = zb$y, xaxs = "i", yaxs = "i", yaxt = "n", xlab = xl, ylab = "", cex.lab = 1.1)
  axis(4); par(las = 0); mtext("Mean C-index\n(Validation cohorts)", side = 4, line = 4.4, cex = 1.1); par(las = 1)
  rect(par("usr")[1], par("usr")[3], par("usr")[2], par("usr")[4], col = adjustcolor("grey55", 0.18), border = NA)
  abline(a = 0, b = 1, lty = 2, col = "grey70"); abline(v = zb$thr, h = zb$thr, lty = 2, col = "grey70")
  zin <- in_zoom(p, zb); draw_points(zin, big = TRUE)
  lb <- zin[zin$is_dcgs, ]; lb$kind <- rep("own", nrow(lb)); oth <- top_others(p, zb)
  if (nrow(oth)) { oth$kind <- rep("other", nrow(oth)); lb <- rbind(lb, oth) }
  if (nrow(lb) > 0) {
    pl <- place_labels(lb$disc, lb$val, lb$label, 0.85, zin$disc, zin$val)
    dx <- pl$lx - lb$disc; dy <- pl$ly - lb$val      # leader from each point to the edge of its label
    s  <- pmin(ifelse(dx == 0, Inf, (pl$w / 2) / abs(dx)), ifelse(dy == 0, Inf, (pl$h / 2) / abs(dy)), 1)
    segments(lb$disc, lb$val, pl$lx - dx * s, pl$ly - dy * s, col = darken(MODEL_COL[lb$model], 0.7), lwd = 1)
    own <- lb$kind == "own"
    rect(pl$lx - pl$w / 2, pl$ly - pl$h / 2, pl$lx + pl$w / 2, pl$ly + pl$h / 2, col = adjustcolor("white", 0.85),
         border = MODEL_COL[lb$model], lwd = ifelse(own, 1.8, 1.1))
    text(pl$lx, pl$ly, lb$label, col = darken(MODEL_COL[lb$model]), font = ifelse(own, 2, 1), cex = 0.85)
  }
  mtext(sprintf("Zoom: both C-index >= %.2f", zb$thr), side = 3, line = 0.2, cex = 0.8); box(lty = 2, lwd = 2.5)
  rx0 <- grconvertX(par("usr")[1], "user", "ndc"); ry1 <- grconvertY(par("usr")[4], "user", "ndc"); ry0 <- grconvertY(par("usr")[3], "user", "ndc")
  
  # dashed connectors from the zoom box to the zoom panel
  par(fig = c(0, 1, 0, 1), mar = c(0, 0, 0, 0), oma = c(0, 0, 0, 0), new = TRUE, xpd = NA)
  plot(NA, xlim = c(0, 1), ylim = c(0, 1), axes = FALSE, xlab = "", ylab = "", xaxs = "i", yaxs = "i")
  segments(bx, by1, rx0, ry1, lty = 2, lwd = 2); segments(bx, by0, rx0, ry0, lty = 2, lwd = 2)
}

# =============================================================================
for (EP in names(PANEL)) {
  f <- file.path(RESULTS, EP, "benchmark", "unified_metrics.csv")
  if (!file.exists(f)) stop("missing input: ", f)
  raw <- rd(f)
  raw <- raw[raw$design %in% c("final", "score_no_fitting") & raw$split %in% c("Discovery_apparent", "External_validation"), ]
  raw$role <- ifelse(raw$split == "External_validation", "Validation", "Discovery")
  raw <- std(raw)
  d <- data.frame(key = raw$key, signature = raw$signature, model = raw$mdl, wt = raw$wt, role = raw$role,
                  cohort = raw$cohort, c_index = raw$c_index)
  VAL <- VAL_ORDER[VAL_ORDER %in% d$cohort[d$role == "Validation"]]
  FRG_SIGS <- unique(d$signature[grepl("^DCGS", d$signature)])
  
  tab <- build_tab(d, VAL, FRG_SIGS)
  base <- file.path(OUT, paste0(PANEL[[EP]], "_", EP, "_scatter"))
  png(paste0(base, ".png"), width = 12.5, height = 6, units = "in", res = 300)
  draw_scatter(tab, "Mean C-index\n(discovery cohorts, apparent)")
  dev.off()
  write.csv(tab[order(-tab$disc), c("label", "signature", "model", "disc", "val", "n_val")],
            paste0(base, "_models.csv"), row.names = FALSE)
  message(sprintf("%s: %d models plotted (validation: %s); saved %s.png", EP, nrow(tab), paste(VAL, collapse = ", "), base))
}