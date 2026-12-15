# =============================================================================
#        Performance Heatmap of the Top Prognostic Models (Final Fit)
# =============================================================================
# Description:
# This script compares the ten models with the highest mean discovery C-index
# (MetaSig, FRG variants and published signatures) across discovery and
# validation cohorts. Blocks show C-index, AUC (3 and 5 years) and IBS;
# the MetaSig column is outlined. FRG is called "DCGS" in the model output files.
#
# Inputs:
#   - Unified benchmark metrics (Model_Results/<EP>/benchmark/unified_metrics.csv)
#
# Outputs:
#   - Heatmap (Plots/)
#   - Table of the models shown
#
# Manuscript:
#   - Figure 4C (EFS)
#   - Supplementary Figure S8B (OS)
#
# =============================================================================

options(stringsAsFactors = FALSE)

# -------------------- Settings --------------------
RESULTS <- "Model_Results"
OUT     <- "Plots"
PANEL   <- c(EFS = "Figure_4C", OS = "Figure_S8B")
WT      <- "none"        # unweighted models
TOP_N   <- 10

# panel size in the assembled figure (inches); cells stretch to fill it
TARGET_W <- 3.5
TARGET_H <- 6.2
PT_BASE  <- 7
PT_VAL   <- 6
PT_LAB   <- 6.5
PT_HEAD  <- 7.5
FONT     <- "Helvetica"

FADE <- 0.15             # share of white mixed into each colour
WHITE_TEXT_BELOW <- 0.60 # cell values in white below this luminance
fade <- function(cols, f) { m <- col2rgb(cols) / 255 * (1 - f) + f; rgb(m[1, ], m[2, ], m[3, ]) }
PAL <- lapply(list(c   = c("#FFFFFF", "#F4A8A0", "#D9534F"),
                   auc = c("#FFFFFF", "#8FD3D0", "#1E9C98"),
                   ibs = c("#1E6FB5", "#BBD7EE", "#FFFFFF")), fade, f = FADE)

SCORER_LABEL <- c(RiskScore = "Published risk score", SingScore = "singscore", ssGSEA = "ssGSEA score")
DISC_ORDER   <- c("TCGA", "FUSCC", "SCANB", "METABRIC", "GSE21653", "GSE58812")
VAL_ORDER    <- c("JBordet", "GSE19615", "GSE86166")
COHORT_LAB   <- c(SCANB = "SCAN-B")
COL_DISC <- "#2B5C97"; COL_VAL <- "#A01C1C"

dir.create(OUT, showWarnings = FALSE)

# -------------------- Helpers --------------------
lab <- function(x) { o <- x; h <- x %in% names(COHORT_LAB); o[h] <- COHORT_LAB[x[h]]; unname(o) }
rd  <- function(f) if (requireNamespace("data.table", quietly = TRUE)) as.data.frame(data.table::fread(f)) else read.csv(f, check.names = FALSE)
std <- function(x) {
  x$signature <- gsub(".", "-", x$signature, fixed = TRUE)
  w <- sub("^w-", "", as.character(x$weighting))
  x$wt  <- ifelse(is.na(w) | w %in% c("NA", ""), "", w)
  sc    <- ifelse(x$model == "published_score", x$family, x$model)
  x$mdl <- ifelse(x$model %in% c("CoxPH", "DeepSurv"), x$model, unname(SCORER_LABEL[sc]))
  x$key <- paste(x$signature, x$mdl, x$wt, sep = "|")
  x
}
paper_label <- function(sig, model) {
  base <- ifelse(sig == "DCGS", "FRG",
                 ifelse(sig %in% c("DCGS_LS", "DCGS-LS"), "FRG-LASSO",
                        ifelse(sig %in% c("DCGS_FS", "DCGS-FS"), "FRG-FS", sub(".*_(Sig[0-9]+)$", "\\1", sig))))
  mdl <- c(CoxPH = "CoxPH", DeepSurv = "DeepSurv", "ssGSEA score" = "ssGSEA",
           singscore = "singscore", "Published risk score" = "risk score")[model]
  out <- paste(base, ifelse(is.na(mdl), model, mdl))
  out[base == "FRG" & model == "DeepSurv"] <- "MetaSig"
  unname(out)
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
                  cohort = raw$cohort, c_index = raw$c_index, auc3 = raw$auc3, auc5 = raw$auc5, ibs = raw$ibs)
  DISC <- DISC_ORDER[DISC_ORDER %in% d$cohort[d$role == "Discovery"]]
  VAL  <- VAL_ORDER[VAL_ORDER %in% d$cohort[d$role == "Validation"]]
  FRG_SIGS <- unique(d$signature[grepl("^DCGS", d$signature)])
  
  # models ranked by mean discovery C-index; must have every validation cohort (FRG models: at least one)
  h  <- aggregate(c_index ~ key + signature + model + wt, d[d$role == "Discovery", ], mean); names(h)[5] <- "disc"
  v  <- d[d$role == "Validation" & !is.na(d$c_index), ]
  vm <- aggregate(c_index ~ key, v, mean);   names(vm)[2] <- "val"
  vn <- aggregate(c_index ~ key, v, length); names(vn)[2] <- "n_val"
  tab <- merge(merge(h, vm, by = "key", all.x = TRUE), vn, by = "key", all.x = TRUE)
  tab$n_val[is.na(tab$n_val)] <- 0
  tab <- tab[tab$n_val == length(VAL) | (tab$signature %in% FRG_SIGS & tab$n_val > 0), ]
  tab <- tab[tab$wt %in% c("", WT), ]
  top <- head(tab[order(-tab$disc), ], TOP_N)
  keys <- top$key
  top$plabel  <- paper_label(top$signature, top$model)
  top$metasig <- top$signature == "DCGS" & top$model == "DeepSurv"
  message(EP, ": ", paste(top$plabel, collapse = ", "))
  
  # cohort x model value matrices
  rows <- rbind(data.frame(cohort = DISC, role = "Discovery", mean = FALSE),
                data.frame(cohort = "", role = "Discovery", mean = TRUE),
                data.frame(cohort = VAL, role = "Validation", mean = FALSE),
                data.frame(cohort = "", role = "Validation", mean = TRUE))
  rows$label <- ifelse(rows$mean, "Mean", lab(rows$cohort))
  rows$color <- ifelse(rows$mean, "black", ifelse(rows$role == "Discovery", COL_DISC, COL_VAL))
  
  value_matrix <- function(m) {
    z  <- d[d$key %in% keys & !is.na(d[[m]]), ]
    lk <- tapply(z[[m]], paste(z$key, z$role, z$cohort, sep = "||"), mean)
    v  <- matrix(NA_real_, nrow(rows), length(keys))
    for (r in which(!rows$mean)) v[r, ] <- unname(lk[paste(keys, rows$role[r], rows$cohort[r], sep = "||")])
    for (r in which(rows$mean)) {
      i <- which(rows$role == rows$role[r] & !rows$mean)
      v[r, ] <- apply(v[i, , drop = FALSE], 2, function(x) if (all(is.na(x))) NA_real_ else mean(x, na.rm = TRUE))
    }
    v
  }
  
  ibs_v  <- d$ibs[!is.na(d$ibs) & d$key %in% keys]
  ibs_lo <- floor(min(ibs_v) / 0.05) * 0.05; ibs_hi <- ceiling(max(ibs_v) / 0.05) * 0.05
  if (ibs_hi - ibs_lo < 0.1) ibs_hi <- ibs_lo + 0.1
  cfg <- list(
    c_index = list(title = "C-index",    cols = PAL$c,   lo = 0.5, hi = 0.8, ticks = seq(0.5, 0.8, 0.1)),
    auc3    = list(title = "AUC (3 yr)", cols = PAL$auc, lo = 0.5, hi = 0.9, ticks = seq(0.5, 0.9, 0.1)),
    auc5    = list(title = "AUC (5 yr)", cols = PAL$auc, lo = 0.5, hi = 0.9, ticks = seq(0.5, 0.9, 0.1)),
    ibs     = list(title = "IBS",        cols = PAL$ibs, lo = ibs_lo, hi = ibs_hi,
                   ticks = round(seq(ibs_lo, ibs_hi, length.out = 4), 2)))
  vals <- lapply(names(cfg), value_matrix)
  fmt  <- function(v) ifelse(is.na(v), "", sprintf("%.2f", v))
  
  # layout, in inches (label widths measured on an off-screen device)
  png(tempfile(fileext = ".png"), width = 4, height = 4, units = "in", res = 72)
  par(family = FONT, ps = PT_BASE)
  cexL <- PT_LAB / PT_BASE
  rowlab_w <- max(strwidth(rows$label, units = "inches", cex = cexL, font = 2))
  modlab_h <- max(strwidth(top$plabel, units = "inches", cex = cexL, font = 2))
  dev.off()
  
  nm <- length(keys); nb <- length(cfg)
  X0 <- 0.26; TITLE_H <- 0.16; BLOCK_GAP <- 0.07; LEG_W <- 0.33
  gap_before <- sapply(seq_len(nrow(rows)), function(r)
    (r > 1 && rows$mean[r]) * 0.025 + (r > 1 && rows$role[r] != rows$role[r - 1]) * 0.06)
  fixed_w <- X0 + 0.05 + rowlab_w + 0.07 + LEG_W
  fixed_h <- 0.03 + nb * (TITLE_H + sum(gap_before)) + (nb - 1) * BLOCK_GAP + 0.05 + modlab_h * 1.1 + 0.10
  CELL_W  <- (TARGET_W - fixed_w) / nm
  CELL_H  <- (TARGET_H - fixed_h) / (nb * nrow(rows))
  GRID_W  <- nm * CELL_W
  yl        <- cumsum(gap_before) + (seq_len(nrow(rows)) - 1) * CELL_H
  block_h   <- max(yl) + CELL_H
  block_top <- 0.03 + (seq_len(nb) - 1) * (TITLE_H + block_h + BLOCK_GAP)
  
  draw_panel <- function() {
    par(mai = c(0, 0, 0, 0), xaxs = "i", yaxs = "i", family = FONT, ps = PT_BASE, lend = 1)
    plot(NA, xlim = c(0, TARGET_W), ylim = c(TARGET_H, 0), axes = FALSE, xlab = "", ylab = "")
    meta <- which(top$metasig)
    
    for (b in seq_along(cfg)) {
      cf <- cfg[[b]]; v <- vals[[b]]
      pal  <- colorRampPalette(cf$cols)(256)
      colf <- function(z) pal[round(pmin(pmax((z - cf$lo) / (cf$hi - cf$lo), 0), 1) * 255) + 1]
      yt <- block_top[b]; g0 <- yt + TITLE_H
      text(X0, yt + TITLE_H * 0.55, cf$title, adj = c(0, 0.5), cex = PT_HEAD / PT_BASE, font = 2)
      
      for (r in seq_len(nrow(rows))) for (j in seq_len(nm)) {
        z <- v[r, j]; fill <- if (is.na(z)) "white" else colf(z)
        xa <- X0 + (j - 1) * CELL_W; ya <- g0 + yl[r]
        rect(xa, ya, xa + CELL_W, ya + CELL_H, col = fill, border = "#999999", lwd = 0.4)
        if (is.na(z)) {
          text(xa + CELL_W / 2, ya + CELL_H / 2, "NA", cex = PT_VAL / PT_BASE, col = "grey55")
        } else {
          tc <- if (sum(c(0.299, 0.587, 0.114) * col2rgb(fill)[, 1] / 255) < WHITE_TEXT_BELOW) "white" else "black"
          text(xa + CELL_W / 2, ya + CELL_H / 2, fmt(z), cex = PT_VAL / PT_BASE, col = tc, font = if (rows$mean[r]) 2 else 1)
        }
      }
      for (j in meta) rect(X0 + (j - 1) * CELL_W, g0, X0 + j * CELL_W, g0 + block_h, border = "black", lwd = 1.1)
      
      text(X0 + GRID_W + 0.05, g0 + yl + CELL_H / 2, rows$label, adj = c(0, 0.5), cex = cexL,
           col = rows$color, font = ifelse(rows$mean, 2, 1))
      for (g in c("Discovery", "Validation")) {
        i <- which(rows$role == g); y0 <- g0 + yl[min(i)] + 0.01; y1 <- g0 + yl[max(i)] + CELL_H - 0.01
        col <- if (g == "Discovery") COL_DISC else COL_VAL
        segments(X0 - 0.04, y0, X0 - 0.04, y1, col = col, lwd = 0.8)
        text(X0 - 0.11, (y0 + y1) / 2, g, srt = 90, cex = cexL, col = col)
      }
    }
    
    # colour bars, one shared by the two AUC blocks
    vbar <- function(cf, title, yc) {
      pal  <- colorRampPalette(cf$cols)(256)
      colf <- function(z) pal[round(pmin(pmax((z - cf$lo) / (cf$hi - cf$lo), 0), 1) * 255) + 1]
      bx0 <- X0 + GRID_W + 0.05 + rowlab_w + 0.09; bx1 <- bx0 + 0.08
      h <- 0.70 * block_h; y0 <- yc - h / 2; y1 <- yc + h / 2; K <- 100
      for (q in seq_len(K)) rect(bx0, y1 - q / K * h, bx1, y1 - (q - 1) / K * h,
                                 col = colf(cf$lo + (cf$hi - cf$lo) * (q - 0.5) / K), border = NA)
      rect(bx0, y0, bx1, y1, border = "grey50", lwd = 0.4)
      ty <- y1 - (cf$ticks - cf$lo) / (cf$hi - cf$lo) * h
      segments(bx1, ty, bx1 + 0.03, ty, lwd = 0.4)
      text(bx1 + 0.045, ty, formatC(cf$ticks, format = "f", digits = if (max(cf$ticks) < 0.5) 2 else 1),
           adj = c(0, 0.5), cex = PT_VAL / PT_BASE)
      text(bx0, y0 - 0.07, title, adj = c(0, 0), cex = PT_LAB / PT_BASE)
    }
    centre <- function(b) block_top[b] + TITLE_H + block_h / 2
    vbar(cfg$c_index, "C-index", centre(1))
    vbar(cfg$auc3,    "AUC",     (centre(2) + centre(3)) / 2)
    vbar(cfg$ibs,     "IBS",     centre(4))
    
    ylab0 <- max(block_top) + TITLE_H + block_h + 0.05
    text(X0 + (seq_len(nm) - 0.5) * CELL_W, ylab0, top$plabel, srt = 90, adj = c(1, 0.5), cex = cexL,
         font = ifelse(top$metasig, 2, 1))
  }
  
  base <- file.path(OUT, paste0(PANEL[[EP]], "_", EP, "_heatmap"))
  png(paste0(base, ".png"), width = TARGET_W, height = TARGET_H, units = "in", res = 600, pointsize = PT_BASE, type = "cairo")
  draw_panel(); dev.off()
  write.csv(top[, c("plabel", "signature", "model", "wt", "disc", "val")], paste0(base, "_models.csv"), row.names = FALSE)
  message("saved ", base, ".png")
}