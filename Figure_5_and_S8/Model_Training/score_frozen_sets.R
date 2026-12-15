#!/usr/bin/env Rscript
# ssGSEA (GSVA) and singscore for the frozen gene sets.
#
# Usage: Rscript score_frozen_sets.R <scoring_dir>
#
# Inputs (written by `metasig_pipeline.py --stage scoreprep`):
#   manifest.csv         cohort, split, file   (file = genes x samples, unscaled expression)
#   gene_sets_up.gmt     genes whose high expression means higher risk
#   gene_sets_down.gmt   genes whose high expression means lower risk
# Outputs (<scoring_dir>/scores):
#   ssGSEA_<cohort>.csv, SingScore_<cohort>.csv   samples x sets, z-scored within cohort, higher = higher risk
#   scoring_coverage.csv                          genes requested / used per cohort and set
#
# Direction (score is always "higher = higher risk"):
#   ssGSEA     up + down: ssGSEA(up) - ssGSEA(down) | up only: ssGSEA(up) | down only: -ssGSEA(down)
#   singscore  up + down: simpleScore(up, down)     | up only: simpleScore(up) | down only: -simpleScore(down)
# Genes with missing values in a cohort are dropped for that cohort (no imputation).
# A gene listed as both up and down in a set is removed from both lists.

suppressPackageStartupMessages({
  library(GSVA)
  library(singscore)
  library(GSEABase)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) stop("usage: Rscript score_frozen_sets.R <scoring_dir>")
base <- args[1]
msg <- function(...) cat(format(Sys.time(), "%F %T"), paste(..., collapse = " "), "\n")

read_gmt <- function(path) {
  out <- list()
  if (!file.exists(path)) return(out)
  ln <- readLines(path, warn = FALSE)
  ln <- ln[nzchar(trimws(ln))]
  for (l in ln) {
    p <- strsplit(l, "\t", fixed = TRUE)[[1]]
    if (length(p) < 3) next
    g <- unique(trimws(p[-(1:2)]))
    g <- g[nzchar(g) & g != "NA"]
    if (length(g)) out[[trimws(p[1])]] <- g
  }
  out
}

run_ssgsea <- function(mat, gs) {
  if (!length(gs)) return(NULL)
  if (exists("ssgseaParam", envir = asNamespace("GSVA"), inherits = FALSE)) {      # GSVA >= 1.50
    res <- GSVA::gsva(GSVA::ssgseaParam(exprData = mat, geneSets = gs, minSize = 1, maxSize = Inf, normalize = TRUE),
                      verbose = FALSE)
  } else {                                                                          # older GSVA
    res <- GSVA::gsva(mat, gs, method = "ssgsea", min.sz = 1, max.sz = Inf, ssgsea.norm = TRUE, verbose = FALSE)
  }
  as.matrix(res)
}

mk_set <- function(g, nm) GSEABase::GeneSet(geneIds = g, setName = nm)

single_score <- function(rd, up, dn) {
  tot <- function(s) stats::setNames(as.numeric(s$TotalScore), rownames(s))
  if (length(up) && length(dn)) {
    return(tot(singscore::simpleScore(rd, upSet = mk_set(up, "up"), downSet = mk_set(dn, "down"), knownDirection = TRUE)))
  }
  if (length(up)) {
    return(tot(singscore::simpleScore(rd, upSet = mk_set(up, "up"), knownDirection = TRUE)))
  }
  -tot(singscore::simpleScore(rd, upSet = mk_set(dn, "down"), knownDirection = TRUE))   # down genes only
}

zsafe <- function(x) {
  x <- as.numeric(x)
  m <- mean(x, na.rm = TRUE)
  s <- stats::sd(x, na.rm = TRUE)
  if (is.finite(s) && s > 0) (x - m) / s else x - m
}
zcols <- function(M) {
  out <- M
  for (j in seq_len(ncol(M))) out[, j] <- zsafe(M[, j])
  out
}

man <- read.csv(file.path(base, "manifest.csv"), stringsAsFactors = FALSE)
up_all <- read_gmt(file.path(base, "gene_sets_up.gmt"))
dn_all <- read_gmt(file.path(base, "gene_sets_down.gmt"))
set_names <- union(names(up_all), names(dn_all))
set_names <- sort(unique(set_names))
msg("gene sets:", length(set_names), "| with up genes:", length(up_all), "| with down genes:", length(dn_all),
    "| cohorts:", nrow(man))

outdir <- file.path(base, "scores")
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
cov_all <- list()
failed <- 0

for (i in seq_len(nrow(man))) {
  coh <- man$cohort[i]
  mat <- as.matrix(read.csv(file.path(base, "expr", man$file[i]), row.names = 1, check.names = FALSE))
  storage.mode(mat) <- "double"
  mat <- mat[!duplicated(rownames(mat)), , drop = FALSE]
  n_before <- nrow(mat)
  mat <- mat[rowSums(is.na(mat)) == 0, , drop = FALSE]
  msg(coh, ":", ncol(mat), "samples,", nrow(mat), "of", n_before, "genes without missing values")
  genes <- rownames(mat)

  gset_up <- list()
  gset_dn <- list()
  rows <- vector("list", length(set_names))
  for (k in seq_along(set_names)) {
    s <- set_names[k]
    u_req <- up_all[[s]]
    d_req <- dn_all[[s]]
    u <- intersect(u_req, genes)
    d <- intersect(d_req, genes)
    ov <- intersect(u, d)
    if (length(ov)) {
      u <- setdiff(u, ov)
      d <- setdiff(d, ov)
    }
    if (length(u)) gset_up[[s]] <- u
    if (length(d)) gset_dn[[s]] <- d
    rows[[k]] <- data.frame(cohort = coh, set = s, n_up_requested = length(u_req), n_down_requested = length(d_req),
                            n_up_used = length(u), n_down_used = length(d), n_overlap_removed = length(ov),
                            scorable = (length(u) + length(d)) > 0, stringsAsFactors = FALSE)
  }
  cov <- do.call(rbind, rows)

  # ---- ssGSEA
  ss_u <- run_ssgsea(mat, gset_up)
  ss_d <- run_ssgsea(mat, gset_dn)
  ssg <- matrix(NA_real_, ncol(mat), length(set_names), dimnames = list(colnames(mat), set_names))
  for (s in set_names) {
    u <- if (!is.null(ss_u) && s %in% rownames(ss_u)) ss_u[s, colnames(mat)] else NULL
    d <- if (!is.null(ss_d) && s %in% rownames(ss_d)) ss_d[s, colnames(mat)] else NULL
    if (is.null(u) && is.null(d)) next
    ssg[, s] <- (if (is.null(u)) 0 else u) - (if (is.null(d)) 0 else d)
  }

  # ---- singscore
  rd <- singscore::rankGenes(mat)
  sng <- matrix(NA_real_, ncol(mat), length(set_names), dimnames = list(colnames(mat), set_names))
  for (s in set_names) {
    if (is.null(gset_up[[s]]) && is.null(gset_dn[[s]])) next
    r <- tryCatch(single_score(rd, gset_up[[s]], gset_dn[[s]]), error = function(e) {
      msg("singscore failed for", s, "in", coh, ":", conditionMessage(e))
      NULL
    })
    if (!is.null(r)) sng[, s] <- r[colnames(mat)]
  }

  cov$ssgsea_scored <- vapply(cov$set, function(s) any(is.finite(ssg[, s])), logical(1))
  cov$singscore_scored <- vapply(cov$set, function(s) any(is.finite(sng[, s])), logical(1))
  cov_all[[i]] <- cov
  n_bad <- sum(cov$scorable & !(cov$ssgsea_scored & cov$singscore_scored))
  msg(coh, ": scorable sets", sum(cov$scorable), "of", nrow(cov), "| up only", sum(cov$n_up_used > 0 & cov$n_down_used == 0),
      "| down only", sum(cov$n_down_used > 0 & cov$n_up_used == 0), "| both", sum(cov$n_up_used > 0 & cov$n_down_used > 0),
      "| scorable but NOT scored:", n_bad)
  failed <- failed + n_bad

  write.csv(zcols(ssg), file.path(outdir, paste0("ssGSEA_", coh, ".csv")))
  write.csv(zcols(sng), file.path(outdir, paste0("SingScore_", coh, ".csv")))
}

write.csv(do.call(rbind, cov_all), file.path(outdir, "scoring_coverage.csv"), row.names = FALSE)
msg("scores written to", outdir)
if (failed > 0) {
  msg("ERROR:", failed, "scorable set x cohort cells were not scored; see scoring_coverage.csv and the messages above")
  quit(status = 3)
}