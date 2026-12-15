# =============================================================================
#        Leave-One-Cohort-Out Gene Selection Overview for MetaSig
# =============================================================================
# Description:
# This script summarises the leave-one-cohort-out (LOCO) gene selection behind
# MetaSig. For each left-out cohort it shows the cohort size, the event rate,
# and the number of FRG (and, for EFS, FRG-LASSO) genes per fold, split into
# genes kept in the final set and fold-specific genes. The bubble panel shows
# the univariate Cox log(HR) of every final FRG gene in each discovery cohort;
# for EFS, genes retained by FRG-LASSO are shaded.
# FRG is called "DCGS" in the model output files.
#
# Inputs:
#   - Model_Results/<EP>/data/data_audit.csv                        (patients analysed and events)
#   - Model_Results/<EP>/gene_selection/per_fold_gene_sets_long.csv  (genes per LOCO fold)
#   - Model_Results/<EP>/gene_selection/univariate/<cohort>.csv.gz   (per-cohort univariate Cox)
#   - Model_Results/<EP>/gene_sets/                                  (final FRG and FRG-LASSO genes)
#   - Discovery metadata (discovery_combined_metadata_all6.csv)      (total patients per cohort)
#
# Outputs:
#   - LOCO overview panel (Plots/)
#   - Cohort size / event table and per-cohort HR table
#
# Manuscript:
#   - Figure 5A (EFS)
#   - Supplementary Figure S8A (OS)
#
# =============================================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(patchwork)
  library(ggtext)
  library(scatterpie)
  library(ragg)
})

# -------------------- Settings --------------------
RESULTS  <- "Figure_4_S8/Model_Results"
META_CSV <- file.path("Metadata", "discovery_combined_metadata_all6.csv")
OUT      <- "Figure_4_S8/Plots"
PANEL    <- c(EFS = "Figure_5A", OS = "Figure_S8A")
ROWS     <- list(EFS = c("METABRIC", "SCANB", "GSE58812", "TCGA", "GSE21653", "FUSCC"),
                 OS  = c("METABRIC", "SCANB", "GSE58812", "TCGA", "FUSCC"))   # GSE21653 has no OS
SHOW_LASSO <- c(EFS = TRUE, OS = FALSE)    # FRG-LASSO kept a single gene for OS, so it is not shown
GENE_ORDER <- list(                         # column order of the published panels
  EFS = c("STC1", "ALDOA", "PPP1R13L", "SPINT1", "PPP1R13B", "FSTL3", "INTS11", "GBP5", "PVRIG", "ICOS",
          "NFE2L3", "TNFSF13B", "DEF6", "TTC39C", "COL6A6"),
  OS  = c("STC1", "SLC52A3", "LYPLA2", "SULT2B1", "HIP1R", "SLC6A1", "ULK1", "TRIP10", "RUNX3", "CYP27A1",
          "COL6A6", "LPIN2", "SOCS1", "FAM117A", "EGFL6", "IL27RA", "PVRIG", "CD274", "NFE2L3", "MICB"))
FIG_W <- c(EFS = 14.5, OS = 13.0 + 4.2 * 20 / 15 - 4.2)   # inches, as the published panels
FIG_H <- c(EFS = 4.3, OS = 4.3 * (0.55 + 0.45 * 5 / 6))
FONT     <- "Arial"

col_size   <- "burlywood4"
col_events <- "royalblue3";  col_cens     <- "grey94"
col_frg    <- "#6B4C7A";     col_frg_lt   <- "#DDD0E4"
col_ls     <- "#4A7FA8";     col_ls_lt    <- "#D3E3F0"
dir_cols   <- c(Favourable = "goldenrod3", Poor = "indianred")

dir.create(OUT, showWarnings = FALSE)
stopifnot(file.exists(META_CSV))
disp <- function(x) ifelse(x == "SCANB", "SCAN-B", x)

theme_fig <- theme_minimal(base_size = 11) +
  theme(text = element_text(family = FONT, colour = "black"),
        panel.grid = element_blank(),
        axis.line.x = element_line(colour = "black", linewidth = 0.3),
        axis.ticks.x = element_line(colour = "black", linewidth = 0.3),
        axis.ticks.length = unit(1.2, "mm"),
        axis.text = element_text(colour = "black", size = 10),
        axis.title = element_blank(),
        plot.title = element_text(size = 14, hjust = 0.5),
        plot.subtitle = element_markdown(size = 9, hjust = 0.5, lineheight = 1.2, margin = margin(b = 6)),
        plot.margin = margin(4, 6, 2, 6),
        legend.key.size = unit(0.32, "cm"),
        legend.title = element_text(size = 9), legend.text = element_text(size = 9),
        legend.margin = margin(0, 0, 0, 0), legend.box.margin = margin(0, 0, 0, 0),
        legend.box.spacing = unit(1, "pt"), legend.spacing.y = unit(0, "pt"),
        legend.position = "top", legend.justification = "center")
y_blank <- theme(axis.text.y = element_blank(), axis.ticks.y = element_blank())

read_set <- function(root, pattern) {
  f <- Sys.glob(file.path(root, "gene_sets", pattern))
  if (!length(f)) return(character(0))
  toupper(read_csv(f[1], show_col_types = FALSE)$gene)
}

# genes per LOCO fold: in the final set vs fold-specific
bar_panel <- function(long, set_nm, final, rows, row_lv, title, sub_title, dark, light, lab) {
  d <- long %>%
    filter(set == set_nm, held_out %in% rows) %>%
    distinct(held_out, gene) %>%
    mutate(grp = ifelse(gene %in% final, lab, "Fold-specific")) %>%
    count(held_out, grp) %>%
    complete(held_out = rows, grp = c(lab, "Fold-specific"), fill = list(n = 0L)) %>%
    mutate(row = factor(disp(held_out), levels = row_lv), grp = factor(grp, levels = c("Fold-specific", lab)))
  tot <- d %>% group_by(row) %>% summarise(total = sum(n), .groups = "drop")
  sub <- sprintf("<span style='font-size:7pt;color:%s'>%s</span><br>genes per fold<br><span style='color:%s'>&#9632;</span> %s<br><span style='color:%s'>&#9632;</span> fold-specific",
                 dark, sub_title, dark, lab, light)
  ggplot(d, aes(n, row, fill = grp)) +
    geom_col(width = 0.66, colour = "grey20", linewidth = 0.25) +
    geom_text(data = tot, aes(total, row, label = total), inherit.aes = FALSE, hjust = -0.3, size = 4.2) +
    scale_fill_manual(values = setNames(c(dark, light), c(lab, "Fold-specific")), guide = "none") +
    scale_x_continuous(expand = expansion(mult = c(0, 0.32))) +
    scale_y_discrete(limits = row_lv) +
    labs(title = title, subtitle = sub) +
    theme_fig + y_blank +
    theme(plot.title = element_text(colour = dark), axis.line.y = element_line(colour = "black", linewidth = 0.3))
}

# =============================================================================
for (EP in names(PANEL)) {
  root   <- file.path(RESULTS, EP)
  rows   <- ROWS[[EP]]
  row_lv <- rev(disp(rows))
  n_row  <- length(rows)
  
  # ---- cohort size (all patients) and event rate (patients analysed for this endpoint)
  meta <- read_csv(META_CSV, show_col_types = FALSE) %>%
    mutate(cohort = ifelse(Dataset %in% c("SCAN-B", "SCAN_B"), "SCANB", as.character(Dataset)))
  audit <- read_csv(file.path(root, "data", "data_audit.csv"), show_col_types = FALSE)
  coh <- meta %>% count(cohort, name = "N") %>%
    inner_join(select(audit, cohort, n_analysed = n_clinical, events), by = "cohort") %>%
    filter(cohort %in% rows) %>%
    mutate(row = factor(disp(cohort), levels = row_lv), y_num = match(disp(cohort), row_lv),
           Events = events, Censored = n_analysed - events, Rate = 100 * events / n_analysed)
  write_csv(coh, file.path(OUT, paste0(PANEL[[EP]], "_", EP, "_cohort_size_event_rate.csv")))
  
  p_size <- ggplot(coh, aes(N, row)) +
    geom_col(fill = col_size, width = 0.66, colour = "grey20", linewidth = 0.25) +
    geom_text(aes(label = N), hjust = -0.25, size = 4.2) +
    scale_x_continuous(expand = expansion(mult = c(0, 0.3)), breaks = scales::breaks_pretty(n = 4)) +
    scale_y_discrete(limits = row_lv) +
    labs(title = "Cohort Size", subtitle = sprintf("<span style='color:%s'>Total Number of Patients<br>in Each Cohort</span>", col_size),
         y = "Left-out cohort") +
    theme_fig +
    theme(plot.title = element_text(colour = col_size), axis.text.y = element_text(size = 11),
          axis.title.y = element_text(size = 10, angle = 90, margin = margin(r = 4)))
  
  pie_df <- coh %>% mutate(x = 1, r = 0.40, PctLabel = sprintf("%.1f%%", Rate),
                           CountLabel = sprintf("(%d / %d)", Events, n_analysed))
  p_events <- ggplot() +
    geom_scatterpie(data = pie_df, aes(x = x, y = y_num, r = r), cols = c("Events", "Censored"),
                    colour = "grey15", linewidth = 0.3) +
    geom_text(data = pie_df, aes(1.62, y_num + 0.15, label = PctLabel), hjust = 0, size = 5.4, family = FONT) +
    geom_text(data = pie_df, aes(1.62, y_num - 0.26, label = CountLabel), hjust = 0, size = 3.5, family = FONT) +
    scale_fill_manual(values = c(Events = col_events, Censored = col_cens),
                      breaks = c("Events", "Censored"), labels = c("Event", "Censored"), name = NULL) +
    coord_equal(xlim = c(0.40, 4.00), ylim = c(0.4, n_row + 0.6), expand = FALSE) +
    labs(title = "Event Rate", subtitle = sprintf("<span style='font-size:8pt'>%s events (events / analysed)</span>", EP)) +
    theme_fig +
    theme(plot.title = element_text(colour = col_events), axis.text = element_blank(),
          axis.ticks = element_blank(), axis.line = element_blank(), axis.line.x = element_blank())
  
  # ---- genes per LOCO fold
  long <- read_csv(file.path(root, "gene_selection", "per_fold_gene_sets_long.csv"), show_col_types = FALSE) %>%
    mutate(gene = toupper(gene), held_out = as.character(held_out))
  frg <- read_set(root, "DCGS_fixed*.csv")
  ls  <- read_set(root, "DCGS_LS_consensus*.csv")
  lab_frg <- sprintf("in final %d -%s", length(frg), EP)
  p_frg <- bar_panel(long, "DCGS", frg, rows, row_lv, "FRG", "Fold-Recurrent Genes",
                     col_frg, col_frg_lt, lab_frg)
  panels <- list(p_size, p_events, p_frg); widths <- c(1.8, 1.8, 1.6)
  if (SHOW_LASSO[[EP]]) {
    lab_ls <- sprintf("in final %d -%s", length(ls), EP)
    p_ls <- bar_panel(long, "DCGS_LS", ls, rows, row_lv, "FRG-LASSO", "Fold-Recurrent Genes - LASSO",
                      col_ls, col_ls_lt, lab_ls)
    panels <- c(panels, list(p_ls)); widths <- c(widths, 1.5)
  }
  
  # ---- univariate Cox log(HR) of the final FRG genes in each cohort
  bub <- map_dfr(rows, function(co) {
    u <- read.csv(file.path(root, "gene_selection", "univariate", paste0(co, ".csv.gz")), row.names = 1, check.names = FALSE)
    rownames(u) <- toupper(rownames(u))
    tibble(cohort = co, gene = frg, logHR = u[frg, "beta"], p = u[frg, "p"])
  }) %>% mutate(Direction = ifelse(logHR < 0, "Favourable", "Poor"), Strength = abs(logHR))
  by_hr <- bub %>% group_by(gene) %>% summarise(m = mean(logHR), .groups = "drop") %>% arrange(desc(m)) %>% pull(gene)
  genes <- c(intersect(GENE_ORDER[[EP]], frg), setdiff(by_hr, GENE_ORDER[[EP]]))
  bub <- bub %>% mutate(row = factor(disp(cohort), levels = row_lv), gene = factor(gene, levels = genes))
  write_csv(bub, file.path(OUT, paste0(PANEL[[EP]], "_", EP, "_FRG_logHR_per_cohort.csv")))
  n_genes <- length(genes)
  
  p_gene <- ggplot(bub, aes(gene, row)) +
    annotate("rect", xmin = 0.5, xmax = n_genes + 0.5, ymin = 0.5, ymax = n_row + 0.5, fill = "#FFFFFA")
  if (SHOW_LASSO[[EP]]) {
    xs <- which(genes %in% ls)
    p_gene <- p_gene + annotate("rect", xmin = xs - 0.5, xmax = xs + 0.5, ymin = 0.5, ymax = n_row + 0.5,
                                fill = col_ls_lt, colour = "#1F4E79", linewidth = 0.7)
  }
  p_gene <- p_gene +
    geom_tile(fill = NA, colour = "grey85", linewidth = 0.4) +
    geom_point(aes(size = Strength, fill = Direction), shape = 21, colour = "black", stroke = 0.35, alpha = 0.95) +
    scale_fill_manual(values = dir_cols, name = "Prognosis",
                      guide = guide_legend(override.aes = list(size = 5, shape = 21, colour = "black", stroke = 0.3))) +
    scale_size_continuous(range = c(1.4, 7), limits = c(0, 3), breaks = c(0.25, 0.5, 1, 2), name = "|log(HR)|") +
    scale_y_discrete(limits = row_lv) +
    scale_x_discrete(limits = genes) +
    labs(title = "All Fold Genes") +
    theme_fig + y_blank +
    guides(fill = guide_legend(order = 1, override.aes = list(size = 4, shape = 21, colour = "black", stroke = 0.3)),
           size = guide_legend(order = 2)) +
    theme(plot.title = element_text(colour = "indianred3"), legend.box = "vertical",
          axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = 10, face = "italic"))
  
  # ---- assemble
  gene_w <- 4.2 * n_genes / 15
  final_plot <- wrap_plots(c(panels, list(p_gene)), nrow = 1, widths = c(widths, gene_w))
  W <- FIG_W[[EP]]; H <- FIG_H[[EP]]
  f <- file.path(OUT, paste0(PANEL[[EP]], "_", EP, "_LOCO_overview.png"))
  ggsave(f, final_plot, width = W, height = H, dpi = 600, bg = "white", device = ragg::agg_png)
  message(EP, ": FRG ", length(frg), " genes, FRG-LASSO ", length(ls), " genes; saved ", f)
}