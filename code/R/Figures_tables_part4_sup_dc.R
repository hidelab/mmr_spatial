# Figures_tables_part4_sup_dc.R
# Supplementary figure on dendritic cells (Figure S-dc) and its tables; the
# dendritic-cell counterpart of Figures_tables_part3_sup_mac.R (same layout and
# style: Nature / Cell, Arial, 6-7 pt text, 0.25 pt lines, 183 mm page width).
# Results are read from the analysis scripts' saved outputs or computed from the
# merged object, not re-tested. "WT" in the data is shown as "sgNT" (WT1 ->
# sgNT1); tables keep "WT".
#
# Figure S-dc a: selected markers of the three DC subtypes (QC-pass Tier1 DCs;
#   QC as 21_01: total counts >= MIN_TOTAL_COUNTS, genes >= MIN_GENES_DETECTED),
#   grouped by function (FSM_CATEGORIES, hand-edited; genes not on the panel are
#   skipped), category labels horizontal above the genes. Colour = mean
#   expression min-max scaled per gene across the three subtypes, size = % of
#   cells expressing (as Figure 7f).
# Figure S-dc b: DKO vs WT colocalization of each DC subtype with tumor cells (as
#   Figure 7h): y = per-sample log2 observed / expected fraction of the subtype's
#   graph links that reach tumor (expected from random non-tumor cells), bar =
#   condition mean; P_adj = 20_01's sample-level binomial GLMM, BH within 20_01's
#   "myeloid" family. One plot, one y axis. Values read from 20_01's outputs
#   (its current graph settings, run_parameters.txt).
# Figure S-dc c: spatial maps, one row per DC subtype overlaid on tumor cells (as
#   Figure 7g) x 7 columns (samples in Figure 7c's order: WT, DKO, by tumor-cell
#   count); condition titles over the columns; one common square window, so the
#   single scale bar applies to every map. Saved on white and on black.
# Compiled figure (Figure_s_dc_compiled): a; b; c (white) on one page.
# Object names (MAC_*, FSM_*) are those of the macrophage script.
#
# Input:  (all inputs are read from FIGDATA_DIR = output/R/figure_data, written by
#         Figures_tables_part0_dataprep.R from the files below)
#         output/R/DKO_banksy_merged.rds (as part 0's fig_cells.rds and fig_myeloid.rds)
#         output/R/20_cell_cell_colocalization/pairwise_colocalization_DKOvsWT.csv
#         output/R/20_cell_cell_colocalization/{Ccr7_DC,cDC1,pDC}/
#           focal_target_colocalization_tests.csv
# Output: output/figures/Figure_s_dc_a_marker_dotplot.{pdf,png}
#         output/figures/Figure_s_dc_b_tumor_colocalization.{pdf,png}
#         output/figures/Figure_s_dc_c_tumor_spatial_maps_{white,black}.{pdf,png}
#         output/figures/Figure_s_dc_compiled.{pdf,png}
#         output/figures/high-res compiled/Figure_s_dc_compiled.pdf
#         output/tables/Table_s_dc_a_marker_dotplot.csv
#         output/tables/Table_s_dc_b_tumor_colocalization_glmm.csv
#         output/tables/Table_s_dc_c_spatial_cells.csv

library(Seurat)
library(ggplot2)
library(patchwork)
library(scattermore)

source("./code/R/00_parameters.R")
source(file.path(PROJECT_DIR, "code", "R", "00_color_palette.R"))
source(file.path(PROJECT_DIR, "code", "R", "00_utils.R"))

DISPLAY_REFERENCE <- "sgNT"
disp <- function(x) sub(paste0("^", REFERENCE_CONDITION), DISPLAY_REFERENCE, x)

FIG_DIR <- file.path(PROJECT_DIR, "output", "figures")
TAB_DIR <- file.path(PROJECT_DIR, "output", "tables")
dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(TAB_DIR, recursive = TRUE, showWarnings = FALSE)
COLOC_DIR <- file.path(FIGDATA_DIR, "20_cell_cell_colocalization")

SEED <- 42

# --- Figure-wide style, as parts 1 and 2 ---------------------------------------
FIG_FONT     <- "Arial"
FIG_TEXT_PT  <- 7     # all text (Arial 7 pt)
FIG_SMALL_PT <- 6     # dense labels (gene names, tile numbers, repelled labels)
FIG_LETTER_PT <- 7    # panel letters (bold)
FIG_TITLE_PT <- 7
FIG_DPI      <- 600
PAGE_WIDTH   <- 7.2
BG_THEMES <- list(white = list(bg = "white", fg = "black"), black = list(bg = "black", fg = "white"))

theme_fig <- function() {
  theme_classic(base_size = FIG_TITLE_PT, base_family = FIG_FONT) +
    theme(axis.line = element_line(linewidth = 0.25, colour = "black"),
          axis.ticks = element_line(linewidth = 0.25, colour = "black"),
          axis.ticks.length = unit(1.5, "pt"),
          axis.text = element_text(size = FIG_TEXT_PT, colour = "black"),
          axis.title = element_text(size = FIG_TITLE_PT, colour = "black"),
          plot.title = element_text(size = FIG_TITLE_PT, colour = "black", hjust = 0.5,
                                    margin = margin(b = 3)),
          plot.title.position = "plot",
          legend.title = element_text(size = FIG_TEXT_PT, colour = "black"),
          legend.text = element_text(size = FIG_TEXT_PT, colour = "black"),
          plot.margin = margin(3, 3, 3, 3))
}

# DC subtypes (Tier1 labels), display names and map colours (saturated so the
# sparse DCs show on both backgrounds)
MAC_TYPES   <- c("DC (Ccr7+)", "cDC1", "pDC")
MAC_DISPLAY <- setNames(c("Ccr7+ DC", "cDC1", "pDC"), MAC_TYPES)
MAC_KEYS    <- setNames(c("Ccr7_DC", "cDC1", "pDC"), MAC_TYPES)  # 20_01 groups
MAC_MAP_COLORS <- setNames(c("#8E24AA", "#D81B60", "#F57C00"), MAC_TYPES)
TUMOR_MAP_COLOR <- "#1565C0"                        # as Figure 7g

# ==============================================================================
# 1. Data
# ==============================================================================
# All cells (fig_cells.rds) and the myeloid Seurat subset (fig_myeloid.rds), from part 0
fig_cells <- readRDS(file.path(FIGDATA_DIR, "fig_cells.rds"))
cells <- data.frame(
  sample    = fig_cells$sample,
  condition = fig_cells$condition,
  celltype  = fig_cells$Tier1_celltype,
  x         = fig_cells$x,
  y         = fig_cells$y,
  row.names = fig_cells$cell
)

# QC-pass DCs (as 21_01) for panel a; log-normalized as in 03_01 (only
# if "data" holds raw counts)
mac_cells <- fig_cells$cell[fig_cells$Tier1_celltype %in% MAC_TYPES &
                              fig_cells$total_counts >= MIN_TOTAL_COUNTS &
                              fig_cells$n_genes_by_counts >= MIN_GENES_DETECTED]
fig_myeloid <- readRDS(file.path(FIGDATA_DIR, "fig_myeloid.rds"))
stopifnot(all(mac_cells %in% colnames(fig_myeloid)))
mac <- subset(fig_myeloid, cells = mac_cells)
panel_genes <- rownames(fig_myeloid)
rm(fig_myeloid, fig_cells); invisible(gc())
if (identical(GetAssayData(mac, assay = "RNA", layer = "data"),
              GetAssayData(mac, assay = "RNA", layer = "counts"))) {
  mac <- NormalizeData(mac, assay = "RNA")
}
cat(sprintf("QC-pass DCs: %d (%s)\n", ncol(mac),
            paste(names(table(droplevels(factor(mac$Tier1_celltype)))), table(droplevels(factor(mac$Tier1_celltype))),
                  sep = " ", collapse = ", ")))

# ==============================================================================
# 2. Figure S-dc a — selected dendritic-cell markers
# ==============================================================================
# Functional categories, in plotting order (left to right); genes not on the
# panel are skipped with a message. Edit by hand.
FSM_CATEGORIES <- list(
  "DC identity"          = c("Itgax", "Flt3", "Zbtb46"),
  "cDC1"                 = c("Xcr1", "Clec9a", "Irf8", "Itgae", "Batf3"),
  "pDC"                  = c("Siglech", "Ccr9", "Bst2", "Tcf4"),
  "Migratory / mregDC"   = c("Ccr7", "Fscn1", "Ccl22", "Ccl17", "Lamp3"),
  "Antigen presentation" = c("Ciita", "Cd40", "Cd80", "Cd86"),
  "Immuno-regulatory"    = c("Cd274", "Pdcd1lg2", "Il4i1", "Ido1"),
  "IL-12 / IL-15"        = c("Il12b", "Ebi3", "Il15", "Il15ra"),
  "IFN response"         = c("Irf7", "Ifit1", "Gbp5", "Irf1")
)
FSM_STRIP_CH <- 14                  # category label line length (characters), labels horizontal
FSM_A_HEIGHT <- 1.75
stopifnot(!anyDuplicated(unlist(FSM_CATEGORIES)))
fsm_missing <- setdiff(unlist(FSM_CATEGORIES), panel_genes)
if (length(fsm_missing)) message("Figure S-dc a: genes not on the panel, skipped: ",
                                 paste(fsm_missing, collapse = ", "))
FSM_CATEGORIES <- Filter(length, lapply(FSM_CATEGORIES, intersect, panel_genes))
fsm_genes <- unlist(FSM_CATEGORIES, use.names = FALSE)
fsm_cat <- setNames(rep(names(FSM_CATEGORIES), lengths(FSM_CATEGORIES)), fsm_genes)

dot_a <- DotPlot(mac, features = fsm_genes, group.by = "Tier1_celltype", assay = "RNA")$data
dot_a$expr_scaled <- ave(dot_a$avg.exp, dot_a$features.plot, FUN = function(x) {
  r <- range(x)
  if (diff(r) == 0) x * 0 else (x - r[1]) / diff(r)
})
dot_a$gene     <- factor(as.character(dot_a$features.plot), levels = fsm_genes)
dot_a$category <- factor(fsm_cat[as.character(dot_a$gene)], levels = names(FSM_CATEGORIES))
dot_a$celltype <- factor(as.character(dot_a$id), levels = rev(MAC_TYPES))

p_a <- ggplot(dot_a, aes(gene, celltype)) +
  geom_point(aes(size = pct.exp, colour = expr_scaled)) +
  facet_grid(. ~ category, scales = "free_x", space = "free_x",
             labeller = labeller(category = label_wrap_gen(FSM_STRIP_CH))) +
  scale_y_discrete(labels = MAC_DISPLAY) +
  scale_size_area(max_size = 2.8, limits = c(0, 100), breaks = c(25, 50, 75), name = "% expressing") +
  scale_colour_gradient(low = "grey85", high = "blue", limits = c(0, 1), breaks = c(0, 0.5, 1),
                        name = "Scaled mean\nexpr.") +
  labs(x = NULL, y = NULL, title = "Selected dendritic-cell markers") +
  theme_fig() +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, face = "italic"),
        panel.grid.major = element_line(colour = "grey92", linewidth = 0.25),
        strip.background = element_blank(),
        strip.text.x = element_text(size = FIG_TEXT_PT, hjust = 0.5, vjust = 0, lineheight = 0.9,
                                    margin = margin(b = 2)),
        strip.clip = "off", panel.spacing.x = unit(2, "pt"),
        legend.key.size = unit(6, "pt"), legend.key.width = unit(5, "pt"),
        plot.margin = margin(10, 3, 3, 3))
save_pdf_png(p_a, file.path(FIG_DIR, "Figure_s_dc_a_marker_dotplot"), width = PAGE_WIDTH, height = FSM_A_HEIGHT)
cat(sprintf("Figure S-dc a: %d genes in %d categories\n", length(fsm_genes), length(FSM_CATEGORIES)))

t_a <- data.frame(category = dot_a$category, gene = dot_a$gene, celltype = as.character(dot_a$id),
                  mean_expr_normalized = dot_a$avg.exp, pct_expressing = dot_a$pct.exp,
                  scaled_mean_expr = dot_a$expr_scaled)
t_a <- t_a[order(match(t_a$gene, fsm_genes), match(t_a$celltype, MAC_TYPES)), ]
t_a$celltype <- unname(MAC_DISPLAY[t_a$celltype])   # display names, as in the figure
write.csv(t_a, file.path(TAB_DIR, "Table_s_dc_a_marker_dotplot.csv"), row.names = FALSE)

# ==============================================================================
# 3. Figure S-dc b — DKO vs WT colocalization of each DC subtype with tumor
# ==============================================================================
FSM_B_WIDTH  <- 5.0
FSM_B_HEIGHT <- 2.2
FSM_TARGET   <- "Tumor"

# P value as a plotmath label: "P = 0.012" or "P = 8.1 x 10^-4"
format_p_math <- function(p, sym = "italic(P)") {
  if (is.na(p)) return(paste0(sym, "~'not available'"))
  if (p >= 0.001) return(sprintf("%s~'='~'%s'", sym, formatC(p, digits = 2, format = "fg")))
  e <- floor(log10(p)); m <- round(p / 10^e, 1)
  if (m >= 10) { m <- m / 10; e <- e + 1 }
  sprintf("%s~'='~%.1f%%*%%10^%d", sym, m, e)
}

coloc_pairs <- read.csv(file.path(COLOC_DIR, "pairwise_colocalization_DKOvsWT.csv"), check.names = FALSE)
coloc_b <- lapply(MAC_TYPES, function(mt) {
  list(samples = subset(read.csv(file.path(COLOC_DIR, MAC_KEYS[[mt]], "focal_target_colocalization_tests.csv")),
                        target == FSM_TARGET),
       glmm = subset(coloc_pairs, focal_key == MAC_KEYS[[mt]] & target_key == FSM_TARGET))
})
names(coloc_b) <- MAC_TYPES
stopifnot(all(sapply(coloc_b, function(x) nrow(x$glmm) == 1)))

b_df <- do.call(rbind, lapply(MAC_TYPES, function(mt)
  transform(coloc_b[[mt]]$samples[, c("sample", "condition", "log2_enrich_vs_random")], celltype = mt)))
b_df$condition <- factor(b_df$condition, levels = c(REFERENCE_CONDITION, TEST_CONDITION))
b_df$celltype  <- factor(b_df$celltype, levels = MAC_TYPES)
y_all <- c(0, b_df$log2_enrich_vs_random)
y_br  <- max(y_all) + 0.10 * diff(range(y_all))
y_lim <- c(min(y_all) - 0.08 * diff(range(y_all)), y_br + 0.15 * diff(range(y_all)))
b_p <- data.frame(celltype = factor(MAC_TYPES, levels = MAC_TYPES), x0 = 1, x1 = 2, y = y_br,
                  label = sapply(MAC_TYPES, function(mt)
                    format_p_math(coloc_b[[mt]]$glmm$sampleGLMM_P_adj_BH, "italic(P)[adj]")))
b_lab <- setNames(paste(MAC_DISPLAY, "– tumor"), MAC_TYPES)

p_b <- ggplot(b_df, aes(condition, log2_enrich_vs_random)) +
  geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.25, colour = "grey60") +
  stat_summary(fun = mean, fun.min = mean, fun.max = mean, geom = "errorbar", width = 0.45,
               linewidth = 0.4, colour = "black") +
  geom_point(aes(fill = condition), shape = 21, size = 1.8, stroke = 0.25, colour = "black",
             position = position_jitter(width = 0.08, height = 0, seed = SEED)) +
  geom_segment(data = b_p, aes(x = x0, xend = x1, y = y, yend = y), inherit.aes = FALSE, linewidth = 0.25) +
  geom_text(data = b_p, aes(x = (x0 + x1) / 2, y = y, label = label), inherit.aes = FALSE,
            parse = TRUE, vjust = -0.5, size = FIG_TEXT_PT / .pt, family = FIG_FONT) +
  facet_wrap(~ celltype, nrow = 1, labeller = as_labeller(b_lab)) +
  scale_fill_manual(values = CONDITION_COLORS, guide = "none") +
  scale_x_discrete(labels = disp) +
  scale_y_continuous(labels = scales::label_number(style_negative = "minus")) +
  coord_cartesian(xlim = c(0.4, 2.6), ylim = y_lim, expand = FALSE) +
  labs(x = NULL, y = "Colocalization score") +
  theme_fig() +
  theme(strip.background = element_blank(),
        strip.text = element_text(size = FIG_TITLE_PT, colour = "black", margin = margin(b = 3)),
        strip.clip = "off",
        panel.spacing.x = unit(8, "pt"),
        plot.margin = margin(14, 3, 3, 3))
save_pdf_png(p_b, file.path(FIG_DIR, "Figure_s_dc_b_tumor_colocalization"),
             width = FSM_B_WIDTH, height = FSM_B_HEIGHT)

t_b <- do.call(rbind, lapply(MAC_TYPES, function(mt) {
  g <- coloc_b[[mt]]$glmm
  data.frame(celltype = MAC_DISPLAY[[mt]], target = g$target,
             model = "sample-level binomial GLMM, random intercept per sample",
             mean_log2_obs_exp_WT = g$mean_log2_enrich_WT, mean_log2_obs_exp_DKO = g$mean_log2_enrich_DKO,
             delta_DKO_minus_WT = g$diff_DKO_minus_WT,
             log_odds_DKO_vs_WT = g$sampleGLMM_log_odds_DKO_vs_WT, se = g$sampleGLMM_se,
             odds_ratio = exp(g$sampleGLMM_log_odds_DKO_vs_WT), P_LRT = g$sampleGLMM_P,
             P_adj_BH = g$sampleGLMM_P_adj_BH, BH_family = g$family,
             n_comparisons_BH = sum(coloc_pairs$family == g$family), singular = g$sampleGLMM_singular,
             n_samples_WT = g$n_samples_WT, n_samples_DKO = g$n_samples_DKO,
             n_cells = sum(coloc_b[[mt]]$samples$n_focal))
}))
write.csv(t_b, file.path(TAB_DIR, "Table_s_dc_b_tumor_colocalization_glmm.csv"), row.names = FALSE)
cat("Figure S-dc b (sample-level GLMM, BH within the myeloid family):\n")
print(t_b[, c("celltype", "delta_DKO_minus_WT", "odds_ratio", "P_LRT", "P_adj_BH", "n_comparisons_BH")],
      row.names = FALSE, digits = 3)

# ==============================================================================
# 4. Figure S-dc c — DC subtypes over tumor, all samples
# ==============================================================================
FSM_C_LABEL_W    <- 0.2     # in, row-label column
FSM_C_TITLE_H    <- 0.2     # in, condition-title row
FSM_C_SCALEBAR_H <- 0.14    # in, scale-bar row
FSM_C_SCALEBAR_UM <- 500
FSM_C_PAD        <- 1.03
FSM_C_DPI        <- 300     # = PNG resolution
FSM_C_PT_TUMOR   <- 1.0     # scattermore point sizes (pixels)
FSM_C_PT_MAC     <- 2.2      # DCs are sparse: larger points (as CD8+ T in Figure 7g)
FSM_C_CELLS_GREY <- c(white = "grey85", black = "grey30")
FSM_C_TITLES <- setNames(c("'sgNT 4T1'",
                           "italic(Mlh1)^'−/−'*','~italic(Msh2)^'−/−'~'4T1'"),
                         c(REFERENCE_CONDITION, TEST_CONDITION))

# Sample order of Figure 7c: by condition, then tumor-cell count (descending)
tumor_n <- tapply(cells$celltype == "Tumor", cells$sample, sum)
fsm_order <- lapply(c(REFERENCE_CONDITION, TEST_CONDITION), function(cond) {
  s <- unique(cells$sample[cells$condition == cond])
  s[order(-tumor_n[s])]
})
names(fsm_order) <- c(REFERENCE_CONDITION, TEST_CONDITION)
FSM_C_SAMPLES <- unlist(fsm_order, use.names = FALSE)
cat("Figure S-dc c sample order:", paste(FSM_C_SAMPLES, collapse = ", "), "\n")

# Centre each tissue on its bounding box; one common square window
for (s in unique(cells$sample)) {
  i <- cells$sample == s
  cells$x[i] <- cells$x[i] - mean(range(cells$x[i]))
  cells$y[i] <- cells$y[i] - mean(range(cells$y[i]))
}
half_span <- FSM_C_PAD * max(abs(c(cells$x, cells$y)))
lims <- c(-half_span, half_span)
fsm_panel_in <- (PAGE_WIDTH - FSM_C_LABEL_W) / length(FSM_C_SAMPLES)
fsm_px <- round(fsm_panel_in * FSM_C_DPI)
FSM_C_HEIGHT <- FSM_C_TITLE_H + length(MAC_TYPES) * fsm_panel_in + FSM_C_SCALEBAR_H
set.seed(SEED)
cells <- cells[sample(nrow(cells)), ]   # shuffled draw order within each layer

fsm_maps <- function(bg) {
  style <- BG_THEMES[[bg]]
  fbg <- theme(plot.background = element_rect(fill = style$bg, colour = NA),
               panel.background = element_rect(fill = style$bg, colour = NA),
               plot.margin = margin(0.5, 0.5, 0.5, 0.5))
  map1 <- function(s, mt) {
    d <- cells[cells$sample == s, ]
    ggplot(d, aes(x, y)) +
      geom_scattermore(colour = FSM_C_CELLS_GREY[[bg]], pointsize = 0.8, pixels = c(fsm_px, fsm_px)) +
      geom_scattermore(data = d[d$celltype == "Tumor", ], colour = TUMOR_MAP_COLOR,
                       pointsize = FSM_C_PT_TUMOR, pixels = c(fsm_px, fsm_px)) +
      geom_scattermore(data = d[d$celltype == mt, ], colour = MAC_MAP_COLORS[[mt]],
                       pointsize = FSM_C_PT_MAC, pixels = c(fsm_px, fsm_px)) +
      coord_fixed(xlim = lims, ylim = lims, expand = FALSE) + theme_void() + fbg
  }
  text1 <- function(label, colour = style$fg, angle = 0) {
    ggplot() +
      annotate("text", x = 0.5, y = 0.5, label = label, colour = colour, angle = angle,
               size = FIG_TEXT_PT / .pt, family = FIG_FONT) +
      coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE) + theme_void() + fbg
  }
  blank <- ggplot() + theme_void() + fbg
  # Same x range as the maps, so the bar's length is in the maps' µm
  scalebar <- ggplot() +
    annotate("segment", x = lims[1] + 0.06 * diff(lims), xend = lims[1] + 0.06 * diff(lims) + FSM_C_SCALEBAR_UM,
             y = 0.7, yend = 0.7, colour = style$fg, linewidth = 0.4, lineend = "butt") +
    annotate("text", x = lims[1] + 0.06 * diff(lims) + FSM_C_SCALEBAR_UM + 0.04 * diff(lims), y = 0.7,
             label = paste(FSM_C_SCALEBAR_UM, "µm"), colour = style$fg, hjust = 0,
             size = FIG_SMALL_PT / .pt, family = FIG_FONT) +
    coord_cartesian(xlim = lims, ylim = c(0, 1), expand = FALSE, clip = "off") + theme_void() + fbg
  tumor_key <- ggplot() +
    annotate("point", x = 0.45, y = 0.7, shape = 15, size = 1.6, colour = TUMOR_MAP_COLOR) +
    annotate("text", x = 0.52, y = 0.7, label = "Tumor", hjust = 0, colour = style$fg,
             size = FIG_SMALL_PT / .pt, family = FIG_FONT) +
    coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE, clip = "off") + theme_void() + fbg
  # Condition titles centred over their columns, with a line underneath
  cond_x <- cumsum(c(0, lengths(fsm_order)))
  titles <- ggplot() +
    annotate("segment", x = cond_x[-length(cond_x)] + 0.08, xend = cond_x[-1] - 0.08,
             y = 0.12, yend = 0.12, colour = style$fg, linewidth = 0.3) +
    annotate("text", x = (cond_x[-length(cond_x)] + cond_x[-1]) / 2, y = 0.55,
             label = unname(FSM_C_TITLES[names(fsm_order)]), parse = TRUE, colour = style$fg,
             size = FIG_TITLE_PT / .pt, family = FIG_FONT) +
    coord_cartesian(xlim = c(0, length(FSM_C_SAMPLES)), ylim = c(0, 1), expand = FALSE, clip = "off") +
    theme_void() + fbg
  grid_cells <- c(
    unlist(lapply(MAC_TYPES, function(mt)
      c(list(text1(MAC_DISPLAY[[mt]], MAC_MAP_COLORS[[mt]], angle = 90)),
        lapply(FSM_C_SAMPLES, map1, mt = mt))), recursive = FALSE),
    list(blank, scalebar), rep(list(blank), length(FSM_C_SAMPLES) - 2), list(tumor_key))
  grid <- wrap_plots(grid_cells, ncol = length(FSM_C_SAMPLES) + 1,
                     widths = c(FSM_C_LABEL_W, rep(fsm_panel_in, length(FSM_C_SAMPLES))),
                     heights = c(rep(fsm_panel_in, length(MAC_TYPES)), FSM_C_SCALEBAR_H))
  top <- blank + titles + plot_layout(widths = c(FSM_C_LABEL_W, fsm_panel_in * length(FSM_C_SAMPLES)))
  (top / grid) +
    plot_layout(heights = c(FSM_C_TITLE_H, length(MAC_TYPES) * fsm_panel_in + FSM_C_SCALEBAR_H)) &
    theme(plot.background = element_rect(fill = style$bg, colour = NA))
}
p_c <- lapply(setNames(names(BG_THEMES), names(BG_THEMES)), fsm_maps)
for (bg in names(BG_THEMES))
  save_pdf_png(p_c[[bg]], file.path(FIG_DIR, paste0("Figure_s_dc_c_tumor_spatial_maps_", bg)),
               width = PAGE_WIDTH, height = FSM_C_HEIGHT)
cat(sprintf("Figure S-dc c: %.2f x %.2f in, maps %.2f in\n", PAGE_WIDTH, FSM_C_HEIGHT, fsm_panel_in))

# Table S-dc c: the plotted DC and tumor cells, coordinates as plotted
# (µm, centred on each tissue's bounding box; window +/- plot_half_span_um)
t_c <- cells[cells$celltype %in% c(MAC_TYPES, "Tumor"), ]
t_c <- data.frame(cell_id = rownames(t_c), sample = t_c$sample, condition = t_c$condition,
                  cell_type = ifelse(t_c$celltype %in% MAC_TYPES, MAC_DISPLAY[t_c$celltype], t_c$celltype),
                  x_um = round(t_c$x, 2), y_um = round(t_c$y, 2),
                  plot_half_span_um = round(half_span, 2))
t_c <- t_c[order(match(t_c$sample, FSM_C_SAMPLES), t_c$cell_type), ]
data.table::fwrite(t_c, file.path(TAB_DIR, "Table_s_dc_c_spatial_cells.csv"))

# ==============================================================================
# 5. Compiled figure — a; b; c (white)
# ==============================================================================
FX_MARGIN <- 0.1
FX_GAP    <- 0.08
fx_boxes <- list(   # letter, plot, x, y (top-left, from page top), w, h
  list("A", p_a, 0, 0, PAGE_WIDTH, FSM_A_HEIGHT),
  list("B", p_b, 0, FSM_A_HEIGHT + FX_GAP, FSM_B_WIDTH, FSM_B_HEIGHT),
  list("C", p_c$white, 0, FSM_A_HEIGHT + FSM_B_HEIGHT + 2 * FX_GAP, PAGE_WIDTH, FSM_C_HEIGHT))
fx_page_w <- PAGE_WIDTH + 2 * FX_MARGIN
fx_page_h <- FSM_A_HEIGHT + FSM_B_HEIGHT + FSM_C_HEIGHT + 2 * FX_GAP + 2 * FX_MARGIN
fx_draw <- function() {
  grid::grid.newpage()
  for (b in fx_boxes) {
    x <- FX_MARGIN + b[[3]]
    y <- fx_page_h - FX_MARGIN - b[[4]]
    vp <- grid::viewport(x = unit(x, "in"), y = unit(y, "in"), width = unit(b[[5]], "in"),
                         height = unit(b[[6]], "in"), just = c("left", "top"))
    print(b[[2]], vp = vp, newpage = FALSE)
    grid::grid.text(b[[1]], x = unit(x + 0.02, "in"), y = unit(y - 0.02, "in"), just = c("left", "top"),
                    gp = grid::gpar(fontfamily = FIG_FONT, fontface = "bold", fontsize = FIG_LETTER_PT))
  }
}
fig_pdf(file.path(FIG_DIR, "Figure_s_dc_compiled.pdf"), width = fx_page_w, height = fx_page_h)
fx_draw(); invisible(dev.off())
png(file.path(FIG_DIR, "Figure_s_dc_compiled.png"), width = fx_page_w, height = fx_page_h,
    units = "in", res = 300, type = "cairo")
fx_draw(); invisible(dev.off())
HIRES_DIR <- file.path(FIG_DIR, "high-res compiled")   # compiled PDFs of all figure scripts
dir.create(HIRES_DIR, recursive = TRUE, showWarnings = FALSE)
fig_pdf(file.path(HIRES_DIR, "Figure_s_dc_compiled.pdf"), width = fx_page_w, height = fx_page_h)
fx_draw(); invisible(dev.off())
cat(sprintf("Compiled Figure S-dc: %.2f x %.2f in\n", fx_page_w, fx_page_h))

writeLines(capture.output(sessionInfo()), file.path(FIG_DIR, "sessionInfo_part4_sup_dc.txt"))
