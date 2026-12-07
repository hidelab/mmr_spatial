# Figures_tables_part1.R
# Publication figures and tables, part 1.
# The reference condition is "WT" in the data and analysis outputs and is shown
# as "sgNT" in the figures (disp(); sample names WT1 -> sgNT1). Tables keep "WT".
# Spatial domains are shown as Tumor Core, Immune Shell, Distal Stroma and Normal
# Mammary (disp_domain(); DOMAIN_NAMES in the data and outputs).
#
# Figure 7 row 1 = 7a | 7b | 7c, one height.
# Figure 7a: immune-cell proportions per sample, DKO vs WT (re-styled from
#   11_01's immune_proportions_boxplot.pdf), y axis in % of immune cells.
#   Brackets mark cell types with a
#   Dirichlet-regression FDR-adjusted P below F7B_SIG_ALPHA; statistics are read
#   from 11_01's outputs, not recomputed.
# Figure 7b: non-immune (epithelial and stromal, incl. tumor) cell-type
#   percentages per sample, DKO vs WT (re-styled from 11_01's
#   epi_fib_proportions_boxplot.pdf; formerly Figure Sc), as 7a. 7a and 7b are one
#   file: panels aligned, same box width, one common y range, one condition key.
# Figure 7c: spatial domains (banksy_domain_name) for every sample. WT samples on
#   the top row, DKO on the bottom; within each row samples are ordered by their
#   number of Tier1 "Tumor" cells (most first). All panels share one µm-per-inch
#   scale, so the single scale bar applies to every panel. Saved with a white and
#   with a black background. (The Tier1 cell-type maps in the same layout,
#   formerly 7a, are Figure Sb in Figures_tables_part2_sup.R.)
# Figure 7 row 2 = (7d over 7g) | (7e over 7f over 7h). (The cell-type composition of the
#   spatial domains, formerly 7d, is Figure Sd in Figures_tables_part2_sup.R.)
# Figure 7d: pathways up in DKO in the Tumor Core, grouped into the three 12_*
#   pathway modules with >= 3 such pathways (re-styled from 12's
#   "Tumor Core_module_up_pathways_barplot"; formerly Figure Sf); each block has
#   a bold group title above the module's common genes. Values read from 12's
#   outputs.
# Figure 7e: UMAPs of QC-pass CD8+ T cells, WT above DKO (condition and
#   cell count under each), coloured by the res 0.5 clustering used downstream
#   (03_01, which numbers the clusters as in the figures): C1 (vivid purple),
#   C2 (dark red), C3 (orange-red), C4 (lemon yellow; mixed); panels 7e-7h list
#   C1, C2, C3 (C4). Key underneath, one cluster per line with its cell count.
# Figure 7f: dot plot of the 03_01 curated markers per CD8+ T cluster (as
#   03_01's dotplot_curated_markers, genes on rows, legend underneath).
# Figure 7h: DKO vs WT colocalization of CD8+ T C1, C2 and C3 with tumor cells,
#   one row of three sub-panels, as 20_01's
#   condition_DKOvsWT_colocalization_Tumor. y = colocalization
#   score: per-sample log2 observed/expected fraction of links to tumor (expected
#   from random cells), bar = condition mean. P_adj = sample-level binomial GLMM (per-sample link
#   counts, offset logit(expected), random intercept per sample, LRT for
#   condition), BH-adjusted across 20_01's pairwise comparisons of the same family
#   (which also includes C4 -> tumor, not shown). One y axis range for all three.
#   20_01's neighbor graph (run 2026-12-02): k-nearest neighbors, k = 30, links <= 30 um.
#   Values read from 20_01's outputs, not recomputed.
# Figure 7g: spatial maps (saved on black and on white), 3 equal rows (CD8+ T C1, C2 and C3, each
#   overlaid on tumor cells) x 7 columns (all samples, in 7c's order, no sample
#   names); one title over the sgNT columns ("sgNT 4T1") and one over the DKO
#   columns ("Mlh1-/-, Msh2-/- 4T1"); one common window as 7c, so the single scale
#   bar applies to every panel; the coloured row labels and the "Tumor" key next
#   to the scale bar are the colour key (tumor blue, clusters as in 7e).
# (The Tumor Core DEG volcano, formerly 7j, is Figure AuxF in figures_auxiliary.R.)
# Figure 7 layout preview: all panels on one page (rows a|b|c, (d over g)|(e over f over h)),
#   assembled from the panel PNGs; Figure7_layout_preview uses the black versions
#   of the spatial panels (7c, 7g), Figure7_layout_preview_white the white ones.
# Object names in the code (F7A_*, f7b_*, F7C_*, F7D_*, f7eh_*, f7i_*, f7j_*, ...)
# keep the panel letters of earlier layouts (old 7a = cell-type maps, now Sb;
# 7b -> 7a; 7j -> 7c; 7c-7d -> 7e-7f; 7e-h -> 7h (C0 dropped); 7i -> 7g;
# 7k -> AuxF); 7d uses content names (F7PW_*). File and table names use the
# current letters.
#
# Input:  (all inputs are read from FIGDATA_DIR = output/R/figure_data, written by
#         Figures_tables_part0_dataprep.R from the files below)
#         output/R/DKO_banksy_merged.rds (Tier1_celltype, sample, condition,
#         "spatial" reduction in µm, centred per sample by 01_01; as part 0's
#         fig_cells.rds and fig_cd8.rds)
#         output/R/11_spatial_dirichlet/{immune,epi_fib}_proportions_per_sample.csv
#         output/R/11_spatial_dirichlet/dirichlet_DKOvsWT_{immune,epi_fib}.csv
#         output/R/03_t_cell_clusters/tcell_cluster_assignments.csv (cells,
#         res 0.5 clusters, UMAP; DKO_CD8T_clusters.rds predates res 0.5)
#         output/R/20_cell_cell_colocalization/CD8T_C{0,1,2,3}/
#           focal_target_colocalization_tests.csv
#         output/R/20_cell_cell_colocalization/pairwise_colocalization_DKOvsWT.csv
#         output/R/12_DE_pathways/Tumor Core/Tumor Core_{diffPathways,pathway_modules,
#           module_summary}.csv
# Output: output/figures/Figure7ab_celltype_proportions.{pdf,png} (7a | 7b in one file)
#         output/figures/Figure7c_spatial_domains_{white,black}.{pdf,png}
#         output/figures/Figure7d_tumor_core_pathway_modules.{pdf,png}
#         output/figures/Figure7e_CD8T_umap.{pdf,png}
#         output/figures/Figure7f_CD8T_curated_markers.{pdf,png}
#         output/figures/Figure7h_CD8T_tumor_colocalization.{pdf,png}
#         output/figures/Figure7g_CD8T_clusters_tumor_spatial_maps_{white,black}.{pdf,png}
#         output/figures/Figure7_layout_preview{,_white}.pdf
#         output/figures/high-res compiled/Figure7_compiled_{white,black}.pdf
#         output/tables/Table7a_immune_proportions_dirichlet.csv
#         output/tables/Table7b_nonimmune_proportions_dirichlet.csv
#         output/tables/Table7c_spatial_cells.csv (coordinates, cell type, domain, CD8+ T subtype)
#         output/tables/Table7d_tumor_core_pathways{,_full}.csv
#         output/tables/Table7h_tumor_colocalization_glmm.csv

library(Seurat)
library(ggplot2)
library(patchwork)
library(scattermore)

source("./code/R/00_parameters.R")
source(file.path(PROJECT_DIR, "code", "R", "00_color_palette.R"))
source(file.path(PROJECT_DIR, "code", "R", "00_utils.R"))

# Display name of the reference condition in figures: "WT" in the data and the
# analysis outputs, shown as "sgNT" (also in sample names, WT1 -> sgNT1)
DISPLAY_REFERENCE <- "sgNT"
disp <- function(x) sub(paste0("^", REFERENCE_CONDITION), DISPLAY_REFERENCE, x)
# Display names of the spatial domains (DOMAIN_NAMES in the data and outputs)
DOMAIN_DISPLAY <- c("Tumor Core" = "Tumor Core", "Immune Engulfing" = "Immune Shell",
                    "Stroma" = "Stroma", "Mammary Glands" = "Normal Mammary")
stopifnot(setequal(names(DOMAIN_DISPLAY), DOMAIN_NAMES))
disp_domain <- function(x) unname(ifelse(x %in% names(DOMAIN_DISPLAY), DOMAIN_DISPLAY[x], x))
# Display names of cell types in figures and tables (data labels unchanged)
CELLTYPE_DISPLAY <- c("Macrophage (Cxcl16+)" = "Mac01 (FcR+, ISG+)",
                      "Macrophage (Arg1+)"   = "Mac02 (Arg1+, Mmp9+)",
                      "Macrophage (Mrc1+)"   = "Mac03 (Mrc1+, Ccl8+)")
disp_celltype <- function(x) unname(ifelse(x %in% names(CELLTYPE_DISPLAY), CELLTYPE_DISPLAY[x], x))

FIG_DIR <- file.path(PROJECT_DIR, "output", "figures")
TAB_DIR <- file.path(PROJECT_DIR, "output", "tables")
dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(TAB_DIR, recursive = TRUE, showWarnings = FALSE)

SEED <- 42

# --- Figure-wide style (Nature / Cell) ----------------------------------------
FIG_FONT     <- "Arial"
FIG_TEXT_PT  <- 7     # all text (Arial 7 pt)
FIG_SMALL_PT <- 6     # dense labels (gene names, tile numbers, repelled labels)
FIG_LETTER_PT <- 7    # panel letters (bold)
FIG_TITLE_PT <- 7     # panel titles, legend title
FIG_DPI      <- 600   # raster resolution of the point layers in the PDF
F7_PAGE_MM   <- c(w = 180, h = 200)   # compiled Figure 7 page (mm)
F7_SIDE_MARGIN <- 0.02                # in, left / right page margin
PAGE_WIDTH   <- F7_PAGE_MM[["w"]] / 25.4 - 2 * F7_SIDE_MARGIN   # in, figure width (179 mm)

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

BG_THEMES <- list(
  white = list(bg = "white", fg = "black"),
  black = list(bg = "black", fg = "white")
)

# ==============================================================================
# 1. Data
# ==============================================================================
# All cells (fig_cells.rds) and the CD8+ T Seurat subset (fig_cd8.rds), from part 0
fig_cells <- readRDS(file.path(FIGDATA_DIR, "fig_cells.rds"))

cells <- data.frame(
  sample    = fig_cells$sample,
  condition = fig_cells$condition,
  celltype  = factor(fig_cells$Tier1_celltype, levels = TIER1_ORDER),
  domain    = factor(fig_cells$banksy_domain_name, levels = DOMAIN_ORDER),
  x         = fig_cells$x,
  y         = fig_cells$y,
  row.names = fig_cells$cell
)
stopifnot(!anyNA(cells$celltype), !anyNA(cells$domain))

# CD8+ T subset for 7e/7f: the QC-pass cells and res 0.5 clusters from 03_01
TCELL_RES_COL <- "tcell_clust_res.0.5"
tc_assign <- read.csv(file.path(FIGDATA_DIR, "03_t_cell_clusters",
                                "tcell_cluster_assignments.csv"), check.names = FALSE)
# 03_01's res 0.5 clusters are numbered as in the figures (C1-C4)
tc_assign$cluster <- factor(paste0("C", tc_assign[[TCELL_RES_COL]]), levels = paste0("C", 1:4))
stopifnot(!anyNA(tc_assign$cluster))

fig_cd8 <- readRDS(file.path(FIGDATA_DIR, "fig_cd8.rds"))
stopifnot(all(tc_assign$cell %in% colnames(fig_cd8)))
tcell <- subset(fig_cd8, cells = tc_assign$cell)
rm(fig_cd8, fig_cells); invisible(gc())
# Same normalization rule as 03_01: log-normalize only if "data" is raw counts
if (identical(GetAssayData(tcell, assay = "RNA", layer = "data"),
              GetAssayData(tcell, assay = "RNA", layer = "counts"))) {
  tcell <- NormalizeData(tcell, assay = "RNA")
}
tcell$cluster <- tc_assign$cluster[match(colnames(tcell), tc_assign$cell)]

# ==============================================================================
# 2. Spatial-map layout shared by Figure 7c (domains) and 7g (CD8+ T clusters);
#    the Tier1 cell-type maps in this layout are Figure Sb (part 2)
# ==============================================================================
F7A_NCOL        <- 4      # panels per row (max samples per condition)
F7A_MAPS_W      <- 3.45   # in, 2 x 4 grid of maps (7c)
F7A_LEGEND_W    <- 1.05   # in, legend column right of the maps (legend_side = "right")
F7A_PTSIZE      <- 1.6    # scattermore point size (pixels at FIG_DPI)
F7A_SCALEBAR_UM <- 500
F7A_PAD         <- 1.03   # margin around the largest tissue

# Sample order: by condition (WT row, DKO row), then tumor-cell count, descending
tumor_n <- tapply(cells$celltype == "Tumor", cells$sample, sum)
f7a_order <- lapply(c(REFERENCE_CONDITION, TEST_CONDITION), function(cond) {
  s <- unique(cells$sample[cells$condition == cond])
  s[order(-tumor_n[s])]
})
names(f7a_order) <- c(REFERENCE_CONDITION, TEST_CONDITION)
stopifnot(all(lengths(f7a_order) <= F7A_NCOL),
          sum(F7A_NCOL - lengths(f7a_order)) >= 1)   # need one free slot for the scale bar

cat("Spatial-map sample order (tumor cells):\n")
for (cond in names(f7a_order))
  cat(sprintf("  %-4s %s\n", cond,
              paste(sprintf("%s (%d)", f7a_order[[cond]], tumor_n[f7a_order[[cond]]]),
                    collapse = ", ")))

# Centre each tissue on its bounding box; one common square window for all panels
for (s in unique(cells$sample)) {
  i <- cells$sample == s
  cells$x[i] <- cells$x[i] - mean(range(cells$x[i]))
  cells$y[i] <- cells$y[i] - mean(range(cells$y[i]))
}
half_span <- F7A_PAD * max(abs(c(cells$x, cells$y)))
lims <- c(-half_span, half_span)

panel_in <- F7A_MAPS_W / F7A_NCOL
panel_px <- round(panel_in * FIG_DPI)
F7A_MAPS_H   <- 2 * (panel_in + 0.13)   # two rows of square panels + titles
F7A_LEGEND_H <- 0.62
F7_ROW1_H    <- F7A_MAPS_H              # in, row 1 (7a | 7b | 7c) height; 7c's legend sits in an empty map slot

# Shuffle draw order so no cell type is systematically hidden under another
set.seed(SEED)
cells <- cells[sample(nrow(cells)), ]

# One sample panel, points coloured by column `var` of `cells` (Tier1 cell types,
# or 7c spatial domains); `colors` is a named palette in legend order
# key = TRUE: the colour key is drawn inside this (empty) panel, above the scale bar
# ylim: vertical window (default the common square window; f7a_figure(crop_rows =
# TRUE) trims it per row, same µm per inch); y_shift: added to the tissue's y
f7a_panel <- function(s, style, scale_bar = FALSE, var = "celltype",
                      colors = TIER1_COLORS[TIER1_ORDER], legend_title = "Cell type", key = FALSE,
                      ylim = lims, y_shift = 0) {
  d <- if (is.na(s)) cells[0, ] else cells[cells$sample == s, ]
  d$y <- d$y + y_shift
  d$group <- d[[var]]
  p <- ggplot(d, aes(x, y)) +
    geom_scattermore(aes(colour = group), pointsize = F7A_PTSIZE,
                     pixels = c(panel_px, panel_px), interpolate = FALSE) +
    # Invisible layer that carries the legend (scattermore draws no keys)
    geom_point(data = data.frame(x = NA_real_, y = NA_real_,
                                 group = factor(names(colors), levels = names(colors))),
               aes(colour = group), na.rm = TRUE) +
    scale_colour_manual(values = colors, limits = names(colors), drop = FALSE,
                        labels = if (var == "domain") disp_domain else waiver(),
                        name = legend_title) +
    coord_fixed(xlim = lims, ylim = ylim, expand = FALSE) +
    labs(title = if (is.na(s)) " " else disp(s)) +
    theme_void(base_family = FIG_FONT) +
    theme(plot.title = element_text(size = FIG_TITLE_PT, colour = style$fg, hjust = 0.5,
                                    margin = margin(b = 2)),
          plot.background = element_rect(fill = style$bg, colour = NA),
          panel.background = element_rect(fill = style$bg, colour = NA),
          plot.margin = margin(1, 1, 1, 1))
  span <- diff(lims)
  if (key) {
    # One dot + label per group, top-left down; the scale bar goes to the bottom
    ky <- ylim[2] - (0.04 + 0.17 * (seq_along(colors) - 1)) * span
    labs_k <- if (var == "domain") disp_domain(names(colors)) else names(colors)
    p <- p +
      annotate("point", x = lims[1] + 0.02 * span, y = ky, colour = unname(colors), size = 1.8) +
      annotate("text", x = lims[1] + 0.08 * span, y = ky, label = labs_k, hjust = 0, vjust = 0.5,
               size = FIG_TEXT_PT / .pt, colour = style$fg, family = FIG_FONT) +
      coord_fixed(xlim = lims, ylim = ylim, expand = FALSE, clip = "off")   # long labels may pass the edge
  }
  if (scale_bar && key) {
    # Under the key, at the left edge; label to the right of the bar
    sb_y <- ylim[1] + 0.2 * span
    sb_x <- lims[1] + 0.02 * span
    p <- p +
      annotate("segment", x = sb_x, xend = sb_x + F7A_SCALEBAR_UM,
               y = sb_y, yend = sb_y, colour = style$fg, linewidth = 0.5, lineend = "butt") +
      annotate("text", x = sb_x + F7A_SCALEBAR_UM + 0.04 * span, y = sb_y,
               label = paste0(F7A_SCALEBAR_UM, " µm"), hjust = 0, vjust = 0.5,
               size = FIG_TEXT_PT / .pt, colour = style$fg, family = FIG_FONT)
  } else if (scale_bar) {
    # Centred in the panel; label above the bar
    p <- p +
      annotate("segment", x = -F7A_SCALEBAR_UM / 2, xend = F7A_SCALEBAR_UM / 2,
               y = 0, yend = 0, colour = style$fg, linewidth = 0.5, lineend = "butt") +
      annotate("text", x = 0, y = 0.07 * span,
               label = paste0(F7A_SCALEBAR_UM, " µm"), hjust = 0.5, vjust = 0,
               size = FIG_TEXT_PT / .pt, colour = style$fg, family = FIG_FONT)
  }
  p
}

# Legend either in a column right of the maps (legend_w, one column), in rows
# under them (legend_h, legend_ncol columns), or ("slot") drawn in the empty map
# slot with the scale bar.
# crop_rows = TRUE (f7a_crop): every tissue is moved to the top of its window and
# each row's window ends under its tallest tissue (same µm per inch, so the scale
# bar still applies); the figure is then f7a_crop$height tall instead of
# F7A_MAPS_H. The key / scale-bar slot keeps the full window height of its row.
F7A_TITLE_H <- 0.14                       # in, sample-name line above each row
f7a_crop <- local({
  gap  <- (F7A_PAD - 1) * half_span       # margin above each tissue (µm)
  top  <- half_span - gap
  ymax <- tapply(cells$y, cells$sample, max)
  ht   <- tapply(cells$y, cells$sample, function(y) diff(range(y)))
  row_bottom <- sapply(f7a_order, function(s) top - max(ht[s]) - gap)
  list(shift = top - ymax,                # per sample
       ylim = lapply(row_bottom, function(b) c(b, half_span)),   # per row
       row_in = panel_in * (half_span - row_bottom) / (2 * half_span),
       height = sum(panel_in * (half_span - row_bottom) / (2 * half_span)) +
         length(f7a_order) * F7A_TITLE_H)
})
f7a_figure <- function(style, var = "celltype", colors = TIER1_COLORS[TIER1_ORDER],
                       legend_title = "Cell type", legend_side = "right",
                       legend_w = F7A_LEGEND_W, legend_ncol = 4, legend_h = F7A_LEGEND_H,
                       crop_rows = FALSE) {
  slots <- unlist(lapply(f7a_order, function(s) c(s, rep(NA, F7A_NCOL - length(s)))))
  slot_ylim  <- if (crop_rows) rep(f7a_crop$ylim, each = F7A_NCOL) else rep(list(lims), length(slots))
  slot_shift <- if (crop_rows) ifelse(is.na(slots), 0, f7a_crop$shift[slots]) else rep(0, length(slots))
  # The scale bar goes in the first empty slot (same coordinates as the maps),
  # so it never overlaps tissue
  sb_slot <- which(is.na(slots))[1]
  panels <- lapply(seq_along(slots), function(k)
    f7a_panel(slots[k], style, scale_bar = isTRUE(k == sb_slot), var = var,
              colors = colors, legend_title = legend_title,
              key = legend_side == "slot" && isTRUE(k == sb_slot), ylim = slot_ylim[[k]],
              y_shift = slot_shift[k]))
  maps <- wrap_plots(panels, ncol = F7A_NCOL,
                     heights = if (crop_rows) f7a_crop$row_in else NULL)
  if (legend_side == "slot")
    return(maps & theme(legend.position = "none",
                        plot.background = element_rect(fill = style$bg, colour = NA)))
  layout <- if (legend_side == "right") {
    (maps | guide_area()) + plot_layout(guides = "collect", widths = c(F7A_MAPS_W, legend_w))
  } else {
    (maps / guide_area()) + plot_layout(guides = "collect", heights = c(F7A_MAPS_H, legend_h))
  }
  layout &
    guides(colour = guide_legend(ncol = if (legend_side == "right") 1 else legend_ncol,
                                 byrow = FALSE, override.aes = list(size = 1.8))) &
    theme(legend.position = legend_side,
          legend.title = element_text(size = FIG_TITLE_PT, colour = style$fg,
                                      family = FIG_FONT),
          legend.title.position = "top",
          legend.text = element_text(size = FIG_TEXT_PT, colour = style$fg,
                                     family = FIG_FONT, margin = margin(l = 1)),
          legend.key.size = unit(7, "pt"),
          legend.key.spacing.x = unit(4, "pt"),
          legend.key.spacing.y = unit(0, "pt"),
          legend.background = element_rect(fill = style$bg, colour = NA),
          legend.key = element_rect(fill = style$bg, colour = NA),
          legend.margin = margin(0, 0, 0, 0),
          plot.background = element_rect(fill = style$bg, colour = NA))
}

# ==============================================================================
# 3. Figures 7a, 7b — immune and non-immune cell-type proportions, DKO vs WT
# ==============================================================================
# Row 1 = 7a | 7b | 7c (maps, F7A_MAPS_W wide), all F7_ROW1_H tall. 7a and 7b are
# drawn as one file: panels aligned top and bottom, panel widths proportional to
# their number of cell types (same box width), one common y range
F7B_SIG_ALPHA <- 0.05    # bracket shown when Dirichlet FDR-adjusted P < this
F7B_DODGE     <- 0.75
F7B_HEIGHT    <- F7_ROW1_H
F7B_WIDTH     <- PAGE_WIDTH - F7A_MAPS_W - 0.05   # in, 7a + 7b
F7B_B_X       <- 0.575   # letter b: just left of 7b's y-axis title, fraction of the 7a+7b file's width

DIRICHLET_DIR <- file.path(FIGDATA_DIR, "11_spatial_dirichlet")

# Per-sample proportions and 11_01's Dirichlet statistics for one cell-type group
read_dirichlet <- function(set, celltypes) {
  prop <- read.csv(file.path(DIRICHLET_DIR, paste0(set, "_proportions_per_sample.csv")),
                   check.names = FALSE)
  stat <- read.csv(file.path(DIRICHLET_DIR, paste0("dirichlet_DKOvsWT_", set, ".csv")),
                   check.names = FALSE)
  prop$celltype  <- factor(prop$celltype, levels = celltypes)
  prop$condition <- factor(prop$condition, levels = c(REFERENCE_CONDITION, TEST_CONDITION))
  stopifnot(!anyNA(prop$celltype), setequal(stat$celltype, celltypes))
  list(prop = prop, stat = stat)
}
imm <- read_dirichlet("immune", IMMUNE_CELLTYPES)
nonimm <- read_dirichlet("epi_fib", EPITHELIAL_STROMAL_CELLTYPES)

star_label <- function(p) ifelse(p < 0.001, "***", ifelse(p < 0.01, "**", "*"))

# One bracket per significant cell type, spanning its WT and DKO boxes
f7b_brackets <- function(d) {
  y_top <- tapply(d$prop$proportion, d$prop$celltype, max)
  sig <- d$stat[d$stat$p.adj < F7B_SIG_ALPHA, c("celltype", "p.adj")]
  sig$x     <- match(sig$celltype, levels(d$prop$celltype))
  sig$y     <- y_top[sig$celltype] + 0.03 * max(d$prop$proportion)
  sig$tick  <- rep(0.015 * max(d$prop$proportion), nrow(sig))
  sig$label <- star_label(sig$p.adj)
  sig$x0    <- sig$x - F7B_DODGE / 4
  sig$x1    <- sig$x + F7B_DODGE / 4
  sig
}

# legend = FALSE drops the condition key (7b: next to 7a's key, and its top
# right corner is taken by the tumor boxes)
f7b_figure <- function(d, ylab, legend = TRUE, ylim = c(0, NA), style = BG_THEMES$white) {
  sig <- f7b_brackets(d)
  ggplot(d$prop, aes(celltype, proportion, fill = condition)) +
    geom_boxplot(position = position_dodge(F7B_DODGE), width = 0.6, outliers = FALSE,
                 linewidth = 0.25, colour = style$fg, alpha = 0.85) +
    geom_point(aes(group = condition), position = position_dodge(F7B_DODGE),
               shape = 21, size = 0.9, stroke = 0.2, colour = style$fg,
               show.legend = FALSE) +
    geom_segment(data = sig, aes(x = x0, xend = x1, y = y, yend = y),
                 inherit.aes = FALSE, linewidth = 0.25, colour = style$fg) +
    geom_segment(data = rbind(transform(sig, xt = x0), transform(sig, xt = x1)),
                 aes(x = xt, xend = xt, y = y, yend = y - tick),
                 inherit.aes = FALSE, linewidth = 0.25, colour = style$fg) +
    geom_text(data = sig, aes(x = x, y = y, label = label), inherit.aes = FALSE,
              vjust = 0.2, size = FIG_TITLE_PT / .pt, colour = style$fg, family = FIG_FONT) +
    scale_fill_manual(values = CONDITION_COLORS, name = NULL, labels = disp) +
    scale_x_discrete(labels = disp_celltype) +
    scale_y_continuous(labels = scales::label_number(scale = 100), limits = ylim,
                       expand = expansion(mult = c(0.02, 0.08))) +
    labs(x = NULL, y = ylab) +
    theme_classic(base_size = FIG_TITLE_PT, base_family = FIG_FONT) +
    theme(axis.line = element_line(linewidth = 0.25, colour = style$fg),
          axis.ticks = element_line(linewidth = 0.25, colour = style$fg),
          axis.ticks.length = unit(1.5, "pt"),
          axis.text = element_text(size = FIG_TEXT_PT, colour = style$fg),
          axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
          axis.title = element_text(size = FIG_TITLE_PT, colour = style$fg),
          legend.position = if (legend) "inside" else "none",
          legend.position.inside = c(1, 1),
          legend.justification = c(1, 1),
          legend.direction = "horizontal",
          legend.text = element_text(size = FIG_TEXT_PT, colour = style$fg),
          legend.key.size = unit(7, "pt"),
          legend.background = element_rect(fill = NA, colour = NA),
          legend.key = element_rect(fill = NA, colour = NA),
          panel.background = element_rect(fill = style$bg, colour = NA),
          plot.background = element_rect(fill = style$bg, colour = NA),
          plot.margin = margin(1, 4, 2, 4))    # the panel letter sits inside the top-left corner
}

# Table 7a / 7b: Dirichlet-regression statistics behind the panel, in figure order.
# 11_01 fits the "common" parametrization, so each coefficient is the DKO-vs-WT
# change in log(alpha_k), not in the proportion; its sign does not give the
# direction of the proportion change (11_01's "direction" column assumes it does).
# Direction here is taken from the observed mean proportions instead.
f7b_table <- function(d) {
  ct <- levels(d$prop$celltype)
  mean_prop <- tapply(d$prop$proportion, list(d$prop$celltype, d$prop$condition), mean)
  st <- d$stat[match(ct, d$stat$celltype), ]
  t <- data.frame(
    cell_type        = disp_celltype(ct),
    mean_prop_WT     = mean_prop[ct, REFERENCE_CONDITION],
    mean_prop_DKO    = mean_prop[ct, TEST_CONDITION],
    coef_log_alpha   = st$estimate,
    P                = st$pval,
    P_adj_BH         = st$p.adj,
    direction        = ifelse(mean_prop[ct, TEST_CONDITION] > mean_prop[ct, REFERENCE_CONDITION],
                              paste("Higher in", TEST_CONDITION), paste("Lower in", TEST_CONDITION)),
    significant      = st$p.adj < F7B_SIG_ALPHA
  )
  names(t)[2:3] <- paste0("mean_prop_", c(REFERENCE_CONDITION, TEST_CONDITION))
  t
}

for (pn in c("a", "b")) {
  d <- list(a = imm, b = nonimm)[[pn]]
  cat(sprintf("Figure 7%s brackets (Dirichlet FDR-adjusted P):\n", pn))
  print(f7b_brackets(d)[, c("celltype", "p.adj", "label")], row.names = FALSE)
}
# Common y range: up to the highest point or bracket of either panel
f7b_ylim <- c(0, max(c(imm$prop$proportion, nonimm$prop$proportion,
                       f7b_brackets(imm)$y, f7b_brackets(nonimm)$y)))
f7ab <- f7b_figure(imm, "Immune cells (%)", ylim = f7b_ylim) +
  f7b_figure(nonimm, "Non-immune cells (%)", legend = FALSE, ylim = f7b_ylim) +
  plot_layout(widths = c(length(IMMUNE_CELLTYPES), length(EPITHELIAL_STROMAL_CELLTYPES)))
save_pdf_png(f7ab, file.path(FIG_DIR, "Figure7ab_celltype_proportions"),
             width = F7B_WIDTH, height = F7B_HEIGHT)
write.csv(f7b_table(imm), file.path(TAB_DIR, "Table7a_immune_proportions_dirichlet.csv"),
          row.names = FALSE)
write.csv(f7b_table(nonimm), file.path(TAB_DIR, "Table7b_nonimmune_proportions_dirichlet.csv"),
          row.names = FALSE)
cat(sprintf("Figures 7a, 7b: %.2f x %.2f in together, y 0-%.0f%%, saved to %s\n", F7B_WIDTH,
            F7B_HEIGHT, 100 * f7b_ylim[2], FIG_DIR))

# ==============================================================================
# 4. Figure 7c — spatial domain maps (shared map layout, legend underneath)
# ==============================================================================
f7j_height <- f7a_crop$height   # rows cropped to their tissues; top of row 1 (A | B set its height)
f7c_maps <- list()   # kept for the high-resolution compiled figure (section 11)
for (bg in names(BG_THEMES)) {
  f7c_maps[[bg]] <- f7a_figure(BG_THEMES[[bg]], var = "domain", colors = DOMAIN_COLORS[DOMAIN_ORDER],
                               legend_title = "Spatial domain", legend_side = "slot",
                               crop_rows = TRUE)
  save_pdf_png(f7c_maps[[bg]], file.path(FIG_DIR, paste0("Figure7c_spatial_domains_", bg)),
               width = F7A_MAPS_W, height = f7j_height)
}
cat(sprintf("Figure 7c: %.1f x %.2f in\n", F7A_MAPS_W, f7j_height))

# Table 7c: one row per cell, everything needed to redraw the spatial maps (7c, 7g)
#   x_um, y_um     coordinates as plotted in 7g (µm, centred on each tissue's bounding box)
#   cell_type      Tier1 cell type, display name as in the figure
#   spatial_domain merged BANKSY domain, display name as in the figure
#   CD8T_subtype   figure label (C1-C4) of the QC-pass CD8+ T cells, with a marker to
#                  tell the clusters apart (table only); empty otherwise
# Rows in figure panel order (7c), then in plotting order (later rows drawn on top).
T7C_SUBTYPE <- c(C1 = "C1 (Mki67+)", C2 = "C2 (Klrk1+)", C3 = "C3 (Prf1+)", C4 = "C4 (Mixed)")
t7c_slots <- unlist(f7a_order, use.names = FALSE)
t7c <- data.frame(
  cell_id        = rownames(cells),
  sample         = cells$sample,
  condition      = cells$condition,
  x_um           = round(cells$x, 2),
  y_um           = round(cells$y, 2),
  cell_type      = disp_celltype(as.character(cells$celltype)),
  spatial_domain = disp_domain(as.character(cells$domain)),
  CD8T_subtype   = unname(T7C_SUBTYPE[as.character(tc_assign$cluster[match(rownames(cells),
                                                                            tc_assign$cell)])])
)
t7c <- t7c[order(match(t7c$sample, t7c_slots), seq_len(nrow(t7c))), ]
stopifnot(!anyNA(t7c[, setdiff(names(t7c), "CD8T_subtype")]),
          sum(!is.na(t7c$CD8T_subtype)) == nrow(tc_assign))
data.table::fwrite(t7c, file.path(TAB_DIR, "Table7c_spatial_cells.csv"), na = "")
cat(sprintf("Table 7c: %d cells, %d CD8+ T with a subtype\n", nrow(t7c), sum(!is.na(t7c$CD8T_subtype))))


# ==============================================================================
# 5. Figure 7d — Tumor Core pathways up in DKO, grouped by pathway module
#    (formerly Figure Sf)
# ==============================================================================
# Module id (12_* "_pathway_modules.csv") -> group title, in plotting order
F7PW_GROUPS <- c("6"  = "Killer cell-mediated cytotoxicity",
                 "8"  = "T cell activation",
                 "14" = "IL2/IL15 signaling")
F7PW_DOMAIN     <- "3"                   # Tumor Core (DOMAIN_NAMES)
# Row 2 = left column 7d over 7g (spatial maps) | right column 7e (UMAP) over 7f
# (curated markers) over 7h (colocalization). The right column sets the height;
# 7d takes what the maps leave of it.
F7_RIGHT_W      <- 2.8                   # in, right column (7e, 7f, 7h)
F7_E_H          <- 1.3                   # in, 7e height
F7_F_H          <- 2.9                   # in, 7f height
F7_H_H          <- 1.5                   # in, 7h height
F7_RIGHT_H      <- F7_E_H + F7_F_H + F7_H_H + 2 * 0.05   # in, row 2 height
F7PW_WIDTH      <- PAGE_WIDTH - F7_RIGHT_W - 0.05   # in, 7d and 7g, left of the column
# 7g map geometry (used in section 8)
F7I_SAMPLES     <- unlist(f7a_order, use.names = FALSE)
F7I_CLUSTERS    <- c("C1", "C2", "C3")
F7I_ROWS        <- paste("CD8+ T", F7I_CLUSTERS)   # each cluster row overlaid on tumor
F7I_LABEL_W     <- 0.2   # in, row-label column
F7I_TITLE_H     <- 0.2   # in, condition-title row
F7I_SCALEBAR_H  <- 0.14  # in, scale-bar row
F7I_GAP_IN      <- 0.04  # in, space between neighbouring tissues
F7I_MAPS_W      <- F7PW_WIDTH - F7I_LABEL_W   # in, all map columns; under 7d
F7I_WIDTH       <- F7I_LABEL_W + F7I_MAPS_W
f7i_halfw <- tapply(abs(cells$x), cells$sample, max)[F7I_SAMPLES]   # µm, per sample
f7i_halfh <- max(abs(cells$y[cells$sample %in% F7I_SAMPLES]))       # µm, tallest tissue
f7i_in_per_um <- (F7I_MAPS_W - length(F7I_SAMPLES) * F7I_GAP_IN) / sum(2 * f7i_halfw)
f7i_pad_um <- F7I_GAP_IN / 2 / f7i_in_per_um                        # half a gap, in µm
f7i_xlim  <- lapply(f7i_halfw + f7i_pad_um, function(h) c(-h, h))   # per sample
f7i_ylim  <- c(-1, 1) * (f7i_halfh + f7i_pad_um)
f7i_col_in <- 2 * (f7i_halfw + f7i_pad_um) * f7i_in_per_um          # in, column widths (sum F7I_MAPS_W)
F7I_ROW_IN <- diff(f7i_ylim) * f7i_in_per_um                        # in, map row height
f7i_height <- F7I_TITLE_H + length(F7I_ROWS) * F7I_ROW_IN + F7I_SCALEBAR_H

F7PW_HEIGHT     <- F7_RIGHT_H - 0.05 - f7i_height  # in, 7d: the left column ends with 7h
F7PW_NAME_CHARS <- 60                    # pathway-name line length (all names fit one line)
F7PW_CUT_CHARS  <- 44                    # where the one very long KEGG name is cut
F7PW_BOX_W      <- 1.75                  # in, group title + common-genes box column
F7PW_BAR_W      <- 0.5                   # in, bar panel

PATH_DIR <- file.path(FIGDATA_DIR, "12_DE_pathways", "Tumor Core")
pw  <- read.csv(file.path(PATH_DIR, "Tumor Core_diffPathways.csv"), row.names = 1)
pwm <- read.csv(file.path(PATH_DIR, "Tumor Core_pathway_modules.csv"))
pws <- read.csv(file.path(PATH_DIR, "Tumor Core_module_summary.csv"))
pw$module <- pwm$module[match(pw$standard_name, pwm$standard_name)]

# Same selection as 12_pathway_activity.R: significant (adj.P.Val < FDR_THRESHOLD),
# up in DKO, in modules with >= 3 such pathways
pw_up <- pw[!is.na(pw$adj.P.Val) & pw$adj.P.Val < FDR_THRESHOLD & pw$logFC > 0, ]
n_mod <- table(pw_up$module)
pw_up <- pw_up[pw_up$module %in% names(n_mod)[n_mod >= 3], ]
stopifnot(setequal(unique(pw_up$module), as.integer(names(F7PW_GROUPS))))
pw_up$neg_log_p <- -log10(pw_up$P.Value)

# Pathway label: name without its database prefix, on one line (the database is
# kept in Table 7d).
# The one very long KEGG name loses its boilerplate prefix and is cut at a step.
pw_up$name <- sub("^\\([^)]*\\) ", "", pw_up$display_name)
pw_up$name <- sub("Pathway Definition from KEGG: ", "", pw_up$name, fixed = TRUE)
long <- nchar(pw_up$name) > F7PW_NAME_CHARS
pw_up$name[long] <- paste0(sub(" -> [^>]*$", "", substr(pw_up$name[long], 1, F7PW_CUT_CHARS)),
                           " -> \u2026")
wrap_name <- function(x) {
  w <- strsplit(x, " ")[[1]]
  paste(vapply(split(w, wrap_word_lines(w, F7PW_NAME_CHARS)), paste, character(1), collapse = " "),
        collapse = "<br>")
}
pw_up$label <- vapply(pw_up$name, wrap_name, character(1))

pw_x_max <- max(pw_up$neg_log_p) * 1.05

# Bars of one group (its title is over its common-genes box)
f7pw_bars <- function(mod, last = FALSE) {
  d <- pw_up[pw_up$module == as.integer(mod), ]
  d <- d[order(d$neg_log_p), ]
  d$label <- factor(d$label, levels = d$label)
  ggplot(d, aes(neg_log_p, label)) +
    geom_col(width = 0.7, fill = CONDITION_COLORS[[TEST_CONDITION]]) +
    scale_x_continuous(limits = c(0, pw_x_max), expand = expansion(mult = c(0, 0))) +
    labs(y = NULL, x = if (last) expression(-log[10]~italic(P)) else NULL) +
    theme_fig() +
    theme(axis.text.y = ggtext::element_markdown(size = FIG_SMALL_PT, hjust = 1,
                                                 lineheight = 1.05),
          axis.ticks.y = element_blank(),
          axis.text.x = if (last) element_text(size = FIG_TEXT_PT) else element_blank(),
          axis.ticks.x = if (last) element_line(linewidth = 0.25) else element_blank(),
          plot.margin = margin(1, 2, if (last) 1 else 3, 2))
}

# The group's title over its common genes (12_* module core genes) in a box, right
# of its bars. Drawn in the panel (not as a plot title) so the bar panels keep
# their full height; title_npc = the title's share of the panel (panel height
# estimated from the group's number of pathways).
f7pw_genes <- function(mod, share) {
  genes <- strsplit(pws$core_genes[pws$module == as.integer(mod)], ";")[[1]]
  title_npc <- 0.14 / ((F7PW_HEIGHT - 0.45) * share)
  ggplot() +
    annotate("text", x = 0, y = 1, label = F7PW_GROUPS[[mod]], hjust = 0, vjust = 1,
             fontface = "bold", size = FIG_TEXT_PT / .pt, family = FIG_FONT) +
    ggtext::geom_textbox(aes(x = 0, y = 1 - title_npc,
                             label = paste0("<span style='color:grey35'>Common genes</span><br>*",
                                            paste(genes, collapse = ", "), "*")),
                         width = unit(1, "npc"), hjust = 0, vjust = 1, halign = 0,
                         size = FIG_SMALL_PT / .pt, family = FIG_FONT, lineheight = 1.1,
                         box.colour = "grey60", box.size = 0.25, box.r = unit(1.5, "pt"),
                         box.padding = unit(c(2, 3, 2, 3), "pt"), fill = "grey97") +
    scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) +
    scale_y_continuous(limits = c(0, 1), expand = c(0, 0)) +
    coord_cartesian(clip = "off") +
    theme_void() + theme(plot.margin = margin(2, 0, 2, 4))
}

f7pw_n <- as.integer(table(pw_up$module)[names(F7PW_GROUPS)])
f7pw <- wrap_plots(unlist(lapply(seq_along(F7PW_GROUPS), function(k) {
  mod <- names(F7PW_GROUPS)[k]
  list(f7pw_bars(mod, last = k == length(F7PW_GROUPS)), f7pw_genes(mod, f7pw_n[k] / sum(f7pw_n)))
}), recursive = FALSE), ncol = 2, widths = c(F7PW_BAR_W, F7PW_BOX_W), heights = f7pw_n) +
  plot_annotation(title = sprintf("Pathways up in %s, %s", TEST_CONDITION,
                                  tolower(disp_domain(DOMAIN_NAMES[[F7PW_DOMAIN]]))),
                  theme = theme(plot.title = element_text(size = FIG_TITLE_PT, family = FIG_FONT,
                                                          hjust = 0.5, margin = margin(b = 2))))
save_pdf_png(f7pw, file.path(FIG_DIR, "Figure7d_tumor_core_pathway_modules"),
             width = F7PW_WIDTH, height = F7PW_HEIGHT)

# Table 7d: the pathways in 7d with their group, statistics and module common genes
t7e <- do.call(rbind, lapply(names(F7PW_GROUPS), function(mod) {
  d <- pw_up[pw_up$module == as.integer(mod), ]
  d <- d[order(d$P.Value), ]
  data.frame(group = F7PW_GROUPS[[mod]], module = as.integer(mod), pathway = d$display_name,
             standard_name = d$standard_name, effect_size = d$logFC, t = d$t,
             P = d$P.Value, P_adj_BH = d$adj.P.Val,
             common_genes = gsub(";", ", ", pws$core_genes[pws$module == as.integer(mod)]))
}))
names(t7e)[names(t7e) == "effect_size"] <- "effect size DKOvsWT"
write.csv(t7e, file.path(TAB_DIR, "Table7d_tumor_core_pathways.csv"), row.names = FALSE)
# Table 7d (full): every tested pathway, a verbatim copy of 12_*'s Tumor Core_diffPathways.csv
#   with only the logFC column renamed
t7d_full <- readLines(file.path(PATH_DIR, "Tumor Core_diffPathways.csv"))
t7d_full[1] <- sub(',"logFC",', ',"effect size DKOvsWT",', t7d_full[1], fixed = TRUE)
stopifnot(grepl('"effect size DKOvsWT"', t7d_full[1], fixed = TRUE))
writeLines(t7d_full, file.path(TAB_DIR, "Table7d_tumor_core_pathways_full.csv"))
cat(sprintf("Figure 7d: %d pathways in %d groups, %.2f x %.2f in\n", nrow(t7e),
            length(F7PW_GROUPS), F7PW_WIDTH, F7PW_HEIGHT))

# ==============================================================================
# 6. Figure 7e — CD8+ T cell UMAP; Figure 7f — curated markers dot plot
# ==============================================================================
# 7e, 7f and 7h form the right column of row 2 (sizes set in section 5)
F7D_WIDTH  <- F7_RIGHT_W             # genes down (category labels left), clusters across; legend underneath
F7D_HEIGHT <- F7_F_H
F7C_KEY_W  <- 1.15                   # in, key right of the UMAPs
F7C_SIZE   <- (F7_RIGHT_W - F7C_KEY_W) / 2   # in, width of each UMAP
F7C_WIDTH  <- 2 * F7C_SIZE + F7C_KEY_W   # WT | DKO | key
F7C_HEIGHT <- F7_E_H
F7C_PTSIZE <- 4.2                    # scattermore point size (pixels at FIG_DPI)

# Curated markers (as TCELL_MARKERS in 03_01_t_cell_clusters.R), grouped by
# functional category, in plotting order (top to bottom); category labels are
# shown left of the gene names (as Figure Sf). Edit by hand.
F7D_CATEGORIES <- list(
  "T-cell identity"                      = c("Ptprc", "Thy1", "Cd3e", "Cd8a", "Cd8b1"),
  "TCR signaling & activation"           = c("Lck", "Nfatc1", "Tnfrsf9"),
  "Granule-mediated cytotoxicity"        = c("Nkg7", "Gzmb", "Prf1"),
  "Effector cytokine"                    = c("Ifng"),
  "Death receptor-mediated cytotoxicity" = c("Tnfsf10", "Fasl"),
  "Proliferation"                        = c("Mki67"),
  "Immune checkpoints"                   = c("Lag3", "Tigit", "Ctla4"),
  "Chemotaxis & localization"            = c("Cxcr6", "Cxcr3", "Ccr5"),
  "IL-2/IL-15 responsiveness"            = c("Il2ra", "Il2rb", "Il2rg"),
  "NK-associated receptors"              = c("Klrk1", "Cd226", "Cd244a")
)
F7D_STRIP_CH <- 26                   # category label line length (characters)
stopifnot(!anyDuplicated(unlist(F7D_CATEGORIES)))
F7D_MARKERS <- intersect(unlist(F7D_CATEGORIES, use.names = FALSE), rownames(tcell))
F7D_GENE_CAT <- setNames(rep(names(F7D_CATEGORIES), lengths(F7D_CATEGORIES)),
                         unlist(F7D_CATEGORIES, use.names = FALSE))[F7D_MARKERS]

# CD8+ T cluster colours for 7e and 7g
F7C_COLORS <- c(C1 = "#8A2BE2",   # vivid purple
                C2 = "#A32638",   # dark red
                C3 = "#F46D43",   # orange-red
                C4 = "#F4E04D")   # lemon yellow (mixed)
stopifnot(setequal(names(F7C_COLORS), levels(tc_assign$cluster)))
# Key labels: cluster, description, cells over both conditions
F7C_DESCRIPTION <- c(C4 = "mixed")
f7c_n <- table(tc_assign$cluster)
F7C_LABELS <- setNames(sprintf("%s%s (n = %s)", names(F7C_COLORS),
                               ifelse(names(F7C_COLORS) %in% names(F7C_DESCRIPTION),
                                      paste(" \u2013", F7C_DESCRIPTION[names(F7C_COLORS)]), ""),
                               format(as.integer(f7c_n[names(F7C_COLORS)]), big.mark = ",")),
                       names(F7C_COLORS))

# --- 7e: UMAP -----------------------------------------------------------------
umap_df <- data.frame(u1 = tc_assign$umaptcell_1, u2 = tc_assign$umaptcell_2,
                      cluster = tc_assign$cluster, condition = tc_assign$condition)
set.seed(SEED)
umap_df <- umap_df[sample(nrow(umap_df)), ]

u_rng <- apply(umap_df[, c("u1", "u2")], 2, range)
u_span <- max(u_rng[2, ] - u_rng[1, ])
arrow_len <- 0.18 * u_span
ax0 <- u_rng[1, ] - 0.04 * u_span        # UMAP axis-arrow origin, bottom-left

# One UMAP per condition on the same axes; arrows on the first, one shared key
# y range extends below the arrows for the condition label under each UMAP
# Text offsets are set for 1.45 in wide UMAPs and scaled by u_k at other sizes
u_k <- 1.45 / F7C_SIZE
# Condition label under each UMAP on two lines (condition, cell count), top at u_lab_y
u_lab_y <- ax0[2] - 0.11 * u_k * u_span
u_lim <- list(x = c(ax0[1] - 0.06 * u_k * u_span, u_rng[2, 1]), y = c(u_lab_y - 0.2 * u_k * u_span, u_rng[2, 2]))
umap_px <- round(F7C_SIZE * FIG_DPI * c(1, diff(u_lim$y) / diff(u_lim$x)))

f7c_panel <- function(cond, arrows = FALSE) {
  p <- ggplot(umap_df[umap_df$condition == cond, ], aes(u1, u2)) +
    geom_scattermore(aes(colour = cluster), pointsize = F7C_PTSIZE, pixels = umap_px,
                     interpolate = FALSE) +
    # Invisible layer that carries the legend (scattermore draws no keys). C4 and
    # C2 overlap in UMAP space, so a key is used instead of on-plot labels.
    geom_point(data = data.frame(u1 = NA_real_, u2 = NA_real_,
                                 cluster = factor(names(F7C_COLORS), levels = names(F7C_COLORS))),
               aes(colour = cluster), na.rm = TRUE)
  if (arrows) p <- p +
    annotate("segment", x = ax0[1], y = ax0[2], xend = ax0[1] + arrow_len, yend = ax0[2],
             linewidth = 0.25, arrow = arrow(length = unit(2, "pt"), type = "closed")) +
    annotate("segment", x = ax0[1], y = ax0[2], xend = ax0[1], yend = ax0[2] + arrow_len,
             linewidth = 0.25, arrow = arrow(length = unit(2, "pt"), type = "closed")) +
    annotate("text", x = ax0[1], y = ax0[2] - 0.02 * u_k * u_span, label = "UMAP1",
             hjust = 0, vjust = 1, size = FIG_SMALL_PT / .pt, family = FIG_FONT) +
    annotate("text", x = ax0[1] - 0.02 * u_k * u_span, y = ax0[2], label = "UMAP2",
             angle = 90, hjust = 0, vjust = 0, size = FIG_SMALL_PT / .pt, family = FIG_FONT)
  p + scale_colour_manual(values = F7C_COLORS, limits = names(F7C_COLORS), labels = F7C_LABELS,
                          name = NULL) +
    annotate("text", x = mean(u_rng[, 1]), y = u_lab_y, vjust = 1, lineheight = 0.9, fontface = "bold",
             size = FIG_TEXT_PT / .pt, family = FIG_FONT, colour = CONDITION_COLORS[[cond]],
             label = sprintf("%s\n(n = %s)", disp(cond), format(sum(umap_df$condition == cond), big.mark = ","))) +
    coord_fixed(xlim = u_lim$x, ylim = u_lim$y, expand = FALSE, clip = "off") +
    theme_void(base_family = FIG_FONT) +
    theme(plot.margin = margin(2, 3, 2, 3))
}

f7c <- (f7c_panel(REFERENCE_CONDITION, arrows = TRUE) | f7c_panel(TEST_CONDITION)) +
  plot_layout(guides = "collect") +
  plot_annotation(title = "CD8 T cell clusters",
                  theme = theme(plot.title = element_text(size = FIG_TITLE_PT, family = FIG_FONT,
                                                          hjust = 0.5, margin = margin(b = 2)))) &
  guides(colour = guide_legend(ncol = 1, override.aes = list(size = 1.8))) &
  theme(legend.position = "right",
        legend.justification = "center",
        legend.text = element_text(size = FIG_TEXT_PT, family = FIG_FONT, margin = margin(l = 1)),
        legend.key.size = unit(6, "pt"),
        legend.key.spacing.y = unit(0.5, "pt"),
        legend.margin = margin(0, 0, 0, 2))

save_pdf_png(f7c, file.path(FIG_DIR, "Figure7e_CD8T_umap"),
             width = F7C_WIDTH, height = F7C_HEIGHT)

# --- 7f: curated markers dot plot ---------------------------------------------
# Colour = mean expression min-max scaled per gene across clusters, size = %
# expressing (as bubble_data() in 03_01)
dot_df <- DotPlot(tcell, features = F7D_MARKERS, group.by = "cluster", assay = "RNA")$data
dot_df$expr_scaled <- ave(dot_df$avg.exp, dot_df$features.plot, FUN = function(x) {
  r <- range(x)
  if (diff(r) == 0) x * 0 else (x - r[1]) / diff(r)
})
dot_df$features.plot <- factor(dot_df$features.plot, levels = rev(F7D_MARKERS))
dot_df$id <- factor(dot_df$id, levels = levels(tc_assign$cluster))   # C1, C2, C3, C4
dot_df$category <- factor(F7D_GENE_CAT[as.character(dot_df$features.plot)],
                          levels = intersect(names(F7D_CATEGORIES), F7D_GENE_CAT))

f7d <- ggplot(dot_df, aes(id, features.plot)) +
  geom_point(aes(size = pct.exp, colour = expr_scaled)) +
  scale_size_area(max_size = 2.2, limits = c(0, 100), breaks = c(25, 50, 75),
                  name = "% expressing") +
  scale_colour_gradient(low = "grey85", high = "blue", limits = c(0, 1), breaks = c(0, 0.5, 1),
                        name = "Scaled mean expr.") +
  facet_grid(category ~ ., scales = "free_y", space = "free_y", switch = "y",
             labeller = labeller(category = label_wrap_gen(F7D_STRIP_CH))) +
  labs(x = NULL, y = NULL) +   # no title: the panel letter sits at the top of the dot plot
  theme_fig() +
  theme(axis.text.y = element_text(size = FIG_SMALL_PT, face = "italic"),
        panel.grid.major = element_line(colour = "grey92", linewidth = 0.25),
        panel.spacing.y = unit(1.5, "pt"),
        strip.background = element_blank(), strip.placement = "outside", strip.clip = "off",
        strip.text.y.left = element_text(size = FIG_SMALL_PT, colour = "black", angle = 0,
                                         hjust = 1, lineheight = 0.9),
        legend.position = "bottom",
        legend.box = "horizontal",           # the two keys side by side: more height for the dots
        legend.title.position = "top",
        legend.location = "plot",            # centred on the whole panel, not the narrow dot grid
        legend.justification = "center",
        legend.key.size = unit(6, "pt"),
        legend.key.height = unit(6, "pt"),
        legend.spacing.x = unit(8, "pt"),
        legend.margin = margin(0, 0, 0, 0),
        legend.box.spacing = unit(2, "pt")) +
  guides(colour = guide_colourbar(order = 1, barwidth = unit(40, "pt"),
                                  barheight = unit(4, "pt")),
         size = guide_legend(order = 2, keywidth = unit(7, "pt")))

save_pdf_png(f7d, file.path(FIG_DIR, "Figure7f_CD8T_curated_markers"),
             width = F7D_WIDTH, height = F7D_HEIGHT)

cat(sprintf("Figure 7e: %.2f in wide (WT over DKO); 7f: %.2f x %.2f in; %d CD8+ T cells, clusters %s\n",
            F7C_WIDTH, F7D_WIDTH, F7D_HEIGHT, nrow(tc_assign),
            paste(names(table(tc_assign$cluster)), table(tc_assign$cluster), sep = "=", collapse = ", ")))

# ==============================================================================
# 7. Figure 7h — DKO vs WT colocalization of CD8+ T C1 / C2 / C3 with tumor
# ==============================================================================
F7EH_SUBTYPES <- c(C1 = "1", C2 = "2", C3 = "3")   # 03_01 res 0.5 cluster, left to right
# Table 7h also lists C4 (mixed; not plotted), the fourth test of the BH family
F7EH_TABLE_SUBTYPES <- c(F7EH_SUBTYPES, C4 = "4")
F7EH_TARGET   <- "Tumor"
F7EH_WIDTH    <- F7_RIGHT_W                     # under 7e, right of 7d
F7EH_HEIGHT   <- F7_H_H

COLOC_DIR <- file.path(FIGDATA_DIR, "20_cell_cell_colocalization")

# P value as a plotmath label: "P = 0.012" or "P = 8.1 x 10^-4" (as in 20_01);
# sym = the symbol, e.g. "italic(P)[adj]"
format_p_math <- function(p, sym = "italic(P)") {
  if (is.na(p)) return(paste0(sym, "~'not available'"))
  if (p >= 0.001) return(sprintf("%s~'='~'%s'", sym, formatC(p, digits = 2, format = "fg")))
  e <- floor(log10(p)); m <- round(p / 10^e, 1)
  if (m >= 10) { m <- m / 10; e <- e + 1 }
  sprintf("%s~'='~%.1f%%*%%10^%d", sym, m, e)
}

# DKO vs WT statistics: 20_01's pairwise table (sample-level GLMM, BH within the pair family)
coloc_pairs <- read.csv(file.path(COLOC_DIR, "pairwise_colocalization_DKOvsWT.csv"), check.names = FALSE)
coloc <- lapply(F7EH_TABLE_SUBTYPES, function(cl) {
  d <- file.path(COLOC_DIR, paste0("CD8T_C", cl))
  list(samples = subset(read.csv(file.path(d, "focal_target_colocalization_tests.csv")),
                        target == F7EH_TARGET),
       glmm = subset(coloc_pairs, focal == paste0("CD8+ T C", cl) & target == F7EH_TARGET))
})
stopifnot(all(sapply(coloc, function(x) nrow(x$glmm) == 1)),
          !any(sapply(coloc, function(x) x$glmm$sampleGLMM_singular)))

# Shared y range so the panels are directly comparable; bracket sits above all points
y_all <- c(0, unlist(lapply(coloc[names(F7EH_SUBTYPES)], function(x) x$samples$log2_enrich_vs_random)))
y_br  <- max(y_all) + 0.10 * diff(range(y_all))
y_lim <- c(min(y_all) - 0.08 * diff(range(y_all)), y_br + 0.32 * diff(range(y_all)))

# One plot, one facet per subtype (C1 | C2 | C3), one shared y axis on the left
f7eh_lab <- setNames(paste("CD8+ T", names(F7EH_SUBTYPES)), names(F7EH_SUBTYPES))
f7eh_df <- do.call(rbind, lapply(names(F7EH_SUBTYPES), function(k)
  transform(coloc[[k]]$samples[, c("condition", "sample", "log2_enrich_vs_random")], subtype = k)))
f7eh_df$condition <- factor(f7eh_df$condition, levels = c(REFERENCE_CONDITION, TEST_CONDITION))
f7eh_df$subtype   <- factor(f7eh_df$subtype, levels = names(F7EH_SUBTYPES))
f7eh_p <- data.frame(subtype = factor(names(F7EH_SUBTYPES), levels = names(F7EH_SUBTYPES)),
                     x0 = 1, x1 = 2, y = y_br,
                     label = sapply(names(F7EH_SUBTYPES), function(k)
                       format_p_math(coloc[[k]]$glmm$sampleGLMM_P_adj_BH, "italic(P)[adj]")))

f7eh <- ggplot(f7eh_df, aes(condition, log2_enrich_vs_random)) +
  geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.25, colour = "grey60") +
  stat_summary(fun = mean, fun.min = mean, fun.max = mean, geom = "errorbar", width = 0.45,
               linewidth = 0.4, colour = "black") +
  geom_point(aes(fill = condition), shape = 21, size = 1.8, stroke = 0.25, colour = "black",
             position = position_jitter(width = 0.08, height = 0, seed = SEED)) +
  geom_segment(data = f7eh_p, aes(x = x0, xend = x1, y = y, yend = y), inherit.aes = FALSE,
               linewidth = 0.25) +
  geom_text(data = f7eh_p, aes(x = (x0 + x1) / 2, y = y, label = label), inherit.aes = FALSE,
            parse = TRUE, vjust = -0.5, size = FIG_TEXT_PT / .pt, family = FIG_FONT) +
  facet_wrap(~ subtype, nrow = 1, labeller = as_labeller(f7eh_lab)) +
  scale_fill_manual(values = CONDITION_COLORS, guide = "none") +
  scale_x_discrete(labels = disp) +
  scale_y_continuous(breaks = seq(ceiling(y_lim[1]), floor(max(y_all))),   # no ticks in the P-value headroom
                     labels = scales::label_number(style_negative = "minus")) +
  coord_cartesian(xlim = c(0.4, 2.6), ylim = y_lim, expand = FALSE) +
  labs(x = NULL, y = "Tumor colocalization") +
  theme_fig() +
  theme(strip.background = element_blank(),
        strip.text = element_text(size = FIG_TITLE_PT, colour = "black", margin = margin(b = 4)),
        panel.spacing.x = unit(4, "pt"),
        plot.margin = margin(1, 3, 3, 3))    # panel letter on the strip line, left of the strips
save_pdf_png(f7eh, file.path(FIG_DIR, "Figure7h_CD8T_tumor_colocalization"),
             width = F7EH_WIDTH, height = F7EH_HEIGHT)

# Table 7h: sample-level GLMM behind the P values in 7h, plus C4 (not plotted), so
# the table holds every test of the BH family
t7eh <- do.call(rbind, lapply(names(F7EH_TABLE_SUBTYPES), function(panel) {
  g <- coloc[[panel]]$glmm
  data.frame(panel = if (panel %in% names(F7EH_SUBTYPES)) "7h" else "not shown",
             subtype = paste("CD8+ T", panel),                 # figure label
             target = g$target,
             model = "sample-level binomial GLMM, random intercept per sample",
             mean_log2_obs_exp_WT = g$mean_log2_enrich_WT,
             mean_log2_obs_exp_DKO = g$mean_log2_enrich_DKO,
             log_odds_DKO_vs_WT = g$sampleGLMM_log_odds_DKO_vs_WT,
             se = g$sampleGLMM_se,
             ci95_low = g$sampleGLMM_log_odds_DKO_vs_WT - qnorm(0.975) * g$sampleGLMM_se,
             ci95_high = g$sampleGLMM_log_odds_DKO_vs_WT + qnorm(0.975) * g$sampleGLMM_se,
             odds_ratio = exp(g$sampleGLMM_log_odds_DKO_vs_WT),
             P_LRT = g$sampleGLMM_P,
             P_adj_BH = g$sampleGLMM_P_adj_BH,
             n_comparisons_BH = sum(coloc_pairs$family == g$family),
             n_samples_WT = g$n_samples_WT,
             n_samples_DKO = g$n_samples_DKO,
             n_cells_subtype = sum(coloc[[panel]]$samples$n_focal))
}))
stopifnot(nrow(t7eh) == t7eh$n_comparisons_BH[1])   # whole BH family in the table
write.csv(t7eh, file.path(TAB_DIR, "Table7h_tumor_colocalization_glmm.csv"), row.names = FALSE)
cat("Figure 7h sample-level GLMM:\n")
print(t7eh[, c("panel", "subtype", "log_odds_DKO_vs_WT", "se", "P_LRT", "P_adj_BH")], row.names = FALSE)

# ==============================================================================
# 8. Figure 7g — spatial maps of all samples: CD8+ T C1 / C2 / C3 over tumor
# ==============================================================================
# 3 equal rows x 7 columns (samples in 7c's order: WT by tumor count, then DKO).
# Cells centred on each tissue's bounding box (as 7c); each column is as wide as
# its tissue (plus F7I_GAP_IN), each row as tall as the tallest tissue, all at
# one µm per inch (filling the panel width), so one scale bar, under the first
# column, applies to all.
# Titles over the sample columns of each condition (plotmath)
F7I_GROUP_TITLES <- setNames(c("'sgNT 4T1'",
                               "italic(Mlh1)^'\u2212/\u2212'*','~italic(Msh2)^'\u2212/\u2212'~'4T1'"),
                             c(REFERENCE_CONDITION, TEST_CONDITION))
F7I_COLORS      <- c("Tumor" = "#1565C0",
                     setNames(F7C_COLORS[F7I_CLUSTERS], paste("CD8+ T", F7I_CLUSTERS)))   # as 7e
F7I_ROW_COLORS  <- F7I_COLORS
F7I_PTSIZE      <- c("Tumor" = 1.0, setNames(rep(2.2, length(F7I_CLUSTERS)), paste("CD8+ T", F7I_CLUSTERS)))
F7I_DPI         <- 300   # = PNG resolution, so sparse T-cell points are not thinned by downscaling
F7I_SCALEBAR_UM <- 500
# (map geometry, F7I_LABEL_W ... f7i_height, is set with the row-2 layout in section 5)
# Populations as in 20_01: Tier1 tumor; QC-pass CD8+ T cells by res 0.5 cluster
tc_cl_map <- as.character(tc_assign$cluster[match(rownames(cells), tc_assign$cell)])
cells$pop_map <- ifelse(cells$celltype == "Tumor", "Tumor",
                      ifelse(tc_cl_map %in% F7I_CLUSTERS, paste("CD8+ T", tc_cl_map), NA))
cat("Figure 7g cells per sample:\n")
print(table(factor(cells$sample, levels = F7I_SAMPLES), cells$pop_map))

F7I_CELLS_GREY <- c(black = "grey30", white = "grey85")   # all other cells, per background

# The whole panel on one background (style = BG_THEMES$black or $white)
f7i_figure <- function(bg) {
  style <- BG_THEMES[[bg]]
  f7i_bg <- theme(plot.background = element_rect(fill = style$bg, colour = NA),
                  panel.background = element_rect(fill = style$bg, colour = NA),
                  plot.margin = margin(0.5, 0.5, 0.5, 0.5))

  f7i_map <- function(s, row) {
    d <- cells[cells$sample == s, ]
    f7i_px <- round(c(f7i_col_in[[s]], F7I_ROW_IN) * F7I_DPI)
    pops <- unique(c("Tumor", row))             # tumor alone, or a cluster over tumor
    p <- ggplot(d, aes(x, y)) +
      geom_scattermore(colour = F7I_CELLS_GREY[[bg]], pointsize = 0.8, pixels = f7i_px)
    for (pp in pops) {                          # tumor first, the cluster on top
      p <- p + geom_scattermore(data = d[d$pop_map %in% pp, ], colour = F7I_COLORS[[pp]],
                                pointsize = F7I_PTSIZE[[pp]], pixels = f7i_px)
    }
    p + coord_fixed(xlim = f7i_xlim[[s]], ylim = f7i_ylim, expand = FALSE) + theme_void() + f7i_bg
  }
  f7i_text <- function(label, colour = style$fg, angle = 0) {
    ggplot() +
      annotate("text", x = 0.5, y = 0.5, label = label, colour = colour, angle = angle,
               size = FIG_TEXT_PT / .pt, family = FIG_FONT) +
      coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE) + theme_void() + f7i_bg
  }
  f7i_blank <- ggplot() + theme_void() + f7i_bg
  # Same x range as the first column's maps, so the bar's length is in the maps' µm
  sb_lim <- f7i_xlim[[1]]
  f7i_scalebar <- ggplot() +
    annotate("segment", x = sb_lim[1] + 0.06 * diff(sb_lim), xend = sb_lim[1] + 0.06 * diff(sb_lim) + F7I_SCALEBAR_UM,
             y = 0.7, yend = 0.7, colour = style$fg, linewidth = 0.4, lineend = "butt") +
    annotate("text", x = sb_lim[1] + 0.06 * diff(sb_lim) + F7I_SCALEBAR_UM + 0.04 * diff(sb_lim), y = 0.7,
             label = paste(F7I_SCALEBAR_UM, "µm"), colour = style$fg, hjust = 0,
             size = FIG_SMALL_PT / .pt, family = FIG_FONT) +
    coord_cartesian(xlim = sb_lim, ylim = c(0, 1), expand = FALSE, clip = "off") + theme_void() + f7i_bg

  # Colour key for the tumor cells, in the scale-bar row under the last column
  f7i_tumor_key <- ggplot() +
    annotate("point", x = 0.45, y = 0.7, shape = 15, size = 1.6, colour = F7I_COLORS[["Tumor"]]) +
    annotate("text", x = 0.52, y = 0.7, label = "Tumor", hjust = 0, colour = style$fg,
             size = FIG_SMALL_PT / .pt, family = FIG_FONT) +
    coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE, clip = "off") + theme_void() + f7i_bg
  # Condition titles: one plot across all sample columns (x in inches), each
  # title centred over its condition's columns with a line underneath
  f7i_cond_x <- c(0, cumsum(f7i_col_in))[cumsum(c(1, lengths(f7a_order)))]
  f7i_titles <- ggplot() +
    annotate("segment", x = f7i_cond_x[-length(f7i_cond_x)] + 0.08, xend = f7i_cond_x[-1] - 0.08,
             y = 0.12, yend = 0.12, colour = style$fg, linewidth = 0.3) +
    annotate("text", x = (f7i_cond_x[-length(f7i_cond_x)] + f7i_cond_x[-1]) / 2, y = 0.55,
             label = unname(F7I_GROUP_TITLES[names(f7a_order)]), parse = TRUE, colour = style$fg,
             size = FIG_TITLE_PT / .pt, family = FIG_FONT) +
    coord_cartesian(xlim = c(0, F7I_MAPS_W), ylim = c(0, 1), expand = FALSE, clip = "off") +
    theme_void() + f7i_bg

  f7i_cells <- c(
    unlist(lapply(F7I_ROWS, function(r)
      c(list(f7i_text(r, F7I_ROW_COLORS[[r]], angle = 90)), lapply(F7I_SAMPLES, f7i_map, row = r))),
      recursive = FALSE),
    list(f7i_blank, f7i_scalebar), rep(list(f7i_blank), length(F7I_SAMPLES) - 2), list(f7i_tumor_key))
  f7i_grid <- wrap_plots(f7i_cells, ncol = length(F7I_SAMPLES) + 1,
                         widths = c(F7I_LABEL_W, unname(f7i_col_in)),
                         heights = c(rep(F7I_ROW_IN, length(F7I_ROWS)), F7I_SCALEBAR_H))
  f7i_top <- f7i_blank + f7i_titles +
    plot_layout(widths = c(F7I_LABEL_W, F7I_MAPS_W))
  (f7i_top / f7i_grid) +
    plot_layout(heights = c(F7I_TITLE_H, length(F7I_ROWS) * F7I_ROW_IN + F7I_SCALEBAR_H)) &
    theme(plot.background = element_rect(fill = style$bg, colour = NA))
}
for (bg in names(BG_THEMES))
  save_pdf_png(f7i_figure(bg), file.path(FIG_DIR, paste0("Figure7g_CD8T_clusters_tumor_spatial_maps_", bg)),
               width = F7I_WIDTH, height = f7i_height)
cat(sprintf("Figure 7g: %.2f x %.2f in, map rows %.2f in, columns %s in\n", F7I_WIDTH, f7i_height,
            F7I_ROW_IN, paste(sprintf("%.2f", f7i_col_in), collapse = ", ")))

# ==============================================================================
# 9. Figure 7 layout preview — panel PNGs placed on one page at their own sizes
# ==============================================================================
# Two previews: spatial panels (7c, 7g) on black (Figure7_layout_preview) and all
# white (Figure7_layout_preview_white); "%s" in a file name = the background
F7_ROWS <- list(   # rows of columns; a column's panels are stacked top to bottom
  list(c(a = "Figure7ab_celltype_proportions"), c(c = "Figure7c_spatial_domains_%s")),
  list(c(d = "Figure7d_tumor_core_pathway_modules", g = "Figure7g_CD8T_clusters_tumor_spatial_maps_%s"),
       c(e = "Figure7e_CD8T_umap", f = "Figure7f_CD8T_curated_markers", h = "Figure7h_CD8T_tumor_colocalization")))
F7_DARK   <- c("c", "g")                   # spatial panels: white letters in the black preview
# Second letters inside two-panel files, at (x, y) fractions of the file's size
F7_EXTRA  <- list(a = list(b = c(F7B_B_X, 0)))
# Page: F7_PAGE_MM, figure centred on it (side margins F7_SIDE_MARGIN; the rest
# of the height split between top and bottom margin)
F7_PAGE_IN <- F7_PAGE_MM / 25.4
F7_GAP    <- 0.05                          # in, between rows and panels
# Row 2 pulled up into the white space under row 1 (7a/7b's rotated labels end
# above their box), in
F7_ROW_PULL <- c(0, 0.13)

img_in <- function(m) c(w = ncol(m), h = nrow(m)) / 300    # save_pdf_png writes 300 dpi
col_w <- function(col) max(sapply(col, function(m) img_in(m)[["w"]]))
col_h <- function(col) sum(sapply(col, function(m) img_in(m)[["h"]])) + F7_GAP * (length(col) - 1)
panel_letter <- function(l, x, y, dark) {
  grid::grid.text(toupper(l), x = unit(x + 0.02, "in"), y = unit(y - 0.02, "in"), just = c("left", "top"),
                  gp = grid::gpar(fontfamily = FIG_FONT, fontface = "bold", fontsize = FIG_LETTER_PT,
                                  col = if (dark) "white" else "black"))
}

f7_preview <- function(bg, out) {
  prev_img <- lapply(F7_ROWS, function(r) lapply(r, function(col)
    lapply(col, function(f) png::readPNG(file.path(FIG_DIR, paste0(sprintf(f, bg), ".png"))))))
  row_h <- sapply(prev_img, function(r) max(sapply(r, col_h)))
  row_w <- sapply(prev_img, function(r) sum(sapply(r, col_w)) + F7_GAP * (length(r) - 1))
  fig_h  <- sum(row_h) + F7_GAP * (length(row_h) - 1) - sum(F7_ROW_PULL)
  page_w <- F7_PAGE_IN[["w"]]
  page_h <- F7_PAGE_IN[["h"]]
  m_x <- (page_w - max(row_w)) / 2
  m_y <- (page_h - fig_h) / 2
  if (m_x < 0 || m_y < 0) warning(sprintf("Figure 7 preview: figure %.2f x %.2f in exceeds the page", max(row_w), fig_h))

  fig_pdf(file.path(FIG_DIR, out), width = page_w, height = page_h)
  grid::grid.newpage()
  y_row <- page_h - m_y
  for (k in seq_along(prev_img)) {
    x <- m_x + if (length(prev_img[[k]]) == 1) (max(row_w) - row_w[k]) / 2 else 0   # centre a lone panel
    for (col in prev_img[[k]]) {
      y <- y_row
      for (p in names(col)) {
        sz <- img_in(col[[p]])
        grid::grid.raster(col[[p]], x = unit(x, "in"), y = unit(y, "in"), width = unit(sz[["w"]], "in"),
                          height = unit(sz[["h"]], "in"), just = c("left", "top"))
        panel_letter(p, x, y, bg == "black" && p %in% F7_DARK)
        for (l in names(F7_EXTRA[[p]]))
          panel_letter(l, x + F7_EXTRA[[p]][[l]][1] * sz[["w"]],
                       y - F7_EXTRA[[p]][[l]][2] * sz[["h"]], FALSE)
        y <- y - sz[["h"]] - F7_GAP
      }
      x <- x + col_w(col) + F7_GAP
    }
    if (k < length(prev_img)) y_row <- y_row - row_h[k] - F7_GAP + F7_ROW_PULL[k + 1]
  }
  invisible(dev.off())
  cat(sprintf("Figure 7 preview (%s): %.2f x %.2f in; row widths %s in, row heights %s in\n", bg,
              page_w, page_h, paste(sprintf("%.2f", row_w), collapse = ", "),
              paste(sprintf("%.2f", row_h), collapse = ", ")))
}
f7_preview("black", "Figure7_layout_preview.pdf")
f7_preview("white", "Figure7_layout_preview_white.pdf")

# ==============================================================================
# 10. High-resolution compiled Figure 7 — the plot objects redrawn (vector text
#     and lines; point layers rasterized at their own resolution) into the
#     preview's layout, spatial panels on white or on black
# ==============================================================================
HIRES_DIR <- file.path(FIG_DIR, "high-res compiled")
dir.create(HIRES_DIR, recursive = TRUE, showWarnings = FALSE)

f7_hires <- function(bg) {
  y2 <- F7_ROW1_H + F7_GAP - F7_ROW_PULL[2]                 # top of row 2 (7d)
  x_r <- F7PW_WIDTH + F7_GAP                                # right column of row 2 (7e, 7f, 7h)
  y_f <- y2 + F7C_HEIGHT + F7_GAP                           # 7f
  y_h <- y_f + F7D_HEIGHT + F7_GAP                          # 7h
  y_g <- y2 + F7PW_HEIGHT + F7_GAP                          # 7g, under 7d
  boxes <- list(   # letter, plot, x, y (top-left, from page top), w, h, on black
    list("a", f7ab, 0, 0, F7B_WIDTH, F7B_HEIGHT, FALSE),
    list("c", f7c_maps[[bg]], F7B_WIDTH + F7_GAP, 0, F7A_MAPS_W, f7j_height, bg == "black"),
    list("d", f7pw, 0, y2, F7PW_WIDTH, F7PW_HEIGHT, FALSE),
    list("e", f7c, x_r, y2, F7C_WIDTH, F7C_HEIGHT, FALSE),
    list("f", f7d, x_r, y_f, F7D_WIDTH, F7D_HEIGHT, FALSE),
    list("h", f7eh, x_r, y_h, F7EH_WIDTH, F7EH_HEIGHT, FALSE),
    list("g", f7i_figure(bg), 0, y_g, F7I_WIDTH, f7i_height, bg == "black"))
  fig_h  <- max(y_h + F7EH_HEIGHT, y_g + f7i_height)
  page_w <- F7_PAGE_IN[["w"]]
  page_h <- F7_PAGE_IN[["h"]]
  m_x <- (page_w - PAGE_WIDTH) / 2
  m_y <- (page_h - fig_h) / 2
  stopifnot(m_x >= 0, m_y >= 0)   # figure must fit the page
  fig_pdf(file.path(HIRES_DIR, sprintf("Figure7_compiled_%s.pdf", bg)), width = page_w, height = page_h)
  grid::grid.newpage()
  for (b in boxes) {
    x <- m_x + b[[3]]
    y <- page_h - m_y - b[[4]]
    print(b[[2]], vp = grid::viewport(x = unit(x, "in"), y = unit(y, "in"), width = unit(b[[5]], "in"),
                                      height = unit(b[[6]], "in"), just = c("left", "top")), newpage = FALSE)
    panel_letter(b[[1]], x, y, b[[7]])
    if (b[[1]] == "a") panel_letter("b", x + F7B_B_X * b[[5]], y, FALSE)
  }
  invisible(dev.off())
  cat(sprintf("High-resolution Figure 7 (%s): page %.0f x %.0f mm, figure %.2f x %.2f in (margins %.2f in sides, %.2f in top/bottom)\n",
              bg, 25.4 * page_w, 25.4 * page_h, PAGE_WIDTH, fig_h, m_x, m_y))
}
for (bg in names(BG_THEMES)) f7_hires(bg)

writeLines(capture.output(sessionInfo()), file.path(FIG_DIR, "sessionInfo_part1.txt"))
