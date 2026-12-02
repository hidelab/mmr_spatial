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
#   formerly 7a, are Figure Sa in Figures_tables_part2_sup.R.)
# Figure 7d: UMAPs of QC-pass CD8+ T cells, WT above DKO (condition and
#   cell count under each), coloured by the res 0.5 clustering used downstream
#   (03_01), clusters labelled C0-C3 (C0 lemon yellow, C1 orange-red, C2 dark red,
#   C3 vivid purple; also used in 7g); key underneath, one cluster per line with
#   its cell count (C0 = mixed/contaminated cells).
# Figure 7e: dot plot of the 03_01 curated markers per CD8+ T cluster (as
#   03_01's dotplot_curated_markers, genes on rows, legend underneath).
# Figure 7f: DKO vs WT colocalization of CD8+ T C1, C2 and C3 with tumor cells,
#   one row of three sub-panels, as 20_01's
#   condition_DKOvsWT_colocalization_Tumor. y = colocalization
#   score: per-sample log2 observed/expected fraction of links to tumor (expected
#   from random cells), bar = condition mean. P_adj = sample-level binomial GLMM (per-sample link
#   counts, offset logit(expected), random intercept per sample, LRT for
#   condition), BH-adjusted across 20_01's pairwise comparisons of the same family
#   (which still includes C0 -> tumor, not shown). One y axis range for all three.
#   20_01's neighbor graph: Delaunay triangulation, 2 hops, edges <= 100 um.
#   Values read from 20_01's outputs, not recomputed.
# Figure 7g: spatial maps on black, 3 equal rows (CD8+ T C1, C2 and C3, each
#   overlaid on tumor cells) x 7 columns (all samples, in 7c's order, no sample
#   names); one title over the sgNT columns ("sgNT 4T1") and one over the DKO
#   columns ("Mlh1-/-, Msh2-/- 4T1"); one common window as 7c, so the single scale
#   bar applies to every panel; the coloured row labels and the "Tumor" key next
#   to the scale bar are the colour key (tumor blue, clusters as in 7d).
# Figure 7h: volcano of DKO vs WT pseudobulk DESeq2 in the Tumor Core domain
#   (re-styled from 04_02's volcano_merged_domain_3_Tumor Core.pdf); every DEG
#   (padj < FDR_THRESHOLD, |log2FC| > LFC_THRESHOLD, as 04_01) is labelled.
#   Values read from 04_01's output, not recomputed.
# Figure 7 layout preview: all panels on one page (rows a|b|c, d|e|f, g, h),
#   assembled from the panel PNGs, black versions where there are two.
# Object names in the code (F7A_*, f7b_*, f7eh_*, f7i_*, f7j_*, f7k, ...) keep the
# panel letters of an earlier layout (old 7a = cell-type maps, now Sa; 7b -> 7a;
# 7c-7d -> 7d-7e; 7e-h -> 7f (C0 dropped); 7i -> 7g; 7j -> 7c; 7k -> 7h); file and
# table names use the current letters.
#
# Input:  output/R/DKO_banksy_merged.rds (Tier1_celltype, sample, condition,
#         "spatial" reduction in µm, centred per sample by 01_01)
#         output/R/11_spatial_dirichlet/{immune,epi_fib}_proportions_per_sample.csv
#         output/R/11_spatial_dirichlet/dirichlet_DKOvsWT_{immune,epi_fib}.csv
#         output/R/03_t_cell_clusters/tcell_cluster_assignments.csv (cells,
#         res 0.5 clusters, UMAP; DKO_CD8T_clusters.rds predates res 0.5)
#         output/R/20_cell_cell_colocalization/CD8T_C{0,1,2,3}/
#           focal_target_colocalization_tests.csv
#         output/R/20_cell_cell_colocalization/pairwise_colocalization_DKOvsWT.csv
#         output/R/04_DEG_merged_domains/per_domain/DEG_merged_domain_3_Tumor Core.csv
# Output: output/figures/Figure7ab_celltype_proportions.{pdf,png} (7a | 7b in one file)
#         output/figures/Figure7c_spatial_domains_{white,black}.{pdf,png}
#         output/figures/Figure7d_CD8T_umap.{pdf,png}
#         output/figures/Figure7e_CD8T_curated_markers.{pdf,png}
#         output/figures/Figure7f_CD8T_tumor_colocalization.{pdf,png}
#         output/figures/Figure7g_CD8T_clusters_tumor_spatial_maps.{pdf,png}
#         output/figures/Figure7h_tumor_core_DEG_volcano.{pdf,png}
#         output/figures/Figure7_layout_preview.pdf
#         output/tables/Table7a_immune_proportions_dirichlet.csv
#         output/tables/Table7b_nonimmune_proportions_dirichlet.csv
#         output/tables/Table7f_tumor_colocalization_glmm.csv
#         output/tables/Table7h_tumor_core_DEG.csv

library(Seurat)
library(ggplot2)
library(patchwork)
library(scattermore)
library(ggrepel)

source("./code/R/00_parameters.R")
source(file.path(PROJECT_DIR, "code", "R", "00_color_palette.R"))
source(file.path(PROJECT_DIR, "code", "R", "00_utils.R"))

# Display name of the reference condition in figures: "WT" in the data and the
# analysis outputs, shown as "sgNT" (also in sample names, WT1 -> sgNT1)
DISPLAY_REFERENCE <- "sgNT"
disp <- function(x) sub(paste0("^", REFERENCE_CONDITION), DISPLAY_REFERENCE, x)
# Display names of the spatial domains (DOMAIN_NAMES in the data and outputs)
DOMAIN_DISPLAY <- c("Tumor Core" = "Tumor Core", "Immune Engulfing" = "Immune Shell",
                    "Stroma" = "Distal Stroma", "Mammary Glands" = "Normal Mammary")
stopifnot(setequal(names(DOMAIN_DISPLAY), DOMAIN_NAMES))
disp_domain <- function(x) unname(ifelse(x %in% names(DOMAIN_DISPLAY), DOMAIN_DISPLAY[x], x))

FIG_DIR <- file.path(PROJECT_DIR, "output", "figures")
TAB_DIR <- file.path(PROJECT_DIR, "output", "tables")
dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(TAB_DIR, recursive = TRUE, showWarnings = FALSE)

SEED <- 42

# --- Figure-wide style (Nature / Cell) ----------------------------------------
FIG_FONT     <- "Arial"
FIG_TEXT_PT  <- 6     # legend text, scale-bar label
FIG_TITLE_PT <- 7     # panel titles, legend title
FIG_DPI      <- 600   # raster resolution of the point layers in the PDF
PAGE_WIDTH   <- 7.2   # in, 183 mm two-column page

BG_THEMES <- list(
  white = list(bg = "white", fg = "black"),
  black = list(bg = "black", fg = "white")
)

# ==============================================================================
# 1. Data
# ==============================================================================
seu <- readRDS(file.path(PROJECT_DIR, "output", "R", "DKO_banksy_merged.rds"))

cells <- data.frame(
  sample    = as.character(seu$sample),
  condition = as.character(seu$condition),
  celltype  = factor(as.character(seu$Tier1_celltype), levels = TIER1_ORDER),
  domain    = factor(as.character(seu$banksy_domain_name), levels = DOMAIN_ORDER),
  x         = Embeddings(seu, "spatial")[, 1],
  y         = Embeddings(seu, "spatial")[, 2]
)
stopifnot(!anyNA(cells$celltype), !anyNA(cells$domain))

# CD8+ T subset for 7d/7e: the QC-pass cells and res 0.5 clusters from 03_01
TCELL_RES_COL <- "tcell_clust_res.0.5"
tc_assign <- read.csv(file.path(PROJECT_DIR, "output", "R", "03_t_cell_clusters",
                                "tcell_cluster_assignments.csv"), check.names = FALSE)
stopifnot(all(tc_assign$cell %in% colnames(seu)))
tc_levels <- sort(unique(tc_assign[[TCELL_RES_COL]]))
tc_assign$cluster <- factor(paste0("C", tc_assign[[TCELL_RES_COL]]),
                            levels = paste0("C", tc_levels))

DefaultAssay(seu) <- "RNA"
tcell <- DietSeurat(subset(seu, cells = tc_assign$cell), assays = "RNA", dimreducs = NULL)
rm(seu); invisible(gc())
# Same normalization rule as 03_01: log-normalize only if "data" is raw counts
if (identical(GetAssayData(tcell, assay = "RNA", layer = "data"),
              GetAssayData(tcell, assay = "RNA", layer = "counts"))) {
  tcell <- NormalizeData(tcell, assay = "RNA")
}
tcell$cluster <- tc_assign$cluster[match(colnames(tcell), tc_assign$cell)]

# ==============================================================================
# 2. Spatial-map layout shared by Figure 7c (domains) and 7g (CD8+ T clusters);
#    the Tier1 cell-type maps in this layout are Figure Sa (part 2)
# ==============================================================================
F7A_NCOL        <- 4      # panels per row (max samples per condition)
F7A_MAPS_W      <- 3.6    # in, 2 x 4 grid of maps (7c)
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
F7J_LEGEND_H <- 0.32                    # 7c's domain legend under the maps
F7_ROW1_H    <- F7A_MAPS_H + F7J_LEGEND_H   # in, row 1 (7a | 7b | 7c) height

# Shuffle draw order so no cell type is systematically hidden under another
set.seed(SEED)
cells <- cells[sample(nrow(cells)), ]

# One sample panel, points coloured by column `var` of `cells` (Tier1 cell types,
# or 7c spatial domains); `colors` is a named palette in legend order
f7a_panel <- function(s, style, scale_bar = FALSE, var = "celltype",
                      colors = TIER1_COLORS[TIER1_ORDER], legend_title = "Cell type") {
  d <- if (is.na(s)) cells[0, ] else cells[cells$sample == s, ]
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
    coord_fixed(xlim = lims, ylim = lims, expand = FALSE) +
    labs(title = if (is.na(s)) " " else disp(s)) +
    theme_void(base_family = FIG_FONT) +
    theme(plot.title = element_text(size = FIG_TITLE_PT, colour = style$fg, hjust = 0.5,
                                    margin = margin(b = 2)),
          plot.background = element_rect(fill = style$bg, colour = NA),
          panel.background = element_rect(fill = style$bg, colour = NA),
          plot.margin = margin(1, 1, 1, 1))
  if (scale_bar) {
    # Centred in the panel; label above the bar
    p <- p +
      annotate("segment", x = -F7A_SCALEBAR_UM / 2, xend = F7A_SCALEBAR_UM / 2,
               y = 0, yend = 0, colour = style$fg, linewidth = 0.5, lineend = "butt") +
      annotate("text", x = 0, y = 0.07 * diff(lims),
               label = paste0(F7A_SCALEBAR_UM, " µm"), hjust = 0.5, vjust = 0,
               size = FIG_TEXT_PT / .pt, colour = style$fg, family = FIG_FONT)
  }
  p
}

# Legend either in a column right of the maps (legend_w, one column) or in rows
# under them (legend_h, legend_ncol columns)
f7a_figure <- function(style, var = "celltype", colors = TIER1_COLORS[TIER1_ORDER],
                       legend_title = "Cell type", legend_side = "right",
                       legend_w = F7A_LEGEND_W, legend_ncol = 4, legend_h = F7A_LEGEND_H) {
  slots <- unlist(lapply(f7a_order, function(s) c(s, rep(NA, F7A_NCOL - length(s)))))
  # The scale bar goes in the first empty slot (same coordinates as the maps),
  # so it never overlaps tissue
  sb_slot <- which(is.na(slots))[1]
  panels <- lapply(seq_along(slots), function(k)
    f7a_panel(slots[k], style, scale_bar = isTRUE(k == sb_slot), var = var,
              colors = colors, legend_title = legend_title))
  maps <- wrap_plots(panels, ncol = F7A_NCOL)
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
F7B_B_X       <- 0.60    # left edge of 7b in the 7a+7b file, fraction of its width (preview letter)

DIRICHLET_DIR <- file.path(PROJECT_DIR, "output", "R", "11_spatial_dirichlet")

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
          plot.margin = margin(10, 4, 2, 4))   # room for the panel letter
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
    cell_type        = ct,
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
f7j_height <- F7_ROW1_H
for (bg in names(BG_THEMES)) {
  p <- f7a_figure(BG_THEMES[[bg]], var = "domain", colors = DOMAIN_COLORS[DOMAIN_ORDER],
                  legend_title = "Spatial domain", legend_side = "bottom",
                  legend_ncol = length(DOMAIN_ORDER),
                  legend_h = F7J_LEGEND_H)
  save_pdf_png(p, file.path(FIG_DIR, paste0("Figure7c_spatial_domains_", bg)),
               width = F7A_MAPS_W, height = f7j_height)
}
cat(sprintf("Figure 7c: %.1f x %.2f in\n", F7A_MAPS_W, f7j_height))


# ==============================================================================
# 5. Figure 7d — CD8+ T cell UMAP; Figure 7e — curated markers dot plot
# ==============================================================================
# Row 2 = 7d | 7e | 7f (1 x 3); 7d and 7e are F7_ROW2_H tall, 7f is F7EH_HEIGHT
F7_ROW2_H  <- 3.4                    # in, row 2 height
F7D_WIDTH  <- 1.3                    # genes down, clusters across; legend underneath
F7D_HEIGHT <- F7_ROW2_H
F7C_SIZE   <- 1.25                   # in, width of each UMAP
F7C_WIDTH  <- F7C_SIZE + 0.45        # WT over DKO; key underneath sets the width
F7C_HEIGHT <- F7_ROW2_H
F7C_PTSIZE <- 4.2                    # scattermore point size (pixels at FIG_DPI)

# Curated markers, as TCELL_MARKERS in 03_01_t_cell_clusters.R
F7D_MARKERS <- c(
  "Ptprc", "Thy1", "Cd3e", "Cd8a", "Cd8b1", "Tnfrsf9", "Lck", "Nkg7", "Gzmb",
  "Prf1", "Ifng", "Tnfsf10", "Fasl", "Mki67", "Nfatc1",
  "Lag3", "Tigit", "Ctla4", "Cxcr6", "Cxcr3", "Ccr5",
  "Il2ra", "Il2rb", "Il2rg", "Klrk1",
  "Cd226", "Cd244a"
)
F7D_MARKERS <- intersect(F7D_MARKERS, rownames(tcell))

# CD8+ T cluster colours for 7d and 7g
F7C_COLORS <- c(C0 = "#F4E04D",   # lemon yellow
                C1 = "#F46D43",   # orange-red
                C2 = "#A32638",   # dark red
                C3 = "#8A2BE2")   # vivid purple
stopifnot(setequal(names(F7C_COLORS), levels(tc_assign$cluster)))
# Key labels: cluster, description, cells over both conditions
F7C_DESCRIPTION <- c(C0 = "mixed/contaminated")
f7c_n <- table(tc_assign$cluster)
F7C_LABELS <- setNames(sprintf("%s%s (n = %s)", names(F7C_COLORS),
                               ifelse(names(F7C_COLORS) %in% names(F7C_DESCRIPTION),
                                      paste(" \u2013", F7C_DESCRIPTION[names(F7C_COLORS)]), ""),
                               format(as.integer(f7c_n[names(F7C_COLORS)]), big.mark = ",")),
                       names(F7C_COLORS))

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

# Volcano of a DESeq2 table (columns log2FoldChange, padj, gene, significance with
# "Up in DKO" / "Down in DKO" / "NS", as written by 03_03 and 04_01). Every DEG is
# labelled; DEG counts in the top corners. compact = short corner labels and axis
# titles for narrow panels.
volcano_plot <- function(deg, title, compact = FALSE) {
  deg <- deg[!is.na(deg$padj), ]
  deg$significance <- factor(deg$significance, levels = c("Down in DKO", "NS", "Up in DKO"))
  deg_sig <- deg[deg$significance != "NS", ]
  n_dir <- table(deg_sig$significance)
  corner <- function(dir) if (compact) sprintf("%s (%d)", dir, n_dir[[paste(dir, "in DKO")]]) else
    sprintf("%s in %s (%d)", dir, TEST_CONDITION, n_dir[[paste(dir, "in DKO")]])
  ggplot(deg, aes(log2FoldChange, -log10(padj))) +
    geom_vline(xintercept = c(-LFC_THRESHOLD, LFC_THRESHOLD), linetype = "dashed",
               linewidth = 0.25, colour = "grey60") +
    geom_hline(yintercept = -log10(FDR_THRESHOLD), linetype = "dashed",
               linewidth = 0.25, colour = "grey60") +
    geom_point(data = deg[deg$significance == "NS", ], colour = "grey75", size = 0.6,
               stroke = 0) +
    geom_point(data = deg_sig, aes(colour = significance), size = 1.1, stroke = 0) +
    geom_text_repel(data = deg_sig, aes(label = gene), size = (FIG_TEXT_PT - 1) / .pt,
                    family = FIG_FONT, fontface = "italic", segment.size = 0.2,
                    segment.colour = "grey50", min.segment.length = 0, box.padding = 0.15,
                    point.padding = 0.05, max.overlaps = Inf, seed = SEED) +
    annotate("text", x = -Inf, y = Inf, hjust = -0.1, vjust = 1.2,
             size = (FIG_TEXT_PT - compact) / .pt, family = FIG_FONT,
             colour = CONDITION_COLORS[[REFERENCE_CONDITION]], label = corner("Down")) +
    annotate("text", x = Inf, y = Inf, hjust = 1.1, vjust = 1.2,
             size = (FIG_TEXT_PT - compact) / .pt, family = FIG_FONT,
             colour = CONDITION_COLORS[[TEST_CONDITION]], label = corner("Up")) +
    scale_colour_manual(values = c("Down in DKO" = CONDITION_COLORS[[REFERENCE_CONDITION]],
                                   "Up in DKO" = CONDITION_COLORS[[TEST_CONDITION]]),
                        guide = "none") +
    scale_x_continuous(labels = scales::label_number(style_negative = "minus")) +
    scale_y_continuous(expand = expansion(mult = c(0.02, 0.15))) +
    labs(title = title,
         x = if (compact) bquote(log[2]~"FC (DKO/"*.(DISPLAY_REFERENCE)*")") else
           bquote(log[2]~"fold change (DKO/"*.(DISPLAY_REFERENCE)*")"),
         y = if (compact) expression(-log[10]~"adj."~italic(P)) else
           expression(-log[10]~"adjusted"~italic(P))) +
    theme_fig() +
    theme(plot.margin = margin(10, 3, 3, 3))   # room for the panel letter
}

# --- 7d: UMAP -----------------------------------------------------------------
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
u_lab_y <- ax0[2] - 0.17 * u_span
u_lim <- list(x = c(ax0[1] - 0.06 * u_span, u_rng[2, 1]), y = c(u_lab_y - 0.05 * u_span, u_rng[2, 2]))
umap_px <- round(F7C_SIZE * FIG_DPI * c(1, diff(u_lim$y) / diff(u_lim$x)))

f7c_panel <- function(cond, arrows = FALSE) {
  p <- ggplot(umap_df[umap_df$condition == cond, ], aes(u1, u2)) +
    geom_scattermore(aes(colour = cluster), pointsize = F7C_PTSIZE, pixels = umap_px,
                     interpolate = FALSE) +
    # Invisible layer that carries the legend (scattermore draws no keys). C0 and
    # C2 overlap in UMAP space, so a key is used instead of on-plot labels.
    geom_point(data = data.frame(u1 = NA_real_, u2 = NA_real_,
                                 cluster = factor(names(F7C_COLORS), levels = names(F7C_COLORS))),
               aes(colour = cluster), na.rm = TRUE)
  if (arrows) p <- p +
    annotate("segment", x = ax0[1], y = ax0[2], xend = ax0[1] + arrow_len, yend = ax0[2],
             linewidth = 0.25, arrow = arrow(length = unit(2, "pt"), type = "closed")) +
    annotate("segment", x = ax0[1], y = ax0[2], xend = ax0[1], yend = ax0[2] + arrow_len,
             linewidth = 0.25, arrow = arrow(length = unit(2, "pt"), type = "closed")) +
    annotate("text", x = ax0[1] + arrow_len / 2, y = ax0[2] - 0.02 * u_span, label = "UMAP1",
             vjust = 1, size = (FIG_TEXT_PT - 1) / .pt, family = FIG_FONT) +
    annotate("text", x = ax0[1] - 0.02 * u_span, y = ax0[2] + arrow_len / 2, label = "UMAP2",
             angle = 90, vjust = 0, size = (FIG_TEXT_PT - 1) / .pt, family = FIG_FONT)
  p + scale_colour_manual(values = F7C_COLORS, limits = names(F7C_COLORS), labels = F7C_LABELS,
                          name = NULL) +
    annotate("text", x = mean(u_rng[, 1]), y = u_lab_y, fontface = "bold", size = FIG_TEXT_PT / .pt,
             family = FIG_FONT, colour = CONDITION_COLORS[[cond]],
             label = sprintf("%s (n = %s)", disp(cond), format(sum(umap_df$condition == cond), big.mark = ","))) +
    coord_fixed(xlim = u_lim$x, ylim = u_lim$y, expand = FALSE, clip = "off") +
    theme_void(base_family = FIG_FONT) +
    theme(plot.margin = margin(2, 3, 2, 3))
}

f7c <- (f7c_panel(REFERENCE_CONDITION, arrows = TRUE) / f7c_panel(TEST_CONDITION)) +
  plot_layout(guides = "collect") +
  plot_annotation(title = "CD8 T cell clusters",
                  theme = theme(plot.title = element_text(size = FIG_TITLE_PT, family = FIG_FONT,
                                                          hjust = 0.5, margin = margin(b = 2)))) &
  guides(colour = guide_legend(ncol = 1, override.aes = list(size = 1.8))) &
  theme(legend.position = "bottom",
        legend.justification = "center",
        legend.text = element_text(size = FIG_TEXT_PT, family = FIG_FONT, margin = margin(l = 1)),
        legend.key.size = unit(6, "pt"),
        legend.key.spacing.y = unit(0.5, "pt"),
        legend.margin = margin(2, 0, 0, 0))

save_pdf_png(f7c, file.path(FIG_DIR, "Figure7d_CD8T_umap"),
             width = F7C_WIDTH, height = F7C_HEIGHT)

# --- 7e: curated markers dot plot ---------------------------------------------
# Colour = mean expression min-max scaled per gene across clusters, size = %
# expressing (as bubble_data() in 03_01)
dot_df <- DotPlot(tcell, features = F7D_MARKERS, group.by = "cluster", assay = "RNA")$data
dot_df$expr_scaled <- ave(dot_df$avg.exp, dot_df$features.plot, FUN = function(x) {
  r <- range(x)
  if (diff(r) == 0) x * 0 else (x - r[1]) / diff(r)
})
dot_df$features.plot <- factor(dot_df$features.plot, levels = rev(F7D_MARKERS))
dot_df$id <- factor(dot_df$id, levels = rev(levels(tc_assign$cluster)))   # C3, C2, C1, C0

f7d <- ggplot(dot_df, aes(id, features.plot)) +
  geom_point(aes(size = pct.exp, colour = expr_scaled)) +
  scale_size_area(max_size = 3, limits = c(0, 100), breaks = c(25, 50, 75),
                  name = "% expressing") +
  scale_colour_gradient(low = "grey85", high = "blue", limits = c(0, 1), breaks = c(0, 0.5, 1),
                        name = "Scaled mean expr.") +
  labs(x = NULL, y = NULL, title = "Curated markers") +
  theme_fig() +
  theme(axis.text.y = element_text(face = "italic"),
        panel.grid.major = element_line(colour = "grey92", linewidth = 0.25),
        legend.position = "bottom",
        legend.box = "vertical",
        legend.title.position = "top",
        legend.justification = "center",
        legend.key.size = unit(6, "pt"),
        legend.key.height = unit(6, "pt"),
        legend.spacing.y = unit(2, "pt"),
        legend.margin = margin(0, 0, 0, 0),
        legend.box.spacing = unit(2, "pt")) +
  guides(colour = guide_colourbar(order = 1, barwidth = unit(40, "pt"),
                                  barheight = unit(4, "pt")),
         size = guide_legend(order = 2, keywidth = unit(7, "pt")))

save_pdf_png(f7d, file.path(FIG_DIR, "Figure7e_CD8T_curated_markers"),
             width = F7D_WIDTH, height = F7D_HEIGHT)

cat(sprintf("Figure 7d: %.2f in wide (WT over DKO); 7e: %.2f x %.2f in; %d CD8+ T cells, clusters %s\n",
            F7C_WIDTH, F7D_WIDTH, F7D_HEIGHT, nrow(tc_assign),
            paste(names(table(tc_assign$cluster)), table(tc_assign$cluster), sep = "=", collapse = ", ")))

# ==============================================================================
# 6. Figure 7f — DKO vs WT colocalization of CD8+ T C1 / C2 / C3 with tumor
# ==============================================================================
F7EH_SUBTYPES <- c(C1 = "1", C2 = "2", C3 = "3")   # sub-panels, left to right (res 0.5 clusters)
F7EH_TARGET   <- "Tumor"
F7EH_WIDTH    <- PAGE_WIDTH - F7C_WIDTH - F7D_WIDTH - 2 * 0.05   # rest of row 2
F7EH_HEIGHT   <- 2.0                   # in, shorter than row 2 (top-aligned; 1 x 3 panels look stretched at full height)

COLOC_DIR <- file.path(PROJECT_DIR, "output", "R", "20_cell_cell_colocalization")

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
coloc <- lapply(F7EH_SUBTYPES, function(cl) {
  d <- file.path(COLOC_DIR, paste0("CD8T_C", cl))
  list(samples = subset(read.csv(file.path(d, "focal_target_colocalization_tests.csv")),
                        target == F7EH_TARGET),
       glmm = subset(coloc_pairs, focal == paste0("CD8+ T C", cl) & target == F7EH_TARGET))
})
stopifnot(all(sapply(coloc, function(x) nrow(x$glmm) == 1)),
          !any(sapply(coloc, function(x) x$glmm$sampleGLMM_singular)))

# Shared y range so the panels are directly comparable; bracket sits above all points
y_all <- c(0, unlist(lapply(coloc, function(x) x$samples$log2_enrich_vs_random)))
y_br  <- max(y_all) + 0.10 * diff(range(y_all))
y_lim <- c(min(y_all) - 0.08 * diff(range(y_all)), y_br + 0.15 * diff(range(y_all)))

f7eh_panel <- function(panel) {
  d <- coloc[[panel]]$samples
  d$condition <- factor(d$condition, levels = c(REFERENCE_CONDITION, TEST_CONDITION))
  ggplot(d, aes(condition, log2_enrich_vs_random)) +
    geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.25, colour = "grey60") +
    stat_summary(fun = mean, fun.min = mean, fun.max = mean, geom = "errorbar", width = 0.45,
                 linewidth = 0.4, colour = "black") +
    geom_point(aes(fill = condition), shape = 21, size = 1.8, stroke = 0.25, colour = "black",
               position = position_jitter(width = 0.08, height = 0, seed = SEED)) +
    annotate("segment", x = 1, xend = 2, y = y_br, yend = y_br, linewidth = 0.25) +
    annotate("text", x = 1.5, y = y_br,
             label = format_p_math(coloc[[panel]]$glmm$sampleGLMM_P_adj_BH, "italic(P)[adj]"),
             parse = TRUE, vjust = -0.5, size = FIG_TEXT_PT / .pt, family = FIG_FONT) +
    scale_fill_manual(values = CONDITION_COLORS, guide = "none") +
    scale_x_discrete(labels = disp) +
    scale_y_continuous(labels = scales::label_number(style_negative = "minus")) +
    coord_cartesian(xlim = c(0.4, 2.6), ylim = y_lim, expand = FALSE) +
    labs(title = sprintf("CD8+ T C%s \u2013 tumor", F7EH_SUBTYPES[[panel]]),
         x = NULL, y = "Colocalization score") +
    theme_fig()
}

# One row (C1 | C2 | C3), common y range; y-axis title on the first only
f7eh <- wrap_plots(lapply(seq_along(F7EH_SUBTYPES), function(k) {
  p <- f7eh_panel(names(F7EH_SUBTYPES)[k])
  if (k > 1) p <- p + theme(axis.title.y = element_blank())
  p
}), nrow = 1)
save_pdf_png(f7eh, file.path(FIG_DIR, "Figure7f_CD8T_tumor_colocalization"),
             width = F7EH_WIDTH, height = F7EH_HEIGHT)

# Table 7f: sample-level GLMM behind the P values in 7f
t7eh <- do.call(rbind, lapply(names(F7EH_SUBTYPES), function(panel) {
  g <- coloc[[panel]]$glmm
  data.frame(panel = "7f",
             subtype = g$focal,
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
write.csv(t7eh, file.path(TAB_DIR, "Table7f_tumor_colocalization_glmm.csv"), row.names = FALSE)
cat("Figure 7f sample-level GLMM:\n")
print(t7eh[, c("panel", "subtype", "log_odds_DKO_vs_WT", "se", "P_LRT", "P_adj_BH")], row.names = FALSE)

# ==============================================================================
# 7. Figure 7g — spatial maps of all samples: CD8+ T C1 / C2 / C3 over tumor
# ==============================================================================
# 3 equal rows x 7 columns (samples in 7c's order: WT by tumor count, then DKO).
# Every map uses 7c's common square window (cells centred on each tissue's
# bounding box), so one scale bar, under the first column, applies to all.
F7I_SAMPLES     <- unlist(f7a_order, use.names = FALSE)
F7I_CLUSTERS    <- c("C1", "C2", "C3")
F7I_ROWS        <- paste("CD8+ T", F7I_CLUSTERS)   # each cluster row overlaid on tumor
# Titles over the sample columns of each condition (plotmath)
F7I_GROUP_TITLES <- setNames(c("'sgNT 4T1'",
                               "italic(Mlh1)^'\u2212/\u2212'*','~italic(Msh2)^'\u2212/\u2212'~'4T1'"),
                             c(REFERENCE_CONDITION, TEST_CONDITION))
F7I_COLORS      <- c("Tumor" = "#1565C0",
                     setNames(F7C_COLORS[F7I_CLUSTERS], paste("CD8+ T", F7I_CLUSTERS)))   # as 7d
F7I_ROW_COLORS  <- F7I_COLORS
F7I_PTSIZE      <- c("Tumor" = 1.0, setNames(rep(2.2, length(F7I_CLUSTERS)), paste("CD8+ T", F7I_CLUSTERS)))
F7I_DPI         <- 300   # = PNG resolution, so sparse T-cell points are not thinned by downscaling
F7I_WIDTH       <- PAGE_WIDTH
F7I_LABEL_W     <- 0.2   # in, row-label column
F7I_TITLE_H     <- 0.2   # in, condition-title row
F7I_SCALEBAR_H  <- 0.14  # in, scale-bar row
F7I_SCALEBAR_UM <- 500
F7I_PANEL_IN    <- (F7I_WIDTH - F7I_LABEL_W) / length(F7I_SAMPLES)
f7i_height      <- F7I_TITLE_H + length(F7I_ROWS) * F7I_PANEL_IN + F7I_SCALEBAR_H

# Populations as in 20_01: Tier1 tumor; QC-pass CD8+ T cells by res 0.5 cluster
tc_cl_map <- as.character(tc_assign$cluster[match(rownames(cells), tc_assign$cell)])
cells$pop_map <- ifelse(cells$celltype == "Tumor", "Tumor",
                      ifelse(tc_cl_map %in% F7I_CLUSTERS, paste("CD8+ T", tc_cl_map), NA))
cat("Figure 7g cells per sample:\n")
print(table(factor(cells$sample, levels = F7I_SAMPLES), cells$pop_map))

f7i_bg <- theme(plot.background = element_rect(fill = "black", colour = NA),
                panel.background = element_rect(fill = "black", colour = NA),
                plot.margin = margin(0.5, 0.5, 0.5, 0.5))
f7i_px <- round(F7I_PANEL_IN * F7I_DPI)

f7i_map <- function(s, row) {
  d <- cells[cells$sample == s, ]
  pops <- unique(c("Tumor", row))             # tumor alone, or a cluster over tumor
  p <- ggplot(d, aes(x, y)) +
    geom_scattermore(colour = "grey30", pointsize = 0.8, pixels = c(f7i_px, f7i_px))
  for (pp in pops) {                          # tumor first, the cluster on top
    p <- p + geom_scattermore(data = d[d$pop_map %in% pp, ], colour = F7I_COLORS[[pp]],
                              pointsize = F7I_PTSIZE[[pp]], pixels = c(f7i_px, f7i_px))
  }
  p + coord_fixed(xlim = lims, ylim = lims, expand = FALSE) + theme_void() + f7i_bg
}
f7i_text <- function(label, colour = "white", angle = 0) {
  ggplot() +
    annotate("text", x = 0.5, y = 0.5, label = label, colour = colour, angle = angle,
             size = FIG_TEXT_PT / .pt, family = FIG_FONT) +
    coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE) + theme_void() + f7i_bg
}
f7i_blank <- ggplot() + theme_void() + f7i_bg
# Same x range as the maps, so the bar's length is in the maps' µm
f7i_scalebar <- ggplot() +
  annotate("segment", x = lims[1] + 0.06 * diff(lims), xend = lims[1] + 0.06 * diff(lims) + F7I_SCALEBAR_UM,
           y = 0.7, yend = 0.7, colour = "white", linewidth = 0.4, lineend = "butt") +
  annotate("text", x = lims[1] + 0.06 * diff(lims) + F7I_SCALEBAR_UM + 0.04 * diff(lims), y = 0.7,
           label = paste(F7I_SCALEBAR_UM, "µm"), colour = "white", hjust = 0,
           size = (FIG_TEXT_PT - 1) / .pt, family = FIG_FONT) +
  coord_cartesian(xlim = lims, ylim = c(0, 1), expand = FALSE, clip = "off") + theme_void() + f7i_bg

# Colour key for the tumor cells, in the scale-bar row under the last column
f7i_tumor_key <- ggplot() +
  annotate("point", x = 0.45, y = 0.7, shape = 15, size = 1.6, colour = F7I_COLORS[["Tumor"]]) +
  annotate("text", x = 0.52, y = 0.7, label = "Tumor", hjust = 0, colour = "white",
           size = (FIG_TEXT_PT - 1) / .pt, family = FIG_FONT) +
  coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE, clip = "off") + theme_void() + f7i_bg
# Condition titles: one plot across all sample columns (x in column units), each
# title centred over its condition's columns with a line underneath
f7i_n_cond <- lengths(f7a_order)
f7i_cond_x <- cumsum(c(0, f7i_n_cond))
f7i_titles <- ggplot() +
  annotate("segment", x = f7i_cond_x[-length(f7i_cond_x)] + 0.08, xend = f7i_cond_x[-1] - 0.08,
           y = 0.12, yend = 0.12, colour = "white", linewidth = 0.3) +
  annotate("text", x = (f7i_cond_x[-length(f7i_cond_x)] + f7i_cond_x[-1]) / 2, y = 0.55,
           label = unname(F7I_GROUP_TITLES[names(f7a_order)]), parse = TRUE, colour = "white",
           size = FIG_TITLE_PT / .pt, family = FIG_FONT) +
  coord_cartesian(xlim = c(0, length(F7I_SAMPLES)), ylim = c(0, 1), expand = FALSE, clip = "off") +
  theme_void() + f7i_bg

f7i_cells <- c(
  unlist(lapply(F7I_ROWS, function(r)
    c(list(f7i_text(r, F7I_ROW_COLORS[[r]], angle = 90)), lapply(F7I_SAMPLES, f7i_map, row = r))),
    recursive = FALSE),
  list(f7i_blank, f7i_scalebar), rep(list(f7i_blank), length(F7I_SAMPLES) - 2), list(f7i_tumor_key))
f7i_grid <- wrap_plots(f7i_cells, ncol = length(F7I_SAMPLES) + 1,
                       widths = c(F7I_LABEL_W, rep(F7I_PANEL_IN, length(F7I_SAMPLES))),
                       heights = c(rep(F7I_PANEL_IN, length(F7I_ROWS)), F7I_SCALEBAR_H))
f7i_top <- f7i_blank + f7i_titles +
  plot_layout(widths = c(F7I_LABEL_W, F7I_PANEL_IN * length(F7I_SAMPLES)))
f7i <- (f7i_top / f7i_grid) +
  plot_layout(heights = c(F7I_TITLE_H, length(F7I_ROWS) * F7I_PANEL_IN + F7I_SCALEBAR_H)) &
  theme(plot.background = element_rect(fill = "black", colour = NA))
save_pdf_png(f7i, file.path(FIG_DIR, "Figure7g_CD8T_clusters_tumor_spatial_maps"),
             width = F7I_WIDTH, height = f7i_height)
cat(sprintf("Figure 7g: %.2f x %.2f in, maps %.2f in\n", F7I_WIDTH, f7i_height, F7I_PANEL_IN))

# ==============================================================================
# 8. Figure 7h — DKO vs WT DEGs in the Tumor Core domain (volcano)
# ==============================================================================
F7K_DOMAIN <- "3"                      # Tumor Core (DOMAIN_NAMES)
F7K_WIDTH  <- PAGE_WIDTH - F7A_MAPS_W - 0.05   # in, row 4 on its own
F7K_HEIGHT <- f7j_height

deg <- read.csv(file.path(PROJECT_DIR, "output", "R", "04_DEG_merged_domains", "per_domain",
                          sprintf("DEG_merged_domain_%s_%s.csv", F7K_DOMAIN,
                                  DOMAIN_NAMES[[F7K_DOMAIN]])))
deg <- deg[!is.na(deg$padj), ]
n_dir <- table(factor(deg$significance, levels = c("Down in DKO", "NS", "Up in DKO")))
f7k <- volcano_plot(deg, sprintf("%s: %s vs %s", disp_domain(DOMAIN_NAMES[[F7K_DOMAIN]]), TEST_CONDITION,
                                 DISPLAY_REFERENCE))
save_pdf_png(f7k, file.path(FIG_DIR, "Figure7h_tumor_core_DEG_volcano"),
             width = F7K_WIDTH, height = F7K_HEIGHT)

# Table 7h: all genes tested in the Tumor Core domain, DEGs first
t7k <- deg[order(deg$significance == "NS", deg$padj),
           c("gene", "baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj",
             "significance")]
names(t7k) <- c("gene", "base_mean", "log2FC_DKO_vs_WT", "lfcSE", "Wald_stat", "P",
                "P_adj_BH", "call")
write.csv(t7k, file.path(TAB_DIR, "Table7h_tumor_core_DEG.csv"), row.names = FALSE)
cat(sprintf("Figure 7h: %d genes tested, %d up / %d down in DKO\n", nrow(deg),
            n_dir[["Up in DKO"]], n_dir[["Down in DKO"]]))

# ==============================================================================
# 9. Figure 7 layout preview — panel PNGs placed on one page at their own sizes
# ==============================================================================
F7_ROWS <- list(   # rows of columns; a column's panels are stacked top to bottom
  list(c(a = "Figure7ab_celltype_proportions"), c(c = "Figure7c_spatial_domains_black")),
  list(c(d = "Figure7d_CD8T_umap"), c(e = "Figure7e_CD8T_curated_markers"),
       c(f = "Figure7f_CD8T_tumor_colocalization")),
  list(c(g = "Figure7g_CD8T_clusters_tumor_spatial_maps")),
  list(c(h = "Figure7h_tumor_core_DEG_volcano")))
F7_DARK   <- c("c", "g")                   # panels on black: white letters
# Second letters inside two-panel files, at (x, y) fractions of the file's size
F7_EXTRA  <- list(a = list(b = c(F7B_B_X, 0)))
F7_MARGIN <- 0.1                           # in, page margin
F7_GAP    <- 0.05                          # in, between rows and panels

img_in <- function(m) c(w = ncol(m), h = nrow(m)) / 300    # save_pdf_png writes 300 dpi
prev_img <- lapply(F7_ROWS, function(r) lapply(r, function(col)
  lapply(col, function(f) png::readPNG(file.path(FIG_DIR, paste0(f, ".png"))))))
col_w <- function(col) max(sapply(col, function(m) img_in(m)[["w"]]))
col_h <- function(col) sum(sapply(col, function(m) img_in(m)[["h"]])) + F7_GAP * (length(col) - 1)
row_h <- sapply(prev_img, function(r) max(sapply(r, col_h)))
row_w <- sapply(prev_img, function(r) sum(sapply(r, col_w)) + F7_GAP * (length(r) - 1))
page_w <- max(row_w) + 2 * F7_MARGIN
page_h <- sum(row_h) + F7_GAP * (length(row_h) - 1) + 2 * F7_MARGIN

panel_letter <- function(l, x, y, dark) {
  grid::grid.text(toupper(l), x = unit(x + 0.02, "in"), y = unit(y - 0.02, "in"), just = c("left", "top"),
                  gp = grid::gpar(fontfamily = FIG_FONT, fontface = "bold", fontsize = 8,
                                  col = if (dark) "white" else "black"))
}
cairo_pdf(file.path(FIG_DIR, "Figure7_layout_preview.pdf"), width = page_w, height = page_h)
grid::grid.newpage()
y_row <- page_h - F7_MARGIN
for (k in seq_along(prev_img)) {
  x <- F7_MARGIN
  for (col in prev_img[[k]]) {
    y <- y_row
    for (p in names(col)) {
      sz <- img_in(col[[p]])
      grid::grid.raster(col[[p]], x = unit(x, "in"), y = unit(y, "in"), width = unit(sz[["w"]], "in"),
                        height = unit(sz[["h"]], "in"), just = c("left", "top"))
      panel_letter(p, x, y, p %in% F7_DARK)
      for (l in names(F7_EXTRA[[p]]))
        panel_letter(l, x + F7_EXTRA[[p]][[l]][1] * sz[["w"]],
                     y - F7_EXTRA[[p]][[l]][2] * sz[["h"]], FALSE)
      y <- y - sz[["h"]] - F7_GAP
    }
    x <- x + col_w(col) + F7_GAP
  }
  y_row <- y_row - row_h[k] - F7_GAP
}
invisible(dev.off())
cat(sprintf("Figure 7 preview: %.2f x %.2f in; row widths %s in, row heights %s in\n", page_w, page_h,
            paste(sprintf("%.2f", row_w), collapse = ", "), paste(sprintf("%.2f", row_h), collapse = ", ")))

writeLines(capture.output(sessionInfo()), file.path(FIG_DIR, "sessionInfo_part1.txt"))
