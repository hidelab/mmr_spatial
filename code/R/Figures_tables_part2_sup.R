# Figures_tables_part2_sup.R
# Publication figures and tables, part 2: supplementary figures and tables.
# Same style and conventions as Figures_tables_part1.R (Nature / Cell: Arial,
# 6-7 pt text, 0.25 pt lines, 183 mm page width); results are read from the
# analysis scripts' saved outputs, not recomputed. The reference condition is
# "WT" in the data and shown as "sgNT" in the figures (disp(); WT1 -> sgNT1);
# tables keep "WT". Spatial domains are shown as Tumor Core, Immune Shell, Distal
# Stroma and Normal Mammary (disp_domain(); DOMAIN_NAMES in the data and outputs).
#
# All composition panels show percentages (0-100), not proportions.
#
# Figure Sa: empty placeholder (panel to be provided), left of Sb in the compiled
#   figure (FS_A_WIDTH x the Sb row height); drawn as a dashed grey outline.
# Figure Sb: spatial maps of Tier1 cell types for every sample (formerly Figure
#   7a), in Figure 7c's layout: WT row, DKO row, samples within a row by number of
#   Tier1 "Tumor" cells (most first), one common square window so the single scale
#   bar applies to every panel. Saved with a white and with a black background
#   (compiled: white).
# Figure Sc: Tier1 cell-type percentages per sample (stacked bar), as 01_01's
#   celltype_proportions_per_sample; samples by condition, then tumor-cell
#   percentage (highest first), total cells (thousands)
#   per sample above each bar. (The non-immune percentages, formerly Sc, are
#   Figure 7b in part 1.)
# Figure Sd: cell-type composition of each spatial domain, sgNT and DKO
#   separately (cells pooled over the samples of a condition; formerly Figure 7d
#   in part 1): each column (domain x condition) sums to 100%, i.e. the share of
#   the domain's cells that are each Tier1 cell type; tiles labelled in %. Cell
#   types down (FSCD_ROW_ORDER: tumor, myofibroblasts, fibroblasts, Mac01-03,
#   lymphoid, DCs, other immune, other non-immune); columns grouped by domain
#   (Tumor Core, Immune Shell, Distal Stroma; Normal Mammary left out), sgNT left
#   of DKO within each.
# Figure Se: "Selected spatially-aware DE genes" (formerly Sc), heatmap of the CD8+ T genes
#   whose expression along tumor proximity differs between DKO and WT (15_04
#   pseudobulk NB-GAM, BH-FDR < 0.1), restricted to the functional categories in
#   FSC_SELECTED (all but "Other"); same categories and order as the 15_04
#   trajectory heatmap (Figure AuxJ); the full gene set is Figure AuxK. Cells:
#   Tier1 CD8+ T passing the cell QC, as 15_04. Columns sgNT, DKO. Fill = log2 of
#   the condition's mean normalized expression over the gene's geometric mean of
#   the two conditions (= +/- log2FC / 2), magma, capped at -1 and 1; % of cells
#   expressing in the table.
# (The per-sample CD8+ T colocalization, domain-percentage and tumor proximity
#   panels, formerly Sc, Sd and Se, are Figures AuxG-AuxI in figures_auxiliary.R;
#   the Tumor Core pathway modules are Figure 7d.)
# (The Cxcr6 / Fasl CD8+ T spatial maps, formerly Sd and Se, were removed.)
# Compiled supplementary figure (FigureS_compiled): a (placeholder) | b (Sb, white);
#   c (Sc) over d (Sd) | e (Se). Letters b-e match the panel file names.
# Object names in the code (si, FSI_*, FSC_*, p_sc, ...) keep the panel letters of
# earlier layouts (si/FSI_/FSC_/p_sc = Se; FSCD_* = Sd); file and table names use
# the current letters.
#
# Input:  (all inputs are read from FIGDATA_DIR = output/R/figure_data, written by
#         Figures_tables_part0_dataprep.R from the files below)
#         output/R/DKO_banksy_merged.rds (Tier1_celltype, sample, condition,
#         banksy_domain_name, "spatial" reduction in µm; as part 0's
#         fig_cells.rds and fig_cd8.rds)
#         output/R/15_tumor_trajectory_working/CD8pos_T/trajectory_heatmap_data_pseudobulk_nb.rds
# Output: output/figures/FigureSb_spatial_celltypes_{white,black}.{pdf,png}
#         output/figures/FigureSc_celltype_percentages_per_sample.{pdf,png}
#         output/figures/FigureSd_domain_celltype_composition.{pdf,png}
#         output/figures/FigureSe_CD8T_selected_spatial_DE_genes.{pdf,png}
#         output/figures/FigureS_compiled.{pdf,png}
#         output/figures/high-res compiled/FigureS_compiled.pdf
#         output/tables/TableSb_spatial_celltypes_cells.csv
#         output/tables/TableSc_celltype_percentages_per_sample.csv
#         output/tables/TableSd_domain_celltype_composition.csv
#         output/tables/TableSe_CD8T_selected_spatial_DE_genes.csv

library(Seurat)
library(ggplot2)
library(patchwork)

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

# --- Figure-wide style (Nature / Cell), as part 1 ------------------------------
FIG_FONT     <- "Arial"
FIG_TEXT_PT  <- 7     # all text (Arial 7 pt)
FIG_SMALL_PT <- 6     # dense labels (gene names, tile numbers, repelled labels)
FIG_LETTER_PT <- 7    # panel letters (bold)
FIG_TITLE_PT <- 7     # panel titles, axis titles
FIG_DPI      <- 600   # raster resolution of the point layers in the PDF
PAGE_WIDTH   <- 7.2   # in, 183 mm two-column page

BG_THEMES <- list(
  white = list(bg = "white", fg = "black"),
  black = list(bg = "black", fg = "white")
)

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

# ==============================================================================
# 1. Data
# ==============================================================================
# All cells (fig_cells.rds) and the CD8+ T Seurat subset (fig_cd8.rds), from part 0
fig_cells <- readRDS(file.path(FIGDATA_DIR, "fig_cells.rds"))

meta <- data.frame(
  sample    = factor(fig_cells$sample, levels = names(SAMPLE_COLORS)),
  condition = factor(fig_cells$condition, levels = c(REFERENCE_CONDITION, TEST_CONDITION)),
  celltype  = factor(fig_cells$Tier1_celltype, levels = TIER1_ORDER),
  domain    = factor(fig_cells$banksy_domain_name, levels = DOMAIN_ORDER),
  x         = fig_cells$x,   # µm (Figure Sb)
  y         = fig_cells$y,
  row.names = fig_cells$cell
)
stopifnot(!anyNA(meta))

# CD8+ T cells of 15_04's trajectory (Figure Se): Tier1 "CD8+ T" passing the
# cell QC; log-normalized as in 03_01 (only if "data" holds raw counts)
cd8_cells <- fig_cells$cell[fig_cells$Tier1_celltype == "CD8+ T" &
                              fig_cells$total_counts >= MIN_TOTAL_COUNTS &
                              fig_cells$n_genes_by_counts >= MIN_GENES_DETECTED]
fig_cd8 <- readRDS(file.path(FIGDATA_DIR, "fig_cd8.rds"))
stopifnot(all(cd8_cells %in% colnames(fig_cd8)))
cd8 <- subset(fig_cd8, cells = cd8_cells)
if (identical(GetAssayData(cd8, assay = "RNA", layer = "data"),
              GetAssayData(cd8, assay = "RNA", layer = "counts"))) {
  cd8 <- NormalizeData(cd8, assay = "RNA")
}
rm(fig_cd8, fig_cells); invisible(gc())

# ==============================================================================
# 2. Figure Sb — spatial cell-type maps (formerly Figure 7a)
# ==============================================================================
# Same layout as Figure 7c in part 1: WT row, DKO row, samples within a row by
# number of Tier1 "Tumor" cells (most first); every tissue centred on its bounding
# box in one common square window, so the single scale bar (in the first empty
# slot) applies to every panel.
FSA_NCOL        <- 4      # panels per row (max samples per condition)
FSA_MAPS_W      <- 3.6    # in, 2 x 4 grid of maps
FSA_LEGEND_W    <- 1.05   # in, legend column right of the maps
FSA_WIDTH       <- FSA_MAPS_W + FSA_LEGEND_W
FSA_PTSIZE      <- 1.6    # scattermore point size (pixels at FIG_DPI)
FSA_SCALEBAR_UM <- 500
FSA_PAD         <- 1.03   # margin around the largest tissue

sa <- meta[, c("sample", "condition", "celltype", "x", "y")]
sa$cell_id <- rownames(meta)
tumor_n <- tapply(sa$celltype == "Tumor", as.character(sa$sample), sum)
sa_order <- lapply(c(REFERENCE_CONDITION, TEST_CONDITION), function(cond) {
  s <- unique(as.character(sa$sample[sa$condition == cond]))
  s[order(-tumor_n[s])]
})
stopifnot(all(lengths(sa_order) <= FSA_NCOL), sum(FSA_NCOL - lengths(sa_order)) >= 1)
sa_slots <- unlist(lapply(sa_order, function(s) c(s, rep(NA, FSA_NCOL - length(s)))))
for (s in unique(sa$sample)) {
  i <- sa$sample == s
  sa$x[i] <- sa$x[i] - mean(range(sa$x[i]))
  sa$y[i] <- sa$y[i] - mean(range(sa$y[i]))
}
sa_half <- FSA_PAD * max(abs(c(sa$x, sa$y)))
sa_lims <- c(-sa_half, sa_half)
sa_panel_in <- FSA_MAPS_W / FSA_NCOL
sa_px <- round(sa_panel_in * FIG_DPI)
FSA_HEIGHT <- 2 * (sa_panel_in + 0.13)   # two rows of square panels + titles
set.seed(SEED)
sa <- sa[sample(nrow(sa)), ]             # shuffled draw order: no cell type always hidden
sa_colors <- TIER1_COLORS[TIER1_ORDER]

# One sample panel (NA = empty slot)
fsa_panel <- function(s, style, scale_bar = FALSE) {
  d <- if (is.na(s)) sa[0, ] else sa[sa$sample == s, ]
  p <- ggplot(d, aes(x, y)) +
    scattermore::geom_scattermore(aes(colour = celltype), pointsize = FSA_PTSIZE,
                                  pixels = c(sa_px, sa_px), interpolate = FALSE) +
    # Invisible layer that carries the legend (scattermore draws no keys)
    geom_point(data = data.frame(x = NA_real_, y = NA_real_,
                                 celltype = factor(names(sa_colors), levels = names(sa_colors))),
               aes(colour = celltype), na.rm = TRUE) +
    scale_colour_manual(values = sa_colors, limits = names(sa_colors), drop = FALSE,
                        labels = disp_celltype, name = "Cell type") +
    coord_fixed(xlim = sa_lims, ylim = sa_lims, expand = FALSE) +
    labs(title = if (is.na(s)) " " else disp(s)) +
    theme_void(base_family = FIG_FONT) +
    theme(plot.title = element_text(size = FIG_TITLE_PT, colour = style$fg, hjust = 0.5,
                                    margin = margin(b = 2)),
          plot.background = element_rect(fill = style$bg, colour = NA),
          panel.background = element_rect(fill = style$bg, colour = NA),
          plot.margin = margin(1, 1, 1, 1))
  if (scale_bar)
    p <- p +
      annotate("segment", x = -FSA_SCALEBAR_UM / 2, xend = FSA_SCALEBAR_UM / 2, y = 0, yend = 0,
               colour = style$fg, linewidth = 0.5, lineend = "butt") +
      annotate("text", x = 0, y = 0.07 * diff(sa_lims), label = paste0(FSA_SCALEBAR_UM, " µm"),
               hjust = 0.5, vjust = 0, size = FIG_TEXT_PT / .pt, colour = style$fg, family = FIG_FONT)
  p
}
fsa_figure <- function(style) {
  sb_slot <- which(is.na(sa_slots))[1]
  maps <- wrap_plots(lapply(seq_along(sa_slots), function(k)
    fsa_panel(sa_slots[k], style, scale_bar = isTRUE(k == sb_slot))), ncol = FSA_NCOL)
  (maps | guide_area()) + plot_layout(guides = "collect", widths = c(FSA_MAPS_W, FSA_LEGEND_W)) &
    guides(colour = guide_legend(ncol = 1, override.aes = list(size = 1.8))) &
    theme(legend.position = "right",
          legend.title = element_text(size = FIG_TITLE_PT, colour = style$fg, family = FIG_FONT),
          legend.title.position = "top",
          legend.text = element_text(size = FIG_TEXT_PT, colour = style$fg, family = FIG_FONT,
                                     margin = margin(l = 1)),
          legend.key.size = unit(7, "pt"),
          legend.key.spacing.y = unit(0, "pt"),
          legend.background = element_rect(fill = style$bg, colour = NA),
          legend.key = element_rect(fill = style$bg, colour = NA),
          legend.margin = margin(0, 0, 0, 0),
          plot.background = element_rect(fill = style$bg, colour = NA))
}
for (bg in names(BG_THEMES))
  save_pdf_png(fsa_figure(BG_THEMES[[bg]]), file.path(FIG_DIR, paste0("FigureSb_spatial_celltypes_", bg)),
               width = FSA_WIDTH, height = FSA_HEIGHT)
cat(sprintf("Figure Sb: %.2f x %.2f in; order %s\n", FSA_WIDTH, FSA_HEIGHT,
            paste(na.omit(sa_slots), collapse = ", ")))

# Table Sb: one row per cell, everything needed to redraw Figure Sb.
#   x_um, y_um   coordinates as plotted (µm, centred on each tissue's bounding box)
# Rows are in figure panel order, then in plotting order (later rows drawn on top).
# Every panel uses the same square window, x and y in [-sa_half, sa_half].
t_sa <- data.frame(cell_id   = sa$cell_id,
                   sample    = as.character(sa$sample),
                   condition = as.character(sa$condition),
                   cell_type = disp_celltype(as.character(sa$celltype)),
                   color_hex = unname(TIER1_COLORS[as.character(sa$celltype)]),
                   x_um      = round(sa$x, 2),
                   y_um      = round(sa$y, 2))
stopifnot(!anyNA(t_sa))
t_sa <- t_sa[order(match(t_sa$sample, sa_slots), seq_len(nrow(t_sa))), ]
data.table::fwrite(t_sa, file.path(TAB_DIR, "TableSb_spatial_celltypes_cells.csv"))

# ==============================================================================
# 3. Figure Sc — cell-type percentages per sample
# ==============================================================================
FSB_WIDTH  <- 3.5   # in
FSB_HEIGHT <- 2.8   # in

# Samples by condition (WT, DKO), then tumor-cell percentage (highest first)
tumor_pct <- tapply(meta$celltype == "Tumor", as.character(meta$sample), mean)
sb_order <- unlist(lapply(list(WT_SAMPLES, DKO_SAMPLES), function(s) s[order(-tumor_pct[s])]))
sb_counts <- table(factor(as.character(meta$sample), levels = sb_order), meta$celltype)
sb_df <- as.data.frame(100 * prop.table(sb_counts, margin = 1))
colnames(sb_df) <- c("sample", "celltype", "percent")
sb_df$n <- as.vector(sb_counts)
sb_n <- data.frame(sample = factor(rownames(sb_counts), levels = sb_order),
                   n = rowSums(sb_counts))

p_sb <- ggplot(sb_df, aes(sample, percent, fill = celltype)) +
  geom_col(width = 0.8, colour = "white", linewidth = 0.1) +
  geom_text(data = sb_n, aes(sample, 100, label = sprintf("%.1fk", n / 1000)),
            inherit.aes = FALSE, vjust = -0.5, size = FIG_TEXT_PT / .pt, family = FIG_FONT) +
  scale_fill_manual(values = TIER1_COLORS, breaks = TIER1_ORDER, labels = disp_celltype,
                    name = "Cell type") +
  scale_x_discrete(labels = disp) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.07)), breaks = seq(0, 100, 25)) +
  labs(x = NULL, y = "Cells (%)") +
  theme_fig() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
        legend.key.size = unit(6, "pt"))

save_pdf_png(p_sb, file.path(FIG_DIR, "FigureSc_celltype_percentages_per_sample"),
             width = FSB_WIDTH, height = FSB_HEIGHT)
cat(sprintf("Figure Sc: %.1f x %.1f in, saved to %s\n", FSB_WIDTH, FSB_HEIGHT, FIG_DIR))

# Table Sc: cells and percentages per sample x cell type, in figure order
t_sb <- data.frame(sample     = sb_df$sample,
                   condition  = ifelse(sb_df$sample %in% WT_SAMPLES, REFERENCE_CONDITION,
                                       TEST_CONDITION),
                   cell_type  = disp_celltype(as.character(sb_df$celltype)),
                   n_cells    = sb_df$n,
                   percent    = sb_df$percent)
t_sb <- t_sb[order(t_sb$sample, t_sb$cell_type), ]
write.csv(t_sb, file.path(TAB_DIR, "TableSc_celltype_percentages_per_sample.csv"), row.names = FALSE)

# ==============================================================================
# 4. Figure Sd — cell-type composition of each spatial domain, sgNT and DKO
#    (columns sum to 100%; formerly Figure 7d)
# ==============================================================================
FSCD_DOMAINS  <- setdiff(DOMAIN_ORDER, names(DOMAIN_DISPLAY)[DOMAIN_DISPLAY == "Normal Mammary"])
FSCD_WIDTH    <- 2.25                             # in, cell types down, domain x condition across
FSCD_HEIGHT   <- 2.8                              # in
FSCD_STRIP_CH <- 8                                # domain label line length (characters)
# Row order (top to bottom): tumor, myofibroblasts, fibroblasts, macrophages
# (Mac01-03), lymphoid cells, DCs, other immune cells, other non-immune cells
FSCD_ROW_ORDER <- c("Tumor", "Myofibroblast", "Fibroblast",
                    "Macrophage (Cxcl16+)", "Macrophage (Arg1+)", "Macrophage (Mrc1+)",
                    "CD8+ T", "Treg", "NK",
                    "cDC1", "pDC", "DC (Ccr7+)",
                    "Neutrophil", "Mast Cell",
                    "Basal/Luminal", "Endothelial Cell", "Adipocyte")
stopifnot(setequal(FSCD_ROW_ORDER, TIER1_ORDER))
FSCD_COLORS   <- c("#FFFFFF", "#A8D8E8", "#4A9FBC")   # as 02_03

# Cells pooled over the samples of each condition: % of the domain's cells per
# cell type
dom_counts <- table(factor(as.character(meta$domain), levels = FSCD_DOMAINS),
                    meta$condition, meta$celltype)
dom_df <- as.data.frame(dom_counts, responseName = "n")
names(dom_df)[1:3] <- c("domain", "condition", "celltype")
dom_df$n_domain <- ave(dom_df$n, dom_df$domain, dom_df$condition, FUN = sum)
dom_df$percent  <- 100 * dom_df$n / dom_df$n_domain
stopifnot(all(abs(tapply(dom_df$percent, list(dom_df$domain, dom_df$condition), sum) - 100) < 1e-8))
dom_df$condition <- factor(dom_df$condition, levels = c(REFERENCE_CONDITION, TEST_CONDITION))  # sgNT left
dom_df$celltype  <- factor(as.character(dom_df$celltype), levels = FSCD_ROW_ORDER)

dom_plot <- dom_df
dom_plot$domain <- factor(disp_domain(as.character(dom_plot$domain)),
                          levels = disp_domain(FSCD_DOMAINS))
p_scd <- ggplot(dom_plot, aes(condition, celltype, fill = percent)) +
  geom_tile(colour = "grey70", linewidth = 0.15) +
  geom_text(aes(label = sprintf("%.0f", percent)), size = FIG_SMALL_PT / .pt,
            family = FIG_FONT) +
  facet_grid(. ~ domain, labeller = labeller(domain = label_wrap_gen(FSCD_STRIP_CH))) +
  scale_fill_gradientn(colours = FSCD_COLORS, limits = c(0, 100), name = "% of domain") +
  scale_x_discrete(expand = c(0, 0), labels = disp) +
  scale_y_discrete(expand = c(0, 0), limits = rev, labels = disp_celltype) +   # first cell type on top
  labs(x = NULL, y = NULL, title = "Cell-type composition of spatial domains") +
  theme_fig() +
  theme(axis.line = element_blank(),
        axis.ticks = element_blank(),
        axis.text.x = element_text(size = FIG_SMALL_PT, angle = 90, hjust = 1, vjust = 0.5),
        strip.background = element_blank(),
        strip.text.x = element_text(size = FIG_TEXT_PT, lineheight = 0.9, margin = margin(b = 2)),
        strip.clip = "off",
        panel.spacing.x = unit(2, "pt"),
        legend.position = "bottom",
        legend.direction = "horizontal",
        legend.title.position = "left",
        legend.title = element_text(size = FIG_TEXT_PT, vjust = 1, margin = margin(r = 4)),
        legend.location = "plot",
        legend.justification = "center",
        legend.margin = margin(0, 0, 0, 0),
        legend.box.spacing = unit(3, "pt"),
        plot.margin = margin(1, 3, 3, 3)) +   # panel letter on the title line, left of the title
  guides(fill = guide_colourbar(barwidth = unit(60, "pt"), barheight = unit(5, "pt")))
save_pdf_png(p_scd, file.path(FIG_DIR, "FigureSd_domain_celltype_composition"),
             width = FSCD_WIDTH, height = FSCD_HEIGHT)

# Table Sd: cells and percentages per domain x condition x cell type, in figure order
t_scd <- data.frame(domain            = disp_domain(as.character(dom_df$domain)),
                    condition         = as.character(dom_df$condition),
                    cell_type         = disp_celltype(as.character(dom_df$celltype)),
                    n_cells           = dom_df$n,
                    n_cells_domain    = dom_df$n_domain,
                    percent_of_domain = dom_df$percent)
t_scd <- t_scd[order(match(dom_df$domain, FSCD_DOMAINS),
                     match(as.character(dom_df$condition), c(REFERENCE_CONDITION, TEST_CONDITION)),
                     as.integer(dom_df$celltype)), ]
write.csv(t_scd, file.path(TAB_DIR, "TableSd_domain_celltype_composition.csv"), row.names = FALSE)
cat(sprintf("Figure Sd: %.2f x %.2f in; cells per domain x condition:\n", FSCD_WIDTH, FSCD_HEIGHT))
print(apply(dom_counts, 1:2, sum))

# ==============================================================================
# 5. Figure Se — heatmap of selected CD8+ T tumor-proximity genes (15_04),
#    grouped by function, sgNT vs DKO
# ==============================================================================
# Functional category of each gene, in plotting order (top to bottom); a copy is
# in figures_auxiliary.R (Figure AuxJ heatmap), keep the two in sync. Edit by
# hand: a gene may be in at most one category; heatmap genes not listed here go
# to FSI_OTHER at the bottom; listed genes that are not in the heatmap (e.g.
# after a 15_04 re-run) are skipped with a message.
FSI_CATEGORIES <- list(
  "Cytotoxic effectors"     = c("Prf1", "Gzma", "Nkg7", "Fasl", "Tnfsf10"),
  "TCR complex and signaling" = c("Cd3e", "Cd8a", "Cd8b1", "Lck", "Lat", "Lcp2", "Ptprc",
                                  "Ptpn6", "Nfatc1"),
  "Costimulatory molecules" = c("Icos", "Tnfsf9", "Cd48", "Tnfrsf1b", "Tnfrsf25"),
  "Checkpoint molecules"    = c("Ctla4", "Cd274"),
  "Chemokines and receptors" = c("Ccl5", "Ccl2", "Ccl7", "Cxcl3", "Ccr2", "Ccr5", "Cxcr6"),
  "Cytokines and receptors" = c("Il16", "Lif", "Osm", "Il18r1", "Il4ra", "Il3ra", "Il6st",
                                "Ifnar2"),
  "TGF-β/BMP signaling" = c("Tgfb3", "Bmp4", "Acvr1b", "Smad4", "Lrrc32"),
  "Interferon response and antigen presentation" = c("Gbp3", "Ifit1", "Ifit2", "Oas3", "Rigi",
                                                     "Nlrc5", "Tapbpl"),
  "Proliferation"           = c("Mki67")
)
FSI_OTHER     <- "Other"
FSI_CELLTYPE  <- "CD8pos_T"          # 15_04 cell-type folder
FSI_MODEL     <- "pseudobulk_nb"     # 15_04 GAM spec

TRAJ_DIR <- file.path(FIGDATA_DIR, "15_tumor_trajectory_working")
si <- readRDS(file.path(TRAJ_DIR, FSI_CELLTYPE,
                        sprintf("trajectory_heatmap_data_%s.rds", FSI_MODEL)))
stopifnot(!anyDuplicated(unlist(FSI_CATEGORIES)))
si_genes <- rownames(si$z_wt)
si_missing <- setdiff(unlist(FSI_CATEGORIES), si_genes)
if (length(si_missing))
  message("Figure Se: listed genes not in the heatmap, skipped: ",
          paste(si_missing, collapse = ", "))
si_cat <- setNames(rep(FSI_OTHER, length(si_genes)), si_genes)
for (k in names(FSI_CATEGORIES))
  si_cat[intersect(FSI_CATEGORIES[[k]], si_genes)] <- k
si_levels <- intersect(c(names(FSI_CATEGORIES), FSI_OTHER), si_cat)

# Within a category, genes from most up to most down in DKO (mean z difference)
si_diff <- rowMeans(si$z_dko - si$z_wt)
si_order <- si_genes[order(match(si_cat, si_levels), -si_diff)]

# Mean expression per condition from the CD8+ T cells of 15_04's trajectory
# (cd8). Colour = log2(condition mean / geometric mean of the gene's two
# condition means), i.e. +/- log2FC / 2 (sgNT and DKO mirror each other), on a
# common -1 to 1 scale (values beyond are capped); % of cells with >= 1 count
# in the table.
FSC_STRIP_CH <- 22                    # category label line length (characters)
FSC_ROW_PT   <- 6.2                   # pt per gene row
FSC_WIDTH    <- 2                   # in
FSC_LIM      <- 1                     # colour scale -FSC_LIM .. FSC_LIM (log2), capped
stopifnot(all(si_order %in% rownames(cd8)))
cd8_expr <- expm1(GetAssayData(cd8, assay = "RNA", layer = "data")[si_order, ])
cd8_cond <- factor(as.character(cd8$condition), levels = c(REFERENCE_CONDITION, TEST_CONDITION))

# One row per gene x condition: mean expression, % expressing, relative log2
# expression (rel_log2; +/-Inf if one condition has no expression)
bubble_data <- function(genes) {
  d <- do.call(rbind, lapply(levels(cd8_cond), function(g) {
    x <- cd8_expr[genes, cd8_cond == g, drop = FALSE]
    data.frame(gene = genes, condition = g, n_cells = ncol(x),
               mean_expr = Matrix::rowMeans(x), pct = 100 * Matrix::rowMeans(x > 0))
  }))
  d$rel_log2  <- log2(d$mean_expr) - ave(log2(d$mean_expr), d$gene, FUN = mean)
  d$rel_log2[is.nan(d$rel_log2)] <- 0                  # no expression in either condition
  d$condition <- factor(d$condition, levels = levels(cd8_cond))
  d$gene      <- factor(d$gene, levels = rev(genes))   # first gene on top
  d$category  <- factor(si_cat[as.character(d$gene)], levels = intersect(si_levels, si_cat[genes]))
  d
}

# Heatmap: genes down (grouped by category, labels left), sgNT | DKO across;
# fill = relative log2 expression (% expressing is in the table)
fsc_heatmap <- function(d, title) {
  ggplot(d, aes(condition, gene, fill = rel_log2)) +
    geom_tile(colour = "white", linewidth = 0.3) +
    facet_grid(category ~ ., scales = "free_y", space = "free_y", switch = "y",
               labeller = labeller(category = label_wrap_gen(FSC_STRIP_CH))) +
    scale_fill_viridis_c(option = "magma", limits = c(-FSC_LIM, FSC_LIM), breaks = c(-FSC_LIM, 0, FSC_LIM),
                         labels = scales::label_number(style_negative = "minus"),
                         oob = scales::squish, name = "Relative expr. (log2)") +
    scale_x_discrete(labels = disp, expand = c(0, 0)) +
    scale_y_discrete(expand = c(0, 0)) +
    labs(x = NULL, y = NULL, title = title) +
    theme_fig() +
    theme(axis.text.y = element_text(size = FIG_SMALL_PT, face = "italic"),
          axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
          axis.line = element_blank(), axis.ticks = element_blank(),
          panel.border = element_rect(fill = NA, colour = "grey60", linewidth = 0.25),
          panel.spacing.y = unit(1.5, "pt"),
          strip.background = element_blank(), strip.placement = "outside", strip.clip = "off",
          strip.text.y.left = element_text(size = FIG_TEXT_PT, colour = "black", angle = 0,
                                           hjust = 1, lineheight = 0.95),
          legend.position = "bottom", legend.title.position = "top",
          legend.title = element_text(size = FIG_TEXT_PT, colour = "black", hjust = 0.5),
          legend.justification = "center", legend.location = "plot", legend.margin = margin(0, 0, 0, 0),
          legend.box.spacing = unit(3, "pt")) +
    guides(fill = guide_colourbar(barwidth = unit(40, "pt"), barheight = unit(4, "pt")))
}
heatmap_height <- function(d) (nlevels(d$gene) * FSC_ROW_PT + (nlevels(d$category) - 1) * 1.5 + 75) / 72

# Table: one row per gene x condition, in figure order
sc_table <- function(d) {
  t <- data.frame(functional_category = d$category, gene = d$gene, condition = d$condition,
                  n_cells = d$n_cells, mean_expr_normalized = d$mean_expr,
                  pct_expressing = d$pct, rel_log2_expr = d$rel_log2,
                  log2FC_DKO_vs_WT = 2 * d$rel_log2 * ifelse(d$condition == TEST_CONDITION, 1, -1))
  t[order(match(as.character(t$gene), si_order), t$condition), ]
}

# Figure Se: the selected genes (functional categories in FSC_SELECTED; the
# full gene set is Figure AuxK)
FSC_SELECTED <- setdiff(si_levels, FSI_OTHER)
fsc_genes <- si_order[si_cat[si_order] %in% FSC_SELECTED]
sc_df <- bubble_data(fsc_genes)
p_sc <- fsc_heatmap(sc_df, "Selected spatially DE genes")
FSC_HEIGHT <- heatmap_height(sc_df)
save_pdf_png(p_sc, file.path(FIG_DIR, "FigureSe_CD8T_selected_spatial_DE_genes"),
             width = FSC_WIDTH, height = FSC_HEIGHT)
cat(sprintf("Figure Se: %d of %d genes (%d categories), %d CD8+ T cells, %.2f x %.2f in; %d genes beyond +/-%g (capped)\n",
            length(fsc_genes), length(si_order), length(FSC_SELECTED), ncol(cd8_expr),
            FSC_WIDTH, FSC_HEIGHT, length(unique(sc_df$gene[abs(sc_df$rel_log2) > FSC_LIM])), FSC_LIM))
write.csv(sc_table(sc_df), file.path(TAB_DIR, "TableSe_CD8T_selected_spatial_DE_genes.csv"),
          row.names = FALSE)

# ==============================================================================
# 6. Compiled supplementary figure — the panels above drawn on one page
# ==============================================================================
# Rows (top to bottom): a (placeholder) | b (Sb maps, white); then a left column
# with c (Sc) over d (Sd), and e (Se) on its right; the left column is as tall as
# e. Each plot object is redrawn into its box (vector), so panels take the box
# sizes, not their stand-alone file sizes.
FS_MARGIN <- 0.1                      # in, page margin
FS_GAP    <- 0.08                     # in, between rows and boxes
FS_ROW1_H <- FSA_HEIGHT               # in, a | b
FS_A_WIDTH <- PAGE_WIDTH - FSA_WIDTH - FS_GAP   # in, placeholder a, left of the Sb maps
FS_LEFT_W <- 4.2                      # in, column of c over d
FS_E_W    <- PAGE_WIDTH - FS_LEFT_W - FS_GAP    # in, e, right of the column
FS_D_H    <- FSCD_HEIGHT              # in, d
FS_C_H    <- FSC_HEIGHT - FS_GAP - FS_D_H       # in, c: the column ends with e

# Placeholder a: dashed grey outline
p_fs_a <- ggplot() +
  annotate("rect", xmin = 0, xmax = 1, ymin = 0, ymax = 1, fill = NA, colour = "grey70",
           linewidth = 0.3, linetype = "dashed") +
  coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE) + theme_void()

fs_w  <- PAGE_WIDTH
fs_y2 <- FS_ROW1_H + FS_GAP           # top of row 2
fs_boxes <- list(   # letter, plot, x, y (top-left, from page top), w, h
  list("a", p_fs_a,    0, 0, FS_A_WIDTH, FS_ROW1_H),
  list("b", fsa_figure(BG_THEMES$white), FS_A_WIDTH + FS_GAP, 0, FSA_WIDTH, FS_ROW1_H),
  list("c", p_sb,      0, fs_y2, FS_LEFT_W, FS_C_H),
  list("d", p_scd,     0, fs_y2 + FS_C_H + FS_GAP, FS_LEFT_W, FS_D_H),
  list("e", p_sc,      FS_LEFT_W + FS_GAP, fs_y2, FS_E_W, FSC_HEIGHT))
FS_DARK <- character(0)               # boxes on black: white letter (none)
fs_page_w <- fs_w + 2 * FS_MARGIN
fs_page_h <- fs_y2 + FSC_HEIGHT + 2 * FS_MARGIN

fs_draw <- function() {
  grid::grid.newpage()
  for (b in fs_boxes) {
    x <- FS_MARGIN + b[[3]]
    y <- fs_page_h - FS_MARGIN - b[[4]]
    vp <- grid::viewport(x = unit(x, "in"), y = unit(y, "in"), width = unit(b[[5]], "in"),
                         height = unit(b[[6]], "in"), just = c("left", "top"))
    if (!is.null(b[[2]])) print(b[[2]], vp = vp, newpage = FALSE)
    grid::grid.text(toupper(b[[1]]), x = unit(x + 0.02, "in"), y = unit(y - 0.02, "in"),
                    just = c("left", "top"),
                    gp = grid::gpar(fontfamily = FIG_FONT, fontface = "bold", fontsize = FIG_LETTER_PT,
                                    col = if (b[[1]] %in% FS_DARK) "white" else "black"))
  }
}
fig_pdf(file.path(FIG_DIR, "FigureS_compiled.pdf"), width = fs_page_w, height = fs_page_h)
fs_draw(); invisible(dev.off())
png(file.path(FIG_DIR, "FigureS_compiled.png"), width = fs_page_w, height = fs_page_h,
    units = "in", res = 300, type = "cairo")
fs_draw(); invisible(dev.off())
HIRES_DIR <- file.path(FIG_DIR, "high-res compiled")   # compiled PDFs of all figure scripts
dir.create(HIRES_DIR, recursive = TRUE, showWarnings = FALSE)
fig_pdf(file.path(HIRES_DIR, "FigureS_compiled.pdf"), width = fs_page_w, height = fs_page_h)
fs_draw(); invisible(dev.off())
cat(sprintf("Compiled supplementary figure: %.2f x %.2f in\n", fs_page_w, fs_page_h))

writeLines(capture.output(sessionInfo()), file.path(FIG_DIR, "sessionInfo_part2_sup.txt"))
