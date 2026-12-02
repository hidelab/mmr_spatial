# figures_auxiliary.R
# Auxiliary figures and tables (macrophage subtypes, myeloid-tumor
# colocalization). Same style and conventions as Figures_tables_part1.R and
# Figures_tables_part2_sup.R (Nature / Cell: Arial, 6-7 pt text, 0.25 pt lines,
# 183 mm page width); results are read from the analysis scripts' saved outputs,
# not recomputed. "WT" in the data is shown as "sgNT" (WT1 -> sgNT1); tables
# keep "WT".
#
# Figure AuxA: marker programs across the three macrophage subtypes (re-styled
#   from 21_01's marker_dotplot_macrophages): program genes that mark a subtype
#   by >= 1 test (pairwise FindMarkers, FindMarkers vs the other macrophages, or
#   pseudobulk DESeq2). Colour = mean log1p(counts per 10k), z-scored per gene
#   across the three subtypes; size = % of cells with >= 1 count.
# Figure AuxB: phagocytosis module score of every QC-pass macrophage (21_01;
#   Seurat module score over the panel's phagocytic receptor genes, Mrc1 left
#   out), one row per subtype, one column per sample in the Figure 7a order;
#   all other cells grey, black background; colours clipped at the 2nd-98th
#   percentile (re-styled from 21_01's phagocytosis_score_spatial).
# Figure AuxC: per-sample colocalization of Ccr7+ DCs with tumor cells (re-styled
#   from 20_01's Ccr7_DC/focal_vs_random_per_sample, as Figure Sd): log2(observed /
#   expected fraction of graph links reaching tumor), expected from random
#   non-tumor cells; grey bar = 95% null range; stars = FDR across samples.
# Figures AuxD / AuxE: colocalization score with tumor cells, DKO vs sgNT, for
#   Ccr7+ DCs and Cxcl16+ macrophages (as Figure 7f; re-styled from 20_01's
#   condition_DKOvsWT_colocalization_Tumor). P_adj = sample-level binomial GLMM,
#   BH across the myeloid family of 20_01's PAIRS. Common y range.
# Compiled figure (FigureAux_compiled): A | B | C, D, E on one page; letters A-E
#   match the panel file names.
#
# Input:  output/R/21_macrophage_subtypes/{marker_dotplot_macrophages_values,
#           phagocytosis_score_per_cell}.csv
#         output/R/15_tumor_trajectory_working/spatial_tumor_score_field_data.csv
#           (coordinates of all cells, background of AuxB)
#         output/R/20_cell_cell_colocalization/pairwise_colocalization_{DKOvsWT,per_sample}.csv
#         output/R/20_cell_cell_colocalization/{Ccr7_DC,Cxcl16_macrophage}/
#           {focal_vs_random_per_sample,focal_target_colocalization_tests}.csv
# Output: output/figures_auxiliary/FigureAux{A-E}_*.{pdf,png}, FigureAux_compiled.{pdf,png}
#         output/figures_auxiliary/tables/TableAux{A,B,C,DE}_*.csv

library(ggplot2)
library(patchwork)

source("./code/R/00_parameters.R")
source(file.path(PROJECT_DIR, "code", "R", "00_color_palette.R"))
source(file.path(PROJECT_DIR, "code", "R", "00_utils.R"))

DISPLAY_REFERENCE <- "sgNT"
disp <- function(x) sub(paste0("^", REFERENCE_CONDITION), DISPLAY_REFERENCE, x)

FIG_DIR <- file.path(PROJECT_DIR, "output", "figures_auxiliary")
TAB_DIR <- file.path(FIG_DIR, "tables")
dir.create(TAB_DIR, recursive = TRUE, showWarnings = FALSE)

MAC_DIR   <- file.path(PROJECT_DIR, "output", "R", "21_macrophage_subtypes")
COLOC_DIR <- file.path(PROJECT_DIR, "output", "R", "20_cell_cell_colocalization")
TRAJ_DIR  <- file.path(PROJECT_DIR, "output", "R", "15_tumor_trajectory_working")

SEED <- 42

# --- Figure-wide style, as parts 1 and 2 ---------------------------------------
FIG_FONT     <- "Arial"
FIG_TEXT_PT  <- 6
FIG_TITLE_PT <- 7
FIG_DPI      <- 600
PAGE_WIDTH   <- 7.2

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

MAC_TYPES   <- c("Macrophage (Cxcl16+)", "Macrophage (Arg1+)", "Macrophage (Mrc1+)")
MAC_DISPLAY <- c("Macrophage (Cxcl16+)" = "Cxcl16+ macrophage", "Macrophage (Arg1+)" = "Arg1+ macrophage",
                 "Macrophage (Mrc1+)" = "Mrc1+ macrophage")
MAC_DISPLAY2 <- sub(" ", "\n", MAC_DISPLAY)   # two-line labels for the map rows

# Sample order of Figure 7a: by condition, then tumor-cell count (descending);
# tumor counts from 20_01's per-sample table
coloc_samples <- read.csv(file.path(COLOC_DIR, "pairwise_colocalization_per_sample.csv"))
tumor_n <- with(coloc_samples[coloc_samples$target == "Tumor", ], tapply(n_target, sample, max))
SAMPLE_ORDER <- c(WT_SAMPLES[order(-tumor_n[WT_SAMPLES])], DKO_SAMPLES[order(-tumor_n[DKO_SAMPLES])])
cat("Sample order (Figure 7a):", paste(SAMPLE_ORDER, collapse = ", "), "\n")

# ==============================================================================
# 1. Figure AuxA — marker programs across the macrophage subtypes
# ==============================================================================
FAA_HEIGHT <- 3.2
PROGRAM_DISPLAY <- c(pan_myeloid = "Pan-myeloid", monocyte_derived = "Monocyte-derived",
                     resident_M2 = "Resident / M2", hypoxia = "Hypoxia", phagocytosis = "Phagocytosis",
                     inflammatory = "Inflammatory", IFN_response = "IFN response", regulatory = "Regulatory",
                     antigen_present = "Antigen pres.", mregDC = "mregDC", cDC1 = "cDC1", cDC2 = "cDC2",
                     pDC = "pDC", proliferation = "Prolif.", Cxcl16_axis = "Cxcl16")

aa <- read.csv(file.path(MAC_DIR, "marker_dotplot_macrophages_values.csv"), check.names = FALSE)
stopifnot(all(aa$program %in% names(PROGRAM_DISPLAY)), setequal(aa$celltype, MAC_TYPES))
aa$program  <- factor(aa$program, levels = intersect(names(PROGRAM_DISPLAY), unique(aa$program)))
aa$gene_id  <- factor(paste(aa$program, aa$gene), levels = unique(paste(aa$program, aa$gene)))
aa$celltype <- factor(aa$celltype, levels = rev(MAC_TYPES))
aa_lim <- max(abs(aa$scaled))

# Programs split over two rows of about equal gene count so the gene names fit
aa_prog_n <- tapply(aa$gene, aa$program, function(g) length(unique(g)))
aa_row <- ifelse(cumsum(aa_prog_n) <= sum(aa_prog_n) / 2 + 1, 1, 2)
faa_row <- function(r) {
  d <- aa[aa$program %in% names(aa_prog_n)[aa_row == r], ]
  d$program <- droplevels(d$program); d$gene_id <- droplevels(d$gene_id)
  ggplot(d, aes(gene_id, celltype)) +
    geom_point(aes(size = 100 * pct, colour = scaled)) +
    facet_grid(. ~ program, scales = "free_x", space = "free_x",
               labeller = labeller(program = PROGRAM_DISPLAY)) +
    scale_x_discrete(labels = function(x) sub("^\\S+ ", "", x)) +
    scale_y_discrete(labels = MAC_DISPLAY) +
    scale_size_area(max_size = 2.6, limits = c(0, 100), breaks = c(25, 50, 75), name = "% cells\ndetected") +
    scale_colour_gradient2(low = "#2166AC", mid = "grey90", high = "#B2182B", limits = c(-aa_lim, aa_lim),
                           name = "Mean expr.\n(z)") +
    labs(x = NULL, y = NULL) +
    theme_fig() +
    theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, face = "italic"),
          strip.background = element_blank(),
          strip.text.x = element_text(size = FIG_TEXT_PT, angle = 45, hjust = 0, vjust = 0, margin = margin(b = 2)),
          strip.clip = "off", panel.spacing.x = unit(1.5, "pt"),
          legend.key.size = unit(6, "pt"), legend.key.width = unit(5, "pt"))
}
p_aa <- (faa_row(1) / faa_row(2)) + plot_layout(guides = "collect")
save_pdf_png(p_aa, file.path(FIG_DIR, "FigureAuxA_macrophage_marker_dotplot"),
             width = PAGE_WIDTH, height = FAA_HEIGHT)

t_aa <- aa[order(aa$program, match(aa$gene, unique(aa$gene)), match(aa$celltype, MAC_TYPES)),
           c("program", "gene", "celltype", "mean_expr", "pct", "scaled", "marker_of", "tests")]
names(t_aa) <- c("program", "gene", "celltype", "mean_log1p_CP10k", "fraction_cells_detected",
                 "z_across_subtypes", "marker_of_subtype", "tests")
write.csv(t_aa, file.path(TAB_DIR, "TableAuxA_macrophage_marker_dotplot.csv"), row.names = FALSE)

# ==============================================================================
# 2. Figure AuxB — phagocytosis score maps, subtype x sample
# ==============================================================================
FAB_ROWLAB_W <- 0.3      # in, row labels (two lines)
FAB_LEGEND_W <- 0.55     # in
FAB_PAD      <- 1.03
FAB_PT_BG    <- 0.8      # scattermore point sizes (pixels at FIG_DPI)
FAB_PT_MAC   <- 1.8
FAB_SCALEBAR_UM <- 500

bg <- data.table::fread(file.path(TRAJ_DIR, "spatial_tumor_score_field_data.csv"),
                        select = c("cell_id", "sample", "x", "y"), data.table = FALSE)
ph <- read.csv(file.path(MAC_DIR, "phagocytosis_score_per_cell.csv"))
stopifnot(all(ph$cell %in% bg$cell_id), setequal(ph$celltype, MAC_TYPES))
# Centre each tissue on its bounding box (all cells); one square window
ctr <- t(sapply(split(bg[, c("x", "y")], bg$sample), function(d) c(mean(range(d$x)), mean(range(d$y)))))
bg$x <- bg$x - ctr[bg$sample, 1]; bg$y <- bg$y - ctr[bg$sample, 2]
ph$x <- ph$x - ctr[ph$sample, 1]; ph$y <- ph$y - ctr[ph$sample, 2]
fab_half <- FAB_PAD * max(abs(c(bg$x, bg$y)))
fab_lims <- c(-fab_half, fab_half)
fab_panel_in <- (PAGE_WIDTH - FAB_ROWLAB_W - FAB_LEGEND_W) / length(SAMPLE_ORDER)
fab_px <- round(fab_panel_in * FIG_DPI)
FAB_HEIGHT <- length(MAC_TYPES) * fab_panel_in + 0.16
ph_lims <- quantile(ph$phagocytosis_score, c(0.02, 0.98), names = FALSE)

fac <- function(d) transform(d, sample = factor(sample, levels = SAMPLE_ORDER, labels = disp(SAMPLE_ORDER)))
bg_rows <- fac(do.call(rbind, lapply(MAC_TYPES, function(t) transform(bg, celltype = t))))
bg_rows$celltype <- factor(bg_rows$celltype, levels = MAC_TYPES)
ph_plot <- fac(ph[order(ph$phagocytosis_score), ])
ph_plot$celltype <- factor(ph_plot$celltype, levels = MAC_TYPES)
# Scale bar in the bottom row, below the small sgNT3 (WT3) tissue
sb <- data.frame(sample = factor(disp("WT3"), levels = disp(SAMPLE_ORDER)),
                 celltype = factor(MAC_TYPES[length(MAC_TYPES)], levels = MAC_TYPES),
                 x = -FAB_SCALEBAR_UM / 2, xend = FAB_SCALEBAR_UM / 2, y = -0.85 * fab_half)

p_ab <- ggplot() +
  scattermore::geom_scattermore(data = bg_rows, aes(x, y), colour = "grey30", pointsize = FAB_PT_BG,
                                pixels = c(fab_px, fab_px), interpolate = FALSE) +
  scattermore::geom_scattermore(data = ph_plot, aes(x, y, colour = phagocytosis_score), pointsize = FAB_PT_MAC,
                                pixels = c(fab_px, fab_px), interpolate = FALSE) +
  geom_segment(data = sb, aes(x = x, xend = xend, y = y, yend = y), colour = "white", linewidth = 0.4) +
  geom_text(data = sb, aes(x = (x + xend) / 2, y = y + 0.06 * diff(fab_lims)), label = paste0(FAB_SCALEBAR_UM, " µm"),
            colour = "white", size = FIG_TEXT_PT / .pt, family = FIG_FONT, vjust = 0) +
  facet_grid(celltype ~ sample, switch = "y", labeller = labeller(celltype = MAC_DISPLAY2)) +
  scale_colour_viridis_c(option = "plasma", begin = 0.15, limits = ph_lims, oob = scales::squish,
                         name = "Phagocytosis\nscore") +
  coord_fixed(xlim = fab_lims, ylim = fab_lims, expand = FALSE) +
  theme_void(base_family = FIG_FONT) +
  theme(plot.background = element_rect(fill = "black", colour = NA),
        panel.background = element_rect(fill = "black", colour = NA),
        strip.text = element_text(size = FIG_TITLE_PT, colour = "white", margin = margin(1, 1, 2, 1)),
        strip.text.y.left = element_text(angle = 90, lineheight = 0.9),
        legend.title = element_text(size = FIG_TEXT_PT, colour = "white"),
        legend.text = element_text(size = FIG_TEXT_PT, colour = "white"),
        legend.key.width = unit(5, "pt"), legend.key.height = unit(18, "pt"),
        panel.spacing = unit(1, "pt"), plot.margin = margin(3, 3, 3, 3))
save_pdf_png(p_ab, file.path(FIG_DIR, "FigureAuxB_macrophage_phagocytosis_maps"),
             width = PAGE_WIDTH, height = FAB_HEIGHT)
cat(sprintf("Figure AuxB: %d macrophages; colour range %.2f to %.2f; %.1f x %.2f in\n",
            nrow(ph), ph_lims[1], ph_lims[2], PAGE_WIDTH, FAB_HEIGHT))

t_ab <- data.frame(cell_id = ph$cell, sample = ph$sample, condition = ph$condition, celltype = ph$celltype,
                   x_um = round(ph$x, 2), y_um = round(ph$y, 2), phagocytosis_score = ph$phagocytosis_score)
t_ab <- t_ab[order(match(t_ab$sample, SAMPLE_ORDER), match(t_ab$celltype, MAC_TYPES)), ]
data.table::fwrite(t_ab, file.path(TAB_DIR, "TableAuxB_macrophage_phagocytosis_score_cells.csv"))

# ==============================================================================
# 3. Figure AuxC — per-sample colocalization of Ccr7+ DCs with tumor (as Sd)
# ==============================================================================
FAC_WIDTH  <- 3.3
FAC_HEIGHT <- 1.9
FAC_SIG_ALPHA <- 0.05

ac <- read.csv(file.path(COLOC_DIR, "Ccr7_DC", "focal_vs_random_per_sample.csv"))
ac <- ac[ac$target == "Tumor", ]
ac$sample    <- factor(ac$sample, levels = SAMPLE_ORDER)
ac$condition <- factor(ac$condition, levels = c(REFERENCE_CONDITION, TEST_CONDITION))
stopifnot(nrow(ac) == length(SAMPLE_ORDER), !anyNA(ac$sample))
ac$star  <- ifelse(ac$padj_vs_random >= FAC_SIG_ALPHA, "",
                   ifelse(ac$padj_vs_random < 0.001, "***", ifelse(ac$padj_vs_random < 0.01, "**", "*")))
ac$above <- ac$log2_enrich_vs_random > 0
ac_ylim <- range(0, ac$log2_enrich_vs_random, ac$log2_null_lo, ac$log2_null_hi)
ac_ylim <- ac_ylim + c(-0.15, 0.15) * diff(ac_ylim)

p_ac <- ggplot(ac, aes(sample, log2_enrich_vs_random)) +
  geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.25, colour = "grey60") +
  geom_vline(xintercept = length(WT_SAMPLES) + 0.5, linewidth = 0.25, colour = "grey85") +
  geom_errorbar(aes(ymin = log2_null_lo, ymax = log2_null_hi), width = 0.3, linewidth = 0.25, colour = "grey65") +
  geom_point(aes(fill = condition), shape = 21, size = 1.6, stroke = 0.25, colour = "black") +
  geom_text(data = ac[ac$above, ], aes(label = star), vjust = -0.3, size = FIG_TITLE_PT / .pt, family = FIG_FONT) +
  geom_text(data = ac[!ac$above, ], aes(label = star), vjust = 2.1, size = FIG_TITLE_PT / .pt, family = FIG_FONT) +
  scale_fill_manual(values = CONDITION_COLORS, guide = "none") +
  scale_x_discrete(labels = disp) +
  scale_y_continuous(labels = scales::label_number(style_negative = "minus")) +
  coord_cartesian(ylim = ac_ylim, expand = FALSE, xlim = c(0.4, nlevels(ac$sample) + 0.6)) +
  labs(title = "Ccr7+ DC – tumor", x = NULL, y = "Colocalization\n(log2 obs/exp)") +
  theme_fig() + theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1))
save_pdf_png(p_ac, file.path(FIG_DIR, "FigureAuxC_Ccr7DC_tumor_colocalization_per_sample"),
             width = FAC_WIDTH, height = FAC_HEIGHT)

t_ac <- data.frame(focal = "Ccr7+ DC", target = "Tumor", sample = ac$sample, condition = ac$condition,
                   n_cells = ac$n_cells, pct_links_to_target = ac$pct_links_to_target,
                   pct_expected_random = ac$random_pct_links_to_target, log2_obs_exp = ac$log2_enrich_vs_random,
                   null95_low = ac$log2_null_lo, null95_high = ac$log2_null_hi,
                   P = ac$p_vs_random_two_sided, P_adj_BH = ac$padj_vs_random,
                   call = ifelse(ac$padj_vs_random >= FAC_SIG_ALPHA, "not different from random",
                                 ifelse(ac$above, "closer than random", "farther than random")))
write.csv(t_ac[order(t_ac$sample), ], file.path(TAB_DIR, "TableAuxC_Ccr7DC_tumor_colocalization_per_sample.csv"),
          row.names = FALSE)

# ==============================================================================
# 4. Figures AuxD / AuxE — colocalization with tumor, DKO vs sgNT (as 7f)
# ==============================================================================
FDE_WIDTH  <- 1.75
FDE_HEIGHT <- 1.9
FDE_PANELS <- list(D = list(key = "Ccr7_DC", display = "Ccr7+ DC", stem = "FigureAuxD_Ccr7DC_tumor_colocalization"),
                   E = list(key = "Cxcl16_macrophage", display = "Cxcl16+ macrophage",
                            stem = "FigureAuxE_Cxcl16mac_tumor_colocalization"))

format_p_math <- function(p, sym = "italic(P)") {
  if (is.na(p)) return(paste0(sym, "~'not available'"))
  if (p >= 0.001) return(sprintf("%s~'='~'%s'", sym, formatC(p, digits = 2, format = "fg")))
  e <- floor(log10(p)); m <- round(p / 10^e, 1)
  if (m >= 10) { m <- m / 10; e <- e + 1 }
  sprintf("%s~'='~%.1f%%*%%10^%d", sym, m, e)
}

coloc_pairs <- read.csv(file.path(COLOC_DIR, "pairwise_colocalization_DKOvsWT.csv"), check.names = FALSE)
de_data <- lapply(FDE_PANELS, function(pn) {
  list(samples = subset(read.csv(file.path(COLOC_DIR, pn$key, "focal_target_colocalization_tests.csv")),
                        target == "Tumor"),
       glmm = subset(coloc_pairs, focal_key == pn$key & target_key == "Tumor"))
})
stopifnot(all(sapply(de_data, function(x) nrow(x$glmm) == 1 && nrow(x$samples) == length(SAMPLE_ORDER))),
          !any(sapply(de_data, function(x) x$glmm$sampleGLMM_singular)))
de_y  <- c(0, unlist(lapply(de_data, function(x) x$samples$log2_enrich_vs_random)))
de_br <- max(de_y) + 0.10 * diff(range(de_y))
de_lim <- c(min(de_y) - 0.08 * diff(range(de_y)), de_br + 0.42 * diff(range(de_y)))

fde_panel <- function(k) {
  d <- de_data[[k]]$samples
  d$condition <- factor(d$condition, levels = c(REFERENCE_CONDITION, TEST_CONDITION))
  ggplot(d, aes(condition, log2_enrich_vs_random)) +
    geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.25, colour = "grey60") +
    stat_summary(fun = mean, fun.min = mean, fun.max = mean, geom = "errorbar", width = 0.45,
                 linewidth = 0.4, colour = "black") +
    geom_point(aes(fill = condition), shape = 21, size = 1.8, stroke = 0.25, colour = "black",
               position = position_jitter(width = 0.08, height = 0, seed = SEED)) +
    annotate("segment", x = 1, xend = 2, y = de_br, yend = de_br, linewidth = 0.25) +
    annotate("text", x = 1.5, y = de_br, label = format_p_math(de_data[[k]]$glmm$sampleGLMM_P_adj_BH, "italic(P)[adj]"),
             parse = TRUE, vjust = -0.5, size = FIG_TEXT_PT / .pt, family = FIG_FONT) +
    scale_fill_manual(values = CONDITION_COLORS, guide = "none") +
    scale_x_discrete(labels = disp) +
    scale_y_continuous(labels = scales::label_number(style_negative = "minus")) +
    coord_cartesian(xlim = c(0.4, 2.6), ylim = de_lim, expand = FALSE) +
    labs(title = sprintf("%s – tumor", FDE_PANELS[[k]]$display), x = NULL, y = "Colocalization score") +
    theme_fig()
}
p_de <- lapply(setNames(names(FDE_PANELS), names(FDE_PANELS)), fde_panel)
for (k in names(FDE_PANELS))
  save_pdf_png(p_de[[k]], file.path(FIG_DIR, FDE_PANELS[[k]]$stem), width = FDE_WIDTH, height = FDE_HEIGHT)

t_de <- do.call(rbind, lapply(names(FDE_PANELS), function(k) {
  g <- de_data[[k]]$glmm
  data.frame(panel = paste0("Aux", k), focal = g$focal, target = g$target, family = g$family,
             model = "sample-level binomial GLMM, random intercept per sample",
             mean_log2_obs_exp_WT = g$mean_log2_enrich_WT, mean_log2_obs_exp_DKO = g$mean_log2_enrich_DKO,
             log_odds_DKO_vs_WT = g$sampleGLMM_log_odds_DKO_vs_WT, se = g$sampleGLMM_se,
             odds_ratio = exp(g$sampleGLMM_log_odds_DKO_vs_WT), P_LRT = g$sampleGLMM_P,
             P_adj_BH = g$sampleGLMM_P_adj_BH, n_comparisons_BH = sum(coloc_pairs$family == g$family),
             n_samples_WT = g$n_samples_WT, n_samples_DKO = g$n_samples_DKO,
             n_cells_focal = sum(de_data[[k]]$samples$n_focal))
}))
write.csv(t_de, file.path(TAB_DIR, "TableAuxDE_myeloid_tumor_colocalization_glmm.csv"), row.names = FALSE)
print(t_de[, c("panel", "focal", "odds_ratio", "P_LRT", "P_adj_BH", "n_comparisons_BH")])

# ==============================================================================
# 5. Compiled auxiliary figure — A | B | C, D, E
# ==============================================================================
FX_MARGIN <- 0.1
FX_GAP    <- 0.08
fx_row3_w <- PAGE_WIDTH - 2 * FX_GAP - 2 * FDE_WIDTH
fx_boxes <- list(   # letter, plot, x, y (top-left, from page top), w, h, letter colour
  list("A", p_aa, 0, 0, PAGE_WIDTH, FAA_HEIGHT, "black"),
  list("B", p_ab, 0, FAA_HEIGHT + FX_GAP, PAGE_WIDTH, FAB_HEIGHT, "white"),
  list("C", p_ac, 0, FAA_HEIGHT + FAB_HEIGHT + 2 * FX_GAP, fx_row3_w, FAC_HEIGHT, "black"),
  list("D", p_de$D, fx_row3_w + FX_GAP, FAA_HEIGHT + FAB_HEIGHT + 2 * FX_GAP, FDE_WIDTH, FDE_HEIGHT, "black"),
  list("E", p_de$E, fx_row3_w + FDE_WIDTH + 2 * FX_GAP, FAA_HEIGHT + FAB_HEIGHT + 2 * FX_GAP,
       FDE_WIDTH, FDE_HEIGHT, "black"))
fx_page_w <- PAGE_WIDTH + 2 * FX_MARGIN
fx_page_h <- FAA_HEIGHT + FAB_HEIGHT + max(FAC_HEIGHT, FDE_HEIGHT) + 2 * FX_GAP + 2 * FX_MARGIN

fx_draw <- function() {
  grid::grid.newpage()
  for (b in fx_boxes) {
    x <- FX_MARGIN + b[[3]]
    y <- fx_page_h - FX_MARGIN - b[[4]]
    vp <- grid::viewport(x = unit(x, "in"), y = unit(y, "in"), width = unit(b[[5]], "in"),
                         height = unit(b[[6]], "in"), just = c("left", "top"))
    print(b[[2]], vp = vp, newpage = FALSE)
    grid::grid.text(b[[1]], x = unit(x + 0.02, "in"), y = unit(y - 0.02, "in"), just = c("left", "top"),
                    gp = grid::gpar(fontfamily = FIG_FONT, fontface = "bold", fontsize = 8, col = b[[7]]))
  }
}
cairo_pdf(file.path(FIG_DIR, "FigureAux_compiled.pdf"), width = fx_page_w, height = fx_page_h)
fx_draw(); invisible(dev.off())
png(file.path(FIG_DIR, "FigureAux_compiled.png"), width = fx_page_w, height = fx_page_h,
    units = "in", res = 300, type = "cairo")
fx_draw(); invisible(dev.off())
cat(sprintf("Compiled auxiliary figure: %.2f x %.2f in\n", fx_page_w, fx_page_h))

writeLines(capture.output(sessionInfo()), file.path(FIG_DIR, "sessionInfo_auxiliary.txt"))
cat("Outputs saved to:", FIG_DIR, "\nDone.\n")
