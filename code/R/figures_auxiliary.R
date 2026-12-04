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
#   Ccr7+ DCs and Cxcl16+ macrophages (as Figure 7g; re-styled from 20_01's
#   condition_DKOvsWT_colocalization_Tumor). P_adj = sample-level binomial GLMM,
#   BH across the myeloid family of 20_01's PAIRS. Common y range.
# Figure AuxF: volcano of DKO vs WT pseudobulk DESeq2 in the Tumor Core domain
#   (formerly Figure 7j; re-styled from 04_02's volcano_merged_domain_3_Tumor
#   Core.pdf); every DEG (padj < FDR_THRESHOLD, |log2FC| > LFC_THRESHOLD, as
#   04_01) is labelled. Values read from 04_01's output, not recomputed.
# Figures AuxG1-AuxG4: per-sample colocalization of CD8+ T C1-C4 (Figure 7 labels; 03_01 C3, C2, C1, C0) with tumor cells
#   (formerly Figure Sc; re-styled from 20_01's focal_vs_random_per_sample), one
#   panel per subtype, one y range: log2(observed / expected fraction of the
#   subtype's graph links that reach tumor cells), expected from random non-tumor
#   cells; grey bar = 95% null range; stars = two-sided permutation P,
#   FDR-adjusted across the samples of each subtype.
# Figure AuxH: spatial-domain percentages per sample, DKO vs WT (formerly Figure
#   Sd; re-styled from 11_01's domain_proportions_boxplot.pdf); brackets =
#   Dirichlet-regression FDR-adjusted P below DIR_SIG_ALPHA.
# Figure AuxI: tumor proximity score (15_04's heat-diffusion local tumor
#   fraction) of every cell, one map per sample in a 2 x 4 layout (formerly
#   Figure Se; re-styled from 15_04's spatial_tumor_score_field).
# Figure AuxJ: CD8+ T genes whose expression along tumor proximity differs
#   between DKO and WT (15_04 pseudobulk NB-GAM, BH-FDR < 0.1 on trajectory shape
#   or level; a copy of former Figure Sc, re-styled from 15_04's
#   trajectory_heatmap_significant_pseudobulk_nb_clean). Rows = population GAM
#   curves, z-scored per gene across sgNT and DKO together; genes grouped by
#   FSI_CATEGORIES (as in Figures_tables_part2_sup.R).
# Figure AuxK: bubble plot of all CD8+ T genes of AuxJ, sgNT vs DKO (full version
#   of Figure Sc): cells = Tier1 CD8+ T passing the cell QC, as 15_04; colour =
#   mean normalized expression scaled per gene to its higher condition (0-1);
#   size = % of cells expressing.
# Compiled figure (FigureAux_compiled): A | B | C, D, E | F | G (G1-G4 in one
#   row) | H, I | J, K on one page; letters A-K match the panel file names.
#
# Input:  output/R/21_macrophage_subtypes/{marker_dotplot_macrophages_values,
#           phagocytosis_score_per_cell}.csv
#         output/R/15_tumor_trajectory_working/spatial_tumor_score_field_data.csv
#           (coordinates of all cells, background of AuxB)
#         output/R/20_cell_cell_colocalization/pairwise_colocalization_{DKOvsWT,per_sample}.csv
#         output/R/20_cell_cell_colocalization/{Ccr7_DC,Cxcl16_macrophage}/
#           {focal_vs_random_per_sample,focal_target_colocalization_tests}.csv
#         output/R/04_DEG_merged_domains/per_domain/DEG_merged_domain_3_Tumor Core.csv
#         output/R/20_cell_cell_colocalization/CD8T_C{0-3}/focal_vs_random_per_sample.csv
#         output/R/11_spatial_dirichlet/{domain_proportions_per_sample,dirichlet_DKOvsWT_domains}.csv
#         output/R/15_tumor_trajectory_working/CD8pos_T/trajectory_heatmap_data_pseudobulk_nb.rds
#         output/R/DKO_banksy_merged.rds (CD8+ T expression, AuxK)
# Output: output/figures_auxiliary/FigureAux{A-K}_*.{pdf,png} (AuxG1-AuxG4),
#           FigureAux_compiled.{pdf,png}
#         output/figures_auxiliary/tables/TableAux{A,B,C,DE,F,G,H,I,J,K}_*.csv

library(Seurat)
library(ggplot2)
library(patchwork)
library(ggrepel)

source("./code/R/00_parameters.R")
source(file.path(PROJECT_DIR, "code", "R", "00_color_palette.R"))
source(file.path(PROJECT_DIR, "code", "R", "00_utils.R"))

DISPLAY_REFERENCE <- "sgNT"
disp <- function(x) sub(paste0("^", REFERENCE_CONDITION), DISPLAY_REFERENCE, x)
# Display names of the spatial domains (DOMAIN_NAMES in the data), as in
# Figures_tables_part2_sup.R (AuxH)
DOMAIN_DISPLAY <- c("Tumor Core" = "Tumor Core", "Immune Engulfing" = "Immune Shell",
                    "Stroma" = "Distal Stroma", "Mammary Glands" = "Normal Mammary")
stopifnot(setequal(names(DOMAIN_DISPLAY), DOMAIN_NAMES))
disp_domain <- function(x) unname(ifelse(x %in% names(DOMAIN_DISPLAY), DOMAIN_DISPLAY[x], x))

FIG_DIR <- file.path(PROJECT_DIR, "output", "figures_auxiliary")
TAB_DIR <- file.path(FIG_DIR, "tables")
dir.create(TAB_DIR, recursive = TRUE, showWarnings = FALSE)

MAC_DIR   <- file.path(PROJECT_DIR, "output", "R", "21_macrophage_subtypes")
COLOC_DIR <- file.path(PROJECT_DIR, "output", "R", "20_cell_cell_colocalization")
TRAJ_DIR  <- file.path(PROJECT_DIR, "output", "R", "15_tumor_trajectory_working")

SEED <- 42

# --- Figure-wide style, as parts 1 and 2 ---------------------------------------
FIG_FONT     <- "Arial"
FIG_TEXT_PT  <- 7     # all text (Arial 7 pt)
FIG_SMALL_PT <- 6     # dense labels (gene names, tile numbers, repelled labels)
FIG_LETTER_PT <- 7    # panel letters (bold)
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
MAC_DISPLAY <- c("Macrophage (Cxcl16+)" = "Mac01 (FcR+, ISG+)",
                 "Macrophage (Arg1+)"   = "Mac02 (Arg1+, Mmp9+)",
                 "Macrophage (Mrc1+)"   = "Mac03 (Mrc1+, Ccl8+)")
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
FAB_ROWLAB_W <- 0.38     # in, row labels (two lines)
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
# 4. Figures AuxD / AuxE — colocalization with tumor, DKO vs sgNT (as 7g)
# ==============================================================================
FDE_WIDTH  <- 1.75
FDE_HEIGHT <- 1.9
FDE_PANELS <- list(D = list(key = "Ccr7_DC", display = "Ccr7+ DC", stem = "FigureAuxD_Ccr7DC_tumor_colocalization"),
                   E = list(key = "Cxcl16_macrophage", display = "Mac01 (FcR+, ISG+)",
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
# 5. Figure AuxF — DKO vs WT DEGs in the Tumor Core domain (volcano; formerly 7j)
# ==============================================================================
FAF_DOMAIN <- "3"                      # Tumor Core (DOMAIN_NAMES)
FAF_WIDTH  <- 3.55                     # in, as in Figure 7
FAF_HEIGHT <- 2.38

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
    geom_text_repel(data = deg_sig, aes(label = gene), size = FIG_SMALL_PT / .pt,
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

deg <- read.csv(file.path(PROJECT_DIR, "output", "R", "04_DEG_merged_domains", "per_domain",
                          sprintf("DEG_merged_domain_%s_%s.csv", FAF_DOMAIN,
                                  DOMAIN_NAMES[[FAF_DOMAIN]])))
deg <- deg[!is.na(deg$padj), ]
n_dir <- table(factor(deg$significance, levels = c("Down in DKO", "NS", "Up in DKO")))
p_af <- volcano_plot(deg, sprintf("%s: %s vs %s", DOMAIN_NAMES[[FAF_DOMAIN]], TEST_CONDITION,
                                  DISPLAY_REFERENCE))
save_pdf_png(p_af, file.path(FIG_DIR, "FigureAuxF_tumor_core_DEG_volcano"),
             width = FAF_WIDTH, height = FAF_HEIGHT)

# Table AuxF: all genes tested in the Tumor Core domain, DEGs first
t_af <- deg[order(deg$significance == "NS", deg$padj),
            c("gene", "baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj",
              "significance")]
names(t_af) <- c("gene", "base_mean", "log2FC_DKO_vs_WT", "lfcSE", "Wald_stat", "P",
                 "P_adj_BH", "call")
write.csv(t_af, file.path(TAB_DIR, "TableAuxF_tumor_core_DEG.csv"), row.names = FALSE)
cat(sprintf("Figure AuxF: %d genes tested, %d up / %d down in DKO\n", nrow(deg),
            n_dir[["Up in DKO"]], n_dir[["Down in DKO"]]))

# ==============================================================================
# 6. Dirichlet box plot helpers (Figure AuxH)
# ==============================================================================
DIR_SIG_ALPHA <- 0.05    # bracket shown when Dirichlet FDR-adjusted P < this (AuxH)
DIR_DODGE     <- 0.75

DIRICHLET_DIR <- file.path(PROJECT_DIR, "output", "R", "11_spatial_dirichlet")

star_label <- function(p) ifelse(p < 0.001, "***", ifelse(p < 0.01, "**", "*"))

# Per-sample percentages by condition (box + points), with a bracket over each
# group whose Dirichlet FDR-adjusted P is below DIR_SIG_ALPHA (as Figures 7a, 7b).
# `pct`: columns group (factor, plotting order), condition, percent; `stat`: 11_01's
# Dirichlet table with the group in column `group`.
dirichlet_boxplot <- function(pct, stat, ylab, x_labels = waiver()) {
  y_top <- tapply(pct$percent, pct$group, max)
  sig <- stat[stat$p.adj < DIR_SIG_ALPHA, c("group", "p.adj")]
  sig$x     <- match(sig$group, levels(pct$group))
  sig$y     <- y_top[as.character(sig$group)] + 0.03 * max(pct$percent)
  sig$tick  <- rep(0.015 * max(pct$percent), nrow(sig))
  sig$label <- star_label(sig$p.adj)
  sig$x0    <- sig$x - DIR_DODGE / 4
  sig$x1    <- sig$x + DIR_DODGE / 4
  ggplot(pct, aes(group, percent, fill = condition)) +
    geom_boxplot(position = position_dodge(DIR_DODGE), width = 0.6, outliers = FALSE,
                 linewidth = 0.25, colour = "black", alpha = 0.85) +
    geom_point(aes(group = condition), position = position_dodge(DIR_DODGE),
               shape = 21, size = 0.9, stroke = 0.2, colour = "black", show.legend = FALSE) +
    geom_segment(data = sig, aes(x = x0, xend = x1, y = y, yend = y),
                 inherit.aes = FALSE, linewidth = 0.25) +
    geom_segment(data = rbind(transform(sig, xt = x0), transform(sig, xt = x1)),
                 aes(x = xt, xend = xt, y = y, yend = y - tick),
                 inherit.aes = FALSE, linewidth = 0.25) +
    geom_text(data = sig, aes(x = x, y = y, label = label), inherit.aes = FALSE,
              vjust = 0.2, size = FIG_TITLE_PT / .pt, family = FIG_FONT) +
    scale_fill_manual(values = CONDITION_COLORS, name = NULL, labels = disp) +
    scale_x_discrete(labels = x_labels) +
    scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0.02, 0.08))) +
    labs(x = NULL, y = ylab) +
    theme_fig() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
          legend.position = "inside",
          legend.position.inside = c(1, 1),
          legend.justification = c(1, 1),
          legend.direction = "horizontal",
          legend.key.size = unit(7, "pt"),
          legend.background = element_rect(fill = NA, colour = NA))
}

# Dirichlet-regression statistics behind a dirichlet_boxplot, in figure order. As
# Tables 7a, 7b: 11_01 fits the "common" parametrization, so each coefficient is the
# DKO-vs-WT change in log(alpha_k), not in the percentage; direction is taken from
# the observed mean percentages (11_01's "direction" column assumes the sign).
dirichlet_table <- function(pct, stat, group_name) {
  mean_pct <- tapply(pct$percent, list(pct$group, pct$condition), mean)
  st <- stat[match(levels(pct$group), stat$group), ]
  g  <- as.character(st$group)
  t <- data.frame(group          = g,
                  mean_pct_ref   = mean_pct[g, REFERENCE_CONDITION],
                  mean_pct_test  = mean_pct[g, TEST_CONDITION],
                  coef_log_alpha = st$estimate,
                  P              = st$pval,
                  P_adj_BH       = st$p.adj,
                  direction      = ifelse(mean_pct[g, TEST_CONDITION] > mean_pct[g, REFERENCE_CONDITION],
                                          paste("Higher in", TEST_CONDITION),
                                          paste("Lower in", TEST_CONDITION)),
                  significant    = st$p.adj < DIR_SIG_ALPHA)
  names(t)[1:3] <- c(group_name, paste0("mean_pct_", c(REFERENCE_CONDITION, TEST_CONDITION)))
  t
}

# ==============================================================================
# 7. Figures AuxG1-AuxG4 — per-sample colocalization of CD8+ T C0-C3 with tumor,
#    one panel per subtype
# ==============================================================================
# CD8+ T clusters: figure label (as Figure 7, CD8_FIG_LABEL in part 1) = 03_01 res
# 0.5 cluster, in panel order
FSD_SUBTYPES  <- c(C1 = "3", C2 = "2", C3 = "1", C4 = "0")
FSD_TARGET    <- "Tumor"                         # 20_01 target group
FSD_PANELS    <- data.frame(panel = paste0("AuxG", seq_along(FSD_SUBTYPES)), subtype = unname(FSD_SUBTYPES),
                            label = names(FSD_SUBTYPES))
FSD_SIG_ALPHA <- 0.05                            # star shown when FDR-adjusted P < this
FSD_WIDTH     <- 2.3                             # in, per panel
FSD_HEIGHT    <- 1.9                             # in, per panel

sd_df <- do.call(rbind, lapply(FSD_SUBTYPES, function(cl) {
  read.csv(file.path(COLOC_DIR, paste0("CD8T_C", cl), "focal_vs_random_per_sample.csv"))
}))
sd_df <- sd_df[sd_df$target == FSD_TARGET, ]
sd_df$panel     <- FSD_PANELS$panel[match(sub("^CD8T_C", "", sd_df$subtype), FSD_PANELS$subtype)]
sd_df$sample    <- factor(sd_df$sample, levels = names(SAMPLE_COLORS))
sd_df$condition <- factor(sd_df$condition, levels = c(REFERENCE_CONDITION, TEST_CONDITION))
sd_df$subtype_0301 <- sub("^CD8T_C", "CD8+ T C", sd_df$subtype)
sd_df$subtype   <- factor(paste("CD8+ T", names(FSD_SUBTYPES)[match(sub("^CD8T_C", "", sd_df$subtype),
                                                                    FSD_SUBTYPES)]),
                          levels = paste("CD8+ T", names(FSD_SUBTYPES)))
stopifnot(!anyNA(sd_df$sample), !anyNA(sd_df$subtype), !anyNA(sd_df$panel),
          nrow(sd_df) == nrow(FSD_PANELS) * nlevels(sd_df$sample))

sd_star <- function(p) ifelse(p >= FSD_SIG_ALPHA, "",
                              ifelse(p < 0.001, "***", ifelse(p < 0.01, "**", "*")))
sd_df$star  <- sd_star(sd_df$padj_vs_random)
sd_df$above <- sd_df$log2_enrich_vs_random > 0

# One y range for all panels (points, null bars and 0), padded for the stars
sd_ylim <- range(0, sd_df$log2_enrich_vs_random, sd_df$log2_null_lo, sd_df$log2_null_hi)
sd_ylim <- sd_ylim + c(-0.15, 0.15) * diff(sd_ylim)

fsd_panel <- function(pn) {
  d <- sd_df[sd_df$panel == pn, ]
  ggplot(d, aes(sample, log2_enrich_vs_random)) +
    geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.25, colour = "grey60") +
    geom_vline(xintercept = length(WT_SAMPLES) + 0.5, linewidth = 0.25, colour = "grey85") +
    geom_errorbar(aes(ymin = log2_null_lo, ymax = log2_null_hi), width = 0.3,
                  linewidth = 0.25, colour = "grey65") +
    geom_point(aes(fill = condition), shape = 21, size = 1.6, stroke = 0.25, colour = "black") +
    geom_text(data = d[d$above, ], aes(label = star), vjust = -0.3,
              size = FIG_TITLE_PT / .pt, family = FIG_FONT) +
    geom_text(data = d[!d$above, ], aes(label = star), vjust = 2.1,
              size = FIG_TITLE_PT / .pt, family = FIG_FONT) +
    scale_fill_manual(values = CONDITION_COLORS, guide = "none") +
    scale_x_discrete(labels = disp) +
    scale_y_continuous(labels = scales::label_number(style_negative = "minus")) +
    coord_cartesian(ylim = sd_ylim, expand = FALSE, xlim = c(0.4, nlevels(d$sample) + 0.6)) +
    labs(title = sprintf("%s – tumor", d$subtype[1]),
         x = NULL, y = "Colocalization\n(log2 obs/exp)") +
    theme_fig() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1))
}

for (i in seq_len(nrow(FSD_PANELS))) {
  pn <- FSD_PANELS$panel[i]
  stem <- sprintf("Figure%s_CD8T_%s_tumor_colocalization", pn, FSD_PANELS$label[i])
  save_pdf_png(fsd_panel(pn), file.path(FIG_DIR, stem), width = FSD_WIDTH, height = FSD_HEIGHT)
}
cat(sprintf("Figures AuxG1-AuxG%d: %.1f x %.1f in each, saved to %s\n", nrow(FSD_PANELS),
            FSD_WIDTH, FSD_HEIGHT, FIG_DIR))

# Table AuxG: per-sample statistics behind Figures AuxG1-AuxG4, in panel order
t_sd <- data.frame(panel                   = sd_df$panel,
                   subtype                 = sd_df$subtype,          # figure label
                   subtype_0301            = sd_df$subtype_0301,     # 03_01 res 0.5 cluster
                   target                  = sd_df$target,
                   sample                  = sd_df$sample,
                   condition               = sd_df$condition,
                   n_cells_subtype         = sd_df$n_cells,
                   pct_links_to_target     = sd_df$pct_links_to_target,
                   pct_expected_random     = sd_df$random_pct_links_to_target,
                   log2_obs_exp            = sd_df$log2_enrich_vs_random,
                   null95_low              = sd_df$log2_null_lo,
                   null95_high             = sd_df$log2_null_hi,
                   P                       = sd_df$p_vs_random_two_sided,
                   P_adj_BH                = sd_df$padj_vs_random,
                   call = ifelse(sd_df$padj_vs_random >= FSD_SIG_ALPHA, "not different from random",
                                 ifelse(sd_df$above, "closer than random", "farther than random")))
t_sd <- t_sd[order(t_sd$panel, t_sd$sample), ]
write.csv(t_sd, file.path(TAB_DIR, "TableAuxG_CD8T_tumor_colocalization_per_sample.csv"),
          row.names = FALSE)

# ==============================================================================
# 8. Figure AuxH — spatial-domain percentages, DKO vs WT (Dirichlet)
# ==============================================================================
FSF_WIDTH  <- 2.2     # in
FSF_HEIGHT <- 2.4     # in

dom_prop <- read.csv(file.path(DIRICHLET_DIR, "domain_proportions_per_sample.csv"),
                     check.names = FALSE)
dom_stat <- read.csv(file.path(DIRICHLET_DIR, "dirichlet_DKOvsWT_domains.csv"),
                     check.names = FALSE)
dom_prop$percent   <- 100 * dom_prop$proportion
dom_prop$group     <- factor(dom_prop$domain, levels = DOMAIN_ORDER)
dom_prop$condition <- factor(dom_prop$condition, levels = c(REFERENCE_CONDITION, TEST_CONDITION))
dom_stat$group     <- dom_stat$domain
stopifnot(!anyNA(dom_prop$group), setequal(dom_stat$group, DOMAIN_ORDER),
          nrow(dom_prop) == length(DOMAIN_ORDER) * length(SAMPLE_COLORS))

cat("Figure AuxH, Dirichlet FDR-adjusted P:\n")
print(dom_stat[order(dom_stat$p.adj), c("domain", "pval", "p.adj")], row.names = FALSE)

p_sf <- dirichlet_boxplot(dom_prop, dom_stat, "Cells in domain (%)", x_labels = disp_domain)
save_pdf_png(p_sf, file.path(FIG_DIR, "FigureAuxH_domain_percentages"),
             width = FSF_WIDTH, height = FSF_HEIGHT)
cat(sprintf("Figure AuxH: %.1f x %.1f in, saved to %s\n", FSF_WIDTH, FSF_HEIGHT, FIG_DIR))

# Table AuxH: Dirichlet-regression statistics behind Figure AuxH, in figure order
# (domains under their data names, DOMAIN_NAMES)
t_sf <- dirichlet_table(dom_prop, dom_stat, "domain")
write.csv(t_sf, file.path(TAB_DIR, "TableAuxH_domain_percentages_dirichlet.csv"), row.names = FALSE)

# ==============================================================================
# 9. Figure AuxI — tumor proximity score across the tissue
# ==============================================================================
FSH_NCOL        <- 4       # panels per row (max samples per condition), as supplementary Figure Sb
FSH_MAPS_W      <- 3.6     # in, 2 x 4 grid of maps
FSH_LEGEND_W    <- 0.5     # in
FSH_PTSIZE      <- 1.6     # scattermore point size (pixels at FIG_DPI), as supplementary Figure Sb
FSH_SCALEBAR_UM <- 500
FSH_PAD         <- 1.03    # margin around the largest tissue

sh <- data.table::fread(file.path(TRAJ_DIR, "spatial_tumor_score_field_data.csv"),
                        data.table = FALSE)
stopifnot(setequal(unique(sh$sample), names(SAMPLE_COLORS)), !anyNA(sh$tumor_score))
# Centre each tissue on its bounding box; one common square window for all panels
for (s in unique(sh$sample)) {
  i <- sh$sample == s
  sh$x[i] <- sh$x[i] - mean(range(sh$x[i]))
  sh$y[i] <- sh$y[i] - mean(range(sh$y[i]))
}
sh_half <- FSH_PAD * max(abs(c(sh$x, sh$y)))
sh_lims <- c(-sh_half, sh_half)
sh_panel_in <- FSH_MAPS_W / FSH_NCOL
sh_px <- round(sh_panel_in * FIG_DPI)
FSH_HEIGHT <- 2 * (sh_panel_in + 0.13)
set.seed(SEED)
sh <- sh[sample(nrow(sh)), ]   # shuffled draw order, as supplementary Figure Sb

# One sample panel (NA = empty slot; the first empty slot carries the scale bar)
fsh_panel <- function(s, scale_bar = FALSE) {
  d <- if (is.na(s)) sh[0, ] else sh[sh$sample == s, ]
  p <- ggplot(d, aes(x, y)) +
    scattermore::geom_scattermore(aes(colour = tumor_score), pointsize = FSH_PTSIZE,
                                  pixels = c(sh_px, sh_px), interpolate = FALSE) +
    scale_colour_viridis_c(option = "magma", limits = c(0, 1), name = "Tumor\nproximity\nscore") +
    coord_fixed(xlim = sh_lims, ylim = sh_lims, expand = FALSE) +
    labs(title = if (is.na(s)) " " else disp(s)) +
    theme_void(base_family = FIG_FONT) +
    theme(plot.title = element_text(size = FIG_TITLE_PT, hjust = 0.5, margin = margin(b = 2)),
          legend.title = element_text(size = FIG_TEXT_PT), legend.text = element_text(size = FIG_TEXT_PT),
          legend.key.width = unit(5, "pt"), legend.key.height = unit(18, "pt"),
          plot.margin = margin(1, 1, 1, 1))
  if (scale_bar)
    p <- p +
      annotate("segment", x = -FSH_SCALEBAR_UM / 2, xend = FSH_SCALEBAR_UM / 2, y = 0, yend = 0,
               linewidth = 0.5, lineend = "butt") +
      annotate("text", x = 0, y = 0.07 * diff(sh_lims), label = paste0(FSH_SCALEBAR_UM, " µm"),
               hjust = 0.5, vjust = 0, size = FIG_TEXT_PT / .pt, family = FIG_FONT)
  p
}
sh_slots <- unlist(lapply(list(WT_SAMPLES, DKO_SAMPLES), function(s)
  c(s, rep(NA, FSH_NCOL - length(s)))))
sh_sb <- which(is.na(sh_slots))[1]
p_sh <- wrap_plots(lapply(seq_along(sh_slots), function(k)
  fsh_panel(sh_slots[k], scale_bar = isTRUE(k == sh_sb))), ncol = FSH_NCOL) +
  plot_layout(guides = "collect")
save_pdf_png(p_sh, file.path(FIG_DIR, "FigureAuxI_tumor_proximity_score_maps"),
             width = FSH_MAPS_W + FSH_LEGEND_W, height = FSH_HEIGHT)
cat(sprintf("Figure AuxI: %d cells, window +/- %.0f µm, %.1f x %.2f in\n", nrow(sh), sh_half,
            FSH_MAPS_W + FSH_LEGEND_W, FSH_HEIGHT))

# Table AuxI: one row per cell, coordinates as plotted (µm, centred per tissue)
t_sh <- data.frame(cell_id = sh$cell_id, sample = sh$sample,
                   condition = ifelse(sh$sample %in% WT_SAMPLES, REFERENCE_CONDITION, TEST_CONDITION),
                   x_um = round(sh$x, 2), y_um = round(sh$y, 2), tumor_proximity_score = sh$tumor_score)
t_sh <- t_sh[order(match(t_sh$sample, names(SAMPLE_COLORS)), t_sh$cell_id), ]
data.table::fwrite(t_sh, file.path(TAB_DIR, "TableAuxI_tumor_proximity_score_cells.csv"))

# ==============================================================================
# 10. Figure AuxJ — CD8+ T genes whose expression changes along tumor proximity,
#    grouped by function
# ==============================================================================
# Functional category of each gene, in plotting order (top to bottom); a copy of
# FSI_CATEGORIES in Figures_tables_part2_sup.R (Figure Se heatmap), keep the
# two in sync. Edit by hand: a gene may be in at most one category; heatmap genes not listed here go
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
FSI_WIDTH     <- 4.2                 # in
FSI_ROW_PT    <- 6                   # pt per gene row
FSI_STRIP_CH  <- 18                  # category label line length (characters)
FSI_Z_LIMITS  <- c(-2, 2)            # colour range of the z-score, as 15_04

si <- readRDS(file.path(TRAJ_DIR, FSI_CELLTYPE,
                        sprintf("trajectory_heatmap_data_%s.rds", FSI_MODEL)))
stopifnot(!anyDuplicated(unlist(FSI_CATEGORIES)))
si_genes <- rownames(si$z_wt)
si_missing <- setdiff(unlist(FSI_CATEGORIES), si_genes)
if (length(si_missing))
  message("Figure AuxJ: listed genes not in the heatmap, skipped: ",
          paste(si_missing, collapse = ", "))
si_cat <- setNames(rep(FSI_OTHER, length(si_genes)), si_genes)
for (k in names(FSI_CATEGORIES))
  si_cat[intersect(FSI_CATEGORIES[[k]], si_genes)] <- k
si_levels <- intersect(c(names(FSI_CATEGORIES), FSI_OTHER), si_cat)

# Within a category, genes from most up to most down in DKO (mean z difference)
si_diff <- rowMeans(si$z_dko - si$z_wt)
si_order <- si_genes[order(match(si_cat, si_levels), -si_diff)]

ng <- ncol(si$z_wt)
si_long <- do.call(rbind, lapply(c(REFERENCE_CONDITION, TEST_CONDITION), function(cond) {
  z <- if (cond == REFERENCE_CONDITION) si$z_wt else si$z_dko
  data.frame(gene = rep(si_genes, times = ng), x = rep(seq_len(ng), each = length(si_genes)),
             z = as.vector(z), condition = cond)
}))
si_long$condition <- factor(si_long$condition, levels = c(REFERENCE_CONDITION, TEST_CONDITION))
si_long$category  <- factor(si_cat[si_long$gene], levels = si_levels)
si_long$gene      <- factor(si_long$gene, levels = rev(si_order))   # first gene on top

# Vector tiles, not geom_raster: PDF viewers (e.g. Preview) smooth an embedded
# raster even when it is flagged not to interpolate. Each tile is outlined in its
# own fill colour so no hairline seams show between tiles.
p_sh_heat <- ggplot(si_long, aes(x, gene, fill = z, colour = z)) +
  geom_tile(linewidth = 0.1) +
  facet_grid(category ~ condition, scales = "free_y", space = "free_y", switch = "y",
             labeller = labeller(condition = as_labeller(disp),
                                 category = label_wrap_gen(FSI_STRIP_CH))) +
  scale_fill_gradientn(colours = viridis::inferno(5), limits = FSI_Z_LIMITS,
                       oob = scales::squish, name = "Fitted\nz-score") +
  scale_colour_gradientn(colours = viridis::inferno(5), limits = FSI_Z_LIMITS,
                         oob = scales::squish, guide = "none") +
  scale_x_continuous(expand = c(0, 0)) +
  scale_y_discrete(expand = c(0, 0)) +
  labs(x = NULL, y = NULL) +
  theme_fig() +
  theme(axis.line = element_blank(), axis.ticks = element_blank(),
        axis.text.x = element_blank(),
        axis.text.y = element_text(size = FIG_SMALL_PT, face = "italic"),
        panel.border = element_rect(fill = NA, colour = "black", linewidth = 0.25),
        panel.spacing.x = unit(4, "pt"), panel.spacing.y = unit(2.5, "pt"),
        strip.background = element_blank(), strip.placement = "outside", strip.clip = "off",
        strip.text.x = element_text(size = FIG_TITLE_PT, colour = "black"),
        strip.text.y.left = element_text(size = FIG_TEXT_PT, colour = "black", angle = 0,
                                         hjust = 1, lineheight = 0.95),
        legend.key.width = unit(5, "pt"), legend.key.height = unit(18, "pt"),
        plot.margin = margin(3, 3, 0, 3))

# x axis: an arrow under each panel with "Tumor sparse" and "Tumor core" under its
# ends; a separate strip (same facet columns) that patchwork aligns to the panels
si_axis <- data.frame(condition = factor(c(REFERENCE_CONDITION, TEST_CONDITION),
                                         levels = levels(si_long$condition)))
p_sh_axis <- ggplot(si_axis) +
  annotate("segment", x = 1, xend = ng, y = 0.8, yend = 0.8, linewidth = 0.3,
           arrow = arrow(length = unit(3, "pt"), type = "closed")) +
  annotate("text", x = 1, y = 0.2, label = "Tumor sparse", hjust = 0,
           size = FIG_TEXT_PT / .pt, family = FIG_FONT) +
  annotate("text", x = ng, y = 0.2, label = "Tumor core", hjust = 1,
           size = FIG_TEXT_PT / .pt, family = FIG_FONT) +
  facet_grid(. ~ condition) +
  scale_x_continuous(limits = c(1, ng), expand = c(0, 0)) +
  scale_y_continuous(limits = c(0, 1), expand = c(0, 0)) +
  coord_cartesian(clip = "off") +
  theme_void(base_family = FIG_FONT) +
  theme(strip.text = element_blank(), panel.spacing.x = unit(4, "pt"),
        plot.margin = margin(1, 3, 3, 3))
FSI_AXIS_PT <- 16
p_si <- p_sh_heat / p_sh_axis + plot_layout(heights = unit(c(1, FSI_AXIS_PT), c("null", "pt")))
FSI_HEIGHT <- (length(si_genes) * FSI_ROW_PT + (length(si_levels) - 1) * 2.5 + 20 +
               FSI_AXIS_PT) / 72
save_pdf_png(p_si, file.path(FIG_DIR, "FigureAuxJ_CD8T_tumor_proximity_trajectories"),
             width = FSI_WIDTH, height = FSI_HEIGHT)
cat(sprintf("Figure AuxJ: %d genes in %d categories (%d in %s), %.1f x %.1f in\n",
            length(si_genes), length(si_levels), sum(si_cat == FSI_OTHER), FSI_OTHER,
            FSI_WIDTH, FSI_HEIGHT))

# Table AuxJ: one row per gene in figure order, with its category and the 15_04
# condition tests (shape = trajectory shape, level = overall level, DKO vs WT)
si_sig <- si$sig[match(si_order, si$sig$gene), ]
t_si <- data.frame(functional_category = si_cat[si_order], gene = si_order,
                   significant_in = si_sig$category,
                   P_shape = si_sig$p_shape, P_adj_BH_shape = si_sig$fdr_shape,
                   P_level = si_sig$p_level, P_adj_BH_level = si_sig$fdr_level,
                   mean_log_fit_DKO_minus_WT = unname(rowMeans(si$fit_dko - si$fit_wt)[si_order]),
                   mean_z_DKO_minus_WT = unname(si_diff[si_order]))
write.csv(t_si, file.path(TAB_DIR, "TableAuxJ_CD8T_tumor_proximity_trajectories.csv"),
          row.names = FALSE)

# ==============================================================================
# 11. Figure AuxK — bubble plot of all CD8+ T tumor-proximity genes, sgNT vs DKO
#     (full version of Figure Se; genes, categories and order as AuxJ)
# ==============================================================================
# CD8+ T cells of 15_04's trajectory: Tier1 "CD8+ T" passing the cell QC;
# log-normalized as in 03_01 (only if "data" holds raw counts)
seu <- readRDS(file.path(PROJECT_DIR, "output", "R", "DKO_banksy_merged.rds"))
cd8_cells <- colnames(seu)[seu$Tier1_celltype == "CD8+ T" &
                             seu$total_counts >= MIN_TOTAL_COUNTS &
                             seu$n_genes_by_counts >= MIN_GENES_DETECTED]
DefaultAssay(seu) <- "RNA"
cd8 <- DietSeurat(subset(seu, cells = cd8_cells), assays = "RNA", dimreducs = NULL)
rm(seu); invisible(gc())
if (identical(GetAssayData(cd8, assay = "RNA", layer = "data"),
              GetAssayData(cd8, assay = "RNA", layer = "counts"))) {
  cd8 <- NormalizeData(cd8, assay = "RNA")
}

# Mean expression per condition from the CD8+ T cells of 15_04's trajectory
# (cd8). Colour = mean expression scaled per gene to its higher condition
# (mean / max, 0-1; with only two groups a min-max or z scaling would always
# give 0 and 1 or -0.7 and 0.7); size = % of cells with >= 1 count.
FSC_STRIP_CH <- 22                    # category label line length (characters)
FSC_ROW_PT   <- 6.2                   # pt per gene row
FSC_WIDTH    <- 2.4                   # in
stopifnot(all(si_order %in% rownames(cd8)))
cd8_expr <- expm1(GetAssayData(cd8, assay = "RNA", layer = "data")[si_order, ])
cd8_cond <- factor(as.character(cd8$condition), levels = c(REFERENCE_CONDITION, TEST_CONDITION))

# One row per gene x condition: mean expression, % expressing, scaled mean
bubble_data <- function(genes) {
  d <- do.call(rbind, lapply(levels(cd8_cond), function(g) {
    x <- cd8_expr[genes, cd8_cond == g, drop = FALSE]
    data.frame(gene = genes, condition = g, n_cells = ncol(x),
               mean_expr = Matrix::rowMeans(x), pct = 100 * Matrix::rowMeans(x > 0))
  }))
  d$scaled    <- d$mean_expr / ave(d$mean_expr, d$gene, FUN = max)
  d$scaled[is.nan(d$scaled)] <- 0
  d$condition <- factor(d$condition, levels = levels(cd8_cond))
  d$gene      <- factor(d$gene, levels = rev(genes))   # first gene on top
  d$category  <- factor(si_cat[as.character(d$gene)], levels = intersect(si_levels, si_cat[genes]))
  d
}

fsc_bubble <- function(d, title) {
  ggplot(d, aes(condition, gene)) +
    geom_point(aes(size = pct, colour = scaled)) +
    facet_grid(category ~ ., scales = "free_y", space = "free_y", switch = "y",
               labeller = labeller(category = label_wrap_gen(FSC_STRIP_CH))) +
    scale_size_area(max_size = 2.6, limits = c(0, 100), breaks = c(25, 50, 75),
                    name = "% expressing") +
    scale_colour_gradient(low = "grey85", high = "blue", limits = c(0, 1), breaks = c(0, 0.5, 1),
                          name = "Scaled mean expr.") +
    scale_x_discrete(labels = disp) +
    labs(x = NULL, y = NULL, title = title) +
    theme_fig() +
    theme(axis.text.y = element_text(size = FIG_SMALL_PT, face = "italic"),
          axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
          panel.grid.major = element_line(colour = "grey92", linewidth = 0.25),
          panel.border = element_rect(fill = NA, colour = "grey60", linewidth = 0.25),
          axis.line = element_blank(),
          panel.spacing.y = unit(1.5, "pt"),
          strip.background = element_blank(), strip.placement = "outside", strip.clip = "off",
          strip.text.y.left = element_text(size = FIG_TEXT_PT, colour = "black", angle = 0,
                                           hjust = 1, lineheight = 0.95),
          legend.position = "bottom", legend.box = "vertical", legend.title.position = "top",
          legend.justification = "center", legend.key.size = unit(6, "pt"),
          legend.spacing.y = unit(2, "pt"), legend.margin = margin(0, 0, 0, 0),
          legend.box.spacing = unit(3, "pt")) +
    guides(colour = guide_colourbar(order = 1, barwidth = unit(40, "pt"), barheight = unit(4, "pt")),
           size = guide_legend(order = 2, keywidth = unit(7, "pt")))
}
bubble_height <- function(d) (nlevels(d$gene) * FSC_ROW_PT + (nlevels(d$category) - 1) * 1.5 + 110) / 72

# Table: one row per gene x condition, in figure order
sc_table <- function(d) {
  t <- data.frame(functional_category = d$category, gene = d$gene, condition = d$condition,
                  n_cells = d$n_cells, mean_expr_normalized = d$mean_expr,
                  pct_expressing = d$pct, scaled_mean_expr = d$scaled)
  t[order(match(as.character(t$gene), si_order), t$condition), ]
}

ak_df <- bubble_data(si_order)
p_ak <- fsc_bubble(ak_df, "Spatially-aware DE genes")
FAK_HEIGHT <- bubble_height(ak_df)
save_pdf_png(p_ak, file.path(FIG_DIR, "FigureAuxK_CD8T_spatial_DE_genes"),
             width = FSC_WIDTH, height = FAK_HEIGHT)
cat(sprintf("Figure AuxK: %d genes, %d CD8+ T cells, %.2f x %.2f in\n", length(si_order),
            ncol(cd8_expr), FSC_WIDTH, FAK_HEIGHT))
write.csv(sc_table(ak_df), file.path(TAB_DIR, "TableAuxK_CD8T_spatial_DE_genes.csv"), row.names = FALSE)

# ==============================================================================
# 12. Compiled auxiliary figure — A | B | C, D, E | F | G | H, I | J, K
# ==============================================================================
FX_MARGIN <- 0.1
FX_GAP    <- 0.08
fx_row3_w <- PAGE_WIDTH - 2 * FX_GAP - 2 * FDE_WIDTH
fx_row4_y <- FAA_HEIGHT + FAB_HEIGHT + max(FAC_HEIGHT, FDE_HEIGHT) + 3 * FX_GAP
fx_row5_y <- fx_row4_y + FAF_HEIGHT + FX_GAP
fx_row6_y <- fx_row5_y + FSD_HEIGHT + FX_GAP
fx_row7_y <- fx_row6_y + max(FSF_HEIGHT, FSH_HEIGHT) + FX_GAP
# G: the four CD8+ T colocalization panels in one row, y-axis title on the first only
p_fx_g <- wrap_plots(lapply(seq_len(nrow(FSD_PANELS)), function(i) {
  p <- fsd_panel(FSD_PANELS$panel[i])
  if (i > 1) p <- p + theme(axis.title.y = element_blank())
  p
}), nrow = 1)
fx_boxes <- list(   # letter, plot, x, y (top-left, from page top), w, h, letter colour
  list("A", p_aa, 0, 0, PAGE_WIDTH, FAA_HEIGHT, "black"),
  list("B", p_ab, 0, FAA_HEIGHT + FX_GAP, PAGE_WIDTH, FAB_HEIGHT, "white"),
  list("C", p_ac, 0, FAA_HEIGHT + FAB_HEIGHT + 2 * FX_GAP, fx_row3_w, FAC_HEIGHT, "black"),
  list("D", p_de$D, fx_row3_w + FX_GAP, FAA_HEIGHT + FAB_HEIGHT + 2 * FX_GAP, FDE_WIDTH, FDE_HEIGHT, "black"),
  list("E", p_de$E, fx_row3_w + FDE_WIDTH + 2 * FX_GAP, FAA_HEIGHT + FAB_HEIGHT + 2 * FX_GAP,
       FDE_WIDTH, FDE_HEIGHT, "black"),
  list("F", p_af, 0, fx_row4_y, FAF_WIDTH, FAF_HEIGHT, "black"),
  list("G", p_fx_g, 0, fx_row5_y, PAGE_WIDTH, FSD_HEIGHT, "black"),
  list("H", p_sf, 0, fx_row6_y, FSF_WIDTH, FSF_HEIGHT, "black"),
  list("I", p_sh, FSF_WIDTH + FX_GAP, fx_row6_y, FSH_MAPS_W + FSH_LEGEND_W, FSH_HEIGHT, "black"),
  list("J", p_si, 0, fx_row7_y, FSI_WIDTH, FSI_HEIGHT, "black"),
  list("K", p_ak, FSI_WIDTH + FX_GAP, fx_row7_y, FSC_WIDTH, FAK_HEIGHT, "black"))
fx_page_w <- PAGE_WIDTH + 2 * FX_MARGIN
fx_page_h <- fx_row7_y + max(FSI_HEIGHT, FAK_HEIGHT) + 2 * FX_MARGIN

fx_draw <- function() {
  grid::grid.newpage()
  for (b in fx_boxes) {
    x <- FX_MARGIN + b[[3]]
    y <- fx_page_h - FX_MARGIN - b[[4]]
    vp <- grid::viewport(x = unit(x, "in"), y = unit(y, "in"), width = unit(b[[5]], "in"),
                         height = unit(b[[6]], "in"), just = c("left", "top"))
    print(b[[2]], vp = vp, newpage = FALSE)
    grid::grid.text(b[[1]], x = unit(x + 0.02, "in"), y = unit(y - 0.02, "in"), just = c("left", "top"),
                    gp = grid::gpar(fontfamily = FIG_FONT, fontface = "bold", fontsize = FIG_LETTER_PT, col = b[[7]]))
  }
}
fig_pdf(file.path(FIG_DIR, "FigureAux_compiled.pdf"), width = fx_page_w, height = fx_page_h)
fx_draw(); invisible(dev.off())
png(file.path(FIG_DIR, "FigureAux_compiled.png"), width = fx_page_w, height = fx_page_h,
    units = "in", res = 300, type = "cairo")
fx_draw(); invisible(dev.off())
cat(sprintf("Compiled auxiliary figure: %.2f x %.2f in\n", fx_page_w, fx_page_h))

writeLines(capture.output(sessionInfo()), file.path(FIG_DIR, "sessionInfo_auxiliary.txt"))
cat("Outputs saved to:", FIG_DIR, "\nDone.\n")
