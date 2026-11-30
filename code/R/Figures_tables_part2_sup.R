# Figures_tables_part2_sup.R
# Publication figures and tables, part 2: supplementary figures and tables.
# Same style and conventions as Figures_tables_part1.R (Nature / Cell: Arial,
# 6-7 pt text, 0.25 pt lines, 183 mm page width); results are read from the
# analysis scripts' saved outputs, not recomputed. The reference condition is
# "WT" in the data and shown as "sgNT" in the figures (disp(); WT1 -> sgNT1);
# tables keep "WT". Spatial domains are shown as Tumor Core, Immune Shell, Distal
# Stroma and Normal Mammary (disp_domain(); DOMAIN_NAMES in the data and outputs).
#
# Figure Sa is prepared separately (not made here); lettering starts at Sb.
# All composition panels show percentages (0-100), not proportions.
#
# Figure Sb: Tier1 cell-type percentages per sample (stacked bar), as 01_01's
#   celltype_proportions_per_sample; samples in SAMPLE_COLORS order, total cells (thousands)
#   per sample above each bar.
# Figure Sc: non-immune (epithelial and stromal) cell-type percentages per
#   sample, DKO vs WT (re-styled from 11_01's epi_fib_proportions_boxplot.pdf),
#   y axis in % of non-immune cells, as Figure 7b. Brackets mark groups with a
#   Dirichlet-regression FDR-adjusted P below DIR_SIG_ALPHA (none here);
#   statistics read from 11_01's outputs, not recomputed.
# Figures Sd1-Sd4: per-sample colocalization of CD8+ T C0-C3 with tumor cells
#   (re-styled from 20_01's focal_vs_random_per_sample), one panel per subtype
#   (Sd1 C0 ... Sd4 C3), all on one y range.
#   y = sample-specific colocalization, log2(observed / expected fraction of the
#   subtype's graph links that reach tumor cells), expected from random non-tumor
#   cells of the same section, as in Figures 7e-h; above 0 = closer to tumor
#   than random cells, below 0 = farther. Grey bar = 95% range of the random-cell
#   null; stars = two-sided permutation P, FDR-adjusted across the samples of each
#   subtype (2,000 permutations, so the smallest two-sided P is ~1 x 10^-3).
#   Values read from 20_01's outputs, not recomputed.
# Figure Se: distribution of each Tier1 cell type across the merged spatial
#   domains, WT and DKO separately (as 02_03's
#   heatmap_celltype_distribution_across_domains_{WT,DKO}): each column (cell
#   type) sums to 100% within a condition; tiles labelled in %. Cell types in
#   TIER1_ORDER rather than 02_03's clustered order.
# Figure Se2: as Se, one heatmap per sample (samples in SAMPLE_COLORS order).
# Figure Sf: spatial-domain percentages per sample (% of all cells), DKO vs WT
#   (re-styled from 11_01's domain_proportions_boxplot.pdf), as Sc; brackets =
#   Dirichlet-regression FDR-adjusted P below DIR_SIG_ALPHA; statistics read from
#   11_01's outputs. (The CD8+ T C1 / C2 DEG volcanoes, formerly 7d/7e and then
#   Sf, were dropped.)
# Figure Sg: pathways up in DKO in the Tumor Core, grouped into the three 12_*
#   pathway modules with >= 3 such pathways (re-styled from 12's
#   "Tumor Core_module_up_pathways_barplot"; formerly Figure 7n); each block has
#   a bold group title above the module's common genes. Values read from 12's
#   outputs.
# Figure Sh: tumor proximity score (15_04's heat-diffusion local tumor fraction) of every cell, one
#   map per sample in the Figure 7a layout (sgNT row, DKO row, common square
#   window, scale bar); re-styled from 15_04's spatial_tumor_score_field.
# Figure Si: CD8+ T genes whose expression along tumor proximity differs between
#   DKO and WT (15_04 pseudobulk NB-GAM, BH-FDR < 0.1 on trajectory shape or
#   level; re-styled from 15_04's trajectory_heatmap_significant_pseudobulk_nb_clean).
#   Rows = population GAM curves, z-scored per gene across sgNT and DKO together;
#   x from tumor sparse to tumor core (local tumor fraction). Genes grouped by the
#   hand-edited functional categories in FSI_CATEGORIES (unlisted genes in
#   "Other"), within a category from most up to most down in DKO. Values read
#   from 15_04's trajectory_heatmap_data_pseudobulk_nb.rds.
# Compiled supplementary figure (FigureS_compiled): the panels above on one page,
#   redrawn into fixed boxes: a (empty, added by hand) | b | c; d (Sd1-Sd4 in one
#   row); e (Se, shortened); f, g, h (Sh) stacked | i (Si), f + g + h as tall as i.
#   Se2 is not included. Letters a-i match the panel file names.
#
# Input:  output/R/DKO_banksy_merged.rds (Tier1_celltype, sample, condition,
#         banksy_domain_name; metadata only)
#         output/R/11_spatial_dirichlet/{epi_fib,domain}_proportions_per_sample.csv
#         output/R/11_spatial_dirichlet/dirichlet_DKOvsWT_{epi_fib,domains}.csv
#         output/R/20_cell_cell_colocalization/CD8T_C{0-3}/focal_vs_random_per_sample.csv
#         output/R/12_DE_pathways/Tumor Core/Tumor Core_{diffPathways,pathway_modules,
#           module_summary}.csv
#         output/R/15_tumor_trajectory_working/CD8pos_T/trajectory_heatmap_data_pseudobulk_nb.rds
#         output/R/15_tumor_trajectory_working/spatial_tumor_score_field_data.csv
# Output: output/figures/FigureSb_celltype_percentages_per_sample.{pdf,png}
#         output/figures/FigureSc_nonimmune_percentages.{pdf,png}
#         output/figures/FigureSd{1-4}_CD8T_C{0-3}_tumor_colocalization.{pdf,png}
#         output/figures/FigureSe_celltype_distribution_across_domains.{pdf,png}
#         output/figures/FigureSe2_celltype_distribution_across_domains_per_sample.{pdf,png}
#         output/figures/FigureSf_domain_percentages.{pdf,png}
#         output/figures/FigureSg_tumor_core_pathway_modules.{pdf,png}
#         output/figures/FigureSh_tumor_proximity_score_maps.{pdf,png}
#         output/figures/FigureSi_CD8T_tumor_proximity_trajectories.{pdf,png}
#         output/figures/FigureS_compiled.{pdf,png}
#         output/tables/TableSb_celltype_percentages_per_sample.csv
#         output/tables/TableSc_nonimmune_percentages_dirichlet.csv
#         output/tables/TableSd_CD8T_tumor_colocalization_per_sample.csv
#         output/tables/TableSe_celltype_distribution_across_domains.csv
#         output/tables/TableSe2_celltype_distribution_across_domains_per_sample.csv
#         output/tables/TableSf_domain_percentages_dirichlet.csv
#         output/tables/TableSg_tumor_core_pathways.csv
#         output/tables/TableSh_tumor_proximity_score_cells.csv
#         output/tables/TableSi_CD8T_tumor_proximity_trajectories.csv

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

FIG_DIR <- file.path(PROJECT_DIR, "output", "figures")
TAB_DIR <- file.path(PROJECT_DIR, "output", "tables")
dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(TAB_DIR, recursive = TRUE, showWarnings = FALSE)

SEED <- 42

# --- Figure-wide style (Nature / Cell), as part 1 ------------------------------
FIG_FONT     <- "Arial"
FIG_TEXT_PT  <- 6     # axis text, legend text, labels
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
seu <- readRDS(file.path(PROJECT_DIR, "output", "R", "DKO_banksy_merged.rds"))

meta <- data.frame(
  sample    = factor(as.character(seu$sample), levels = names(SAMPLE_COLORS)),
  condition = factor(as.character(seu$condition), levels = c(REFERENCE_CONDITION, TEST_CONDITION)),
  celltype  = factor(as.character(seu$Tier1_celltype), levels = TIER1_ORDER),
  domain    = factor(as.character(seu$banksy_domain_name), levels = DOMAIN_ORDER)
)
stopifnot(!anyNA(meta))
rm(seu); invisible(gc())

# ==============================================================================
# 2. Figure Sb — cell-type percentages per sample
# ==============================================================================
FSB_WIDTH  <- 3.5   # in
FSB_HEIGHT <- 2.8   # in

sb_counts <- table(meta$sample, meta$celltype)
sb_df <- as.data.frame(100 * prop.table(sb_counts, margin = 1))
colnames(sb_df) <- c("sample", "celltype", "percent")
sb_df$n <- as.vector(sb_counts)
sb_n <- data.frame(sample = factor(rownames(sb_counts), levels = levels(meta$sample)),
                   n = rowSums(sb_counts))

p_sb <- ggplot(sb_df, aes(sample, percent, fill = celltype)) +
  geom_col(width = 0.8, colour = "white", linewidth = 0.1) +
  geom_text(data = sb_n, aes(sample, 100, label = sprintf("%.1fk", n / 1000)),
            inherit.aes = FALSE, vjust = -0.5, size = FIG_TEXT_PT / .pt, family = FIG_FONT) +
  scale_fill_manual(values = TIER1_COLORS, breaks = TIER1_ORDER, name = "Cell type") +
  scale_x_discrete(labels = disp) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.07)), breaks = seq(0, 100, 25)) +
  labs(x = NULL, y = "Cells (%)") +
  theme_fig() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
        legend.key.size = unit(6, "pt"))

save_pdf_png(p_sb, file.path(FIG_DIR, "FigureSb_celltype_percentages_per_sample"),
             width = FSB_WIDTH, height = FSB_HEIGHT)
cat(sprintf("Figure Sb: %.1f x %.1f in, saved to %s\n", FSB_WIDTH, FSB_HEIGHT, FIG_DIR))

# Table Sb: cells and percentages per sample x cell type, in figure order
t_sb <- data.frame(sample     = sb_df$sample,
                   condition  = ifelse(sb_df$sample %in% WT_SAMPLES, REFERENCE_CONDITION,
                                       TEST_CONDITION),
                   cell_type  = sb_df$celltype,
                   n_cells    = sb_df$n,
                   percent    = sb_df$percent)
t_sb <- t_sb[order(t_sb$sample, t_sb$cell_type), ]
write.csv(t_sb, file.path(TAB_DIR, "TableSb_celltype_percentages_per_sample.csv"), row.names = FALSE)

# ==============================================================================
# 3. Figure Sc — non-immune cell-type percentages, DKO vs WT (Dirichlet)
# ==============================================================================
FSC_WIDTH     <- 2.8     # in
FSC_HEIGHT    <- 2.4     # in
DIR_SIG_ALPHA <- 0.05    # bracket shown when Dirichlet FDR-adjusted P < this (Sc, Sf)
DIR_DODGE     <- 0.75

DIRICHLET_DIR <- file.path(PROJECT_DIR, "output", "R", "11_spatial_dirichlet")

star_label <- function(p) ifelse(p < 0.001, "***", ifelse(p < 0.01, "**", "*"))

# Per-sample percentages by condition (box + points), with a bracket over each
# group whose Dirichlet FDR-adjusted P is below DIR_SIG_ALPHA (as Figure 7b).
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
# Table 7b: 11_01 fits the "common" parametrization, so each coefficient is the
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

ef_prop <- read.csv(file.path(DIRICHLET_DIR, "epi_fib_proportions_per_sample.csv"),
                    check.names = FALSE)
ef_stat <- read.csv(file.path(DIRICHLET_DIR, "dirichlet_DKOvsWT_epi_fib.csv"),
                    check.names = FALSE)
ef_prop$percent   <- 100 * ef_prop$proportion
ef_prop$group     <- factor(ef_prop$celltype, levels = EPITHELIAL_STROMAL_CELLTYPES)
ef_prop$condition <- factor(ef_prop$condition, levels = c(REFERENCE_CONDITION, TEST_CONDITION))
ef_stat$group     <- ef_stat$celltype
stopifnot(!anyNA(ef_prop$group), setequal(ef_stat$group, EPITHELIAL_STROMAL_CELLTYPES),
          nrow(ef_prop) == length(EPITHELIAL_STROMAL_CELLTYPES) * length(SAMPLE_COLORS))

cat("Figure Sc, Dirichlet FDR-adjusted P:\n")
print(ef_stat[order(ef_stat$p.adj), c("celltype", "pval", "p.adj")], row.names = FALSE)

p_sc <- dirichlet_boxplot(ef_prop, ef_stat, "Non-immune cells (%)")
save_pdf_png(p_sc, file.path(FIG_DIR, "FigureSc_nonimmune_percentages"),
             width = FSC_WIDTH, height = FSC_HEIGHT)
cat(sprintf("Figure Sc: %.1f x %.1f in, saved to %s\n", FSC_WIDTH, FSC_HEIGHT, FIG_DIR))

# Table Sc: Dirichlet-regression statistics behind Figure Sc, in figure order
t_sc <- dirichlet_table(ef_prop, ef_stat, "cell_type")
write.csv(t_sc, file.path(TAB_DIR, "TableSc_nonimmune_percentages_dirichlet.csv"), row.names = FALSE)

# ==============================================================================
# 4. Figures Sd1-Sd4 — per-sample colocalization of CD8+ T C0-C3 with tumor,
#    one panel per subtype
# ==============================================================================
FSD_SUBTYPES  <- c("0", "1", "2", "3")           # CD8+ T clusters (res 0.5)
FSD_TARGET    <- "Tumor"                         # 20_01 target group
FSD_PANELS    <- data.frame(panel = paste0("Sd", seq_along(FSD_SUBTYPES)), subtype = FSD_SUBTYPES)
FSD_SIG_ALPHA <- 0.05                            # star shown when FDR-adjusted P < this
FSD_WIDTH     <- 2.3                             # in, per panel
FSD_HEIGHT    <- 1.9                             # in, per panel

COLOC_DIR <- file.path(PROJECT_DIR, "output", "R", "20_cell_cell_colocalization")

sd_df <- do.call(rbind, lapply(FSD_SUBTYPES, function(cl) {
  read.csv(file.path(COLOC_DIR, paste0("CD8T_C", cl), "focal_vs_random_per_sample.csv"))
}))
sd_df <- sd_df[sd_df$target == FSD_TARGET, ]
sd_df$panel     <- FSD_PANELS$panel[match(sub("^CD8T_C", "", sd_df$subtype), FSD_PANELS$subtype)]
sd_df$sample    <- factor(sd_df$sample, levels = names(SAMPLE_COLORS))
sd_df$condition <- factor(sd_df$condition, levels = c(REFERENCE_CONDITION, TEST_CONDITION))
sd_df$subtype   <- factor(sub("^CD8T_C", "CD8+ T C", sd_df$subtype),
                          levels = paste0("CD8+ T C", FSD_SUBTYPES))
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
  stem <- sprintf("Figure%s_CD8T_C%s_tumor_colocalization", pn, FSD_PANELS$subtype[i])
  save_pdf_png(fsd_panel(pn), file.path(FIG_DIR, stem), width = FSD_WIDTH, height = FSD_HEIGHT)
}
cat(sprintf("Figures Sd1-Sd%d: %.1f x %.1f in each, saved to %s\n", nrow(FSD_PANELS),
            FSD_WIDTH, FSD_HEIGHT, FIG_DIR))

# Table Sd: per-sample statistics behind Figures Sd1-Sd4, in panel order
t_sd <- data.frame(panel                   = sd_df$panel,
                   subtype                 = sd_df$subtype,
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
write.csv(t_sd, file.path(TAB_DIR, "TableSd_CD8T_tumor_colocalization_per_sample.csv"),
          row.names = FALSE)

# ==============================================================================
# 5. Figure Se — distribution of cell types across domains, WT and DKO;
#    Figure Se2 — the same for every sample
# ==============================================================================
FSE_WIDTH   <- PAGE_WIDTH
FSE_HEIGHT  <- 3.2    # in, two stacked 4-row heatmaps
FSE2_HEIGHT <- 9.0    # in, seven stacked 4-row heatmaps
FSE_COLORS  <- c("#FFFFFF", "#A8D8E8", "#4A9FBC")   # as 02_03

# Per level of meta[[by]] (condition or sample): percentage of each cell type's
# cells that fall in each domain
se_percent <- function(by) {
  d <- do.call(rbind, lapply(levels(meta[[by]]), function(g) {
    m <- meta[meta[[by]] == g, ]
    counts <- table(m$celltype, m$domain)
    pct <- 100 * prop.table(counts, margin = 1)   # NaN for a cell type absent in g
    d <- as.data.frame(pct)
    colnames(d) <- c("celltype", "domain", "percent")
    d$n <- as.vector(counts)
    d$n_celltype <- as.vector(rowSums(counts)[d$celltype])
    d$group <- g
    d
  }))
  d$percent[is.nan(d$percent)] <- NA
  d$group  <- factor(d$group, levels = levels(meta[[by]]))
  d$domain <- factor(d$domain, levels = rev(DOMAIN_ORDER))   # first domain on top
  d
}

# Heatmaps stacked by group (one 4-row heatmap per condition or sample)
se_heatmap <- function(d) {
  ggplot(d, aes(celltype, domain, fill = percent)) +
    geom_tile(colour = "grey70", linewidth = 0.15) +
    geom_text(aes(label = ifelse(is.na(percent), "", sprintf("%.0f", percent))),
              size = (FIG_TEXT_PT - 1) / .pt, family = FIG_FONT) +
    facet_wrap(~ group, ncol = 1, labeller = as_labeller(disp)) +
    scale_fill_gradientn(colours = FSE_COLORS, limits = c(0, 100), na.value = "grey90",
                         name = "% of\ncell type") +
    scale_x_discrete(expand = c(0, 0)) +
    scale_y_discrete(expand = c(0, 0), labels = disp_domain) +
    labs(x = NULL, y = NULL) +
    theme_fig() +
    theme(axis.line = element_blank(),
          axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
          strip.background = element_blank(),
          strip.text = element_text(size = FIG_TITLE_PT, colour = "black"),
          legend.key.width = unit(5, "pt"),
          legend.key.height = unit(14, "pt"))
}

# Table of a se_percent() result: cells and percentages per group x cell type x domain
se_table <- function(d, by) {
  t <- data.frame(group            = d$group,
                  cell_type        = d$celltype,
                  domain           = factor(d$domain, levels = DOMAIN_ORDER),
                  n_cells          = d$n,
                  n_cells_celltype = d$n_celltype,
                  percent          = d$percent)
  t <- t[order(t$group, t$cell_type, t$domain), ]
  names(t)[1] <- by
  t
}

se_df <- se_percent("condition")
save_pdf_png(se_heatmap(se_df), file.path(FIG_DIR, "FigureSe_celltype_distribution_across_domains"),
             width = FSE_WIDTH, height = FSE_HEIGHT)
cat(sprintf("Figure Se: %.1f x %.1f in, saved to %s\n", FSE_WIDTH, FSE_HEIGHT, FIG_DIR))
write.csv(se_table(se_df, "condition"),
          file.path(TAB_DIR, "TableSe_celltype_distribution_across_domains.csv"), row.names = FALSE)

# Figure Se2: per sample, samples in SAMPLE_COLORS order. A cell type with few
# cells in a sample gives noisy percentages; n_cells_celltype is in Table Se2.
se2_df <- se_percent("sample")
save_pdf_png(se_heatmap(se2_df),
             file.path(FIG_DIR, "FigureSe2_celltype_distribution_across_domains_per_sample"),
             width = FSE_WIDTH, height = FSE2_HEIGHT)
cat(sprintf("Figure Se2: %.1f x %.1f in, saved to %s\n", FSE_WIDTH, FSE2_HEIGHT, FIG_DIR))
t_se2 <- se_table(se2_df, "sample")
t_se2 <- cbind(t_se2[1], condition = ifelse(t_se2$sample %in% WT_SAMPLES, REFERENCE_CONDITION,
                                            TEST_CONDITION), t_se2[-1])
write.csv(t_se2, file.path(TAB_DIR, "TableSe2_celltype_distribution_across_domains_per_sample.csv"),
          row.names = FALSE)
cat("Figure Se2, fewest cells of a cell type in a sample:\n")
print(head(unique(t_se2[order(t_se2$n_cells_celltype), c("sample", "cell_type", "n_cells_celltype")]), 5),
      row.names = FALSE)

# ==============================================================================
# 6. Figure Sf — spatial-domain percentages, DKO vs WT (Dirichlet)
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

cat("Figure Sf, Dirichlet FDR-adjusted P:\n")
print(dom_stat[order(dom_stat$p.adj), c("domain", "pval", "p.adj")], row.names = FALSE)

p_sf <- dirichlet_boxplot(dom_prop, dom_stat, "Cells in domain (%)", x_labels = disp_domain)
save_pdf_png(p_sf, file.path(FIG_DIR, "FigureSf_domain_percentages"),
             width = FSF_WIDTH, height = FSF_HEIGHT)
cat(sprintf("Figure Sf: %.1f x %.1f in, saved to %s\n", FSF_WIDTH, FSF_HEIGHT, FIG_DIR))

# Table Sf: Dirichlet-regression statistics behind Figure Sf, in figure order
# (domains under their data names, DOMAIN_NAMES)
t_sf <- dirichlet_table(dom_prop, dom_stat, "domain")
write.csv(t_sf, file.path(TAB_DIR, "TableSf_domain_percentages_dirichlet.csv"), row.names = FALSE)

# ==============================================================================
# 7. Figure Sg — Tumor Core pathways up in DKO, grouped by pathway module
#    (formerly Figure 7n)
# ==============================================================================
# Module id (12_* "_pathway_modules.csv") -> group title, in plotting order
FSG_GROUPS <- c("6"  = "Killer cell-mediated cytotoxicity",
                "8"  = "T cell activation",
                "14" = "IL2/IL15 signaling")
FSG_DOMAIN     <- "3"                   # Tumor Core (DOMAIN_NAMES)
FSG_WIDTH      <- 3.55                  # in
FSG_HEIGHT     <- 3.9
FSG_NAME_CHARS <- 60                    # pathway-name line length (all names fit one line)
FSG_CUT_CHARS  <- 44                    # where the one very long KEGG name is cut
FSG_BOX_W      <- 0.9                   # in, common-genes box column
FSG_BAR_W      <- 0.6                   # in, bar panel

PATH_DIR <- file.path(PROJECT_DIR, "output", "R", "12_DE_pathways", "Tumor Core")
pw  <- read.csv(file.path(PATH_DIR, "Tumor Core_diffPathways.csv"), row.names = 1)
pwm <- read.csv(file.path(PATH_DIR, "Tumor Core_pathway_modules.csv"))
pws <- read.csv(file.path(PATH_DIR, "Tumor Core_module_summary.csv"))
pw$module <- pwm$module[match(pw$standard_name, pwm$standard_name)]

# Same selection as 12_pathway_activity.R: significant (adj.P.Val < FDR_THRESHOLD),
# up in DKO, in modules with >= 3 such pathways
pw_up <- pw[!is.na(pw$adj.P.Val) & pw$adj.P.Val < FDR_THRESHOLD & pw$logFC > 0, ]
n_mod <- table(pw_up$module)
pw_up <- pw_up[pw_up$module %in% names(n_mod)[n_mod >= 3], ]
stopifnot(setequal(unique(pw_up$module), as.integer(names(FSG_GROUPS))))
pw_up$neg_log_p <- -log10(pw_up$P.Value)

# Pathway label: name without its database prefix, on one line (the database is
# kept in Table Sg).
# The one very long KEGG name loses its boilerplate prefix and is cut at a step.
pw_up$source <- sub("^\\(([^)]*)\\).*$", "\\1", pw_up$display_name)
pw_up$name   <- sub("^\\([^)]*\\) ", "", pw_up$display_name)
pw_up$name   <- sub("Pathway Definition from KEGG: ", "", pw_up$name, fixed = TRUE)
long <- nchar(pw_up$name) > FSG_NAME_CHARS
pw_up$name[long] <- paste0(sub(" -> [^>]*$", "", substr(pw_up$name[long], 1, FSG_CUT_CHARS)),
                           " -> \u2026")
wrap_name <- function(x) {
  w <- strsplit(x, " ")[[1]]
  paste(vapply(split(w, wrap_word_lines(w, FSG_NAME_CHARS)), paste, character(1), collapse = " "),
        collapse = "<br>")
}
pw_up$label <- vapply(pw_up$name, wrap_name, character(1))

x_max <- max(pw_up$neg_log_p) * 1.05

# Bars of one group, with the group title in bold above them
fsg_bars <- function(mod, last = FALSE) {
  d <- pw_up[pw_up$module == as.integer(mod), ]
  d <- d[order(d$neg_log_p), ]
  d$label <- factor(d$label, levels = d$label)
  ggplot(d, aes(neg_log_p, label)) +
    geom_col(width = 0.7, fill = CONDITION_COLORS[[TEST_CONDITION]]) +
    scale_x_continuous(limits = c(0, x_max), expand = expansion(mult = c(0, 0))) +
    labs(title = FSG_GROUPS[[mod]], y = NULL,
         x = if (last) expression(-log[10]~italic(P)) else NULL) +
    theme_fig() +
    theme(plot.title = element_text(size = FIG_TEXT_PT, face = "bold", hjust = 0,
                                    margin = margin(b = 1.5)),
          plot.title.position = "plot",
          axis.text.y = ggtext::element_markdown(size = FIG_TEXT_PT - 1, hjust = 1,
                                                 lineheight = 1.05),
          axis.ticks.y = element_blank(),
          axis.text.x = if (last) element_text(size = FIG_TEXT_PT) else element_blank(),
          axis.ticks.x = if (last) element_line(linewidth = 0.25) else element_blank(),
          plot.margin = margin(2, 2, if (last) 1 else 5, 2))
}

# The group's common genes (12_* module core genes) in a box right of its bars
fsg_genes <- function(mod) {
  genes <- strsplit(pws$core_genes[pws$module == as.integer(mod)], ";")[[1]]
  ggplot() +
    ggtext::geom_textbox(aes(x = 0, y = 0.5,
                             label = paste0("<span style='color:grey35'>Common genes</span><br>*",
                                            paste(genes, collapse = ", "), "*")),
                         width = unit(1, "npc"), hjust = 0, vjust = 0.5, halign = 0,
                         size = (FIG_TEXT_PT - 1) / .pt, family = FIG_FONT, lineheight = 1.1,
                         box.colour = "grey60", box.size = 0.25, box.r = unit(1.5, "pt"),
                         box.padding = unit(c(2, 3, 2, 3), "pt"), fill = "grey97") +
    scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) +
    scale_y_continuous(limits = c(0, 1), expand = c(0, 0)) +
    theme_void() + theme(plot.margin = margin(2, 0, 2, 4))
}

fsg_n <- as.integer(table(pw_up$module)[names(FSG_GROUPS)])
fsg_plots <- unlist(lapply(seq_along(FSG_GROUPS), function(k) {
  mod <- names(FSG_GROUPS)[k]
  list(fsg_bars(mod, last = k == length(FSG_GROUPS)), fsg_genes(mod))
}), recursive = FALSE)
p_sg <- wrap_plots(fsg_plots, ncol = 2, widths = c(FSG_BAR_W, FSG_BOX_W), heights = fsg_n) +
  plot_annotation(title = sprintf("Pathways up in %s, %s", TEST_CONDITION,
                                  tolower(disp_domain(DOMAIN_NAMES[[FSG_DOMAIN]]))),
                  theme = theme(plot.title = element_text(size = FIG_TITLE_PT, family = FIG_FONT,
                                                          hjust = 0.5, margin = margin(b = 2))))
save_pdf_png(p_sg, file.path(FIG_DIR, "FigureSg_tumor_core_pathway_modules"),
             width = FSG_WIDTH, height = FSG_HEIGHT)

# Table Sg: the pathways in Sg with their group, statistics and module common genes
t_sg <- do.call(rbind, lapply(names(FSG_GROUPS), function(mod) {
  d <- pw_up[pw_up$module == as.integer(mod), ]
  d <- d[order(d$P.Value), ]
  data.frame(group = FSG_GROUPS[[mod]], module = as.integer(mod), pathway = d$display_name,
             standard_name = d$standard_name, logFC_DKO_vs_WT = d$logFC, t = d$t,
             P = d$P.Value, P_adj_BH = d$adj.P.Val,
             common_genes = gsub(";", ", ", pws$core_genes[pws$module == as.integer(mod)]))
}))
write.csv(t_sg, file.path(TAB_DIR, "TableSg_tumor_core_pathways.csv"), row.names = FALSE)
cat(sprintf("Figure Sg: %d pathways in %d groups, %.2f x %.2f in\n", nrow(t_sg),
            length(FSG_GROUPS), FSG_WIDTH, FSG_HEIGHT))

# ==============================================================================
# 8. Figure Si — CD8+ T genes whose expression changes along tumor proximity,
#    grouped by function
# ==============================================================================
# Functional category of each gene, in plotting order (top to bottom). Edit by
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
FSI_WIDTH     <- 4.2                 # in
FSI_ROW_PT    <- 6                   # pt per gene row
FSI_STRIP_CH  <- 18                  # category label line length (characters)
FSI_Z_LIMITS  <- c(-2, 2)            # colour range of the z-score, as 15_04

TRAJ_DIR <- file.path(PROJECT_DIR, "output", "R", "15_tumor_trajectory_working")
si <- readRDS(file.path(TRAJ_DIR, FSI_CELLTYPE,
                        sprintf("trajectory_heatmap_data_%s.rds", FSI_MODEL)))
stopifnot(!anyDuplicated(unlist(FSI_CATEGORIES)))
si_genes <- rownames(si$z_wt)
si_missing <- setdiff(unlist(FSI_CATEGORIES), si_genes)
if (length(si_missing))
  message("Figure Si: listed genes not in the heatmap, skipped: ",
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
        axis.text.y = element_text(size = FIG_TEXT_PT - 1, face = "italic"),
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
save_pdf_png(p_si, file.path(FIG_DIR, "FigureSi_CD8T_tumor_proximity_trajectories"),
             width = FSI_WIDTH, height = FSI_HEIGHT)
cat(sprintf("Figure Si: %d genes in %d categories (%d in %s), %.1f x %.1f in\n",
            length(si_genes), length(si_levels), sum(si_cat == FSI_OTHER), FSI_OTHER,
            FSI_WIDTH, FSI_HEIGHT))

# Table Si: one row per gene in figure order, with its category and the 15_04
# condition tests (shape = trajectory shape, level = overall level, DKO vs WT)
si_sig <- si$sig[match(si_order, si$sig$gene), ]
t_si <- data.frame(functional_category = si_cat[si_order], gene = si_order,
                   significant_in = si_sig$category,
                   P_shape = si_sig$p_shape, P_adj_BH_shape = si_sig$fdr_shape,
                   P_level = si_sig$p_level, P_adj_BH_level = si_sig$fdr_level,
                   mean_log_fit_DKO_minus_WT = unname(rowMeans(si$fit_dko - si$fit_wt)[si_order]),
                   mean_z_DKO_minus_WT = unname(si_diff[si_order]))
write.csv(t_si, file.path(TAB_DIR, "TableSi_CD8T_tumor_proximity_trajectories.csv"),
          row.names = FALSE)

# ==============================================================================
# 9. Figure Sh — tumor proximity score across the tissue
# ==============================================================================
FSH_NCOL        <- 4       # panels per row (max samples per condition), as Figure 7a
FSH_MAPS_W      <- 3.6     # in, 2 x 4 grid of maps
FSH_LEGEND_W    <- 0.5     # in
FSH_PTSIZE      <- 1.6     # scattermore point size (pixels at FIG_DPI), as Figure 7a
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
sh <- sh[sample(nrow(sh)), ]   # shuffled draw order, as Figure 7a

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
save_pdf_png(p_sh, file.path(FIG_DIR, "FigureSh_tumor_proximity_score_maps"),
             width = FSH_MAPS_W + FSH_LEGEND_W, height = FSH_HEIGHT)
cat(sprintf("Figure Sh: %d cells, window +/- %.0f µm, %.1f x %.2f in\n", nrow(sh), sh_half,
            FSH_MAPS_W + FSH_LEGEND_W, FSH_HEIGHT))

# Table Sh: one row per cell, coordinates as plotted (µm, centred per tissue)
t_sh <- data.frame(cell_id = sh$cell_id, sample = sh$sample,
                   condition = ifelse(sh$sample %in% WT_SAMPLES, REFERENCE_CONDITION, TEST_CONDITION),
                   x_um = round(sh$x, 2), y_um = round(sh$y, 2), tumor_proximity_score = sh$tumor_score)
t_sh <- t_sh[order(match(t_sh$sample, names(SAMPLE_COLORS)), t_sh$cell_id), ]
data.table::fwrite(t_sh, file.path(TAB_DIR, "TableSh_tumor_proximity_score_cells.csv"))

# ==============================================================================
# 10. Compiled supplementary figure — the panels above drawn on one page
# ==============================================================================
# Rows (top to bottom): a (empty, added by hand) | b | c, equal boxes; d = Sd1-Sd4
# side by side; e (Se, shorter than its own file); f, g and h (Sh maps) stacked in
# the left column with i (Si) on the right, f + g + h as tall as i. Se2 is not
# included. Each plot
# object is redrawn into its box (vector), so panels take the box sizes, not
# their stand-alone file sizes.
FS_MARGIN <- 0.1                      # in, page margin
FS_GAP    <- 0.08                     # in, between rows and boxes
FS_ROW1_H <- 2.1                      # in, a | b | c
FS_ROW2_H <- FSD_HEIGHT               # d
FS_ROW3_H <- 2.3                      # e (Se's own file is 3.2 in)
FS_F_H    <- 1.8                      # in, f; g fills h's height left over by f and i
FS_G_BOX_W <- 1.25                    # in, g's common-genes column (wider than FSG_BOX_W: g is shorter here)
FS_LEFT_W <- 3.2                      # in, left column of the last row (f, g, i); h gets the rest

# b in a third of the page: cell counts above the bars turned vertical, smaller legend
p_fs_b <- p_sb
p_fs_b$layers[[2]] <- geom_text(data = sb_n, aes(sample, 100, label = sprintf("%.1fk", n / 1000)),
                                inherit.aes = FALSE, angle = 90, hjust = -0.15, vjust = 0.5,
                                size = (FIG_TEXT_PT - 1) / .pt, family = FIG_FONT)
p_fs_b <- suppressMessages(
  p_fs_b + scale_y_continuous(expand = expansion(mult = c(0, 0.16)), breaks = seq(0, 100, 25)) +
    theme(legend.text = element_text(size = FIG_TEXT_PT - 1), legend.key.size = unit(5, "pt")))

# g shorter than its own file: wider common-genes boxes so their gene lists fit
p_fs_g <- p_sg + plot_layout(widths = c(FSG_BAR_W, FS_G_BOX_W))

# d: the four colocalization panels in one row, y-axis title on the first only
p_fs_d <- wrap_plots(lapply(seq_len(nrow(FSD_PANELS)), function(i) {
  p <- fsd_panel(FSD_PANELS$panel[i])
  if (i > 1) p <- p + theme(axis.title.y = element_blank())
  p
}), nrow = 1)

fs_w  <- PAGE_WIDTH
fs_w3 <- (fs_w - 2 * FS_GAP) / 3
fs_right_w <- fs_w - FS_GAP - FS_LEFT_W
fs_row4_h  <- FSI_HEIGHT
# h (Sh maps) under f and g: two rows of square maps across the column, legend at right
fs_h_h <- 2 * ((FS_LEFT_W - FSH_LEGEND_W) / FSH_NCOL + 0.13)
fs_g_h <- fs_row4_h - FS_F_H - fs_h_h - 2 * FS_GAP
fs_row4_y <- FS_ROW1_H + FS_ROW2_H + FS_ROW3_H + 3 * FS_GAP
fs_boxes <- list(   # letter, plot (NULL = empty), x, y (top-left, from page top), w, h
  list("a", NULL,      0,                    0, fs_w3, FS_ROW1_H),
  list("b", p_fs_b,    fs_w3 + FS_GAP,       0, fs_w3, FS_ROW1_H),
  list("c", p_sc,      2 * (fs_w3 + FS_GAP), 0, fs_w3, FS_ROW1_H),
  list("d", p_fs_d,    0, FS_ROW1_H + FS_GAP, fs_w, FS_ROW2_H),
  list("e", se_heatmap(se_df), 0, FS_ROW1_H + FS_ROW2_H + 2 * FS_GAP, fs_w, FS_ROW3_H),
  list("f", p_sf, 0, fs_row4_y, FS_LEFT_W, FS_F_H),
  list("g", p_fs_g, 0, fs_row4_y + FS_F_H + FS_GAP, FS_LEFT_W, fs_g_h),
  list("h", p_sh, 0, fs_row4_y + FS_F_H + fs_g_h + 2 * FS_GAP, FS_LEFT_W, fs_h_h),
  list("i", p_si, FS_LEFT_W + FS_GAP, fs_row4_y, fs_right_w, fs_row4_h))
fs_page_w <- fs_w + 2 * FS_MARGIN
fs_page_h <- FS_ROW1_H + FS_ROW2_H + FS_ROW3_H + fs_row4_h + 3 * FS_GAP + 2 * FS_MARGIN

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
                    gp = grid::gpar(fontfamily = FIG_FONT, fontface = "bold", fontsize = 8))
  }
}
cairo_pdf(file.path(FIG_DIR, "FigureS_compiled.pdf"), width = fs_page_w, height = fs_page_h)
fs_draw(); invisible(dev.off())
png(file.path(FIG_DIR, "FigureS_compiled.png"), width = fs_page_w, height = fs_page_h,
    units = "in", res = 300, type = "cairo")
fs_draw(); invisible(dev.off())
cat(sprintf("Compiled supplementary figure: %.2f x %.2f in\n", fs_page_w, fs_page_h))

writeLines(capture.output(sessionInfo()), file.path(FIG_DIR, "sessionInfo_part2_sup.txt"))
