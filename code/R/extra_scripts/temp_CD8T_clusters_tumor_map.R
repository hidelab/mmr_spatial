# temp_CD8T_clusters_tumor_map.R
# Temporary figure (Figure 7i style): CD8+ T clusters C0-C3, tumor and the merge
# of all five in every sample, 6 x 7 grid on black, with each cluster's
# colocalization score relative to tumor cells.
#
# Score (per sample, per cluster): log2(observed / expected fraction of the
# cluster's graph links that reach tumor cells), expected from random non-tumor
# cells of the same section (2,000 draws) - the 20_01 "vs random" statistic, on
# the same graph (k = 30 nearest neighbours within 50 um, undirected links).
# Computed here for all four clusters, so C1 / C2 can differ from 20_01's
# outputs by Monte Carlo noise in the expected fraction.
# Significance:
#   per sample   two-sided permutation P vs random cells, BH across the samples
#                of each cluster; filled point = FDR < 0.05, open = n.s.
#   DKO vs sgNT  sample-level binomial GLMM (per-sample link counts, offset
#                logit(expected), random intercept per sample, LRT for
#                condition), BH across the four clusters.
#
# Input:  output/R/DKO_banksy_merged.rds, output/R/03_t_cell_clusters/tcell_cluster_assignments.csv
# Output: output/figures/temp_CD8T_clusters_tumor_map.{pdf,png}
#         output/tables/temp_CD8T_clusters_tumor_colocalization.csv

library(Seurat)
library(Matrix)
library(FNN)
library(ggplot2)
library(patchwork)
library(scattermore)
library(lme4)

source("./code/R/00_parameters.R")
source(file.path(PROJECT_DIR, "code", "R", "00_color_palette.R"))
source(file.path(PROJECT_DIR, "code", "R", "00_utils.R"))

FIG_DIR <- file.path(PROJECT_DIR, "output", "figures")
TAB_DIR <- file.path(PROJECT_DIR, "output", "tables")

SEED   <- 42
K_NN   <- 30
RADIUS <- 50       # um
N_PERM <- 2000
SIG_ALPHA <- 0.05

FIG_FONT <- "Arial"; FIG_TEXT_PT <- 6; FIG_TITLE_PT <- 7
DISPLAY_REFERENCE <- "sgNT"
disp <- function(x) sub(paste0("^", REFERENCE_CONDITION), DISPLAY_REFERENCE, x)

POP_COLORS <- c(Tumor = "#1565C0", C0 = "#F4E04D", C1 = "#F46D43", C2 = "#A32638", C3 = "#542788")
CLUSTERS   <- c("C0", "C1", "C2", "C3")
POP_PTSIZE <- c(Tumor = 1.0, C0 = 2.6, C1 = 2.6, C2 = 2.6, C3 = 2.6)   # scattermore pixels
DRAW_ORDER <- c("Tumor", "C0", "C3", "C1", "C2")                     # later = on top

# --- Data -----------------------------------------------------------------------
seu <- readRDS(file.path(PROJECT_DIR, "output", "R", "DKO_banksy_merged.rds"))
xy <- Embeddings(seu, "spatial")
cells <- data.frame(sample = as.character(seu$sample), condition = as.character(seu$condition),
                    celltype = as.character(seu$Tier1_celltype), x = xy[, 1], y = xy[, 2],
                    row.names = colnames(seu))
rm(seu); invisible(gc())
tc <- read.csv(file.path(PROJECT_DIR, "output", "R", "03_t_cell_clusters",
                         "tcell_cluster_assignments.csv"), check.names = FALSE)
cells$pop <- ifelse(cells$celltype == "Tumor", "Tumor", NA)
cells[tc$cell, "pop"] <- paste0("C", tc[["tcell_clust_res.0.5"]])
stopifnot(all(CLUSTERS %in% cells$pop))

samples_ord <- c(intersect(c("WT1", "WT3", "WT2"), cells$sample),          # as Figure 7a
                 intersect(c("DKO2", "DKO4", "DKO3", "DKO1"), cells$sample))
stopifnot(setequal(samples_ord, unique(cells$sample)))

# --- Colocalization with tumor, per sample and cluster ----------------------------
build_graph <- function(coords) {   # as 20_01
  n <- nrow(coords)
  nn <- get.knn(coords, k = K_NN)
  i <- rep(seq_len(n), K_NN); j <- as.vector(nn$nn.index); d <- as.vector(nn$nn.dist)
  keep <- d <= RADIUS
  a <- pmin(i[keep], j[keep]); b <- pmax(i[keep], j[keep])
  u <- !duplicated(a * (n + 1) + b)
  sparseMatrix(i = c(a[u], b[u]), j = c(b[u], a[u]), x = 1, dims = c(n, n))
}
p_two <- function(obs, null) {
  min(1, 2 * min((1 + sum(null >= obs)) / (1 + length(null)), (1 + sum(null <= obs)) / (1 + length(null))))
}

res <- list()
for (si in seq_along(samples_ord)) {
  s <- samples_ord[si]
  set.seed(SEED + si)
  m <- cells[cells$sample == s, ]
  A <- build_graph(as.matrix(m[, c("x", "y")]))
  deg <- rowSums(A)
  is_t <- m$pop %in% "Tumor"
  nT <- as.vector(A %*% as.numeric(is_t))
  pool <- which(!is_t)
  for (cl in CLUSTERS) {
    foc <- which(m$pop %in% cl)
    if (length(foc) < MIN_CELLS_PER_SAMPLE) next
    fT <- sum(nT[foc]); fTot <- sum(deg[foc])
    frac_null <- vapply(seq_len(N_PERM), function(b) {
      sel <- pool[sample.int(length(pool), length(foc))]
      sum(nT[sel]) / max(sum(deg[sel]), 1)
    }, numeric(1))
    res[[paste(s, cl)]] <- data.frame(
      sample = s, condition = m$condition[1], cluster = cl, n_cells = length(foc),
      links_tumor = fT, links_total = fTot, frac_links_tumor = fT / fTot,
      expected_frac = mean(frac_null), score = log2((fT / fTot) / mean(frac_null)),
      P_vs_random = p_two(fT / fTot, frac_null))
  }
  cat(sprintf("%s done (%d cells)\n", s, nrow(m)))
}
coloc <- do.call(rbind, res)
coloc$P_vs_random_adj_BH <- ave(coloc$P_vs_random, coloc$cluster, FUN = function(p) p.adjust(p, "BH"))

# DKO vs sgNT per cluster: sample-level binomial GLMM, BH across clusters
ctrl <- glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5))
glmm <- do.call(rbind, lapply(CLUSTERS, function(cl) {
  d <- coloc[coloc$cluster == cl, ]
  d$condition <- factor(d$condition, levels = c(REFERENCE_CONDITION, TEST_CONDITION))
  d$off <- qlogis(d$expected_frac) - mean(qlogis(d$expected_frac))   # centred offset (PIRLS start)
  f1 <- cbind(links_tumor, links_total - links_tumor) ~ condition + offset(off) + (1 | sample)
  f0 <- cbind(links_tumor, links_total - links_tumor) ~ 1 + offset(off) + (1 | sample)
  m1 <- glmer(f1, data = d, family = binomial, control = ctrl)
  m0 <- glmer(f0, data = d, family = binomial, control = ctrl)
  data.frame(cluster = cl, log_odds_DKO_vs_WT = unname(fixef(m1)[2]),
             se = sqrt(vcov(m1)[2, 2]), singular = isSingular(m1),
             P_GLMM = anova(m0, m1)$`Pr(>Chisq)`[2])
}))
glmm$P_GLMM_adj_BH <- p.adjust(glmm$P_GLMM, "BH")
print(glmm, digits = 3)

out <- merge(coloc, glmm, by = "cluster")
out <- out[order(out$cluster, match(out$sample, samples_ord)), ]
write.csv(out, file.path(TAB_DIR, "temp_CD8T_clusters_tumor_colocalization.csv"), row.names = FALSE)

# --- Figure: Figure 7i style, 6 rows (C0-C3, tumor, merged) x 7 samples ----------
# Black background; every map uses one common window (cells centred on each
# tissue's bounding box, as 7a / 7i), so one scale bar applies to all panels.
# Cluster panels: score in the corner (stars = per-sample FDR vs random cells);
# row labels: DKO vs sgNT P_adj of the cluster.
for (s in unique(cells$sample)) {
  i <- cells$sample == s
  cells$x[i] <- cells$x[i] - mean(range(cells$x[i]))
  cells$y[i] <- cells$y[i] - mean(range(cells$y[i]))
}
lims <- c(-1, 1) * 1.03 * max(abs(c(cells$x, cells$y)))

ROWS <- c(CLUSTERS, "Tumor", "Merged")
ROW_LABELS <- c(setNames(paste("CD8+ T", CLUSTERS), CLUSTERS), Tumor = "Tumor", Merged = "Merged")
ROW_COLORS <- c(POP_COLORS, Merged = "white")
FIG_W    <- 7.2
LABEL_W  <- 0.32   # in, row labels (two lines)
TITLE_H  <- 0.14
SCALE_H  <- 0.14
NOTE_H   <- 0.16
PANEL_IN <- (FIG_W - LABEL_W) / length(samples_ord)
PX       <- round(PANEL_IN * 300)
FIG_H    <- TITLE_H + length(ROWS) * PANEL_IN + SCALE_H + NOTE_H

stars <- function(p) ifelse(p < 0.001, "***", ifelse(p < 0.01, "**", ifelse(p < SIG_ALPHA, "*", "")))
coloc$label <- sprintf("%s%s", formatC(ifelse(abs(coloc$score) < 0.005, 0, coloc$score),
                                         format = "f", digits = 2, flag = "+"),
                       stars(coloc$P_vs_random_adj_BH))
coloc$label <- sub("^\\+0\\.00", "0.00", sub("^-", "−", coloc$label))

bg <- theme(plot.background = element_rect(fill = "black", colour = NA),
            panel.background = element_rect(fill = "black", colour = NA),
            plot.margin = margin(0.5, 0.5, 0.5, 0.5))

map_panel <- function(s, row) {
  d <- cells[cells$sample == s, ]
  pops <- if (row == "Merged") DRAW_ORDER else row
  p <- ggplot(d, aes(x, y)) +
    geom_scattermore(colour = "grey30", pointsize = 0.8, pixels = c(PX, PX))
  for (pp in DRAW_ORDER) {
    if (!pp %in% pops) next
    p <- p + geom_scattermore(data = d[d$pop %in% pp, ], colour = POP_COLORS[[pp]],
                              pointsize = POP_PTSIZE[[pp]], pixels = c(PX, PX))
  }
  if (row %in% CLUSTERS) {
    lab <- coloc$label[coloc$sample == s & coloc$cluster == row]
    if (length(lab) == 1) p <- p +
      annotate("text", x = lims[1] + 0.04 * diff(lims), y = lims[2] - 0.04 * diff(lims),
               label = lab, hjust = 0, vjust = 1, colour = "white",
               size = (FIG_TEXT_PT - 0.5) / .pt, family = FIG_FONT)
  }
  p + coord_fixed(xlim = lims, ylim = lims, expand = FALSE) + theme_void() + bg
}
text_panel <- function(label, colour = "white", angle = 0, size = FIG_TEXT_PT, parse = FALSE) {
  ggplot() +
    annotate("text", x = 0.5, y = 0.5, label = label, colour = colour, angle = angle,
             size = size / .pt, family = FIG_FONT, parse = parse, lineheight = 0.9) +
    coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE, clip = "off") + theme_void() + bg
}
p_lab <- function(p) {
  if (p < 0.001) sprintf("italic(P)[adj]~'='~%.1f%%*%%10^%d", p / 10^floor(log10(p)), floor(log10(p)))
  else sprintf("italic(P)[adj]~'='~'%s'", formatC(p, digits = 2, format = "fg"))
}
row_label <- function(r) {
  if (!r %in% CLUSTERS) return(text_panel(ROW_LABELS[[r]], ROW_COLORS[[r]], angle = 90))
  pa <- glmm$P_GLMM_adj_BH[glmm$cluster == r]
  ggplot() +
    annotate("text", x = 0.32, y = 0.5, label = ROW_LABELS[[r]], colour = ROW_COLORS[[r]],
             angle = 90, size = FIG_TEXT_PT / .pt, family = FIG_FONT) +
    annotate("text", x = 0.75, y = 0.5, label = p_lab(pa), colour = "white", angle = 90,
             size = (FIG_TEXT_PT - 1) / .pt, family = FIG_FONT, parse = TRUE) +
    coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE) + theme_void() + bg
}
blank <- ggplot() + theme_void() + bg
scalebar <- ggplot() +
  annotate("segment", x = lims[1] + 0.06 * diff(lims), xend = lims[1] + 0.06 * diff(lims) + 500,
           y = 0.6, yend = 0.6, colour = "white", linewidth = 0.4, lineend = "butt") +
  annotate("text", x = lims[1] + 0.06 * diff(lims) + 500 + 0.04 * diff(lims), y = 0.6,
           label = "500 µm", colour = "white", hjust = 0, size = (FIG_TEXT_PT - 1) / .pt,
           family = FIG_FONT) +
  coord_cartesian(xlim = lims, ylim = c(0, 1), expand = FALSE, clip = "off") + theme_void() + bg
note <- text_panel(paste0("Number = colocalization score with tumor (log2 obs/exp vs random cells); ",
                          "* / ** / *** = per-sample FDR < 0.05 / 0.01 / 0.001 vs random cells; ",
                          "P_adj = DKO vs sgNT, sample-level GLMM, BH across clusters"),
                   colour = "grey80", size = FIG_TEXT_PT - 1)

n <- length(samples_ord)
grid_cells <- c(
  list(blank), lapply(samples_ord, function(s) text_panel(disp(s))),
  unlist(lapply(ROWS, function(r) c(list(row_label(r)), lapply(samples_ord, map_panel, row = r))),
         recursive = FALSE),
  list(blank, scalebar), rep(list(blank), n - 1))
grid_fig <- wrap_plots(grid_cells, ncol = n + 1, widths = c(LABEL_W, rep(PANEL_IN, n)),
                       heights = c(TITLE_H, rep(PANEL_IN, length(ROWS)), SCALE_H))
fig <- (grid_fig / note) + plot_layout(heights = c(FIG_H - NOTE_H, NOTE_H)) &
  theme(plot.background = element_rect(fill = "black", colour = NA))
save_pdf_png(fig, file.path(FIG_DIR, "temp_CD8T_clusters_tumor_map"), width = FIG_W, height = FIG_H)
cat(sprintf("Saved %s (%.2f x %.2f in)\n", file.path(FIG_DIR, "temp_CD8T_clusters_tumor_map.{pdf,png}"),
            FIG_W, FIG_H))
