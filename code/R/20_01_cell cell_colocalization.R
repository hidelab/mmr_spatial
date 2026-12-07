# 20_01_cell cell_colocalization.R
# Spatial colocalization between pre-specified cell groups on a per-sample
# spatial neighbor graph. The cell groups (GROUPS) and the focal -> target pairs
# (PAIRS) are declared in the parameter section; everything below is driven by
# them. The ligand-receptor analysis on the same graph is in 20_03.
#
# Neighbor graph (per sample, all cells), GRAPH_METHOD:
#   "knn"       each cell is linked to its K_NN = 30 nearest neighbors that lie
#               within RADIUS = 100 um; links are undirected (a link exists if
#               either cell is among the other's neighbors).
#   "delaunay"  the edges of the Delaunay triangulation of the cell centroids
#               that are no longer than RADIUS (drops the long edges across
#               empty tissue and along the hull). With DELAUNAY_HOPS = h > 1 a
#               cell is linked to every cell reachable in <= h such edges (the
#               cutoff applies per edge, so paths do not cross empty tissue).
# Primary analysis: Delaunay, 2 hops (outputs in OUTPUT_BASE, read by the
# figure scripts). Other settings are sensitivity analyses, written to
# OUTPUT_BASE/knn or OUTPUT_BASE/delaunay_<h>hop.
#
# Cell labels: Tier1 cell types, with QC-pass CD8+ T cells split into the 03_01
# subtypes (CD8T_C<k>) and the rest labelled CD8T_lowQC. A group is a set of
# labels, optionally restricted to cells with >= min_counts raw counts of a
# marker gene (e.g. Il15+ DC); groups may overlap.
#
# Colocalization of a focal group F with a target group T is measured on the
# graph links of the focal cells: the fraction of focal links that reach T.
#   Primary (every pair): F vs random cells. Statistic: log2(observed / expected
#     fraction), expected = mean over N_PERM draws of the same number of cells
#     taken at random from the non-target cells of the sample (95% null range,
#     two-sided empirical P, FDR across samples).
#   Secondary (focal groups with a same_kind pool of peers: CD8+ T subtype vs
#     other QC-pass CD8+ T, Cxcl16+ macrophages vs other macrophages, a DC type
#     vs the other DC types): log odds ratio
#     log[(L(F,T)+.5)/(L(F,notT)+.5)] - log[(L(O,T)+.5)/(L(O,notT)+.5)],
#     L = links, O = the other cells of the pool. Null: the focal label permuted
#     among the pool, which controls for where cells of that kind sit (e.g. a
#     tissue architecture that moves all immune cells toward or away from tumor).
# DKO vs WT (the 7 samples are the replicates; likelihood-ratio tests, BH within
# each PAIRS family, plus Storey q-values over the same family, pi0 from the single-lambda
# estimator at lambda = 0.5 (pi0 = 1, i.e. the BH value, if that fails):
#   Primary    sample-level binomial GLMM, one row per sample: focal links to T
#              out of all focal links ~ condition + offset(logit expected) +
#              (1 | sample). The P reported in the paper (Figures 7g/7h).
#   Secondary  sample-level binomial GLMM, two rows per sample (focal cells,
#              other pool cells): links to T ~ group * condition + (1 | sample)
#              + (1 | sample:group); the interaction tests whether the focal
#              group's preference over the rest of its kind changes.
# Link density (columns linkDensity_*, tables only): focal-target links per 1,000
#   links of the whole section. Unlike the scores above it keeps cell abundance
#   (~ 2 p_F p_T under random mixing, p = share of cells), so it measures how much
#   focal-target proximity a tissue has, not how the cells are arranged. DKO vs WT:
#   binomial GLMM, focal-target links out of all section links ~ condition +
#   (1 | sample), LRT, BH within each PAIRS family.
# Neighborhood profile (RUN_NEIGHBORHOOD_PROFILE): both comparisons for every
# cell label as partner (random cells drawn from all cells of the sample),
# z-scored per sample (FDR across partners), and DKO vs WT per partner with the
# two GLMMs (BH and Storey q across partners).
# Section 6: spatial maps of FOCUS_SAMPLE.
#
# Read-only on existing RDS files.
# Outputs -> output/R/20_cell_cell_colocalization/<focal group>/ (per-sample tests
#            and plots), .../pairwise_colocalization_* (DKO vs WT table)

library(Seurat)
library(Matrix)
library(FNN)
library(ggplot2)
library(patchwork)
library(dplyr)
library(tidyr)
library(lme4)

# Source centralized parameters (defines PROJECT_DIR and all shared constants)
source("./code/R/00_parameters.R")

OUTPUT_BASE <- file.path(PROJECT_DIR, "output", "R", "20_cell_cell_colocalization")
dir.create(OUTPUT_BASE, recursive = TRUE, showWarnings = FALSE)

# Source shared color palette and helpers
source(file.path(PROJECT_DIR, "code", "R", "00_color_palette.R"))
source(file.path(PROJECT_DIR, "code", "R", "00_utils.R"))

# =============================================================================
# Parameters
# =============================================================================
SEED              <- 42
GRAPH_METHOD      <- "knn"   # "knn" or "delaunay" (see header)
DELAUNAY_HOPS     <- 2            # graph distance of a Delaunay link (delaunay only)
K_NN              <- 30           # neighbors per cell (knn only)
RADIUS            <- 30          # max link length, both methods (microns)
N_PERM            <- 2000        # permutations per sample and comparison
TCELL_ASSIGN_CSV  <- file.path(PROJECT_DIR, "output", "R", "03_t_cell_clusters",
                               "tcell_cluster_assignments.csv")   # from 03_01
TCELL_CLUSTER_COL <- "tcell_clust_res.0.5"
FOCUS_SAMPLE      <- "DKO2"
TCELL_TYPE        <- "CD8+ T"
TUMOR_TYPE        <- "Tumor"
RUN_NEIGHBORHOOD_PROFILE <- TRUE   # neighbor-type profile of every focal group
# Dendritic cells as three groups (Ccr7+ DC, pDC, cDC1; "separate") or one
# group of all DC_TYPES ("combined", outputs in OUTPUT_BASE/DC_combined).
# Command-line overrides (any order) for DC_GROUPING, GRAPH_METHOD and
# DELAUNAY_HOPS, e.g.
#   Rscript "20_01_cell cell_colocalization.R" knn
#   Rscript "20_01_cell cell_colocalization.R" hops=1
cl_args <- commandArgs(trailingOnly = TRUE)
hop_arg <- grepl("^hops=[1-9][0-9]*$", cl_args)
stopifnot(all(cl_args[!hop_arg] %in% c("separate", "combined", "knn", "delaunay")))
DC_GROUPING <- c(intersect(cl_args, c("separate", "combined")), "separate")[1]
GRAPH_METHOD <- c(intersect(cl_args, c("knn", "delaunay")), GRAPH_METHOD)[1]
if (any(hop_arg)) DELAUNAY_HOPS <- as.integer(sub("^hops=", "", tail(cl_args[hop_arg], 1)))
if (GRAPH_METHOD == "knn") {
  OUTPUT_BASE <- file.path(OUTPUT_BASE, "")
  dir.create(OUTPUT_BASE, recursive = TRUE, showWarnings = FALSE)
} else if (DELAUNAY_HOPS != 2) {   # 2 hops = primary, stays in OUTPUT_BASE
  OUTPUT_BASE <- file.path(OUTPUT_BASE, sprintf("delaunay_%dhop", DELAUNAY_HOPS))
  dir.create(OUTPUT_BASE, recursive = TRUE, showWarnings = FALSE)
}
if (DC_GROUPING == "combined") {
  OUTPUT_BASE <- file.path(OUTPUT_BASE, "DC_combined")
  dir.create(OUTPUT_BASE, recursive = TRUE, showWarnings = FALSE)
}

# Cell groups.
#   labels      cell labels (Tier1 types or CD8T_C<k> subtypes); or
#   pattern     a regular expression on the label instead of labels
#   gene        optional marker gene: keep only cells with >= min_counts raw
#               counts (default 1, i.e. any read)
#   same_kind   group used as the pool for the secondary comparison (focal vs
#               the other cells of its kind, its peers): CD8+ T subtypes vs
#               other QC-pass CD8+ T, Cxcl16+ macrophages vs other macrophages,
#               each DC type vs the other DC types
#   display     name in plots and tables
# CD8+ T subtype groups: every 03_01 cluster at TCELL_CLUSTER_COL except
# EXCLUDE_SUBTYPES (excluded subtypes stay in the CD8T_QC same_kind pool)
EXCLUDE_SUBTYPES <- character(0)   # e.g. "CD8T_C4"
CD8T_SUBTYPES <- setdiff(paste0("CD8T_C", sort(unique(read.csv(TCELL_ASSIGN_CSV)[[TCELL_CLUSTER_COL]]))),
                         EXCLUDE_SUBTYPES)
GROUPS <- c(
  setNames(lapply(CD8T_SUBTYPES, function(s)
    list(labels = s, same_kind = "CD8T_QC", display = sub("^CD8T_", "CD8+ T ", s))), CD8T_SUBTYPES),
  list(
    CD8T_QC           = list(pattern = "^CD8T_C[0-9]+$", display = "CD8+ T"),
    Tumor             = list(labels = TUMOR_TYPE, display = "Tumor"),
    Macrophage        = list(labels = grep("^Macrophage", TIER1_ORDER, value = TRUE),
                             display = "macrophages"),
    Cxcl16_macrophage = list(labels = "Macrophage (Cxcl16+)", same_kind = "Macrophage",
                             display = "Cxcl16+ macrophage"),
    Arg1_macrophage   = list(labels = "Macrophage (Arg1+)", same_kind = "Macrophage",
                             display = "Arg1+ macrophage"),
    Mrc1_macrophage   = list(labels = "Macrophage (Mrc1+)", same_kind = "Macrophage",
                             display = "Mrc1+ macrophage")
  ),
  if (DC_GROUPING == "separate") list(
    DC_all            = list(labels = DC_TYPES, display = "DCs"),
    Ccr7_DC           = list(labels = "DC (Ccr7+)", same_kind = "DC_all", display = "Ccr7+ DC"),
    pDC               = list(labels = "pDC", same_kind = "DC_all", display = "pDC"),
    cDC1              = list(labels = "cDC1", same_kind = "DC_all", display = "cDC1")
  ) else list(
    DC                = list(labels = DC_TYPES, display = "DC (all)")   # no peer pool
  )
)

# Focal -> target pairs, one per line (names from GROUPS). Each pair gets the
# primary test vs random cells and, if the focal group has a same_kind pool, the
# secondary test vs its peers. DKO vs WT P values are BH-adjusted within each
# family, so adding pairs to one family leaves the others unchanged.
PAIRS <- tibble::tribble(
  ~focal,              ~target,             ~family,
  # CD8+ T subtypes C4..C1 in this order: random draws are taken per focal group
  # in PAIRS order, and this is the order of the runs before 03_01 renumbered
  # its clusters (old 0..3 = new 4..1), so the results are unchanged
  "CD8T_C4",           "Tumor",             "CD8T_subtypes",
  "CD8T_C3",           "Tumor",             "CD8T_subtypes",
  "CD8T_C2",           "Tumor",             "CD8T_subtypes",
  "CD8T_C1",           "Tumor",             "CD8T_subtypes",
  "Cxcl16_macrophage", "Tumor",             "myeloid",
  "Arg1_macrophage",   "Tumor",             "myeloid",
  "Mrc1_macrophage",   "Tumor",             "myeloid",
  "Ccr7_DC",           "Tumor",             "myeloid",
  "pDC",               "Tumor",             "myeloid",
  "cDC1",              "Tumor",             "myeloid" ,
  "CD8T_C2",           "Cxcl16_macrophage", "CD8T_C2_partners",
  "CD8T_C2",           "Ccr7_DC",           "CD8T_C2_partners"
)
if (DC_GROUPING == "combined")   # the three DC groups become one "DC" group
  PAIRS <- distinct(mutate(PAIRS, focal = ifelse(focal %in% c("Ccr7_DC", "pDC", "cDC1"), "DC", focal)))

stopifnot(all(c(PAIRS$focal, PAIRS$target) %in% names(GROUPS)),
          !anyDuplicated(paste(PAIRS$focal, PAIRS$target)),
          all(unlist(lapply(GROUPS, `[[`, "same_kind")) %in% names(GROUPS)))
FOCAL_GROUPS <- unique(PAIRS$focal)
disp <- function(g) unname(vapply(g, function(x) GROUPS[[x]]$display, ""))
same_kind_of <- function(g) GROUPS[[g]]$same_kind          # NULL if none

spec_txt <- function(g) paste(names(GROUPS[[g]]), sapply(GROUPS[[g]], paste, collapse = "|"),
                              sep = "=", collapse = "; ")
writeLines(c(sprintf("20_01 cell-cell colocalization, run %s", format(Sys.time())),
             sprintf("%-24s = %s", c("SEED", "GRAPH_METHOD", "DELAUNAY_HOPS", "K_NN", "RADIUS", "N_PERM", "TCELL_CLUSTER_COL",
                                    "FOCUS_SAMPLE", "RUN_NEIGHBORHOOD_PROFILE", "EXCLUDE_SUBTYPES",
                                    "DC_GROUPING"),
                     c(SEED, GRAPH_METHOD, DELAUNAY_HOPS, K_NN, RADIUS, N_PERM, TCELL_CLUSTER_COL, FOCUS_SAMPLE,
                       RUN_NEIGHBORHOOD_PROFILE, paste(EXCLUDE_SUBTYPES, collapse = ", "), DC_GROUPING)),
             "", "GROUPS:", sprintf("  %-18s %s", names(GROUPS), sapply(names(GROUPS), spec_txt)),
             "", "PAIRS (focal -> target [BH family]):",
             sprintf("  %s -> %s [%s]", PAIRS$focal, PAIRS$target, PAIRS$family)),
           file.path(OUTPUT_BASE, "run_parameters.txt"))

# =============================================================================
# 1. Load data (read-only) and define the cell groups
# =============================================================================
seu <- readRDS(file.path(PROJECT_DIR, "output", "R", "DKO_banksy_merged.rds"))
meta <- seu@meta.data
meta$condition <- gsub("^KO$", TEST_CONDITION, meta$condition)
meta$condition <- factor(meta$condition, levels = c(REFERENCE_CONDITION, TEST_CONDITION))
meta$sample <- factor(meta$sample, levels = intersect(names(SAMPLE_COLORS), unique(meta$sample)))
xy <- Embeddings(seu, "spatial")

# Raw counts of the marker genes that define groups (e.g. Il15+ DC)
marker_genes <- unique(unlist(lapply(GROUPS, `[[`, "gene")))
stopifnot(all(marker_genes %in% rownames(seu[["RNA"]])))
marker_counts <- if (length(marker_genes) > 0) {
  as.matrix(GetAssayData(seu, assay = "RNA", layer = "counts")[marker_genes, rownames(meta), drop = FALSE])
}

rm(seu); invisible(gc())

# Cell labels: Tier1, with QC-pass CD8+ T split into 03_01 subtypes
tc <- read.csv(TCELL_ASSIGN_CSV, stringsAsFactors = FALSE, check.names = FALSE)
meta$label <- as.character(meta$Tier1_celltype)
meta$label[meta$label == TCELL_TYPE] <- "CD8T_lowQC"
meta[tc$cell, "label"] <- paste0("CD8T_C", tc[[TCELL_CLUSTER_COL]])
subtype_levels <- paste0("CD8T_C", sort(unique(tc[[TCELL_CLUSTER_COL]])))
label_levels <- c(setdiff(TIER1_ORDER, TCELL_TYPE), subtype_levels, "CD8T_lowQC")
meta$label <- factor(meta$label, levels = intersect(label_levels, unique(meta$label)))
stopifnot(!anyNA(meta$label))

# Group membership: cells x groups (logical)
group_members <- function(spec) {
  lab <- as.character(meta$label)
  x <- if (!is.null(spec$pattern)) grepl(spec$pattern, lab) else lab %in% spec$labels
  if (!is.null(spec$gene)) {
    min_counts <- if (is.null(spec$min_counts)) 1 else spec$min_counts
    x <- x & marker_counts[spec$gene, ] >= min_counts
  }
  x
}
member <- sapply(GROUPS, group_members)
stopifnot(all(colSums(member) > 0))
for (g in names(GROUPS)) {   # a focal group must lie inside its same_kind pool
  if (!is.null(same_kind_of(g))) stopifnot(all(member[member[, g], same_kind_of(g)]))
}

cat("\nCells per sample and group:\n")
print(rowsum(member + 0, meta$sample))

# =============================================================================
# 2. Helpers
# =============================================================================
build_graph <- function(coords) {
  n <- nrow(coords)
  if (GRAPH_METHOD == "knn") {
    nn <- get.knn(coords, k = K_NN)
    i <- rep(seq_len(n), K_NN); j <- as.vector(nn$nn.index); d <- as.vector(nn$nn.dist)
  } else {
    # tri.mesh refuses coincident points; none in these data, but fail clearly
    if (anyDuplicated(coords)) stop("Delaunay graph: cells with identical coordinates")
    e <- interp::arcs(interp::tri.mesh(coords[, 1], coords[, 2]))
    i <- e[, 1]; j <- e[, 2]
    d <- sqrt(rowSums((coords[i, , drop = FALSE] - coords[j, , drop = FALSE])^2))
  }
  keep <- d <= RADIUS
  a <- pmin(i[keep], j[keep]); b <- pmax(i[keep], j[keep])
  u <- !duplicated(a * (n + 1) + b)
  a <- a[u]; b <- b[u]
  A <- sparseMatrix(i = c(a, b), j = c(b, a), x = 1, dims = c(n, n))
  if (GRAPH_METHOD == "delaunay" && DELAUNAY_HOPS > 1) {
    A1 <- A                     # expand one hop at a time, keep 0/1 links
    for (h in seq_len(DELAUNAY_HOPS - 1)) A <- drop0(((A + A %*% A1) > 0) * 1)
    diag(A) <- 0
    A <- drop0(A)
  }
  A
}

# N_PERM x ncol(X) matrix: column sums of X over `size` rows drawn at random
# (without replacement) from the rows listed in `pool`
draw_sums <- function(X, pool, size) {
  t(vapply(seq_len(N_PERM),
           function(b) colSums(X[pool[sample.int(length(pool), size)], , drop = FALSE]),
           numeric(ncol(X))))
}

log_or <- function(fT, fN, oT, oN) log((fT + 0.5) / (fN + 0.5)) - log((oT + 0.5) / (oN + 0.5))
p_greater <- function(obs, null) (1 + sum(null >= obs)) / (1 + length(null))
p_two     <- function(obs, null) min(1, 2 * min(p_greater(obs, null), (1 + sum(null <= obs)) / (1 + length(null))))

# Storey q-values (qvalue package) over a family of P values; NA kept. The
# default smoother and bootstrap pi0 estimators fail on families this small
# (~10 P values), so pi0 = #{P > 0.5} / (0.5 m) (Storey 2002, capped at 1); if
# that fails (pi0 = 0), pi0 = 1 (q = BH-adjusted P). Returns q with attribute pi0.
QVALUE_LAMBDA <- 0.5
storey_q <- function(p) {
  q <- rep(NA_real_, length(p)); ok <- !is.na(p)
  if (!any(ok)) return(structure(q, pi0 = NA_real_))
  fit <- tryCatch(qvalue::qvalue(p[ok], lambda = QVALUE_LAMBDA),
                  error = function(e) qvalue::qvalue(p[ok], pi0 = 1))
  q[ok] <- fit$qvalues
  structure(q, pi0 = fit$pi0)
}

# Binomial GLMM likelihood-ratio test of the condition term (f1 vs f0); for an
# interaction model the interaction coefficient is reported
fit_lrt <- function(f1, f0, data) {
  ctrl <- glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5))
  m1 <- tryCatch(glmer(f1, data = data, family = binomial, control = ctrl), error = function(e) NULL)
  m0 <- tryCatch(glmer(f0, data = data, family = binomial, control = ctrl), error = function(e) NULL)
  if (is.null(m1) || is.null(m0)) return(c(est = NA, se = NA, p_lrt = NA, singular = NA))
  term <- grep("condition", names(fixef(m1)), value = TRUE)
  term <- if (any(grepl(":", term))) grep(":", term, value = TRUE) else term
  c(est = unname(fixef(m1)[term]), se = unname(sqrt(diag(vcov(m1)))[match(term, names(fixef(m1)))]),
    p_lrt = anova(m0, m1)$`Pr(>Chisq)`[2],
    # singular = a between-sample variance estimated at 0; the P value is then
    # anti-conservative
    singular = as.numeric(isSingular(m1)))
}

# Primary DKO vs WT: k of n focal links reach the target in each sample,
# expected = fraction expected for random cells. The offset is centered (same
# model, the constant moves into the intercept) because lme4's PIRLS start
# fails on the raw offset for some pairs (e.g. CD8+ T -> Ccr7+ DC, 2026-11-25).
glmm_vs_random <- function(sample, condition, k, n, expected) {
  d <- data.frame(sample = sample, k = k, o = n - k, off = qlogis(expected),
                  condition = factor(condition, levels = c(REFERENCE_CONDITION, TEST_CONDITION)))
  d$off <- d$off - mean(d$off)
  fit_lrt(cbind(k, o) ~ condition + offset(off) + (1 | sample),
          cbind(k, o) ~ 1 + offset(off) + (1 | sample), d)
}

# Secondary DKO vs WT: focal (k_f of n_f links) vs the other cells of the pool
# (k_o of n_o) in each sample; (1 | sample:group) = per-row overdispersion
glmm_vs_same_kind <- function(sample, condition, k_f, n_f, k_o, n_o) {
  n_s <- length(sample)
  d <- data.frame(sample = rep(sample, 2),
                  condition = factor(rep(condition, 2), levels = c(REFERENCE_CONDITION, TEST_CONDITION)),
                  group = factor(rep(c("focal", "other"), each = n_s), levels = c("other", "focal")),
                  k = c(k_f, k_o), o = c(n_f - k_f, n_o - k_o))
  fit_lrt(cbind(k, o) ~ group * condition + (1 | sample) + (1 | sample:group),
          cbind(k, o) ~ group + condition + (1 | sample) + (1 | sample:group), d)
}

# Link density DKO vs WT: k focal-target links out of all L links of the section
glmm_link_density <- function(sample, condition, k, L) {
  d <- data.frame(sample = sample, k = k, o = L - k,
                  condition = factor(condition, levels = c(REFERENCE_CONDITION, TEST_CONDITION)))
  fit_lrt(cbind(k, o) ~ condition + (1 | sample), cbind(k, o) ~ 1 + (1 | sample), d)
}

sig_label <- function(p) case_when(is.na(p) ~ "", p < 0.001 ~ "***", p < 0.01 ~ "**",
                                   p < 0.05 ~ "*", p < FDR_THRESHOLD ~ "^", TRUE ~ "")

# Nature-style figure theme: Arial, 6-7 pt text, 0.25 pt axis lines, no grid or title box
theme_nature <- function(base_size = 7, base_family = "Arial") {
  theme_classic(base_size = base_size, base_family = base_family) %+replace%
    theme(axis.line = element_line(linewidth = 0.25, colour = "black"),
          axis.ticks = element_line(linewidth = 0.25, colour = "black"),
          axis.ticks.length = unit(1.5, "pt"),
          axis.text = element_text(size = base_size - 1, colour = "black"),
          axis.title = element_text(size = base_size, colour = "black"),
          plot.title = element_text(size = base_size, hjust = 0.5, margin = margin(b = 4)),
          plot.title.position = "plot",
          plot.margin = margin(4, 4, 4, 4))
}

# P value as a plotmath label: "P = 0.012" or "P = 8.1 x 10^-4"
format_p_math <- function(p, sym = "italic(P)") {   # sym e.g. "italic(P)[adj]"
  if (is.na(p)) return(paste0(sym, "~'not available'"))
  if (p < 2.2e-16) return(paste0(sym, "~'<'~2.2%*%10^-16"))
  if (p >= 0.001) return(sprintf("%s~'='~'%s'", sym, formatC(p, digits = 2, format = "fg")))
  e <- floor(log10(p)); m <- round(p / 10^e, 1)
  if (m >= 10) { m <- m / 10; e <- e + 1 }
  sprintf("%s~'='~%.1f%%*%%10^%d", sym, m, e)
}

# Per-sample plot. d: sample, condition, target_display, focal_display, y,
# lo / hi (95% null range), padj, pct_focal, pct_ref (bottom labels)
plot_per_sample <- function(d, title, subtitle, ylab) {
  ggplot(d, aes(x = sample, y = y)) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
    geom_errorbar(aes(ymin = lo, ymax = hi), color = "grey70", width = 0.3) +
    geom_point(aes(color = condition), size = 3.2) +
    geom_text(aes(label = sig_label(padj), vjust = ifelse(y > 0, -0.8, 1.8)), size = 4.5) +
    geom_text(aes(y = -Inf, label = sprintf("%.1f%%\nvs %.1f%%", pct_focal, pct_ref)),
              vjust = -0.2, size = 2.5, lineheight = 0.85, color = "grey30") +
    facet_grid(target_display ~ focal_display, scales = "free_y") +
    scale_y_continuous(expand = expansion(mult = c(0.35, 0.15))) +
    scale_color_manual(values = CONDITION_COLORS) +
    labs(title = title, subtitle = subtitle, x = NULL, y = ylab, color = NULL) +
    theme_publication() + theme(plot.subtitle = element_text(size = 8))
}

# DKO vs WT plot: one point per sample, bar = condition mean, bracket = P_adj
plot_condition <- function(d, p_adj, title, ylab) {
  y_vals <- c(0, d$y)
  y_br <- max(y_vals) + 0.10 * diff(range(y_vals))
  ggplot(d, aes(x = condition, y = y)) +
    geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.25, colour = "grey60") +
    stat_summary(fun = mean, fun.min = mean, fun.max = mean, geom = "errorbar", width = 0.45,
                 linewidth = 0.4, colour = "black") +
    geom_point(aes(fill = condition), shape = 21, size = 1.8, stroke = 0.25, colour = "black",
               position = position_jitter(width = 0.08, height = 0, seed = SEED)) +
    annotate("segment", x = 1, xend = 2, y = y_br, yend = y_br, linewidth = 0.25) +
    annotate("text", x = 1.5, y = y_br, label = format_p_math(p_adj, "italic(P)[adj]"), parse = TRUE,
             vjust = -0.5, size = 6 / .pt, family = "Arial") +
    scale_fill_manual(values = CONDITION_COLORS) +
    scale_y_continuous(labels = scales::label_number(style_negative = "minus"),
                       expand = expansion(mult = c(0.08, 0.15))) +
    labs(title = title, x = NULL, y = ylab) +
    theme_nature() + theme(legend.position = "none")
}

# =============================================================================
# 3. Per-sample tests (graph built once per sample)
# =============================================================================
samples <- levels(meta$sample)
label_set <- levels(meta$label)
pair_res <- list(); profile_res <- list(); graph_summary <- list()

for (si in seq_along(samples)) {
  s <- samples[si]
  set.seed(SEED + si)
  idx <- which(meta$sample == s)
  cond_s <- as.character(meta$condition[idx[1]])
  mem <- member[idx, , drop = FALSE]
  A <- build_graph(xy[idx, ])
  deg <- rowSums(A)
  n_links_s <- sum(A) / 2
  graph_summary[[s]] <- data.frame(sample = s, n_cells = length(idx), n_links = sum(A) / 2,
                                   mean_degree = mean(deg), frac_isolated = mean(deg == 0))
  cat(sprintf("\n--- %s: %d cells, %d links, mean degree %.1f ---\n", s, length(idx), sum(A) / 2, mean(deg)))

  # Links of every cell to each label (neighborhood profile), and all links
  if (RUN_NEIGHBORHOOD_PROFILE) {
    K <- length(label_set)
    onehot <- sparseMatrix(i = seq_along(idx), j = as.integer(meta$label[idx]), x = 1,
                           dims = c(length(idx), K))
    M <- cbind(as.matrix(A %*% onehot), deg)
  }

  for (f in FOCAL_GROUPS) {
    is_focal <- mem[, f]
    n_focal <- sum(is_focal)
    pool <- if (is.null(same_kind_of(f))) NULL else which(mem[, same_kind_of(f)])
    if (n_focal < MIN_CELLS_PER_SAMPLE) {
      cat(sprintf("  %s: SKIPPED, %d focal cells\n", f, n_focal)); next
    }

    # --- 3a. Pair tests ---------------------------------------------------------
    for (tg in PAIRS$target[PAIRS$focal == f]) {
      is_t <- mem[, tg]
      if (sum(is_t) < MIN_CELLS_PER_SAMPLE) {
        cat(sprintf("  %s -> %s: SKIPPED, %d target cells\n", f, tg, sum(is_t))); next
      }
      nT <- as.vector(A %*% as.numeric(is_t))     # links to the target, per cell
      nN <- deg - nT
      fT <- sum(nT[is_focal]); fN <- sum(nN[is_focal])

      # Primary: focal vs random non-target cells
      rnd <- draw_sums(cbind(nT, deg), which(!is_t), n_focal)
      frac_obs <- fT / (fT + fN)
      frac_null <- rnd[, 1] / pmax(rnd[, 2], 1)
      row <- data.frame(
        sample = s, condition = cond_s, focal = f, target = tg,
        n_focal = n_focal, n_target = sum(is_t),
        focal_links_target = fT, focal_links_total = fT + fN,
        focal_frac_links_target = frac_obs,
        focal_frac_cells_touching = mean(nT[is_focal] > 0),
        random_frac_links_target = mean(frac_null),
        log2_enrich_vs_random = log2(frac_obs / mean(frac_null)),
        log2_null_lo = log2(quantile(frac_null, 0.025, names = FALSE) / mean(frac_null)),
        log2_null_hi = log2(quantile(frac_null, 0.975, names = FALSE) / mean(frac_null)),
        z_vs_random = (frac_obs - mean(frac_null)) / sd(frac_null),
        p_vs_random_two_sided = p_two(frac_obs, frac_null),
        linkDensity_focal_target_links = fT, linkDensity_total_links_sample = n_links_s,
        linkDensity_per_1000_links = 1000 * fT / n_links_s
      )

      # Secondary: focal vs the other cells of its kind (labels permuted in the pool)
      if (!is.null(pool)) {
        oth <- setdiff(pool, which(is_focal))
        oT <- sum(nT[oth]); oN <- sum(nN[oth])
        lor_obs <- log_or(fT, fN, oT, oN)
        prm <- draw_sums(cbind(nT, nN), pool, n_focal)
        lor_null <- log_or(prm[, 1], prm[, 2], sum(nT[pool]) - prm[, 1], sum(nN[pool]) - prm[, 2])
        row <- cbind(row, data.frame(
          same_kind = same_kind_of(f), n_same_kind_other = length(oth),
          same_kind_links_target = oT, same_kind_links_total = oT + oN,
          same_kind_frac_links_target = oT / max(oT + oN, 1),
          logOR_vs_same_kind = lor_obs,
          logOR_null_lo = quantile(lor_null, 0.025, names = FALSE),
          logOR_null_hi = quantile(lor_null, 0.975, names = FALSE),
          p_vs_same_kind_two_sided = p_two(lor_obs, lor_null)))
      }
      pair_res[[paste(s, f, tg)]] <- row
    }

    # --- 3b. Neighborhood profile over all labels -------------------------------
    if (RUN_NEIGHBORHOOD_PROFILE) {
      obs <- colSums(M[is_focal, , drop = FALSE])          # links to each label, then all links
      rnd <- draw_sums(M, seq_len(nrow(M)), n_focal)
      frac_null <- rnd[, 1:K, drop = FALSE] / pmax(rnd[, K + 1], 1)
      frac_obs <- obs[1:K] / max(obs[K + 1], 1)
      prof <- data.frame(
        sample = s, condition = cond_s, focal = f, partner = label_set,
        focal_links_target = obs[1:K], focal_links_total = obs[K + 1],
        focal_frac_links_target = frac_obs,
        random_frac_links_target = colMeans(frac_null),
        log2_enrich_vs_random = log2((obs[1:K] + 0.5) / (obs[K + 1] * colMeans(frac_null) + 0.5)),
        z_vs_random = (frac_obs - colMeans(frac_null)) / apply(frac_null, 2, sd),
        p_vs_random = sapply(1:K, function(k) p_two(frac_obs[k], frac_null[, k])),
        row.names = NULL)
      if (!is.null(pool)) {
        oth <- setdiff(pool, which(is_focal))
        oc <- colSums(M[oth, , drop = FALSE]); pc <- colSums(M[pool, , drop = FALSE])
        prm <- draw_sums(M, pool, n_focal)
        pT <- prm[, 1:K, drop = FALSE]; pN <- prm[, K + 1] - pT
        oT_null <- sweep(-pT, 2, pc[1:K], "+"); oN_null <- (pc[K + 1] - prm[, K + 1]) - oT_null
        lor_null <- log_or(pT, pN, oT_null, oN_null)
        lor_obs <- log_or(obs[1:K], obs[K + 1] - obs[1:K], oc[1:K], oc[K + 1] - oc[1:K])
        prof <- cbind(prof, data.frame(
          same_kind_links_target = oc[1:K], same_kind_links_total = oc[K + 1],
          logOR_vs_same_kind = lor_obs,
          z_vs_same_kind = (lor_obs - colMeans(lor_null)) / apply(lor_null, 2, sd),
          p_vs_same_kind = sapply(1:K, function(k) p_two(lor_obs[k], lor_null[, k])),
          row.names = NULL))
      }
      profile_res[[paste(s, f)]] <- prof %>%
        mutate(padj_vs_random = p.adjust(p_vs_random, "fdr"),
               padj_vs_same_kind = if (is.null(pool)) NA else p.adjust(p_vs_same_kind, "fdr"))
    }
  }
}

write.csv(bind_rows(graph_summary), file.path(OUTPUT_BASE, "graph_summary_per_sample.csv"), row.names = FALSE)

# FDR across samples within each pair
pair_samples <- bind_rows(pair_res) %>%
  group_by(focal, target) %>%
  mutate(padj_vs_random = p.adjust(p_vs_random_two_sided, "fdr"),
         padj_vs_same_kind = if (all(is.na(same_kind))) NA else p.adjust(p_vs_same_kind_two_sided, "fdr")) %>%
  ungroup() %>%
  mutate(focal_display = disp(focal), target_display = disp(target), .after = target)
write.csv(pair_samples, file.path(OUTPUT_BASE, "pairwise_colocalization_per_sample.csv"), row.names = FALSE)

# =============================================================================
# 4. DKO vs WT per pair: sample-level GLMMs, BH across the pairs of a family
# =============================================================================
pair_df <- bind_rows(lapply(seq_len(nrow(PAIRS)), function(i) {
  f <- PAIRS$focal[i]; tg <- PAIRS$target[i]
  d <- pair_samples %>% filter(focal == f, target == tg)
  dko <- d$condition == TEST_CONDITION
  g1 <- glmm_vs_random(d$sample, d$condition, d$focal_links_target, d$focal_links_total,
                       d$random_frac_links_target)
  g2 <- if (is.null(same_kind_of(f))) c(est = NA, se = NA, p_lrt = NA, singular = NA) else
    glmm_vs_same_kind(d$sample, d$condition, d$focal_links_target, d$focal_links_total,
                      d$same_kind_links_target, d$same_kind_links_total)
  lor <- if (is.null(same_kind_of(f))) rep(NA, nrow(d)) else d$logOR_vs_same_kind
  g3 <- glmm_link_density(d$sample, d$condition, d$linkDensity_focal_target_links,
                          d$linkDensity_total_links_sample)
  data.frame(
    pair_id = paste(f, tg, sep = "->"), family = PAIRS$family[i], focal_key = f, target_key = tg,
    focal = disp(f), target = disp(tg),
    n_samples_WT = sum(!dko), n_samples_DKO = sum(dko),
    mean_log2_enrich_WT = mean(d$log2_enrich_vs_random[!dko]),
    mean_log2_enrich_DKO = mean(d$log2_enrich_vs_random[dko]),
    diff_DKO_minus_WT = mean(d$log2_enrich_vs_random[dko]) - mean(d$log2_enrich_vs_random[!dko]),
    sampleGLMM_log_odds_DKO_vs_WT = unname(g1[["est"]]), sampleGLMM_se = unname(g1[["se"]]),
    sampleGLMM_singular = as.logical(g1[["singular"]]), sampleGLMM_P = unname(g1[["p_lrt"]]),
    same_kind = if (is.null(same_kind_of(f))) NA else same_kind_of(f),
    mean_logOR_vs_same_kind_WT = mean(lor[!dko]), mean_logOR_vs_same_kind_DKO = mean(lor[dko]),
    sameKindGLMM_log_odds_DKO_vs_WT = unname(g2[["est"]]), sameKindGLMM_se = unname(g2[["se"]]),
    sameKindGLMM_singular = as.logical(g2[["singular"]]), sameKindGLMM_P = unname(g2[["p_lrt"]]),
    linkDensity_mean_per_1000_links_WT = mean(d$linkDensity_per_1000_links[!dko]),
    linkDensity_mean_per_1000_links_DKO = mean(d$linkDensity_per_1000_links[dko]),
    linkDensity_GLMM_log_odds_DKO_vs_WT = unname(g3[["est"]]), linkDensity_GLMM_se = unname(g3[["se"]]),
    linkDensity_GLMM_singular = as.logical(g3[["singular"]]), linkDensity_GLMM_P = unname(g3[["p_lrt"]]))
})) %>%
  group_by(family) %>%
  mutate(sampleGLMM_P_adj_BH = p.adjust(sampleGLMM_P, "BH"),
         sampleGLMM_qvalue = storey_q(sampleGLMM_P),
         sampleGLMM_qvalue_pi0 = attr(sampleGLMM_qvalue, "pi0"), .after = sampleGLMM_P) %>%
  mutate(sameKindGLMM_P_adj_BH = p.adjust(sameKindGLMM_P, "BH"),
         sameKindGLMM_qvalue = storey_q(sameKindGLMM_P),
         sameKindGLMM_qvalue_pi0 = attr(sameKindGLMM_qvalue, "pi0"), .after = sameKindGLMM_P) %>%
  mutate(linkDensity_GLMM_P_adj_BH = p.adjust(linkDensity_GLMM_P, "BH"), .after = linkDensity_GLMM_P) %>%
  ungroup() %>%
  mutate(across(ends_with("_qvalue"), as.numeric))
write.csv(pair_df, file.path(OUTPUT_BASE, "pairwise_colocalization_DKOvsWT.csv"), row.names = FALSE)

# Summary of every prespecified pair (primary test only): mean colocalization
# score (log2 observed / expected vs random cells) per condition, the DKO - WT
# difference, and the sample-level GLMM (LRT P; BH within the pair's family and,
# for comparison, BH across all PAIRS together)
summary_df <- pair_df %>%
  transmute(family, focal, target,
            n_samples_WT, n_samples_DKO,
            mean_log2_obs_exp_WT = mean_log2_enrich_WT,
            mean_log2_obs_exp_DKO = mean_log2_enrich_DKO,
            delta_DKO_minus_WT = diff_DKO_minus_WT,
            GLMM_odds_ratio_DKO_vs_WT = exp(sampleGLMM_log_odds_DKO_vs_WT),
            GLMM_P = sampleGLMM_P,
            GLMM_P_adj_BH = sampleGLMM_P_adj_BH,
            n_comparisons_BH = as.integer(ave(sampleGLMM_P, family, FUN = length)),
            GLMM_P_adj_BH_all_pairs = p.adjust(sampleGLMM_P, "BH"),
            n_comparisons_BH_all_pairs = n(),
            GLMM_singular = sampleGLMM_singular) %>%
  arrange(factor(family, levels = unique(PAIRS$family)), GLMM_P)
write.csv(summary_df, file.path(OUTPUT_BASE, "SUMMARY_all_colocalizations_sampleGLMM.csv"),
          row.names = FALSE)
cat("\n== Pairwise colocalization, DKO vs WT (sample-level GLMMs, BH within family) ==\n")
print(pair_df %>% select(family, focal, target, sampleGLMM_P, sampleGLMM_P_adj_BH, sampleGLMM_qvalue,
                         sampleGLMM_singular, sameKindGLMM_P, sameKindGLMM_P_adj_BH,
                         sameKindGLMM_qvalue, sameKindGLMM_singular), digits = 3)
pi0 <- distinct(pair_df, family, sampleGLMM_qvalue_pi0, sameKindGLMM_qvalue_pi0)
cat(sprintf("Storey pi0 [%s]: vs random %.2f, vs same kind %.2f\n",
            pi0$family, pi0$sampleGLMM_qvalue_pi0, pi0$sameKindGLMM_qvalue_pi0), sep = "")
# Every primary fit must exist; singular fits (between-sample variance 0, e.g.
# rare targets) are flagged in the table and checked again where P is reported
stopifnot(!anyNA(pair_df$sampleGLMM_P))
sing <- pair_df$pair_id[pair_df$sampleGLMM_singular | pair_df$sameKindGLMM_singular %in% TRUE]
if (length(sing) > 0) warning("Singular GLMM fit for: ", paste(sing, collapse = ", "))

# =============================================================================
# 5. Outputs per focal group: tables and plots
# =============================================================================
if (RUN_NEIGHBORHOOD_PROFILE) profile_df <- bind_rows(profile_res)

for (f in FOCAL_GROUPS) {
  out_dir <- file.path(OUTPUT_BASE, f)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  pool <- same_kind_of(f)
  pool_name <- if (is.null(pool)) NULL else paste("other", disp(pool))
  tests <- pair_samples %>% filter(focal == f) %>% mutate(sample = factor(sample, levels = samples))
  n_tg <- n_distinct(tests$target)
  write.csv(tests, file.path(out_dir, "focal_target_colocalization_tests.csv"), row.names = FALSE)

  # 5a. Per sample, primary: focal vs random cells
  vs_random <- tests %>%
    transmute(sample, condition, target, subtype = f, n_cells = n_focal,
              pct_links_to_target = 100 * focal_frac_links_target,
              random_pct_links_to_target = 100 * random_frac_links_target,
              fold_vs_random = 2^log2_enrich_vs_random,
              log2_enrich_vs_random, log2_null_lo, log2_null_hi, p_vs_random_two_sided, padj_vs_random,
              call = case_when(padj_vs_random >= FDR_THRESHOLD ~ "no difference",
                               log2_enrich_vs_random > 0 ~ "closer than random",
                               TRUE ~ "farther than random (excluded)"))
  write.csv(vs_random, file.path(out_dir, "focal_vs_random_per_sample.csv"), row.names = FALSE)
  p_vr <- plot_per_sample(
    tests %>% transmute(sample, condition, target_display, focal_display, y = log2_enrich_vs_random,
                        lo = log2_null_lo, hi = log2_null_hi, padj = padj_vs_random,
                        pct_focal = 100 * focal_frac_links_target, pct_ref = 100 * random_frac_links_target),
    title = sprintf("%s: contacts with target vs random cells (per sample)", disp(f)),
    subtitle = paste0("y = log2(% of focal links reaching target / % expected for random cells); ",
                      "above 0 = closer, below 0 = farther\n",
                      "grey bar = 95% range for random cells; stars = FDR across samples; ",
                      "bottom = % focal links vs % random"),
    ylab = "log2 enrichment vs random cells")
  save_pdf_png(p_vr, file.path(out_dir, "focal_vs_random_per_sample"), width = 7.5, height = 1 + 3 * n_tg)

  # 5b. Per sample, secondary: focal vs the other cells of its kind
  if (!is.null(pool)) {
    vs_same <- tests %>%
      transmute(sample, condition, target, subtype = f, same_kind, n_cells = n_focal,
                pct_links_to_target = 100 * focal_frac_links_target,
                same_kind_pct_links_to_target = 100 * same_kind_frac_links_target,
                log2_OR_vs_same_kind = logOR_vs_same_kind / log(2),
                log2_null_lo = logOR_null_lo / log(2), log2_null_hi = logOR_null_hi / log(2),
                p_vs_same_kind_two_sided, padj_vs_same_kind,
                call = case_when(padj_vs_same_kind >= FDR_THRESHOLD ~ "no difference",
                                 log2_OR_vs_same_kind > 0 ~ paste("closer than", pool_name),
                                 TRUE ~ paste("farther than", pool_name)))
    write.csv(vs_same, file.path(out_dir, "focal_vs_same_kind_per_sample.csv"), row.names = FALSE)
    p_vs <- plot_per_sample(
      tests %>% transmute(sample, condition, target_display, focal_display,
                          y = logOR_vs_same_kind / log(2), lo = logOR_null_lo / log(2),
                          hi = logOR_null_hi / log(2), padj = padj_vs_same_kind,
                          pct_focal = 100 * focal_frac_links_target,
                          pct_ref = 100 * same_kind_frac_links_target),
      title = sprintf("%s: contacts with target vs %s (per sample)", disp(f), pool_name),
      subtitle = paste0("y = log2 odds ratio of focal links reaching target vs ", pool_name, " links; ",
                        "above 0 = closer, below 0 = farther\n",
                        "grey bar = 95% permutation null (labels shuffled among ", disp(pool), " cells)\n",
                        "stars = FDR across samples; bottom = % focal links vs % ", pool_name, " links"),
      ylab = paste("log2 odds ratio vs", pool_name))
    save_pdf_png(p_vs, file.path(out_dir, "focal_vs_same_kind_per_sample"), width = 7.5, height = 1 + 3 * n_tg)
  }

  # 5c. DKO vs WT per target (P_adj = sample-level GLMM, BH within the family)
  for (tg in unique(tests$target)) {
    pr <- pair_df %>% filter(focal_key == f, target_key == tg)
    d <- tests %>% filter(target == tg) %>%
      mutate(condition = factor(condition, levels = c(REFERENCE_CONDITION, TEST_CONDITION)))
    p_c <- plot_condition(d %>% mutate(y = log2_enrich_vs_random), pr$sampleGLMM_P_adj_BH,
                          sprintf("%s – %s", disp(f), disp(tg)),
                          "Sample-specific colocalization\n(log2 observed/expected)")
    save_pdf_png(p_c, file.path(out_dir, paste0("condition_DKOvsWT_colocalization_", tg)),
                 width = 1.9, height = 2.1)
    if (!is.null(pool)) {
      p_c2 <- plot_condition(d %>% mutate(y = logOR_vs_same_kind / log(2)), pr$sameKindGLMM_P_adj_BH,
                             sprintf("%s – %s, vs %s", disp(f), disp(tg), pool_name),
                             paste0("log2 odds ratio\nvs ", pool_name))
      save_pdf_png(p_c2, file.path(out_dir, paste0("condition_DKOvsWT_vs_same_kind_", tg)),
                   width = 1.9, height = 2.1)
    }
  }

  # 5d. Neighborhood profile: per-sample heatmaps and DKO vs WT per partner
  if (RUN_NEIGHBORHOOD_PROFILE) {
    prof_f <- profile_df %>% filter(focal == f)
    write.csv(prof_f, file.path(out_dir, "focal_neighborhood_profile.csv"), row.names = FALSE)

    for (nul in c("random", if (!is.null(pool)) "same_kind")) {
      d <- prof_f %>%
        mutate(z = .data[[paste0("z_vs_", nul)]], padj = .data[[paste0("padj_vs_", nul)]],
               sample = factor(sample, levels = samples),
               partner = factor(partner, levels = rev(label_set))) %>%
        filter(is.finite(z))
      zcap <- max(3, min(10, max(abs(d$z))))
      p_prof <- ggplot(d, aes(x = sample, y = partner, fill = pmax(pmin(z, zcap), -zcap))) +
        geom_tile(color = "white") +
        geom_text(aes(label = sig_label(padj)), size = 3) +
        scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", limits = c(-zcap, zcap),
                             name = "z-score") +
        labs(title = sprintf("Neighbors of %s: enrichment vs %s", disp(f),
                             if (nul == "random") "random cells" else paste(pool_name, "cells")),
             subtitle = "Stars = FDR across partner types within sample", x = NULL, y = "Neighbor type") +
        theme_publication() + theme(axis.text.x = element_text(angle = 45, hjust = 1))
      save_pdf_png(p_prof, file.path(out_dir, paste0("neighborhood_profile_vs_", nul)), width = 7, height = 7)
    }

    # DKO vs WT per partner: the two GLMMs of section 4 (partners absent from a
    # sample drop that sample; at least 2 samples per condition needed)
    cond_prof <- bind_rows(lapply(split(prof_f, prof_f$partner), function(d) {
      d <- d[d$random_frac_links_target > 0, ]
      dko <- d$condition == TEST_CONDITION
      if (sum(dko) < 2 || sum(!dko) < 2 || sum(d$focal_links_target) == 0) return(NULL)
      g1 <- glmm_vs_random(d$sample, d$condition, d$focal_links_target, d$focal_links_total,
                           d$random_frac_links_target)
      out <- data.frame(focal = f, partner = d$partner[1], comparison = "vs random cells",
                        log_odds_DKO_vs_WT = g1[["est"]], se = g1[["se"]], P = g1[["p_lrt"]],
                        singular = as.logical(g1[["singular"]]))
      if (!is.null(pool) && sum(d$same_kind_links_target) > 0) {
        g2 <- glmm_vs_same_kind(d$sample, d$condition, d$focal_links_target, d$focal_links_total,
                                d$same_kind_links_target, d$same_kind_links_total)
        out <- rbind(out, data.frame(focal = f, partner = d$partner[1], comparison = paste("vs", pool_name),
                                     log_odds_DKO_vs_WT = g2[["est"]], se = g2[["se"]], P = g2[["p_lrt"]],
                                     singular = as.logical(g2[["singular"]])))
      }
      out
    })) %>%
      group_by(comparison) %>%
      mutate(P_adj_BH = p.adjust(P, "BH"), qvalue = storey_q(P),
             qvalue_pi0 = attr(qvalue, "pi0")) %>%
      ungroup() %>% mutate(qvalue = as.numeric(qvalue))
    write.csv(cond_prof, file.path(out_dir, "condition_DKOvsWT_neighborhood_profile.csv"), row.names = FALSE)

    d_cp <- cond_prof %>%
      filter(is.finite(log_odds_DKO_vs_WT)) %>%
      mutate(partner = factor(partner, levels = rev(label_set)),
             comparison = factor(comparison, levels = unique(c("vs random cells", comparison))),
             lo = log_odds_DKO_vs_WT - qnorm(0.975) * se, hi = log_odds_DKO_vs_WT + qnorm(0.975) * se)
    p_cp <- ggplot(d_cp, aes(x = log_odds_DKO_vs_WT, y = partner)) +
      geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
      geom_segment(aes(x = lo, xend = hi, yend = partner), color = "grey60") +
      geom_point(aes(color = log_odds_DKO_vs_WT), size = 2.5) +
      geom_text(aes(label = sig_label(P_adj_BH)), nudge_y = 0.35, size = 3) +
      facet_wrap(~ comparison, scales = "free_x") +
      scale_color_gradient2(low = "#2166AC", mid = "grey70", high = "#B2182B", midpoint = 0,
                            name = "DKO vs WT") +
      labs(title = sprintf("Change in %s neighborhood, DKO vs WT (sample-level GLMM)", disp(f)),
           subtitle = paste0("Point = log odds ratio DKO vs WT, bar = 95% Wald CI; ",
                             "stars = likelihood-ratio P, BH across partner types"),
           x = "log odds ratio, DKO vs WT", y = "Neighbor type") +
      theme_publication(base_size = 10)
    save_pdf_png(p_cp, file.path(out_dir, "condition_DKOvsWT_neighborhood_profile"),
                 width = if (is.null(pool)) 6 else 10, height = 6.5)
  }
}

# =============================================================================
# 6. Spatial maps of the focus sample (black background): all cells, CD8+ T C2,
#    CD8+ T C3, tumor, and an overlay of the three populations. Points are
#    rasterized (scattermore) so the PDF stays small.
# =============================================================================
MAP_POPS   <- c("CD8+ T C2" = "CD8T_C2", "CD8+ T C3" = "CD8T_C3", "Tumor" = TUMOR_TYPE)
MAP_COLORS <- c("CD8+ T C2" = "#00E5FF", "CD8+ T C3" = "#FFD600", "Tumor" = "#FF3B30")
MAP_PTSIZE <- c("CD8+ T C2" = 2.2, "CD8+ T C3" = 2.2, "Tumor" = 1.2)   # scattermore point size (pixels)
MAP_DPI    <- 300   # raster resolution = output resolution, so points are not thinned by downscaling
MAP_SCALEBAR_UM <- 500

fm <- meta[meta$sample == FOCUS_SAMPLE, ]
df_map <- data.frame(x = xy[rownames(fm), 1], y = xy[rownames(fm), 2],
                     pop = names(MAP_POPS)[match(as.character(fm$label), MAP_POPS)])
x_rng <- range(df_map$x); y_rng <- range(df_map$y)
map_asp <- diff(y_rng) / diff(x_rng)
sb <- data.frame(x = x_rng[1] + 0.04 * diff(x_rng), y = y_rng[1] - 0.04 * diff(y_rng))
sb$xend <- sb$x + MAP_SCALEBAR_UM

map_theme <- theme_void(base_family = "Arial") +
  theme(plot.background = element_rect(fill = "black", colour = NA),
        panel.background = element_rect(fill = "black", colour = NA),
        plot.title = element_text(colour = "white", size = 7, hjust = 0.5, margin = margin(b = 2)),
        legend.text = element_text(colour = "white", size = 6),
        legend.background = element_rect(fill = "black", colour = NA),
        legend.key = element_rect(fill = "black", colour = NA),
        legend.position = "bottom", legend.key.size = unit(6, "pt"),
        plot.margin = margin(3, 3, 3, 3))

map_panel <- function(title, pops, width_in, bg_colour = "grey30", scale_bar = FALSE, legend = FALSE) {
  map_px <- round(width_in * MAP_DPI * c(1, map_asp))
  p <- ggplot(df_map, aes(x, y)) +
    scattermore::geom_scattermore(colour = bg_colour, pointsize = 0.8, pixels = map_px)
  for (pp in rev(names(MAP_POPS))) {          # tumor first, CD8+ T C2 on top
    if (!pp %in% pops) next
    p <- p + scattermore::geom_scattermore(data = df_map[df_map$pop %in% pp, ],
                                           colour = MAP_COLORS[[pp]], pointsize = MAP_PTSIZE[[pp]],
                                           pixels = map_px)
  }
  if (legend) {   # invisible one-point-per-population layer that only feeds the legend
    key_df <- df_map[!is.na(df_map$pop) & !duplicated(df_map$pop), ]
    p <- p + geom_point(data = key_df, aes(colour = pop), alpha = 0, size = 0) +
      scale_colour_manual(values = MAP_COLORS, breaks = names(MAP_POPS), name = NULL) +
      guides(colour = guide_legend(override.aes = list(alpha = 1, size = 2)))
  }
  if (scale_bar) {
    p <- p + geom_segment(data = sb, aes(x = x, xend = xend, y = y, yend = y),
                          colour = "white", linewidth = 0.5, inherit.aes = FALSE) +
      annotate("text", x = mean(c(sb$x, sb$xend)), y = sb$y, label = paste(MAP_SCALEBAR_UM, "µm"),
               colour = "white", size = 6 / .pt, vjust = -0.6, family = "Arial")
  }
  p + coord_fixed(xlim = x_rng, ylim = c(sb$y - 0.02 * diff(y_rng), y_rng[2]), expand = FALSE) +
    labs(title = title) + map_theme
}

map_w <- 7.2   # figure width (in); small panels are 1/4 of it, the overlay 1/2
p_map <- wrap_plots(A = map_panel("All cells", character(0), map_w / 4, bg_colour = "grey60", scale_bar = TRUE),
                    B = map_panel("CD8+ T C2", "CD8+ T C2", map_w / 4),
                    C = map_panel("CD8+ T C3", "CD8+ T C3", map_w / 4),
                    D = map_panel("Tumor", "Tumor", map_w / 4),
                    E = map_panel("Overlay", names(MAP_POPS), map_w / 2, scale_bar = TRUE, legend = TRUE),
                    design = "ABEE\nCDEE") +
  plot_annotation(title = FOCUS_SAMPLE,
                  theme = theme(plot.background = element_rect(fill = "black", colour = NA),
                                plot.title = element_text(colour = "white", size = 8, hjust = 0.5,
                                                          family = "Arial")))
save_pdf_png(p_map, file.path(OUTPUT_BASE, paste0("spatial_map_", FOCUS_SAMPLE)),
             width = map_w, height = 2 * map_w / 4 * map_asp + 0.8)

writeLines(capture.output(sessionInfo()), file.path(OUTPUT_BASE, "sessionInfo.txt"))
cat("\nOutputs saved to:", file.path(OUTPUT_BASE, FOCAL_GROUPS), sep = "\n")
cat("Done.\n")
