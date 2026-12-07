# 20_04_marker_based.R
# Marker-based variant of 20_01: colocalization between cells of a focal group
# that express a gene ("ligand") and cells of a target group that express a gene
# ("receptor"), on the same per-sample spatial graph as 20_01 (Delaunay, 2 hops,
# edges <= 100 um).
#
# Each test is a quadruplet in QUADS (one per line):
#   focal     cell group (BASE_GROUPS)
#   ligand    gene(s) the focal cells must express (>= MIN_GENE_COUNTS raw counts);
#             "A|B" = either gene; "" = all cells of the focal group
#   target    cell group (BASE_GROUPS)
#   receptor  gene(s) the target cells must express; "" = all target cells
#
# Primary (every quadruplet): marker+ focal vs random cells. Statistic: log2 of
#   the observed over the expected fraction of focal links that reach marker+
#   target cells; expected = mean over N_PERM draws of the same number of random
#   non-target cells (95% null range, two-sided empirical P, FDR across samples).
#   DKO vs WT: sample-level binomial GLMM, focal links to target out of all focal
#   links ~ condition + offset(logit expected) + (1 | sample), likelihood-ratio
#   test, BH across quadruplets.
# Secondary (quadruplets with a ligand): marker+ vs marker- cells of the focal
#   group. Log odds ratio of reaching the target, null = the marker label
#   permuted within the focal group; DKO vs WT: GLMM links ~ group * condition +
#   (1 | sample) + (1 | sample:group), LRT on the interaction, BH across
#   quadruplets. Tests whether expressing the gene goes with being nearer the
#   target, beyond the focal cell type itself.
# Samples with < MIN_CELLS_PER_SAMPLE marker+ focal or target cells are left out.
#
# Read-only on existing RDS files. Outputs -> output/R/20_04_marker_based/

library(Seurat)
library(Matrix)
library(ggplot2)
library(dplyr)
library(lme4)

source("./code/R/00_parameters.R")
source(file.path(PROJECT_DIR, "code", "R", "00_color_palette.R"))
source(file.path(PROJECT_DIR, "code", "R", "00_utils.R"))

# =============================================================================
# Parameters
# =============================================================================
SEED            <- 42
DELAUNAY_HOPS   <- 2       # graph distance of a link, in Delaunay edges
RADIUS          <- 100     # max Delaunay edge length (microns)
N_PERM          <- 2000    # random draws per sample and test
MIN_GENE_COUNTS <- 1       # raw counts for a cell to count as expressing a gene
TCELL_ASSIGN_CSV  <- file.path(PROJECT_DIR, "output", "R", "03_t_cell_clusters",
                               "tcell_cluster_assignments.csv")   # from 03_01
TCELL_CLUSTER_COL <- "tcell_clust_res.0.5"
OUTPUT_BASE <- file.path(PROJECT_DIR, "output", "R", "20_04_marker_based")
dir.create(OUTPUT_BASE, recursive = TRUE, showWarnings = FALSE)

# Quadruplets, one per line. Group names from BASE_GROUPS below.
QUADS <- tibble::tribble(
  ~focal,     ~ligand,       ~target,             ~receptor,
  "CD8T_C2",  "Cxcr6",       "Cxcl16_macrophage", "Cxcl16",
  "CD8T_C2",  "Il2rb|Il2rg", "Ccr7_DC",           "Il15|Il15ra",
  "CD8T_C2",  "Il2rb|Il2rg", "DC_all",            "Il15|Il15ra"
)

# Cell groups: cell labels (Tier1 types, QC-pass CD8+ T split into 03_01
# subtypes CD8T_C<k>) and the name used in plots
BASE_GROUPS <- list(
  CD8T_C1           = list(labels = "CD8T_C1", display = "CD8+ T C1"),
  CD8T_C2           = list(labels = "CD8T_C2", display = "CD8+ T C2"),
  CD8T_C3           = list(labels = "CD8T_C3", display = "CD8+ T C3"),
  CD8T_C4           = list(labels = "CD8T_C4", display = "CD8+ T C4"),
  CD8T_QC           = list(labels = paste0("CD8T_C", 1:4), display = "CD8+ T"),
  Tumor             = list(labels = "Tumor", display = "Tumor"),
  Macrophage        = list(labels = grep("^Macrophage", TIER1_ORDER, value = TRUE), display = "Macrophage"),
  Cxcl16_macrophage = list(labels = "Macrophage (Cxcl16+)", display = "Cxcl16+ macrophage"),
  Arg1_macrophage   = list(labels = "Macrophage (Arg1+)", display = "Arg1+ macrophage"),
  Mrc1_macrophage   = list(labels = "Macrophage (Mrc1+)", display = "Mrc1+ macrophage"),
  DC_all            = list(labels = DC_TYPES, display = "DC"),
  Ccr7_DC           = list(labels = "DC (Ccr7+)", display = "Ccr7+ DC"),
  pDC               = list(labels = "pDC", display = "pDC"),
  cDC1              = list(labels = "cDC1", display = "cDC1"),
  Treg              = list(labels = "Treg", display = "Treg"),
  NK                = list(labels = "NK", display = "NK")
)

stopifnot(all(c(QUADS$focal, QUADS$target) %in% names(BASE_GROUPS)))
genes_of <- function(x) if (x == "") character(0) else strsplit(x, "|", fixed = TRUE)[[1]]
marker_label <- function(g) if (g == "") "" else paste0(" ", gsub("|", "/", g, fixed = TRUE), "+")
QUADS <- QUADS %>%
  mutate(quad_id = sprintf("%s[%s] -> %s[%s]", focal, ligand, target, receptor),
         focal_display = paste0(sapply(focal, function(g) BASE_GROUPS[[g]]$display), sapply(ligand, marker_label)),
         target_display = paste0(sapply(target, function(g) BASE_GROUPS[[g]]$display), sapply(receptor, marker_label)),
         dir_name = gsub("[^A-Za-z0-9]+", "_", sprintf("%s_%s__%s_%s", focal, ligand, target, receptor)))
stopifnot(!anyDuplicated(QUADS$quad_id))

writeLines(c(sprintf("20_04 marker-based colocalization, run %s", format(Sys.time())),
             sprintf("SEED = %d, DELAUNAY_HOPS = %d, RADIUS = %g, N_PERM = %d, MIN_GENE_COUNTS = %d, MIN_CELLS_PER_SAMPLE = %d",
                     SEED, DELAUNAY_HOPS, RADIUS, N_PERM, MIN_GENE_COUNTS, MIN_CELLS_PER_SAMPLE),
             sprintf("TCELL_CLUSTER_COL = %s", TCELL_CLUSTER_COL), "", "QUADS (focal[ligand] -> target[receptor]):",
             paste0("  ", QUADS$quad_id)),
           file.path(OUTPUT_BASE, "run_parameters.txt"))

# =============================================================================
# 1. Load data (read-only): labels, coordinates, raw counts of the marker genes
# =============================================================================
seu <- readRDS(file.path(PROJECT_DIR, "output", "R", "DKO_banksy_merged.rds"))
meta <- seu@meta.data
meta$condition <- factor(gsub("^KO$", TEST_CONDITION, meta$condition),
                         levels = c(REFERENCE_CONDITION, TEST_CONDITION))
meta$sample <- factor(meta$sample, levels = intersect(names(SAMPLE_COLORS), unique(meta$sample)))
xy <- Embeddings(seu, "spatial")
marker_genes <- unique(unlist(lapply(c(QUADS$ligand, QUADS$receptor), genes_of)))
stopifnot(all(marker_genes %in% rownames(seu[["RNA"]])))
marker_counts <- as.matrix(GetAssayData(seu, assay = "RNA", layer = "counts")[marker_genes, rownames(meta), drop = FALSE])
rm(seu); invisible(gc())

tc <- read.csv(TCELL_ASSIGN_CSV, stringsAsFactors = FALSE, check.names = FALSE)
meta$label <- as.character(meta$Tier1_celltype)
meta$label[meta$label == "CD8+ T"] <- "CD8T_lowQC"
meta[tc$cell, "label"] <- paste0("CD8T_C", tc[[TCELL_CLUSTER_COL]])

in_group <- function(g) meta$label %in% BASE_GROUPS[[g]]$labels
expresses <- function(genes) {   # TRUE for every cell if no gene is given
  if (genes == "") return(rep(TRUE, nrow(meta)))
  colSums(marker_counts[genes_of(genes), , drop = FALSE] >= MIN_GENE_COUNTS) > 0
}

# Cells per sample: focal group, marker+ focal, target group, marker+ target
cell_counts <- bind_rows(lapply(seq_len(nrow(QUADS)), function(q) {
  r <- QUADS[q, ]
  data.frame(quad_id = r$quad_id, sample = levels(meta$sample),
             n_focal_group = as.vector(table(meta$sample[in_group(r$focal)])),
             n_focal_marker = as.vector(table(meta$sample[in_group(r$focal) & expresses(r$ligand)])),
             n_target_group = as.vector(table(meta$sample[in_group(r$target)])),
             n_target_marker = as.vector(table(meta$sample[in_group(r$target) & expresses(r$receptor)])))
})) %>% mutate(pct_focal_marker = round(100 * n_focal_marker / n_focal_group, 1),
               pct_target_marker = round(100 * n_target_marker / n_target_group, 1))
write.csv(cell_counts, file.path(OUTPUT_BASE, "cells_per_sample.csv"), row.names = FALSE)
cat("\nCells per sample (marker+ focal / target):\n"); print(cell_counts, row.names = FALSE)

# =============================================================================
# 2. Helpers (as in 20_01)
# =============================================================================
build_graph <- function(coords) {
  n <- nrow(coords)
  if (anyDuplicated(coords)) stop("Delaunay graph: cells with identical coordinates")
  e <- interp::arcs(interp::tri.mesh(coords[, 1], coords[, 2]))
  i <- e[, 1]; j <- e[, 2]
  d <- sqrt(rowSums((coords[i, , drop = FALSE] - coords[j, , drop = FALSE])^2))
  keep <- d <= RADIUS
  a <- pmin(i[keep], j[keep]); b <- pmax(i[keep], j[keep])
  u <- !duplicated(a * (n + 1) + b)
  A <- sparseMatrix(i = c(a[u], b[u]), j = c(b[u], a[u]), x = 1, dims = c(n, n))
  A1 <- A
  for (h in seq_len(DELAUNAY_HOPS - 1)) A <- drop0(((A + A %*% A1) > 0) * 1)
  diag(A) <- 0
  drop0(A)
}
draw_sums <- function(X, pool, size) {
  t(vapply(seq_len(N_PERM),
           function(b) colSums(X[pool[sample.int(length(pool), size)], , drop = FALSE]),
           numeric(ncol(X))))
}
log_or    <- function(fT, fN, oT, oN) log((fT + 0.5) / (fN + 0.5)) - log((oT + 0.5) / (oN + 0.5))
p_greater <- function(obs, null) (1 + sum(null >= obs)) / (1 + length(null))
p_two     <- function(obs, null) min(1, 2 * min(p_greater(obs, null), (1 + sum(null <= obs)) / (1 + length(null))))

fit_lrt <- function(f1, f0, data) {
  ctrl <- glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5))
  m1 <- tryCatch(glmer(f1, data = data, family = binomial, control = ctrl), error = function(e) NULL)
  m0 <- tryCatch(glmer(f0, data = data, family = binomial, control = ctrl), error = function(e) NULL)
  if (is.null(m1) || is.null(m0)) return(c(est = NA, se = NA, p_lrt = NA, singular = NA))
  term <- grep("condition", names(fixef(m1)), value = TRUE)
  term <- if (any(grepl(":", term))) grep(":", term, value = TRUE) else term
  c(est = unname(fixef(m1)[term]), se = unname(sqrt(diag(vcov(m1)))[match(term, names(fixef(m1)))]),
    p_lrt = anova(m0, m1)$`Pr(>Chisq)`[2], singular = as.numeric(isSingular(m1)))
}
glmm_vs_random <- function(sample, condition, k, n, expected) {
  d <- data.frame(sample = sample, k = k, o = n - k, off = qlogis(expected),
                  condition = factor(condition, levels = c(REFERENCE_CONDITION, TEST_CONDITION)))
  d$off <- d$off - mean(d$off)
  fit_lrt(cbind(k, o) ~ condition + offset(off) + (1 | sample),
          cbind(k, o) ~ 1 + offset(off) + (1 | sample), d)
}
glmm_vs_negative <- function(sample, condition, k_f, n_f, k_o, n_o) {
  n_s <- length(sample)
  d <- data.frame(sample = rep(sample, 2),
                  condition = factor(rep(condition, 2), levels = c(REFERENCE_CONDITION, TEST_CONDITION)),
                  group = factor(rep(c("marker+", "marker-"), each = n_s), levels = c("marker-", "marker+")),
                  k = c(k_f, k_o), o = c(n_f - k_f, n_o - k_o))
  fit_lrt(cbind(k, o) ~ group * condition + (1 | sample) + (1 | sample:group),
          cbind(k, o) ~ group + condition + (1 | sample) + (1 | sample:group), d)
}

sig_label <- function(p) case_when(is.na(p) ~ "", p < 0.001 ~ "***", p < 0.01 ~ "**",
                                   p < 0.05 ~ "*", p < FDR_THRESHOLD ~ "^", TRUE ~ "")
format_p_math <- function(p, sym = "italic(P)") {
  if (is.na(p)) return(paste0(sym, "~'not available'"))
  if (p >= 0.001) return(sprintf("%s~'='~'%s'", sym, formatC(p, digits = 2, format = "fg")))
  e <- floor(log10(p)); m <- round(p / 10^e, 1)
  if (m >= 10) { m <- m / 10; e <- e + 1 }
  sprintf("%s~'='~%.1f%%*%%10^%d", sym, m, e)
}
theme_nature <- function(base_size = 7, base_family = "Arial") {
  theme_classic(base_size = base_size, base_family = base_family) %+replace%
    theme(axis.line = element_line(linewidth = 0.25, colour = "black"),
          axis.ticks = element_line(linewidth = 0.25, colour = "black"),
          axis.ticks.length = unit(1.5, "pt"),
          axis.text = element_text(size = base_size - 1, colour = "black"),
          axis.title = element_text(size = base_size, colour = "black"),
          plot.title = element_text(size = base_size, hjust = 0.5, margin = margin(b = 4)),
          plot.title.position = "plot", plot.margin = margin(4, 4, 4, 4))
}
# Per sample: score, 95% null range, FDR stars; bottom = % focal links vs reference
plot_per_sample <- function(d, title, ylab) {
  ggplot(d, aes(sample, y)) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
    geom_errorbar(aes(ymin = lo, ymax = hi), color = "grey70", width = 0.3) +
    geom_point(aes(color = condition), size = 3) +
    geom_text(aes(label = sig_label(padj), vjust = ifelse(y > 0, -0.8, 1.8)), size = 4.5) +
    geom_text(aes(y = -Inf, label = sprintf("%.1f%%\nvs %.1f%%", pct_focal, pct_ref)),
              vjust = -0.2, size = 2.5, lineheight = 0.85, color = "grey30") +
    scale_y_continuous(expand = expansion(mult = c(0.35, 0.15))) +
    scale_color_manual(values = CONDITION_COLORS) +
    labs(title = title, subtitle = "grey bar = 95% null range; stars = FDR across samples",
         x = NULL, y = ylab, color = NULL) +
    theme_publication() + theme(plot.subtitle = element_text(size = 8), plot.title = element_text(size = 9))
}
# DKO vs WT: one point per sample, bar = condition mean, bracket = P_adj
plot_condition <- function(d, p_adj, title, ylab) {
  y_br <- max(c(0, d$y)) + 0.10 * diff(range(c(0, d$y)))
  ggplot(d, aes(condition, y)) +
    geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.25, colour = "grey60") +
    stat_summary(fun = mean, fun.min = mean, fun.max = mean, geom = "errorbar", width = 0.45,
                 linewidth = 0.4, colour = "black") +
    geom_point(aes(fill = condition), shape = 21, size = 1.8, stroke = 0.25, colour = "black",
               position = position_jitter(width = 0.08, height = 0, seed = SEED)) +
    annotate("segment", x = 1, xend = 2, y = y_br, yend = y_br, linewidth = 0.25) +
    annotate("text", x = 1.5, y = y_br, label = format_p_math(p_adj, "italic(P)[adj]"), parse = TRUE,
             vjust = -0.5, size = 6 / .pt, family = "Arial") +
    scale_fill_manual(values = CONDITION_COLORS) +
    scale_y_continuous(expand = expansion(mult = c(0.08, 0.15))) +
    labs(title = title, x = NULL, y = ylab) +
    theme_nature() + theme(legend.position = "none")
}

# =============================================================================
# 3. Per-sample tests (graph built once per sample)
# =============================================================================
samples <- levels(meta$sample)
res <- list()
for (si in seq_along(samples)) {
  s <- samples[si]
  set.seed(SEED + si)
  idx <- which(meta$sample == s)
  cond_s <- as.character(meta$condition[idx[1]])
  A <- build_graph(xy[idx, ])
  deg <- rowSums(A)
  cat(sprintf("\n--- %s: %d cells, mean degree %.1f ---\n", s, length(idx), mean(deg)))

  for (q in seq_len(nrow(QUADS))) {
    r <- QUADS[q, ]
    grp_f <- in_group(r$focal)[idx]
    is_focal <- grp_f & expresses(r$ligand)[idx]
    is_t <- (in_group(r$target) & expresses(r$receptor))[idx]
    if (sum(is_focal) < MIN_CELLS_PER_SAMPLE || sum(is_t) < MIN_CELLS_PER_SAMPLE) {
      cat(sprintf("  %s: SKIPPED (%d focal, %d target cells)\n", r$quad_id, sum(is_focal), sum(is_t))); next
    }
    nT <- as.vector(A %*% as.numeric(is_t)); nN <- deg - nT
    fT <- sum(nT[is_focal]); fN <- sum(nN[is_focal])

    # Primary: marker+ focal vs random non-target cells
    rnd <- draw_sums(cbind(nT, deg), which(!is_t), sum(is_focal))
    frac_obs <- fT / (fT + fN)
    frac_null <- rnd[, 1] / pmax(rnd[, 2], 1)
    row <- data.frame(
      quad_id = r$quad_id, sample = s, condition = cond_s,
      n_focal = sum(is_focal), n_target = sum(is_t),
      focal_links_target = fT, focal_links_total = fT + fN,
      focal_frac_links_target = frac_obs,
      random_frac_links_target = mean(frac_null),
      log2_enrich_vs_random = log2(frac_obs / mean(frac_null)),
      log2_null_lo = log2(quantile(frac_null, 0.025, names = FALSE) / mean(frac_null)),
      log2_null_hi = log2(quantile(frac_null, 0.975, names = FALSE) / mean(frac_null)),
      p_vs_random_two_sided = p_two(frac_obs, frac_null))

    # Secondary: marker+ vs marker- cells of the focal group (label permuted in the group)
    neg <- which(grp_f & !is_focal); pool <- which(grp_f)
    if (r$ligand != "" && length(neg) >= MIN_CELLS_PER_SAMPLE) {
      oT <- sum(nT[neg]); oN <- sum(nN[neg])
      prm <- draw_sums(cbind(nT, nN), pool, sum(is_focal))
      lor_obs <- log_or(fT, fN, oT, oN)
      lor_null <- log_or(prm[, 1], prm[, 2], sum(nT[pool]) - prm[, 1], sum(nN[pool]) - prm[, 2])
      row <- cbind(row, data.frame(
        n_focal_negative = length(neg), negative_links_target = oT, negative_links_total = oT + oN,
        negative_frac_links_target = oT / max(oT + oN, 1),
        logOR_vs_negative = lor_obs,
        logOR_null_lo = quantile(lor_null, 0.025, names = FALSE),
        logOR_null_hi = quantile(lor_null, 0.975, names = FALSE),
        p_vs_negative_two_sided = p_two(lor_obs, lor_null)))
    }
    res[[paste(s, q)]] <- row
  }
}

per_sample <- bind_rows(res) %>%
  group_by(quad_id) %>%
  mutate(padj_vs_random = p.adjust(p_vs_random_two_sided, "fdr"),
         padj_vs_negative = if ("p_vs_negative_two_sided" %in% names(.)) p.adjust(p_vs_negative_two_sided, "fdr") else NA) %>%
  ungroup() %>%
  left_join(QUADS %>% select(quad_id, focal_display, target_display), by = "quad_id")
write.csv(per_sample, file.path(OUTPUT_BASE, "marker_colocalization_per_sample.csv"), row.names = FALSE)

# =============================================================================
# 4. DKO vs WT per quadruplet: sample-level GLMMs, BH across quadruplets
# =============================================================================
quad_df <- bind_rows(lapply(seq_len(nrow(QUADS)), function(q) {
  r <- QUADS[q, ]
  d <- per_sample %>% filter(quad_id == r$quad_id)
  dko <- d$condition == TEST_CONDITION
  out <- data.frame(quad_id = r$quad_id, focal = r$focal, ligand = r$ligand, target = r$target,
                    receptor = r$receptor, focal_display = r$focal_display, target_display = r$target_display,
                    samples_used = paste(d$sample, collapse = ","),
                    n_samples_WT = sum(!dko), n_samples_DKO = sum(dko),
                    mean_log2_enrich_WT = mean(d$log2_enrich_vs_random[!dko]),
                    mean_log2_enrich_DKO = mean(d$log2_enrich_vs_random[dko]))
  g1 <- if (sum(dko) >= 2 && sum(!dko) >= 2)
    glmm_vs_random(d$sample, d$condition, d$focal_links_target, d$focal_links_total, d$random_frac_links_target)
    else c(est = NA, se = NA, p_lrt = NA, singular = NA)
  ok2 <- "logOR_vs_negative" %in% names(d) && sum(!is.na(d$logOR_vs_negative[dko])) >= 2 &&
    sum(!is.na(d$logOR_vs_negative[!dko])) >= 2
  d2 <- if (ok2) d[!is.na(d$logOR_vs_negative), ] else NULL
  g2 <- if (ok2) glmm_vs_negative(d2$sample, d2$condition, d2$focal_links_target, d2$focal_links_total,
                                  d2$negative_links_target, d2$negative_links_total)
    else c(est = NA, se = NA, p_lrt = NA, singular = NA)
  cbind(out, data.frame(
    GLMM_vs_random_log_odds_DKO_vs_WT = g1[["est"]], GLMM_vs_random_se = g1[["se"]],
    GLMM_vs_random_P = g1[["p_lrt"]], GLMM_vs_random_singular = as.logical(g1[["singular"]]),
    mean_logOR_vs_negative_WT = if (ok2) mean(d2$logOR_vs_negative[d2$condition != TEST_CONDITION]) else NA,
    mean_logOR_vs_negative_DKO = if (ok2) mean(d2$logOR_vs_negative[d2$condition == TEST_CONDITION]) else NA,
    GLMM_vs_negative_log_odds_DKO_vs_WT = g2[["est"]], GLMM_vs_negative_se = g2[["se"]],
    GLMM_vs_negative_P = g2[["p_lrt"]], GLMM_vs_negative_singular = as.logical(g2[["singular"]])))
})) %>%
  mutate(GLMM_vs_random_P_adj_BH = p.adjust(GLMM_vs_random_P, "BH"), .after = GLMM_vs_random_P) %>%
  mutate(GLMM_vs_negative_P_adj_BH = p.adjust(GLMM_vs_negative_P, "BH"), .after = GLMM_vs_negative_P)
write.csv(quad_df, file.path(OUTPUT_BASE, "marker_colocalization_DKOvsWT.csv"), row.names = FALSE)
cat("\n== Marker-based colocalization, DKO vs WT (sample-level GLMMs, BH across quadruplets) ==\n")
print(quad_df %>% select(quad_id, n_samples_WT, n_samples_DKO, mean_log2_enrich_WT, mean_log2_enrich_DKO,
                         GLMM_vs_random_P, GLMM_vs_random_P_adj_BH, GLMM_vs_negative_P,
                         GLMM_vs_negative_P_adj_BH), digits = 3)

# =============================================================================
# 5. Plots per quadruplet
# =============================================================================
for (q in seq_len(nrow(QUADS))) {
  r <- QUADS[q, ]
  d <- per_sample %>% filter(quad_id == r$quad_id) %>%
    mutate(sample = factor(sample, levels = samples),
           condition = factor(condition, levels = c(REFERENCE_CONDITION, TEST_CONDITION)))
  if (nrow(d) == 0) next
  pr <- quad_df %>% filter(quad_id == r$quad_id)
  out_dir <- file.path(OUTPUT_BASE, r$dir_name)
  dir.create(out_dir, showWarnings = FALSE)
  write.csv(d, file.path(out_dir, "per_sample.csv"), row.names = FALSE)
  pair_title <- sprintf("%s – %s", r$focal_display, r$target_display)

  save_pdf_png(plot_per_sample(
    d %>% transmute(sample, condition, y = log2_enrich_vs_random, lo = log2_null_lo, hi = log2_null_hi,
                    padj = padj_vs_random, pct_focal = 100 * focal_frac_links_target,
                    pct_ref = 100 * random_frac_links_target),
    paste(pair_title, "vs random cells"), "log2 enrichment vs random cells"),
    file.path(out_dir, "per_sample_vs_random"), width = 5, height = 3.5)
  save_pdf_png(plot_condition(d %>% mutate(y = log2_enrich_vs_random), pr$GLMM_vs_random_P_adj_BH,
                              pair_title, "Colocalization\n(log2 observed/expected)"),
               file.path(out_dir, "condition_DKOvsWT_vs_random"), width = 1.9, height = 2.1)

  if ("logOR_vs_negative" %in% names(d) && any(!is.na(d$logOR_vs_negative))) {
    dn <- d %>% filter(!is.na(logOR_vs_negative))
    neg_name <- paste0(BASE_GROUPS[[r$focal]]$display, " ", gsub("|", "/", r$ligand, fixed = TRUE), "-")
    save_pdf_png(plot_per_sample(
      dn %>% transmute(sample, condition, y = logOR_vs_negative / log(2), lo = logOR_null_lo / log(2),
                       hi = logOR_null_hi / log(2), padj = padj_vs_negative,
                       pct_focal = 100 * focal_frac_links_target, pct_ref = 100 * negative_frac_links_target),
      paste(pair_title, "vs", neg_name), paste("log2 odds ratio vs", neg_name)),
      file.path(out_dir, "per_sample_vs_negative"), width = 5, height = 3.5)
    save_pdf_png(plot_condition(dn %>% mutate(y = logOR_vs_negative / log(2)), pr$GLMM_vs_negative_P_adj_BH,
                                paste0(pair_title, "\nvs ", neg_name), paste0("log2 odds ratio\nvs ", neg_name)),
                 file.path(out_dir, "condition_DKOvsWT_vs_negative"), width = 1.9, height = 2.3)
  }
}

writeLines(capture.output(sessionInfo()), file.path(OUTPUT_BASE, "sessionInfo.txt"))
cat("\nOutputs saved to:", OUTPUT_BASE, "\nDone.\n")
