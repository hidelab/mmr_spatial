# 20_05_paired_tumor_proximity.R
# Are focal cells that have a partner cell nearby closer to tumor than focal
# cells without one, beyond what being next to that partner does for any cell?
# E.g. are CD8+ T C2 cells with a Cxcl16+ macrophage in their neighborhood
# closer to tumor than C2 cells without one, and does that change in DKO?
#
# Same per-sample neighbor graph and cell labels as 20_01 (Delaunay
# triangulation, 2 hops, edges <= 100 um; Tier1 cell types with QC-pass CD8+ T
# split into the 03_01 res 0.5 subtypes). Combinations (focal, partner, target)
# are hard-coded in COMBOS, one per line.
#
# Per sample and combination:
#   paired    a cell with >= 1 partner cell among its graph neighbors
#   tumor proximity = fraction of a cell group's graph links that reach the
#             target (tumor), as in 20_01; second readout: mean 15_04 tumor
#             proximity score (local tumor fraction) of the group's cells
#   pairing effect (focal) = log odds ratio of a tumor link, paired vs unpaired
#             focal cells: log[(kP+.5)/(LP-kP+.5)] - log[(kU+.5)/(LU-kU+.5)]
#             (k = links to tumor, L = all links)
#   reference = all other cells of the sample (not focal, partner or target);
#             their pairing effect is what being next to the partner does for
#             any cell (partner cells themselves sit where they sit)
#   excess    = focal pairing effect - mean pairing effect of N_PERM random
#             sets of reference cells of the focal group's size (each set split
#             by its own paired status); two-sided empirical P from that null,
#             BH across the samples of a combination
# DKO vs WT (the 7 samples are the replicates; binomial GLMMs on link counts,
# likelihood-ratio tests, BH across COMBOS per test):
#   pairing     focal cells only, rows = sample x paired:
#               cbind(k, L - k) ~ paired * condition + (1 | sample) + (1 | sample:paired)
#               paired_effect      LRT of paired (model without the interaction)
#               paired_x_condition LRT of the paired:condition interaction
#   excess      focal and reference cells, rows = sample x group x paired:
#               cbind(k, L - k) ~ paired * group * condition + (1 | sample) +
#               (1 | sample:group) + (1 | sample:group:paired)
#               excess_effect      LRT of paired:group (models without condition
#                                  interactions with it)
#               excess_x_condition LRT of the paired:group:condition interaction
# Few paired focal cells in some sgNT samples make the per-sample estimates noisy
# and the GLMMs may be singular (flagged); counts are in the per-sample table.
#
# Read-only on existing RDS files.
# Outputs -> output/R/20_05_paired_tumor_proximity/

library(Seurat)
library(Matrix)
library(ggplot2)
library(patchwork)
library(dplyr)
library(lme4)

source("./code/R/00_parameters.R")
source(file.path(PROJECT_DIR, "code", "R", "00_color_palette.R"))
source(file.path(PROJECT_DIR, "code", "R", "00_utils.R"))

OUT_DIR <- file.path(PROJECT_DIR, "output", "R", "20_05_paired_tumor_proximity")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

# =============================================================================
# Parameters
# =============================================================================
SEED              <- 42
DELAUNAY_HOPS     <- 2           # as 20_01's primary graph
RADIUS            <- 100         # max Delaunay edge length (microns)
N_PERM            <- 2000        # random reference sets per sample and combination
TCELL_ASSIGN_CSV  <- file.path(PROJECT_DIR, "output", "R", "03_t_cell_clusters",
                               "tcell_cluster_assignments.csv")   # from 03_01
TCELL_CLUSTER_COL <- "tcell_clust_res.0.5"
SCORE_CSV         <- file.path(PROJECT_DIR, "output", "R", "15_tumor_trajectory_working",
                               "spatial_tumor_score_field_data.csv")   # 15_04
TCELL_TYPE        <- "CD8+ T"

# Cell groups (labels: Tier1 cell types or CD8T_C<k> subtypes), as in 20_01
GROUPS <- list(
  CD8T_C2           = list(labels = "CD8T_C2",              display = "CD8+ T C2"),
  Ccr7_DC           = list(labels = "DC (Ccr7+)",           display = "Ccr7+ DC"),
  Cxcl16_macrophage = list(labels = "Macrophage (Cxcl16+)", display = "Cxcl16+ macrophage"),
  Tumor             = list(labels = "Tumor",                display = "tumor")
)

# Combinations, one per line: focal cells split by whether a partner cell is
# among their neighbors; proximity measured to the target
COMBOS <- tibble::tribble(
  ~focal,     ~partner,            ~target,
  "CD8T_C2",  "Ccr7_DC",           "Tumor",
  "CD8T_C2",  "Cxcl16_macrophage", "Tumor"
)
COMBOS$combo <- paste(COMBOS$focal, COMBOS$partner, COMBOS$target, sep = "__")
stopifnot(all(unlist(COMBOS[, c("focal", "partner", "target")]) %in% names(GROUPS)))
disp <- function(g) unname(vapply(g, function(x) GROUPS[[x]]$display, ""))

writeLines(c(sprintf("20_05 paired tumor proximity, run %s", format(Sys.time())),
             sprintf("%-18s = %s", c("SEED", "DELAUNAY_HOPS", "RADIUS", "N_PERM", "TCELL_CLUSTER_COL"),
                     c(SEED, DELAUNAY_HOPS, RADIUS, N_PERM, TCELL_CLUSTER_COL)),
             "", "COMBOS (focal | partner | target):",
             sprintf("  %s | %s | %s", COMBOS$focal, COMBOS$partner, COMBOS$target)),
           file.path(OUT_DIR, "run_parameters.txt"))

# =============================================================================
# 1. Data and cell labels
# =============================================================================
seu <- readRDS(file.path(PROJECT_DIR, "output", "R", "DKO_banksy_merged.rds"))
meta <- seu@meta.data[, c("sample", "condition", "Tier1_celltype")]
meta$condition <- factor(gsub("^KO$", TEST_CONDITION, meta$condition),
                         levels = c(REFERENCE_CONDITION, TEST_CONDITION))
meta$sample <- factor(meta$sample, levels = intersect(names(SAMPLE_COLORS), unique(meta$sample)))
xy <- Embeddings(seu, "spatial")
rm(seu); invisible(gc())

tc <- read.csv(TCELL_ASSIGN_CSV, stringsAsFactors = FALSE, check.names = FALSE)
meta$label <- as.character(meta$Tier1_celltype)
meta$label[meta$label == TCELL_TYPE] <- "CD8T_lowQC"
meta[tc$cell, "label"] <- paste0("CD8T_C", tc[[TCELL_CLUSTER_COL]])
member <- sapply(GROUPS, function(g) meta$label %in% g$labels)
stopifnot(all(colSums(member) > 0))

score <- data.table::fread(SCORE_CSV, select = c("cell_id", "tumor_score"), data.table = FALSE)
meta$tumor_score <- score$tumor_score[match(rownames(meta), score$cell_id)]
cat(sprintf("Tumor proximity score matched for %.1f%% of cells\n", 100 * mean(!is.na(meta$tumor_score))))

cat("\nCells per sample and group:\n")
print(rowsum(member + 0, meta$sample))

# =============================================================================
# 2. Helpers
# =============================================================================
# Delaunay graph, edges <= RADIUS, expanded to DELAUNAY_HOPS (as 20_01)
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

# Log odds ratio of a tumor link, paired vs unpaired (k = tumor links, L = links)
lor <- function(kP, LP, kU, LU) log((kP + 0.5) / (LP - kP + 0.5)) - log((kU + 0.5) / (LU - kU + 0.5))
p_two <- function(obs, null) {
  null <- null[is.finite(null)]
  min(1, 2 * min((1 + sum(null >= obs)) / (1 + length(null)), (1 + sum(null <= obs)) / (1 + length(null))))
}

# Binomial GLMM likelihood-ratio test of model f1 against f0; returns the
# coefficient `term` of f1
lrt <- function(f1, f0, data, term) {
  ctrl <- glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5))
  m1 <- tryCatch(glmer(f1, data = data, family = binomial, control = ctrl), error = function(e) NULL)
  m0 <- tryCatch(glmer(f0, data = data, family = binomial, control = ctrl), error = function(e) NULL)
  if (is.null(m1) || is.null(m0) || !term %in% names(fixef(m1)))
    return(c(est = NA, se = NA, p = NA, singular = NA))
  c(est = unname(fixef(m1)[term]), se = unname(sqrt(diag(vcov(m1)))[term == names(fixef(m1))]),
    p = anova(m0, m1)$`Pr(>Chisq)`[2], singular = as.numeric(isSingular(m1)))
}

# =============================================================================
# 3. Per-sample statistics
# =============================================================================
samples <- levels(meta$sample)
per_sample <- list(); glmm_rows <- list()

for (si in seq_along(samples)) {
  s <- samples[si]
  set.seed(SEED + si)
  idx <- which(meta$sample == s)
  cond_s <- as.character(meta$condition[idx[1]])
  mem <- member[idx, , drop = FALSE]
  A <- build_graph(xy[idx, ])
  deg <- rowSums(A)
  sc <- meta$tumor_score[idx]
  cat(sprintf("\n--- %s: %d cells, mean degree %.1f ---\n", s, length(idx), mean(deg)))

  for (k in seq_len(nrow(COMBOS))) {
    cb <- COMBOS[k, ]
    is_f <- mem[, cb$focal]; is_p <- mem[, cb$partner]; is_t <- mem[, cb$target]
    nT <- as.vector(A %*% as.numeric(is_t))           # links to the target, per cell
    paired <- as.vector(A %*% as.numeric(is_p)) > 0   # >= 1 partner among the neighbors
    F_cells <- which(is_f)
    R_cells <- which(!is_f & !is_p & !is_t)

    # Link counts per group x paired status
    agg <- function(cells, pr) c(n = sum(paired[cells] == pr), k = sum(nT[cells][paired[cells] == pr]),
                                 L = sum(deg[cells][paired[cells] == pr]),
                                 score = mean(sc[cells][paired[cells] == pr], na.rm = TRUE))
    fP <- agg(F_cells, TRUE); fU <- agg(F_cells, FALSE)
    rP <- agg(R_cells, TRUE); rU <- agg(R_cells, FALSE)
    lor_f <- if (fP[["n"]] > 0 && fU[["n"]] > 0) lor(fP[["k"]], fP[["L"]], fU[["k"]], fU[["L"]]) else NA

    # Null: random reference sets of the focal group's size, split by their own
    # paired status
    X <- cbind(nT * paired, deg * paired, nT * !paired, deg * !paired, paired)
    null <- t(vapply(seq_len(N_PERM), function(b) {
      v <- colSums(X[R_cells[sample.int(length(R_cells), length(F_cells))], , drop = FALSE])
      c(lor = if (v[5] > 0 && v[5] < length(F_cells)) lor(v[1], v[2], v[3], v[4]) else NA)
    }, numeric(1)))
    null <- as.vector(null)
    null_mean <- mean(null, na.rm = TRUE)

    per_sample[[length(per_sample) + 1]] <- data.frame(
      combo = cb$combo, focal = cb$focal, partner = cb$partner, target = cb$target,
      sample = s, condition = cond_s,
      n_focal = length(F_cells), n_focal_paired = fP[["n"]], n_focal_unpaired = fU[["n"]],
      pct_focal_paired = 100 * fP[["n"]] / length(F_cells),
      focal_paired_frac_links_target = fP[["k"]] / fP[["L"]],
      focal_unpaired_frac_links_target = fU[["k"]] / fU[["L"]],
      focal_paired_mean_tumor_score = fP[["score"]], focal_unpaired_mean_tumor_score = fU[["score"]],
      n_reference = length(R_cells), pct_reference_paired = 100 * rP[["n"]] / length(R_cells),
      reference_paired_frac_links_target = rP[["k"]] / rP[["L"]],
      reference_unpaired_frac_links_target = rU[["k"]] / rU[["L"]],
      focal_pairing_log_odds = lor_f,
      reference_pairing_log_odds_null_mean = null_mean,
      excess_log_odds = lor_f - null_mean,
      excess_null_lo = quantile(null, 0.025, na.rm = TRUE, names = FALSE) - null_mean,
      excess_null_hi = quantile(null, 0.975, na.rm = TRUE, names = FALSE) - null_mean,
      p_excess_two_sided = if (is.na(lor_f)) NA else p_two(lor_f, null))

    glmm_rows[[length(glmm_rows) + 1]] <- data.frame(
      combo = cb$combo, sample = s, condition = cond_s,
      group = rep(c("focal", "reference"), each = 2), paired = rep(c("yes", "no"), 2),
      k = c(fP[["k"]], fU[["k"]], rP[["k"]], rU[["k"]]),
      L = c(fP[["L"]], fU[["L"]], rP[["L"]], rU[["L"]]))

    cat(sprintf("  %-40s focal %4d (%3d paired)  tumor-link frac paired %.3f / unpaired %.3f  excess logOR %.2f\n",
                cb$combo, length(F_cells), fP[["n"]], fP[["k"]] / fP[["L"]], fU[["k"]] / fU[["L"]],
                lor_f - null_mean))
  }
}
per_sample <- bind_rows(per_sample) %>%
  group_by(combo) %>% mutate(padj_excess = p.adjust(p_excess_two_sided, method = "BH")) %>% ungroup()
glmm_df <- bind_rows(glmm_rows)
write.csv(per_sample, file.path(OUT_DIR, "per_sample_paired_tumor_proximity.csv"), row.names = FALSE)
write.csv(glmm_df, file.path(OUT_DIR, "glmm_input_link_counts.csv"), row.names = FALSE)

# =============================================================================
# 4. DKO vs WT: binomial GLMMs per combination, BH across COMBOS per test
# =============================================================================
glmm_res <- bind_rows(lapply(COMBOS$combo, function(cb) {
  d <- glmm_df[glmm_df$combo == cb, ]
  d$o <- d$L - d$k
  d$condition <- factor(d$condition, levels = c(REFERENCE_CONDITION, TEST_CONDITION))
  d$paired <- factor(d$paired, levels = c("no", "yes"))
  d$group <- factor(d$group, levels = c("reference", "focal"))
  df <- d[d$group == "focal" & d$L > 0, ]
  pe  <- lrt(cbind(k, o) ~ paired + condition + (1 | sample) + (1 | sample:paired),
             cbind(k, o) ~ condition + (1 | sample) + (1 | sample:paired), df, "pairedyes")
  pxc <- lrt(cbind(k, o) ~ paired * condition + (1 | sample) + (1 | sample:paired),
             cbind(k, o) ~ paired + condition + (1 | sample) + (1 | sample:paired), df,
             paste0("pairedyes:condition", TEST_CONDITION))
  re <- "(1 | sample) + (1 | sample:group) + (1 | sample:group:paired)"
  ee  <- lrt(as.formula(paste("cbind(k, o) ~ paired * group + condition +", re)),
             as.formula(paste("cbind(k, o) ~ paired + group + condition +", re)), d, "pairedyes:groupfocal")
  exc <- lrt(as.formula(paste("cbind(k, o) ~ paired * group * condition +", re)),
             as.formula(paste("cbind(k, o) ~ paired * group + paired * condition + group * condition +", re)),
             d, paste0("pairedyes:groupfocal:condition", TEST_CONDITION))
  ps <- per_sample[per_sample$combo == cb, ]
  data.frame(combo = cb,
             test = c("paired_effect", "paired_x_condition", "excess_effect", "excess_x_condition"),
             description = c("focal cells: paired vs unpaired, log odds of a tumor link (both conditions)",
                             "focal cells: change of the paired effect in DKO vs WT",
                             "paired effect of focal cells beyond that of reference cells (both conditions)",
                             "change of that excess in DKO vs WT"),
             estimate_log_odds = c(pe[["est"]], pxc[["est"]], ee[["est"]], exc[["est"]]),
             se = c(pe[["se"]], pxc[["se"]], ee[["se"]], exc[["se"]]),
             P_LRT = c(pe[["p"]], pxc[["p"]], ee[["p"]], exc[["p"]]),
             singular = c(pe[["singular"]], pxc[["singular"]], ee[["singular"]], exc[["singular"]]),
             mean_focal_pairing_log_odds_WT = mean(ps$focal_pairing_log_odds[ps$condition == REFERENCE_CONDITION], na.rm = TRUE),
             mean_focal_pairing_log_odds_DKO = mean(ps$focal_pairing_log_odds[ps$condition == TEST_CONDITION], na.rm = TRUE),
             mean_excess_log_odds_WT = mean(ps$excess_log_odds[ps$condition == REFERENCE_CONDITION], na.rm = TRUE),
             mean_excess_log_odds_DKO = mean(ps$excess_log_odds[ps$condition == TEST_CONDITION], na.rm = TRUE),
             n_focal_paired_WT = sum(ps$n_focal_paired[ps$condition == REFERENCE_CONDITION]),
             n_focal_paired_DKO = sum(ps$n_focal_paired[ps$condition == TEST_CONDITION]))
})) %>% group_by(test) %>% mutate(P_adj_BH = p.adjust(P_LRT, method = "BH"),
                                  n_comparisons_BH = n()) %>% ungroup()
write.csv(glmm_res, file.path(OUT_DIR, "DKOvsWT_paired_tumor_proximity_glmm.csv"), row.names = FALSE)
cat("\nDKO vs WT (GLMM, LRT; BH across combinations per test):\n")
print(as.data.frame(glmm_res[, c("combo", "test", "estimate_log_odds", "se", "P_LRT", "P_adj_BH", "singular")]),
      row.names = FALSE, digits = 3)

# =============================================================================
# 5. Plots per combination
# =============================================================================
theme_fig <- function() {
  theme_classic(base_size = 7, base_family = "Arial") +
    theme(axis.line = element_line(linewidth = 0.25), axis.ticks = element_line(linewidth = 0.25),
          axis.text = element_text(size = 6, colour = "black"), axis.title = element_text(size = 7),
          plot.title = element_text(size = 7, hjust = 0.5), legend.text = element_text(size = 6),
          legend.title = element_text(size = 6), strip.background = element_blank(),
          strip.text = element_text(size = 7))
}
sig <- function(p) ifelse(is.na(p), "", ifelse(p < 0.001, "***", ifelse(p < 0.01, "**", ifelse(p < 0.05, "*", ""))))
dispS <- function(x) sub(paste0("^", REFERENCE_CONDITION), "sgNT", x)
p_lab <- function(p) if (is.na(p)) "P = NA" else sprintf("P = %s", formatC(p, digits = 2, format = "g"))

for (cb in COMBOS$combo) {
  c_row <- COMBOS[COMBOS$combo == cb, ]
  ps <- per_sample[per_sample$combo == cb, ]
  ps$sample <- factor(ps$sample, levels = samples)
  gr <- glmm_res[glmm_res$combo == cb, ]
  title <- sprintf("%s with / without %s nearby: proximity to %s", disp(c_row$focal), disp(c_row$partner),
                   disp(c_row$target))

  # (a) tumor-link fraction, paired vs unpaired focal cells, per sample
  la <- bind_rows(
    data.frame(sample = ps$sample, condition = ps$condition, status = "unpaired",
               y = 100 * ps$focal_unpaired_frac_links_target, n = ps$n_focal_unpaired),
    data.frame(sample = ps$sample, condition = ps$condition, status = "paired",
               y = 100 * ps$focal_paired_frac_links_target, n = ps$n_focal_paired))
  la$status <- factor(la$status, levels = c("unpaired", "paired"))
  la$condition <- factor(la$condition, levels = c(REFERENCE_CONDITION, TEST_CONDITION))
  pa <- ggplot(la, aes(status, y, group = sample, colour = condition)) +
    geom_line(linewidth = 0.3) + geom_point(aes(size = n)) +
    facet_wrap(~ condition, labeller = as_labeller(dispS)) +
    scale_colour_manual(values = CONDITION_COLORS, guide = "none") +
    scale_size_area(max_size = 2.5, name = "Cells") +
    labs(x = sprintf("%s nearby", disp(c_row$partner)), y = sprintf("%s links to %s (%%)", disp(c_row$focal), disp(c_row$target)),
         title = sprintf("Paired vs unpaired %s\npaired effect %s; x condition %s", disp(c_row$focal),
                         p_lab(gr$P_LRT[gr$test == "paired_effect"]), p_lab(gr$P_LRT[gr$test == "paired_x_condition"]))) +
    scale_x_discrete(labels = c(unpaired = "no", paired = "yes")) +
    theme_fig()

  # (b) excess pairing effect over reference cells, per sample (95% null range)
  pb <- ggplot(ps, aes(sample, excess_log_odds)) +
    geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.25, colour = "grey60") +
    geom_errorbar(aes(ymin = excess_null_lo, ymax = excess_null_hi), width = 0.3, linewidth = 0.25, colour = "grey65") +
    geom_point(aes(fill = condition), shape = 21, size = 1.8, stroke = 0.25) +
    geom_text(aes(label = sig(padj_excess), vjust = ifelse(excess_log_odds > 0, -0.6, 1.6)), size = 7 / .pt) +
    geom_text(aes(y = -Inf, label = n_focal_paired), vjust = -0.4, size = 5 / .pt, colour = "grey40") +
    scale_fill_manual(values = CONDITION_COLORS, guide = "none") +
    scale_x_discrete(labels = dispS) +
    scale_y_continuous(expand = expansion(mult = c(0.2, 0.1))) +
    labs(x = NULL, y = "Excess pairing effect\n(log odds, focal - reference)",
         title = sprintf("Excess over reference cells (numbers = paired %s)\noverall %s; x condition %s",
                         disp(c_row$focal), p_lab(gr$P_LRT[gr$test == "excess_effect"]),
                         p_lab(gr$P_LRT[gr$test == "excess_x_condition"]))) +
    theme_fig() + theme(axis.text.x = element_text(angle = 45, hjust = 1))

  p <- (pa | pb) + plot_layout(widths = c(1, 1.2)) +
    plot_annotation(title = title, theme = theme(plot.title = element_text(size = 8, family = "Arial")))
  ggsave(file.path(OUT_DIR, paste0(cb, ".pdf")), p, width = 7, height = 3, device = cairo_pdf)
  ggsave(file.path(OUT_DIR, paste0(cb, ".png")), p, width = 7, height = 3, dpi = 300)
}

writeLines(capture.output(sessionInfo()), file.path(OUT_DIR, "sessionInfo.txt"))
cat("\nOutputs saved to:", OUT_DIR, "\nDone.\n")
