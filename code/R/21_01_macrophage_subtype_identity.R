# 21_01_macrophage_subtype_identity.R
# What are the three Tier1 macrophage subtypes (Cxcl16+, Arg1+, Mrc1+; labels
# from the upstream annotation in DKO_Tier1.h5ad)? Compared with each other and
# with the three dendritic cell types (Ccr7+ DC, cDC1, pDC) on the 680-gene
# panel. Working hypotheses: Mrc1+ = resident / M2-like, Arg1+ = hypoxic,
# Cxcl16+ = monocyte-derived.
#   1. QC per type, before cell QC: panel counts and genes per cell,
#      segmentation confidence, cell area (per-sample medians).
#   Cells failing QC (total_counts < MIN_TOTAL_COUNTS or n_genes <
#   MIN_GENES_DETECTED) are dropped from here on.
#   2. Marker dot plot of curated programs (drawn after 6): only program genes
#      that are pseudobulk DESeq2 markers of a type (5); genes not on the panel
#      are dropped. Plus a macrophage-only dot plot of program genes that
#      mark a subtype by any test (pairwise or vs-rest FindMarkers, DESeq2).
#   3. Program scores per sample: pseudobulk (sample x cell type) log2 CPM,
#      z-scored per gene across all pseudobulk profiles, averaged over the
#      program genes, without the label-defining genes (LABEL_GENES).
#   4. Similarity: Pearson correlation between the cell types' mean pseudobulk
#      profiles, centered per gene across the types.
#   5. Pseudobulk DESeq2 among the three macrophage subtypes, and among the
#      three DC types, design ~ sample + type (paired within sample), all pairwise
#      contrasts; a marker of a type is up vs both others of its group (FDR <
#      FDR_THRESHOLD in both).
#   6. Cell-level marker files: Seurat FindMarkers (Wilcoxon) for every pair of
#      macrophage subtypes and every pair of DC types, all panel genes. Cells
#      are treated as independent, so P values are far smaller than the
#      sample-level DESeq2 ones; use them to rank genes. Also each type vs
#      the other types of its group (FindAllMarkers, macrophages and DCs apart).
#   7. Hypothesis check: the resident/M2, hypoxia and monocyte-derived genes in
#      the outcomes of 3, 5 and 6, gene by gene.
#   8. Phagocytosis module score (Seurat AddModuleScore, label genes left out)
#      per macrophage, mapped in every sample for each subtype.
# Cxcl16, Arg1 and Mrc1 define the subtype labels, so their own differences are
# circular.
#
# Read-only on existing RDS files.
# Outputs -> output/R/21_macrophage_subtypes

library(Seurat)
library(Matrix)
library(DESeq2)
library(ggplot2)
library(ggrepel)
library(dplyr)
library(tidyr)
library(scattermore)

# Source centralized parameters (defines PROJECT_DIR and all shared constants)
source("./code/R/00_parameters.R")

OUTPUT_DIR <- file.path(PROJECT_DIR, "output", "R", "21_macrophage_subtypes")
dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

# Source shared color palette and helpers
source(file.path(PROJECT_DIR, "code", "R", "00_color_palette.R"))
source(file.path(PROJECT_DIR, "code", "R", "00_utils.R"))

# =============================================================================
# Parameters
# =============================================================================
SEED          <- 42
MAC_TYPES     <- c("Macrophage (Cxcl16+)", "Macrophage (Arg1+)", "Macrophage (Mrc1+)")
MAC_KEY       <- c("Macrophage (Cxcl16+)" = "Cxcl16", "Macrophage (Arg1+)" = "Arg1",
                   "Macrophage (Mrc1+)" = "Mrc1")       # syntactic names for DESeq2
DC_TYPES_USE  <- c("DC (Ccr7+)", "cDC1", "pDC")
LABEL_GENES   <- c("Cxcl16", "Arg1", "Mrc1")             # define the subtype labels
N_TOP_MARKERS <- 12                                     # per subtype, in the marker heatmap
FM_PADJ       <- 0.05                                   # FindMarkers: significant if p_val_adj < FM_PADJ
FM_LFC        <- 0.25                                   #   and |avg_log2FC| > FM_LFC
MAC_COLORS    <- c("Macrophage (Cxcl16+)" = "#D55E00", "Macrophage (Arg1+)" = "#0072B2",
                   "Macrophage (Mrc1+)" = "#009E73")

# Hypotheses: subtype -> program expected to be highest in it
HYPOTHESES <- c("Macrophage (Mrc1+)" = "resident_M2", "Macrophage (Arg1+)" = "hypoxia",
                "Macrophage (Cxcl16+)" = "monocyte_derived")

# Curated programs (mouse); only panel genes are used
PROGRAMS <- list(
  pan_myeloid      = c("Csf1r", "Itgam", "Fcer1g", "C5ar1", "C3ar1", "Cx3cr1", "Fcgr3", "Tlr2", "Tlr4", "Tlr13"),
  monocyte_derived = c("Ccr2", "Sell", "Ccr1", "Fcgr4", "Itgal"),
  resident_M2      = c("Mrc1", "Cd163", "Lyve1", "F13a1", "Pf4", "Siglec1", "Igf1", "Ccl24", "Ccl8", "Ccl12"),
  hypoxia          = c("Arg1", "Vegfa", "Hif1a", "Egln3", "Egln1", "Hmox1", "Mmp9", "Arg2"),
  # phagocytic receptors (Fc, complement, scavenger / lectin) and their kinase;
  # the panel lacks Mertk, Cd36, C1q, Trem2, Cd68 and the lysosomal genes
  phagocytosis     = c("Fcgr3", "Fcgr4", "Fcer1g", "Syk", "Itgam", "Itgb2", "Itgax", "Cd163", "Siglec1",
                       "Cd93", "Mrc1"),
  inflammatory     = c("Il1b", "Tnf", "Cxcl1", "Cxcl2", "Cxcl3", "Ccl3", "Ccl4", "Ptgs2", "Nlrp3", "Il1a",
                       "Ccl2", "Ccl7", "Il6"),
  IFN_response     = c("Cxcl9", "Cxcl10", "Cxcl11", "Ifit1", "Ifit3", "Rsad2", "Irf7", "Gbp3", "Gbp5",
                       "Usp18", "Oas3", "Zbp1", "Ifi44", "Psmb9", "Irf1", "Ubd", "Nos2"),
  regulatory       = c("Il10", "Tgfb1", "Cd274", "Pdcd1lg2", "Ido1"),
  antigen_present  = c("Ciita", "Cd40", "Cd80", "Itgax", "Flt3"),
  mregDC           = c("Ccr7", "Fscn1", "Ccl22", "Ccl17", "Il12b", "Ebi3", "Il15", "Il15ra"),
  cDC1             = c("Xcr1", "Clec9a", "Itgae"),
  cDC2             = c("Clec10a", "Irf4"),
  pDC              = c("Siglech", "Ccr9"),
  proliferation    = c("Mki67", "Top2a"),
  Cxcl16_axis      = c("Cxcl16", "Cxcr6")
)
MODULE_CTRL <- 20    # AddModuleScore control genes per bin (the 680-gene panel has ~28 genes per bin)

# =============================================================================
# 1. Load data (read-only)
# =============================================================================
TYPES <- c(MAC_TYPES, DC_TYPES_USE)
seu <- readRDS(file.path(PROJECT_DIR, "output", "R", "DKO_banksy_merged.rds"))
meta <- seu@meta.data
meta$condition <- gsub("^KO$", TEST_CONDITION, meta$condition)
meta$condition <- factor(meta$condition, levels = c(REFERENCE_CONDITION, TEST_CONDITION))
meta$sample <- factor(meta$sample, levels = intersect(names(SAMPLE_COLORS), unique(meta$sample)))
xy <- Embeddings(seu, "spatial")
in_types <- meta$Tier1_celltype %in% TYPES
counts_all <- GetAssayData(seu, assay = "RNA", layer = "counts")[, in_types]
rm(seu); invisible(gc())

cm_all <- meta[in_types, ]
cm_all$celltype <- factor(as.character(cm_all$Tier1_celltype), levels = TYPES)
cat("\nCells per sample and type (before QC):\n")
print(table(cm_all$celltype, cm_all$sample))

prog_missing <- lapply(PROGRAMS, setdiff, rownames(counts_all))
PROGRAMS <- Filter(length, lapply(PROGRAMS, intersect, rownames(counts_all)))
if (any(lengths(prog_missing) > 0)) {
  cat("\nProgram genes not on the panel (dropped):\n")
  for (p in names(prog_missing)[lengths(prog_missing) > 0]) cat(sprintf("  %-16s %s\n", p, paste(prog_missing[[p]], collapse = " ")))
}
PROGRAMS_SCORE <- lapply(PROGRAMS, setdiff, LABEL_GENES)     # used for scores (no label genes)

writeLines(c(sprintf("21_01 macrophage subtype identity, run %s", format(Sys.time())),
             sprintf("%-14s = %s", c("MAC_TYPES", "DC_TYPES_USE", "LABEL_GENES", "MIN_TOTAL_COUNTS",
                                     "MIN_GENES_DETECTED", "FDR_THRESHOLD", "FM_PADJ", "FM_LFC", "MODULE_CTRL"),
                     c(paste(MAC_TYPES, collapse = "; "), paste(DC_TYPES_USE, collapse = "; "),
                       paste(LABEL_GENES, collapse = ", "), MIN_TOTAL_COUNTS, MIN_GENES_DETECTED,
                       FDR_THRESHOLD, FM_PADJ, FM_LFC, MODULE_CTRL)),
             "", "PROGRAMS (panel genes; label genes are left out of the scores):",
             sprintf("  %-16s %s", names(PROGRAMS), sapply(PROGRAMS, paste, collapse = " "))),
           file.path(OUTPUT_DIR, "run_parameters.txt"))

# =============================================================================
# 2. QC per type (all cells, per-sample medians), then cell QC
# =============================================================================
QC_VARS <- c(n_counts_panel = "Panel counts per cell", n_genes_panel = "Panel genes per cell",
             avg_confidence = "Segmentation confidence", area = "Cell area")
cm_all$n_counts_panel <- colSums(counts_all)
cm_all$n_genes_panel <- colSums(counts_all > 0)
qc <- cm_all %>%
  group_by(sample, condition, celltype) %>%
  summarise(n_cells = n(), across(all_of(names(QC_VARS)), ~ median(.x, na.rm = TRUE)), .groups = "drop")
write.csv(qc, file.path(OUTPUT_DIR, "qc_per_sample_celltype.csv"), row.names = FALSE)
p_qc <- qc %>%
  pivot_longer(all_of(names(QC_VARS)), names_to = "metric") %>%
  mutate(metric = factor(QC_VARS[metric], levels = QC_VARS)) %>%
  ggplot(aes(x = celltype, y = value, color = condition)) +
  geom_point(position = position_jitter(width = 0.15, height = 0, seed = 1), size = 2) +
  facet_wrap(~ metric, scales = "free_y", nrow = 1) +
  scale_color_manual(values = CONDITION_COLORS) +
  labs(title = "Cell QC by type, before cell QC (one point per sample = median over cells)",
       x = NULL, y = NULL, color = NULL) +
  theme_publication() + theme(axis.text.x = element_text(angle = 45, hjust = 1))
save_pdf_png(p_qc, file.path(OUTPUT_DIR, "qc_per_celltype"), width = 12, height = 4.5)

qc_pass <- cm_all$total_counts >= MIN_TOTAL_COUNTS & cm_all$n_genes_by_counts >= MIN_GENES_DETECTED
cat(sprintf("\nCell QC (total_counts >= %d, n_genes >= %d): %d of %d cells kept\n",
            MIN_TOTAL_COUNTS, MIN_GENES_DETECTED, sum(qc_pass), length(qc_pass)))
counts <- counts_all[, qc_pass]
cm <- cm_all[qc_pass, ]
rm(counts_all); invisible(gc())
lib <- colSums(counts)
print(table(cm$celltype, cm$sample))

# Cell x type indicator, for per-type sums
G <- sparseMatrix(i = seq_len(ncol(counts)), j = as.integer(cm$celltype), x = 1,
                  dims = c(ncol(counts), length(TYPES)), dimnames = list(NULL, TYPES))
n_type <- colSums(G)
detected <- counts; detected@x[] <- 1
pct_type <- as.matrix(detected %*% G) / rep(n_type, each = nrow(counts))     # genes x types
Xn_all <- counts %*% Diagonal(x = 1e4 / pmax(lib, 1))                         # log1p(CP10k), all genes
Xn_all@x <- log1p(Xn_all@x)
dimnames(Xn_all) <- dimnames(counts)
mean_type <- as.matrix(Xn_all %*% G) / rep(n_type, each = nrow(counts))     # genes x types

# Dot plot data: mean (z across `types`) and % detected for a named gene list
dot_data <- function(gene_sets, types) {
  bind_rows(lapply(names(gene_sets), function(p) {
    g <- gene_sets[[p]]
    data.frame(program = p, gene = rep(g, times = length(types)), celltype = rep(types, each = length(g)),
               mean_expr = as.vector(mean_type[g, types, drop = FALSE]),
               pct = as.vector(pct_type[g, types, drop = FALSE]))
  })) %>%
    group_by(program, gene) %>%
    mutate(scaled = as.vector(scale(mean_expr))) %>% ungroup() %>%
    mutate(scaled = pmax(pmin(ifelse(is.finite(scaled), scaled, 0), 2.5), -2.5),
           program = factor(program, levels = names(gene_sets)),
           celltype = factor(celltype, levels = rev(types)),
           gene_id = factor(paste(program, gene), levels = unique(paste(program, gene))))
}
dot_plot <- function(d, title) {
  ggplot(d, aes(x = gene_id, y = celltype)) +
    geom_point(aes(size = 100 * pct, color = scaled)) +
    facet_grid(. ~ program, scales = "free_x", space = "free_x") +
    scale_x_discrete(labels = function(x) sub("^\\S+ ", "", x)) +
    scale_size_area(max_size = 4, name = "% cells\ndetected") +
    scale_color_gradient2(low = "#2166AC", mid = "grey90", high = "#B2182B", name = "Mean expr.\n(z across types)") +
    labs(title = title,
         subtitle = "Expression = mean log1p(counts per 10k), z-scored per gene across the cell types shown; dot size = % of cells with >= 1 count",
         x = NULL, y = NULL) +
    theme_publication(base_size = 9) +
    theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 7),
          strip.text.x = element_text(angle = 90, hjust = 0, size = 7),
          panel.spacing.x = unit(2, "pt"))
}

# =============================================================================
# 4. Pseudobulk (sample x cell type) and program scores
# =============================================================================
grp <- factor(paste(cm$sample, cm$celltype, sep = "__"))
P <- sparseMatrix(i = seq_along(grp), j = as.integer(grp), x = 1, dims = c(length(grp), nlevels(grp)))
pb <- as.matrix(counts %*% P)
colnames(pb) <- levels(grp)
pb_meta <- data.frame(group = levels(grp), sample = sub("__.*$", "", levels(grp)),
                      celltype = sub("^.*__", "", levels(grp)), n_cells = colSums(P), row.names = levels(grp))
pb_meta <- pb_meta[pb_meta$n_cells >= MIN_CELLS_PER_SAMPLE, ]
pb <- pb[, pb_meta$group]
pb_meta$condition <- ifelse(pb_meta$sample %in% WT_SAMPLES, REFERENCE_CONDITION, TEST_CONDITION)
logcpm <- log2(t(t(pb) / colSums(pb)) * 1e6 + 1)
write.csv(pb_meta, file.path(OUTPUT_DIR, "pseudobulk_groups.csv"), row.names = FALSE)

zr <- t(scale(t(logcpm)))                                    # per gene across pseudobulk profiles
prog_score <- sapply(Filter(length, PROGRAMS_SCORE), function(g) colMeans(zr[g, , drop = FALSE], na.rm = TRUE))
score_df <- cbind(pb_meta, prog_score) %>%
  pivot_longer(all_of(colnames(prog_score)), names_to = "program", values_to = "score") %>%
  mutate(program = factor(program, levels = names(PROGRAMS)),
         celltype = factor(celltype, levels = TYPES),
         condition = factor(condition, levels = c(REFERENCE_CONDITION, TEST_CONDITION)))
write.csv(score_df, file.path(OUTPUT_DIR, "program_scores_per_sample.csv"), row.names = FALSE)

score_mean <- score_df %>% group_by(celltype, program) %>% summarise(score = mean(score), .groups = "drop")
p_sh <- ggplot(score_mean, aes(x = program, y = factor(celltype, levels = rev(TYPES)), fill = score)) +
  geom_tile(color = "white") +
  geom_text(aes(label = sprintf("%.1f", score)), size = 2.6) +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", name = "Program\nscore") +
  labs(title = "Program scores (mean over samples)",
       subtitle = paste("Score = mean over program genes (label genes left out) of pseudobulk log2 CPM",
                        "z-scored across all sample x cell type profiles"),
       x = NULL, y = NULL) +
  theme_publication(base_size = 9) + theme(axis.text.x = element_text(angle = 45, hjust = 1))
save_pdf_png(p_sh, file.path(OUTPUT_DIR, "program_scores_heatmap"), width = 10, height = 4)

p_sp <- ggplot(score_df, aes(x = celltype, y = score)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey60") +
  stat_summary(fun = mean, geom = "crossbar", width = 0.5, linewidth = 0.3, color = "black") +
  geom_point(aes(color = condition), position = position_jitter(width = 0.15, height = 0, seed = 1), size = 1.4) +
  facet_wrap(~ program, scales = "free_y", ncol = 5) +
  scale_color_manual(values = CONDITION_COLORS) +
  labs(title = "Program scores per sample (one point per sample)", x = NULL, y = "Program score", color = NULL) +
  theme_publication(base_size = 9) + theme(axis.text.x = element_text(angle = 60, hjust = 1, size = 7))
save_pdf_png(p_sp, file.path(OUTPUT_DIR, "program_scores_per_sample"), width = 14, height = 9)

# =============================================================================
# 5. Similarity between cell types
# =============================================================================
mean_lc <- sapply(TYPES, function(t) rowMeans(logcpm[, pb_meta$celltype == t, drop = FALSE]))
sim_genes <- rownames(mean_lc)[apply(mean_lc, 1, max) > 2]
centered <- mean_lc[sim_genes, ] - rowMeans(mean_lc[sim_genes, ])
sim <- cor(centered)
write.csv(sim, file.path(OUTPUT_DIR, "celltype_similarity.csv"))
sim_df <- as.data.frame(as.table(sim)) %>%
  setNames(c("a", "b", "r")) %>%
  mutate(a = factor(a, levels = TYPES), b = factor(b, levels = rev(TYPES)))
p_sim <- ggplot(sim_df, aes(x = a, y = b, fill = r)) +
  geom_tile(color = "white") +
  geom_text(aes(label = sprintf("%.2f", r)), size = 3) +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", limits = c(-1, 1), name = "Pearson r") +
  labs(title = "Similarity of mean pseudobulk profiles",
       subtitle = sprintf("%d genes (max mean log2 CPM > 2), centered per gene across the %d types",
                          length(sim_genes), length(TYPES)), x = NULL, y = NULL) +
  theme_publication(base_size = 9) + theme(axis.text.x = element_text(angle = 45, hjust = 1))
save_pdf_png(p_sim, file.path(OUTPUT_DIR, "celltype_similarity"), width = 6, height = 5)

# =============================================================================
# 6. Macrophage subtype and DC type markers: pseudobulk DESeq2
# =============================================================================
# Pseudobulk DESeq2 among `types` (names of `keys` = cell types, values =
# syntactic names), design ~ sample + type (paired: every type in every sample),
# all pairwise contrasts. Marker of a type = up vs both other types (FDR <
# FDR_THRESHOLD in both); lfc_<key> = the smaller of its two log2FCs.
subtype_deseq <- function(keys) {
  types <- names(keys)
  md <- pb_meta[pb_meta$celltype %in% types, ]
  md$sub <- factor(keys[md$celltype], levels = keys)
  md$sample <- factor(md$sample)
  stopifnot(all(table(md$sample) == length(types)))   # paired design
  dds <- DESeqDataSetFromMatrix(round(pb[, md$group]), colData = md, design = ~ sample + sub)
  dds <- dds[rowSums(counts(dds) >= MIN_COUNTS_PER_SAMPLE) >= MIN_SAMPLES_EXPRESSED, ]
  dds <- DESeq(dds, quiet = TRUE)
  out <- data.frame(gene = rownames(dds))
  for (pr in combn(unname(keys), 2, simplify = FALSE)) {
    r <- results(dds, contrast = c("sub", pr))
    cn <- paste(pr, collapse = "_vs_")
    out[[paste0("log2FC_", cn)]] <- r$log2FoldChange
    out[[paste0("padj_", cn)]] <- ifelse(is.na(r$padj), 1, r$padj)
  }
  for (t in types) out[[paste0("pct_", keys[[t]])]] <- pct_type[out$gene, t]
  vs <- function(a, b) {   # log2FC and padj of a vs b, whichever way the contrast was run
    cn <- paste0(a, "_vs_", b)
    if (paste0("log2FC_", cn) %in% names(out)) list(l = out[[paste0("log2FC_", cn)]], p = out[[paste0("padj_", cn)]])
    else list(l = -out[[paste0("log2FC_", b, "_vs_", a)]], p = out[[paste0("padj_", b, "_vs_", a)]])
  }
  out$marker_of <- ""
  for (k in keys) {
    oth <- lapply(setdiff(keys, k), function(b) vs(k, b))
    out[[paste0("lfc_", k)]] <- do.call(pmin, lapply(oth, `[[`, "l"))
    up_all <- Reduce(`&`, lapply(oth, function(x) x$p < FDR_THRESHOLD & x$l > 0))
    out$marker_of[up_all] <- k
  }
  out$label_gene <- out$gene %in% LABEL_GENES
  cat(sprintf("\nPseudobulk DESeq2 markers, %s (up vs both others, FDR < %g): %s\n",
              paste(types, collapse = " / "), FDR_THRESHOLD,
              paste(sprintf("%s %d", keys, sapply(keys, function(k) sum(out$marker_of == k))), collapse = ", ")))
  for (k in keys) {
    top <- out[out$marker_of == k, ]; top <- head(top[order(-top[[paste0("lfc_", k)]]), ], 20)
    cat(sprintf("  %s: %s\n", k, paste(sprintf("%s (%.1f)", top$gene, top[[paste0("lfc_", k)]]), collapse = ", ")))
  }
  out[order(-out[[paste0("lfc_", keys[[1]])]]), ]
}

DC_KEY <- c("DC (Ccr7+)" = "Ccr7DC", "cDC1" = "cDC1", "pDC" = "pDC")
de    <- subtype_deseq(MAC_KEY)
de_dc <- subtype_deseq(DC_KEY)
write.csv(de, file.path(OUTPUT_DIR, "macrophage_subtype_DESeq2.csv"), row.names = FALSE)
write.csv(de_dc, file.path(OUTPUT_DIR, "dendritic_subtype_DESeq2.csv"), row.names = FALSE)
mac_meta <- pb_meta[pb_meta$celltype %in% MAC_TYPES, ]
mac_meta$sub <- factor(MAC_KEY[mac_meta$celltype], levels = MAC_KEY)

# Top markers per subtype, per sample (z-scored log2 CPM across macrophage profiles)
top_markers <- bind_rows(lapply(MAC_KEY, function(k) {
  de %>% filter(marker_of == k) %>% arrange(desc(.data[[paste0("lfc_", k)]])) %>%
    head(N_TOP_MARKERS) %>% transmute(gene, marker_of = k)
}))
if (nrow(top_markers) > 0) {
  hm <- t(scale(t(logcpm[top_markers$gene, mac_meta$group, drop = FALSE])))
  hm_df <- as.data.frame(as.table(hm)) %>% setNames(c("gene", "group", "z")) %>%
    left_join(mac_meta %>% select(group, sample, sub), by = "group") %>%
    left_join(top_markers %>% distinct(gene, .keep_all = TRUE), by = "gene") %>%
    mutate(gene = factor(gene, levels = rev(unique(top_markers$gene))),
           sample = factor(sample, levels = names(SAMPLE_COLORS)),
           marker_of = factor(paste0(marker_of, "+ markers"), levels = paste0(MAC_KEY, "+ markers")),
           sub = factor(paste0(sub, "+"), levels = paste0(MAC_KEY, "+")))
  p_hm <- ggplot(hm_df, aes(x = sample, y = gene, fill = pmax(pmin(z, 2.5), -2.5))) +
    geom_tile() +
    facet_grid(marker_of ~ sub, scales = "free_y", space = "free_y") +
    scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", name = "z (log2 CPM)") +
    labs(title = "Top subtype markers per sample (pseudobulk DESeq2)", x = NULL, y = NULL) +
    theme_publication(base_size = 9) + theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5))
  save_pdf_png(p_hm, file.path(OUTPUT_DIR, "subtype_markers_heatmap"), width = 8, height = 1.5 + 0.16 * nrow(top_markers))
}

# =============================================================================
# 7. Cell-level marker files: Seurat FindMarkers for every pair of types
# =============================================================================
obj <- CreateSeuratObject(counts = counts, meta.data = cm[, c("sample", "condition", "celltype")])
obj <- NormalizeData(obj, verbose = FALSE)
Idents(obj) <- "celltype"
pairwise_markers <- function(types) {
  bind_rows(lapply(combn(types, 2, simplify = FALSE), function(pr) {
    fm <- FindMarkers(obj, ident.1 = pr[1], ident.2 = pr[2], test.use = "wilcox",
                      logfc.threshold = 0, min.pct = 0, verbose = FALSE)
    data.frame(ident.1 = pr[1], ident.2 = pr[2], gene = rownames(fm), fm, row.names = NULL) %>%
      mutate(significant = p_val_adj < FM_PADJ & abs(avg_log2FC) > FM_LFC,
             higher_in = ifelse(avg_log2FC > 0, ident.1, ident.2),
             label_gene = gene %in% LABEL_GENES) %>%
      arrange(desc(significant), desc(abs(avg_log2FC)))
  }))
}
fm_mac <- pairwise_markers(MAC_TYPES)
fm_dc  <- pairwise_markers(DC_TYPES_USE)
write.csv(fm_mac, file.path(OUTPUT_DIR, "macrophage_pairwise_FindMarkers.csv"), row.names = FALSE)
write.csv(fm_dc,  file.path(OUTPUT_DIR, "dendritic_pairwise_FindMarkers.csv"), row.names = FALSE)
for (fm in list(fm_mac, fm_dc)) {
  cat("\nFindMarkers (Wilcoxon; significant = p_val_adj <", FM_PADJ, "and |avg_log2FC| >", FM_LFC, "):\n")
  for (k in unique(paste(fm$ident.1, "vs", fm$ident.2))) {
    d <- fm[paste(fm$ident.1, "vs", fm$ident.2) == k & fm$significant, ]
    up <- head(d$gene[d$avg_log2FC > 0], 10); dn <- head(d$gene[d$avg_log2FC < 0], 10)
    cat(sprintf("  %s: %d higher in 1st (%s), %d higher in 2nd (%s)\n", k, sum(d$avg_log2FC > 0),
                paste(up, collapse = " "), sum(d$avg_log2FC < 0), paste(dn, collapse = " ")))
  }
}

# Each type vs the other types of its group (macrophages, DCs)
vs_rest_markers <- function(types) {
  FindAllMarkers(subset(obj, idents = types), test.use = "wilcox", logfc.threshold = 0, min.pct = 0,
                 only.pos = FALSE, verbose = FALSE) %>%
    mutate(significant = p_val_adj < FM_PADJ & abs(avg_log2FC) > FM_LFC,
           label_gene = gene %in% LABEL_GENES) %>%
    arrange(cluster, desc(significant), desc(avg_log2FC))
}
fm_rest_mac <- vs_rest_markers(MAC_TYPES)
fm_rest_dc  <- vs_rest_markers(DC_TYPES_USE)
write.csv(fm_rest_mac, file.path(OUTPUT_DIR, "macrophage_vs_rest_FindAllMarkers.csv"), row.names = FALSE)
write.csv(fm_rest_dc,  file.path(OUTPUT_DIR, "dendritic_vs_rest_FindAllMarkers.csv"), row.names = FALSE)

# =============================================================================
# 7b. Marker dot plot: program genes that are pseudobulk DESeq2 markers of a
#     type (up vs both other macrophage subtypes, or both other DC types)
# =============================================================================
de_hits <- bind_rows(
  de    %>% filter(marker_of != "") %>% transmute(gene, marker_of = names(MAC_KEY)[match(marker_of, MAC_KEY)]),
  de_dc %>% filter(marker_of != "") %>% transmute(gene, marker_of = names(DC_KEY)[match(marker_of, DC_KEY)])) %>%
  group_by(gene) %>% summarise(n_comparisons = n(), de_in = paste(marker_of, collapse = "; "))
PROGRAMS_DE <- Filter(length, lapply(PROGRAMS, intersect, de_hits$gene))
cat(sprintf("\nDot plot: %d of %d program genes are pseudobulk DESeq2 markers of a type; dropped: %s\n",
            length(unique(unlist(PROGRAMS_DE))), length(unique(unlist(PROGRAMS))),
            paste(setdiff(unique(unlist(PROGRAMS)), de_hits$gene), collapse = " ")))
dot_df <- dot_data(PROGRAMS_DE, TYPES) %>% left_join(de_hits, by = "gene")
write.csv(dot_df %>% select(program, gene, celltype, mean_expr, pct, scaled, marker_of = de_in),
          file.path(OUTPUT_DIR, "marker_dotplot_values.csv"), row.names = FALSE)
save_pdf_png(dot_plot(dot_df, "Marker programs: macrophage subtypes vs dendritic cells (subtype markers only)") +
               labs(caption = sprintf(paste("Genes up in one type vs both others of its group (macrophages or DCs),",
                                            "pseudobulk DESeq2 ~ sample + type, FDR < %g in both"), FDR_THRESHOLD)),
             file.path(OUTPUT_DIR, "marker_dotplot"), width = 4 + 0.15 * nlevels(dot_df$gene_id), height = 4.2)

# Macrophage-only dot plot: program genes that mark a macrophage subtype by at
# least one test: higher in it in a pairwise FindMarkers comparison, a pseudobulk
# DESeq2 marker, or up vs the other macrophages (FindAllMarkers)
mac_hits <- bind_rows(
  fm_mac %>% filter(significant) %>% transmute(gene, celltype = higher_in, test = "pairwise"),
  de %>% filter(marker_of != "") %>% transmute(gene, celltype = names(MAC_KEY)[match(marker_of, MAC_KEY)], test = "DESeq2"),
  fm_rest_mac %>% filter(significant, avg_log2FC > 0) %>% transmute(gene, celltype = as.character(cluster), test = "vs_rest")) %>%
  distinct() %>%
  group_by(gene) %>%
  summarise(marker_of = paste(sort(unique(MAC_KEY[celltype])), collapse = ", "),
            tests = paste(sort(unique(test)), collapse = ", "),
            in_DESeq2 = any(test == "DESeq2"), .groups = "drop")
PROGRAMS_MAC <- Filter(length, lapply(PROGRAMS, intersect, mac_hits$gene))
cat(sprintf("\nMacrophage dot plot: %d of %d program genes mark a subtype by >= 1 test (%d by DESeq2); dropped: %s\n",
            length(unique(unlist(PROGRAMS_MAC))), length(unique(unlist(PROGRAMS))),
            sum(unique(unlist(PROGRAMS_MAC)) %in% mac_hits$gene[mac_hits$in_DESeq2]),
            paste(setdiff(unique(unlist(PROGRAMS)), mac_hits$gene), collapse = " ")))
mac_dot <- dot_data(PROGRAMS_MAC, MAC_TYPES) %>% left_join(mac_hits, by = "gene")
write.csv(mac_dot %>% select(program, gene, celltype, mean_expr, pct, scaled, marker_of, tests),
          file.path(OUTPUT_DIR, "marker_dotplot_macrophages_values.csv"), row.names = FALSE)
save_pdf_png(dot_plot(mac_dot, "Marker programs across macrophage subtypes") +
               labs(caption = sprintf(paste("Genes marking a subtype by >= 1 test: pairwise FindMarkers or vs other",
                                            "macrophages (FindAllMarkers; p_val_adj < %g, |avg_log2FC| > %g),",
                                            "or pseudobulk DESeq2 (up vs both, FDR < %g)"), FM_PADJ, FM_LFC, FDR_THRESHOLD)),
             file.path(OUTPUT_DIR, "marker_dotplot_macrophages"),
             width = 4 + 0.15 * nlevels(mac_dot$gene_id), height = 3)

# =============================================================================
# 8. Hypothesis check: resident/M2 (Mrc1+), hypoxia (Arg1+), monocyte-derived (Cxcl16+)
# =============================================================================
fm_wide <- fm_mac %>%
  mutate(contrast = paste0(MAC_KEY[ident.1], "_vs_", MAC_KEY[ident.2])) %>%
  select(contrast, gene, avg_log2FC, p_val_adj) %>%
  pivot_wider(names_from = contrast, values_from = c(avg_log2FC, p_val_adj), names_glue = "FM_{.value}_{contrast}")
hyp <- bind_rows(lapply(names(HYPOTHESES), function(t) {
  data.frame(hypothesis = HYPOTHESES[[t]], predicted_type = t, gene = PROGRAMS[[HYPOTHESES[[t]]]])
})) %>%
  mutate(label_gene = gene %in% LABEL_GENES,
         highest_type = MAC_TYPES[apply(mean_type[gene, MAC_TYPES, drop = FALSE], 1, which.max)],
         highest_in_predicted = highest_type == predicted_type) %>%
  bind_cols(setNames(as.data.frame(mean_type[.$gene, MAC_TYPES]), paste0("mean_log1pCP10k_", MAC_KEY)),
            setNames(as.data.frame(100 * pct_type[.$gene, MAC_TYPES]), paste0("pct_detected_", MAC_KEY))) %>%
  left_join(fm_wide, by = "gene") %>%
  left_join(de %>% select(gene, starts_with("log2FC_"), starts_with("padj_"), DESeq2_marker_of = marker_of)
                %>% rename_with(~ paste0("DESeq2_", .x), c(starts_with("log2FC_"), starts_with("padj_"))),
            by = "gene")
write.csv(hyp, file.path(OUTPUT_DIR, "hypothesis_marker_check.csv"), row.names = FALSE)
cat("\nHypothesis check: genes highest in the predicted subtype (label genes excluded):\n")
print(hyp %>% filter(!label_gene) %>% group_by(hypothesis, predicted_type) %>%
        summarise(n_genes = n(), n_highest_in_predicted = sum(highest_in_predicted),
                  genes_highest = paste(gene[highest_in_predicted], collapse = " "),
                  genes_not = paste(sprintf("%s(%s)", gene[!highest_in_predicted], MAC_KEY[highest_type[!highest_in_predicted]]),
                                    collapse = " "), .groups = "drop"), width = 200)
hyp_scores <- score_df %>% filter(program %in% HYPOTHESES, celltype %in% MAC_TYPES) %>%
  group_by(program, celltype) %>%
  summarise(mean_score = mean(score), n_samples_highest = NA_integer_, .groups = "drop")
hyp_scores$n_samples_highest <- mapply(function(p, t) {
  d <- score_df %>% filter(program == p, celltype %in% MAC_TYPES)
  sum(sapply(split(d, d$sample), function(x) as.character(x$celltype[which.max(x$score)]) == t))
}, as.character(hyp_scores$program), as.character(hyp_scores$celltype))
write.csv(hyp_scores, file.path(OUTPUT_DIR, "hypothesis_program_scores.csv"), row.names = FALSE)
cat("\nHypothesis program scores (pseudobulk; n_samples_highest = samples where the type scores highest):\n")
print(as.data.frame(hyp_scores), digits = 2)

hyp_dot <- dot_data(lapply(setNames(HYPOTHESES, HYPOTHESES), function(p) PROGRAMS[[p]]), MAC_TYPES)
save_pdf_png(dot_plot(hyp_dot, "Hypothesis markers across macrophage subtypes"),
             file.path(OUTPUT_DIR, "hypothesis_markers_dotplot"),
             width = 3.5 + 0.18 * nlevels(hyp_dot$gene_id), height = 2.8)

# =============================================================================
# 9. Phagocytosis module score, mapped per subtype and sample
# =============================================================================
PHAGO_GENES <- PROGRAMS_SCORE$phagocytosis
mac <- subset(obj, idents = MAC_TYPES)
set.seed(SEED)
mac <- AddModuleScore(mac, features = list(PHAGO_GENES), name = "phago", ctrl = MODULE_CTRL, seed = SEED)
phago <- data.frame(cell = colnames(mac), sample = mac$sample, condition = mac$condition,
                    celltype = factor(as.character(mac$celltype), levels = MAC_TYPES),
                    x = xy[colnames(mac), 1], y = xy[colnames(mac), 2], phagocytosis_score = mac$phago1)
write.csv(phago, file.path(OUTPUT_DIR, "phagocytosis_score_per_cell.csv"), row.names = FALSE)
phago_sum <- phago %>% group_by(sample, condition, celltype) %>%
  summarise(n_cells = n(), mean_score = mean(phagocytosis_score), median_score = median(phagocytosis_score),
            .groups = "drop")
write.csv(phago_sum, file.path(OUTPUT_DIR, "phagocytosis_score_per_sample.csv"), row.names = FALSE)
cat(sprintf("\nPhagocytosis score genes (%d): %s\n", length(PHAGO_GENES), paste(PHAGO_GENES, collapse = " ")))
print(phago_sum %>% group_by(celltype) %>% summarise(mean_of_sample_means = mean(mean_score),
                                                     min = min(mean_score), max = max(mean_score)))

# Maps: rows = subtypes, columns = samples; other cells grey on black
max_span <- max(tapply(xy[, 1], meta$sample, function(v) diff(range(v))),
                tapply(xy[, 2], meta$sample, function(v) diff(range(v))))
half_span <- max_span / 2 * 1.02
bg <- data.frame(x = xy[, 1], y = xy[, 2], sample = meta$sample)
bg_all <- bind_rows(lapply(MAC_TYPES, function(t) mutate(bg, celltype = t))) %>%
  mutate(celltype = factor(celltype, levels = MAC_TYPES))
lims <- quantile(phago$phagocytosis_score, c(0.02, 0.98))
p_map <- ggplot() +
  geom_scattermore(data = bg_all, aes(x, y), color = "grey28", pointsize = 0.6, pixels = c(700, 700)) +
  geom_scattermore(data = phago[order(phago$phagocytosis_score), ], aes(x, y, color = phagocytosis_score),
                   pointsize = 1.6, pixels = c(700, 700)) +
  facet_grid(celltype ~ sample, switch = "y") +
  scale_color_viridis_c(option = "plasma", begin = 0.15, limits = lims, oob = scales::squish,
                        name = "Phagocytosis\nscore") +
  coord_fixed(xlim = c(-half_span, half_span), ylim = c(-half_span, half_span), expand = FALSE) +
  labs(title = "Phagocytosis module score by macrophage subtype",
       subtitle = sprintf("Seurat module score, %s; other cells grey; colors clipped at the 2nd-98th percentile",
                          paste(PHAGO_GENES, collapse = " "))) +
  theme_void(base_size = 9) +
  theme(plot.background = element_rect(fill = "black", colour = NA),
        panel.background = element_rect(fill = "black", colour = NA),
        text = element_text(colour = "white"),
        strip.text = element_text(colour = "white", size = 8, margin = margin(2, 2, 2, 2)),
        strip.text.y.left = element_text(angle = 90),
        legend.text = element_text(colour = "white"),
        plot.title = element_text(face = "bold"), plot.subtitle = element_text(size = 7),
        plot.margin = margin(6, 6, 6, 6), panel.spacing = unit(2, "pt"))
save_pdf_png(p_map, file.path(OUTPUT_DIR, "phagocytosis_score_spatial"), width = 13, height = 6.3)

writeLines(capture.output(sessionInfo()), file.path(OUTPUT_DIR, "sessionInfo.txt"))
cat("\nOutputs saved to:", OUTPUT_DIR, "\nDone.\n")
