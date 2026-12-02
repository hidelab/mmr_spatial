# 22_01_highTumorDE.R
# DKO vs WT differential expression within Tier1 cell types, restricted to
# tumor-proximal cells: cells whose tumor score (15_04 heat-diffusion local tumor
# fraction, 0-1) is above TUMOR_SCORE_MIN. Otherwise the same pipeline as
# 04_00_DEG_DESeq_tier1.R: cell QC -> pseudobulk (sum of raw counts per sample x
# cell type) -> DESeq2 per cell type (~ condition, Wald test, BH).
#
# Inputs:  output/R/DKO_banksy_merged.rds (read-only; raw RNA counts + metadata)
#          output/R/15_tumor_trajectory_working/spatial_tumor_score_field_data.csv
# Outputs: output/R/22_highTumor_DEG/

library(Seurat)
library(DESeq2)
library(ggplot2)
library(ggrepel)
library(pheatmap)
library(dplyr)
library(tidyr)
library(patchwork)

# =============================================================================
# Parameters
# =============================================================================
source("./code/R/00_parameters.R")
source(file.path(PROJECT_DIR, "code", "R", "00_color_palette.R"))

TUMOR_SCORE_MIN <- 0.2   # keep cells with tumor_score > this
SCORE_CSV <- file.path(PROJECT_DIR, "output", "R", "15_tumor_trajectory_working",
                       "spatial_tumor_score_field_data.csv")
MERGED_RDS <- file.path(PROJECT_DIR, "output", "R", "DKO_banksy_merged.rds")
OUTPUT_DIR <- file.path(PROJECT_DIR, "output", "R", "22_highTumor_DEG")
dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

label_up   <- paste("Up in", TEST_CONDITION)
label_down <- paste("Down in", TEST_CONDITION)
sig_colors <- setNames(c("#D73027", "#4575B4", "grey60"), c(label_up, label_down, "NS"))
safe_name  <- function(x) gsub("[^A-Za-z0-9_]", "_", x)

# =============================================================================
# 1. Load counts, metadata and tumor scores
# =============================================================================
seu <- readRDS(MERGED_RDS)
counts_all <- GetAssayData(seu, assay = "RNA", layer = "counts")
meta <- seu@meta.data
rm(seu); invisible(gc())

meta$condition <- factor(gsub("^KO$", TEST_CONDITION, meta$condition),
                         levels = c(REFERENCE_CONDITION, TEST_CONDITION))
meta$sample <- factor(meta$sample, levels = intersect(names(SAMPLE_COLORS), unique(meta$sample)))
meta$Tier1_celltype <- factor(meta$Tier1_celltype,
                              levels = intersect(TIER1_ORDER, unique(meta$Tier1_celltype)))

score <- read.csv(SCORE_CSV, stringsAsFactors = FALSE)
stopifnot(setequal(score$cell_id, rownames(meta)))
meta$tumor_score <- score$tumor_score[match(rownames(meta), score$cell_id)]

# =============================================================================
# 2. Select tumor-proximal, QC-pass cells
# =============================================================================
is_prox <- meta$tumor_score > TUMOR_SCORE_MIN
is_qc   <- meta$total_counts >= MIN_TOTAL_COUNTS & meta$n_genes_by_counts >= MIN_GENES_DETECTED
keep    <- is_prox & is_qc
cat(sprintf("Cells: %d total; %d with tumor score > %.2f; %d of those pass QC (total_counts >= %d, n_genes >= %d)\n",
            nrow(meta), sum(is_prox), TUMOR_SCORE_MIN, sum(keep), MIN_TOTAL_COUNTS, MIN_GENES_DETECTED))

cells <- rownames(meta)[keep]
meta_k <- meta[cells, ]
counts_mat <- counts_all[, cells]
rm(counts_all); invisible(gc())

# Cells per sample x cell type in the proximal subset, and the share of each
# sample's cells of that type that are proximal
cell_report <- meta %>%
  filter(is_qc) %>%
  mutate(proximal = tumor_score > TUMOR_SCORE_MIN) %>%
  group_by(sample, condition, celltype = Tier1_celltype) %>%
  summarise(n_cells_QC = n(), n_cells_proximal = sum(proximal), .groups = "drop") %>%
  mutate(pct_proximal = round(100 * n_cells_proximal / n_cells_QC, 1),
         used_in_pseudobulk = n_cells_proximal >= MIN_CELLS_PER_SAMPLE)
write.csv(cell_report, file.path(OUTPUT_DIR, "proximal_cells_per_sample_celltype.csv"), row.names = FALSE)

p_cells <- ggplot(cell_report, aes(sample, celltype, fill = n_cells_proximal + 1)) +
  geom_tile(colour = "white") +
  geom_text(aes(label = n_cells_proximal, fontface = ifelse(used_in_pseudobulk, "bold", "plain")),
            size = 2.2) +
  scale_fill_viridis_c(option = "plasma", trans = "log10", name = "Cells + 1") +
  labs(title = sprintf("Tumor-proximal cells (score > %.2f) per sample", TUMOR_SCORE_MIN),
       subtitle = sprintf("bold = used (>= %d cells)", MIN_CELLS_PER_SAMPLE), x = NULL, y = NULL) +
  theme_publication() + theme(axis.text.x = element_text(angle = 45, hjust = 1))
ggsave(file.path(OUTPUT_DIR, "proximal_cells_per_sample_celltype.pdf"), p_cells, width = 8, height = 7)

# =============================================================================
# 3. Pseudobulk aggregation (sum of raw counts per sample x cell type)
# =============================================================================
pb_group <- paste(meta_k$sample, meta_k$Tier1_celltype, sep = "__")
group_n  <- table(pb_group)
groups   <- names(group_n)[group_n >= MIN_CELLS_PER_SAMPLE]
pb_mat <- sapply(groups, function(g) Matrix::rowSums(counts_mat[, pb_group == g, drop = FALSE]))

pb_meta <- data.frame(group = groups,
                      sample = sub("__.*$", "", groups),
                      celltype = sub("^.*?__", "", groups),
                      n_cells = as.numeric(group_n[groups]),
                      stringsAsFactors = FALSE, row.names = groups)
pb_meta$condition <- ifelse(pb_meta$sample %in% WT_SAMPLES, REFERENCE_CONDITION, TEST_CONDITION)
cat(sprintf("Pseudobulk matrix: %d genes x %d sample-celltype groups (>= %d cells)\n",
            nrow(pb_mat), ncol(pb_mat), MIN_CELLS_PER_SAMPLE))

pb_dir <- file.path(OUTPUT_DIR, "pseudobulk_profiles")
dir.create(pb_dir, showWarnings = FALSE)
for (ct in unique(pb_meta$celltype)) {
  g <- pb_meta$group[pb_meta$celltype == ct]
  out <- pb_mat[, g, drop = FALSE]; colnames(out) <- pb_meta[g, "sample"]
  write.csv(as.data.frame(out), file.path(pb_dir, paste0("pseudobulk_", safe_name(ct), ".csv")))
}

# =============================================================================
# 4. DESeq2 per cell type (same gene filters as 04_00)
# =============================================================================
all_results <- list(); summary_stats <- data.frame()
for (ct in intersect(levels(meta$Tier1_celltype), unique(pb_meta$celltype))) {
  cat(sprintf("\n--- %s ---\n", ct))
  ct_meta <- pb_meta[pb_meta$celltype == ct, ]
  ct_counts <- pb_mat[, ct_meta$group, drop = FALSE]
  n_wt <- sum(ct_meta$condition == REFERENCE_CONDITION); n_dko <- sum(ct_meta$condition == TEST_CONDITION)
  cat(sprintf("  Samples: %d %s (%s), %d %s (%s)\n",
              n_wt, REFERENCE_CONDITION, paste(ct_meta$sample[ct_meta$condition == REFERENCE_CONDITION], collapse = ","),
              n_dko, TEST_CONDITION, paste(ct_meta$sample[ct_meta$condition == TEST_CONDITION], collapse = ",")))
  if (n_wt < 2 || n_dko < 2) { cat("  SKIPPED: need at least 2 samples per condition.\n"); next }

  # Genes detected in >= MIN_GENE_EXPR_FRAC of this type's proximal cells ...
  ct_cells <- meta_k$Tier1_celltype == ct & paste(meta_k$sample, ct, sep = "__") %in% ct_meta$group
  det_frac <- Matrix::rowSums(counts_mat[, ct_cells, drop = FALSE] > 0) / sum(ct_cells)
  ct_counts <- ct_counts[det_frac >= MIN_GENE_EXPR_FRAC, , drop = FALSE]
  # ... and with >= MIN_COUNTS_PER_SAMPLE counts in >= MIN_SAMPLES_EXPRESSED samples
  ct_counts <- ct_counts[rowSums(ct_counts >= MIN_COUNTS_PER_SAMPLE) >= MIN_SAMPLES_EXPRESSED, , drop = FALSE]
  cat(sprintf("  Genes after filters: %d\n", nrow(ct_counts)))
  if (nrow(ct_counts) < 10) { cat("  SKIPPED: too few genes after filtering.\n"); next }

  ct_meta$condition <- factor(ct_meta$condition, levels = c(REFERENCE_CONDITION, TEST_CONDITION))
  dds <- DESeqDataSetFromMatrix(round(ct_counts), colData = ct_meta, design = ~ condition)
  dds <- tryCatch(DESeq(dds, quiet = TRUE), error = function(e) {
    cat(sprintf("  ERROR in DESeq: %s\n", conditionMessage(e))); NULL })
  if (is.null(dds)) next

  res_df <- as.data.frame(results(dds, contrast = c("condition", TEST_CONDITION, REFERENCE_CONDITION)))
  res_df$gene <- rownames(res_df); res_df$celltype <- ct
  res_df <- res_df[order(res_df$pvalue), ]
  res_df$significance <- "NS"
  res_df$significance[!is.na(res_df$padj) & res_df$padj < FDR_THRESHOLD &
                      res_df$log2FoldChange >  LFC_THRESHOLD] <- label_up
  res_df$significance[!is.na(res_df$padj) & res_df$padj < FDR_THRESHOLD &
                      res_df$log2FoldChange < -LFC_THRESHOLD] <- label_down
  all_results[[ct]] <- res_df

  n_up <- sum(res_df$significance == label_up); n_down <- sum(res_df$significance == label_down)
  cat(sprintf("  DEGs (FDR < %.2f, |LFC| > %.2f): %d up, %d down (of %d tested)\n",
              FDR_THRESHOLD, LFC_THRESHOLD, n_up, n_down, sum(!is.na(res_df$padj))))
  summary_stats <- rbind(summary_stats, data.frame(
    celltype = ct, n_samples_WT = n_wt, n_samples_DKO = n_dko,
    samples = paste(ct_meta$sample, collapse = ","),
    n_cells_WT = sum(ct_meta$n_cells[ct_meta$condition == REFERENCE_CONDITION]),
    n_cells_DKO = sum(ct_meta$n_cells[ct_meta$condition == TEST_CONDITION]),
    n_genes_tested = sum(!is.na(res_df$padj)), n_up_DKO = n_up, n_down_DKO = n_down))
}

# =============================================================================
# 5. Save results
# =============================================================================
combined_res <- bind_rows(all_results)
write.csv(combined_res, file.path(OUTPUT_DIR, "DEG_all_celltypes.csv"), row.names = FALSE)
write.csv(summary_stats, file.path(OUTPUT_DIR, "DEG_summary.csv"), row.names = FALSE)
ct_dir <- file.path(OUTPUT_DIR, "per_celltype"); dir.create(ct_dir, showWarnings = FALSE)
for (ct in names(all_results))
  write.csv(all_results[[ct]], file.path(ct_dir, paste0("DEG_", safe_name(ct), ".csv")), row.names = FALSE)
cat("\n== DEG summary (tumor-proximal cells) ==\n"); print(summary_stats)

# =============================================================================
# 6. Volcano and MA plots
# =============================================================================
volcano_dir <- file.path(OUTPUT_DIR, "volcano_plots"); dir.create(volcano_dir, showWarnings = FALSE)
ma_dir <- file.path(OUTPUT_DIR, "MA_plots"); dir.create(ma_dir, showWarnings = FALSE)
plot_list <- list()
for (ct in names(all_results)) {
  res_df <- all_results[[ct]]
  res_df <- res_df[!is.na(res_df$padj) & is.finite(res_df$padj), ]
  if (nrow(res_df) == 0) next
  top_genes <- res_df %>% filter(significance != "NS") %>% arrange(padj) %>% head(VOLCANO_TOP_N)

  p <- ggplot(res_df, aes(log2FoldChange, -log10(padj), color = significance)) +
    geom_point(alpha = 0.5, size = 0.8) +
    scale_color_manual(values = sig_colors) +
    geom_vline(xintercept = c(-LFC_THRESHOLD, LFC_THRESHOLD), linetype = "dashed", color = "grey40") +
    geom_hline(yintercept = -log10(FDR_THRESHOLD), linetype = "dashed", color = "grey40") +
    geom_text_repel(data = top_genes, aes(label = gene), size = 2.5, max.overlaps = 15, color = "black") +
    labs(title = paste(TEST_CONDITION, "vs", REFERENCE_CONDITION, "in tumor-proximal", ct),
         x = paste0("Log2 fold change (", TEST_CONDITION, " / ", REFERENCE_CONDITION, ")"),
         y = "-log10(adjusted p-value)", color = NULL) +
    theme_publication() + theme(legend.position = "bottom")
  plot_list[[ct]] <- p
  ggsave(file.path(volcano_dir, paste0("volcano_", safe_name(ct), ".pdf")), p, width = 4, height = 3)

  p_ma <- ggplot(res_df, aes(log10(baseMean + 1), log2FoldChange, color = significance)) +
    geom_point(alpha = 0.5, size = 0.8) +
    scale_color_manual(values = sig_colors) +
    geom_hline(yintercept = 0, color = "black") +
    geom_hline(yintercept = c(-LFC_THRESHOLD, LFC_THRESHOLD), linetype = "dashed", color = "grey40") +
    labs(title = paste("MA plot, tumor-proximal", ct), x = "log10(mean expression + 1)",
         y = "Log2 fold change", color = NULL) +
    theme_publication() + theme(legend.position = "bottom")
  ggsave(file.path(ma_dir, paste0("MA_", safe_name(ct), ".pdf")), p_ma, width = 7, height = 5)
}
if (length(plot_list) > 0)
  ggsave(file.path(volcano_dir, "volcano_all_cells.pdf"), wrap_plots(plot_list, ncol = 3),
         width = 12, height = 4 * ceiling(length(plot_list) / 3))

# =============================================================================
# 7. DEG counts per cell type
# =============================================================================
if (nrow(summary_stats) > 0) {
  deg_long <- summary_stats %>%
    select(celltype, n_up_DKO, n_down_DKO) %>%
    pivot_longer(c(n_up_DKO, n_down_DKO), names_to = "direction", values_to = "n_DEGs") %>%
    mutate(direction = ifelse(direction == "n_up_DKO", label_up, label_down),
           n_DEGs_signed = ifelse(direction == label_up, n_DEGs, -n_DEGs))
  p_bar <- ggplot(deg_long, aes(reorder(celltype, -abs(n_DEGs_signed)), n_DEGs_signed, fill = direction)) +
    geom_col() +
    scale_fill_manual(values = sig_colors[c(label_up, label_down)]) +
    geom_hline(yintercept = 0) + coord_flip() +
    labs(title = sprintf("DEGs per cell type, tumor-proximal cells (FDR < %.2f, |LFC| > %.2f)",
                         FDR_THRESHOLD, LFC_THRESHOLD), x = NULL, y = "Number of DEGs", fill = NULL) +
    theme_publication() + theme(legend.position = "bottom")
  ggsave(file.path(OUTPUT_DIR, "DEG_count_per_celltype.pdf"), p_bar, width = 8, height = 6)
}

# =============================================================================
# 8. Heatmap of all DEGs across cell types (signed -log10 P; 0 if not a DEG)
# =============================================================================
sig_genes <- unique(combined_res$gene[combined_res$significance != "NS"])
if (length(sig_genes) >= 3 && length(all_results) >= 2) {
  hm <- combined_res %>%
    filter(gene %in% sig_genes) %>%
    mutate(signed_logp = ifelse(significance != "NS", sign(log2FoldChange) * -log10(pvalue), 0)) %>%
    select(gene, celltype, signed_logp) %>%
    pivot_wider(names_from = celltype, values_from = signed_logp, values_fill = 0) %>%
    tibble::column_to_rownames("gene") %>% as.matrix()
  cap <- quantile(abs(hm[hm != 0]), 0.99)
  hm[hm > cap] <- cap; hm[hm < -cap] <- -cap
  pdf(file.path(OUTPUT_DIR, "DEG_heatmap_top_genes.pdf"),
      width = max(8, ncol(hm) * 0.5 + 3), height = max(8, nrow(hm) * 0.25 + 2))
  pheatmap(hm, color = colorRampPalette(c("#4575B4", "white", "#D73027"))(100),
           breaks = seq(-cap, cap, length.out = 101), cluster_rows = TRUE, cluster_cols = FALSE,
           treeheight_row = 0, fontsize_row = 10, fontsize_col = 10,
           main = sprintf("DEGs in tumor-proximal cells, signed -log10(P) (%s vs %s)",
                          TEST_CONDITION, REFERENCE_CONDITION))
  invisible(dev.off())
}

writeLines(c(sprintf("22_01 tumor-proximal DEG, run %s", format(Sys.time())),
             sprintf("TUMOR_SCORE_MIN = %g (score file: %s)", TUMOR_SCORE_MIN, SCORE_CSV),
             sprintf("MIN_TOTAL_COUNTS = %d, MIN_GENES_DETECTED = %d, MIN_CELLS_PER_SAMPLE = %d",
                     MIN_TOTAL_COUNTS, MIN_GENES_DETECTED, MIN_CELLS_PER_SAMPLE),
             sprintf("MIN_GENE_EXPR_FRAC = %g, MIN_COUNTS_PER_SAMPLE = %d, MIN_SAMPLES_EXPRESSED = %d",
                     MIN_GENE_EXPR_FRAC, MIN_COUNTS_PER_SAMPLE, MIN_SAMPLES_EXPRESSED),
             sprintf("FDR_THRESHOLD = %g, LFC_THRESHOLD = %g", FDR_THRESHOLD, LFC_THRESHOLD)),
           file.path(OUTPUT_DIR, "run_parameters.txt"))
writeLines(capture.output(sessionInfo()), file.path(OUTPUT_DIR, "sessionInfo.txt"))
cat("\nOutputs saved to:", OUTPUT_DIR, "\nDone.\n")
