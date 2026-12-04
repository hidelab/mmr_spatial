# 21_02_macrophage_scRNA_mapping.R
# Which macrophage population in the LAKTP myeloid scRNA-seq (WT / Mlh1Msh2 dKO,
# +/- anti-PD1; input/scRNA_Seq_LAKTP/05_myeloid_subclusters_sObj.rds) do the
# spatial Tier1 macrophage subtypes (Cxcl16+, Arg1+, Mrc1+) correspond to?
# Three independent lines of evidence, all on genes shared by the 680-gene panel
# and the scRNA data.
#
# Depth: MERFISH cells carry ~40-55 panel counts, scRNA cells ~340-1070 counts on
# the same genes (and total UMIs differ ~2x between scRNA clusters), so nothing
# below compares per-cell values across platforms or across unequal depths:
#   - group profiles are pseudobulk (counts summed per group), CPM over the
#     shared genes only, in both datasets;
#   - scRNA detection rates and module scores use counts binomially thinned to
#     SC_COMMON_DEPTH UMIs per cell (cells below it are left as they are);
#   - label transfer uses a reference thinned to the spatial depth (each scRNA
#     cell gets a shared-gene depth drawn from the spatial query cells); the
#     full-depth reference is run too, for comparison only.
#
#   1. Profile correlation: pseudobulk log2 CPM per group, centered per gene
#      within each dataset across its macrophage-lineage groups (spatial: the 3
#      subtypes; scRNA: MAC_CLUSTERS), Pearson r between spatial subtypes and
#      scRNA clusters (gene-bootstrap 95% CI).
#   2. Spatial markers on scRNA: the 21_01 subtype markers (pseudobulk DESeq2,
#      up vs both other subtypes; label genes Cxcl16/Arg1/Mrc1 removed) scored
#      on every common-depth scRNA cell (Seurat AddModuleScore), summarised per
#      cluster and per cluster x scRNA sample.
#   3. Label transfer: Seurat CCA anchors, depth-matched scRNA clusters as
#      reference, spatial cells as query (macrophage subtypes plus Ccr7+ DC, pDC
#      and neutrophils as positive controls). Share of each spatial type assigned
#      to each cluster.
#   4. Genes off the panel (MHC-II, costimulation, monocyte / TAM markers) in the
#      scRNA clusters (common-depth detection, pseudobulk level), to describe the
#      matched populations.
#
# scRNA cluster names (SC_ANNOT) come from FindAllMarkers on seurat_clusters
# (res 0.5); cluster 10 (T cell genes Lck/Cd28/Themis on macrophages) is treated
# as doublets and left out.
#
# Read-only on existing RDS files and on the 21_01 DESeq2 table.
# Outputs -> output/R/21_macrophage_subtypes/scRNA_mapping

library(Seurat)
library(Matrix)
library(ggplot2)
library(dplyr)
library(tidyr)

# Source centralized parameters (defines PROJECT_DIR and all shared constants)
source("./code/R/00_parameters.R")

OUTPUT_DIR <- file.path(PROJECT_DIR, "output", "R", "21_macrophage_subtypes", "scRNA_mapping")
dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

# Source shared color palette and helpers
source(file.path(PROJECT_DIR, "code", "R", "00_color_palette.R"))
source(file.path(PROJECT_DIR, "code", "R", "00_utils.R"))

set.seed(42)

# =============================================================================
# Parameters
# =============================================================================
SC_RDS        <- file.path(PROJECT_DIR, "input", "scRNA_Seq_LAKTP", "05_myeloid_subclusters_sObj.rds")
SC_CLUSTER_COL <- "seurat_clusters"
SC_ANNOT <- c("0"  = "TAM C1q+ Trem2+",
              "2"  = "Monocyte Ly6c2+ Ccr2+",
              "6"  = "TAM inflammatory Nos2+",
              "11" = "TAM Retnla+ Mrc1+",
              "8"  = "cDC2",
              "9"  = "mregDC Ccr7+",
              "12" = "pDC",
              "1"  = "Neutrophil", "3" = "Neutrophil", "4" = "Neutrophil",
              "5"  = "Neutrophil", "7" = "Neutrophil",
              "10" = "Mac-T doublet")
SC_EXCLUDE    <- "Mac-T doublet"
MAC_CLUSTERS  <- c("TAM C1q+ Trem2+", "Monocyte Ly6c2+ Ccr2+", "TAM inflammatory Nos2+", "TAM Retnla+ Mrc1+")
SC_LEVELS     <- c(MAC_CLUSTERS, "cDC2", "mregDC Ccr7+", "pDC", "Neutrophil")

MAC_TYPES     <- c("Macrophage (Cxcl16+)", "Macrophage (Arg1+)", "Macrophage (Mrc1+)")
MAC_KEY       <- c("Macrophage (Cxcl16+)" = "Cxcl16", "Macrophage (Arg1+)" = "Arg1",
                   "Macrophage (Mrc1+)" = "Mrc1")
CONTROL_TYPES <- c("DC (Ccr7+)", "pDC", "Neutrophil")     # spatial types with a clear scRNA match
LABEL_GENES   <- c("Cxcl16", "Arg1", "Mrc1")
DE_CSV        <- file.path(PROJECT_DIR, "output", "R", "21_macrophage_subtypes", "macrophage_subtype_DESeq2.csv")
MAX_QUERY_PER_GROUP <- 1000          # spatial cells per sample x type for label transfer
MIN_PB_LOGCPM <- 5                   # correlation genes: max pseudobulk log2 CPM (shared genes) over the
                                     # macrophage-lineage groups above this in both datasets
SC_COMMON_DEPTH <- 4000              # scRNA UMIs per cell after thinning (detection rates, module scores)
TRANSFER_DIMS <- 1:30
MAC_COLORS    <- c("Macrophage (Cxcl16+)" = "#D55E00", "Macrophage (Arg1+)" = "#0072B2",
                   "Macrophage (Mrc1+)" = "#009E73")

# Off-panel genes to describe the scRNA clusters
DESCRIBE_GENES <- list(
  MHC_II        = c("H2-Aa", "H2-Ab1", "H2-Eb1", "Cd74", "Ciita"),
  costim        = c("Cd86", "Cd80", "Cd40", "Cd83"),
  monocyte      = c("Ly6c2", "Ccr2", "Chil3", "Plac8", "Vcan"),
  TAM           = c("C1qa", "C1qb", "Trem2", "Apoe", "Ms4a7", "Mertk", "Adgre1"),
  Cxcl16_marker = c("Cxcl16", "Nrros", "Il6ra", "Tlr9", "Il10ra", "Itgax"),
  Arg1_hypoxia  = c("Arg1", "Vegfa", "Hmox1", "Nos2", "Il1b"),
  resident_M2   = c("Mrc1", "Retnla", "Fcrls", "Cd163", "Lyve1", "Folr2")
)

# Binomial thinning: each cell (column) keeps every count with probability
# target / its total (capped at 1); target is a scalar or one value per cell
thin_counts <- function(m, target) {
  m <- as(m, "CsparseMatrix")
  p <- pmin(1, target / pmax(colSums(m), 1))
  m@x <- as.numeric(rbinom(length(m@x), size = round(m@x), prob = p[rep(seq_len(ncol(m)), diff(m@p))]))
  drop0(m)
}

# =============================================================================
# 1. Load data (read-only)
# =============================================================================
sc <- readRDS(SC_RDS)
sc$cluster <- unname(SC_ANNOT[as.character(sc@meta.data[[SC_CLUSTER_COL]])])
stopifnot(!anyNA(sc$cluster))
sc <- subset(sc, cells = colnames(sc)[sc$cluster != SC_EXCLUDE])
sc$cluster <- factor(sc$cluster, levels = SC_LEVELS)
sc$sc_sample <- sc$orig.ident
cat("scRNA cells per cluster and sample:\n")
print(table(sc$cluster, sc$sc_sample))

sp <- readRDS(file.path(PROJECT_DIR, "output", "R", "DKO_banksy_merged.rds"))
SP_TYPES <- c(MAC_TYPES, CONTROL_TYPES)
keep <- sp$Tier1_celltype %in% SP_TYPES
sp_counts <- GetAssayData(sp, assay = "RNA", layer = "counts")[, keep]
sp_meta <- sp@meta.data[keep, c("sample", "Tier1_celltype")]
rm(sp); invisible(gc())
sp_meta$celltype <- factor(as.character(sp_meta$Tier1_celltype), levels = SP_TYPES)

shared <- intersect(rownames(sp_counts), rownames(sc))
cat(sprintf("\nGenes on the panel: %d; shared with scRNA: %d\n", nrow(sp_counts), length(shared)))
cat("Panel genes missing from scRNA:", paste(setdiff(rownames(sp_counts), rownames(sc)), collapse = " "), "\n")

writeLines(c(sprintf("21_02 macrophage scRNA mapping, run %s", format(Sys.time())),
             sprintf("%-20s = %s",
                     c("SC_RDS", "SC_CLUSTER_COL", "SC_EXCLUDE", "MAC_CLUSTERS", "CONTROL_TYPES",
                       "MAX_QUERY_PER_GROUP", "MIN_PB_LOGCPM", "SC_COMMON_DEPTH", "TRANSFER_DIMS", "n_shared_genes"),
                     c(SC_RDS, SC_CLUSTER_COL, SC_EXCLUDE, paste(MAC_CLUSTERS, collapse = "; "),
                       paste(CONTROL_TYPES, collapse = "; "), MAX_QUERY_PER_GROUP, MIN_PB_LOGCPM, SC_COMMON_DEPTH,
                       paste(range(TRANSFER_DIMS), collapse = ":"), length(shared))),
             "", "SC_ANNOT:", sprintf("  %-3s %s", names(SC_ANNOT), SC_ANNOT)),
           file.path(OUTPUT_DIR, "run_parameters.txt"))

# Per-cell depth in each dataset
sc_counts <- GetAssayData(sc, layer = "counts")
depth <- bind_rows(
  data.frame(dataset = "spatial", group = sp_meta$celltype, total = colSums(sp_counts),
             shared = colSums(sp_counts[shared, ]), genes_shared = colSums(sp_counts[shared, ] > 0)),
  data.frame(dataset = "scRNA", group = sc$cluster, total = colSums(sc_counts),
             shared = colSums(sc_counts[shared, ]), genes_shared = colSums(sc_counts[shared, ] > 0))) %>%
  group_by(dataset, group) %>%
  summarise(n_cells = n(), median_total = median(total), median_shared_counts = median(shared),
            median_shared_genes = median(genes_shared), .groups = "drop")
write.csv(depth, file.path(OUTPUT_DIR, "depth_comparison.csv"), row.names = FALSE)
cat("\nPer-cell depth (medians; 'shared' = the genes on both platforms):\n"); print(as.data.frame(depth))

# Group profiles: pseudobulk log2 CPM over the shared genes. Spatial = mean over
# samples (sample x type pseudobulks); scRNA = cells pooled per cluster (one
# sample per condition, some clusters have few cells per sample)
grp <- factor(paste(sp_meta$sample, sp_meta$celltype, sep = "__"))
P <- sparseMatrix(i = seq_along(grp), j = as.integer(grp), x = 1, dims = c(length(grp), nlevels(grp)))
pb <- as.matrix(sp_counts[shared, ] %*% P); colnames(pb) <- levels(grp)
pb <- pb[, colSums(P) >= MIN_CELLS_PER_SAMPLE]
sp_logcpm <- log2(t(t(pb) / colSums(pb)) * 1e6 + 1)
pb_type <- sub("^.*__", "", colnames(sp_logcpm))
sp_mean <- sapply(SP_TYPES, function(t) rowMeans(sp_logcpm[, pb_type == t, drop = FALSE]))

Gs <- sparseMatrix(i = seq_len(ncol(sc)), j = as.integer(sc$cluster), x = 1,
                   dims = c(ncol(sc), nlevels(sc$cluster)), dimnames = list(NULL, levels(sc$cluster)))
n_sc <- colSums(Gs)
sc_pb <- as.matrix(sc_counts %*% Gs)
sc_logcpm_shared <- log2(t(t(sc_pb[shared, ]) / colSums(sc_pb[shared, ])) * 1e6 + 1)
sc_logcpm_all <- log2(t(t(sc_pb) / colSums(sc_pb)) * 1e6 + 1)          # whole transcriptome (section 5)

# Common-depth scRNA counts: detection rates (section 5) and module scores (section 3)
sc_thin <- thin_counts(sc_counts, SC_COMMON_DEPTH)
sc[["thin"]] <- CreateAssayObject(counts = sc_thin)
sc <- NormalizeData(sc, assay = "thin", verbose = FALSE)
sc_det <- sc_thin; sc_det@x[] <- 1
sc_pct <- as.matrix(sc_det %*% Gs) / rep(n_sc, each = nrow(sc_det))
cat(sprintf("\nscRNA cells below SC_COMMON_DEPTH (%d UMIs), left unthinned: %.0f%%\n",
            SC_COMMON_DEPTH, 100 * mean(colSums(sc_counts) < SC_COMMON_DEPTH)))

# =============================================================================
# 2. Profile correlation (macrophage lineage, centered within dataset)
# =============================================================================
cor_genes <- shared[apply(sp_mean[shared, MAC_TYPES], 1, max) > MIN_PB_LOGCPM &
                      apply(sc_logcpm_shared[shared, MAC_CLUSTERS], 1, max) > MIN_PB_LOGCPM]
cor_genes <- setdiff(cor_genes, LABEL_GENES)
sp_c <- sp_mean[cor_genes, MAC_TYPES] - rowMeans(sp_mean[cor_genes, MAC_TYPES])
sc_c <- sc_logcpm_shared[cor_genes, MAC_CLUSTERS] - rowMeans(sc_logcpm_shared[cor_genes, MAC_CLUSTERS])
r_mat <- cor(sp_c, sc_c)
# Gene-bootstrap 95% interval for r
boot <- replicate(1000, { i <- sample(nrow(sp_c), replace = TRUE); cor(sp_c[i, ], sc_c[i, ]) })
r_df <- as.data.frame(as.table(r_mat)) %>% setNames(c("spatial", "scRNA", "r")) %>%
  mutate(lo = as.vector(apply(boot, 1:2, quantile, 0.025)),
         hi = as.vector(apply(boot, 1:2, quantile, 0.975)))
write.csv(r_df, file.path(OUTPUT_DIR, "profile_correlation.csv"), row.names = FALSE)
cat(sprintf("\nProfile correlation (%d genes, label genes removed):\n", length(cor_genes)))
print(round(r_mat, 2))

p_cor <- ggplot(r_df %>% mutate(spatial = factor(spatial, levels = rev(MAC_TYPES)),
                                scRNA = factor(scRNA, levels = MAC_CLUSTERS)),
                aes(x = scRNA, y = spatial, fill = r)) +
  geom_tile(color = "white") +
  geom_text(aes(label = sprintf("%.2f\n[%.2f, %.2f]", r, lo, hi)), size = 2.8) +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", limits = c(-1, 1), name = "Pearson r") +
  labs(title = "Spatial macrophage subtypes vs scRNA macrophage-lineage clusters",
       subtitle = sprintf("%d shared genes; pseudobulk log2 CPM (shared genes), centered per gene within each dataset; [gene-bootstrap 95%% CI]",
                          length(cor_genes)),
       x = "scRNA cluster", y = "Spatial subtype") +
  theme_publication(base_size = 9) + theme(axis.text.x = element_text(angle = 30, hjust = 1))
save_pdf_png(p_cor, file.path(OUTPUT_DIR, "profile_correlation"), width = 7.5, height = 4)

# =============================================================================
# 3. Spatial subtype markers scored on scRNA cells
# =============================================================================
de <- read.csv(DE_CSV)
sig_list <- lapply(MAC_KEY, function(k) intersect(setdiff(de$gene[de$marker_of == k], LABEL_GENES), rownames(sc)))
names(sig_list) <- paste0(MAC_KEY, "_sig")
cat("\nSpatial marker signatures used (genes present in scRNA):\n")
for (n in names(sig_list)) cat(sprintf("  %-11s %3d: %s\n", n, length(sig_list[[n]]), paste(head(sig_list[[n]], 30), collapse = " ")))
sc <- AddModuleScore(sc, features = sig_list, name = "spsig", seed = 42, assay = "thin")
sig_cols <- paste0("spsig", seq_along(sig_list))
sc_scores <- sc@meta.data[, c("cluster", "sc_sample", sig_cols)]
names(sc_scores)[match(sig_cols, names(sc_scores))] <- names(sig_list)

score_long <- sc_scores %>% pivot_longer(all_of(names(sig_list)), names_to = "signature", values_to = "score") %>%
  mutate(signature = factor(signature, levels = names(sig_list),
                            labels = paste0("Spatial ", MAC_KEY, "+ markers")))
score_sum <- score_long %>% group_by(signature, cluster) %>%
  summarise(mean = mean(score), median = median(score), n = n(), .groups = "drop")
score_rep <- score_long %>% group_by(signature, cluster, sc_sample) %>%
  summarise(mean = mean(score), n = n(), .groups = "drop") %>% filter(n >= 20)
write.csv(score_sum, file.path(OUTPUT_DIR, "spatial_signature_scores_by_cluster.csv"), row.names = FALSE)
write.csv(score_rep, file.path(OUTPUT_DIR, "spatial_signature_scores_by_cluster_sample.csv"), row.names = FALSE)
cat("\nMean spatial-signature score per scRNA cluster:\n")
print(score_sum %>% select(signature, cluster, mean) %>% pivot_wider(names_from = signature, values_from = mean) %>%
        mutate(across(where(is.numeric), ~ round(.x, 3))))

p_sig <- ggplot(score_long, aes(x = cluster, y = score)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey60") +
  geom_violin(aes(fill = cluster %in% MAC_CLUSTERS), scale = "width", linewidth = 0.2, alpha = 0.6) +
  geom_point(data = score_rep, aes(y = mean), position = position_jitter(width = 0.12, height = 0, seed = 1),
             size = 1, color = "black") +
  facet_wrap(~ signature, nrow = 1) +
  scale_fill_manual(values = c(`TRUE` = "#E69F00", `FALSE` = "grey80"), guide = "none") +
  labs(title = "Spatial macrophage subtype markers scored on scRNA myeloid cells",
       subtitle = sprintf("Seurat module score on counts thinned to %d UMIs/cell; violins = cells, points = per scRNA sample means (>= 20 cells); orange = macrophage lineage", SC_COMMON_DEPTH),
       x = NULL, y = "Module score") +
  theme_publication(base_size = 9) + theme(axis.text.x = element_text(angle = 45, hjust = 1))
save_pdf_png(p_sig, file.path(OUTPUT_DIR, "spatial_signature_scores_scRNA"), width = 13, height = 4.8)

# =============================================================================
# 4. Label transfer: scRNA clusters -> spatial cells
# =============================================================================
q_idx <- unlist(lapply(split(seq_len(nrow(sp_meta)), droplevels(interaction(sp_meta$sample, sp_meta$celltype))),
                       function(i) if (length(i) > MAX_QUERY_PER_GROUP) sample(i, MAX_QUERY_PER_GROUP) else i))
query <- CreateSeuratObject(sp_counts[shared, q_idx], meta.data = sp_meta[q_idx, c("sample", "celltype")])
query <- NormalizeData(query, verbose = FALSE)
query_depth <- colSums(GetAssayData(query, layer = "counts"))

# Reference: depth_matched (primary) = each scRNA cell thinned to a shared-gene
# depth drawn from the query cells; full_depth = as sequenced (comparison only)
ref_counts <- list(depth_matched = thin_counts(sc_counts[shared, ], sample(query_depth, ncol(sc), replace = TRUE)),
                   full_depth    = sc_counts[shared, ])
OUT_SUFFIX <- c(depth_matched = "", full_depth = "_full_depth")
accuracy <- list()
for (mode in names(ref_counts)) {
  ref <- CreateSeuratObject(ref_counts[[mode]], meta.data = sc@meta.data[, c("cluster", "sc_sample")])
  ref <- NormalizeData(ref, verbose = FALSE)
  ref <- ScaleData(ref, features = shared, verbose = FALSE)
  anchors <- FindTransferAnchors(reference = ref, query = query, features = shared, reduction = "cca",
                                 dims = TRANSFER_DIMS, verbose = FALSE)
  pred <- TransferData(anchors, refdata = ref$cluster, weight.reduction = "cca", dims = TRANSFER_DIMS, verbose = FALSE)
  qm <- cbind(query@meta.data[, c("sample", "celltype")], pred[, c("predicted.id", "prediction.score.max")])
  qm$predicted.id <- factor(qm$predicted.id, levels = SC_LEVELS)

  tr <- as.data.frame(table(celltype = qm$celltype, sample = qm$sample, predicted = qm$predicted.id)) %>%
    group_by(celltype, sample) %>% mutate(n_cells = sum(Freq), frac = Freq / n_cells) %>% ungroup() %>%
    filter(n_cells >= MIN_CELLS_PER_SAMPLE)
  tr_sum <- tr %>% group_by(celltype, predicted) %>%
    summarise(mean_frac = mean(frac), min_frac = min(frac), max_frac = max(frac), n_samples = n(), .groups = "drop")
  write.csv(tr, file.path(OUTPUT_DIR, paste0("label_transfer_per_sample", OUT_SUFFIX[[mode]], ".csv")), row.names = FALSE)
  write.csv(tr_sum, file.path(OUTPUT_DIR, paste0("label_transfer_summary", OUT_SUFFIX[[mode]], ".csv")), row.names = FALSE)
  cat(sprintf("\nLabel transfer (%s reference, median %.0f shared-gene counts/cell; query median %.0f):\n",
              mode, median(colSums(ref_counts[[mode]])), median(query_depth)))
  cat("Mean share of each spatial type assigned to each scRNA cluster (%):\n")
  print(tr_sum %>% select(celltype, predicted, mean_frac) %>%
          mutate(mean_frac = round(100 * mean_frac, 1)) %>%
          pivot_wider(names_from = predicted, values_from = mean_frac) %>% as.data.frame())
  cat("Median prediction.score.max by spatial type:\n")
  print(qm %>% group_by(celltype) %>% summarise(median_max_score = median(prediction.score.max), .groups = "drop"))
  # Positive controls: share assigned to the matching scRNA cluster
  ctrl <- c("DC (Ccr7+)" = "mregDC Ccr7+", "pDC" = "pDC", "Neutrophil" = "Neutrophil")
  accuracy[[mode]] <- tr_sum %>% filter(celltype %in% names(ctrl), predicted == ctrl[as.character(celltype)]) %>%
    transmute(mode, celltype, matched_cluster = predicted, pct_correct = round(100 * mean_frac, 1))

  p_tr <- ggplot(tr_sum %>% mutate(celltype = factor(celltype, levels = rev(SP_TYPES))),
                 aes(x = predicted, y = celltype, fill = 100 * mean_frac)) +
    geom_tile(color = "white") +
    geom_text(aes(label = sprintf("%.0f", 100 * mean_frac)), size = 2.8) +
    scale_fill_gradient(low = "white", high = "#B2182B", limits = c(0, 100), name = "% of cells\n(mean over\nsamples)") +
    labs(title = sprintf("Label transfer: spatial cells assigned to scRNA myeloid clusters (%s reference)",
                         sub("_", " ", mode)),
         subtitle = sprintf("Seurat CCA anchors on %d shared genes; up to %d cells per spatial sample x type; rows sum to 100",
                            length(shared), MAX_QUERY_PER_GROUP),
         x = "Predicted scRNA cluster", y = "Spatial Tier1 type") +
    theme_publication(base_size = 9) + theme(axis.text.x = element_text(angle = 30, hjust = 1))
  save_pdf_png(p_tr, file.path(OUTPUT_DIR, paste0("label_transfer_heatmap", OUT_SUFFIX[[mode]])), width = 8, height = 4)
}
accuracy <- bind_rows(accuracy)
write.csv(accuracy, file.path(OUTPUT_DIR, "label_transfer_control_accuracy.csv"), row.names = FALSE)
cat("\nPositive controls, % assigned to the matching scRNA cluster:\n"); print(as.data.frame(accuracy))

# =============================================================================
# 5. Off-panel genes in the scRNA clusters
# =============================================================================
desc <- lapply(DESCRIBE_GENES, intersect, rownames(sc))
desc_df <- bind_rows(lapply(names(desc), function(p) data.frame(program = p, gene = desc[[p]]))) %>%
  distinct(gene, .keep_all = TRUE)
dot <- expand.grid(gene = desc_df$gene, cluster = levels(sc$cluster), stringsAsFactors = FALSE) %>%
  mutate(mean_expr = sc_logcpm_all[cbind(gene, cluster)], pct = sc_pct[cbind(gene, cluster)],
         on_panel = gene %in% rownames(sp_counts)) %>%
  left_join(desc_df, by = "gene") %>%
  group_by(gene) %>% mutate(scaled = as.vector(scale(mean_expr))) %>% ungroup() %>%
  mutate(gene_lab = ifelse(on_panel, gene, paste0(gene, "*")),
         program = factor(program, levels = names(DESCRIBE_GENES)),
         cluster = factor(cluster, levels = rev(SC_LEVELS)))
write.csv(dot, file.path(OUTPUT_DIR, "scRNA_cluster_gene_dotplot_values.csv"), row.names = FALSE)
dot$gene_lab <- factor(dot$gene_lab, levels = unique(dot$gene_lab[order(dot$program)]))
p_dot <- ggplot(dot, aes(x = gene_lab, y = cluster)) +
  geom_point(aes(size = 100 * pct, color = pmax(pmin(scaled, 2.5), -2.5))) +
  facet_grid(~ program, scales = "free_x", space = "free_x") +
  scale_color_gradient2(low = "#2166AC", mid = "grey90", high = "#B2182B", name = "Scaled\nmean") +
  scale_size_area(max_size = 4.5, name = "% cells") +
  labs(title = "scRNA myeloid clusters: MHC-II, costimulation and lineage genes",
       subtitle = sprintf("Size = %% cells detected at %d UMIs/cell (thinned); color = pseudobulk log2 CPM scaled per gene; * = not on the spatial panel",
                          SC_COMMON_DEPTH), x = NULL, y = NULL) +
  theme_publication(base_size = 9) +
  theme(axis.text.x = element_text(angle = 60, hjust = 1, size = 7), strip.text = element_text(size = 7))
save_pdf_png(p_dot, file.path(OUTPUT_DIR, "scRNA_cluster_gene_dotplot"), width = 14, height = 4.2)

writeLines(capture.output(sessionInfo()), file.path(OUTPUT_DIR, "sessionInfo.txt"))
cat("\nOutputs saved to:", OUTPUT_DIR, "\nDone.\n")
