# Figures_tables_part0_dataprep.R
# Data for the figure scripts (Figures_tables_part1 to part4): writes one
# self-contained folder, FIGDATA_DIR (output/R/figure_data), so the figure
# scripts never read the full merged Seurat object (~3.7 GB) and can be shared
# with that folder alone. Run once from the project root; rerun whenever an
# upstream output changes (01_01, 03_01, 11_01, 12, 15_04, 20_01).
#
# From DKO_banksy_merged.rds it keeps:
#   fig_cells.rds   one row per cell, in the object's cell order (the figure
#                   scripts' seeded shuffles depend on it): cell, sample,
#                   condition, Tier1_celltype, banksy_domain_name, spatial x/y
#                   (µm, centred per sample by 01_01), total_counts,
#                   n_genes_by_counts
#   fig_cd8.rds     RNA-only Seurat object (counts and data layers, all panel
#                   genes) of the Tier1 "CD8+ T" cells and 03_01's CD8+ T
#                   cluster cells (parts 1 and 2), no QC filter
#   fig_myeloid.rds as fig_cd8.rds, for the Tier1 macrophage and DC types
#                   (parts 3 and 4), no QC filter
# The QC filter, the cell-type and cluster subsets and the log-normalization
# (only if "data" holds raw counts, as 03_01) stay in the figure scripts.
# The small upstream outputs the figure scripts read are copied into FIGDATA_DIR
# under their output/R/ sub-paths. manifest.txt lists every file with its source,
# modification time and size.
#
# Input:  output/R/DKO_banksy_merged.rds
#         output/R/03_t_cell_clusters/tcell_cluster_assignments.csv
#         output/R/11_spatial_dirichlet/{immune,epi_fib,domain}_proportions_per_sample.csv
#         output/R/11_spatial_dirichlet/dirichlet_DKOvsWT_{immune,epi_fib,domains}.csv
#         output/R/12_DE_pathways/Tumor Core/Tumor Core_{diffPathways,pathway_modules,
#           module_summary}.csv
#         output/R/15_tumor_trajectory_working/CD8pos_T/trajectory_heatmap_data_pseudobulk_nb.rds
#         output/R/20_cell_cell_colocalization/{pairwise_colocalization_DKOvsWT.csv,
#           run_parameters.txt, <group>/focal_target_colocalization_tests.csv}
# Output: output/R/figure_data/{fig_cells,fig_cd8,fig_myeloid}.rds
#         output/R/figure_data/<copies of the inputs above, same sub-paths>
#         output/R/figure_data/manifest.txt

library(Seurat)

source("./code/R/00_parameters.R")

SRC_DIR <- file.path(PROJECT_DIR, "output", "R")
dir.create(FIGDATA_DIR, recursive = TRUE, showWarnings = FALSE)

CD8_TYPES     <- "CD8+ T"
MYELOID_TYPES <- c("Macrophage (Cxcl16+)", "Macrophage (Arg1+)", "Macrophage (Mrc1+)",
                   "DC (Ccr7+)", "cDC1", "pDC")
META_KEEP     <- c("sample", "condition", "Tier1_celltype", "banksy_domain_name",
                   "total_counts", "n_genes_by_counts")

# ==============================================================================
# 1. Small upstream outputs, copied as they are
# ==============================================================================
COLOC_GROUPS <- c(paste0("CD8T_C", 1:4), "Cxcl16_macrophage", "Arg1_macrophage",
                  "Mrc1_macrophage", "Ccr7_DC", "cDC1", "pDC")
small_files <- c(
  "03_t_cell_clusters/tcell_cluster_assignments.csv",
  file.path("11_spatial_dirichlet",
            c(paste0(c("immune", "epi_fib", "domain"), "_proportions_per_sample.csv"),
              paste0("dirichlet_DKOvsWT_", c("immune", "epi_fib", "domains"), ".csv"))),
  file.path("12_DE_pathways", "Tumor Core",
            paste0("Tumor Core_", c("diffPathways", "pathway_modules", "module_summary"), ".csv")),
  "15_tumor_trajectory_working/CD8pos_T/trajectory_heatmap_data_pseudobulk_nb.rds",
  file.path("20_cell_cell_colocalization",
            c("pairwise_colocalization_DKOvsWT.csv", "run_parameters.txt",
              file.path(COLOC_GROUPS, "focal_target_colocalization_tests.csv")))
)
stopifnot(all(file.exists(file.path(SRC_DIR, small_files))))
for (f in small_files) {
  dir.create(dirname(file.path(FIGDATA_DIR, f)), recursive = TRUE, showWarnings = FALSE)
  stopifnot(file.copy(file.path(SRC_DIR, f), file.path(FIGDATA_DIR, f),
                      overwrite = TRUE, copy.date = TRUE))
}

# ==============================================================================
# 2. Slim data from the merged Seurat object
# ==============================================================================
seu <- readRDS(file.path(SRC_DIR, "DKO_banksy_merged.rds"))
stopifnot(all(META_KEEP %in% colnames(seu[[]])))

xy <- Embeddings(seu, "spatial")
stopifnot(identical(rownames(xy), colnames(seu)))
fig_cells <- data.frame(
  cell               = colnames(seu),
  sample             = as.character(seu$sample),
  condition          = as.character(seu$condition),
  Tier1_celltype     = as.character(seu$Tier1_celltype),
  banksy_domain_name = as.character(seu$banksy_domain_name),
  x                  = unname(xy[, 1]),
  y                  = unname(xy[, 2]),
  total_counts       = unname(seu$total_counts),
  n_genes_by_counts  = unname(seu$n_genes_by_counts)
)
saveRDS(fig_cells, file.path(FIGDATA_DIR, "fig_cells.rds"))

tc_assign <- read.csv(file.path(SRC_DIR, "03_t_cell_clusters", "tcell_cluster_assignments.csv"),
                      check.names = FALSE)
stopifnot(all(tc_assign$cell %in% colnames(seu)), all(MYELOID_TYPES %in% seu$Tier1_celltype))

# RNA-only subset with the META_KEEP metadata, cells in the object's order
DefaultAssay(seu) <- "RNA"
slim_subset <- function(cells) {
  cells <- colnames(seu)[colnames(seu) %in% cells]
  s <- DietSeurat(subset(seu, cells = cells), assays = "RNA",
                  layers = c("counts", "data"), dimreducs = NULL, graphs = NULL)
  s@meta.data <- s@meta.data[, META_KEEP, drop = FALSE]
  s
}
fig_cd8 <- slim_subset(union(colnames(seu)[seu$Tier1_celltype %in% CD8_TYPES], tc_assign$cell))
saveRDS(fig_cd8, file.path(FIGDATA_DIR, "fig_cd8.rds"))
fig_myeloid <- slim_subset(colnames(seu)[seu$Tier1_celltype %in% MYELOID_TYPES])
saveRDS(fig_myeloid, file.path(FIGDATA_DIR, "fig_myeloid.rds"))

cat(sprintf("fig_cells: %d cells; fig_cd8: %d cells x %d genes; fig_myeloid: %d cells x %d genes\n",
            nrow(fig_cells), ncol(fig_cd8), nrow(fig_cd8), ncol(fig_myeloid), nrow(fig_myeloid)))

# ==============================================================================
# 3. Manifest
# ==============================================================================
derived <- c("fig_cells.rds", "fig_cd8.rds", "fig_myeloid.rds")
info_out <- file.info(file.path(FIGDATA_DIR, c(derived, small_files)))
info_src <- file.info(file.path(SRC_DIR, c(rep("DKO_banksy_merged.rds", length(derived)), small_files)))
manifest <- data.frame(
  file         = c(derived, small_files),
  source       = file.path("output", "R", c(rep("DKO_banksy_merged.rds", length(derived)), small_files)),
  source_mtime = format(info_src$mtime, "%Y-%m-%d %H:%M:%S"),
  size_KB      = round(info_out$size / 2^10, 1)
)
writeLines(c(sprintf("# Figure data written by Figures_tables_part0_dataprep.R on %s",
                     format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
             sprintf("# fig_cells: %d cells; fig_cd8: %d cells; fig_myeloid: %d cells; panel genes: %d",
                     nrow(fig_cells), ncol(fig_cd8), ncol(fig_myeloid), nrow(fig_cd8)),
             capture.output(write.table(manifest, sep = "\t", quote = FALSE, row.names = FALSE))),
           file.path(FIGDATA_DIR, "manifest.txt"))
cat(sprintf("Total size of %s: %.1f MB\n", FIGDATA_DIR, sum(manifest$size_KB) / 2^10))

writeLines(capture.output(sessionInfo()), file.path(FIGDATA_DIR, "sessionInfo_part0_dataprep.txt"))
