# 21_01_macrophage_subtype_identity.R
# What are the Cxcl16+ macrophages? Compares the three Tier1 macrophage
# subtypes (Cxcl16+, Arg1+, Mrc1+; labels from the upstream annotation in
# DKO_Tier1.h5ad) with each other and with reference populations (Ccr7+ DC,
# cDC1, pDC, neutrophils, tumor) on the 680-gene panel.
#   1. QC per type: panel counts and genes per cell, segmentation confidence,
#      cell area (per-sample medians). Doublet-like or low-quality cells would
#      show more counts / genes or lower confidence.
#   2. Marker dot plot of curated programs (pan-myeloid, monocyte, resident /
#      M2, Arg1 / hypoxia, inflammatory, IFN response, regulatory, antigen
#      presentation, mregDC, cDC1, cDC2, pDC, neutrophil, proliferation, Cxcl16
#      axis); genes not on the panel are dropped.
#   3. Program scores per sample: pseudobulk (sample x cell type) log2 CPM,
#      z-scored per gene across all pseudobulk profiles, averaged over the
#      program genes. Shows whether a difference holds in every sample.
#   4. Similarity: Pearson correlation between the immune cell types' mean
#      pseudobulk profiles, centered per gene across those types (tumor left
#      out, it would dominate the centering). Is Cxcl16+ closer to the other
#      macrophages or to Ccr7+ DCs?
#   5. Unbiased markers: pseudobulk DESeq2 among the three macrophage subtypes,
#      design ~ sample + celltype (subtypes are paired within sample), all
#      pairwise contrasts; a marker of a subtype is up vs both others
#      (FDR < FDR_THRESHOLD in both). Cxcl16, Arg1 and Mrc1 define the labels,
#      so their own differences are circular.
#   6. Tumor transcript spillover: per macrophage, the fraction of counts from
#      tumor-specific genes (chosen from the data; the panel has no epithelial
#      markers) and Cxcl16 detection, by the fraction of its spatial neighbors
#      (K_NN within RADIUS) that are tumor cells. If tumor cells express
#      Cxcl16, Cxcl16 in macrophages touching tumor could be segmentation
#      spillover.
#
# Read-only on existing RDS files.
# Outputs -> output/R/21_macrophage_subtypes

library(Seurat)
library(Matrix)
library(FNN)
library(DESeq2)
library(ggplot2)
library(ggrepel)
library(dplyr)
library(tidyr)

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
MAC_TYPES     <- c("Macrophage (Cxcl16+)", "Macrophage (Arg1+)", "Macrophage (Mrc1+)")
MAC_KEY       <- c("Macrophage (Cxcl16+)" = "Cxcl16", "Macrophage (Arg1+)" = "Arg1",
                   "Macrophage (Mrc1+)" = "Mrc1")       # syntactic names for DESeq2
REF_TYPES     <- c("DC (Ccr7+)", "cDC1", "pDC", "Neutrophil", "Tumor")
FOCUS_TYPE    <- "Macrophage (Cxcl16+)"
LABEL_GENES   <- c("Cxcl16", "Arg1", "Mrc1")             # define the subtype labels
N_TUMOR_GENES <- 15                                     # tumor-specific genes for the spillover check
N_TOP_MARKERS <- 12                                     # per subtype, in the marker heatmap
K_NN          <- 30
RADIUS        <- 50                                     # microns, as in 20_01
TUMOR_NB_BREAKS <- c(-Inf, 0, 0.25, 0.5, 1)
TUMOR_NB_LABELS <- c("0", "0-25%", "25-50%", ">50%")
MAC_COLORS    <- c("Macrophage (Cxcl16+)" = "#D55E00", "Macrophage (Arg1+)" = "#0072B2",
                   "Macrophage (Mrc1+)" = "#009E73")      # Tier1 palette greens are too alike here

# Curated programs (mouse); only panel genes are used
PROGRAMS <- list(
  pan_myeloid      = c("Csf1r", "Itgam", "Fcer1g", "C5ar1", "C3ar1", "Cx3cr1", "Fcgr3", "Tlr2", "Tlr4", "Tlr13"),
  monocyte         = c("Ccr2", "Sell", "Ccr1", "Fcgr4"),
  resident_M2      = c("Mrc1", "Cd163", "Lyve1", "F13a1", "Pf4", "Siglec1", "Igf1", "Ccl24", "Ccl8", "Ccl12"),
  Arg1_hypoxia     = c("Arg1", "Vegfa", "Hif1a", "Egln3", "Hmox1", "Mmp9", "Arg2"),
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
  neutrophil       = c("S100a8", "Ly6g", "Csf3r", "Cxcr2", "Mmp8"),
  proliferation    = c("Mki67", "Top2a"),
  Cxcl16_axis      = c("Cxcl16", "Cxcr6")
)

# =============================================================================
# 1. Load data (read-only)
# =============================================================================
TYPES <- c(MAC_TYPES, REF_TYPES)
seu <- readRDS(file.path(PROJECT_DIR, "output", "R", "DKO_banksy_merged.rds"))
meta <- seu@meta.data
meta$condition <- gsub("^KO$", TEST_CONDITION, meta$condition)
meta$condition <- factor(meta$condition, levels = c(REFERENCE_CONDITION, TEST_CONDITION))
meta$sample <- factor(meta$sample, levels = intersect(names(SAMPLE_COLORS), unique(meta$sample)))
xy <- Embeddings(seu, "spatial")
keep <- meta$Tier1_celltype %in% TYPES
counts <- GetAssayData(seu, assay = "RNA", layer = "counts")[, keep]
rm(seu); invisible(gc())

cm <- meta[keep, ]
cm$celltype <- factor(as.character(cm$Tier1_celltype), levels = TYPES)
lib <- colSums(counts)
cat("\nCells per sample and type:\n")
print(table(cm$celltype, cm$sample))

prog_missing <- lapply(PROGRAMS, setdiff, rownames(counts))
PROGRAMS <- Filter(length, lapply(PROGRAMS, intersect, rownames(counts)))
if (any(lengths(prog_missing) > 0)) {
  cat("\nProgram genes not on the panel (dropped):\n")
  for (p in names(prog_missing)[lengths(prog_missing) > 0]) cat(sprintf("  %-16s %s\n", p, paste(prog_missing[[p]], collapse = " ")))
}

writeLines(c(sprintf("21_01 macrophage subtype identity, run %s", format(Sys.time())),
             sprintf("%-14s = %s", c("MAC_TYPES", "REF_TYPES", "N_TUMOR_GENES", "K_NN", "RADIUS",
                                     "FDR_THRESHOLD"),
                     c(paste(MAC_TYPES, collapse = "; "), paste(REF_TYPES, collapse = "; "),
                       N_TUMOR_GENES, K_NN, RADIUS, FDR_THRESHOLD)),
             "", "PROGRAMS (panel genes):", sprintf("  %-16s %s", names(PROGRAMS), sapply(PROGRAMS, paste, collapse = " "))),
           file.path(OUTPUT_DIR, "run_parameters.txt"))

# Cell x type indicator, for per-type sums
G <- sparseMatrix(i = seq_len(ncol(counts)), j = as.integer(cm$celltype), x = 1,
                  dims = c(ncol(counts), length(TYPES)), dimnames = list(NULL, TYPES))
n_type <- colSums(G)
detected <- counts; detected@x[] <- 1
pct_type <- as.matrix(detected %*% G) / rep(n_type, each = nrow(counts))     # genes x types

# =============================================================================
# 2. QC per type (per-sample medians)
# =============================================================================
QC_VARS <- c(n_counts_panel = "Panel counts per cell", n_genes_panel = "Panel genes per cell",
             avg_confidence = "Segmentation confidence", area = "Cell area")
cm$n_counts_panel <- lib
cm$n_genes_panel <- colSums(detected)
qc <- cm %>%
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
  labs(title = "Cell QC by type (one point per sample = median over cells)", x = NULL, y = NULL, color = NULL) +
  theme_publication() + theme(axis.text.x = element_text(angle = 45, hjust = 1))
save_pdf_png(p_qc, file.path(OUTPUT_DIR, "qc_per_celltype"), width = 14, height = 4.5)

# =============================================================================
# 3. Marker dot plot (cells pooled over samples)
# =============================================================================
prog_genes <- unique(unlist(PROGRAMS))
Xn <- counts[prog_genes, ] %*% Diagonal(x = 1e4 / pmax(lib, 1))
Xn@x <- log1p(Xn@x)
mean_type <- as.matrix(Xn %*% G) / rep(n_type, each = length(prog_genes))

dot_df <- bind_rows(lapply(names(PROGRAMS), function(p) {
  g <- PROGRAMS[[p]]
  data.frame(program = p, gene = rep(g, times = length(TYPES)), celltype = rep(TYPES, each = length(g)),
             mean_expr = as.vector(mean_type[g, TYPES, drop = FALSE]),     # genes vary fastest
             pct = as.vector(pct_type[g, TYPES, drop = FALSE]))
})) %>%
  group_by(program, gene) %>%
  mutate(scaled = as.vector(scale(mean_expr))) %>% ungroup() %>%
  mutate(scaled = pmax(pmin(ifelse(is.finite(scaled), scaled, 0), 2.5), -2.5),
         program = factor(program, levels = names(PROGRAMS)),
         celltype = factor(celltype, levels = rev(TYPES)),
         gene_id = paste(program, gene))
dot_df$gene_id <- factor(dot_df$gene_id, levels = unique(dot_df$gene_id))
write.csv(dot_df %>% select(program, gene, celltype, mean_expr, pct, scaled),
          file.path(OUTPUT_DIR, "marker_dotplot_values.csv"), row.names = FALSE)

p_dot <- ggplot(dot_df, aes(x = gene_id, y = celltype)) +
  geom_point(aes(size = 100 * pct, color = scaled)) +
  facet_grid(. ~ program, scales = "free_x", space = "free_x") +
  scale_x_discrete(labels = function(x) sub("^\\S+ ", "", x)) +
  scale_size_area(max_size = 4, name = "% cells\ndetected") +
  scale_color_gradient2(low = "#2166AC", mid = "grey90", high = "#B2182B", name = "Mean expr.\n(z across types)") +
  labs(title = "Marker programs: macrophage subtypes vs reference populations",
       subtitle = "Expression = mean log1p(counts per 10k), z-scored per gene across cell types; dot size = % of cells with >= 1 count",
       x = NULL, y = NULL) +
  theme_publication(base_size = 9) +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 7),
        strip.text.x = element_text(angle = 90, hjust = 0, size = 7),
        panel.spacing.x = unit(2, "pt"))
save_pdf_png(p_dot, file.path(OUTPUT_DIR, "marker_dotplot"),
             width = 4 + 0.15 * nlevels(dot_df$gene_id), height = 5)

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
prog_score <- sapply(PROGRAMS, function(g) colMeans(zr[g, , drop = FALSE], na.rm = TRUE))
score_df <- cbind(pb_meta, prog_score) %>%
  pivot_longer(all_of(names(PROGRAMS)), names_to = "program", values_to = "score") %>%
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
       subtitle = "Score = mean over program genes of pseudobulk log2 CPM z-scored across all sample x cell type profiles",
       x = NULL, y = NULL) +
  theme_publication(base_size = 9) + theme(axis.text.x = element_text(angle = 45, hjust = 1))
save_pdf_png(p_sh, file.path(OUTPUT_DIR, "program_scores_heatmap"), width = 10, height = 4.5)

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
# 5. Similarity between cell types (immune types only)
# =============================================================================
SIM_TYPES <- setdiff(TYPES, "Tumor")
mean_lc <- sapply(TYPES, function(t) rowMeans(logcpm[, pb_meta$celltype == t, drop = FALSE]))
sim_genes <- rownames(mean_lc)[apply(mean_lc[, SIM_TYPES], 1, max) > 2]
centered <- mean_lc[sim_genes, SIM_TYPES] - rowMeans(mean_lc[sim_genes, SIM_TYPES])
sim <- cor(centered)
write.csv(sim, file.path(OUTPUT_DIR, "celltype_similarity.csv"))
sim_df <- as.data.frame(as.table(sim)) %>%
  setNames(c("a", "b", "r")) %>%
  mutate(a = factor(a, levels = SIM_TYPES), b = factor(b, levels = rev(SIM_TYPES)))
p_sim <- ggplot(sim_df, aes(x = a, y = b, fill = r)) +
  geom_tile(color = "white") +
  geom_text(aes(label = sprintf("%.2f", r)), size = 3) +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", limits = c(-1, 1), name = "Pearson r") +
  labs(title = "Similarity of mean pseudobulk profiles",
       subtitle = sprintf("%d genes (max mean log2 CPM > 2), centered per gene across the %d immune types",
                          length(sim_genes), length(SIM_TYPES)), x = NULL, y = NULL) +
  theme_publication(base_size = 9) + theme(axis.text.x = element_text(angle = 45, hjust = 1))
save_pdf_png(p_sim, file.path(OUTPUT_DIR, "celltype_similarity"), width = 6.5, height = 5.5)

# =============================================================================
# 6. Unbiased markers among the macrophage subtypes: pseudobulk DESeq2
# =============================================================================
mac_meta <- pb_meta[pb_meta$celltype %in% MAC_TYPES, ]
mac_meta$sub <- factor(MAC_KEY[mac_meta$celltype], levels = MAC_KEY)
mac_meta$sample <- factor(mac_meta$sample)
stopifnot(all(table(mac_meta$sample) == length(MAC_TYPES)))   # paired design: every subtype in every sample
dds <- DESeqDataSetFromMatrix(round(pb[, mac_meta$group]), colData = mac_meta, design = ~ sample + sub)
dds <- dds[rowSums(counts(dds) >= MIN_COUNTS_PER_SAMPLE) >= MIN_SAMPLES_EXPRESSED, ]
dds <- DESeq(dds, quiet = TRUE)

CONTRASTS <- list(Cxcl16_vs_Arg1 = c("Cxcl16", "Arg1"), Cxcl16_vs_Mrc1 = c("Cxcl16", "Mrc1"),
                  Arg1_vs_Mrc1 = c("Arg1", "Mrc1"))
de <- data.frame(gene = rownames(dds))
for (cn in names(CONTRASTS)) {
  r <- results(dds, contrast = c("sub", CONTRASTS[[cn]]))
  de[[paste0("log2FC_", cn)]] <- r$log2FoldChange
  de[[paste0("padj_", cn)]] <- r$padj
}
de <- de %>% mutate(across(starts_with("padj_"), ~ ifelse(is.na(.x), 1, .x)))
for (t in MAC_TYPES) de[[paste0("pct_", MAC_KEY[[t]])]] <- pct_type[de$gene, t]
de$pct_DC_Ccr7 <- pct_type[de$gene, "DC (Ccr7+)"]
de$pct_Tumor <- pct_type[de$gene, "Tumor"]

# Marker of a subtype = up vs both other subtypes (FDR in both); score = the smaller log2FC
sig <- function(p, l) p < FDR_THRESHOLD & l > 0
de <- de %>% mutate(
  lfc_Cxcl16 = pmin(log2FC_Cxcl16_vs_Arg1, log2FC_Cxcl16_vs_Mrc1),
  lfc_Arg1   = pmin(-log2FC_Cxcl16_vs_Arg1, log2FC_Arg1_vs_Mrc1),
  lfc_Mrc1   = pmin(-log2FC_Cxcl16_vs_Mrc1, -log2FC_Arg1_vs_Mrc1),
  marker_of = case_when(
    sig(padj_Cxcl16_vs_Arg1, log2FC_Cxcl16_vs_Arg1) & sig(padj_Cxcl16_vs_Mrc1, log2FC_Cxcl16_vs_Mrc1) ~ "Cxcl16",
    sig(padj_Cxcl16_vs_Arg1, -log2FC_Cxcl16_vs_Arg1) & sig(padj_Arg1_vs_Mrc1, log2FC_Arg1_vs_Mrc1) ~ "Arg1",
    sig(padj_Cxcl16_vs_Mrc1, -log2FC_Cxcl16_vs_Mrc1) & sig(padj_Arg1_vs_Mrc1, -log2FC_Arg1_vs_Mrc1) ~ "Mrc1",
    TRUE ~ ""),
  label_gene = gene %in% LABEL_GENES) %>%
  arrange(desc(lfc_Cxcl16))
write.csv(de, file.path(OUTPUT_DIR, "macrophage_subtype_DESeq2.csv"), row.names = FALSE)
cat("\nSubtype markers (up vs both other subtypes, FDR <", FDR_THRESHOLD, "):\n")
print(table(factor(de$marker_of[de$marker_of != ""], levels = MAC_KEY)))
for (k in MAC_KEY) {
  top <- de %>% filter(marker_of == k) %>% arrange(desc(.data[[paste0("lfc_", k)]])) %>% head(20)
  cat(sprintf("  %s+: %s\n", k, paste(sprintf("%s (%.1f)", top$gene, top[[paste0("lfc_", k)]]), collapse = ", ")))
}

# 6a. Cxcl16+ vs each other subtype
d_sc <- de %>% mutate(class = case_when(marker_of == "Cxcl16" ~ "up vs both",
                                        sig(padj_Cxcl16_vs_Arg1, -log2FC_Cxcl16_vs_Arg1) &
                                          sig(padj_Cxcl16_vs_Mrc1, -log2FC_Cxcl16_vs_Mrc1) ~ "down vs both",
                                        TRUE ~ "other"))
lab_sc <- bind_rows(d_sc %>% filter(class == "up vs both") %>% slice_max(lfc_Cxcl16, n = 15),
                    d_sc %>% filter(class == "down vs both") %>%
                      slice_max(pmin(-log2FC_Cxcl16_vs_Arg1, -log2FC_Cxcl16_vs_Mrc1), n = 15),
                    d_sc %>% filter(label_gene)) %>% distinct(gene, .keep_all = TRUE)
p_sc <- ggplot(d_sc, aes(x = log2FC_Cxcl16_vs_Arg1, y = log2FC_Cxcl16_vs_Mrc1)) +
  geom_hline(yintercept = 0, color = "grey70") + geom_vline(xintercept = 0, color = "grey70") +
  geom_point(aes(color = class), size = 1.2, alpha = 0.8) +
  geom_point(data = filter(d_sc, label_gene), shape = 21, size = 3, stroke = 0.6, color = "black") +
  geom_text_repel(data = lab_sc, aes(label = gene), size = 2.6, max.overlaps = 50, min.segment.length = 0) +
  scale_color_manual(values = c("up vs both" = "#B2182B", "down vs both" = "#2166AC", other = "grey75")) +
  labs(title = "Cxcl16+ macrophages vs Arg1+ and Mrc1+ (pseudobulk DESeq2, ~ sample + subtype)",
       subtitle = sprintf("colored = FDR < %g in both contrasts; circled = label-defining genes (circular)", FDR_THRESHOLD),
       x = "log2 FC, Cxcl16+ vs Arg1+", y = "log2 FC, Cxcl16+ vs Mrc1+", color = NULL) +
  theme_publication(base_size = 10)
save_pdf_png(p_sc, file.path(OUTPUT_DIR, "Cxcl16_vs_other_subtypes_scatter"), width = 8, height = 7)

# 6b. Top markers per subtype, per sample (z-scored log2 CPM across macrophage profiles)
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
    labs(title = "Top subtype markers per sample (pseudobulk)", x = NULL, y = NULL) +
    theme_publication(base_size = 9) + theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5))
  save_pdf_png(p_hm, file.path(OUTPUT_DIR, "subtype_markers_heatmap"), width = 8, height = 1.5 + 0.16 * nrow(top_markers))
}

# =============================================================================
# 7. Tumor transcript spillover
# =============================================================================
# Tumor-specific genes: highest tumor mean log2 CPM minus the highest other type,
# among genes well expressed in tumor (above the tumor median)
spec <- mean_lc[, "Tumor"] - apply(mean_lc[, setdiff(TYPES, "Tumor")], 1, max)
cand <- mean_lc[, "Tumor"] > median(mean_lc[, "Tumor"])
tumor_genes <- names(sort(spec[cand], decreasing = TRUE))[seq_len(N_TUMOR_GENES)]
cat("\nTumor-specific genes (tumor minus highest other type, log2 CPM):\n")
print(round(spec[tumor_genes], 2))
cat("\nCxcl16 mean pseudobulk log2 CPM by type:\n")
print(round(mean_lc["Cxcl16", ], 2))

# Fraction of each macrophage's neighbors (K_NN within RADIUS) that are tumor cells
mac_cells <- which(cm$celltype %in% MAC_TYPES)
mac_ids <- rownames(cm)[mac_cells]
tumor_nb <- setNames(numeric(length(mac_ids)), mac_ids)
for (s in levels(meta$sample)) {
  all_s <- which(meta$sample == s)
  q <- mac_ids[cm$sample[mac_cells] == s]
  if (length(q) == 0) next
  nn <- get.knnx(xy[all_s, ], xy[q, , drop = FALSE], k = K_NN + 1)       # first neighbor = the cell itself
  idx <- nn$nn.index[, -1, drop = FALSE]; d <- nn$nn.dist[, -1, drop = FALSE]
  is_t <- matrix(meta$Tier1_celltype[all_s][idx] == "Tumor", nrow = nrow(idx))
  within <- d <= RADIUS
  tumor_nb[q] <- rowSums(is_t & within) / pmax(rowSums(within), 1)
}

sp <- data.frame(cell = mac_ids, sample = cm$sample[mac_cells], condition = cm$condition[mac_cells],
                 celltype = factor(cm$celltype[mac_cells], levels = MAC_TYPES),
                 tumor_nb_frac = tumor_nb,
                 tumor_gene_frac = colSums(counts[tumor_genes, mac_cells]) / pmax(lib[mac_cells], 1),
                 cxcl16_detected = counts["Cxcl16", mac_cells] > 0,
                 cxcl16_cp10k = 1e4 * counts["Cxcl16", mac_cells] / pmax(lib[mac_cells], 1)) %>%
  mutate(tumor_nb_bin = cut(tumor_nb_frac, TUMOR_NB_BREAKS, labels = TUMOR_NB_LABELS))
sp_sum <- sp %>%
  group_by(sample, condition, celltype, tumor_nb_bin) %>%
  summarise(n_cells = n(), pct_tumor_gene_counts = 100 * mean(tumor_gene_frac),
            pct_cxcl16_detected = 100 * mean(cxcl16_detected), cxcl16_cp10k = mean(cxcl16_cp10k),
            .groups = "drop") %>%
  filter(n_cells >= MIN_CELLS_PER_SAMPLE)
write.csv(sp_sum, file.path(OUTPUT_DIR, "spillover_by_tumor_contact.csv"), row.names = FALSE)
cat("\nShare of each macrophage subtype by tumor-neighbor bin (%):\n")
print(round(100 * prop.table(table(sp$celltype, sp$tumor_nb_bin), 1), 1))

SP_METRICS <- c(pct_tumor_gene_counts = "% counts from tumor-specific genes",
                pct_cxcl16_detected = "% cells with Cxcl16 detected",
                cxcl16_cp10k = "Cxcl16 counts per 10k")
d_sp <- sp_sum %>% pivot_longer(all_of(names(SP_METRICS)), names_to = "metric") %>%
  mutate(metric = factor(SP_METRICS[metric], levels = SP_METRICS))
p_sp2 <- ggplot(d_sp, aes(x = tumor_nb_bin, y = value, color = celltype, group = celltype)) +
  stat_summary(fun = mean, geom = "line", linewidth = 0.8) +
  geom_point(position = position_dodge(width = 0.4), size = 1, alpha = 0.6) +
  facet_wrap(~ metric, scales = "free_y", nrow = 1) +
  scale_color_manual(values = MAC_COLORS) +
  labs(title = "Tumor transcript spillover check: macrophages by tumor contact",
       subtitle = sprintf("x = fraction of spatial neighbors (k = %d, <= %g um) that are tumor; points = samples (>= %d cells), line = mean",
                          K_NN, RADIUS, MIN_CELLS_PER_SAMPLE),
       x = "Tumor neighbors", y = NULL, color = NULL) +
  theme_publication(base_size = 10)
save_pdf_png(p_sp2, file.path(OUTPUT_DIR, "spillover_by_tumor_contact"), width = 13, height = 4.5)

writeLines(capture.output(sessionInfo()), file.path(OUTPUT_DIR, "sessionInfo.txt"))
cat("\nOutputs saved to:", OUTPUT_DIR, "\nDone.\n")
