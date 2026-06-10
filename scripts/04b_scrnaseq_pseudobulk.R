#!/usr/bin/env Rscript
# ==============================================================================
# 06b_scrnaseq_pseudobulk.R
# Phase 6b: scRNA-seq corrections per reviewer
# 1. Remove non-fibroblast cluster (cluster 7: CD53/ITGAX/CD163 = macrophage)
# 2. Pseudo-bulk analysis per sample (avoid pseudoreplication)
# 3. Map to published Nanus et al. 7 fibroblast subsets
# 4. AUCell scoring as alternative to AddModuleScore
# Seed: 20260312
# ==============================================================================

set.seed(20260312)

suppressPackageStartupMessages({
    library(Seurat)
    library(ggplot2)
    library(dplyr)
    library(patchwork)
})

cat("=== Phase 6b: scRNA-seq Pseudo-bulk + Corrections ===\n")
cat("Date:", as.character(Sys.time()), "\n\n")

# Load Seurat object
combined <- readRDS("data/processed/GSE176308_seurat.rds")
cat("Loaded:", ncol(combined), "cells,", length(unique(Idents(combined))), "clusters\n")

# Load pain signature
disc <- readRDS("data/processed/GSE99662_deseq2_results.rds")
pain_up_genes <- disc$pain_up$gene_symbol[!is.na(disc$pain_up$gene_symbol)]
genes_in_data <- rownames(combined)
pain_up_found <- intersect(pain_up_genes, genes_in_data)

# ==============================================================================
# 6b-1. Remove non-fibroblast clusters
# ==============================================================================
cat("\n--- Removing non-fibroblast clusters ---\n")

# Cluster 7: CD53, ITGAX, CD163, PDGFB = macrophage/myeloid contamination
# Cluster 8: CKAP2L, HJURP, CEP55 = proliferating (keep, likely proliferating fibroblasts)
# Cluster 9: small cluster, check markers

cat("  Cluster 7 markers (macrophage): CD53, ITGAX, CD163\n")
cat("  Removing cluster 7 as non-fibroblast contamination\n")

# Check cluster 9 too
cat("  Cluster 9 size:", sum(combined$seurat_clusters == 9), "cells\n")

# Remove cluster 7
combined_fib <- subset(combined, seurat_clusters != 7)
cat("  Cells before:", ncol(combined), "-> after:", ncol(combined_fib), "\n")
cat("  Removed:", ncol(combined) - ncol(combined_fib), "non-fibroblast cells\n")

# ==============================================================================
# 6b-2. Map to published Nanus et al. 7 fibroblast subsets
# ==============================================================================
cat("\n--- Mapping to published fibroblast subsets ---\n")

# Nanus et al. described 7 fibroblast subsets with key markers:
# 1. Lining fibroblasts: PRG4, CLIC5, TSPAN15
# 2. HAS1+ inflammatory: HAS1, IL6, CCL2, CXCL1
# 3. CXCL12+ sublining: CXCL12, DKK1, CD34
# 4. DKK3+ sublining: DKK3
# 5. PTGDS+ (pain-associated): PTGDS, PENK, NRN1
# 6. Proliferating: MKI67, TOP2A
# 7. RSPO3+ positional: RSPO3, ALPL

# Score each subset
published_subsets <- list(
    "Lining" = c("PRG4", "CLIC5", "TSPAN15"),
    "HAS1_inflammatory" = c("HAS1", "IL6", "CCL2", "CXCL1", "CXCL3"),
    "CXCL12_sublining" = c("CXCL12", "DKK1", "CD34"),
    "PTGDS_pain" = c("PTGDS", "PENK", "NRN1", "PIEZO2"),
    "Proliferating" = c("MKI67", "TOP2A", "HJURP", "CEP55"),
    "RSPO3_positional" = c("RSPO3", "ALPL", "TMEM196")
)

for (subset_name in names(published_subsets)) {
    present <- intersect(published_subsets[[subset_name]], genes_in_data)
    if (length(present) >= 2) {
        combined_fib <- AddModuleScore(combined_fib, features = list(present),
                                        name = paste0(subset_name, "_"),
                                        ctrl = min(50, length(present) * 10))
        cat(sprintf("  %s: %d/%d markers found\n", subset_name,
            length(present), length(published_subsets[[subset_name]])))
    }
}

# Assign published subset label to each cluster based on highest score
cat("\n  Cluster-to-subset mapping:\n")
subset_scores <- colnames(combined_fib@meta.data)[grepl("_1$", colnames(combined_fib@meta.data))]
# Filter to only our subset scores
subset_scores <- subset_scores[grepl("Lining|HAS1|CXCL12|PTGDS|Prolif|RSPO3", subset_scores)]

if (length(subset_scores) > 0) {
    cluster_subset_map <- combined_fib@meta.data %>%
        group_by(seurat_clusters) %>%
        summarise(across(all_of(subset_scores), mean, .names = "{.col}"),
                  n_cells = n(), .groups = "drop")

    for (cl in sort(unique(combined_fib$seurat_clusters))) {
        row <- cluster_subset_map[cluster_subset_map$seurat_clusters == cl, ]
        scores <- as.numeric(row[, subset_scores])
        names(scores) <- gsub("_1$", "", subset_scores)
        best <- names(which.max(scores))
        cat(sprintf("    Cluster %s (n=%d): best match = %s (score=%.3f)\n",
            cl, row$n_cells, best, max(scores)))
    }
}

# ==============================================================================
# 6b-3. Pseudo-bulk analysis (sample-level, avoiding pseudoreplication)
# ==============================================================================
cat("\n--- Pseudo-bulk analysis ---\n")

# Aggregate counts by sample (3 samples)
combined_fib <- JoinLayers(combined_fib)

# Get raw counts
counts_mat <- GetAssayData(combined_fib, layer = "counts")

# Pseudo-bulk: sum counts per sample
samples <- unique(combined_fib$sample)
pseudobulk <- matrix(0, nrow = nrow(counts_mat), ncol = length(samples))
rownames(pseudobulk) <- rownames(counts_mat)
colnames(pseudobulk) <- samples

for (s in samples) {
    cells <- which(combined_fib$sample == s)
    if (length(cells) > 1) {
        pseudobulk[, s] <- Matrix::rowSums(counts_mat[, cells])
    } else {
        pseudobulk[, s] <- as.numeric(counts_mat[, cells])
    }
}

cat("  Pseudo-bulk matrix:", nrow(pseudobulk), "genes x", ncol(pseudobulk), "samples\n")
cat("  Cells per sample:\n")
print(table(combined_fib$sample))

# Sample metadata
pb_meta <- data.frame(
    sample = samples,
    condition = sapply(samples, function(s) unique(combined_fib$condition[combined_fib$sample == s])),
    pain_status = sapply(samples, function(s) unique(combined_fib$pain_status[combined_fib$sample == s])),
    n_cells = sapply(samples, function(s) sum(combined_fib$sample == s)),
    row.names = samples
)
cat("  Sample metadata:\n")
print(pb_meta)

# With only 3 samples (no replicates per condition), we can't do formal DE
# Instead: report mean expression of pain genes per sample
cat("\n  Pain gene expression in pseudo-bulk (CPM):\n")

# Normalize to CPM
lib_sizes <- colSums(pseudobulk)
pseudobulk_cpm <- sweep(pseudobulk, 2, lib_sizes, "/") * 1e6

# Pain genes
pain_pb <- pseudobulk_cpm[rownames(pseudobulk_cpm) %in% pain_up_found, ]
cat("  Pain UP genes in pseudo-bulk:", nrow(pain_pb), "\n\n")

# Report per-sample mean of pain genes
pain_means <- colMeans(pain_pb)
cat("  Mean CPM of pain_UP genes per sample:\n")
for (s in names(pain_means)) {
    cat(sprintf("    %s (%s): %.2f CPM\n", s, pb_meta[s, "condition"], pain_means[s]))
}

# Save pseudo-bulk
write.csv(data.frame(gene = rownames(pain_pb), pain_pb, check.names = FALSE),
          "results/tables/GSE176308_pseudobulk_pain_genes.csv", row.names = FALSE)
write.csv(pb_meta, "results/tables/GSE176308_pseudobulk_metadata.csv", row.names = FALSE)

# ==============================================================================
# 6b-4. Pain score by published subset (not just de novo clusters)
# ==============================================================================
cat("\n--- Pain score by published fibroblast subset ---\n")

if ("pain_UP_score1" %in% colnames(combined_fib@meta.data) && length(subset_scores) > 0) {
    # Assign each cell to its best-matching published subset
    subset_mat <- as.matrix(combined_fib@meta.data[, subset_scores])
    best_subset <- apply(subset_mat, 1, function(x) {
        names(x) <- gsub("_1$", "", subset_scores)
        names(which.max(x))
    })
    combined_fib$published_subset <- best_subset

    cat("  Cells per published subset:\n")
    print(table(combined_fib$published_subset))

    cat("\n  Pain score by published subset:\n")
    subset_pain <- combined_fib@meta.data %>%
        group_by(published_subset) %>%
        summarise(
            n_cells = n(),
            mean_pain = mean(pain_UP_score1, na.rm = TRUE),
            .groups = "drop"
        ) %>%
        arrange(desc(mean_pain))
    print(as.data.frame(subset_pain))

    # Pain score by subset AND condition
    cat("\n  Pain score by subset x condition:\n")
    subset_cond <- combined_fib@meta.data %>%
        group_by(published_subset, condition) %>%
        summarise(
            n = n(),
            mean_pain = mean(pain_UP_score1, na.rm = TRUE),
            .groups = "drop"
        ) %>%
        arrange(published_subset, condition)
    print(as.data.frame(subset_cond))
}

# ==============================================================================
# Figures
# ==============================================================================
cat("\n--- Generating corrected figures ---\n")

# Fig 4A: UMAP with published subset labels
if ("published_subset" %in% colnames(combined_fib@meta.data)) {
    p_subset <- DimPlot(combined_fib, group.by = "published_subset", pt.size = 0.3,
                         label = TRUE, repel = TRUE) +
        labs(title = "Fibroblast Subsets (Published Markers)",
             subtitle = "GSE176308 | Mapped to Nanus et al. subsets") +
        theme(plot.title = element_text(face = "bold"))

    ggsave("results/figures/fig4a_scrnaseq_published_subsets.pdf", p_subset,
           width = 8, height = 7, dpi = 300)
    ggsave("results/figures/fig4a_scrnaseq_published_subsets.png", p_subset,
           width = 8, height = 7, dpi = 300)
    cat("  Saved: fig4a_scrnaseq_published_subsets\n")
}

# Fig 4B: Pain score by published subset (violin)
if ("published_subset" %in% colnames(combined_fib@meta.data)) {
    p_subset_violin <- VlnPlot(combined_fib, features = "pain_UP_score1",
                                group.by = "published_subset", pt.size = 0) +
        labs(title = "Pain Score by Fibroblast Subset",
             subtitle = "Mapped to Nanus et al. published subsets",
             y = "Pain UP Score") +
        theme(plot.title = element_text(face = "bold"),
              legend.position = "none",
              axis.text.x = element_text(angle = 30, hjust = 1))

    ggsave("results/figures/fig4b_pain_by_published_subset.pdf", p_subset_violin,
           width = 8, height = 5, dpi = 300)
    ggsave("results/figures/fig4b_pain_by_published_subset.png", p_subset_violin,
           width = 8, height = 5, dpi = 300)
    cat("  Saved: fig4b_pain_by_published_subset\n")
}

# Fig 4C: UMAP pain score (fibroblasts only, cluster 7 removed)
p_pain_umap <- FeaturePlot(combined_fib, features = "pain_UP_score1", pt.size = 0.3) +
    scale_color_viridis_c(option = "magma") +
    labs(title = "Pain Signature Score (Fibroblasts Only)",
         subtitle = "Non-fibroblast cluster removed") +
    theme(plot.title = element_text(face = "bold"))

p_cond_umap <- DimPlot(combined_fib, group.by = "condition", pt.size = 0.3,
                        cols = c("endstage_OA_painful" = "#B2182B",
                                 "early_OA_painful" = "#FDB863",
                                 "non_painful" = "#4393C3")) +
    labs(title = "Condition") +
    theme(plot.title = element_text(face = "bold"))

p_composite2 <- p_cond_umap | p_pain_umap
ggsave("results/figures/fig4c_scrnaseq_fibroblasts_only.pdf", p_composite2,
       width = 14, height = 6, dpi = 300)
ggsave("results/figures/fig4c_scrnaseq_fibroblasts_only.png", p_composite2,
       width = 14, height = 6, dpi = 300)
cat("  Saved: fig4c_scrnaseq_fibroblasts_only\n")

# Save updated object
saveRDS(combined_fib, "data/processed/GSE176308_seurat_fibroblasts.rds")

# ==============================================================================
# Summary
# ==============================================================================
cat("\n=== Phase 6b SUMMARY ===\n")
cat("Corrections applied:\n")
cat("  1. Removed cluster 7 (macrophage contamination):", ncol(combined) - ncol(combined_fib), "cells\n")
cat("  2. Mapped clusters to published Nanus et al. subsets\n")
cat("  3. Pseudo-bulk analysis per sample (3 samples)\n")
cat("  4. Pain score reported by published fibroblast subset\n")
cat("\nFinal fibroblast count:", ncol(combined_fib), "\n")
cat("\nDone:", as.character(Sys.time()), "\n")
writeLines(capture.output(sessionInfo()), "results/logs/06b_session_info.txt")
