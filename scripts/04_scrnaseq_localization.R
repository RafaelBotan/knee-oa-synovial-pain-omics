#!/usr/bin/env Rscript
# ==============================================================================
# 06_scrnaseq.R
# Phase 6: scRNA-seq Analysis (GSE176308)
# Seurat pipeline on synovial fibroblasts from knee OA
# 3 samples: EndStage_OA_painful, Early_OA_painful, Early_OA_non-painful
# Goal: Prove pain signature is fibroblast-centered (not cell composition artifact)
# Identify which fibroblast subtypes express pain genes
# Seed: 20260312
# ==============================================================================

set.seed(20260312)

suppressPackageStartupMessages({
    library(Seurat)
    library(ggplot2)
    library(dplyr)
    library(patchwork)
})

cat("=== PHASE 6: scRNA-seq Analysis (GSE176308) ===\n")
cat("Date:", as.character(Sys.time()), "\n\n")

dir.create("results/tables", recursive = TRUE, showWarnings = FALSE)
dir.create("results/figures", recursive = TRUE, showWarnings = FALSE)

# Load pain signature
disc <- readRDS("data/processed/GSE99662_deseq2_results.rds")
pain_up_genes <- disc$pain_up$gene_symbol[!is.na(disc$pain_up$gene_symbol)]
pain_down_genes <- disc$pain_down$gene_symbol[!is.na(disc$pain_down$gene_symbol)]
cat("Pain signature:", length(pain_up_genes), "UP,", length(pain_down_genes), "DOWN\n\n")

# ==============================================================================
# 6A. Load 10X data
# ==============================================================================
cat("--- 6A. Loading 10X data ---\n")

data_dir <- "data/raw/GSE176308"
samples <- list(
    EndStage_OA_painful = list(
        barcodes = file.path(data_dir, "GSM5362559_sample1_barcodes.tsv.gz"),
        features = file.path(data_dir, "GSM5362559_sample1_features.tsv.gz"),
        matrix   = file.path(data_dir, "GSM5362559_sample1_matrix.mtx.gz")
    ),
    Early_OA_painful = list(
        barcodes = file.path(data_dir, "GSM5362560_sample3_barcodes.tsv.gz"),
        features = file.path(data_dir, "GSM5362560_sample3_features.tsv.gz"),
        matrix   = file.path(data_dir, "GSM5362560_sample3_matrix.mtx.gz")
    ),
    Early_OA_nonpainful = list(
        barcodes = file.path(data_dir, "GSM5362561_sample4_barcodes.tsv.gz"),
        features = file.path(data_dir, "GSM5362561_sample4_features.tsv.gz"),
        matrix   = file.path(data_dir, "GSM5362561_sample4_matrix.mtx.gz")
    )
)

seurat_list <- list()
for (sample_name in names(samples)) {
    cat(sprintf("  Loading %s...\n", sample_name))

    # Read individual 10X files
    barcodes <- read.table(samples[[sample_name]]$barcodes, header = FALSE, stringsAsFactors = FALSE)
    features <- read.table(samples[[sample_name]]$features, header = FALSE, stringsAsFactors = FALSE, sep = "\t")
    mat <- Matrix::readMM(samples[[sample_name]]$matrix)

    # Set names
    rownames(mat) <- make.unique(features$V2)  # Gene symbols
    colnames(mat) <- paste0(sample_name, "_", barcodes$V1)

    cat(sprintf("    %d genes x %d cells\n", nrow(mat), ncol(mat)))

    # Create Seurat object
    obj <- CreateSeuratObject(counts = mat, project = sample_name, min.cells = 3, min.features = 200)
    obj$sample <- sample_name
    obj$condition <- ifelse(grepl("nonpainful", sample_name), "non_painful",
                            ifelse(grepl("Early", sample_name), "early_OA_painful", "endstage_OA_painful"))
    obj$pain_status <- ifelse(grepl("nonpainful", sample_name), "non_painful", "painful")
    obj$oa_stage <- ifelse(grepl("EndStage", sample_name), "end_stage", "early")

    # MT genes
    obj[["percent.mt"]] <- PercentageFeatureSet(obj, pattern = "^MT-")

    seurat_list[[sample_name]] <- obj
    cat(sprintf("    After filter: %d cells\n", ncol(obj)))
}

# ==============================================================================
# 6B. QC filtering
# ==============================================================================
cat("\n--- 6B. QC Filtering ---\n")

for (i in seq_along(seurat_list)) {
    obj <- seurat_list[[i]]
    cat(sprintf("  %s: median UMI=%.0f, median genes=%.0f, median MT=%.1f%%\n",
        names(seurat_list)[i],
        median(obj$nCount_RNA),
        median(obj$nFeature_RNA),
        median(obj$percent.mt)))

    # Standard QC thresholds
    seurat_list[[i]] <- subset(obj,
        nFeature_RNA > 200 &
        nFeature_RNA < 6000 &
        percent.mt < 20 &
        nCount_RNA > 500
    )
    cat(sprintf("    After QC: %d cells\n", ncol(seurat_list[[i]])))
}

# ==============================================================================
# 6C. Merge, Normalize, and Integrate
# ==============================================================================
cat("\n--- 6C. Merge and Normalize ---\n")

# Merge all objects
combined <- merge(seurat_list[[1]], y = seurat_list[2:length(seurat_list)],
                   add.cell.ids = NULL, project = "GSE176308")
cat("  Merged:", ncol(combined), "cells\n")

# Standard Seurat workflow
# JoinLayers required for Seurat 5 after merge
combined <- JoinLayers(combined)
combined <- NormalizeData(combined, verbose = FALSE)
combined <- FindVariableFeatures(combined, selection.method = "vst",
                                  nfeatures = 2000, verbose = FALSE)
combined <- ScaleData(combined, verbose = FALSE)
combined <- RunPCA(combined, npcs = 30, verbose = FALSE)

# Check for batch effects via PCA
cat("  PCA complete\n")

# Simple integration using Harmony if available, otherwise CCA
if (requireNamespace("harmony", quietly = TRUE)) {
    cat("  Integrating with Harmony...\n")
    library(harmony)
    combined <- RunHarmony(combined, "sample", verbose = FALSE)
    combined <- FindNeighbors(combined, dims = 1:20, reduction = "harmony", verbose = FALSE)
    combined <- RunUMAP(combined, dims = 1:20, reduction = "harmony", verbose = FALSE)
    reduction_used <- "harmony"
} else {
    cat("  Harmony not available, using PCA directly\n")
    combined <- FindNeighbors(combined, dims = 1:20, verbose = FALSE)
    combined <- RunUMAP(combined, dims = 1:20, verbose = FALSE)
    reduction_used <- "pca"
}

combined <- FindClusters(combined, resolution = 0.5, verbose = FALSE)
cat("  Clusters:", length(unique(Idents(combined))), "\n")

# ==============================================================================
# 6D. Pain Signature Scoring
# ==============================================================================
cat("\n--- 6D. Pain Signature Scoring ---\n")

# Check gene overlap
genes_in_data <- rownames(combined)
pain_up_found <- intersect(pain_up_genes, genes_in_data)
pain_down_found <- intersect(pain_down_genes, genes_in_data)
cat("  Pain UP genes found:", length(pain_up_found), "/", length(pain_up_genes), "\n")
cat("  Pain DOWN genes found:", length(pain_down_found), "/", length(pain_down_genes), "\n")

# AddModuleScore for pain signature
if (length(pain_up_found) >= 5) {
    combined <- AddModuleScore(combined, features = list(pain_up_found),
                                name = "pain_UP_score", ctrl = 100)
    cat("  Pain UP module score added\n")
}

if (length(pain_down_found) >= 2) {
    combined <- AddModuleScore(combined, features = list(pain_down_found),
                                name = "pain_DOWN_score", ctrl = min(50, length(pain_down_found) * 10))
    cat("  Pain DOWN module score added\n")
}

# Combined pain score (UP - DOWN)
if ("pain_UP_score1" %in% colnames(combined@meta.data)) {
    if ("pain_DOWN_score1" %in% colnames(combined@meta.data)) {
        combined$pain_net_score <- combined$pain_UP_score1 - combined$pain_DOWN_score1
    } else {
        combined$pain_net_score <- combined$pain_UP_score1
    }
}

# ==============================================================================
# 6E. Compare pain scores across conditions
# ==============================================================================
cat("\n--- 6E. Pain Score Comparison ---\n")

if ("pain_UP_score1" %in% colnames(combined@meta.data)) {
    # Per condition
    cat("  Mean pain_UP score by condition:\n")
    for (cond in unique(combined$condition)) {
        cells <- WhichCells(combined, expression = condition == cond)
        mean_score <- mean(combined$pain_UP_score1[cells])
        cat(sprintf("    %s: %.4f (n=%d cells)\n", cond, mean_score, length(cells)))
    }

    # Statistical test: painful vs non-painful
    painful_scores <- combined$pain_UP_score1[combined$pain_status == "painful"]
    nonpainful_scores <- combined$pain_UP_score1[combined$pain_status == "non_painful"]
    wt <- wilcox.test(painful_scores, nonpainful_scores)
    cat(sprintf("\n  Wilcoxon pain_UP (painful vs non-painful): p = %.2e\n", wt$p.value))

    # Per cluster
    cat("\n  Pain score by cluster:\n")
    cluster_scores <- combined@meta.data %>%
        group_by(seurat_clusters) %>%
        summarise(
            n_cells = n(),
            mean_pain_UP = mean(pain_UP_score1, na.rm = TRUE),
            .groups = "drop"
        ) %>%
        arrange(desc(mean_pain_UP))
    print(as.data.frame(cluster_scores))
}

# ==============================================================================
# Save early (before markers, in case of errors)
# ==============================================================================
saveRDS(combined, "data/processed/GSE176308_seurat.rds")
cat("  Seurat object saved\n")

# ==============================================================================
# 6F. Fibroblast subtype markers
# ==============================================================================
cat("\n--- 6F. Cluster Markers ---\n")

# Find markers for each cluster
Idents(combined) <- "seurat_clusters"
markers <- FindAllMarkers(combined, only.pos = TRUE, min.pct = 0.25,
                           logfc.threshold = 0.25, verbose = FALSE)
cat("  Total markers found:", nrow(markers), "\n")

if (nrow(markers) > 0) {
    # Top markers per cluster
    top_markers <- markers %>%
        group_by(cluster) %>%
        slice_max(avg_log2FC, n = 5) %>%
        ungroup()

    cat("  Top 5 markers per cluster:\n")
    for (cl in sort(unique(top_markers$cluster))) {
        cl_markers <- top_markers$gene[top_markers$cluster == cl]
        cat(sprintf("    Cluster %s: %s\n", cl, paste(cl_markers, collapse = ", ")))
    }
} else {
    cat("  WARNING: No markers found\n")
}

# Check known fibroblast subtype markers
fibro_markers <- list(
    lining = c("PRG4", "CLIC5", "TSPAN15"),
    sublining_inflammatory = c("CXCL12", "CCL2", "IL6", "HAS1"),
    sublining_destructive = c("MMP1", "MMP3", "MMP13", "ADAMTS5"),
    sublining_fibrotic = c("COL1A1", "COL3A1", "ACTA2", "FN1")
)

cat("\n  Known fibroblast subtype markers per cluster:\n")
for (subtype in names(fibro_markers)) {
    present_markers <- intersect(fibro_markers[[subtype]], genes_in_data)
    if (length(present_markers) >= 2) {
        combined <- AddModuleScore(combined, features = list(present_markers),
                                    name = paste0(subtype, "_score"),
                                    ctrl = min(50, length(present_markers) * 10))
        cat(sprintf("    %s: %d/%d markers found\n", subtype,
            length(present_markers), length(fibro_markers[[subtype]])))
    }
}

# ==============================================================================
# 6G. Pain signature genes — individual expression
# ==============================================================================
cat("\n--- 6G. Individual Pain Gene Expression ---\n")

pain_genes_expr <- data.frame()
for (gene in pain_up_found) {
    expr_vals <- GetAssayData(combined, layer = "data")[gene, ]
    for (cond in unique(combined$condition)) {
        cells <- which(combined$condition == cond)
        pain_genes_expr <- rbind(pain_genes_expr, data.frame(
            gene = gene,
            condition = cond,
            pct_expressing = mean(expr_vals[cells] > 0) * 100,
            mean_expr = mean(expr_vals[cells]),
            stringsAsFactors = FALSE
        ))
    }
}

write.csv(pain_genes_expr, "results/tables/GSE176308_pain_gene_expression.csv",
          row.names = FALSE)

# Which pain genes are most differentially expressed between painful and non-painful?
cat("  Pain genes enriched in painful vs non-painful:\n")
if (length(pain_up_found) >= 3) {
    Idents(combined) <- "pain_status"
    pain_de <- FindMarkers(combined, ident.1 = "painful", ident.2 = "non_painful",
                            features = pain_up_found, verbose = FALSE)
    pain_de$gene <- rownames(pain_de)
    pain_de_sig <- pain_de[pain_de$p_val_adj < 0.05, ]
    if (nrow(pain_de_sig) > 0) {
        cat("  Significant pain genes (padj<0.05):\n")
        print(pain_de_sig[order(pain_de_sig$avg_log2FC, decreasing = TRUE),
              c("gene", "avg_log2FC", "pct.1", "pct.2", "p_val_adj")])
    } else {
        cat("  No individual pain genes reach padj<0.05\n")
        cat("  Top by nominal p-value:\n")
        print(head(pain_de[order(pain_de$p_val), c("gene", "avg_log2FC", "pct.1", "pct.2", "p_val")], 10))
    }
    write.csv(pain_de, "results/tables/GSE176308_pain_gene_DE.csv", row.names = FALSE)
    Idents(combined) <- "seurat_clusters"
}

# ==============================================================================
# Save results
# ==============================================================================
cat("\n--- Saving results ---\n")

saveRDS(combined, "data/processed/GSE176308_seurat.rds")
if (nrow(markers) > 0) {
    write.csv(markers, "results/tables/GSE176308_cluster_markers.csv", row.names = FALSE)
}
write.csv(combined@meta.data, "results/tables/GSE176308_metadata.csv", row.names = FALSE)

# ==============================================================================
# FIGURES
# ==============================================================================
cat("\n--- Generating Figures ---\n")

# Fig 4A: UMAP by condition
p1 <- DimPlot(combined, group.by = "condition", pt.size = 0.3,
              cols = c("endstage_OA_painful" = "#B2182B",
                       "early_OA_painful" = "#FDB863",
                       "non_painful" = "#4393C3")) +
    labs(title = "scRNA-seq Synovial Fibroblasts",
         subtitle = "GSE176308 | Colored by condition") +
    theme(plot.title = element_text(face = "bold"))

# Fig 4B: UMAP by cluster
p2 <- DimPlot(combined, group.by = "seurat_clusters", pt.size = 0.3, label = TRUE) +
    labs(title = "Fibroblast Clusters") +
    theme(plot.title = element_text(face = "bold"))

# Fig 4C: Pain UP score on UMAP
if ("pain_UP_score1" %in% colnames(combined@meta.data)) {
    p3 <- FeaturePlot(combined, features = "pain_UP_score1", pt.size = 0.3) +
        scale_color_viridis_c(option = "magma") +
        labs(title = "Pain Signature Score (UP genes)") +
        theme(plot.title = element_text(face = "bold"))
} else {
    p3 <- ggplot() + theme_void() + labs(title = "Pain score not available")
}

# Composite figure
p_composite <- (p1 | p2) / p3
ggsave("results/figures/fig4_scrnaseq_umap.pdf", p_composite,
       width = 14, height = 12, dpi = 300)
ggsave("results/figures/fig4_scrnaseq_umap.png", p_composite,
       width = 14, height = 12, dpi = 300)
cat("  Saved: fig4_scrnaseq_umap\n")

# Fig 4D: Pain score violin by condition
if ("pain_UP_score1" %in% colnames(combined@meta.data)) {
    p_violin <- VlnPlot(combined, features = "pain_UP_score1",
                         group.by = "condition", pt.size = 0) +
        labs(title = "Pain Module Score by Condition",
             y = "Pain UP Score") +
        scale_fill_manual(values = c("endstage_OA_painful" = "#B2182B",
                                      "early_OA_painful" = "#FDB863",
                                      "non_painful" = "#4393C3")) +
        theme(plot.title = element_text(face = "bold"),
              legend.position = "none")

    ggsave("results/figures/fig4d_scrnaseq_pain_violin.pdf", p_violin,
           width = 7, height = 5, dpi = 300)
    ggsave("results/figures/fig4d_scrnaseq_pain_violin.png", p_violin,
           width = 7, height = 5, dpi = 300)
    cat("  Saved: fig4d_scrnaseq_pain_violin\n")
}

# Fig 4E: Pain score by cluster
if ("pain_UP_score1" %in% colnames(combined@meta.data)) {
    p_cluster_violin <- VlnPlot(combined, features = "pain_UP_score1",
                                 group.by = "seurat_clusters", pt.size = 0) +
        labs(title = "Pain Score by Fibroblast Cluster",
             y = "Pain UP Score") +
        theme(plot.title = element_text(face = "bold"),
              legend.position = "none")

    ggsave("results/figures/fig4e_scrnaseq_pain_by_cluster.pdf", p_cluster_violin,
           width = 8, height = 5, dpi = 300)
    ggsave("results/figures/fig4e_scrnaseq_pain_by_cluster.png", p_cluster_violin,
           width = 8, height = 5, dpi = 300)
    cat("  Saved: fig4e_scrnaseq_pain_by_cluster\n")
}

# Fig 4F: Dot plot of key pain genes
key_genes <- c("SFRP1", "CPE", "KSR1", "DUSP4", "IGF1", "ABCC9", "ADCY3",
               "INHBB", "SYNPO2", "PTPRU")
key_genes_present <- intersect(key_genes, genes_in_data)
if (length(key_genes_present) >= 3) {
    Idents(combined) <- "condition"
    p_dot <- DotPlot(combined, features = key_genes_present) +
        coord_flip() +
        labs(title = "Key Pain Genes Across Conditions") +
        theme(plot.title = element_text(face = "bold"),
              axis.text.x = element_text(angle = 45, hjust = 1))

    ggsave("results/figures/fig4f_scrnaseq_dotplot.pdf", p_dot,
           width = 8, height = 6, dpi = 300)
    ggsave("results/figures/fig4f_scrnaseq_dotplot.png", p_dot,
           width = 8, height = 6, dpi = 300)
    cat("  Saved: fig4f_scrnaseq_dotplot\n")
    Idents(combined) <- "seurat_clusters"
}

# ==============================================================================
# Summary
# ==============================================================================
cat("\n=== PHASE 6 SUMMARY ===\n")
cat("Dataset: GSE176308 (scRNA-seq, synovial fibroblasts)\n")
cat("Samples: EndStage_OA_painful, Early_OA_painful, Early_OA_non-painful\n")
cat("Total cells after QC:", ncol(combined), "\n")
cat("Clusters:", length(unique(Idents(combined))), "\n")
cat("Pain UP genes in data:", length(pain_up_found), "/", length(pain_up_genes), "\n")
if ("pain_UP_score1" %in% colnames(combined@meta.data)) {
    cat("Pain score comparison (painful vs non-painful):\n")
    cat("  Wilcoxon p =", signif(wt$p.value, 4), "\n")
}

cat("\nPhase 6 complete:", as.character(Sys.time()), "\n")
writeLines(capture.output(sessionInfo()), "results/logs/06_session_info.txt")
