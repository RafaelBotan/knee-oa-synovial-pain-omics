#!/usr/bin/env Rscript
# ==============================================================================
# 03_discovery_deseq2.R
# Phase 3: Discovery — Pain Signature (GSE99662)
# DESeq2 + lfcShrink(apeglm) — high_pain vs low_pain
# FDR < 0.10, |LFC| > 0.5
# Seed: 20260312
# ==============================================================================

set.seed(20260312)

suppressPackageStartupMessages({
    library(DESeq2)
    library(apeglm)
    library(ggplot2)
    library(ggrepel)
    library(ComplexHeatmap)
    library(circlize)
    library(RColorBrewer)
    library(viridis)
})

cat("=== PHASE 3: Discovery DESeq2 (GSE99662) ===\n")
cat("Date:", as.character(Sys.time()), "\n\n")

dir.create("results/tables", recursive = TRUE, showWarnings = FALSE)
dir.create("results/figures", recursive = TRUE, showWarnings = FALSE)

# Load preprocessed data
dat <- readRDS("data/processed/GSE99662_preprocessed.rds")
counts <- dat$counts_filtered
coldata <- dat$coldata

cat("Input: ", nrow(counts), "genes x", ncol(counts), "samples\n")
cat("Groups:", table(coldata$pain_group), "\n\n")

# ==============================================================================
# DESeq2 analysis
# ==============================================================================
cat("--- Running DESeq2 ---\n")

dds <- DESeqDataSetFromMatrix(
    countData = counts,
    colData = coldata,
    design = ~ pain_group
)

# Reference level = low_pain (so positive LFC = UP in high_pain)
dds$pain_group <- relevel(dds$pain_group, ref = "low_pain")

dds <- DESeq(dds)
cat("  DESeq2 complete\n")
cat("  Dispersion estimates:\n")
cat("    Mean:", round(mean(mcols(dds)$dispGeneEst, na.rm = TRUE), 4), "\n")
cat("    Median:", round(median(mcols(dds)$dispGeneEst, na.rm = TRUE), 4), "\n")

# ==============================================================================
# Shrinkage with apeglm
# ==============================================================================
cat("\n--- lfcShrink (apeglm) ---\n")
coef_name <- resultsNames(dds)[2]  # should be "pain_group_high_pain_vs_low_pain"
cat("  Coefficient:", coef_name, "\n")

res_shrunk <- lfcShrink(dds, coef = coef_name, type = "apeglm")
cat("  Summary at padj < 0.10:\n")
print(summary(res_shrunk, alpha = 0.10))

# ==============================================================================
# Extract DEGs
# ==============================================================================
res_df <- as.data.frame(res_shrunk)
res_df$gene_id <- rownames(res_df)

# Map gene IDs to symbols using the annotation from preprocessing
annot <- dat$gene_annot
if (!is.null(annot)) {
    gene_map <- setNames(as.character(annot$gene_name), as.character(annot$gene_id))
    # Only map genes that are in filtered set
    res_df$gene_symbol <- gene_map[res_df$gene_id]
}

# Apply thresholds: padj < 0.10, |LFC| > 0.5
sig <- res_df[!is.na(res_df$padj) & res_df$padj < 0.10 & abs(res_df$log2FoldChange) > 0.5, ]
pain_up <- sig[sig$log2FoldChange > 0, ]
pain_down <- sig[sig$log2FoldChange < 0, ]

cat("\n--- DEG Summary ---\n")
cat("  Total significant (padj<0.10, |LFC|>0.5):", nrow(sig), "\n")
cat("  Pain UP (higher in high_pain):", nrow(pain_up), "\n")
cat("  Pain DOWN (lower in high_pain):", nrow(pain_down), "\n")
cat("  Top UP genes:", paste(head(pain_up$gene_symbol[order(pain_up$padj)], 10), collapse = ", "), "\n")
cat("  Top DOWN genes:", paste(head(pain_down$gene_symbol[order(pain_down$padj)], 10), collapse = ", "), "\n")

# Save gene lists
write.csv(res_df[order(res_df$padj), ], "results/tables/GSE99662_deseq2_all_results.csv",
          row.names = FALSE)
write.csv(pain_up[order(pain_up$padj), ], "results/tables/GSE99662_pain_up.csv",
          row.names = FALSE)
write.csv(pain_down[order(pain_down$padj), ], "results/tables/GSE99662_pain_down.csv",
          row.names = FALSE)
write.csv(sig[order(sig$padj), ], "results/tables/GSE99662_pain_signature.csv",
          row.names = FALSE)

# Save DESeq2 object
saveRDS(list(
    dds = dds,
    res_shrunk = res_shrunk,
    res_df = res_df,
    pain_up = pain_up,
    pain_down = pain_down,
    sig = sig
), "data/processed/GSE99662_deseq2_results.rds")

# ==============================================================================
# FIGURE: Volcano Plot
# ==============================================================================
cat("\n--- Generating Volcano Plot ---\n")

res_df$sig_status <- "NS"
res_df$sig_status[!is.na(res_df$padj) & res_df$padj < 0.10 & res_df$log2FoldChange > 0.5] <- "UP"
res_df$sig_status[!is.na(res_df$padj) & res_df$padj < 0.10 & res_df$log2FoldChange < -0.5] <- "DOWN"
res_df$sig_status <- factor(res_df$sig_status, levels = c("DOWN", "NS", "UP"))

# Label top genes
top_genes <- rbind(
    head(pain_up[order(pain_up$padj), ], 10),
    head(pain_down[order(pain_down$padj), ], 10)
)

p_volcano <- ggplot(res_df, aes(x = log2FoldChange, y = -log10(pvalue))) +
    geom_point(aes(color = sig_status), alpha = 0.6, size = 1) +
    scale_color_manual(values = c("DOWN" = "#2166AC", "NS" = "grey70", "UP" = "#B2182B"),
                       name = "Pain signature") +
    geom_vline(xintercept = c(-0.5, 0.5), linetype = "dashed", color = "grey40") +
    geom_hline(yintercept = -log10(max(sig$pvalue, na.rm = TRUE)),
               linetype = "dashed", color = "grey40") +
    geom_text_repel(
        data = res_df[res_df$gene_id %in% top_genes$gene_id, ],
        aes(label = gene_symbol),
        size = 3, max.overlaps = 20, segment.size = 0.3
    ) +
    labs(
        title = "Discovery Pain Signature (GSE99662)",
        subtitle = sprintf("High pain vs Low pain | %d UP, %d DOWN (padj<0.10, |LFC|>0.5)",
                           nrow(pain_up), nrow(pain_down)),
        x = expression(log[2]~"Fold Change (shrunken, apeglm)"),
        y = expression(-log[10]~"p-value")
    ) +
    theme_classic(base_size = 12) +
    theme(
        legend.position = "bottom",
        plot.title = element_text(face = "bold"),
        panel.grid.minor = element_blank()
    )

ggsave("results/figures/fig2a_volcano_GSE99662.pdf", p_volcano,
       width = 8, height = 7, dpi = 300)
ggsave("results/figures/fig2a_volcano_GSE99662.png", p_volcano,
       width = 8, height = 7, dpi = 300)
cat("  Saved: fig2a_volcano_GSE99662.pdf/png\n")

# ==============================================================================
# FIGURE: P-value distribution (sanity check)
# ==============================================================================
p_pval <- ggplot(res_df[!is.na(res_df$pvalue), ], aes(x = pvalue)) +
    geom_histogram(bins = 50, fill = "#4393C3", color = "white", boundary = 0) +
    labs(title = "P-value Distribution (GSE99662)",
         subtitle = "Should be uniform + spike near 0 for true signal",
         x = "Raw p-value", y = "Count") +
    theme_classic(base_size = 12) +
    theme(plot.title = element_text(face = "bold"))

ggsave("results/figures/qc_pvalue_dist_GSE99662.pdf", p_pval, width = 6, height = 4, dpi = 300)
ggsave("results/figures/qc_pvalue_dist_GSE99662.png", p_pval, width = 6, height = 4, dpi = 300)
cat("  Saved: qc_pvalue_dist_GSE99662\n")

# ==============================================================================
# FIGURE: Heatmap of top DEGs
# ==============================================================================
cat("\n--- Generating Heatmap ---\n")

# Variance-stabilized counts for heatmap
vsd <- vst(dds, blind = FALSE)
mat <- assay(vsd)

# Top 30 DEGs by padj
top30 <- head(sig[order(sig$padj), ], 30)
mat_top <- mat[top30$gene_id, ]
rownames(mat_top) <- top30$gene_symbol

# Scale rows
mat_scaled <- t(scale(t(mat_top)))

# Column annotation
col_annot <- HeatmapAnnotation(
    Pain = coldata$pain_group,
    col = list(Pain = c("high_pain" = "#B2182B", "low_pain" = "#2166AC")),
    annotation_name_side = "left"
)

pdf("results/figures/fig2b_heatmap_top_degs.pdf", width = 8, height = 10)
ht <- Heatmap(
    mat_scaled,
    name = "Z-score",
    top_annotation = col_annot,
    cluster_columns = TRUE,
    cluster_rows = TRUE,
    show_column_names = TRUE,
    column_names_gp = gpar(fontsize = 9),
    row_names_gp = gpar(fontsize = 8),
    col = colorRamp2(c(-2, 0, 2), c("#2166AC", "white", "#B2182B")),
    column_title = "Top DEGs: High Pain vs Low Pain (GSE99662)",
    column_title_gp = gpar(fontsize = 12, fontface = "bold")
)
draw(ht)
dev.off()

png("results/figures/fig2b_heatmap_top_degs.png", width = 8, height = 10,
    units = "in", res = 300)
draw(ht)
dev.off()
cat("  Saved: fig2b_heatmap_top_degs.pdf/png\n")

# ==============================================================================
# FIGURE: PCA
# ==============================================================================
cat("\n--- Generating PCA ---\n")

pca_data <- plotPCA(vsd, intgroup = "pain_group", returnData = TRUE)
percent_var <- round(100 * attr(pca_data, "percentVar"))

p_pca <- ggplot(pca_data, aes(x = PC1, y = PC2, color = pain_group)) +
    geom_point(size = 4, alpha = 0.8) +
    scale_color_manual(values = c("low_pain" = "#2166AC", "high_pain" = "#B2182B"),
                       name = "Pain Group") +
    labs(
        title = "PCA — GSE99662 Discovery Cohort",
        x = sprintf("PC1 (%d%% variance)", percent_var[1]),
        y = sprintf("PC2 (%d%% variance)", percent_var[2])
    ) +
    theme_classic(base_size = 12) +
    theme(legend.position = "bottom", plot.title = element_text(face = "bold"))

ggsave("results/figures/qc_pca_GSE99662.pdf", p_pca, width = 6, height = 5, dpi = 300)
ggsave("results/figures/qc_pca_GSE99662.png", p_pca, width = 6, height = 5, dpi = 300)
cat("  Saved: qc_pca_GSE99662\n")

# ==============================================================================
# Summary
# ==============================================================================
cat("\n=== PHASE 3 SUMMARY ===\n")
cat("Discovery dataset: GSE99662 (knee synovium, n=10)\n")
cat("Method: DESeq2 + lfcShrink(apeglm)\n")
cat("Thresholds: padj < 0.10, |LFC| > 0.5\n")
cat(sprintf("Results: %d DEGs (%d UP, %d DOWN)\n", nrow(sig), nrow(pain_up), nrow(pain_down)))
cat("Files generated:\n")
cat("  results/tables/GSE99662_deseq2_all_results.csv\n")
cat("  results/tables/GSE99662_pain_up.csv\n")
cat("  results/tables/GSE99662_pain_down.csv\n")
cat("  results/tables/GSE99662_pain_signature.csv\n")
cat("  results/figures/fig2a_volcano_GSE99662.pdf/png\n")
cat("  results/figures/fig2b_heatmap_top_degs.pdf/png\n")
cat("  results/figures/qc_pvalue_dist_GSE99662.pdf/png\n")
cat("  results/figures/qc_pca_GSE99662.pdf/png\n")
cat("  data/processed/GSE99662_deseq2_results.rds\n")

cat("\nPhase 3 complete:", as.character(Sys.time()), "\n")
writeLines(capture.output(sessionInfo()), "results/logs/03_session_info.txt")
