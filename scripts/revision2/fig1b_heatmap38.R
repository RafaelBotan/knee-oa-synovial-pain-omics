#!/usr/bin/env Rscript
# Fig 1B — heatmap of ALL 38 exploratory DEGs (FDR<0.10 & |apeglm LFC|>0.5), GSE99662.
# The March panel showed only the top 30, while the legend claimed 38. Regenerated to match.
suppressPackageStartupMessages({library(DESeq2); library(pheatmap); library(grid)})

o  <- readRDS("data/processed/GSE99662_preprocessed.rds")
d  <- read.csv("results/tables/GSE99662_deseq2_all_results.csv")
d  <- d[!is.na(d$padj) & !is.na(d$log2FoldChange), ]
deg <- d[d$padj < 0.10 & abs(d$log2FoldChange) > 0.5, ]
deg <- deg[order(-deg$log2FoldChange), ]
cat("DEGs:", nrow(deg), "| up:", sum(deg$log2FoldChange > 0),
    "| down:", sum(deg$log2FoldChange < 0), "\n")

dds <- DESeqDataSetFromMatrix(o$counts_filtered, o$coldata, ~ pain_group)
v   <- assay(vst(dds, blind = TRUE))
m   <- v[deg$gene_id, , drop = FALSE]
rownames(m) <- deg$gene_symbol
z   <- t(scale(t(m)))                       # per-gene z-score
z[z >  2] <-  2; z[z < -2] <- -2            # clip so a couple of outliers do not eat the scale

ann  <- data.frame(Pain = ifelse(o$coldata$pain_group == "high_pain", "High pain", "Low pain"),
                   row.names = rownames(o$coldata))
cols <- list(Pain = c(`High pain` = "#c0392b", `Low pain` = "#1b6ca8"))
ord  <- c(rownames(ann)[ann$Pain == "High pain"], rownames(ann)[ann$Pain == "Low pain"])
z    <- z[, ord]; ann <- ann[ord, , drop = FALSE]

pal <- colorRampPalette(c("#1b6ca8", "#7fb3d5", "white", "#e59a92", "#c0392b"))(101)

png("revision2/Fig1_B.png", width = 1060, height = 2120, res = 300)
pheatmap(z, color = pal, breaks = seq(-2, 2, length.out = 102),
         cluster_cols = FALSE, cluster_rows = TRUE, treeheight_row = 22,
         annotation_col = ann, annotation_colors = cols,
         gaps_col = sum(ann$Pain == "High pain"),
         show_colnames = TRUE, fontsize = 7.4, fontsize_row = 7.0, fontsize_col = 6.6,
         border_color = NA, angle_col = 90,
         main = "B   The 38 exploratory DEGs",
         legend_labels = c("-2", "-1", "0", "1", "2"),
         legend_breaks = c(-2, -1, 0, 1, 2))
invisible(dev.off())
cat("salvo revision2/Fig1_B.png\n")
