#!/usr/bin/env Rscript
# Complete KEGG + Hallmark preranked GSEA (msigdbr 10.x API)
set.seed(20260312)
suppressPackageStartupMessages({
    library(fgsea)
    library(msigdbr)
    library(ggplot2)
    library(tidyverse)
})

cat("=== KEGG + Hallmark Preranked GSEA ===\n")

# Load ranked list
disc <- readRDS("data/processed/GSE99662_deseq2_results.rds")
res_df <- disc$res_df
ranked_df <- res_df[!is.na(res_df$gene_symbol) & !is.na(res_df$log2FoldChange), ]
ranked_df$rank_metric <- ranked_df$log2FoldChange / ranked_df$lfcSE
ranked_df$rank_metric[is.na(ranked_df$rank_metric)] <- 0
ranked_df <- ranked_df[order(-abs(ranked_df$rank_metric)), ]
ranked_df <- ranked_df[!duplicated(ranked_df$gene_symbol), ]
ranked <- setNames(ranked_df$rank_metric, ranked_df$gene_symbol)
ranked <- sort(ranked, decreasing = TRUE)

# Check msigdbr API
msigdbr_ver <- packageVersion("msigdbr")
cat("msigdbr version:", as.character(msigdbr_ver), "\n")

# Try new API first, fall back to old
get_genesets <- function(coll, subcoll) {
    msigdbr(species = "Homo sapiens", collection = coll, subcollection = subcoll) %>%
        select(gs_name, gene_symbol) %>%
        split(.$gs_name) %>%
        lapply(function(x) x$gene_symbol)
}

get_genesets_simple <- function(coll) {
    msigdbr(species = "Homo sapiens", collection = coll) %>%
        select(gs_name, gene_symbol) %>%
        split(.$gs_name) %>%
        lapply(function(x) x$gene_symbol)
}

# KEGG
cat("\n--- KEGG ---\n")
kegg <- get_genesets("C2", "CP:KEGG_LEGACY")
cat("KEGG sets:", length(kegg), "\n")
fgsea_kegg <- fgsea(pathways = kegg, stats = ranked, minSize = 15, maxSize = 500)
fgsea_kegg <- fgsea_kegg[order(fgsea_kegg$padj), ]
cat("Significant (padj<0.05):", sum(fgsea_kegg$padj < 0.05, na.rm = TRUE), "\n")
if (sum(fgsea_kegg$padj < 0.25) > 0) {
    cat("Top:\n")
    print(head(fgsea_kegg[padj < 0.25, .(pathway, NES, padj, size)], 10))
}
write.csv(as.data.frame(fgsea_kegg[fgsea_kegg$padj < 0.25, -"leadingEdge"]),
          "results/tables/enrichment_KEGG_preranked.csv", row.names = FALSE)

# Hallmark
cat("\n--- Hallmark ---\n")
hallmark <- get_genesets_simple("H")
cat("Hallmark sets:", length(hallmark), "\n")
fgsea_hallmark <- fgsea(pathways = hallmark, stats = ranked, minSize = 15, maxSize = 500)
fgsea_hallmark <- fgsea_hallmark[order(fgsea_hallmark$padj), ]
cat("Significant (padj<0.05):", sum(fgsea_hallmark$padj < 0.05, na.rm = TRUE), "\n")
cat("Significant (padj<0.10):", sum(fgsea_hallmark$padj < 0.10, na.rm = TRUE), "\n")
cat("Top:\n")
print(head(fgsea_hallmark[, .(pathway, NES, padj, size)], 15))

write.csv(as.data.frame(fgsea_hallmark[, -"leadingEdge"]),
          "results/tables/enrichment_Hallmark_preranked.csv", row.names = FALSE)

# Hallmark barplot
hall_plot <- as.data.frame(fgsea_hallmark)
hall_plot$pathway <- gsub("HALLMARK_", "", hall_plot$pathway)
hall_plot$pathway <- gsub("_", " ", hall_plot$pathway)
hall_plot$pathway <- factor(hall_plot$pathway, levels = rev(hall_plot$pathway[order(hall_plot$NES)]))
hall_plot$sig <- ifelse(hall_plot$padj < 0.05, "padj<0.05",
                         ifelse(hall_plot$padj < 0.10, "padj<0.10", "NS"))

p_hall <- ggplot(hall_plot, aes(x = NES, y = pathway, fill = sig)) +
    geom_col(alpha = 0.8) +
    scale_fill_manual(values = c("padj<0.05" = "#B2182B", "padj<0.10" = "#FDB863", "NS" = "grey70")) +
    geom_vline(xintercept = 0) +
    labs(title = "MSigDB Hallmark: Preranked GSEA",
         subtitle = "Full ranked list from DESeq2 discovery (LFC/SE)",
         x = "NES", y = "", fill = "") +
    theme_classic(base_size = 10) +
    theme(plot.title = element_text(face = "bold"))

ggsave("results/figures/fig_hallmark_preranked.pdf", p_hall, width = 9, height = 8, dpi = 300)
ggsave("results/figures/fig_hallmark_preranked.png", p_hall, width = 9, height = 8, dpi = 300)
cat("\nSaved: fig_hallmark_preranked\n")

cat("\n=== Summary ===\n")
cat("KEGG (padj<0.05):", sum(fgsea_kegg$padj < 0.05, na.rm = TRUE), "\n")
cat("Hallmark (padj<0.05):", sum(fgsea_hallmark$padj < 0.05, na.rm = TRUE), "\n")
cat("Done:", as.character(Sys.time()), "\n")
