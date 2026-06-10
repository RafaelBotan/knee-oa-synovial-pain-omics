#!/usr/bin/env Rscript
# ==============================================================================
# 10b_enrichment_preranked.R
# Phase 10b: Preranked GSEA as MAIN enrichment analysis (per reviewer)
# Uses full ranked list from DESeq2 discovery, not just 38 DE genes
# ORA of 38 genes becomes supplementary
# Seed: 20260312
# ==============================================================================

set.seed(20260312)

suppressPackageStartupMessages({
    library(fgsea)
    library(msigdbr)
    library(org.Hs.eg.db)
    library(clusterProfiler)
    library(ggplot2)
    library(tidyverse)
})

cat("=== Phase 10b: Preranked GSEA (Main Enrichment) ===\n")
cat("Date:", as.character(Sys.time()), "\n\n")

# Load discovery results
disc <- readRDS("data/processed/GSE99662_deseq2_results.rds")
res_df <- disc$res_df

# Build ranked list: all genes by DESeq2 shrunken LFC / SE (pseudo-stat)
# lfcShrink(apeglm) doesn't output Wald stat, so we use LFC/SE
# Deduplicate by keeping highest |LFC|
ranked_df <- res_df[!is.na(res_df$gene_symbol) & !is.na(res_df$log2FoldChange), ]
# Compute ranking metric: LFC / SE (approximation of Wald stat)
ranked_df$rank_metric <- ranked_df$log2FoldChange / ranked_df$lfcSE
ranked_df$rank_metric[is.na(ranked_df$rank_metric)] <- 0
ranked_df <- ranked_df[order(-abs(ranked_df$rank_metric)), ]
ranked_df <- ranked_df[!duplicated(ranked_df$gene_symbol), ]
ranked <- setNames(ranked_df$rank_metric, ranked_df$gene_symbol)
ranked <- sort(ranked, decreasing = TRUE)
cat("Ranked genes:", length(ranked), "\n")

# ==============================================================================
# 10b-1. GO Biological Process (preranked GSEA)
# ==============================================================================
cat("\n--- GO BP (preranked) ---\n")

# Get GO BP gene sets via msigdbr
go_bp <- msigdbr(species = "Homo sapiens", category = "C5", subcategory = "GO:BP") %>%
    select(gs_name, gene_symbol) %>%
    split(.$gs_name) %>%
    lapply(function(x) x$gene_symbol)

cat("  GO BP gene sets:", length(go_bp), "\n")

fgsea_gobp <- fgsea(pathways = go_bp, stats = ranked,
                     minSize = 15, maxSize = 500)
fgsea_gobp <- fgsea_gobp[order(fgsea_gobp$padj), ]

cat("  Significant (padj<0.05):", sum(fgsea_gobp$padj < 0.05, na.rm = TRUE), "\n")
cat("  Significant (padj<0.10):", sum(fgsea_gobp$padj < 0.10, na.rm = TRUE), "\n")

if (sum(fgsea_gobp$padj < 0.10, na.rm = TRUE) > 0) {
    cat("  Top enriched GO BP:\n")
    top_go <- head(fgsea_gobp[fgsea_gobp$padj < 0.25, .(pathway, NES, pval, padj, size)], 20)
    print(top_go)
}

write.csv(as.data.frame(fgsea_gobp[fgsea_gobp$padj < 0.25, -"leadingEdge"]),
          "results/tables/enrichment_GO_BP_preranked.csv", row.names = FALSE)

# ==============================================================================
# 10b-2. Reactome (preranked)
# ==============================================================================
cat("\n--- Reactome (preranked) ---\n")

reactome <- msigdbr(species = "Homo sapiens", category = "C2", subcategory = "CP:REACTOME") %>%
    select(gs_name, gene_symbol) %>%
    split(.$gs_name) %>%
    lapply(function(x) x$gene_symbol)

cat("  Reactome gene sets:", length(reactome), "\n")

fgsea_reactome <- fgsea(pathways = reactome, stats = ranked,
                         minSize = 15, maxSize = 500)
fgsea_reactome <- fgsea_reactome[order(fgsea_reactome$padj), ]

cat("  Significant (padj<0.05):", sum(fgsea_reactome$padj < 0.05, na.rm = TRUE), "\n")

if (sum(fgsea_reactome$padj < 0.25, na.rm = TRUE) > 0) {
    cat("  Top enriched Reactome:\n")
    top_react <- head(fgsea_reactome[fgsea_reactome$padj < 0.25, .(pathway, NES, pval, padj, size)], 15)
    print(top_react)
}

write.csv(as.data.frame(fgsea_reactome[fgsea_reactome$padj < 0.25, -"leadingEdge"]),
          "results/tables/enrichment_Reactome_preranked.csv", row.names = FALSE)

# ==============================================================================
# 10b-3. KEGG (preranked)
# ==============================================================================
cat("\n--- KEGG (preranked) ---\n")

# msigdbr 10.x API: use collection/subcollection instead of category/subcategory
kegg <- tryCatch(
    msigdbr(species = "Homo sapiens", collection = "C2", subcollection = "CP:KEGG"),
    error = function(e) msigdbr(species = "Homo sapiens", category = "C2", subcategory = "CP:KEGG")
) %>%
    select(gs_name, gene_symbol) %>%
    split(.$gs_name) %>%
    lapply(function(x) x$gene_symbol)

fgsea_kegg <- fgsea(pathways = kegg, stats = ranked,
                     minSize = 15, maxSize = 500)
fgsea_kegg <- fgsea_kegg[order(fgsea_kegg$padj), ]

cat("  Significant (padj<0.05):", sum(fgsea_kegg$padj < 0.05, na.rm = TRUE), "\n")

if (sum(fgsea_kegg$padj < 0.25, na.rm = TRUE) > 0) {
    cat("  Top enriched KEGG:\n")
    top_kegg <- head(fgsea_kegg[fgsea_kegg$padj < 0.25, .(pathway, NES, pval, padj, size)], 15)
    print(top_kegg)
}

write.csv(as.data.frame(fgsea_kegg[fgsea_kegg$padj < 0.25, -"leadingEdge"]),
          "results/tables/enrichment_KEGG_preranked.csv", row.names = FALSE)

# ==============================================================================
# 10b-4. Hallmark (preranked)
# ==============================================================================
cat("\n--- Hallmark (preranked) ---\n")

hallmark <- msigdbr(species = "Homo sapiens", category = "H") %>%
    select(gs_name, gene_symbol) %>%
    split(.$gs_name) %>%
    lapply(function(x) x$gene_symbol)

fgsea_hallmark <- fgsea(pathways = hallmark, stats = ranked,
                         minSize = 15, maxSize = 500)
fgsea_hallmark <- fgsea_hallmark[order(fgsea_hallmark$padj), ]

cat("  Significant (padj<0.05):", sum(fgsea_hallmark$padj < 0.05, na.rm = TRUE), "\n")

if (sum(fgsea_hallmark$padj < 0.25, na.rm = TRUE) > 0) {
    cat("  Top enriched Hallmark:\n")
    top_hall <- head(fgsea_hallmark[fgsea_hallmark$padj < 0.25, .(pathway, NES, pval, padj, size)], 15)
    print(top_hall)
}

write.csv(as.data.frame(fgsea_hallmark[fgsea_hallmark$padj < 0.25, -"leadingEdge"]),
          "results/tables/enrichment_Hallmark_preranked.csv", row.names = FALSE)

# ==============================================================================
# Figures
# ==============================================================================
cat("\n--- Figures ---\n")

# Combined barplot of top pathways across databases
top_all <- rbind(
    if (sum(fgsea_gobp$padj < 0.10) > 0)
        head(fgsea_gobp[padj < 0.10, .(pathway, NES, padj, database = "GO_BP")], 8),
    if (sum(fgsea_reactome$padj < 0.10) > 0)
        head(fgsea_reactome[padj < 0.10, .(pathway, NES, padj, database = "Reactome")], 5),
    if (sum(fgsea_kegg$padj < 0.10) > 0)
        head(fgsea_kegg[padj < 0.10, .(pathway, NES, padj, database = "KEGG")], 5),
    if (sum(fgsea_hallmark$padj < 0.10) > 0)
        head(fgsea_hallmark[padj < 0.10, .(pathway, NES, padj, database = "Hallmark")], 5)
)

if (!is.null(top_all) && nrow(top_all) > 0) {
    # Clean pathway names
    top_all$pathway_clean <- gsub("^GOBP_|^REACTOME_|^KEGG_|^HALLMARK_", "", top_all$pathway)
    top_all$pathway_clean <- gsub("_", " ", top_all$pathway_clean)
    top_all$pathway_clean <- tolower(top_all$pathway_clean)
    top_all$pathway_clean <- tools::toTitleCase(top_all$pathway_clean)

    # Truncate long names
    top_all$pathway_clean <- ifelse(nchar(top_all$pathway_clean) > 50,
        paste0(substr(top_all$pathway_clean, 1, 47), "..."),
        top_all$pathway_clean)

    top_all$direction <- ifelse(top_all$NES > 0, "Enriched in high-pain", "Enriched in low-pain")
    top_all$pathway_clean <- factor(top_all$pathway_clean,
                                     levels = rev(top_all$pathway_clean))

    p_preranked <- ggplot(top_all, aes(x = NES, y = pathway_clean, fill = database)) +
        geom_col(alpha = 0.85) +
        scale_fill_manual(values = c("GO_BP" = "#66C2A5", "Reactome" = "#FC8D62",
                                      "KEGG" = "#8DA0CB", "Hallmark" = "#E78AC3")) +
        geom_vline(xintercept = 0, color = "black") +
        labs(title = "Preranked GSEA: Discovery Ranked List",
             subtitle = "GSE99662 | All genes ranked by DESeq2 stat (high pain vs low pain)",
             x = "Normalized Enrichment Score (NES)", y = "",
             fill = "Database") +
        theme_classic(base_size = 11) +
        theme(plot.title = element_text(face = "bold"),
              axis.text.y = element_text(size = 9))

    ggsave("results/figures/fig_enrichment_preranked.pdf", p_preranked,
           width = 10, height = 8, dpi = 300)
    ggsave("results/figures/fig_enrichment_preranked.png", p_preranked,
           width = 10, height = 8, dpi = 300)
    cat("  Saved: fig_enrichment_preranked\n")
}

# Hallmark barplot (all pathways)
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
         subtitle = "Full ranked list from DESeq2 discovery",
         x = "NES", y = "", fill = "Significance") +
    theme_classic(base_size = 10) +
    theme(plot.title = element_text(face = "bold"))

ggsave("results/figures/fig_hallmark_preranked.pdf", p_hall, width = 9, height = 8, dpi = 300)
ggsave("results/figures/fig_hallmark_preranked.png", p_hall, width = 9, height = 8, dpi = 300)
cat("  Saved: fig_hallmark_preranked\n")

# ==============================================================================
# Summary
# ==============================================================================
cat("\n=== Phase 10b SUMMARY ===\n")
cat("Method: Preranked GSEA (fgsea) on full DESeq2 ranked list\n")
cat("Ranking metric: shrunken LFC / SE (apeglm shrinkage)\n")
cat("Genes ranked:", length(ranked), "\n\n")
cat("Significant pathways (padj<0.05):\n")
cat("  GO BP:", sum(fgsea_gobp$padj < 0.05, na.rm = TRUE), "\n")
cat("  Reactome:", sum(fgsea_reactome$padj < 0.05, na.rm = TRUE), "\n")
cat("  KEGG:", sum(fgsea_kegg$padj < 0.05, na.rm = TRUE), "\n")
cat("  Hallmark:", sum(fgsea_hallmark$padj < 0.05, na.rm = TRUE), "\n")

cat("\nDone:", as.character(Sys.time()), "\n")
writeLines(capture.output(sessionInfo()), "results/logs/10b_session_info.txt")
