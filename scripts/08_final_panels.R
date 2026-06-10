#!/usr/bin/env Rscript
# ==============================================================================
# 08_final_panels.R
# Generate missing figure panels for the 4 main manuscript figures
# Missing: Fig 1C (GSEA Hallmark), Fig 2C (DUSP4), Fig 4A (dissociation),
#          Fig 4C (partial-effect plot)
# Also regenerates Fig 4B with corrected Axis 5 framing
# Seed: 20260312
# ==============================================================================

set.seed(20260312)

suppressPackageStartupMessages({
    library(ggplot2)
    library(fgsea)
    library(Seurat)
    library(patchwork)
})

cat("=== Final Figure Panels ===\n")
cat("Date:", as.character(Sys.time()), "\n\n")

outdir <- "results/figures"

# ==============================================================================
# Fig 1C — GSEA Hallmark enrichment plot (top pathways)
# ==============================================================================
cat("--- Fig 1C: Hallmark GSEA ---\n")

hallmark <- read.csv("results/tables/enrichment_Hallmark_preranked.csv")

# Show top 10 by |NES|, highlight significant
hallmark <- hallmark[order(abs(hallmark$NES), decreasing = TRUE), ]
top_hall <- head(hallmark, 15)
top_hall$pathway_short <- gsub("^HALLMARK_", "", top_hall$pathway)
top_hall$pathway_short <- gsub("_", " ", top_hall$pathway_short)
top_hall$pathway_short <- factor(top_hall$pathway_short,
                                  levels = rev(top_hall$pathway_short))
top_hall$sig <- ifelse(top_hall$padj < 0.05, "padj < 0.05", "NS")

p1c <- ggplot(top_hall, aes(x = NES, y = pathway_short, fill = sig)) +
    geom_col(width = 0.7) +
    scale_fill_manual(values = c("padj < 0.05" = "#D6604D", "NS" = "grey60")) +
    geom_vline(xintercept = 0, linewidth = 0.5) +
    labs(x = "Normalized Enrichment Score (NES)",
         y = NULL,
         fill = NULL) +
    theme_classic(base_size = 12) +
    theme(legend.position = c(0.8, 0.2))

ggsave(file.path(outdir, "fig1c_hallmark_gsea.pdf"), p1c,
       width = 7, height = 5, dpi = 300)
ggsave(file.path(outdir, "fig1c_hallmark_gsea.png"), p1c,
       width = 7, height = 5, dpi = 300)
cat("Saved: fig1c_hallmark_gsea\n")

# ==============================================================================
# Fig 2C — DUSP4 expression across fibroblast subsets
# ==============================================================================
cat("\n--- Fig 2C: DUSP4 highlight ---\n")

seu <- readRDS("data/processed/GSE176308_seurat_fibroblasts.rds")

# Ensure published subsets are the active idents
if ("published_subset" %in% colnames(seu@meta.data)) {
    Idents(seu) <- "published_subset"
} else if ("subset_label" %in% colnames(seu@meta.data)) {
    Idents(seu) <- "subset_label"
}

cat("Active idents:", paste(levels(Idents(seu)), collapse = ", "), "\n")

# Violin plot for DUSP4
p2c <- VlnPlot(seu, features = "DUSP4", pt.size = 0.1) +
    labs(title = "DUSP4 Expression by Fibroblast Subset",
         x = NULL, y = "Expression (log-normalized)") +
    theme(legend.position = "none",
          plot.title = element_text(face = "bold", size = 13))

ggsave(file.path(outdir, "fig2c_dusp4_violin.pdf"), p2c,
       width = 6, height = 4.5, dpi = 300)
ggsave(file.path(outdir, "fig2c_dusp4_violin.png"), p2c,
       width = 6, height = 4.5, dpi = 300)
cat("Saved: fig2c_dusp4_violin\n")

# Also make a FeaturePlot for DUSP4 on UMAP
p2c_umap <- FeaturePlot(seu, features = "DUSP4", order = TRUE) +
    scale_color_viridis_c() +
    labs(title = "DUSP4") +
    theme(plot.title = element_text(face = "bold", size = 14))

ggsave(file.path(outdir, "fig2c_dusp4_featureplot.pdf"), p2c_umap,
       width = 6, height = 5, dpi = 300)
ggsave(file.path(outdir, "fig2c_dusp4_featureplot.png"), p2c_umap,
       width = 6, height = 5, dpi = 300)
cat("Saved: fig2c_dusp4_featureplot\n")

rm(seu)
gc()

# ==============================================================================
# Fig 4A — Disease dissociation GSEA enrichment plot
# ==============================================================================
cat("\n--- Fig 4A: Disease dissociation ---\n")

dissoc <- readRDS("data/processed/GSE89408_dissociation_results.rds")
ranks_89 <- dissoc$ranks
pain_up <- readRDS("data/processed/GSE99662_deseq2_results.rds")$pain_up$gene_symbol
pain_up <- pain_up[!is.na(pain_up)]

# Classic GSEA enrichment plot using fgsea::plotEnrichment
p4a_enrich <- plotEnrichment(pain_up, ranks_89) +
    labs(title = "Pain Program in OA vs Healthy (GSE89408)",
         subtitle = "NES = -1.65, padj = 0.039 | NOT enriched in generic OA contrast",
         x = "Rank in OA-vs-Healthy gene list",
         y = "Enrichment Score") +
    theme_classic(base_size = 12) +
    theme(plot.title = element_text(face = "bold", size = 13),
          plot.subtitle = element_text(size = 10, color = "grey30"))

ggsave(file.path(outdir, "fig4a_disease_dissociation.pdf"), p4a_enrich,
       width = 7, height = 4.5, dpi = 300)
ggsave(file.path(outdir, "fig4a_disease_dissociation.png"), p4a_enrich,
       width = 7, height = 4.5, dpi = 300)
cat("Saved: fig4a_disease_dissociation\n")

# ==============================================================================
# Fig 4B — CORRECTED framing: dual correlation with updated titles
# ==============================================================================
cat("\n--- Fig 4B: Corrected dual correlation ---\n")

cont <- readRDS("data/processed/GSE283079_continuous_analysis.rds")
scores_df <- cont$scores
corr_res <- cont$correlations
oa <- scores_df[scores_df$disease_group == "OA", ]

rho_infl <- corr_res$rho[corr_res$comparison == "pain_UP ~ inflammatory"]
p_infl <- corr_res$p_value[corr_res$comparison == "pain_UP ~ inflammatory"]
rho_fibr <- corr_res$rho[corr_res$comparison == "pain_UP ~ fibrotic"]
p_fibr <- corr_res$p_value[corr_res$comparison == "pain_UP ~ fibrotic"]

# Panel A: Pain vs Inflammatory (PRIMARY finding — strong negative)
# OA-only: consistent with Methods/Results restricting to OA samples (n=36)
p4b_infl <- ggplot(oa, aes(x = infl_score, y = pain_UP_score)) +
    geom_point(size = 2.5, alpha = 0.8, color = "#D6604D") +
    geom_smooth(method = "lm", se = TRUE,
                color = "#4393C3", fill = "#4393C3",
                alpha = 0.15, linewidth = 1) +
    annotate("text", x = Inf, y = Inf,
             label = sprintf("rho = %.2f, p = %.4f", rho_infl, p_infl),
             hjust = 1.1, vjust = 1.5, size = 3.8, fontface = "bold") +
    labs(x = "Inflammatory Score (ssGSEA)",
         y = "Pain Program Score (ssGSEA)") +
    theme_classic(base_size = 12)

# Panel B: Pain vs Fibrotic (secondary — NS bivariate)
# OA-only: consistent with Methods/Results restricting to OA samples (n=36)
p4b_fibr <- ggplot(oa, aes(x = fibr_score, y = pain_UP_score)) +
    geom_point(size = 2.5, alpha = 0.8, color = "#D6604D") +
    geom_smooth(method = "lm", se = TRUE,
                color = "#D6604D", fill = "#D6604D",
                alpha = 0.15, linewidth = 1) +
    annotate("text", x = Inf, y = Inf,
             label = sprintf("rho = %.2f, p = %.3f", rho_fibr, p_fibr),
             hjust = 1.1, vjust = 1.5, size = 3.8, fontface = "bold") +
    labs(x = "Fibrotic/Remodeling Score (ssGSEA)",
         y = "Pain Program Score (ssGSEA)") +
    theme_classic(base_size = 12)

# Combined dual panel (no sub-labels — composite script adds panel letters)
p4b_combined <- p4b_infl | p4b_fibr

p4b_combined <- p4b_combined + plot_annotation(
    title = "Pain Program vs Inflammatory and Remodeling Axes",
    subtitle = "GSE283079 | OA synovium (n = 36) | Spearman correlation",
    theme = theme(plot.title = element_text(face = "bold", size = 13),
                  plot.subtitle = element_text(size = 10, color = "grey30"))
)

ggsave(file.path(outdir, "fig4b_dual_correlation.pdf"), p4b_combined,
       width = 12, height = 5.5, dpi = 300)
ggsave(file.path(outdir, "fig4b_dual_correlation.png"), p4b_combined,
       width = 12, height = 5.5, dpi = 300)

# Also save individual panels
ggsave(file.path(outdir, "fig4b_pain_inflammatory_correlation.pdf"), p4b_infl,
       width = 6, height = 5.5, dpi = 300)
ggsave(file.path(outdir, "fig4b_pain_inflammatory_correlation.png"), p4b_infl,
       width = 6, height = 5.5, dpi = 300)
ggsave(file.path(outdir, "fig4b_pain_fibrotic_correlation.pdf"), p4b_fibr,
       width = 6, height = 5.5, dpi = 300)
ggsave(file.path(outdir, "fig4b_pain_fibrotic_correlation.png"), p4b_fibr,
       width = 6, height = 5.5, dpi = 300)
cat("Saved: fig4b (corrected framing)\n")

# ==============================================================================
# Fig 4C — Partial-effect plot (adjusted model)
# ==============================================================================
cat("\n--- Fig 4C: Partial-effect plot ---\n")

lm_both <- cont$lm_both

# Partial residual plot: effect of fibrotic after adjusting for inflammatory
oa$resid_pain_infl <- residuals(lm(pain_UP_score ~ infl_score, data = oa))
oa$resid_fibr_infl <- residuals(lm(fibr_score ~ infl_score, data = oa))

partial_r <- corr_res$rho[corr_res$comparison == "pain_UP ~ fibrotic | inflammatory"]
partial_p <- corr_res$p_value[corr_res$comparison == "pain_UP ~ fibrotic | inflammatory"]

p4c <- ggplot(oa, aes(x = resid_fibr_infl, y = resid_pain_infl)) +
    geom_point(size = 2.5, alpha = 0.8, color = "#D6604D") +
    geom_smooth(method = "lm", se = TRUE, color = "#D6604D",
                fill = "#D6604D", alpha = 0.15, linewidth = 1) +
    annotate("text", x = Inf, y = Inf,
             label = sprintf("partial r = %.2f\np = %.3f",
                             partial_r, partial_p),
             hjust = 1.1, vjust = 1.5, size = 4, fontface = "bold") +
    labs(title = "Remodeling Association After Inflammatory Adjustment",
         subtitle = sprintf("Partial correlation | lm R\u00b2adj = %.3f, p = %.1e",
                            summary(lm_both)$adj.r.squared,
                            pf(summary(lm_both)$fstatistic[1],
                               summary(lm_both)$fstatistic[2],
                               summary(lm_both)$fstatistic[3],
                               lower.tail = FALSE)),
         x = "Fibrotic Score (residualized on inflammatory)",
         y = "Pain Score (residualized on inflammatory)") +
    theme_classic(base_size = 12) +
    theme(plot.title = element_text(face = "bold", size = 13),
          plot.subtitle = element_text(size = 10, color = "grey30"))

ggsave(file.path(outdir, "fig4c_partial_effect.pdf"), p4c,
       width = 6, height = 5.5, dpi = 300)
ggsave(file.path(outdir, "fig4c_partial_effect.png"), p4c,
       width = 6, height = 5.5, dpi = 300)
cat("Saved: fig4c_partial_effect\n")

# ==============================================================================
# Summary
# ==============================================================================
cat("\n=== ALL PANELS GENERATED ===\n")
cat("Fig 1C: fig1c_hallmark_gsea (Hallmark enrichment barplot)\n")
cat("Fig 2C: fig2c_dusp4_violin + fig2c_dusp4_featureplot\n")
cat("Fig 4A: fig4a_disease_dissociation (GSEA enrichment curve)\n")
cat("Fig 4B: fig4b_dual_correlation (CORRECTED framing)\n")
cat("Fig 4C: fig4c_partial_effect (partial residual plot)\n")

cat("\nDone:", as.character(Sys.time()), "\n")
writeLines(capture.output(sessionInfo()), "results/logs/08_session_info.txt")
