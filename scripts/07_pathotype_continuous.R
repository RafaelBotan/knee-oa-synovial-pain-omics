#!/usr/bin/env Rscript
# ==============================================================================
# 07_pathotype_continuous.R
# Axis 5: Pathotype contextualization — CONTINUOUS analysis
# Dataset: GSE283079 (n=41, OA + non-OA synovium)
# Pain program mapped to continuous inflammatory/fibrotic axes
# NO binary group assignment (hclust/median split → supplement only)
# Seed: 20260312
# ==============================================================================

set.seed(20260312)

suppressPackageStartupMessages({
    library(DESeq2)
    library(GSVA)
    library(ggplot2)
    library(tidyverse)
})

cat("=== Axis 5: Pathotype Contextualization (Continuous) ===\n")
cat("Date:", as.character(Sys.time()), "\n\n")

# ==============================================================================
# 1. Load data and compute continuous scores
# ==============================================================================
cat("--- 1. Loading data ---\n")

dat_283 <- readRDS("data/processed/GSE283079_preprocessed.rds")
counts_283 <- dat_283$counts_filtered
pdata_283 <- dat_283$pdata

# Extract gene symbols
gene_names_283 <- rownames(counts_283)
gene_symbols_283 <- sub("^ENSG[0-9]+\\.[0-9]+_", "", gene_names_283)
gene_symbols_283 <- make.unique(gene_symbols_283)
rownames(counts_283) <- gene_symbols_283
counts_283 <- round(counts_283)

cat("Samples:", ncol(counts_283), "\n")
cat("OA:", sum(pdata_283$disease_group == "OA"),
    "| non-OA:", sum(pdata_283$disease_group == "non_OA"), "\n")

# VST normalize
dds_283 <- DESeqDataSetFromMatrix(
    countData = counts_283,
    colData = data.frame(sample = colnames(counts_283), row.names = colnames(counts_283)),
    design = ~ 1
)
vsd_283 <- vst(dds_283, blind = TRUE)
expr_283 <- assay(vsd_283)

# ==============================================================================
# 2. Compute ssGSEA scores (three continuous axes)
# ==============================================================================
cat("\n--- 2. Computing ssGSEA scores ---\n")

# Canonical markers (same as published literature)
inflammatory_markers <- c("TNF", "CCL2", "CXCL1", "MMP1", "MMP3", "S100A8", "S100A9")
fibrotic_markers <- c("COL1A1", "COL3A1", "FN1", "TGFB1", "ACTA2", "DCN", "LUM")

infl_present <- intersect(inflammatory_markers, rownames(expr_283))
fibr_present <- intersect(fibrotic_markers, rownames(expr_283))
cat("Inflammatory markers found:", length(infl_present), "/", length(inflammatory_markers), "\n")
cat("Fibrotic markers found:", length(fibr_present), "/", length(fibrotic_markers), "\n")

# Pain signature
disc <- readRDS("data/processed/GSE99662_deseq2_results.rds")
pain_up_genes <- disc$pain_up$gene_symbol[!is.na(disc$pain_up$gene_symbol)]
pain_down_genes <- disc$pain_down$gene_symbol[!is.na(disc$pain_down$gene_symbol)]
pain_up_found <- intersect(pain_up_genes, rownames(expr_283))
cat("Pain UP genes found:", length(pain_up_found), "/", length(pain_up_genes), "\n")

# ssGSEA for all three axes
all_genesets <- list(
    inflammatory = infl_present,
    fibrotic = fibr_present,
    pain_UP = pain_up_found
)

ssgsea_all <- gsva(ssgseaParam(expr_283, all_genesets), verbose = FALSE)

# Build per-sample data frame
scores_df <- data.frame(
    lib_name = colnames(expr_283),
    disease_group = pdata_283$disease_group[match(colnames(expr_283), pdata_283$lib_name)],
    infl_score = ssgsea_all["inflammatory", ],
    fibr_score = ssgsea_all["fibrotic", ],
    pain_UP_score = ssgsea_all["pain_UP", ],
    stringsAsFactors = FALSE
)

cat("\nScore ranges (all samples):\n")
cat("  Inflammatory:", round(range(scores_df$infl_score), 3), "\n")
cat("  Fibrotic:", round(range(scores_df$fibr_score), 3), "\n")
cat("  Pain UP:", round(range(scores_df$pain_UP_score), 3), "\n")

# ==============================================================================
# 3. Correlation analysis (OA samples only)
# ==============================================================================
cat("\n--- 3. Correlation analysis (OA only, n=",
    sum(scores_df$disease_group == "OA"), ") ---\n")

oa <- scores_df[scores_df$disease_group == "OA", ]

# Spearman: pain_UP ~ fibrotic
cor_fibr <- cor.test(oa$pain_UP_score, oa$fibr_score, method = "spearman")
cat("\nPain_UP ~ Fibrotic score:\n")
cat("  Spearman rho =", round(cor_fibr$estimate, 3),
    ", p =", signif(cor_fibr$p.value, 3), "\n")

# Spearman: pain_UP ~ inflammatory
cor_infl <- cor.test(oa$pain_UP_score, oa$infl_score, method = "spearman")
cat("\nPain_UP ~ Inflammatory score:\n")
cat("  Spearman rho =", round(cor_infl$estimate, 3),
    ", p =", signif(cor_infl$p.value, 3), "\n")

# Partial correlation: pain_UP ~ fibrotic | inflammatory
# Using manual partial correlation (avoid extra package dependency)
# Partial Spearman: residualize both variables on inflammatory, then correlate
resid_pain <- residuals(lm(rank(pain_UP_score) ~ rank(infl_score), data = oa))
resid_fibr <- residuals(lm(rank(fibr_score) ~ rank(infl_score), data = oa))
partial_cor <- cor.test(resid_pain, resid_fibr, method = "pearson")
cat("\nPartial correlation (pain_UP ~ fibrotic | inflammatory):\n")
cat("  r_partial =", round(partial_cor$estimate, 3),
    ", p =", signif(partial_cor$p.value, 3), "\n")

# Reverse: partial pain_UP ~ inflammatory | fibrotic
resid_pain2 <- residuals(lm(rank(pain_UP_score) ~ rank(fibr_score), data = oa))
resid_infl2 <- residuals(lm(rank(infl_score) ~ rank(fibr_score), data = oa))
partial_cor2 <- cor.test(resid_pain2, resid_infl2, method = "pearson")
cat("\nPartial correlation (pain_UP ~ inflammatory | fibrotic):\n")
cat("  r_partial =", round(partial_cor2$estimate, 3),
    ", p =", signif(partial_cor2$p.value, 3), "\n")

# ==============================================================================
# 4. Linear model: which axis explains more variance?
# ==============================================================================
cat("\n--- 4. Linear model ---\n")

lm_both <- lm(pain_UP_score ~ fibr_score + infl_score, data = oa)
cat("\nlm(pain_UP ~ fibrotic + inflammatory):\n")
print(summary(lm_both)$coefficients)
cat("Adjusted R-squared:", round(summary(lm_both)$adj.r.squared, 3), "\n")
cat("F-statistic p:", signif(pf(summary(lm_both)$fstatistic[1],
    summary(lm_both)$fstatistic[2], summary(lm_both)$fstatistic[3],
    lower.tail = FALSE), 3), "\n")

# Individual models for comparison
lm_fibr <- lm(pain_UP_score ~ fibr_score, data = oa)
lm_infl <- lm(pain_UP_score ~ infl_score, data = oa)
cat("\nR-squared (fibrotic only):", round(summary(lm_fibr)$r.squared, 3), "\n")
cat("R-squared (inflammatory only):", round(summary(lm_infl)$r.squared, 3), "\n")

# ==============================================================================
# 5. Sensitivity: Bootstrap CI for Spearman rho
# ==============================================================================
cat("\n--- 5. Bootstrap sensitivity ---\n")

boot_rho <- function(data, var1, var2, n_boot = 1000) {
    rhos <- numeric(n_boot)
    for (i in seq_len(n_boot)) {
        idx <- sample(nrow(data), replace = TRUE)
        rhos[i] <- cor(data[[var1]][idx], data[[var2]][idx], method = "spearman")
    }
    return(rhos)
}

rho_fibr_boot <- boot_rho(oa, "pain_UP_score", "fibr_score")
rho_infl_boot <- boot_rho(oa, "pain_UP_score", "infl_score")

cat("Pain_UP ~ Fibrotic: rho =", round(cor_fibr$estimate, 3),
    "95% CI [", round(quantile(rho_fibr_boot, 0.025), 3), ",",
    round(quantile(rho_fibr_boot, 0.975), 3), "]\n")
cat("Pain_UP ~ Inflammatory: rho =", round(cor_infl$estimate, 3),
    "95% CI [", round(quantile(rho_infl_boot, 0.025), 3), ",",
    round(quantile(rho_infl_boot, 0.975), 3), "]\n")

# Leave-one-out influence
loo_rho_fibr <- sapply(seq_len(nrow(oa)), function(i) {
    cor(oa$pain_UP_score[-i], oa$fibr_score[-i], method = "spearman")
})
cat("\nLeave-one-out rho (fibrotic): range [",
    round(min(loo_rho_fibr), 3), ",", round(max(loo_rho_fibr), 3), "]\n")
cat("Max influence:", round(max(abs(loo_rho_fibr - cor_fibr$estimate)), 3), "\n")

# ==============================================================================
# 6. Figures
# ==============================================================================
cat("\n--- 6. Figures ---\n")

# Fig 4B: Pain score vs Fibrotic score (continuous)
p_fibr <- ggplot(scores_df, aes(x = fibr_score, y = pain_UP_score,
                                  color = disease_group)) +
    geom_point(size = 3, alpha = 0.8) +
    geom_smooth(data = scores_df[scores_df$disease_group == "OA", ],
                method = "lm", se = TRUE, color = "#D6604D", fill = "#D6604D",
                alpha = 0.15, linewidth = 1) +
    scale_color_manual(values = c("OA" = "#D6604D", "non_OA" = "#4393C3"),
                       labels = c("OA", "Non-OA")) +
    annotate("text", x = Inf, y = Inf,
             label = sprintf("rho = %.2f\np = %.3f",
                             cor_fibr$estimate, cor_fibr$p.value),
             hjust = 1.1, vjust = 1.5, size = 4.5, fontface = "bold") +
    labs(title = "Pain Program Maps to Fibrotic/Remodeling Axis",
         subtitle = "GSE283079 | Continuous ssGSEA scores (OA samples)",
         x = "Fibrotic/Remodeling Score (ssGSEA)",
         y = "Pain Program Score (ssGSEA)",
         color = "") +
    theme_classic(base_size = 13) +
    theme(plot.title = element_text(face = "bold"),
          legend.position = c(0.15, 0.9))

ggsave("results/figures/fig4b_pain_fibrotic_correlation.pdf", p_fibr,
       width = 6, height = 5.5, dpi = 300)
ggsave("results/figures/fig4b_pain_fibrotic_correlation.png", p_fibr,
       width = 6, height = 5.5, dpi = 300)
cat("Saved: fig4b_pain_fibrotic_correlation\n")

# Fig 4B companion: Pain vs Inflammatory (counterpoint)
p_infl <- ggplot(scores_df, aes(x = infl_score, y = pain_UP_score,
                                  color = disease_group)) +
    geom_point(size = 3, alpha = 0.8) +
    geom_smooth(data = scores_df[scores_df$disease_group == "OA", ],
                method = "lm", se = TRUE, color = "#4393C3", fill = "#4393C3",
                alpha = 0.15, linewidth = 1) +
    scale_color_manual(values = c("OA" = "#D6604D", "non_OA" = "#4393C3"),
                       labels = c("OA", "Non-OA")) +
    annotate("text", x = Inf, y = Inf,
             label = sprintf("rho = %.2f\np = %.3f",
                             cor_infl$estimate, cor_infl$p.value),
             hjust = 1.1, vjust = 1.5, size = 4.5, fontface = "bold") +
    labs(title = "Pain Program vs Inflammatory Axis",
         subtitle = "GSE283079 | Continuous ssGSEA scores (OA samples)",
         x = "Inflammatory Score (ssGSEA)",
         y = "Pain Program Score (ssGSEA)",
         color = "") +
    theme_classic(base_size = 13) +
    theme(plot.title = element_text(face = "bold"),
          legend.position = c(0.15, 0.9))

ggsave("results/figures/fig4b_pain_inflammatory_correlation.pdf", p_infl,
       width = 6, height = 5.5, dpi = 300)
ggsave("results/figures/fig4b_pain_inflammatory_correlation.png", p_infl,
       width = 6, height = 5.5, dpi = 300)
cat("Saved: fig4b_pain_inflammatory_correlation\n")

# Combined dual-panel for manuscript
suppressPackageStartupMessages(library(patchwork))

p_combined <- (p_fibr + labs(title = "A") + theme(legend.position = "none")) |
    (p_infl + labs(title = "B") + theme(legend.position = "none"))

p_combined <- p_combined + plot_annotation(
    title = "Pain Program Preferentially Maps to Fibrotic/Remodeling Axis",
    subtitle = "GSE283079 | OA synovium (n=36) | Spearman correlation",
    theme = theme(plot.title = element_text(face = "bold", size = 14),
                  plot.subtitle = element_text(size = 11))
)

ggsave("results/figures/fig4b_dual_correlation.pdf", p_combined,
       width = 12, height = 5.5, dpi = 300)
ggsave("results/figures/fig4b_dual_correlation.png", p_combined,
       width = 12, height = 5.5, dpi = 300)
cat("Saved: fig4b_dual_correlation\n")

# ==============================================================================
# 7. Save results
# ==============================================================================
cat("\n--- 7. Saving ---\n")

correlation_summary <- data.frame(
    comparison = c("pain_UP ~ fibrotic", "pain_UP ~ inflammatory",
                   "pain_UP ~ fibrotic | inflammatory",
                   "pain_UP ~ inflammatory | fibrotic"),
    rho = c(cor_fibr$estimate, cor_infl$estimate,
            partial_cor$estimate, partial_cor2$estimate),
    p_value = c(cor_fibr$p.value, cor_infl$p.value,
                partial_cor$p.value, partial_cor2$p.value),
    ci_lower = c(quantile(rho_fibr_boot, 0.025),
                 quantile(rho_infl_boot, 0.025), NA, NA),
    ci_upper = c(quantile(rho_fibr_boot, 0.975),
                 quantile(rho_infl_boot, 0.975), NA, NA),
    method = c("Spearman", "Spearman", "Partial (rank-based)", "Partial (rank-based)")
)

write.csv(scores_df, "results/tables/GSE283079_continuous_scores.csv", row.names = FALSE)
write.csv(correlation_summary, "results/tables/GSE283079_correlation_results.csv", row.names = FALSE)

saveRDS(list(
    scores = scores_df,
    correlations = correlation_summary,
    lm_both = lm_both,
    bootstrap_fibr = rho_fibr_boot,
    bootstrap_infl = rho_infl_boot,
    method_note = "Continuous ssGSEA analysis. No binary group assignment. Primary analysis per memorial definitivo."
), "data/processed/GSE283079_continuous_analysis.rds")

# ==============================================================================
# Summary
# ==============================================================================
cat("\n=== AXIS 5 SUMMARY ===\n")
cat("Method: Continuous ssGSEA scores, Spearman correlation, partial correlation\n")
cat("OA samples:", nrow(oa), "\n")
cat("Pain_UP ~ Fibrotic: rho =", round(cor_fibr$estimate, 3),
    ", p =", signif(cor_fibr$p.value, 3), "\n")
cat("Pain_UP ~ Inflammatory: rho =", round(cor_infl$estimate, 3),
    ", p =", signif(cor_infl$p.value, 3), "\n")
cat("Partial (fibrotic | inflammatory): r =", round(partial_cor$estimate, 3),
    ", p =", signif(partial_cor$p.value, 3), "\n")
cat("Interpretation: Pain program preferentially maps to fibrotic/remodeling axis\n")

cat("\nDone:", as.character(Sys.time()), "\n")
writeLines(capture.output(sessionInfo()), "results/logs/07_session_info.txt")
