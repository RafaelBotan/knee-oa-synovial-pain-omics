#!/usr/bin/env Rscript
# ==============================================================================
# 06_disease_dissociation.R
# Axis 4: Show pain program is NOT a generic OA-vs-healthy signature
# Dataset: GSE89408 (n=50, OA vs Normal synovium)
# Seed: 20260312
# ==============================================================================

set.seed(20260312)

suppressPackageStartupMessages({
    library(edgeR)
    library(limma)
    library(fgsea)
})

cat("=== Axis 4: Disease Dissociation (GSE89408) ===\n")
cat("Date:", as.character(Sys.time()), "\n\n")

# Load discovery results
disc <- readRDS("data/processed/GSE99662_deseq2_results.rds")
pain_up_genes <- disc$pain_up$gene_symbol[!is.na(disc$pain_up$gene_symbol)]
pain_down_genes <- disc$pain_down$gene_symbol[!is.na(disc$pain_down$gene_symbol)]
pain_geneset <- list(
    pain_UP = pain_up_genes,
    pain_DOWN = pain_down_genes,
    pain_ALL = c(pain_up_genes, pain_down_genes)
)
cat("Pain signature:", length(pain_up_genes), "UP,", length(pain_down_genes), "DOWN\n\n")

# Load GSE89408
dat_89 <- readRDS("data/processed/GSE89408_preprocessed.rds")
counts_89 <- dat_89$counts_filtered
pdata_89 <- dat_89$pdata

cat("Samples:", ncol(counts_89), "\n")
cat("Groups:", table(pdata_89$disease_group), "\n\n")

# limma-voom DE: OA vs Normal
group_89 <- factor(pdata_89$disease_group, levels = c("Normal", "OA"))
dge_89 <- DGEList(counts = counts_89, group = group_89)
dge_89 <- calcNormFactors(dge_89)

design_89 <- model.matrix(~ group_89)
v_89 <- voom(dge_89, design_89)
fit_89 <- lmFit(v_89, design_89)
fit_89 <- eBayes(fit_89)

tt_89 <- topTable(fit_89, coef = 2, number = Inf, sort.by = "none")
tt_89$gene <- rownames(tt_89)
cat("DE genes (padj<0.05):", sum(tt_89$adj.P.Val < 0.05, na.rm = TRUE), "\n")

# fgsea: test if pain program is enriched in OA-vs-Normal
ranks_89 <- setNames(tt_89$t, tt_89$gene)
ranks_89 <- sort(ranks_89, decreasing = TRUE)

fgsea_89 <- fgsea(pathways = pain_geneset, stats = ranks_89,
                    minSize = 3, maxSize = 500)
cat("\nfgsea results (pain program in OA-vs-Normal contrast):\n")
print(fgsea_89[, .(pathway, pval, padj, NES, size)])

cat("\nInterpretation: pain_UP NES < 0 means the pain program is NOT enriched\n")
cat("in a generic OA-vs-healthy contrast -> disease-dissociated program\n")

# Save
write.csv(as.data.frame(fgsea_89[, -"leadingEdge"]),
          "results/tables/GSE89408_disease_dissociation.csv", row.names = FALSE)

saveRDS(list(
    fgsea = fgsea_89,
    ranks = ranks_89,
    tt = tt_89
), "data/processed/GSE89408_dissociation_results.rds")

cat("\nDone:", as.character(Sys.time()), "\n")
writeLines(capture.output(sessionInfo()), "results/logs/06_session_info.txt")
