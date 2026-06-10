#!/usr/bin/env Rscript
# ==============================================================================
# 05_wgcna_v2.R
# Phase 5: WGCNA on GSE283079 (n=41) — CORRECTED
# KEY CORRECTION: Remove circularity - correlate modules with EXTERNAL traits
# (disease group, inflammatory/fibrotic subtype) NOT ssGSEA-derived pain score
# Parameters: bicor, signed network, minModuleSize=30, mergeCutHeight=0.20
# Seed: 20260312
# ==============================================================================

set.seed(20260312)

suppressPackageStartupMessages({
    library(WGCNA)
    library(DESeq2)
    library(ggplot2)
    library(ComplexHeatmap)
    library(circlize)
})

allowWGCNAThreads()
cat("=== PHASE 5v2: WGCNA (GSE283079) — CIRCULARITY FIXED ===\n")
cat("Date:", as.character(Sys.time()), "\n\n")

# Load data
dat <- readRDS("data/processed/GSE283079_preprocessed.rds")
counts <- dat$counts_filtered
pdata <- dat$pdata

# Gene names: extract symbols from ENSG...._SYMBOL
gene_ids <- rownames(counts)
gene_symbols <- sub("^ENSG[0-9]+\\.[0-9]+_", "", gene_ids)
rownames(counts) <- make.unique(gene_symbols)

# Round and create DESeq2 for VST
counts <- round(counts)
dds <- DESeqDataSetFromMatrix(
    countData = counts,
    colData = data.frame(sample = colnames(counts), row.names = colnames(counts)),
    design = ~ 1
)
vsd <- vst(dds, blind = TRUE)
expr <- t(assay(vsd))  # WGCNA wants samples x genes

cat("Expression matrix:", nrow(expr), "samples x", ncol(expr), "genes\n")

# ==============================================================================
# Check for outlier samples
# ==============================================================================
cat("\n--- Checking for outliers ---\n")
sampleTree <- hclust(dist(expr), method = "average")

pdf("results/figures/qc_wgcna_sample_dendrogram_v2.pdf", width = 12, height = 6)
plot(sampleTree, main = "Sample Clustering (GSE283079)", sub = "", xlab = "",
     cex = 0.7, cex.main = 1.2)
dev.off()

heights <- sort(sampleTree$height, decreasing = TRUE)
cat("  Top merge heights:", round(head(heights, 5), 1), "\n")

# ==============================================================================
# Pick soft threshold
# ==============================================================================
cat("\n--- Picking soft threshold ---\n")
powers <- c(1:20)
sft <- pickSoftThreshold(expr, powerVector = powers, verbose = 0,
                          corFnc = "bicor", networkType = "signed")

cat("  Power | R2 | Mean connectivity\n")
for (i in seq_len(nrow(sft$fitIndices))) {
    fi <- sft$fitIndices[i, ]
    if (fi$SFT.R.sq > 0.7) {
        cat(sprintf("  %5d | %.2f | %.1f ***\n", fi$Power, fi$SFT.R.sq, fi$mean.k.))
    }
}

best_power <- sft$powerEstimate
if (is.na(best_power)) {
    best_power <- sft$fitIndices$Power[which.max(sft$fitIndices$SFT.R.sq)]
}
cat("  Selected power:", best_power, "\n")

# Save SFT plot
pdf("results/figures/qc_wgcna_sft_v2.pdf", width = 10, height = 5)
par(mfrow = c(1, 2))
plot(sft$fitIndices[, 1], -sign(sft$fitIndices[, 3]) * sft$fitIndices[, 2],
     xlab = "Soft Threshold (power)", ylab = "Scale Free Topology Model Fit (signed R2)",
     type = "n", main = "Scale independence")
text(sft$fitIndices[, 1], -sign(sft$fitIndices[, 3]) * sft$fitIndices[, 2],
     labels = powers, cex = 0.9, col = "red")
abline(h = 0.80, col = "red")
plot(sft$fitIndices[, 1], sft$fitIndices[, 5],
     xlab = "Soft Threshold (power)", ylab = "Mean Connectivity",
     type = "n", main = "Mean connectivity")
text(sft$fitIndices[, 1], sft$fitIndices[, 5], labels = powers, cex = 0.9, col = "red")
dev.off()

# ==============================================================================
# Build network and detect modules
# ==============================================================================
cat("\n--- Building network ---\n")

net <- blockwiseModules(
    expr,
    power = best_power,
    corType = "bicor",
    networkType = "signed",
    TOMType = "signed",
    minModuleSize = 30,
    mergeCutHeight = 0.20,
    deepSplit = 2,
    numericLabels = TRUE,
    pamRespectsDendro = FALSE,
    saveTOMs = FALSE,
    verbose = 3
)

cat("\n  Module sizes:\n")
module_sizes <- table(net$colors)
print(sort(module_sizes, decreasing = TRUE))
cat("  Number of modules:", length(unique(net$colors)) - 1, "(excluding grey)\n")

moduleLabels <- net$colors
moduleColors <- labels2colors(moduleLabels)

# ==============================================================================
# CORRECTED: Module-trait correlation with EXTERNAL traits only
# No ssGSEA pain score (that would be circular)
# ==============================================================================
cat("\n--- Module-trait correlation (EXTERNAL TRAITS ONLY) ---\n")

# Build trait data from external/clinical information
trait_data <- data.frame(
    is_OA = as.numeric(pdata$disease_group == "OA"),
    row.names = pdata$lib_name
)

# Add inflammatory/fibrotic subtype if available from v2 validation
ssgsea_v2_file <- "data/processed/GSE283079_ssgsea_v2.rds"
if (file.exists(ssgsea_v2_file)) {
    v2_dat <- readRDS(ssgsea_v2_file)
    v2_pdata <- v2_dat$pdata
    trait_data$inflammatory_score <- v2_pdata$infl_score[match(rownames(trait_data), v2_pdata$lib_name)]
    trait_data$fibrotic_score <- v2_pdata$fibr_score[match(rownames(trait_data), v2_pdata$lib_name)]
    trait_data$is_inflammatory <- as.numeric(v2_pdata$synovial_subtype[match(rownames(trait_data), v2_pdata$lib_name)] == "inflammatory")
    # Replace NA (non-OA samples) with 0 for binary
    trait_data$is_inflammatory[is.na(trait_data$is_inflammatory)] <- 0
    cat("  Added inflammatory/fibrotic subtype traits\n")
} else {
    cat("  NOTE: Run 04_validation_v2.R first for inflammatory/fibrotic traits\n")
    cat("  Using disease group (OA) as sole external trait\n")
}

# Match sample order
trait_data <- trait_data[rownames(expr), , drop = FALSE]
cat("  External traits:", paste(colnames(trait_data), collapse = ", "), "\n")

# Module eigengenes
MEs <- net$MEs
colnames(MEs) <- gsub("ME", "", colnames(MEs))

# Correlate modules with external traits
nSamples <- nrow(expr)
moduleTraitCor <- cor(MEs, trait_data, use = "p", method = "pearson")
moduleTraitPvalue <- corPvalueStudent(moduleTraitCor, nSamples)

cat("  Modules significantly correlated with traits (p<0.05):\n")
for (trait in colnames(trait_data)) {
    sig_mods <- which(moduleTraitPvalue[, trait] < 0.05)
    if (length(sig_mods) > 0) {
        for (m in sig_mods) {
            cat(sprintf("    ME%s ~ %s: r=%.3f, p=%.4f\n",
                rownames(moduleTraitCor)[m], trait,
                moduleTraitCor[m, trait], moduleTraitPvalue[m, trait]))
        }
    }
}

# ==============================================================================
# Pain signature overlap with modules (Fisher's exact — independent of correlation)
# ==============================================================================
cat("\n--- Pain signature enrichment in modules ---\n")

disc <- readRDS("data/processed/GSE99662_deseq2_results.rds")
pain_genes <- disc$sig$gene_symbol

module_list <- split(colnames(expr), moduleColors)
cat("  Testing overlap with", length(pain_genes), "pain signature genes\n")

pain_enrichment <- data.frame()
for (mod_color in names(module_list)) {
    mod_genes <- module_list[[mod_color]]
    overlap <- intersect(mod_genes, pain_genes)
    if (length(overlap) > 0) {
        a <- length(overlap)
        b <- length(mod_genes) - a
        c_val <- length(pain_genes) - a
        d <- ncol(expr) - a - b - c_val
        fisher_p <- fisher.test(matrix(c(a, b, c_val, d), 2, 2),
                                 alternative = "greater")$p.value
        cat(sprintf("    %s module: %d/%d pain genes (p=%.2e) [%s]\n",
            mod_color, a, length(mod_genes), fisher_p,
            paste(overlap, collapse = ", ")))
        pain_enrichment <- rbind(pain_enrichment, data.frame(
            module = mod_color, n_genes = length(mod_genes),
            n_overlap = a, overlap_genes = paste(overlap, collapse = ";"),
            fisher_p = fisher_p))
    }
}

# ==============================================================================
# Hub genes for pain-enriched modules
# ==============================================================================
cat("\n--- Hub genes ---\n")

geneModuleMembership <- as.data.frame(cor(expr, MEs, use = "p"))
colnames(geneModuleMembership) <- paste0("kME_", gsub("ME", "", colnames(geneModuleMembership)))

if (nrow(pain_enrichment) > 0) {
    top_module <- pain_enrichment$module[which.min(pain_enrichment$fisher_p)]
    cat("  Top pain-enriched module:", top_module, "\n")
    mod_genes <- module_list[[top_module]]
    mod_label <- which(labels2colors(0:max(moduleLabels)) == top_module) - 1
    kme_col <- paste0("kME_", mod_label)
    if (kme_col %in% colnames(geneModuleMembership)) {
        hub_kme <- geneModuleMembership[mod_genes, kme_col, drop = FALSE]
        hub_kme <- hub_kme[order(-hub_kme[, 1]), , drop = FALSE]
        cat("  Top 15 hub genes:\n")
        print(head(hub_kme, 15))
    }
}

# ==============================================================================
# Save results
# ==============================================================================
saveRDS(list(
    net = net,
    moduleColors = moduleColors,
    moduleLabels = moduleLabels,
    module_list = module_list,
    MEs = MEs,
    moduleTraitCor = moduleTraitCor,
    moduleTraitPvalue = moduleTraitPvalue,
    pain_enrichment = pain_enrichment,
    geneModuleMembership = geneModuleMembership,
    power = best_power,
    trait_data = trait_data,
    correction = "v2: removed circularity - external traits only, no ssGSEA pain score"
), "data/processed/GSE283079_wgcna_results_v2.rds")

write.csv(pain_enrichment, "results/tables/GSE283079_wgcna_pain_enrichment_v2.csv",
          row.names = FALSE)

# ==============================================================================
# FIGURE: Module-trait heatmap
# ==============================================================================
cat("\n--- Generating figures ---\n")

pdf("results/figures/fig3a_wgcna_module_trait_v2.pdf", width = 8, height = 10)
textMatrix <- paste(signif(moduleTraitCor, 2), "\n(",
                     signif(moduleTraitPvalue, 1), ")", sep = "")
dim(textMatrix) <- dim(moduleTraitCor)

par(mar = c(8, 8, 3, 3))
labeledHeatmap(
    Matrix = moduleTraitCor,
    xLabels = colnames(trait_data),
    yLabels = rownames(moduleTraitCor),
    ySymbols = paste0("ME", rownames(moduleTraitCor)),
    colorLabels = FALSE,
    colors = blueWhiteRed(50),
    textMatrix = textMatrix,
    setStdMargins = FALSE,
    cex.text = 0.6,
    zlim = c(-1, 1),
    main = "Module-Trait Relationships\n(External traits only, no circularity)"
)
dev.off()
cat("  Saved: fig3a_wgcna_module_trait_v2.pdf\n")

# Module dendrogram
pdf("results/figures/qc_wgcna_module_dendrogram_v2.pdf", width = 12, height = 6)
plotDendroAndColors(
    net$dendrograms[[1]],
    moduleColors[net$blockGenes[[1]]],
    "Module colors",
    dendroLabels = FALSE,
    hang = 0.03,
    addGuide = TRUE,
    guideHang = 0.05,
    main = "Gene Dendrogram and Module Colors (GSE283079)"
)
dev.off()
cat("  Saved: qc_wgcna_module_dendrogram_v2.pdf\n")

# ==============================================================================
# Summary
# ==============================================================================
cat("\n=== PHASE 5v2 SUMMARY ===\n")
cat("Dataset: GSE283079 (n=41)\n")
cat("Soft threshold power:", best_power, "\n")
cat("Number of modules:", length(unique(moduleColors)) - 1, "\n")
cat("CORRECTION: Modules correlated with external traits only (no circular ssGSEA)\n")
cat("External traits used:", paste(colnames(trait_data), collapse = ", "), "\n")
if (nrow(pain_enrichment) > 0) {
    cat("\nPain-enriched modules (Fisher's exact, independent test):\n")
    print(pain_enrichment[, c("module", "n_genes", "n_overlap", "fisher_p")])
}

cat("\nPhase 5v2 complete:", as.character(Sys.time()), "\n")
writeLines(capture.output(sessionInfo()), "results/logs/05v2_session_info.txt")
