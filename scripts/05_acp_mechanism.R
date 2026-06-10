#!/usr/bin/env Rscript
# ==============================================================================
# 08_acp_mechanism_v2.R
# Phase 8: ACP Mechanism Matching (GSE157364) — CORRECTED
# KEY CORRECTION: Donor blocking (~ donor + treatment) per reviewer
# 4 donors x 4 treatments x 2 cell types
# Primary contrast: ACP+TNF vs TNF (reversal of inflammation)
# Main result: fibroblast-specific (per reviewer recommendation)
# Seed: 20260312
# ==============================================================================

set.seed(20260312)

suppressPackageStartupMessages({
    library(limma)
    library(edgeR)
    library(fgsea)
    library(readxl)
    library(ggplot2)
    library(tidyverse)
    library(ComplexHeatmap)
    library(circlize)
})

cat("=== PHASE 8v2: ACP Mechanism Matching (GSE157364) — WITH DONOR BLOCKING ===\n")
cat("Date:", as.character(Sys.time()), "\n\n")

# Load data
dat <- readRDS("data/processed/GSE157364_preprocessed.rds")
pdata <- dat$pdata
counts_mac_raw <- dat$counts_mac
counts_fib_raw <- dat$counts_fib

# Load pain signature
disc <- readRDS("data/processed/GSE99662_deseq2_results.rds")
pain_up <- disc$pain_up$gene_symbol[!is.na(disc$pain_up$gene_symbol)]
pain_down <- disc$pain_down$gene_symbol[!is.na(disc$pain_down$gene_symbol)]
pain_geneset <- list(pain_UP = pain_up, pain_DOWN = pain_down)

cat("Pain signature: ", length(pain_up), "UP,", length(pain_down), "DOWN\n")

# ==============================================================================
# Helper: process Excel count matrix
# ==============================================================================
process_excel_counts <- function(df, cell_type_label) {
    cat(sprintf("\n--- Processing %s ---\n", cell_type_label))
    cat("  Raw dimensions:", nrow(df), "x", ncol(df), "\n")

    count_cols <- grep("_rep[0-9]", colnames(df))
    if (length(count_cols) == 0) {
        count_cols <- grep("FBS|PRP|TNF", colnames(df))
    }
    cat("  Count columns identified:", length(count_cols), "\n")

    if ("gene_name" %in% colnames(df)) {
        genes <- df$gene_name
    } else {
        genes <- df[[1]]
    }

    counts <- as.matrix(df[, count_cols])
    rownames(counts) <- make.unique(as.character(genes))
    storage.mode(counts) <- "double"
    counts <- round(counts)
    counts[is.na(counts)] <- 0
    counts[counts < 0] <- 0

    cat("  Count matrix:", nrow(counts), "genes x", ncol(counts), "samples\n")
    cat("  Sample names:", paste(colnames(counts), collapse = ", "), "\n")
    return(counts)
}

# ==============================================================================
# Helper: run limma-voom WITH donor blocking
# ==============================================================================
run_limma_blocked <- function(counts, cell_type_label) {
    cat(sprintf("\n=== %s: limma-voom with donor blocking ===\n", cell_type_label))

    # Parse treatment and donor from column names
    # Expected: FBS_rep1, FBS_rep2, ..., TNF.PRP_rep4
    sample_names <- colnames(counts)
    treatment <- gsub("_rep[0-9]+", "", sample_names)
    donor <- gsub(".*_rep", "donor", sample_names)

    cat("  Treatments:", paste(unique(treatment), collapse = ", "), "\n")
    cat("  Donors:", paste(unique(donor), collapse = ", "), "\n")

    # Factor with FBS as reference
    treatment <- factor(treatment, levels = c("FBS", "PRP", "TNF", "TNF.PRP"))
    donor <- factor(donor)

    cat("  Treatment table:\n")
    print(table(treatment))
    cat("  Donor table:\n")
    print(table(donor))

    # Check full rank
    cat("  Design: ~ donor + treatment (blocking on donor)\n")

    # Filter and normalize
    dge <- DGEList(counts = counts, group = treatment)
    keep <- filterByExpr(dge, group = treatment)
    cat("  Genes after filter:", sum(keep), "\n")
    dge <- dge[keep, , keep.lib.sizes = FALSE]
    dge <- calcNormFactors(dge)

    # CORRECTED DESIGN: ~ donor + treatment (donor as blocking factor)
    design <- model.matrix(~ donor + treatment)
    cat("  Design matrix columns:", paste(colnames(design), collapse = ", "), "\n")
    cat("  Design matrix rank:", qr(design)$rank, "of", ncol(design), "\n")

    v <- voom(dge, design)
    fit <- lmFit(v, design)
    fit <- eBayes(fit, robust = TRUE)

    # Extract results for treatment coefficients
    # With ~ donor + treatment (FBS as reference):
    # treatmentPRP = ACP vs FBS
    # treatmentTNF = TNF vs FBS
    # treatmentTNF.PRP = ACP+TNF vs FBS
    # For ACP+TNF vs TNF: need contrast (TNF.PRP - TNF)
    contrast_names <- c("TNF_vs_FBS", "ACP_TNF_vs_TNF", "ACP_vs_FBS", "ACP_TNF_vs_FBS")

    # Build contrast matrix for the treatment effects
    cm <- makeContrasts(
        TNF_vs_FBS = treatmentTNF,
        ACP_TNF_vs_TNF = treatmentTNF.PRP - treatmentTNF,
        ACP_vs_FBS = treatmentPRP,
        ACP_TNF_vs_FBS = treatmentTNF.PRP,
        levels = design
    )

    fit2 <- contrasts.fit(fit, cm)
    fit2 <- eBayes(fit2, robust = TRUE)

    results <- list()
    for (i in 1:ncol(cm)) {
        tt <- topTable(fit2, coef = i, number = Inf, sort.by = "none")
        tt$gene <- rownames(tt)
        results[[contrast_names[i]]] <- tt
        cat(sprintf("  %s: %d DE (padj<0.10), %d DE (padj<0.05)\n",
            contrast_names[i],
            sum(tt$adj.P.Val < 0.10, na.rm = TRUE),
            sum(tt$adj.P.Val < 0.05, na.rm = TRUE)))
    }

    # fgsea for ACP reversal (ACP+TNF vs TNF)
    ranks <- setNames(results$ACP_TNF_vs_TNF$t, results$ACP_TNF_vs_TNF$gene)
    ranks <- sort(ranks, decreasing = TRUE)

    fgsea_res <- fgsea(pathways = pain_geneset, stats = ranks,
                       minSize = 3, maxSize = 500)
    cat(sprintf("\n  %s fgsea (ACP+TNF vs TNF):\n", cell_type_label))
    print(fgsea_res[, .(pathway, pval, padj, NES, size)])

    return(list(
        results = results,
        fgsea = fgsea_res,
        design = design,
        fit = fit2,
        ranks = ranks
    ))
}

# ==============================================================================
# Process and analyze both cell types
# ==============================================================================
counts_mac <- process_excel_counts(counts_mac_raw, "Macrophages")
counts_fib <- process_excel_counts(counts_fib_raw, "Fibroblasts")

mac_out <- run_limma_blocked(counts_mac, "Macrophages")
fib_out <- run_limma_blocked(counts_fib, "Fibroblasts")

mac_results <- mac_out$results
fib_results <- fib_out$results
fgsea_mac <- mac_out$fgsea
fgsea_fib <- fib_out$fgsea

# ==============================================================================
# Stouffer combination (macrophages + fibroblasts)
# ==============================================================================
cat("\n--- Stouffer Signed Z Combination ---\n")

stouffer_combine <- function(fgsea_mac, fgsea_fib, pathway_name) {
    z_mac <- qnorm(1 - fgsea_mac$pval[fgsea_mac$pathway == pathway_name] / 2) *
        sign(fgsea_mac$NES[fgsea_mac$pathway == pathway_name])
    z_fib <- qnorm(1 - fgsea_fib$pval[fgsea_fib$pathway == pathway_name] / 2) *
        sign(fgsea_fib$NES[fgsea_fib$pathway == pathway_name])

    if (length(z_mac) == 0 || length(z_fib) == 0) return(NULL)
    z_mac[is.infinite(z_mac)] <- sign(z_mac[is.infinite(z_mac)]) * 5
    z_fib[is.infinite(z_fib)] <- sign(z_fib[is.infinite(z_fib)]) * 5

    z_combined <- (z_mac + z_fib) / sqrt(2)
    p_combined <- 2 * pnorm(-abs(z_combined))

    data.frame(
        pathway = pathway_name,
        z_mac = z_mac, z_fib = z_fib,
        z_combined = z_combined, p_combined = p_combined,
        NES_mac = fgsea_mac$NES[fgsea_mac$pathway == pathway_name],
        NES_fib = fgsea_fib$NES[fgsea_fib$pathway == pathway_name]
    )
}

stouffer_results <- rbind(
    stouffer_combine(fgsea_mac, fgsea_fib, "pain_UP"),
    stouffer_combine(fgsea_mac, fgsea_fib, "pain_DOWN")
)

cat("  Stouffer combination results:\n")
print(stouffer_results)

# ==============================================================================
# Specific reversed/restored genes
# ==============================================================================
cat("\n--- Specific Reversed Genes ---\n")

reversed_genes <- data.frame()
for (gene in pain_up) {
    mac_tnf <- mac_results$TNF_vs_FBS
    mac_acp <- mac_results$ACP_TNF_vs_TNF
    fib_tnf <- fib_results$TNF_vs_FBS
    fib_acp <- fib_results$ACP_TNF_vs_TNF

    lfc_tnf_mac <- if (gene %in% mac_tnf$gene) mac_tnf$logFC[mac_tnf$gene == gene] else NA
    lfc_acp_mac <- if (gene %in% mac_acp$gene) mac_acp$logFC[mac_acp$gene == gene] else NA
    p_acp_mac   <- if (gene %in% mac_acp$gene) mac_acp$adj.P.Val[mac_acp$gene == gene] else NA
    lfc_tnf_fib <- if (gene %in% fib_tnf$gene) fib_tnf$logFC[fib_tnf$gene == gene] else NA
    lfc_acp_fib <- if (gene %in% fib_acp$gene) fib_acp$logFC[fib_acp$gene == gene] else NA
    p_acp_fib   <- if (gene %in% fib_acp$gene) fib_acp$adj.P.Val[fib_acp$gene == gene] else NA

    reversed_genes <- rbind(reversed_genes, data.frame(
        gene = gene,
        lfc_TNF_mac = lfc_tnf_mac, lfc_ACP_mac = lfc_acp_mac, padj_ACP_mac = p_acp_mac,
        lfc_TNF_fib = lfc_tnf_fib, lfc_ACP_fib = lfc_acp_fib, padj_ACP_fib = p_acp_fib,
        reversed_mac = !is.na(lfc_acp_mac) && lfc_acp_mac < 0,
        reversed_fib = !is.na(lfc_acp_fib) && lfc_acp_fib < 0,
        stringsAsFactors = FALSE
    ))
}

cat("  Reversed in macrophages:", sum(reversed_genes$reversed_mac), "/", length(pain_up), "\n")
cat("  Reversed in fibroblasts:", sum(reversed_genes$reversed_fib), "/", length(pain_up), "\n")
cat("  Reversed in BOTH:", sum(reversed_genes$reversed_mac & reversed_genes$reversed_fib), "\n")

# MAIN RESULT: Fibroblast-specific reversal (per reviewer)
cat("\n--- MAIN RESULT: Fibroblast-Specific ACP Reversal ---\n")
fib_reversed <- reversed_genes[reversed_genes$reversed_fib, ]
cat("  Fibroblast-reversed pain genes:", nrow(fib_reversed), "/", length(pain_up), "\n")
if (nrow(fib_reversed) > 0) {
    fib_reversed_sorted <- fib_reversed[order(fib_reversed$lfc_ACP_fib), ]
    cat("  Top reversed (by LFC magnitude):\n")
    print(head(fib_reversed_sorted[, c("gene", "lfc_TNF_fib", "lfc_ACP_fib", "padj_ACP_fib")], 15))
}

both_reversed <- reversed_genes[reversed_genes$reversed_mac & reversed_genes$reversed_fib, ]
if (nrow(both_reversed) > 0) {
    cat("\n  Genes reversed in BOTH cell types:\n")
    print(both_reversed[, c("gene", "lfc_ACP_mac", "lfc_ACP_fib")])
}

# ==============================================================================
# Save results
# ==============================================================================
write.csv(reversed_genes, "results/tables/GSE157364_acp_reversal_genes_v2.csv",
          row.names = FALSE)
write.csv(stouffer_results, "results/tables/GSE157364_stouffer_combination_v2.csv",
          row.names = FALSE)

for (ct in c("mac", "fib")) {
    res <- if (ct == "mac") mac_results else fib_results
    for (contrast in names(res)) {
        write.csv(res[[contrast]],
                  sprintf("results/tables/GSE157364_%s_%s_v2.csv", ct, contrast),
                  row.names = FALSE)
    }
}

saveRDS(list(
    mac_results = mac_results,
    fib_results = fib_results,
    fgsea_mac = fgsea_mac,
    fgsea_fib = fgsea_fib,
    stouffer = stouffer_results,
    reversed_genes = reversed_genes,
    design_note = "~ donor + treatment (donor blocking, FBS as reference)",
    correction = "v2: added donor blocking per reviewer recommendation"
), "data/processed/GSE157364_acp_results_v2.rds")

# ==============================================================================
# FIGURE: Publication-quality ACP Reversal Heatmap (fibroblast-centered)
# ==============================================================================
cat("\n--- Generating Publication Figures ---\n")

# Fig 5A: Fibroblast ACP reversal heatmap (main figure)
pain_genes_in_fib <- reversed_genes[!is.na(reversed_genes$lfc_TNF_fib), ]

mat_fib <- as.matrix(pain_genes_in_fib[, c("lfc_TNF_fib", "lfc_ACP_fib")])
rownames(mat_fib) <- pain_genes_in_fib$gene
colnames(mat_fib) <- c("TNF vs FBS", "ACP+TNF vs TNF")

# Color annotation for reversal status
rev_status <- ifelse(pain_genes_in_fib$reversed_fib, "Reversed", "Not reversed")
ha <- rowAnnotation(
    `ACP effect` = rev_status,
    col = list(`ACP effect` = c("Reversed" = "#2166AC", "Not reversed" = "#D6604D")),
    annotation_name_gp = gpar(fontsize = 9)
)

col_fun <- colorRamp2(c(-3, 0, 3), c("#2166AC", "white", "#B2182B"))

pdf("results/figures/fig5a_acp_fibroblast_heatmap.pdf", width = 7, height = 10)
ht <- Heatmap(mat_fib,
    name = "log2FC",
    col = col_fun,
    cluster_columns = FALSE,
    cluster_rows = TRUE,
    show_row_dend = FALSE,
    row_names_gp = gpar(fontsize = 8),
    column_names_gp = gpar(fontsize = 11),
    right_annotation = ha,
    column_title = "Fibroblast ACP Reversal of Pain Genes",
    column_title_gp = gpar(fontsize = 13, fontface = "bold"),
    cell_fun = function(j, i, x, y, width, height, fill) {
        val <- mat_fib[i, j]
        if (!is.na(val) && abs(val) > 1) {
            grid.text(sprintf("%.1f", val), x, y, gp = gpar(fontsize = 7))
        }
    },
    heatmap_legend_param = list(title_gp = gpar(fontsize = 10))
)
draw(ht)
dev.off()

png("results/figures/fig5a_acp_fibroblast_heatmap.png", width = 7, height = 10, units = "in", res = 300)
draw(ht)
dev.off()
cat("  Saved: fig5a_acp_fibroblast_heatmap\n")

# Fig 5B: Side-by-side comparison Mac vs Fib
plot_data <- reversed_genes %>%
    select(gene, lfc_TNF_mac, lfc_ACP_mac, lfc_TNF_fib, lfc_ACP_fib) %>%
    pivot_longer(-gene, names_to = "contrast", values_to = "logFC") %>%
    mutate(
        cell_type = ifelse(grepl("mac", contrast), "Macrophage", "Fibroblast"),
        comparison = ifelse(grepl("TNF_", contrast), "TNF vs FBS", "ACP+TNF vs TNF")
    ) %>%
    filter(!is.na(logFC))

plot_data$cell_type <- factor(plot_data$cell_type, levels = c("Fibroblast", "Macrophage"))

p_reversal <- ggplot(plot_data, aes(x = comparison, y = gene, fill = logFC)) +
    geom_tile(color = "white", linewidth = 0.5) +
    facet_wrap(~ cell_type) +
    scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B",
                         midpoint = 0, name = expression(log[2]~FC),
                         limits = c(-4, 4), oob = scales::squish) +
    labs(title = "ACP Reversal of Pain Gene Expression",
         subtitle = "GSE157364 | Donor-blocked model (~ donor + treatment)",
         x = "", y = "") +
    theme_classic(base_size = 11) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1),
          plot.title = element_text(face = "bold"),
          strip.background = element_rect(fill = "grey90"),
          strip.text = element_text(face = "bold", size = 12))

ggsave("results/figures/fig5b_acp_reversal_both_celltypes.pdf", p_reversal,
       width = 10, height = 9, dpi = 300)
ggsave("results/figures/fig5b_acp_reversal_both_celltypes.png", p_reversal,
       width = 10, height = 9, dpi = 300)
cat("  Saved: fig5b_acp_reversal_both_celltypes\n")

# Fig 5C: NES barplot (fibroblast main, macrophage supplementary)
fgsea_plot <- rbind(
    data.frame(cell_type = "Fibroblast", pathway = fgsea_fib$pathway,
               NES = fgsea_fib$NES, pval = fgsea_fib$pval, padj = fgsea_fib$padj),
    data.frame(cell_type = "Macrophage", pathway = fgsea_mac$pathway,
               NES = fgsea_mac$NES, pval = fgsea_mac$pval, padj = fgsea_mac$padj)
)
fgsea_plot$sig_label <- ifelse(fgsea_plot$padj < 0.01, "***",
                                ifelse(fgsea_plot$padj < 0.05, "**",
                                       ifelse(fgsea_plot$padj < 0.10, "*", "ns")))
fgsea_plot$cell_type <- factor(fgsea_plot$cell_type, levels = c("Fibroblast", "Macrophage"))

p_nes <- ggplot(fgsea_plot, aes(x = cell_type, y = NES, fill = pathway)) +
    geom_col(position = position_dodge(0.8), width = 0.7, alpha = 0.85) +
    geom_text(aes(label = sig_label), position = position_dodge(0.8),
              vjust = ifelse(fgsea_plot$NES > 0, -0.5, 1.5), size = 5) +
    scale_fill_manual(values = c("pain_UP" = "#B2182B", "pain_DOWN" = "#2166AC"),
                      labels = c("Pain UP genes", "Pain DOWN genes"), name = "") +
    geom_hline(yintercept = 0) +
    labs(title = "ACP Effect on Pain Gene Programs",
         subtitle = "fgsea: ACP+TNF vs TNF | Donor-blocked model",
         y = "Normalized Enrichment Score",
         x = "") +
    theme_classic(base_size = 13) +
    theme(legend.position = "bottom",
          plot.title = element_text(face = "bold"),
          axis.text.x = element_text(face = "bold", size = 12))

ggsave("results/figures/fig5c_acp_nes_by_celltype.pdf", p_nes, width = 6, height = 5, dpi = 300)
ggsave("results/figures/fig5c_acp_nes_by_celltype.png", p_nes, width = 6, height = 5, dpi = 300)
cat("  Saved: fig5c_acp_nes_by_celltype\n")

# ==============================================================================
# Summary
# ==============================================================================
cat("\n=== PHASE 8v2 SUMMARY ===\n")
cat("Dataset: GSE157364 (ACP mechanism, 4 donors x 4 treatments x 2 cell types)\n")
cat("Method: limma-voom + eBayes(robust=TRUE)\n")
cat("Design: ~ donor + treatment (DONOR BLOCKING)\n")
cat("Primary contrast: ACP+TNF vs TNF\n\n")
cat("MAIN RESULT (Fibroblasts):\n")
cat("  fgsea pain_UP NES:", round(fgsea_fib$NES[fgsea_fib$pathway == "pain_UP"], 3), "\n")
cat("  fgsea pain_UP pval:", signif(fgsea_fib$pval[fgsea_fib$pathway == "pain_UP"], 4), "\n")
cat("  Pain genes reversed:", sum(reversed_genes$reversed_fib), "/", length(pain_up), "\n")
cat("\nSECONDARY (Macrophages):\n")
cat("  fgsea pain_UP NES:", round(fgsea_mac$NES[fgsea_mac$pathway == "pain_UP"], 3), "\n")
cat("  fgsea pain_UP pval:", signif(fgsea_mac$pval[fgsea_mac$pathway == "pain_UP"], 4), "\n")
cat("  Pain genes reversed:", sum(reversed_genes$reversed_mac), "/", length(pain_up), "\n")
cat("\nStouffer combined z (pain_UP):", round(stouffer_results$z_combined[1], 3), "\n")
cat("Stouffer combined p (pain_UP):", signif(stouffer_results$p_combined[1], 4), "\n")

cat("\nPhase 8v2 complete:", as.character(Sys.time()), "\n")
writeLines(capture.output(sessionInfo()), "results/logs/08v2_session_info.txt")
