#!/usr/bin/env Rscript
# ==============================================================================
# S1_gse176223_portability.R
# Supplementary: Portability test of pain program across site-specific phenotypes
# Dataset: GSE176223 (paired painful vs non-painful sites within knee)
# NOT validation — different biological question (intra-articular site-specific)
# Seed: 20260312
# ==============================================================================

set.seed(20260312)

suppressPackageStartupMessages({
    library(edgeR)
    library(limma)
    library(fgsea)
})

cat("=== Supplementary: GSE176223 Portability Test ===\n")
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

# Load GSE176223
dat_176 <- readRDS("data/processed/GSE176223_preprocessed.rds")
counts_176_raw <- dat_176$counts
pdata_176 <- dat_176$pdata

# Extract patient ID
pdata_176$patient_id <- gsub("-[A-Z]+$", "", pdata_176$title)
cat("Patients:", length(unique(pdata_176$patient_id)), "\n")
cat("Pain groups:", table(pdata_176$pain_binary), "\n")

# OA stage
if ("diagnosis" %in% colnames(pdata_176)) {
    pdata_176$oa_stage <- pdata_176$diagnosis
    cat("OA stages:", table(pdata_176$oa_stage), "\n")
} else {
    diag_col <- grep("diagnosis|stage", colnames(pdata_176), value = TRUE, ignore.case = TRUE)
    if (length(diag_col) > 0) pdata_176$oa_stage <- pdata_176[[diag_col[1]]]
    else pdata_176$oa_stage <- "Unknown"
}

counts_176_raw <- counts_176_raw[, pdata_176$title]

# ------- OVERALL PAIRED ANALYSIS -------
cat("\n--- Overall paired analysis ---\n")

patient_pain_table <- table(pdata_176$patient_id, pdata_176$pain_binary)
paired_patients <- rownames(patient_pain_table)[
    patient_pain_table[, "pain"] >= 1 & patient_pain_table[, "no_pain"] >= 1
]
cat("Patients with paired samples:", length(paired_patients), "\n")

paired_idx <- pdata_176$patient_id %in% paired_patients
pdata_paired <- pdata_176[paired_idx, ]
counts_paired <- counts_176_raw[, paired_idx]

group_paired <- factor(pdata_paired$pain_binary, levels = c("no_pain", "pain"))
patient_paired <- factor(pdata_paired$patient_id)

dge_176 <- DGEList(counts = counts_paired, group = group_paired)
keep_176 <- filterByExpr(dge_176, group = group_paired)
dge_176 <- dge_176[keep_176, , keep.lib.sizes = FALSE]
dge_176 <- calcNormFactors(dge_176)

design_176_paired <- model.matrix(~ patient_paired + group_paired)
v_176 <- voom(dge_176, design_176_paired)
fit_176 <- lmFit(v_176, design_176_paired)
fit_176 <- eBayes(fit_176)

pain_coef <- ncol(design_176_paired)
tt_176 <- topTable(fit_176, coef = pain_coef, number = Inf, sort.by = "none")
tt_176$gene <- rownames(tt_176)
cat("DE genes (padj<0.10):", sum(tt_176$adj.P.Val < 0.10, na.rm = TRUE), "\n")

ranks_176 <- setNames(tt_176$t, tt_176$gene)
ranks_176 <- sort(ranks_176, decreasing = TRUE)

fgsea_176 <- fgsea(pathways = pain_geneset, stats = ranks_176,
                     minSize = 3, maxSize = 500)
cat("\nfgsea (overall paired):\n")
print(fgsea_176[, .(pathway, pval, padj, NES, size)])

write.csv(tt_176, "results/tables/GSE176223_limma_paired.csv", row.names = FALSE)
write.csv(as.data.frame(fgsea_176[, -"leadingEdge"]),
          "results/tables/GSE176223_fgsea_paired.csv", row.names = FALSE)

# ------- STRATIFIED BY OA STAGE -------
cat("\n--- Stratified by OA stage ---\n")

for (stage in unique(pdata_176$oa_stage)) {
    cat(sprintf("\n>> Stage: %s\n", stage))
    stage_idx <- pdata_176$oa_stage == stage
    pdata_stage <- pdata_176[stage_idx, ]
    pt_table <- table(pdata_stage$patient_id, pdata_stage$pain_binary)
    paired_pts <- rownames(pt_table)[
        pt_table[, "pain"] >= 1 & pt_table[, "no_pain"] >= 1
    ]
    if (length(paired_pts) < 3) {
        cat("  Insufficient paired patients (", length(paired_pts), ")\n")
        next
    }
    stage_paired_idx <- pdata_stage$patient_id %in% paired_pts
    pdata_sp <- pdata_stage[stage_paired_idx, ]
    counts_sp <- counts_176_raw[, pdata_sp$title]
    group_sp <- factor(pdata_sp$pain_binary, levels = c("no_pain", "pain"))
    patient_sp <- droplevels(factor(pdata_sp$patient_id))
    dge_sp <- DGEList(counts = counts_sp, group = group_sp)
    keep_sp <- filterByExpr(dge_sp, group = group_sp)
    dge_sp <- dge_sp[keep_sp, , keep.lib.sizes = FALSE]
    dge_sp <- calcNormFactors(dge_sp)
    design_sp <- model.matrix(~ patient_sp + group_sp)
    if (qr(design_sp)$rank < ncol(design_sp)) {
        cat("  Rank-deficient design, skipping\n")
        next
    }
    v_sp <- voom(dge_sp, design_sp)
    fit_sp <- lmFit(v_sp, design_sp)
    fit_sp <- eBayes(fit_sp)
    tt_sp <- topTable(fit_sp, coef = ncol(design_sp), number = Inf, sort.by = "none")
    tt_sp$gene <- rownames(tt_sp)
    ranks_sp <- setNames(tt_sp$t, tt_sp$gene)
    ranks_sp <- sort(ranks_sp, decreasing = TRUE)
    fgsea_sp <- fgsea(pathways = pain_geneset, stats = ranks_sp, minSize = 3, maxSize = 500)
    cat(sprintf("  fgsea (stage=%s):\n", stage))
    print(fgsea_sp[, .(pathway, pval, padj, NES, size)])
    stage_clean <- gsub("[^A-Za-z0-9]", "_", stage)
    write.csv(tt_sp, sprintf("results/tables/GSE176223_limma_paired_%s.csv", stage_clean), row.names = FALSE)
    write.csv(as.data.frame(fgsea_sp[, -"leadingEdge"]),
              sprintf("results/tables/GSE176223_fgsea_paired_%s.csv", stage_clean), row.names = FALSE)
}

cat("\nNote: This is a PORTABILITY TEST, not validation.\n")
cat("GSE176223 measures site-specific pain (within-knee), not patient-level pain.\n")
cat("\nDone:", as.character(Sys.time()), "\n")
writeLines(capture.output(sessionInfo()), "results/logs/S1_session_info.txt")
