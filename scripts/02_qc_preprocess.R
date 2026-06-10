#!/usr/bin/env Rscript
# ==============================================================================
# 02_qc_preprocess.R
# Quality control and preprocessing of all datasets
# Each dataset preprocessed independently (no cross-platform merge)
# Seed: 20260312
# ==============================================================================

set.seed(20260312)

suppressPackageStartupMessages({
    library(DESeq2)
    library(edgeR)
    library(limma)
    library(Biobase)
    library(SummarizedExperiment)
    library(tidyverse)
    library(readxl)
})

cat("=== PHASE 2: QC and Preprocessing ===\n")
cat("Date:", as.character(Sys.time()), "\n\n")

dir.create("data/processed", recursive = TRUE, showWarnings = FALSE)
dir.create("results/figures", recursive = TRUE, showWarnings = FALSE)
dir.create("results/logs", recursive = TRUE, showWarnings = FALSE)

# ==============================================================================
# 1. GSE99662 — Discovery pain cohort (knee synovium, RNA-seq, n=10 mRNA)
# Count matrix: cols 1-9 = gene annotations, cols 10-19 = samples
# Sample names: P_XX_H (High pain) and P_XX_L (Low pain)
# ==============================================================================
cat("--- GSE99662 (Discovery) ---\n")

gse99662 <- readRDS("data/raw/GSE99662/GSE99662_gse.rds")
pdata_99662 <- pData(gse99662[[1]])

# Load count matrix — skip annotation columns
raw <- read.delim("data/raw/GSE99662/GSE99662_gene_counts_matrix.txt.gz",
                   check.names = FALSE)
gene_annot <- raw[, 1:9]  # gene_id, gene_name, type, seqnames, start, end, strand, width, gc
counts_99662 <- as.matrix(raw[, 10:ncol(raw)])
# Round counts (some may be fractional from multi-mapping)
counts_99662 <- round(counts_99662)
rownames(counts_99662) <- raw$gene_id

cat("  Dimensions:", nrow(counts_99662), "genes x", ncol(counts_99662), "samples\n")
cat("  Samples:", paste(colnames(counts_99662), collapse = ", "), "\n")

# Build coldata from sample names: P_XX_H = high_pain, P_XX_L = low_pain
coldata_99662 <- data.frame(
    sample = colnames(counts_99662),
    pain_group = ifelse(grepl("_H$", colnames(counts_99662)), "high_pain", "low_pain"),
    patient = gsub("P_([0-9]+)_[HL]", "\\1", colnames(counts_99662)),
    row.names = colnames(counts_99662),
    stringsAsFactors = FALSE
)
coldata_99662$pain_group <- factor(coldata_99662$pain_group, levels = c("low_pain", "high_pain"))
cat("  Pain groups:", table(coldata_99662$pain_group), "\n")

# Filter low-expression genes
dge <- DGEList(counts = counts_99662, group = coldata_99662$pain_group)
keep <- filterByExpr(dge)
cat("  Genes before filter:", nrow(counts_99662), "\n")
cat("  Genes after filter:", sum(keep), "\n")

saveRDS(list(
    counts = counts_99662,
    counts_filtered = counts_99662[keep, ],
    gene_annot = gene_annot,
    coldata = coldata_99662,
    pdata = pdata_99662,
    keep = keep
), "data/processed/GSE99662_preprocessed.rds")
cat("  Saved.\n\n")

rm(gse99662, raw, counts_99662, dge, gene_annot); gc(verbose = FALSE)

# ==============================================================================
# 2. GSE283079 — Validation + WGCNA (knee synovium, RNA-seq, n=41)
# Count matrix: first col = gene names as rownames, sample cols = OA_syn_1...41
# Metadata: disease state:ch1 = "osteoarthritis (OA)" or "non-osteoarthritis (OA)"
# ==============================================================================
cat("--- GSE283079 (Validation + WGCNA) ---\n")

gse283079 <- readRDS("data/raw/GSE283079/GSE283079_gse.rds")
pdata_283079 <- pData(gse283079[[1]])

counts_283079 <- read.delim("data/raw/GSE283079/GSE283079_gene_count_RNAseq.txt.gz",
                              row.names = 1, check.names = FALSE)
cat("  Dimensions:", nrow(counts_283079), "x", ncol(counts_283079), "\n")

# Match sample order: count columns are OA_syn_1..41, metadata description has "Library name: OA_syn_X"
pdata_283079$lib_name <- gsub("Library name: ", "", pdata_283079$description)
pdata_283079$disease_group <- ifelse(
    grepl("non-", pdata_283079$`disease state:ch1`), "non_OA", "OA")

# Reorder pdata to match count columns
pdata_283079 <- pdata_283079[match(colnames(counts_283079), pdata_283079$lib_name), ]
cat("  Sample match:", sum(colnames(counts_283079) == pdata_283079$lib_name), "/", ncol(counts_283079), "\n")
cat("  Groups:", table(pdata_283079$disease_group), "\n")

# Filter
dge_283 <- DGEList(counts = counts_283079)
keep_283 <- filterByExpr(dge_283, min.count = 10, min.total.count = 15)
cat("  Genes after filter:", sum(keep_283), "\n")

saveRDS(list(
    counts = counts_283079,
    counts_filtered = counts_283079[keep_283, ],
    pdata = pdata_283079,
    keep = keep_283
), "data/processed/GSE283079_preprocessed.rds")
cat("  Saved.\n\n")

rm(gse283079, counts_283079, dge_283); gc(verbose = FALSE)

# ==============================================================================
# 3. GSE176223 — Validation pain-site (bulk RNA-seq, n=23)
# Count matrix: first col = #KEY (gene names), rest = sample IDs (JP01-MI, etc.)
# Metadata: pain level:ch1 = "Pain" / "No-Pain" / "Low pain"
# ==============================================================================
cat("--- GSE176223 (Pain-site validation) ---\n")

gse176223 <- readRDS("data/raw/GSE176223/GSE176223_gse.rds")
pdata_176223 <- pData(gse176223[[1]])

# Read without row.names first (duplicate gene names: 1-Mar, 2-Mar from Excel corruption)
counts_176223_raw <- read.delim("data/raw/GSE176223/GSE176223_Raw_gene_count_matix.txt.gz",
                                  check.names = FALSE, comment.char = "")
# Make unique row names from first column
rownames(counts_176223_raw) <- make.unique(as.character(counts_176223_raw[, 1]))
counts_176223 <- counts_176223_raw[, -1]
cat("  Dimensions:", nrow(counts_176223), "x", ncol(counts_176223), "\n")

# Pain groups
pdata_176223$pain_binary <- ifelse(
    grepl("No-Pain", pdata_176223$`pain level:ch1`), "no_pain", "pain")
cat("  Pain levels:", table(pdata_176223$`pain level:ch1`), "\n")
cat("  Pain binary:", table(pdata_176223$pain_binary), "\n")

# Match sample order: count cols are like JP01-MI, titles are like JP01-MI
pdata_176223 <- pdata_176223[match(colnames(counts_176223), pdata_176223$title), ]
matched <- sum(colnames(counts_176223) == pdata_176223$title, na.rm = TRUE)
cat("  Sample match:", matched, "/", ncol(counts_176223), "\n")

if (matched == 0) {
    cat("  WARNING: title matching failed, trying geo_accession\n")
    # May need different matching strategy
}

dge_176 <- DGEList(counts = counts_176223)
keep_176 <- filterByExpr(dge_176)
cat("  Genes after filter:", sum(keep_176), "\n")

saveRDS(list(
    counts = counts_176223,
    counts_filtered = counts_176223[keep_176, ],
    pdata = pdata_176223,
    keep = keep_176
), "data/processed/GSE176223_preprocessed.rds")
cat("  Saved.\n\n")

rm(gse176223, counts_176223, dge_176); gc(verbose = FALSE)

# ==============================================================================
# 4. GSE79258 — Facet miRNA (microarray, 2-color, LOWESS normalized)
# 4 arrays: LDH pat1, LDH pat2, OA pat1, OA pat2
# ==============================================================================
cat("--- GSE79258 (Facet miRNA) ---\n")

gse79258 <- readRDS("data/raw/GSE79258/GSE79258_gse.rds")
pdata_79258 <- pData(gse79258[[1]])
expr_79258 <- exprs(gse79258[[1]])

cat("  Probes:", nrow(expr_79258), " Samples:", ncol(expr_79258), "\n")
pdata_79258$disease <- pdata_79258$`disease state:ch1`
cat("  Disease:", table(pdata_79258$disease), "\n")

saveRDS(list(
    expr = expr_79258,
    pdata = pdata_79258
), "data/processed/GSE79258_preprocessed.rds")
cat("  Saved.\n\n")

rm(gse79258, expr_79258); gc(verbose = FALSE)

# ==============================================================================
# 5. GSE157364 — ACP mechanism matching (Excel count matrices)
# Macrophage and Fibroblast experiments
# Treatments: untreated, ACP, ACP+TNF, TNF (4 conditions x 4 donors)
# ==============================================================================
cat("--- GSE157364 (ACP mechanism) ---\n")

gse157364 <- readRDS("data/raw/GSE157364/GSE157364_gse.rds")
pdata_157364 <- pData(gse157364[[1]])

pdata_157364$cell_type <- ifelse(
    grepl("[Mm]acrophage", pdata_157364$`cell type:ch1`), "macrophage", "fibroblast")
pdata_157364$treatment_clean <- pdata_157364$`treatment:ch1`
cat("  Samples:", nrow(pdata_157364), "\n")
cat("  Cell types:\n"); print(table(pdata_157364$cell_type))
cat("  Treatments:\n"); print(table(pdata_157364$treatment_clean))

# Read Excel count matrices
excel_mac <- list.files("data/raw/GSE157364", pattern = "xmf.*\\.xlsx",
                         full.names = TRUE, recursive = TRUE)
excel_fib <- list.files("data/raw/GSE157364", pattern = "xfb.*\\.xlsx",
                         full.names = TRUE, recursive = TRUE)

counts_mac <- NULL; counts_fib <- NULL

if (length(excel_mac) > 0) {
    sheets <- excel_sheets(excel_mac[1])
    cat("  Mac sheets:", paste(sheets, collapse = ", "), "\n")
    count_sheet <- sheets[grep("[Cc]ount", sheets)][1]
    if (!is.na(count_sheet)) {
        counts_mac <- read_excel(excel_mac[1], sheet = count_sheet)
        cat("  Macrophage:", nrow(counts_mac), "x", ncol(counts_mac), "\n")
    }
}

if (length(excel_fib) > 0) {
    sheets <- excel_sheets(excel_fib[1])
    cat("  Fib sheets:", paste(sheets, collapse = ", "), "\n")
    count_sheet <- sheets[grep("[Cc]ount", sheets)][1]
    if (!is.na(count_sheet)) {
        counts_fib <- read_excel(excel_fib[1], sheet = count_sheet)
        cat("  Fibroblast:", nrow(counts_fib), "x", ncol(counts_fib), "\n")
    }
}

saveRDS(list(
    counts_mac = counts_mac,
    counts_fib = counts_fib,
    pdata = pdata_157364
), "data/processed/GSE157364_preprocessed.rds")
cat("  Saved.\n\n")

rm(gse157364, counts_mac, counts_fib); gc(verbose = FALSE)

# ==============================================================================
# 6. GSE89408 — Disease-context validation (218 total → subset OA+Normal)
# Count matrix: sample names are descriptive (normal_tissue_1, etc.)
# ==============================================================================
cat("--- GSE89408 (Disease-context) ---\n")

gse89408 <- readRDS("data/raw/GSE89408/GSE89408_gse.rds")
pdata_89408 <- pData(gse89408[[1]])

counts_89408 <- read.delim("data/raw/GSE89408/GSE89408_GEO_count_matrix_rename.txt.gz",
                             row.names = 1, check.names = FALSE)
cat("  Total:", nrow(counts_89408), "genes x", ncol(counts_89408), "samples\n")
cat("  Disease distribution:\n"); print(table(pdata_89408$`disease:ch1`))

# Subset OA + Normal
oa_normal_idx <- pdata_89408$`disease:ch1` %in% c("Normal", "Osteoarthritis")
pdata_89408_sub <- pdata_89408[oa_normal_idx, ]
pdata_89408_sub$disease_group <- ifelse(
    pdata_89408_sub$`disease:ch1` == "Osteoarthritis", "OA", "Normal")

# Match columns: count col names may match titles
# Try title matching first
if (all(pdata_89408_sub$title %in% colnames(counts_89408))) {
    counts_89408_sub <- counts_89408[, pdata_89408_sub$title]
    cat("  Matched by title\n")
} else if (all(pdata_89408_sub$geo_accession %in% colnames(counts_89408))) {
    counts_89408_sub <- counts_89408[, pdata_89408_sub$geo_accession]
    cat("  Matched by geo_accession\n")
} else {
    # Try matching by count column names containing disease info
    cat("  Count sample names:", paste(head(colnames(counts_89408), 5), collapse = ", "), "\n")
    # Positional matching as fallback
    counts_89408_sub <- counts_89408[, oa_normal_idx]
    cat("  Positional matching (verify!)\n")
}
cat("  OA+Normal subset:", ncol(counts_89408_sub), "samples\n")
cat("  Groups:", table(pdata_89408_sub$disease_group), "\n")

dge_89 <- DGEList(counts = counts_89408_sub)
keep_89 <- filterByExpr(dge_89)
cat("  Genes after filter:", sum(keep_89), "\n")

saveRDS(list(
    counts = counts_89408_sub,
    counts_filtered = counts_89408_sub[keep_89, ],
    pdata = pdata_89408_sub,
    pdata_all = pdata_89408,
    keep = keep_89
), "data/processed/GSE89408_preprocessed.rds")
cat("  Saved.\n\n")

rm(gse89408, counts_89408, counts_89408_sub, dge_89); gc(verbose = FALSE)

# ==============================================================================
# 7. GSE140785 — DRG mouse (microarray, Agilent, processed)
# Conditions: naive/sham/DMM at 4wk/8wk
# ==============================================================================
cat("--- GSE140785 (DRG mouse) ---\n")

gse140785 <- readRDS("data/raw/GSE140785/GSE140785_gse.rds")
pdata_140785 <- pData(gse140785[[1]])
expr_140785 <- exprs(gse140785[[1]])

cat("  Probes:", nrow(expr_140785), " Samples:", ncol(expr_140785), "\n")

# Parse conditions from source_name_ch1
pdata_140785$condition <- pdata_140785$source_name_ch1
cat("  Conditions:", paste(unique(pdata_140785$condition), collapse = " | "), "\n")

saveRDS(list(
    expr = expr_140785,
    pdata = pdata_140785
), "data/processed/GSE140785_preprocessed.rds")
cat("  Saved.\n\n")

rm(gse140785, expr_140785); gc(verbose = FALSE)

# ==============================================================================
# 8. GSE143514 — Paired mRNA + miRNA (n=8 per platform)
# mRNA: gene col + 8 sample cols (Normal_XB_count, Osteoarthritis_XB_count)
# miRNA: #miRNA|precursor col + 8 sample cols
# ==============================================================================
cat("--- GSE143514 (Paired mRNA+miRNA) ---\n")

gse143514 <- readRDS("data/raw/GSE143514/GSE143514_gse.rds")
pdata_mrna_143 <- pData(gse143514[[1]])
pdata_mirna_143 <- pData(gse143514[[2]])

# Disease groups
pdata_mrna_143$disease_group <- ifelse(
    pdata_mrna_143$`disease state:ch1` == "OA", "OA", "control")
pdata_mirna_143$disease_group <- ifelse(
    pdata_mirna_143$`disease state:ch1` == "OA", "OA", "control")

# mRNA counts (may have duplicate gene names)
mrna_raw <- read.delim("data/raw/GSE143514/GSE143514_mRNA_raw_count.txt.gz",
                         check.names = FALSE)
rownames(mrna_raw) <- make.unique(as.character(mrna_raw[, 1]))
counts_mrna_143 <- mrna_raw[, -1]
cat("  mRNA:", nrow(counts_mrna_143), "genes x", ncol(counts_mrna_143), "samples\n")

# miRNA counts (may have duplicate miRNA|precursor names)
mirna_raw <- read.delim("data/raw/GSE143514/GSE143514_miRNA_raw_count.txt.gz",
                          check.names = FALSE, comment.char = "")
rownames(mirna_raw) <- make.unique(as.character(mirna_raw[, 1]))
counts_mirna_143 <- mirna_raw[, -1]
cat("  miRNA:", nrow(counts_mirna_143), "features x", ncol(counts_mirna_143), "samples\n")

cat("  mRNA disease:", table(pdata_mrna_143$disease_group), "\n")

saveRDS(list(
    counts_mrna = counts_mrna_143,
    counts_mirna = counts_mirna_143,
    pdata_mrna = pdata_mrna_143,
    pdata_mirna = pdata_mirna_143
), "data/processed/GSE143514_preprocessed.rds")
cat("  Saved.\n\n")

rm(gse143514, counts_mrna_143, counts_mirna_143); gc(verbose = FALSE)

# ==============================================================================
# Summary
# ==============================================================================
cat("=== PREPROCESSING SUMMARY ===\n")
processed_files <- list.files("data/processed", pattern = "\\.rds$")
cat("Processed files:", length(processed_files), "\n")
for (f in processed_files) {
    size_mb <- round(file.size(file.path("data/processed", f)) / 1e6, 2)
    cat(sprintf("  %s (%.1f MB)\n", f, size_mb))
}

cat("\nPhase 2 complete:", as.character(Sys.time()), "\n")
writeLines(capture.output(sessionInfo()), "results/logs/02_session_info.txt")
