#!/usr/bin/env Rscript
# Resolve the discrepancy between the manuscript (NES 1.885, padj 0.0022) and the
# deposited results table (NES 1.856, padj 0.00274) for Hallmark-EMT in discovery.
# Recompute from the DESeq2 output with the pre-specified apeglm ranking.
suppressPackageStartupMessages({library(fgsea); library(msigdbr)})
set.seed(20260312)
f <- "results/tables/GSE99662_deseq2_all_results.csv"
stopifnot(file.exists(f))
d <- read.csv(f)
cat("cols:", paste(names(d), collapse=", "), "\n"); cat("rows:", nrow(d), "\n")
sym <- if ("gene_symbol" %in% names(d)) d$gene_symbol else d[[1]]
H <- tryCatch(msigdbr(species="Homo sapiens", collection="H"),
              error=function(e) msigdbr(species="Homo sapiens", category="H"))
HALL <- lapply(split(H$gene_symbol, H$gs_name), unique)
EMT <- "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION"

rankings <- list()
if (all(c("log2FoldChange","lfcSE") %in% names(d)))
  rankings[["apeglm_lfc_over_se"]] <- d$log2FoldChange / d$lfcSE
if ("stat" %in% names(d)) rankings[["wald_stat"]] <- d$stat
if ("log2FoldChange" %in% names(d)) rankings[["lfc_only"]] <- d$log2FoldChange

for (nm in names(rankings)) {
  v <- rankings[[nm]]
  ok <- is.finite(v) & !is.na(sym) & sym != ""
  st <- tapply(v[ok], sym[ok], function(x) x[which.max(abs(x))])
  st <- sort(st, decreasing=TRUE)
  r <- suppressWarnings(fgsea(HALL, st, minSize=10, maxSize=500, eps=0, nproc=1))
  e <- r[r$pathway==EMT, ]
  nsig <- sum(r$padj < 0.05)
  cat(sprintf("\n== ranking: %-20s (n genes %d) ==\n", nm, length(st)))
  cat(sprintf("   EMT: NES=%.4f  pval=%.3e  padj=%.5f  size=%d\n", e$NES, e$pval, e$padj, e$size))
  cat(sprintf("   Hallmark sets with padj<0.05: %d ; EMT rank by pval: %d\n",
              nsig, which(order(r$pval)==which(r$pathway==EMT))[1]))
}
cat("\nDeposited table for comparison:\n")
dep <- read.csv("results/tables/enrichment_Hallmark_preranked.csv")
de <- dep[grepl("EPITHELIAL", dep$pathway), ]
cat(sprintf("   NES=%.4f padj=%.5f size=%d\n", de$NES, de$padj, de$size))
cat("\nManuscript v3 (submitted) states: NES = 1.885, padj = 0.0022\n")
