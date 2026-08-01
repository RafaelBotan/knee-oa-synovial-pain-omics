#!/usr/bin/env Rscript
# Regenerate the deposited discovery Hallmark enrichment table so the repository
# reproduces the values reported in the manuscript (pre-specified apeglm LFC/SE ranking).
# Writes to revision2/ first; replacing the repo copy is a separate, gated step.
suppressPackageStartupMessages({library(fgsea); library(msigdbr)})
set.seed(20260312)
d <- read.csv("results/tables/GSE99662_deseq2_all_results.csv")
sym <- d$gene_symbol
H <- tryCatch(msigdbr(species="Homo sapiens", collection="H"),
              error=function(e) msigdbr(species="Homo sapiens", category="H"))
HALL <- lapply(split(H$gene_symbol, H$gs_name), unique)
v <- d$log2FoldChange / d$lfcSE
ok <- is.finite(v) & !is.na(sym) & sym != ""
st <- sort(tapply(v[ok], sym[ok], function(x) x[which.max(abs(x))]), decreasing=TRUE)
r <- suppressWarnings(fgsea(HALL, st, minSize=10, maxSize=500, eps=0, nproc=1))
r <- r[order(r$pval), ]
r$leadingEdge <- sapply(r$leadingEdge, paste, collapse=";")
write.csv(as.data.frame(r), "revision2/enrichment_Hallmark_preranked_REGENERATED.csv", row.names=FALSE)
cat(sprintf("regenerated: %d sets | padj<0.05: %d\n", nrow(r), sum(r$padj<0.05)))
e <- r[r$pathway=="HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION", ]
cat(sprintf("EMT: NES=%.4f pval=%.4e padj=%.5f size=%d rank=%d\n",
            e$NES, e$pval, e$padj, e$size, which(r$pathway==e$pathway)))
old <- read.csv("results/tables/enrichment_Hallmark_preranked.csv")
cat(sprintf("old deposited EMT: NES=%.4f padj=%.5f\n",
            old$NES[grepl("EPITHELIAL", old$pathway)], old$padj[grepl("EPITHELIAL", old$pathway)]))
cat("\nR", as.character(getRversion()), "| fgsea", as.character(packageVersion("fgsea")),
    "| msigdbr", as.character(packageVersion("msigdbr")), "\n")
