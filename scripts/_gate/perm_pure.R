#!/usr/bin/env Rscript
# Pure-base-R permutation (no limma/edgeR/fgsea in loop -> no compiled-package heap
# corruption on this unstable R install). Competitive EMT enrichment = mean rank of
# EMT genes from a per-gene Welch t-stat on log2-CPM. 1000 sample-label permutations.
suppressWarnings(try(compiler::enableJIT(0), silent = TRUE))
suppressPackageStartupMessages(library(msigdbr))
set.seed(20260312); t0 <- Sys.time()
ROOT <- "."; OUT <- file.path(ROOT,"scripts/_gate")
dat <- readRDS(file.path(ROOT,"data/processed/GSE99662_preprocessed.rds"))
counts <- round(dat$counts_filtered); grp0 <- as.character(dat$coldata$pain_group)
gene_map <- setNames(as.character(dat$gene_annot$gene_name), as.character(dat$gene_annot$gene_id))
H <- tryCatch(msigdbr(species="Homo sapiens", collection="H"),
              error=function(e) msigdbr(species="Homo sapiens", category="H"))
emt_genes <- unique(split(H$gene_symbol, H$gs_name)[["HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION"]])

# log2-CPM (computed ONCE, base R)
lib <- colSums(counts)
M <- log2(sweep(counts, 2, lib, "/") * 1e6 + 1)
# collapse to gene symbol (keep most-variable probe per symbol)
sym <- gene_map[rownames(M)]; keep <- !is.na(sym) & sym != ""
M <- M[keep, , drop=FALSE]; sym <- sym[keep]
rv <- apply(M, 1, var)
ord <- order(-rv); M <- M[ord, ]; sym <- sym[ord]
dup <- duplicated(sym); M <- M[!dup, ]; sym <- sym[!dup]
rownames(M) <- sym
emt_idx <- rownames(M) %in% emt_genes
cat(sprintf("genes(symbol-collapsed): %d | EMT matched: %d | null mean-rank ~ %.0f\n",
            nrow(M), sum(emt_idx), (nrow(M)+1)/2))

# per-gene Welch t (pure base R), then mean rank of EMT genes
welch_meanrank <- function(g) {
  A <- g == "high_pain"; B <- g == "low_pain"; nA <- sum(A); nB <- sum(B)
  MA <- M[, A, drop=FALSE]; MB <- M[, B, drop=FALSE]
  mA <- rowMeans(MA); mB <- rowMeans(MB)
  vA <- rowSums((MA - mA)^2) / (nA - 1); vB <- rowSums((MB - mB)^2) / (nB - 1)
  se <- sqrt(vA/nA + vB/nB)
  tstat <- (mA - mB) / se
  tstat[!is.finite(tstat)] <- 0
  mean(rank(tstat)[emt_idx])
}

obs <- welch_meanrank(grp0)
cat(sprintf("Observed EMT mean-rank=%.1f\n", obs))
B <- 2000; pn <- numeric(B)
for (b in seq_len(B)) pn[b] <- welch_meanrank(sample(grp0))
emp_p <- (1 + sum(pn >= obs)) / (1 + B)
z <- (obs - mean(pn)) / sd(pn)
cat(sprintf("\nPERM(pure-R, B=%d): obs=%.1f | null mean=%.1f sd=%.1f | z=%.2f | one-sided p=%.4g\n",
            B, obs, mean(pn), sd(pn), z, emp_p))
cat(sprintf("null quantiles 95/99: %.1f / %.1f | obs percentile: %.2f%%\n",
            quantile(pn,.95), quantile(pn,.99), 100*mean(pn < obs)))
saveRDS(list(obs=obs, perm=pn, emp_p=emp_p, z=z), file.path(OUT,"perm_results.rds"))
cat(sprintf("Elapsed: %.2f min\n", as.numeric(difftime(Sys.time(),t0,units="mins"))))
