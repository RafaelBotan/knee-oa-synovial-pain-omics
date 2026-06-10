#!/usr/bin/env Rscript
# Rigorous SAMPLE-LABEL permutation of the weighted GSEA enrichment score (ES) for EMT.
# Pure base R (manual weighted running-sum ES; no fgsea/limma in loop). This is the
# biologically-correct null (does the pain grouping drive EMT?), unlike fgsea's
# gene-permutation p which ignores n=10. Ranking metric = Welch t on log2-CPM.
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

lib <- colSums(counts)
M <- log2(sweep(counts, 2, lib, "/") * 1e6 + 1)
sym <- gene_map[rownames(M)]; keep <- !is.na(sym) & sym != ""
M <- M[keep, , drop=FALSE]; sym <- sym[keep]
rv <- apply(M, 1, var); ord <- order(-rv); M <- M[ord, ]; sym <- sym[ord]
dup <- duplicated(sym); M <- M[!dup, ]; rownames(M) <- sym[!dup]
hits0 <- rownames(M) %in% emt_genes
cat(sprintf("genes: %d | EMT matched: %d\n", nrow(M), sum(hits0)))

welch_t <- function(g) {
  A <- g=="high_pain"; B <- g=="low_pain"; nA <- sum(A); nB <- sum(B)
  MA <- M[,A,drop=FALSE]; MB <- M[,B,drop=FALSE]
  mA <- rowMeans(MA); mB <- rowMeans(MB)
  vA <- rowSums((MA-mA)^2)/(nA-1); vB <- rowSums((MB-mB)^2)/(nB-1)
  t <- (mA-mB)/sqrt(vA/nA + vB/nB); t[!is.finite(t)] <- 0; t
}
# weighted GSEA ES (p=1), signed max running-sum deviation
gsea_es <- function(stat, hits) {
  o <- order(stat, decreasing=TRUE); s <- stat[o]; h <- hits[o]
  w <- abs(s); Nh <- sum(h); N <- length(s)
  inc <- ifelse(h, w / sum(w[h]), 0)
  dec <- ifelse(h, 0, 1/(N - Nh))
  run <- cumsum(inc - dec)
  run[which.max(abs(run))]
}

obs <- gsea_es(welch_t(grp0), hits0)
cat(sprintf("Observed EMT ES = %.4f\n", obs))
B <- 2000; pn <- numeric(B)
for (b in seq_len(B)) pn[b] <- gsea_es(welch_t(sample(grp0)), hits0)
emp_p <- (1 + sum(pn >= obs)) / (1 + B)
z <- (obs - mean(pn)) / sd(pn)
cat(sprintf("\nSAMPLE-PERM GSEA-ES (B=%d): obs=%.4f | null mean=%.4f sd=%.4f | z=%.2f | one-sided p=%.4g\n",
            B, obs, mean(pn), sd(pn), z, emp_p))
cat(sprintf("null ES quantiles 95/99: %.4f / %.4f | obs percentile: %.1f%%\n",
            quantile(pn,.95), quantile(pn,.99), 100*mean(pn < obs)))
saveRDS(list(obs_es=obs, perm_es=pn, emp_p=emp_p, z=z), file.path(OUT,"perm_gsea_es_results.rds"))
cat(sprintf("Elapsed: %.2f min\n", as.numeric(difftime(Sys.time(),t0,units="mins"))))
