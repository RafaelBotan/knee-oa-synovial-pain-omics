#!/usr/bin/env Rscript
# Crash-proof permutation: competitive EMT enrichment via mean-rank of EMT genes
# (geneSetTest/CAMERA family). limma-voom moderated-t per permutation; NO fgsea in loop.
suppressWarnings(try(compiler::enableJIT(0), silent = TRUE))  # JIT off: avoids bytecode-cache corruption
suppressPackageStartupMessages({library(limma); library(edgeR); library(msigdbr)})
set.seed(20260312); t0 <- Sys.time()
ROOT <- "."; OUT <- file.path(ROOT,"scripts/_gate")
dat <- readRDS(file.path(ROOT,"data/processed/GSE99662_preprocessed.rds"))
counts <- round(dat$counts_filtered); grp0 <- as.character(dat$coldata$pain_group)
gene_map <- setNames(as.character(dat$gene_annot$gene_name), as.character(dat$gene_annot$gene_id))
H <- tryCatch(msigdbr(species="Homo sapiens", collection="H"),
              error=function(e) msigdbr(species="Homo sapiens", category="H"))
EMT <- "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION"
emt_genes <- unique(split(H$gene_symbol, H$gs_name)[[EMT]])

# moderated-t for all genes (named by symbol, dedup by max|t|)
voom_t <- function(cnt, grp) {
  grp <- relevel(factor(grp), ref="low_pain")
  d <- calcNormFactors(DGEList(cnt)); des <- model.matrix(~grp)
  v <- voom(d, des); tt <- topTable(eBayes(lmFit(v, des)), coef=2, number=Inf, sort.by="none")
  sym <- gene_map[rownames(tt)]; ok <- !is.na(tt$t)&!is.na(sym)&sym!=""
  dd <- data.frame(sym=sym[ok], t=tt$t[ok]); dd <- dd[order(-abs(dd$t)),]; dd <- dd[!duplicated(dd$sym),]
  setNames(dd$t, dd$sym)
}
# competitive enrichment statistic: mean rank of EMT genes (high = up-enriched)
emt_stat <- function(tv) {
  r <- rank(tv); idx <- names(tv) %in% emt_genes
  mean(r[idx])   # mean rank of EMT genes among all genes
}

obs_t <- voom_t(counts, grp0)
n_emt <- sum(names(obs_t) %in% emt_genes)
obs <- emt_stat(obs_t)
cat(sprintf("EMT genes matched: %d | n genes: %d | expected null mean rank ~ %.0f\n",
            n_emt, length(obs_t), (length(obs_t)+1)/2))
cat(sprintf("Observed EMT mean-rank=%.1f\n", obs))

B <- 1000; pn <- numeric(B)
for (b in seq_len(B)) {
  pn[b] <- tryCatch(emt_stat(voom_t(counts, sample(grp0))), error=function(e) NA_real_)
  if (b %% 100 == 0) { cat(sprintf("  ...%d/%d\n", b, B)); gc(FALSE) }
}
pn <- pn[!is.na(pn)]
emp_p <- (1 + sum(pn >= obs)) / (1 + length(pn))
z <- (obs - mean(pn)) / sd(pn)
cat(sprintf("\nPERM(mean-rank): obs=%.1f | null mean=%.1f sd=%.1f | z=%.2f | one-sided p=%.4g | n=%d\n",
            obs, mean(pn), sd(pn), z, emp_p, length(pn)))
saveRDS(list(obs=obs, perm=pn, emp_p=emp_p, z=z, n_emt=n_emt), file.path(OUT,"perm_results.rds"))
cat(sprintf("Elapsed: %.1f min\n", as.numeric(difftime(Sys.time(),t0,units="mins"))))
