#!/usr/bin/env Rscript
# EXACT phenotype-label permutation (all 252 balanced 5/5 partitions) of the EMT
# GSEA enrichment score, per council requirement. Two faithful ranking metrics:
#   (1) Welch-t on log2-CPM (locks the pure-R implementation)
#   (2) limma-style MODERATED-t via limma::squeezeVar (pure-R eBayes core; NO voom/
#       lmFit compiled loop -> crash-safe on this broken R install)
# One-sided exact p = #{partition ES >= observed ES} / 252 (observed partition included).
suppressWarnings(try(compiler::enableJIT(0), silent = TRUE))
suppressPackageStartupMessages({library(msigdbr); library(limma)})  # limma only for squeezeVar (pure R)
ROOT <- "."; OUT <- file.path(ROOT,"scripts/_gate")
dat <- readRDS(file.path(ROOT,"data/processed/GSE99662_preprocessed.rds"))
counts <- round(dat$counts_filtered); grp0 <- as.character(dat$coldata$pain_group)
gene_map <- setNames(as.character(dat$gene_annot$gene_name), as.character(dat$gene_annot$gene_id))
H <- tryCatch(msigdbr(species="Homo sapiens", collection="H"),
              error=function(e) msigdbr(species="Homo sapiens", category="H"))
emt_genes <- unique(split(H$gene_symbol, H$gs_name)[["HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION"]])

lib <- colSums(counts); M <- log2(sweep(counts,2,lib,"/")*1e6 + 1)
sym <- gene_map[rownames(M)]; keep <- !is.na(sym)&sym!=""; M <- M[keep,]; sym <- sym[keep]
rv <- apply(M,1,var); o <- order(-rv); M <- M[o,]; sym <- sym[o]
dup <- duplicated(sym); M <- M[!dup,]; rownames(M) <- sym[!dup]
hits <- rownames(M) %in% emt_genes
n <- ncol(M)

welch_t <- function(idxA) {           # idxA = columns labelled high_pain
  A <- seq_len(n) %in% idxA; B <- !A; nA<-sum(A); nB<-sum(B)
  mA<-rowMeans(M[,A,drop=FALSE]); mB<-rowMeans(M[,B,drop=FALSE])
  vA<-rowSums((M[,A,drop=FALSE]-mA)^2)/(nA-1); vB<-rowSums((M[,B,drop=FALSE]-mB)^2)/(nB-1)
  t<-(mA-mB)/sqrt(vA/nA+vB/nB); t[!is.finite(t)]<-0; t
}
mod_t <- function(idxA) {             # limma moderated-t (equal-var) via squeezeVar
  A <- seq_len(n) %in% idxA; B <- !A; nA<-sum(A); nB<-sum(B); df<-nA+nB-2
  mA<-rowMeans(M[,A,drop=FALSE]); mB<-rowMeans(M[,B,drop=FALSE])
  vA<-rowSums((M[,A,drop=FALSE]-mA)^2)/(nA-1); vB<-rowSums((M[,B,drop=FALSE]-mB)^2)/(nB-1)
  sp2 <- ((nA-1)*vA+(nB-1)*vB)/df
  sq <- squeezeVar(sp2, df=df)
  t <- (mA-mB)/sqrt(sq$var.post*(1/nA+1/nB)); t[!is.finite(t)]<-0; t
}
gsea_es <- function(stat) {
  ord<-order(stat,decreasing=TRUE); h<-hits[ord]; w<-abs(stat[ord])
  Nh<-sum(h); N<-length(h)
  run<-cumsum(ifelse(h, w/sum(w[h]), 0) - ifelse(h,0,1/(N-Nh)))
  run[which.max(abs(run))]
}

obsA <- which(grp0=="high_pain")
parts <- combn(n, 5, simplify=FALSE)   # 252 ways to choose the 'high' set
run_metric <- function(fn, label) {
  obs <- gsea_es(fn(obsA))
  es <- vapply(parts, function(p) gsea_es(fn(p)), numeric(1))
  p1 <- mean(es >= obs)                # observed partition is in `parts` -> exact incl.
  z  <- (obs-mean(es))/sd(es)
  cat(sprintf("[%s] obs ES=%.4f | null mean=%.4f sd=%.4f | z=%.2f | EXACT one-sided p=%.4f (%d/252) | pct=%.1f%%\n",
              label, obs, mean(es), sd(es), z, p1, sum(es>=obs), 100*mean(es<obs)))
  list(obs=obs, es=es, p=p1, z=z)
}
cat(sprintf("genes=%d EMT matched=%d | partitions=%d\n", nrow(M), sum(hits), length(parts)))
W <- run_metric(welch_t, "Welch-t / log-CPM")
Mt<- run_metric(mod_t,   "limma moderated-t (squeezeVar)")
saveRDS(list(welch=W, modt=Mt), file.path(OUT,"exact_perm_results.rds"))
