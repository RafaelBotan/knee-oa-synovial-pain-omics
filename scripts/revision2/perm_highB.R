#!/usr/bin/env Rscript
# High-resolution permutation (B=100,000) so that Monte-Carlo error is small
# relative to the BH threshold for the top of a 150-test family (0.05/150 = 3.3e-4).
# Vectorised: one ranking per permutation, mean-rank for all 50 sets via membership matrix.
suppressWarnings(try(compiler::enableJIT(0), silent = TRUE))
suppressPackageStartupMessages({library(readxl); library(limma); library(msigdbr)})
set.seed(20260312)
DIR <- "./data/raw/GSE248454"; OUT <- "./revision2"
cnt <- suppressMessages(read_excel(file.path(DIR,"WTA_Q3.xlsx"), sheet="TargetCountMatrix"))
M <- as.matrix(cnt[,-1]); rownames(M) <- cnt[[1]]
seg <- suppressMessages(read_excel(file.path(DIR,"WTA_Q3.xlsx"), sheet="SegmentProperties"))
seg <- seg[match(colnames(M), seg$SegmentDisplayName),]
pain <- ifelse(seg$Group == 1, "more", "less")     # verified 100% vs series matrix
comp <- seg$ROI_Type
loq <- as.numeric(seg[["LOQ (Dev Commercial Human WTA)"]]); nf <- as.numeric(seg[["NormalizationFactor"]])
det_rate <- rowMeans(sweep(sweep(M,2,nf,"/"), 2, loq, ">="))
H <- tryCatch(msigdbr(species="Homo sapiens", collection="H"),
              error=function(e) msigdbr(species="Homo sapiens", category="H"))
HALL <- lapply(split(H$gene_symbol,H$gs_name), unique)

welch_t <- function(Y1,Y0,n1,n0){ m1<-rowMeans(Y1); m0<-rowMeans(Y0)
  v1<-rowSums((Y1-m1)^2)/(n1-1); v0<-rowSums((Y0-m0)^2)/(n0-1)
  se<-sqrt(v1/n1+v0/n0); se[se<=0|!is.finite(se)]<-NA; (m1-m0)/se }

B <- 100000; out <- NULL
for (thr in c(0.05,0.10)) {
  Y <- log2(M[det_rate>=thr,,drop=FALSE]+1)
  gsets <- lapply(HALL, function(g) which(rownames(Y) %in% g))
  gsets <- gsets[sapply(gsets,length) >= 10]
  S <- matrix(0, length(gsets), nrow(Y))
  for (i in seq_along(gsets)) S[i, gsets[[i]]] <- 1
  sz <- rowSums(S)
  for (cc in c("sub_int","lining","vessel")) {
    s <- comp==cc; Ys <- Y[,s]; g <- as.integer(pain[s]=="more")
    i1 <- which(g==1); i0 <- which(g==0); n1<-length(i1); n0<-length(i0)
    obs_r <- rank(welch_t(Ys[,i1],Ys[,i0],n1,n0), na.last="keep")
    obs <- as.vector(S %*% obs_r)/sz
    cnt_ge <- numeric(length(gsets))
    for (b in seq_len(B)) {
      gp <- sample(g); j1 <- which(gp==1); j0 <- which(gp==0)
      r <- rank(welch_t(Ys[,j1],Ys[,j0],n1,n0), na.last="keep")
      cnt_ge <- cnt_ge + (as.vector(S %*% r)/sz >= obs)
    }
    p <- (1+cnt_ge)/(1+B)
    out <- rbind(out, data.frame(detect_thr=thr, comp=cc, set=names(gsets), NGenes=sz,
                                 obs=obs, exceed=cnt_ge, perm_p=p, B=B, row.names=NULL))
    cat(sprintf("thr=%.2f %s done | min p=%.6f\n", thr, cc, min(p))); flush.console()
  }
}
out$FDR_family <- ave(out$perm_p, out$detect_thr, FUN=function(x) p.adjust(x,"BH"))
write.csv(out, file.path(OUT,"permutation_highB.csv"), row.names=FALSE)
for (thr in c(0.05,0.10)) {
  o <- out[out$detect_thr==thr,]; o <- o[order(o$perm_p),]
  cat(sprintf("\n===== thr=%.0f%% : sets with q<0.05 = %d =====\n", 100*thr, sum(o$FDR_family<0.05)))
  t8 <- head(o,8)
  for (i in seq_len(nrow(t8))) {
    ci <- binom.test(t8$exceed[i], B)$conf.int
    cat(sprintf("  %-8s %-44s exceed=%5d p=%.6f [MC95%% %.6f-%.6f] q=%.4f %s\n",
                t8$comp[i], sub("^HALLMARK_","",t8$set[i]), t8$exceed[i], t8$perm_p[i],
                ci[1], ci[2], t8$FDR_family[i], ifelse(t8$FDR_family[i]<0.05,"<<","")))
  }
}
cat("\nDONE perm_highB\n")
