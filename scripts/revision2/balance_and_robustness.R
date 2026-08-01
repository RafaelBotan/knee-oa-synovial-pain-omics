#!/usr/bin/env Rscript
# =============================================================================
# Counselor's #1 blind spot: is label permutation even legitimate? Check whether
# more-pain and less-pain groups are balanced on clinical and technical covariates.
# Plus: leave-one-patient-out, and abundance/detection-matched random gene sets
# (the direct answer to Reviewer #1's "competitive tests favour abundant
# structural transcripts" concern).
# =============================================================================
suppressWarnings(try(compiler::enableJIT(0), silent=TRUE))
suppressPackageStartupMessages({library(readxl); library(limma); library(msigdbr)})
set.seed(20260312)
DIR <- "./data/raw/GSE248454"
cnt <- suppressMessages(read_excel(file.path(DIR,"WTA_Q3.xlsx"), sheet="TargetCountMatrix"))
M <- as.matrix(cnt[,-1]); rownames(M) <- cnt[[1]]
seg <- suppressMessages(read_excel(file.path(DIR,"WTA_Q3.xlsx"), sheet="SegmentProperties"))
seg <- seg[match(colnames(M), seg$SegmentDisplayName),]
pain <- ifelse(seg$Group==1,"more","less"); comp <- seg$ROI_Type
pat <- as.character(seg$Patient)
loq <- as.numeric(seg[["LOQ (Dev Commercial Human WTA)"]]); nf <- as.numeric(seg[["NormalizationFactor"]])
det_rate <- rowMeans(sweep(sweep(M,2,nf,"/"),2,loq,">="))

cat("######## A. COVARIATE / TECHNICAL BALANCE (more vs less pain) ########\n")
num_vars <- c("Age","BMI","AOISurfaceArea","AOINucleiCount","RawReads","AlignedReads",
              "SequencingSaturation","UMIQ30","RTSQ30")
cat("\n-- patient level (n=32, one row per patient) --\n")
pl <- seg[!duplicated(pat), ]
plp <- pain[!duplicated(pat)]
for (v in c("Age","BMI")) {
  x <- suppressWarnings(as.numeric(pl[[v]]))
  if (all(is.na(x))) { cat(sprintf("   %-22s all NA\n", v)); next }
  a <- x[plp=="more"]; b <- x[plp=="less"]
  w <- suppressWarnings(wilcox.test(a,b,conf.int=TRUE))
  cat(sprintf("   %-22s more %.1f (sd %.1f) | less %.1f (sd %.1f) | diff %+.2f [%.2f,%.2f] p=%.3f\n",
              v, mean(a,na.rm=T),sd(a,na.rm=T), mean(b,na.rm=T),sd(b,na.rm=T),
              w$estimate, w$conf.int[1], w$conf.int[2], w$p.value))
}
if ("Sex" %in% names(seg)) { tb <- table(pl$Sex, plp)
  cat("   Sex:\n"); print(tb); cat(sprintf("   Fisher p=%.3f\n", fisher.test(tb)$p.value)) }
cat("\n-- slide / batch (patient level) --\n")
for (v in c("SlideName","ScanLabel")) if (v %in% names(seg)) {
  tb <- table(pl[[v]], plp)
  cat(sprintf("   %s: %d levels | Fisher p=%.4f\n", v, nrow(tb),
              tryCatch(fisher.test(tb, simulate.p.value=TRUE, B=20000)$p.value, error=function(e) NA)))
  if (nrow(tb) <= 12) print(tb)
}
cat("\n-- ROI-level technical metrics, per compartment --\n")
for (cc in c("sub_int","lining","vessel")) {
  cat(sprintf("  == %s ==\n", cc)); s <- comp==cc
  for (v in c(num_vars,"NormalizationFactor","LOQ (Dev Commercial Human WTA)")) {
    x <- suppressWarnings(as.numeric(seg[[v]]))[s]
    if (all(is.na(x))) next
    g <- pain[s]; a<-x[g=="more"]; b<-x[g=="less"]
    p <- suppressWarnings(wilcox.test(a,b)$p.value)
    flag <- if (!is.na(p) && p < 0.05) "  <<< IMBALANCED" else ""
    cat(sprintf("     %-32s more med=%.4g | less med=%.4g | p=%.3f%s\n",
                v, median(a,na.rm=T), median(b,na.rm=T), p, flag))
  }
}

## ---------------------------------------------------------------------------
welch_t <- function(Y,g){ Y1<-Y[,g==1,drop=FALSE]; Y0<-Y[,g==0,drop=FALSE]
  n1<-ncol(Y1);n0<-ncol(Y0); m1<-rowMeans(Y1);m0<-rowMeans(Y0)
  v1<-rowSums((Y1-m1)^2)/(n1-1); v0<-rowSums((Y0-m0)^2)/(n0-1)
  se<-sqrt(v1/n1+v0/n0); se[se<=0|!is.finite(se)]<-NA; (m1-m0)/se }
H <- tryCatch(msigdbr(species="Homo sapiens",collection="H"),
              error=function(e) msigdbr(species="Homo sapiens",category="H"))
HALL <- lapply(split(H$gene_symbol,H$gs_name),unique)
EMT <- "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION"
up <- read.csv("results/tables/GSE99662_pain_up.csv")
alias <- c(PPAP2B="PLPP3",PPAP2A="PLPP1",FAM65C="RIPOR3",KIAA1644="SHISAL1",FAM198A="GASK1A")
upg0 <- unique(ifelse(na.omit(up$gene_symbol)%in%names(alias),
                      alias[na.omit(up$gene_symbol)], na.omit(up$gene_symbol)))

for (thr in c(0.05,0.10)) {
  Y <- log2(M[det_rate>=thr,,drop=FALSE]+1)
  iE <- which(rownames(Y) %in% HALL[[EMT]]); iU <- which(rownames(Y) %in% upg0)
  cat(sprintf("\n######## universe >=%.0f%% (%d genes) ########\n", 100*thr, nrow(Y)))

  cat("\n-- B. LEAVE-ONE-PATIENT-OUT (does one patient carry the signal?) --\n")
  for (info in list(list(cc="sub_int", idx=iE, nm="EMT mean-rank"),
                    list(cc="vessel",  idx=iU, nm="pain_UP module score"))) {
    cc <- info$cc; s <- comp==cc; Ys <- Y[,s]; g <- as.integer(pain[s]=="more"); pp <- pat[s]
    if (identical(info$nm,"EMT mean-rank")) {
      full <- mean(rank(welch_t(Ys,g),na.last="keep")[info$idx],na.rm=TRUE)
      vals <- sapply(unique(pp), function(p1){ k <- pp!=p1
        mean(rank(welch_t(Ys[,k],g[k]),na.last="keep")[info$idx],na.rm=TRUE)/sum(k)*length(g) })
    } else {
      z <- t(scale(t(Ys[info$idx,,drop=FALSE]))); sc <- colMeans(z,na.rm=TRUE)
      full <- suppressWarnings(wilcox.test(sc[g==1],sc[g==0])$p.value)
      vals <- sapply(unique(pp), function(p1){ k <- pp!=p1
        z2<-t(scale(t(Ys[info$idx,k,drop=FALSE]))); s2<-colMeans(z2,na.rm=TRUE)
        suppressWarnings(wilcox.test(s2[g[k]==1],s2[g[k]==0])$p.value) })
    }
    cat(sprintf("   %-8s %-22s full=%.4g | LOO range [%.4g, %.4g] | worst-case patient=%s\n",
                cc, info$nm, full, min(vals), max(vals), unique(pp)[which.max(vals)]))
  }

  cat("\n-- C. ABUNDANCE/DETECTION-MATCHED RANDOM SETS (Reviewer #1's concern) --\n")
  ab <- rowMeans(Y); dr <- det_rate[rownames(M) %in% rownames(Y)]; dr <- dr[rownames(Y)]
  strata <- cut(rank(ab), breaks=20, labels=FALSE)
  for (cc in c("sub_int","vessel")) {
    s <- comp==cc; Ys <- Y[,s]; g <- as.integer(pain[s]=="more")
    r <- rank(welch_t(Ys,g), na.last="keep")
    obs <- mean(r[iE], na.rm=TRUE)
    tab <- table(strata[iE])
    nullv <- replicate(2000, { pick <- unlist(lapply(names(tab), function(k)
        sample(which(strata==as.integer(k)), tab[[k]], replace=FALSE)))
      mean(r[pick], na.rm=TRUE) })
    p <- (1+sum(nullv>=obs))/(1+2000)
    cat(sprintf("   %-8s EMT mean-rank=%.0f vs abundance-matched random sets: null mean=%.0f (sd %.0f) p=%.4f\n",
                cc, obs, mean(nullv), sd(nullv), p))
  }
}
cat("\nDONE balance_and_robustness.\n")
