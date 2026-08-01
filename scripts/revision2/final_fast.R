#!/usr/bin/env Rscript
# =============================================================================
# DEFINITIVE ANALYSIS (optimised). Same statistics as final_analysis.R but one
# permutation stream per (threshold, compartment, model) evaluated for BOTH gene
# sets, and data.table::frank instead of rank() -> ~8x faster.
#
# STATUS OF THE ANALYSIS PLAN: specified POST HOC, after the previous round.
# Not pre-registered. Reported as such.
#
# Targeted hypotheses derived from the DISCOVERY cohort (GSE99662), fixed before
# the validation cohort was analysed:
#   H1 Hallmark-EMT, direction up   (only set of 50 with FDR<0.05: 0.00274, NES +1.856)
#   H2 35-gene pain_UP signature, direction up
# Compartment was NOT pre-specified -> all three tested, Holm over the family of
# 2 hypotheses x 3 compartments = 6.
# Exploratory 50x3 two-sided scan is in freedman_lane_hallmarks.csv (separate).
# =============================================================================
suppressWarnings(try(compiler::enableJIT(0), silent=TRUE))
suppressPackageStartupMessages({library(readxl); library(msigdbr); library(data.table)})
set.seed(20260312)
DIR <- "./data/raw/GSE248454"; OUT <- "./revision2"
cnt <- suppressMessages(read_excel(file.path(DIR,"WTA_Q3.xlsx"), sheet="TargetCountMatrix"))
M <- as.matrix(cnt[,-1]); rownames(M) <- cnt[[1]]
seg <- suppressMessages(read_excel(file.path(DIR,"WTA_Q3.xlsx"), sheet="SegmentProperties"))
seg <- seg[match(colnames(M), seg$SegmentDisplayName),]
stopifnot(identical(colnames(M), seg$SegmentDisplayName), all(seg$Group %in% c(1,2)))
pain <- ifelse(seg$Group==1,"more","less"); comp <- seg$ROI_Type; pat <- as.character(seg$Patient)
agev <- as.numeric(seg$Age); nucn <- as.numeric(seg$AOINucleiCount)
stopifnot(all(table(pat,comp)==1), length(unique(pat))==32, !anyNA(c(agev,nucn)))
loq <- as.numeric(seg[["LOQ (Dev Commercial Human WTA)"]]); nf <- as.numeric(seg[["NormalizationFactor"]])
det_rate <- rowMeans(sweep(sweep(M,2,nf,"/"),2,loq,">="))
H <- tryCatch(msigdbr(species="Homo sapiens",collection="H"),
              error=function(e) msigdbr(species="Homo sapiens",category="H"))
EMTg <- unique(split(H$gene_symbol,H$gs_name)[["HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION"]])
up <- read.csv("results/tables/GSE99662_pain_up.csv")
alias <- c(PPAP2B="PLPP3",PPAP2A="PLPP1",FAM65C="RIPOR3",KIAA1644="SHISAL1",FAM198A="GASK1A")
upg0 <- unique(ifelse(na.omit(up$gene_symbol)%in%names(alias),
                      alias[na.omit(up$gene_symbol)], na.omit(up$gene_symbol)))
cat(sprintf("msigdbr %s | R %s\n", packageVersion("msigdbr"), getRversion()))

tstat_last <- function(Y, X, XtXi, P, k) {
  B <- Y %*% P; rss <- rowSums((Y - B %*% t(X))^2)
  as.vector(B[,k]/sqrt((rss/(ncol(Y)-ncol(X)))*XtXi[k,k]))
}
MODELS <- list(
  none = function(s) matrix(1, sum(s), 1),
  age  = function(s) model.matrix(~ droplevels(factor(agev[s]))),
  nuc  = function(s) cbind(1, log2(nucn[s]+1)),
  both = function(s) model.matrix(~ droplevels(factor(agev[s])) + log2(nucn[s]+1)))
B <- 10000; rows <- NULL

for (thr in c(0.05,0.10)) {
  Y0 <- log2(M[det_rate>=thr,,drop=FALSE]+1)
  SETS <- list(EMT=which(rownames(Y0) %in% EMTg), pain_UP=which(rownames(Y0) %in% upg0))
  cat(sprintf("\n######## universe >=%.0f%% : %d genes | EMT %d | pain_UP %d ########\n",
              100*thr, nrow(Y0), length(SETS$EMT), length(SETS$pain_UP)))
  for (cc in c("sub_int","lining","vessel")) {
    s <- comp==cc; Y <- Y0[,s]; g <- as.numeric(pain[s]=="more")
    for (mn in names(MODELS)) {
      Z <- MODELS[[mn]](s); Xf <- cbind(Z, g)
      XtXi <- solve(crossprod(Xf)); P <- t(XtXi %*% t(Xf)); k <- ncol(Xf)
      obs_r <- frank(tstat_last(Y, Xf, XtXi, P, k), na.last="keep")
      obs <- sapply(SETS, function(i) mean(obs_r[i], na.rm=TRUE))
      Hz <- Z %*% solve(crossprod(Z)) %*% t(Z); F0 <- Y %*% t(Hz); R0 <- Y - F0
      nullm <- matrix(NA_real_, B, 2)
      for (b in seq_len(B)) {
        r <- frank(tstat_last(F0 + R0[,sample(ncol(Y))], Xf, XtXi, P, k), na.last="keep")
        nullm[b,] <- c(mean(r[SETS$EMT],na.rm=TRUE), mean(r[SETS$pain_UP],na.rm=TRUE))
      }
      for (j in 1:2) {
        ctr <- median(nullm[,j])                       # empirical centre (counselor fix)
        k1 <- sum(nullm[,j] >= obs[j]); k2 <- sum(abs(nullm[,j]-ctr) >= abs(obs[j]-ctr))
        ci <- binom.test(k1, B)$conf.int
        rows <- rbind(rows, data.frame(thr=thr, set=names(SETS)[j], comp=cc, model=mn,
                       obs=obs[j], null_ctr=ctr, k1=k1, p1=(1+k1)/(1+B), p2=(1+k2)/(1+B),
                       mc_lo=ci[1], mc_hi=ci[2], B=B))
      }
      cat(sprintf("  %-8s %-5s | EMT p1=%.5f p2=%.5f | pain_UP p1=%.5f p2=%.5f\n", cc, mn,
                  (1+sum(nullm[,1]>=obs[1]))/(1+B), rows$p2[nrow(rows)-1],
                  (1+sum(nullm[,2]>=obs[2]))/(1+B), rows$p2[nrow(rows)]))
      flush.console()
    }
  }
}
write.csv(rows, file.path(OUT,"final_four_models.csv"), row.names=FALSE)

cat("\n################ TARGETED FAMILY: 2 hypotheses x 3 compartments, Holm ################\n")
for (thr in c(0.05,0.10)) {
  f <- rows[rows$thr==thr & rows$model=="both", ]
  f$p_holm <- p.adjust(f$p1, "holm"); f$p_bonf <- pmin(1, f$p1*6)
  cat(sprintf("\n-- detection >=%.0f%% (adjusted for age + log nuclei) --\n", 100*thr))
  for (i in order(f$p1)) cat(sprintf("   %-8s %-8s p_one=%.5f  MC95%%[%.5f,%.5f]  Holm=%.4f  Bonf=%.4f %s\n",
      f$set[i], f$comp[i], f$p1[i], f$mc_lo[i], f$mc_hi[i], f$p_holm[i], f$p_bonf[i],
      ifelse(f$p_holm[i]<0.05,"<< SIGNIFICANT","")))
}
cat("\n################ FOUR-MODEL DECOMPOSITION (what each covariate does) ################\n")
for (st in c("EMT","pain_UP")) for (thr in c(0.05,0.10)) {
  d <- rows[rows$set==st & rows$thr==thr, ]
  cat(sprintf("\n-- %s, detection >=%.0f%% --\n", st, 100*thr))
  for (cc in c("sub_int","lining","vessel")) {
    v <- d[d$comp==cc, ]; v <- v[match(c("none","age","nuc","both"), v$model), ]
    cat(sprintf("   %-8s none=%.5f  age-only=%.5f  nuclei-only=%.5f  both=%.5f\n",
                cc, v$p1[1], v$p1[2], v$p1[3], v$p1[4]))
  }
}
cat("\nDONE final_fast\n")
