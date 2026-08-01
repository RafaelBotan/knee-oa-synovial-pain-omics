#!/usr/bin/env Rscript
# =============================================================================
# CORRECTED ROBUSTNESS ANALYSES — fixes three bugs the counselor identified in
# balance_and_robustness.R / final_analysis.R:
#   BUG1 leave-one-patient-out rescaled mean-rank by n/(n-1) (gene count, hence
#        rank scale, does NOT change when a patient is dropped) and took
#        which.max as worst case (a weaker signal is a LOWER mean rank).
#        Also used the unadjusted Welch model instead of the adjusted one.
#   BUG2 effect-size CI bootstrapped GENES (correlated; the sampling unit is the
#        patient) -> pseudoreplication, artificially narrow CI.
#   BUG3 abundance-matched random sets drew from a pool that still contained the
#        EMT genes themselves, and matched on abundance only (detection unused).
# Adds: fail-fast invariants, empirical two-sided centring, positivity diagnostics
# for the age adjustment, and a sensitivity excluding the zero-nuclei ROI.
# =============================================================================
suppressWarnings(try(compiler::enableJIT(0), silent=TRUE))
suppressPackageStartupMessages({library(readxl); library(msigdbr)})
set.seed(20260312)
DIR <- "./data/raw/GSE248454"; OUT <- "./revision2"
cnt <- suppressMessages(read_excel(file.path(DIR,"WTA_Q3.xlsx"), sheet="TargetCountMatrix"))
M <- as.matrix(cnt[,-1]); rownames(M) <- cnt[[1]]
seg <- suppressMessages(read_excel(file.path(DIR,"WTA_Q3.xlsx"), sheet="SegmentProperties"))
seg <- seg[match(colnames(M), seg$SegmentDisplayName),]

## ---------------------------- fail-fast invariants -------------------------
stopifnot(identical(colnames(M), seg$SegmentDisplayName))
stopifnot(all(seg$Group %in% c(1,2)))
pain <- ifelse(seg$Group==1,"more","less"); comp <- seg$ROI_Type; pat <- as.character(seg$Patient)
agev <- suppressWarnings(as.numeric(seg$Age)); nucn <- suppressWarnings(as.numeric(seg$AOINucleiCount))
stopifnot(!any(is.na(pain)), !any(is.na(comp)), !any(is.na(agev)), !any(is.na(nucn)))
stopifnot(all(table(pat, comp) == 1))          # exactly one ROI per patient per compartment
stopifnot(length(unique(pat)) == 32)
cat("invariants OK: 96 ROIs, 32 patients x 3 compartments, Group in {1,2}, no NA\n")
cat(sprintf("ROIs with zero nuclei: %d (%s)\n", sum(nucn==0),
            paste(seg$SegmentDisplayName[nucn==0], collapse=", ")))
cat("\nPOSITIVITY of the age adjustment (patient level):\n")
print(table(age_band=agev[!duplicated(pat)], pain=pain[!duplicated(pat)]))
cat("-> empty cells mean the age-adjusted contrast extrapolates in that band.\n")

loq <- as.numeric(seg[["LOQ (Dev Commercial Human WTA)"]]); nf <- as.numeric(seg[["NormalizationFactor"]])
det_rate <- rowMeans(sweep(sweep(M,2,nf,"/"),2,loq,">="))
H <- tryCatch(msigdbr(species="Homo sapiens",collection="H"),
              error=function(e) msigdbr(species="Homo sapiens",category="H"))
EMTg <- unique(split(H$gene_symbol,H$gs_name)[["HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION"]])
cat(sprintf("\nmsigdbr %s | EMT genes in collection: %d\n",
            as.character(packageVersion("msigdbr")), length(EMTg)))
writeLines(sort(EMTg), file.path(OUT,"EMT_geneset_frozen.txt"))

tstat_last <- function(Y, X) {
  XtXi <- solve(crossprod(X)); B <- Y %*% t(XtXi %*% t(X))
  rss <- rowSums((Y - B %*% t(X))^2); s2 <- rss/(ncol(Y)-ncol(X)); k <- ncol(X)
  as.vector(B[,k]/sqrt(s2*XtXi[k,k]))
}
Zboth <- function(s) model.matrix(~ droplevels(factor(agev[s])) + log2(nucn[s]+1))

for (thr in c(0.05, 0.10)) {
  Y0 <- log2(M[det_rate>=thr,,drop=FALSE]+1); iE <- which(rownames(Y0) %in% EMTg)
  cat(sprintf("\n################ universe >=%.0f%% : %d genes | EMT %d ################\n",
              100*thr, nrow(Y0), length(iE)))

  ## ---- FIX 1: leave-one-patient-out, adjusted model, correct direction ----
  cat("\n-- leave-one-patient-out (adjusted model; worst case = LOWEST mean rank) --\n")
  for (cc in c("sub_int","vessel")) {
    s <- comp==cc; Y <- Y0[,s]; g <- as.numeric(pain[s]=="more"); pp <- pat[s]
    full <- mean(rank(tstat_last(Y, cbind(Zboth(s), g)), na.last="keep")[iE], na.rm=TRUE)
    vals <- sapply(unique(pp), function(p1){
      k <- pp!=p1; sk <- which(s)[k]
      Zk <- model.matrix(~ droplevels(factor(agev[sk])) + log2(nucn[sk]+1))
      mean(rank(tstat_last(Y[,k], cbind(Zk, g[k])), na.last="keep")[iE], na.rm=TRUE) })
    null_ctr <- (nrow(Y0)+1)/2
    cat(sprintf("   %-8s full=%.0f (null centre %.0f) | LOO range [%.0f, %.0f] | weakest on dropping patient %s\n",
                cc, full, null_ctr, min(vals), max(vals), unique(pp)[which.min(vals)]))
    cat(sprintf("            all %d LOO values above null centre: %s\n",
                length(vals), all(vals > null_ctr)))
  }

  ## ---- FIX 2: adjusted effect size, patient-level bootstrap ----
  cat("\n-- adjusted EMT score effect (patient bootstrap, NOT gene bootstrap) --\n")
  for (cc in c("sub_int","vessel")) {
    s <- comp==cc; Y <- Y0[,s]; pp <- pat[s]
    z <- t(scale(t(Y[iE,,drop=FALSE]))); sc <- colMeans(z, na.rm=TRUE)
    df <- data.frame(sc=sc, pain=factor(pain[s], levels=c("less","more")),
                     age=droplevels(factor(agev[s])), nuc=log2(nucn[s]+1))
    fit <- lm(sc ~ pain + age + nuc, data=df)
    est <- coef(fit)["painmore"]
    bt <- replicate(4000, {
      idx <- sample(seq_len(nrow(df)), replace=TRUE)   # patients = rows (1 ROI/patient here)
      d2 <- df[idx,]
      if (nlevels(droplevels(d2$pain))<2) return(NA_real_)
      tryCatch(coef(lm(sc ~ pain + age + nuc, data=d2))["painmore"], error=function(e) NA_real_) })
    bt <- bt[is.finite(bt)]
    cat(sprintf("   %-8s adjusted diff in EMT score (more-less) = %+.3f  [95%% CI %+.3f, %+.3f]  (bootstrap n=%d)\n",
                cc, est, quantile(bt,.025), quantile(bt,.975), length(bt)))
    raw <- mean(sc[df$pain=="more"]) - mean(sc[df$pain=="less"])
    cat(sprintf("            unadjusted difference for comparison = %+.3f\n", raw))
  }

  ## ---- FIX 3: random sets matched on abundance AND detection, EMT excluded ----
  cat("\n-- random sets matched on abundance AND detection, EMT genes excluded from pool --\n")
  ab <- rowMeans(Y0); dr <- det_rate[rownames(Y0)]
  cell <- interaction(cut(rank(ab),10,labels=FALSE), cut(rank(dr),5,labels=FALSE), drop=TRUE)
  pool_ok <- !(seq_len(nrow(Y0)) %in% iE)                       # EXCLUDE EMT genes
  tabE <- table(cell[iE])
  short <- sapply(names(tabE), function(k) sum(cell==k & pool_ok) < tabE[[k]])
  cat(sprintf("   strata used: %d | strata with insufficient pool: %d\n", length(tabE), sum(short)))
  for (cc in c("sub_int","vessel")) {
    s <- comp==cc; Y <- Y0[,s]; g <- as.numeric(pain[s]=="more")
    r <- rank(tstat_last(Y, cbind(Zboth(s), g)), na.last="keep")
    obs <- mean(r[iE], na.rm=TRUE)
    picks <- replicate(2000, unlist(lapply(names(tabE), function(k){
      p <- which(cell==k & pool_ok); n <- tabE[[k]]
      if (length(p)<n) p else sample(p,n) })), simplify=FALSE)
    nullv <- sapply(picks, function(p) mean(r[p], na.rm=TRUE))
    ab_obs <- mean(ab[iE]); dr_obs <- mean(dr[iE])
    ab_nul <- mean(sapply(picks, function(p) mean(ab[p])))
    dr_nul <- mean(sapply(picks, function(p) mean(dr[p])))
    cat(sprintf("   %-8s EMT rank=%.0f | matched null %.0f (sd %.0f) z=%+.1f p=%.4f | match check: abundance %.3f vs %.3f, detection %.3f vs %.3f\n",
                cc, obs, mean(nullv), sd(nullv), (obs-mean(nullv))/sd(nullv),
                (1+sum(nullv>=obs))/2001, ab_obs, ab_nul, dr_obs, dr_nul))
  }
}

## ---- sensitivity: drop the zero-nuclei ROI ----
cat("\n################ SENSITIVITY: excluding the zero-nuclei ROI ################\n")
keepROI <- nucn > 0
Y0 <- log2(M[det_rate>=0.10, keepROI, drop=FALSE]+1); iE <- which(rownames(Y0) %in% EMTg)
p2 <- pain[keepROI]; c2 <- comp[keepROI]; a2 <- agev[keepROI]; n2 <- nucn[keepROI]
for (cc in c("sub_int","vessel","lining")) {
  s <- c2==cc; Y <- Y0[,s]; g <- as.numeric(p2[s]=="more")
  Z <- model.matrix(~ droplevels(factor(a2[s])) + log2(n2[s]+1))
  obs <- mean(rank(tstat_last(Y, cbind(Z,g)), na.last="keep")[iE], na.rm=TRUE)
  Hz <- Z %*% solve(crossprod(Z)) %*% t(Z); F0 <- Y %*% t(Hz); R0 <- Y - F0
  nl <- replicate(20000, { pm <- sample(ncol(Y))
    mean(rank(tstat_last(F0+R0[,pm], cbind(Z,g)), na.last="keep")[iE], na.rm=TRUE) })
  cat(sprintf("   %-8s n=%d | EMT p_one=%.5f (empirical two-sided p=%.5f)\n", cc, sum(s),
              (1+sum(nl>=obs))/20001,
              (1+sum(abs(nl-median(nl)) >= abs(obs-median(nl))))/20001))
}
cat("\nDONE robustness_fixed\n")
