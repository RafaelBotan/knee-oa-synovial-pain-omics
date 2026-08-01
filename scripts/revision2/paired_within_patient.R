#!/usr/bin/env Rscript
# =============================================================================
# WITHIN-PATIENT PAIRED ANALYSIS — exploits a feature of the design not used so far.
# Every patient contributes one region in each of the three compartments. A contrast
# formed WITHIN a patient (sublining minus that same patient's other compartments) is
# by construction immune to every patient-level confounder, including the age imbalance
# that attenuated the between-patient analyses.
#
# Q1. Is the sublining-specific EMT elevation (sublining minus the patient's own lining
#     and perivascular) larger in more-pain patients?  Paired, patient-level, n=16 vs 16.
# Q2. Same for the 35-gene discovery signature.
# Q3. Leave-one-patient-out with the p-value RECOMPUTED (not just the statistic).
# Declared post hoc, like the rest of the revision.
# =============================================================================
suppressWarnings(try(compiler::enableJIT(0), silent=TRUE))
suppressPackageStartupMessages({library(readxl); library(msigdbr)})
set.seed(20260312)
DIR <- "./data/raw/GSE248454"; OUT <- "./revision2"
cnt <- suppressMessages(read_excel(file.path(DIR,"WTA_Q3.xlsx"), sheet="TargetCountMatrix"))
M <- as.matrix(cnt[,-1]); rownames(M) <- cnt[[1]]
seg <- suppressMessages(read_excel(file.path(DIR,"WTA_Q3.xlsx"), sheet="SegmentProperties"))
seg <- seg[match(colnames(M), seg$SegmentDisplayName),]
stopifnot(identical(colnames(M), seg$SegmentDisplayName), all(seg$Group %in% c(1,2)))
pain <- ifelse(seg$Group==1,"more","less"); comp <- seg$ROI_Type; pat <- as.character(seg$Patient)
loq <- as.numeric(seg[["LOQ (Dev Commercial Human WTA)"]]); nf <- as.numeric(seg[["NormalizationFactor"]])
det_rate <- rowMeans(sweep(sweep(M,2,nf,"/"),2,loq,">="))
H <- tryCatch(msigdbr(species="Homo sapiens",collection="H"),
              error=function(e) msigdbr(species="Homo sapiens",category="H"))
EMTg <- unique(split(H$gene_symbol,H$gs_name)[["HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION"]])
up <- read.csv("results/tables/GSE99662_pain_up.csv")
alias <- c(PPAP2B="PLPP3",PPAP2A="PLPP1",FAM65C="RIPOR3",KIAA1644="SHISAL1",FAM198A="GASK1A")
upg0 <- unique(ifelse(na.omit(up$gene_symbol)%in%names(alias),
                      alias[na.omit(up$gene_symbol)], na.omit(up$gene_symbol)))
cliff <- function(a,b) (sum(outer(a,b,">"))-sum(outer(a,b,"<")))/(length(a)*length(b))

for (thr in c(0.05,0.10)) {
  Y <- log2(M[det_rate>=thr,,drop=FALSE]+1)
  Z <- t(scale(t(Y)))                                   # gene-wise z across all 96 ROIs
  SETS <- list(EMT=which(rownames(Y) %in% EMTg), pain_UP=which(rownames(Y) %in% upg0))
  cat(sprintf("\n######## universe >=%.0f%% : %d genes ########\n", 100*thr, nrow(Y)))
  for (sn in names(SETS)) {
    sc <- colMeans(Z[SETS[[sn]],,drop=FALSE], na.rm=TRUE)      # score per ROI
    pats <- unique(pat)
    d <- data.frame(pat=pats,
      pain   = pain[match(pats,pat)],
      sub    = sapply(pats, function(p) sc[pat==p & comp=="sub_int"]),
      lin    = sapply(pats, function(p) sc[pat==p & comp=="lining"]),
      ves    = sapply(pats, function(p) sc[pat==p & comp=="vessel"]))
    d$delta <- d$sub - rowMeans(d[,c("lin","ves")])            # within-patient contrast
    a <- d$delta[d$pain=="more"]; b <- d$delta[d$pain=="less"]
    w <- suppressWarnings(wilcox.test(a,b,conf.int=TRUE)); t <- t.test(a,b)
    # exact-ish permutation of the 16/16 patient labels on the paired contrast
    obs <- mean(a)-mean(b); g <- as.integer(d$pain=="more"); B <- 20000
    nl <- replicate(B, { gp <- sample(g); mean(d$delta[gp==1])-mean(d$delta[gp==0]) })
    p1 <- (1+sum(nl>=obs))/(1+B); p2 <- (1+sum(abs(nl)>=abs(obs)))/(1+B)
    cat(sprintf("\n-- %s : WITHIN-PATIENT sublining-minus-(lining,perivascular) --\n", sn))
    cat(sprintf("   more: mean %+.3f (sd %.3f) | less: mean %+.3f (sd %.3f)\n",
                mean(a), sd(a), mean(b), sd(b)))
    cat(sprintf("   difference %+.3f | Welch t p=%.4f | Wilcoxon p=%.4f (HL %+.3f [%.3f,%.3f]) | Cliff d=%+.3f\n",
                obs, t$p.value, w$p.value, w$estimate, w$conf.int[1], w$conf.int[2], cliff(a,b)))
    cat(sprintf("   patient-label permutation: one-sided p=%.5f | two-sided p=%.5f (B=%d)\n", p1, p2, B))
    # is the sublining elevated at all, within patient? (self-contained, both groups)
    cat(sprintf("   sublining > own other compartments overall: mean delta %+.3f, one-sample p=%.3g\n",
                mean(d$delta), t.test(d$delta)$p.value))
    if (sn=="EMT") {
      cat("\n   -- Q3: leave-one-patient-out with p RECOMPUTED --\n")
      ps <- sapply(pats, function(p0){
        dd <- d[d$pat!=p0,]; gg <- as.integer(dd$pain=="more")
        o <- mean(dd$delta[gg==1])-mean(dd$delta[gg==0])
        nn <- replicate(4000, { gp<-sample(gg); mean(dd$delta[gp==1])-mean(dd$delta[gp==0]) })
        (1+sum(nn>=o))/4001 })
      cat(sprintf("      LOO one-sided p: median %.4f | range [%.4f, %.4f] | all < 0.05: %s\n",
                  median(ps), min(ps), max(ps), all(ps<0.05)))
      cat(sprintf("      worst patient: %s (p=%.4f)\n", pats[which.max(ps)], max(ps)))
    }
  }
}
cat("\nDONE paired_within_patient\n")
