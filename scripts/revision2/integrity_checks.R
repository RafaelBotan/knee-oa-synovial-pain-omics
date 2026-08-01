#!/usr/bin/env Rscript
# =============================================================================
# INTEGRITY + METHOD-ATTRIBUTION CHECKS demanded by the counselor's 2nd FLAG.
#  A. Verify the pain-label assignment by an INDEPENDENT route (Group columns in
#     SegmentProperties) instead of trusting the series-matrix ROILabel ordering.
#  B. Verify patient/ROI joins and deconvolution column alignment.
#  C. Attribute the CAMERA-vs-permutation divergence: is it the STATISTIC
#     (Welch-t/mean-rank vs limma moderated-t) or the NULL (parametric VIF vs
#     exact label permutation)? Compare the two rankings directly.
#  D. Monte Carlo error of the permutation p at B=10000.
#  E. Gene overlap among the surviving Hallmark sets — is "coordinated program"
#     a real statement or just shared genes?
# =============================================================================
suppressWarnings(try(compiler::enableJIT(0), silent = TRUE))
suppressPackageStartupMessages({library(readxl); library(limma); library(msigdbr)})
set.seed(20260312)
DIR <- "./data/raw/GSE248454"; ROOT <- "."

cnt <- suppressMessages(read_excel(file.path(DIR,"WTA_Q3.xlsx"), sheet="TargetCountMatrix"))
M <- as.matrix(cnt[,-1]); rownames(M) <- cnt[[1]]
seg <- suppressMessages(read_excel(file.path(DIR,"WTA_Q3.xlsx"), sheet="SegmentProperties"))
seg <- seg[match(colnames(M), seg$SegmentDisplayName),]

cat("############ A. PAIN-LABEL ASSIGNMENT — INDEPENDENT VERIFICATION ############\n")
con <- gzfile(file.path(DIR,"series_GPL30173.txt.gz"),"rt"); L <- readLines(con); close(con)
ch <- L[startsWith(L,"!Sample_characteristics_ch1")]
ps <- gsub('"','',strsplit(sub("^!Sample_characteristics_ch1\t","",ch[grep("treatment",ch)]),"\t")[[1]])
ps <- ifelse(grepl("more",ps),"more","less")
ord <- order(as.integer(seg$ROILabel))
pain_series <- character(nrow(seg)); pain_series[ord] <- ps

cat("Group-like columns present in SegmentProperties:\n")
for (g in grep("^Group", names(seg), value=TRUE)) {
  cat(sprintf("  %-10s : %s\n", g, paste(names(table(seg[[g]])), table(seg[[g]]), sep="=", collapse=" | ")))
}
for (g in grep("^Group", names(seg), value=TRUE)) {
  tb <- table(seg[[g]], pain_series)
  agree <- sum(diag(tb[order(rownames(tb)), order(colnames(tb)), drop=FALSE]))
  cat(sprintf("\n  cross-tab %s x pain(series):\n", g)); print(tb)
  # best possible agreement under either mapping
  if (nrow(tb)==2 && ncol(tb)==2) {
    a1 <- tb[1,1]+tb[2,2]; a2 <- tb[1,2]+tb[2,1]
    cat(sprintf("  -> concordance under best mapping: %d/%d (%.1f%%)\n",
                max(a1,a2), sum(tb), 100*max(a1,a2)/sum(tb)))
  }
}
cat("\nPer-patient consistency (each patient must have ONE pain status across its ROIs):\n")
tp <- table(as.character(seg$Patient), pain_series)
mixed <- rownames(tp)[rowSums(tp>0) > 1]
cat(sprintf("  patients with MIXED pain labels across ROIs: %d %s\n",
            length(mixed), if (length(mixed)) paste0("(", paste(mixed, collapse=","), ")") else "(none - OK)"))
cat(sprintf("  patients: %d | ROIs per patient: %s\n", nrow(tp),
            paste(names(table(rowSums(tp))), table(rowSums(tp)), sep=" ROIs x", collapse=", ")))
cat("  pain x compartment:\n"); print(table(pain_series, seg$ROI_Type))

cat("\n############ B. JOIN INTEGRITY ############\n")
cat(sprintf("  colnames(M) == SegmentProperties$SegmentDisplayName : %s\n",
            identical(colnames(M), seg$SegmentDisplayName)))
d <- readRDS(file.path(ROOT,"scripts/_gate/decon_geomx_results.rds"))
cat(sprintf("  decon prop colnames identical to colnames(M)        : %s\n",
            identical(colnames(d$prop), colnames(M))))
cat(sprintf("  decon$pain identical to pain(series)                : %s\n", identical(d$pain, pain_series)))
cat(sprintf("  decon$comp identical to seg$ROI_Type                : %s\n", identical(d$comp, seg$ROI_Type)))

cat("\n############ C. STATISTIC vs NULL — attribution of the divergence ############\n")
loq <- as.numeric(seg[["LOQ (Dev Commercial Human WTA)"]]); nf <- as.numeric(seg[["NormalizationFactor"]])
det_rate <- rowMeans(sweep(sweep(M,2,nf,"/"), 2, loq, ">="))
H <- tryCatch(msigdbr(species="Homo sapiens", collection="H"),
              error=function(e) msigdbr(species="Homo sapiens", category="H"))
HALL <- lapply(split(H$gene_symbol,H$gs_name), unique)
EMT <- "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION"
pain <- pain_series; comp <- seg$ROI_Type

welch_t <- function(Y,g){ Y1<-Y[,g==1,drop=FALSE]; Y0<-Y[,g==0,drop=FALSE]
  n1<-ncol(Y1); n0<-ncol(Y0); m1<-rowMeans(Y1); m0<-rowMeans(Y0)
  v1<-rowSums((Y1-m1)^2)/(n1-1); v0<-rowSums((Y0-m0)^2)/(n0-1)
  se<-sqrt(v1/n1+v0/n0); se[se<=0|!is.finite(se)]<-NA; (m1-m0)/se }
mod_t <- function(Y,grp){ d<-model.matrix(~grp); f<-eBayes(lmFit(Y,d))
  setNames(topTable(f, coef=2, number=Inf, sort.by="none")$t, rownames(Y)) }

for (thr in c(0.05,0.10)) {
  logMf <- log2(M[det_rate>=thr,,drop=FALSE]+1)
  idxE <- which(rownames(logMf) %in% HALL[[EMT]])
  cat(sprintf("\n-- universe >=%.0f%% (%d genes), EMT n=%d --\n", 100*thr, nrow(logMf), length(idxE)))
  for (cc in c("sub_int","vessel","lining")) {
    s <- comp==cc; Y <- logMf[,s]; grp <- factor(pain[s], levels=c("less","more"))
    tw <- welch_t(Y, as.integer(grp=="more")); tm <- mod_t(Y, grp)
    rho <- cor(tw, tm, method="spearman", use="complete.obs")
    mrw <- mean(rank(tw,na.last="keep")[idxE], na.rm=TRUE)
    mrm <- mean(rank(tm,na.last="keep")[idxE], na.rm=TRUE)
    cat(sprintf("   %-8s Spearman(Welch-t, moderated-t)=%.4f | EMT mean-rank: Welch=%.0f moderated=%.0f (diff %.2f%%)\n",
                cc, rho, mrw, mrm, 100*(mrm-mrw)/mrw))
  }
}
cat("\n  If Spearman ~1 and the mean-ranks coincide, the statistic is NOT what drives the\n")
cat("  CAMERA-vs-permutation divergence; the difference is the NULL (parametric VIF vs exact).\n")

cat("\n############ D. MONTE CARLO ERROR of the permutation p (B=10000) ############\n")
for (k in c(0,1,5,50)) {
  ci <- binom.test(k, 10000)$conf.int
  cat(sprintf("  %5d exceedances/10000 -> p_hat=%.5f | exact 95%% CI [%.6f, %.6f]\n",
              k, (1+k)/10001, ci[1], ci[2]))
}

cat("\n############ E. OVERLAP among surviving Hallmark sets ############\n")
sets <- c(EMT,"HALLMARK_COAGULATION","HALLMARK_UV_RESPONSE_DN","HALLMARK_HYPOXIA",
          "HALLMARK_PEROXISOME","HALLMARK_HEDGEHOG_SIGNALING")
sets <- sets[sets %in% names(HALL)]
uni <- rownames(M)
gl <- lapply(HALL[sets], function(g) intersect(g, uni))
cat("  pairwise Jaccard / shared genes:\n")
for (i in seq_along(gl)) for (j in seq_along(gl)) if (i<j) {
  a<-gl[[i]]; b<-gl[[j]]; inter<-length(intersect(a,b)); jac<-inter/length(union(a,b))
  cat(sprintf("    %-26s x %-26s shared=%3d  Jaccard=%.3f\n",
              sub("^HALLMARK_","",names(gl)[i]), sub("^HALLMARK_","",names(gl)[j]), inter, jac))
}
cat("\nDONE integrity_checks.\n")
