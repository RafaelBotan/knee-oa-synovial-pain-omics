#!/usr/bin/env Rscript
# =============================================================================
# CONFIRMATORY / DECISIVE ANALYSIS FOR REVISION 2
# Two questions:
#  Q1. Permutation-based inference for ALL 50 Hallmark sets x 3 compartments,
#      BH over the declared family of 150 (B=10000 for resolution). Does the
#      EMT/sublining finding survive a correction that does NOT rely on CAMERA's
#      parametric assumptions?
#  Q2. The 35-gene discovery signature (defined A PRIORI in GSE99662, independent
#      of this validation cohort) tested across 3 compartments = family of 3.
#      This is a genuine external validation, not a 50-set fishing expedition.
# Everything on the LOQ-filtered universes (>=5% and >=10%).
# =============================================================================
suppressWarnings(try(compiler::enableJIT(0), silent = TRUE))
suppressPackageStartupMessages({library(readxl); library(limma); library(msigdbr)})
set.seed(20260312)
DIR <- "./data/raw/GSE248454"; ROOT <- "."; OUT <- "./revision2"

cnt <- suppressMessages(read_excel(file.path(DIR,"WTA_Q3.xlsx"), sheet="TargetCountMatrix"))
genes <- cnt[[1]]; M <- as.matrix(cnt[,-1]); rownames(M) <- genes
seg <- suppressMessages(read_excel(file.path(DIR,"WTA_Q3.xlsx"), sheet="SegmentProperties"))
seg <- seg[match(colnames(M), seg$SegmentDisplayName),]
con <- gzfile(file.path(DIR,"series_GPL30173.txt.gz"),"rt"); L <- readLines(con); close(con)
ch <- L[startsWith(L,"!Sample_characteristics_ch1")]
ps <- gsub('"','',strsplit(sub("^!Sample_characteristics_ch1\t","",ch[grep("treatment",ch)]),"\t")[[1]])
ps <- ifelse(grepl("more",ps),"more","less"); ord <- order(as.integer(seg$ROILabel))
pain <- character(nrow(seg)); pain[ord] <- ps; comp <- seg$ROI_Type

loq <- as.numeric(seg[["LOQ (Dev Commercial Human WTA)"]])
nf  <- as.numeric(seg[["NormalizationFactor"]])
RAW <- sweep(M, 2, nf, "/")                       # validated: integrality 0.9999, CV 0
det_rate <- rowMeans(sweep(RAW, 2, loq, ">="))

H <- tryCatch(msigdbr(species="Homo sapiens", collection="H"),
              error=function(e) msigdbr(species="Homo sapiens", category="H"))
HALL <- lapply(split(H$gene_symbol, H$gs_name), unique)
EMT <- "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION"
up <- read.csv(file.path(ROOT,"results/tables/GSE99662_pain_up.csv"))
alias <- c(PPAP2B="PLPP3",PPAP2A="PLPP1",FAM65C="RIPOR3",KIAA1644="SHISAL1",FAM198A="GASK1A")
upg0 <- unique(ifelse(na.omit(up$gene_symbol) %in% names(alias),
                      alias[na.omit(up$gene_symbol)], na.omit(up$gene_symbol)))

tvec <- function(Y, g) {
  Y1 <- Y[, g==1, drop=FALSE]; Y0 <- Y[, g==0, drop=FALSE]
  n1 <- ncol(Y1); n0 <- ncol(Y0)
  m1 <- rowMeans(Y1); m0 <- rowMeans(Y0)
  v1 <- rowSums((Y1-m1)^2)/(n1-1); v0 <- rowSums((Y0-m0)^2)/(n0-1)
  se <- sqrt(v1/n1 + v0/n0); se[se<=0 | !is.finite(se)] <- NA
  (m1-m0)/se
}
cliff <- function(a,b) (sum(outer(a,b,">"))-sum(outer(a,b,"<")))/(length(a)*length(b))

COMPS <- c("sub_int","lining","vessel"); B <- 10000
res_perm <- NULL; res_disc <- NULL

for (thr in c(0.05, 0.10)) {
  keep <- det_rate >= thr
  logMf <- log2(M[keep,,drop=FALSE] + 1)
  idxH <- limma::ids2indices(HALL, rownames(logMf), remove.empty=TRUE)
  idxH <- idxH[sapply(idxH, length) >= 10]
  upg <- intersect(upg0, rownames(logMf))
  cat("\n=========================================================\n")
  cat(sprintf("UNIVERSE >=%.0f%% detected above LOQ : %d genes | %d Hallmark sets | pain_UP %d genes\n",
              100*thr, nrow(logMf), length(idxH), length(upg)))
  cat("=========================================================\n")

  ## ---- Q1: permutation p for ALL sets x 3 compartments, BH over 150 ----
  cat(sprintf("\n[Q1] Patient-label permutation, ALL %d Hallmark sets x %d compartments, B=%d\n",
              length(idxH), length(COMPS), B))
  tab <- NULL
  for (cc in COMPS) {
    s <- comp==cc; Y <- logMf[, s]; g <- as.integer(pain[s]=="more")
    obs_t <- tvec(Y, g); obs_r <- rank(obs_t, na.last="keep")
    obs <- sapply(idxH, function(i) mean(obs_r[i], na.rm=TRUE))
    nullm <- matrix(NA_real_, B, length(idxH))
    for (b in seq_len(B)) {
      r <- rank(tvec(Y, sample(g)), na.last="keep")
      nullm[b,] <- sapply(idxH, function(i) mean(r[i], na.rm=TRUE))
    }
    p <- (1 + colSums(sweep(nullm, 2, obs, ">="))) / (1 + B)
    tab <- rbind(tab, data.frame(detect_thr=thr, comp=cc, set=names(idxH),
                                 NGenes=sapply(idxH,length), obs=obs, perm_p=p,
                                 row.names=NULL))
    cat(sprintf("   %s done\n", cc))
  }
  tab$FDR_family <- p.adjust(tab$perm_p, method="BH")
  tab <- tab[order(tab$perm_p, -tab$obs), ]
  res_perm <- rbind(res_perm, tab)
  cat("\n   Top 10 (permutation p, BH over 150):\n")
  t10 <- head(tab, 10)
  for (i in seq_len(nrow(t10)))
    cat(sprintf("     %-8s %-46s p=%.5f q=%.4f %s\n", t10$comp[i],
                sub("^HALLMARK_","",t10$set[i]), t10$perm_p[i], t10$FDR_family[i],
                ifelse(t10$FDR_family[i]<0.05,"<< q<0.05","")))
  e <- tab[tab$set==EMT,]
  cat("   >>> EMT: ")
  cat(paste(sprintf("%s p=%.5f q=%.4f", e$comp, e$perm_p, e$FDR_family), collapse=" | "), "\n")
  cat(sprintf("   sets with q<0.05 in the 150-test family: %d\n", sum(tab$FDR_family<0.05)))

  ## ---- Q2: a priori 35-gene discovery signature, family = 3 compartments ----
  cat(sprintf("\n[Q2] A PRIORI discovery signature (pain_UP, %d genes) x 3 compartments\n", length(upg)))
  d <- NULL
  for (cc in COMPS) {
    s <- comp==cc; Y <- logMf[, s]; grp <- factor(pain[s], levels=c("less","more"))
    g <- as.integer(grp=="more")
    iu <- which(rownames(Y) %in% upg)
    cam <- limma::camera(Y, list(pain_UP=iu), model.matrix(~grp), contrast=2, inter.gene.cor=NA)
    z <- t(scale(t(Y[iu,,drop=FALSE]))); sc <- colMeans(z, na.rm=TRUE)
    a <- sc[grp=="more"]; b <- sc[grp=="less"]
    w <- suppressWarnings(wilcox.test(a, b, conf.int=TRUE))
    obs_r <- rank(tvec(Y,g), na.last="keep"); obs <- mean(obs_r[iu], na.rm=TRUE)
    nl <- numeric(B)
    for (k in seq_len(B)) nl[k] <- mean(rank(tvec(Y, sample(g)), na.last="keep")[iu], na.rm=TRUE)
    pperm <- (1+sum(nl>=obs))/(1+B)
    d <- rbind(d, data.frame(detect_thr=thr, comp=cc, p_camera=cam$PValue[1], dir=cam$Direction[1],
                             p_wilcox=w$p.value, hl=unname(w$estimate),
                             ci_lo=w$conf.int[1], ci_hi=w$conf.int[2],
                             cliff_d=cliff(a,b), perm_p=pperm))
  }
  d$q_camera_3 <- p.adjust(d$p_camera, "BH")
  d$q_perm_3   <- p.adjust(d$perm_p, "BH")
  res_disc <- rbind(res_disc, d)
  for (i in seq_len(nrow(d)))
    cat(sprintf("   %-8s CAMERA p=%.4g q3=%.4g (%s) | Wilcoxon p=%.4g | Cliff d=%+.3f | HL=%+.3f (%.3f,%.3f) | perm p=%.5f q3=%.4g %s\n",
                d$comp[i], d$p_camera[i], d$q_camera_3[i], d$dir[i], d$p_wilcox[i],
                d$cliff_d[i], d$hl[i], d$ci_lo[i], d$ci_hi[i], d$perm_p[i], d$q_perm_3[i],
                ifelse(d$q_camera_3[i]<0.05 & d$q_perm_3[i]<0.05, "<< SURVIVES", "")))
}

write.csv(res_perm, file.path(OUT,"permutation_all_hallmarks.csv"), row.names=FALSE)
write.csv(res_disc, file.path(OUT,"discovery_signature_corrected.csv"), row.names=FALSE)
cat("\nSaved: permutation_all_hallmarks.csv, discovery_signature_corrected.csv\nDONE.\n")
