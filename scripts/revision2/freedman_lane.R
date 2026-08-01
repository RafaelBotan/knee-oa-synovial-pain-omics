#!/usr/bin/env Rscript
# =============================================================================
# FREEDMAN-LANE PERMUTATION adjusting for the imbalances found:
#   age band (p=0.001 more vs less) and log AOI nuclei count (vessel p=0.005,
#   sublining p=0.052). Plain label permutation is not valid under imbalance;
#   Freedman-Lane permutes residuals of the nuisance-only model, preserving the
#   nuisance structure and the gene-gene correlation (same permutation applied
#   to every gene).
# Statistic: gene-wise t for the group coefficient in Y ~ age + log(nuclei) + group,
# then set mean-rank (competitive). Family = 50 Hallmark sets x 3 compartments,
# BH over the family. Both LOQ universes. Two-sided reported alongside one-sided.
# ENTIRE PROTOCOL IS POST HOC.
# =============================================================================
suppressWarnings(try(compiler::enableJIT(0), silent=TRUE))
suppressPackageStartupMessages({library(readxl); library(msigdbr)})
set.seed(20260312)
DIR <- "./data/raw/GSE248454"; OUT <- "./revision2"
cnt <- suppressMessages(read_excel(file.path(DIR,"WTA_Q3.xlsx"), sheet="TargetCountMatrix"))
M <- as.matrix(cnt[,-1]); rownames(M) <- cnt[[1]]
seg <- suppressMessages(read_excel(file.path(DIR,"WTA_Q3.xlsx"), sheet="SegmentProperties"))
seg <- seg[match(colnames(M), seg$SegmentDisplayName),]
pain <- ifelse(seg$Group==1,"more","less"); comp <- seg$ROI_Type
age  <- suppressWarnings(as.numeric(seg$Age))
nuc  <- log2(suppressWarnings(as.numeric(seg$AOINucleiCount)) + 1)
loq  <- as.numeric(seg[["LOQ (Dev Commercial Human WTA)"]]); nf <- as.numeric(seg[["NormalizationFactor"]])
det_rate <- rowMeans(sweep(sweep(M,2,nf,"/"),2,loq,">="))
cat(sprintf("Age levels: %s | nuclei log2 range [%.2f, %.2f]\n",
            paste(sort(unique(age)), collapse=","), min(nuc,na.rm=T), max(nuc,na.rm=T)))

H <- tryCatch(msigdbr(species="Homo sapiens",collection="H"),
              error=function(e) msigdbr(species="Homo sapiens",category="H"))
HALL <- lapply(split(H$gene_symbol,H$gs_name),unique)
EMT <- "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION"
up <- read.csv("results/tables/GSE99662_pain_up.csv")
alias <- c(PPAP2B="PLPP3",PPAP2A="PLPP1",FAM65C="RIPOR3",KIAA1644="SHISAL1",FAM198A="GASK1A")
upg0 <- unique(ifelse(na.omit(up$gene_symbol)%in%names(alias),
                      alias[na.omit(up$gene_symbol)], na.omit(up$gene_symbol)))

# t for the LAST column of X, vectorised over genes
tstat_last <- function(Y, X) {
  XtXi <- solve(crossprod(X)); P <- XtXi %*% t(X)
  B <- Y %*% t(P)                       # genes x p
  fit <- B %*% t(X)
  rss <- rowSums((Y - fit)^2)
  dfr <- ncol(Y) - ncol(X)
  s2  <- rss / dfr
  k   <- ncol(X)
  as.vector(B[,k] / sqrt(s2 * XtXi[k,k]))
}

B <- 20000; res <- NULL; disc <- NULL
for (thr in c(0.05, 0.10)) {
  Y0 <- log2(M[det_rate>=thr,,drop=FALSE]+1)
  gsets <- lapply(HALL, function(g) which(rownames(Y0) %in% g))
  gsets <- gsets[sapply(gsets,length) >= 10]
  S <- matrix(0, length(gsets), nrow(Y0)); for (i in seq_along(gsets)) S[i, gsets[[i]]] <- 1
  sz <- rowSums(S)
  iU <- which(rownames(Y0) %in% upg0)
  cat(sprintf("\n############ universe >=%.0f%% : %d genes | %d sets | pain_UP %d ############\n",
              100*thr, nrow(Y0), length(gsets), length(iU)))

  for (cc in c("sub_int","lining","vessel")) {
    s <- comp==cc; Y <- Y0[,s]
    grp <- as.numeric(pain[s]=="more"); Zc <- cbind(1, age[s], nuc[s])
    Xf <- cbind(Zc, grp)
    tobs <- tstat_last(Y, Xf)
    robs <- rank(tobs, na.last="keep")
    obs_sets <- as.vector(S %*% robs)/sz
    obs_up   <- mean(robs[iU], na.rm=TRUE)
    # Freedman-Lane: residuals of nuisance-only model
    Hz <- Zc %*% solve(crossprod(Zc)) %*% t(Zc)
    F0 <- Y %*% t(Hz); R0 <- Y - F0
    ge_sets <- numeric(length(gsets)); ge_up <- 0
    ge_sets2 <- numeric(length(gsets)); ge_up2 <- 0    # two-sided (|.| vs centre)
    ctr <- (nrow(Y)+1)/2
    for (b in seq_len(B)) {
      pm <- sample(ncol(Y))
      Yb <- F0 + R0[, pm]
      rb <- rank(tstat_last(Yb, Xf), na.last="keep")
      vs <- as.vector(S %*% rb)/sz; vu <- mean(rb[iU], na.rm=TRUE)
      ge_sets  <- ge_sets + (vs >= obs_sets)
      ge_up    <- ge_up   + (vu >= obs_up)
      ge_sets2 <- ge_sets2 + (abs(vs-ctr) >= abs(obs_sets-ctr))
      ge_up2   <- ge_up2   + (abs(vu-ctr) >= abs(obs_up-ctr))
    }
    res <- rbind(res, data.frame(detect_thr=thr, comp=cc, set=names(gsets), NGenes=sz,
                                 obs=obs_sets, exceed=ge_sets, p_one=(1+ge_sets)/(1+B),
                                 p_two=(1+ge_sets2)/(1+B), row.names=NULL))
    disc <- rbind(disc, data.frame(detect_thr=thr, comp=cc, set="discovery_pain_UP",
                                   NGenes=length(iU), obs=obs_up, exceed=ge_up,
                                   p_one=(1+ge_up)/(1+B), p_two=(1+ge_up2)/(1+B)))
    cat(sprintf("   %-8s done | EMT p_one=%.5f | pain_UP p_one=%.5f\n", cc,
                (1+ge_sets[match(EMT,names(gsets))])/(1+B), (1+ge_up)/(1+B)))
    flush.console()
  }
}
res$FDR_family  <- ave(res$p_one, res$detect_thr, FUN=function(x) p.adjust(x,"BH"))
res$FDR_family2 <- ave(res$p_two, res$detect_thr, FUN=function(x) p.adjust(x,"BH"))
disc$FDR_3 <- ave(disc$p_one, disc$detect_thr, FUN=function(x) p.adjust(x,"BH"))
write.csv(res,  file.path(OUT,"freedman_lane_hallmarks.csv"), row.names=FALSE)
write.csv(disc, file.path(OUT,"freedman_lane_discovery.csv"), row.names=FALSE)

for (thr in c(0.05,0.10)) {
  o <- res[res$detect_thr==thr,]; o <- o[order(o$p_one),]
  cat(sprintf("\n===== ADJUSTED (age + log nuclei), thr=%.0f%% : q<0.05 in %d/%d tests =====\n",
              100*thr, sum(o$FDR_family<0.05), nrow(o)))
  t8 <- head(o,8)
  for (i in seq_len(nrow(t8)))
    cat(sprintf("  %-8s %-44s p1=%.5f q1=%.4f | p2=%.5f %s\n", t8$comp[i],
                sub("^HALLMARK_","",t8$set[i]), t8$p_one[i], t8$FDR_family[i], t8$p_two[i],
                ifelse(t8$FDR_family[i]<0.05,"<<","")))
  e <- o[o$set==EMT,]
  cat("  >>> EMT: "); cat(paste(sprintf("%s p1=%.5f q=%.4f", e$comp, e$p_one, e$FDR_family), collapse=" | "), "\n")
  d <- disc[disc$detect_thr==thr,]
  cat("  >>> discovery pain_UP: ")
  cat(paste(sprintf("%s p1=%.5f q3=%.4f", d$comp, d$p_one, d$FDR_3), collapse=" | "), "\n")
}
cat("\nDONE freedman_lane\n")
