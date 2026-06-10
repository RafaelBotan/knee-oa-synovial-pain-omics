#!/usr/bin/env Rscript
# ============================================================================
# EXTERNAL VALIDATION of the GSE99662 pain-UP program in an independent,
# properly-powered cohort: Philpott 2025 GeoMx WTA spatial (GSE248454).
# 32 knee-OA patients (16 more-pain vs 16 less-pain) x {lining, sub_int(sublining),
# vessel}. Pre-specified compartment of interest = sub_int (sublining fibroblasts).
# Tests: (1) module score more vs less pain per compartment (Wilcoxon + Cliff's delta);
#        (2) competitive enrichment (limma rank + fgsea: pain_UP, pain_ALL, EMT);
#        (3) patient-label permutation p (B=2000, pure R) for the sublining score.
# ============================================================================
suppressWarnings(try(compiler::enableJIT(0), silent=TRUE))
suppressPackageStartupMessages({library(readxl); library(limma); library(fgsea); library(msigdbr)})
set.seed(20260312)
DIR  <- "./data/raw/GSE248454"
ROOT <- "."; OUT <- file.path(ROOT,"scripts/_gate")

## ---- expression (Q3) + annotation ----
cnt <- suppressMessages(read_excel(file.path(DIR,"WTA_Q3.xlsx"), sheet="TargetCountMatrix"))
genes <- cnt[[1]]; M <- as.matrix(cnt[,-1]); rownames(M) <- genes          # genes x 96 ROIs
seg <- suppressMessages(read_excel(file.path(DIR,"WTA_Q3.xlsx"), sheet="SegmentProperties"))
seg <- seg[match(colnames(M), seg$SegmentDisplayName), ]                    # align to M cols
# map Group 1/2 -> more/less via series matrix (ROILabel order 001..096)
con <- gzfile(file.path(DIR,"series_GPL30173.txt.gz"),"rt"); L<-readLines(con); close(con)
ch <- L[startsWith(L,"!Sample_characteristics_ch1")]
pain_series <- gsub('"','',strsplit(sub("^!Sample_characteristics_ch1\\t","",ch[grep("treatment",ch)]),"\t")[[1]])
pain_series <- ifelse(grepl("more",pain_series),"more","less")             # in 001..096 order
ord <- order(as.integer(seg$ROILabel))
stopifnot(all(seg$ROILabel[ord] == sprintf("%03d",1:96)))
pain <- character(nrow(seg)); pain[ord] <- pain_series
comp <- seg$ROI_Type; patient <- as.character(seg$Patient)
cat("design: ROIs", ncol(M), "| genes", nrow(M), "\n")
cat("pain x compartment:\n"); print(table(pain, comp))

logM <- log2(M + 1)

## ---- pain program gene set (remap old aliases) ----
up <- read.csv(file.path(ROOT,"results/tables/GSE99662_pain_up.csv"))
dn <- read.csv(file.path(ROOT,"results/tables/GSE99662_pain_down.csv"))
alias <- c(PPAP2B="PLPP3", PPAP2A="PLPP1", FAM65C="RIPOR3", KIAA1644="SHISAL1", FAM198A="GASK1A")
remap <- function(g){ g<-ifelse(g %in% names(alias), alias[g], g); unique(g[g %in% rownames(M)]) }
up_g <- remap(na.omit(up$gene_symbol)); dn_g <- remap(na.omit(dn$gene_symbol))
cat(sprintf("pain_UP genes used: %d/35 | pain_DOWN: %d/3\n", length(up_g), length(dn_g)))

## ---- module score: mean of per-gene z (z across ROIs) of UP genes ----
z <- t(scale(t(logM)))                      # gene-wise z across 96 ROIs
score <- colMeans(z[up_g,,drop=FALSE], na.rm=TRUE)
df <- data.frame(score=score, pain=pain, comp=comp, patient=patient)

cliff <- function(a,b){ m<-outer(a,b,">"); mm<-outer(a,b,"<"); (sum(m)-sum(mm))/(length(a)*length(b)) }
cat("\n=== (1) MODULE SCORE: more vs less pain, per compartment ===\n")
res <- data.frame()
for (cc in c("sub_int","lining","vessel")) {
  s <- df[df$comp==cc,]; a<-s$score[s$pain=="more"]; b<-s$score[s$pain=="less"]
  w <- wilcox.test(a,b); d <- cliff(a,b)
  cat(sprintf("  %-8s more(n=%d) med=%.3f | less(n=%d) med=%.3f | Cliff d=%+.3f | Wilcoxon p=%.4f\n",
              cc,length(a),median(a),length(b),median(b),d,w$p.value))
  res <- rbind(res, data.frame(comp=cc, d=d, p=w$p.value, more_med=median(a), less_med=median(b)))
}

## ---- (2) competitive enrichment per compartment (limma rank + fgsea) ----
H <- tryCatch(msigdbr(species="Homo sapiens", collection="H"),
              error=function(e) msigdbr(species="Homo sapiens", category="H"))
EMT <- "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION"
sets <- list(pain_UP=up_g, pain_ALL=c(up_g,dn_g),
             EMT=unique(split(H$gene_symbol,H$gs_name)[[EMT]]))
cat("\n=== (2) ENRICHMENT (limma more-vs-less, fgsea), per compartment ===\n")
for (cc in c("sub_int","lining","vessel")) {
  idx <- comp==cc; grp <- factor(pain[idx], levels=c("less","more"))
  des <- model.matrix(~grp); fit <- eBayes(lmFit(logM[,idx], des))
  tt <- topTable(fit, coef=2, number=Inf, sort.by="none")
  ranks <- sort(setNames(tt$t, rownames(tt)), decreasing=TRUE)
  fg <- NULL
  invisible(capture.output(suppressWarnings(suppressMessages(
    fg <- fgsea(pathways=sets, stats=ranks, minSize=3, maxSize=1000, eps=0)))))
  cat(sprintf("  -- %s --\n", cc))
  print(fg[, c("pathway","NES","pval","padj")])
}

## ---- (3) patient-label permutation for sublining module score ----
cat("\n=== (3) PERMUTATION (sublining module score; shuffle 16/16 patient labels) ===\n")
ss <- df[df$comp=="sub_int",]
obs <- median(ss$score[ss$pain=="more"]) - median(ss$score[ss$pain=="less"])
pl <- ss$pain; B<-2000; pd<-numeric(B)
for (b in 1:B){ p<-sample(pl); pd[b]<-median(ss$score[p=="more"])-median(ss$score[p=="less"]) }
pp <- (1+sum(pd>=obs))/(1+B)
cat(sprintf("  sublining median diff (more-less)=%+.3f | perm one-sided p=%.4f | null mean=%.3f sd=%.3f\n",
            obs, pp, mean(pd), sd(pd)))

saveRDS(list(score_res=res, obs_sub=obs, perm_p=pp, df=df), file.path(OUT,"philpott_validation_results.rds"))
write.csv(df, file.path(OUT,"philpott_scores.csv"), row.names=FALSE)
cat("\nDONE. results saved.\n")
