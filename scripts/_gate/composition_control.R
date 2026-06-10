#!/usr/bin/env Rscript
# Composition control for the Philpott EMT-pain validation (council gate).
# Tests whether EMT enrichment in more-pain survives adjustment for (a) fibroblast IDENTITY
# content (markers NOT in the EMT Hallmark set -> no collinearity-by-construction) and
# (b) ROI cellularity (AOINucleiCount). CAMERA (correlation-aware), per compartment.
suppressWarnings(try(compiler::enableJIT(0), silent=TRUE))
suppressPackageStartupMessages({library(readxl); library(limma); library(msigdbr)})
DIR  <- "./data/raw/GSE248454"
cnt <- suppressMessages(read_excel(file.path(DIR,"WTA_Q3.xlsx"), sheet="TargetCountMatrix"))
genes<-cnt[[1]]; M<-as.matrix(cnt[,-1]); rownames(M)<-genes
seg <- suppressMessages(read_excel(file.path(DIR,"WTA_Q3.xlsx"), sheet="SegmentProperties"))
seg <- seg[match(colnames(M), seg$SegmentDisplayName),]
con<-gzfile(file.path(DIR,"series_GPL30173.txt.gz"),"rt"); L<-readLines(con); close(con)
ch<-L[startsWith(L,"!Sample_characteristics_ch1")]
ps<-gsub('"','',strsplit(sub("^!Sample_characteristics_ch1\\t","",ch[grep("treatment",ch)]),"\t")[[1]])
ps<-ifelse(grepl("more",ps),"more","less"); ord<-order(as.integer(seg$ROILabel))
pain<-character(nrow(seg)); pain[ord]<-ps; comp<-seg$ROI_Type
logM<-log2(M+1)
H<-tryCatch(msigdbr(species="Homo sapiens",collection="H"),error=function(e)msigdbr(species="Homo sapiens",category="H"))
EMTg<-intersect(split(H$gene_symbol,H$gs_name)[["HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION"]], rownames(M))

# fibroblast IDENTITY markers, excluding any that are in the EMT set (avoid built-in collinearity)
fibcand <- c("PDGFRA","PDGFRB","THY1","CD34","DPT","PI16","PRRX1","CDH11","COL15A1","FBLN1")
fib <- setdiff(intersect(fibcand, rownames(M)), EMTg)
cat("fibroblast-identity markers used (non-EMT):", paste(fib,collapse=", "), "\n")
zrows <- function(g) colMeans(t(scale(t(logM[g,,drop=FALSE]))), na.rm=TRUE)
fib_score <- zrows(fib)
nuclei <- suppressWarnings(as.numeric(seg$AOINucleiCount)); log_nuc <- log2(nuclei+1)
cat("fib_score ~ EMT-pain collinearity check: cor(fib_score, EMT module score) =",
    round(cor(fib_score, zrows(EMTg)),2), "\n\n")

# our discovery signature too (alias-remapped)
ROOT<-"."
up<-read.csv(file.path(ROOT,"results/tables/GSE99662_pain_up.csv"))
alias<-c(PPAP2B="PLPP3",PPAP2A="PLPP1",FAM65C="RIPOR3",KIAA1644="SHISAL1",FAM198A="GASK1A")
upg<-na.omit(up$gene_symbol); upg<-ifelse(upg%in%names(alias),alias[upg],upg); upg<-unique(upg[upg%in%rownames(M)])
idx <- list(EMT=which(rownames(logM)%in%EMTg), pain_UP=which(rownames(logM)%in%upg))
for (cc in c("sub_int","vessel","lining")) {
  s <- comp==cc; grp <- factor(pain[s], levels=c("less","more"))
  d0 <- model.matrix(~grp)
  c0 <- camera(logM[,s], idx, d0, contrast=ncol(d0), inter.gene.cor=NA)
  d1 <- model.matrix(~ fib_score[s] + log_nuc[s] + grp)
  c1 <- camera(logM[,s], idx, d1, contrast=ncol(d1), inter.gene.cor=NA)
  c0<-c0[c("EMT","pain_UP"),]; c1<-c1[c("EMT","pain_UP"),]
  cat(sprintf("-- %s --\n", cc))
  for (g in c("EMT","pain_UP"))
    cat(sprintf("    %-8s unadjusted p=%.4g (%s) | adj(fib+nuclei) p=%.4g (%s)\n",
                g, c0[g,"PValue"], c0[g,"Direction"], c1[g,"PValue"], c1[g,"Direction"]))
}
cat("\nInterpretation: if adjusted p stays small & Direction=Up, the EMT-pain signal is NOT\n",
    "explained by fibroblast content / cellularity differences between more- and less-pain ROIs.\n")
