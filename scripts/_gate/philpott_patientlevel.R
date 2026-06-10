#!/usr/bin/env Rscript
# Patient-level, correlation-aware re-test (council gates). Each patient has exactly ONE ROI per
# compartment -> per-compartment 16-more vs 16-less IS patient-level (no pseudoreplication).
# Use CAMERA (inter-gene-correlation-aware; no BiocParallel) + pure-R patient-label permutation
# of EMT mean-rank. Negative-control gene sets to test specificity. NO fgsea (BiocParallel corrupt).
suppressWarnings(try(compiler::enableJIT(0), silent=TRUE))
suppressPackageStartupMessages({library(readxl); library(limma); library(msigdbr)})
set.seed(20260312)
DIR  <- "./data/raw/GSE248454"
ROOT <- "."; OUT <- file.path(ROOT,"scripts/_gate")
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

up <- read.csv(file.path(ROOT,"results/tables/GSE99662_pain_up.csv"))
dn <- read.csv(file.path(ROOT,"results/tables/GSE99662_pain_down.csv"))
alias<-c(PPAP2B="PLPP3",PPAP2A="PLPP1",FAM65C="RIPOR3",KIAA1644="SHISAL1",FAM198A="GASK1A")
rmap<-function(g){g<-ifelse(g%in%names(alias),alias[g],g);unique(g[g%in%rownames(M)])}
up_g<-rmap(na.omit(up$gene_symbol)); dn_g<-rmap(na.omit(dn$gene_symbol))
H<-tryCatch(msigdbr(species="Homo sapiens",collection="H"),error=function(e)msigdbr(species="Homo sapiens",category="H"))
Hl<-split(H$gene_symbol,H$gs_name)
sets<-list(EMT=intersect(Hl[["HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION"]],rownames(M)),
           pain_UP=up_g, pain_ALL=c(up_g,dn_g),
           NEG_spermatogenesis=intersect(Hl[["HALLMARK_SPERMATOGENESIS"]],rownames(M)),
           NEG_pancreas_beta=intersect(Hl[["HALLMARK_PANCREAS_BETA_CELLS"]],rownames(M)))

cat("=== CAMERA (correlation-aware) more-vs-less pain, per compartment (16 vs 16 patients) ===\n")
for (cc in c("sub_int","vessel","lining")) {
  idx<-comp==cc; grp<-factor(pain[idx],levels=c("less","more")); des<-model.matrix(~grp)
  index<-lapply(sets, function(s) which(rownames(logM) %in% s))
  cam<-camera(logM[,idx], index, des, contrast=2, inter.gene.cor=NA)
  cam<-cam[match(names(sets), rownames(cam)),]
  cat(sprintf("\n-- %s --\n", cc))
  print(data.frame(set=rownames(cam), NGenes=cam$NGenes, Direction=cam$Direction,
                   PValue=signif(cam$PValue,3), FDR=signif(cam$FDR,3)))
}

cat("\n=== Patient-label permutation of EMT mean-rank (pure R), per compartment ===\n")
emt<-sets$EMT
meanrank<-function(mat,g){ # Welch-t per gene then mean rank of EMT genes
  A<-g=="more";B<-g=="less";nA<-sum(A);nB<-sum(B)
  mA<-rowMeans(mat[,A,drop=FALSE]);mB<-rowMeans(mat[,B,drop=FALSE])
  vA<-rowSums((mat[,A,drop=FALSE]-mA)^2)/(nA-1);vB<-rowSums((mat[,B,drop=FALSE]-mB)^2)/(nB-1)
  t<-(mA-mB)/sqrt(vA/nA+vB/nB);t[!is.finite(t)]<-0
  mean(rank(t)[rownames(mat)%in%emt])
}
for (cc in c("sub_int","vessel")) {
  idx<-comp==cc; mat<-logM[,idx]; g<-pain[idx]
  obs<-meanrank(mat,g); B<-2000; pn<-numeric(B)
  for (b in 1:B) pn[b]<-meanrank(mat,sample(g))
  p<-(1+sum(pn>=obs))/(1+B)
  cat(sprintf("  %-8s EMT obs mean-rank=%.0f | null=%.0f(sd %.0f) | one-sided perm p=%.4f\n",
              cc,obs,mean(pn),sd(pn),p))
}
cat("\nDONE.\n")
