suppressWarnings(try(compiler::enableJIT(0), silent=TRUE))
suppressPackageStartupMessages({library(readxl); library(msigdbr)})
set.seed(20260312)
DIR<-"./data/raw/GSE248454"
cnt<-suppressMessages(read_excel(file.path(DIR,"WTA_Q3.xlsx"),sheet="TargetCountMatrix"))
M<-as.matrix(cnt[,-1]); rownames(M)<-cnt[[1]]
seg<-suppressMessages(read_excel(file.path(DIR,"WTA_Q3.xlsx"),sheet="SegmentProperties"))
seg<-seg[match(colnames(M),seg$SegmentDisplayName),]
pain<-ifelse(seg$Group==1,"more","less"); comp<-seg$ROI_Type
agev<-as.numeric(seg$Age); nucn<-as.numeric(seg$AOINucleiCount)
loq<-as.numeric(seg[["LOQ (Dev Commercial Human WTA)"]]); nf<-as.numeric(seg[["NormalizationFactor"]])
dr<-rowMeans(sweep(sweep(M,2,nf,"/"),2,loq,">="))
H<-tryCatch(msigdbr(species="Homo sapiens",collection="H"),error=function(e)msigdbr(species="Homo sapiens",category="H"))
HL<-lapply(split(H$gene_symbol,H$gs_name),unique)
EMT<-HL[["HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION"]]
tl<-function(Y,X){XtXi<-solve(crossprod(X));B<-Y%*%t(XtXi%*%t(X))
  r<-rowSums((Y-B%*%t(X))^2);k<-ncol(X);as.vector(B[,k]/sqrt((r/(ncol(Y)-ncol(X)))*XtXi[k,k]))}
Y<-log2(M[dr>=0.10,,drop=FALSE]+1); s<-comp=="sub_int"
Z<-model.matrix(~droplevels(factor(agev[s]))+log2(nucn[s]+1)); g<-as.numeric(pain[s]=="more")
t<-tl(Y[,s],cbind(Z,g)); names(t)<-rownames(Y)
iE<-intersect(EMT,rownames(Y)); te<-sort(t[iE],decreasing=TRUE)
le<-names(te)[te>0]
cat(sprintf("EMT genes tested: %d | with positive t (more-pain direction): %d\n",length(te),length(le)))
cat("\n=== TOP 25 LEADING-EDGE GENES (adjusted model, sublining) ===\n")
print(round(head(te,25),2))
# categorise
coll<-list(
 ECM_structural=c("COL1A1","COL1A2","COL3A1","COL5A1","COL5A2","COL6A2","COL6A3","COL4A1","COL4A2","COL7A1","COL8A2","COL11A1","COL12A1","COL16A1","FN1","FBN1","FBN2","ELN","LUM","DCN","VCAN","POSTN","SPARC","LAMA1","LAMA2","LAMA3","LAMC1","LAMC2","THBS1","THBS2","TNC","EMILIN1","FBLN1","FBLN2","FBLN5","MGP","MFAP5","LOX","LOXL1","LOXL2","PCOLCE","SERPINE1","TIMP1","TIMP3","MMP1","MMP2","MMP3","MMP14"),
 TGFb_signalling=c("TGFB1","TGFBI","TGFBR3","INHBA","BMP1","LTBP1","LTBP2","SMAD3","JUNB","ID2","SERPINE1","THBS1","CTGF","CCN2","SPP1"),
 Epithelial=c("CDH1","EPCAM","KRT7","KRT8","KRT18","KRT19","DSP","OCLN","CLDN3","CLDN4","CLDN7","ESRP1","GRHL2","MUC1"))
cat("\n=== WHAT IS ACTUALLY DRIVING IT? (positive-t EMT genes by category) ===\n")
for (nm in names(coll)) {
  inset<-intersect(coll[[nm]], iE); pos<-intersect(coll[[nm]], le)
  cat(sprintf("  %-16s present in EMT set: %2d | with positive t: %2d (%s)\n",
              nm, length(inset), length(pos),
              if(length(pos)) paste(head(pos,10),collapse=",") else "-"))
}
oth<-setdiff(le, unlist(coll))
cat(sprintf("  %-16s %d genes\n","unclassified:",length(oth)))
# do epithelial markers move at all?
ep<-intersect(coll$Epithelial, rownames(Y))
cat(sprintf("\nEpithelial markers measurable in the filtered matrix: %d %s\n", length(ep), paste(ep,collapse=",")))
if(length(ep)) { cat("  their t in sublining more-vs-less:\n"); print(round(t[ep],2)) }
# re-test excluding all ECM structural genes
noecm<-setdiff(iE, coll$ECM_structural)
cat(sprintf("\n=== SENSITIVITY: EMT set WITHOUT ECM-structural genes (%d -> %d genes) ===\n",length(iE),length(noecm)))
idx<-which(rownames(Y)%in%noecm); Ys<-Y[,s]
obs<-mean(rank(t,na.last="keep")[idx],na.rm=TRUE)
Hz<-Z%*%solve(crossprod(Z))%*%t(Z); F0<-Ys%*%t(Hz); R0<-Ys-F0
nl<-replicate(10000,{pm<-sample(ncol(Ys))
  mean(rank(tl(F0+R0[,pm],cbind(Z,g)),na.last="keep")[idx],na.rm=TRUE)})
cat(sprintf("  mean-rank=%.0f | null %.0f (sd %.0f) | one-sided p=%.5f | two-sided p=%.5f\n",
  obs,mean(nl),sd(nl),(1+sum(nl>=obs))/10001,(1+sum(abs(nl-median(nl))>=abs(obs-median(nl))))/10001))
