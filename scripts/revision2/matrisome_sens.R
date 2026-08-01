suppressWarnings(try(compiler::enableJIT(0),silent=TRUE))
suppressPackageStartupMessages({library(readxl);library(msigdbr)})
set.seed(20260312)
DIR<-"./data/raw/GSE248454"
cnt<-suppressMessages(read_excel(file.path(DIR,"WTA_Q3.xlsx"),sheet="TargetCountMatrix"))
M<-as.matrix(cnt[,-1]);rownames(M)<-cnt[[1]]
seg<-suppressMessages(read_excel(file.path(DIR,"WTA_Q3.xlsx"),sheet="SegmentProperties"))
seg<-seg[match(colnames(M),seg$SegmentDisplayName),]
pain<-ifelse(seg$Group==1,"more","less");comp<-seg$ROI_Type
agev<-as.numeric(seg$Age);nucn<-as.numeric(seg$AOINucleiCount)
loq<-as.numeric(seg[["LOQ (Dev Commercial Human WTA)"]]);nf<-as.numeric(seg[["NormalizationFactor"]])
dr<-rowMeans(sweep(sweep(M,2,nf,"/"),2,loq,">="))
H<-tryCatch(msigdbr(species="Homo sapiens",collection="H"),error=function(e)msigdbr(species="Homo sapiens",category="H"))
EMT<-unique(split(H$gene_symbol,H$gs_name)[["HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION"]])
C2<-tryCatch(msigdbr(species="Homo sapiens",collection="C2",subcollection="CP"),
             error=function(e) msigdbr(species="Homo sapiens",category="C2"))
naba<-split(C2$gene_symbol,C2$gs_name); naba<-naba[grepl("^NABA_",names(naba))]
cat("NABA sets available:",paste(names(naba),collapse=", "),"\n\n")
core<-unique(naba[["NABA_CORE_MATRISOME"]]); assoc<-unique(naba[["NABA_MATRISOME_ASSOCIATED"]])
allm<-unique(c(core,assoc,unique(naba[["NABA_MATRISOME"]])))
tl<-function(Y,X){XtXi<-solve(crossprod(X));B<-Y%*%t(XtXi%*%t(X))
  r<-rowSums((Y-B%*%t(X))^2);k<-ncol(X);as.vector(B[,k]/sqrt((r/(ncol(Y)-ncol(X)))*XtXi[k,k]))}
Y<-log2(M[dr>=0.10,,drop=FALSE]+1);s<-comp=="sub_int";Ys<-Y[,s]
Z<-model.matrix(~droplevels(factor(agev[s]))+log2(nucn[s]+1));g<-as.numeric(pain[s]=="more")
Xf<-cbind(Z,g); t<-tl(Ys,Xf); names(t)<-rownames(Y)
iE<-intersect(EMT,rownames(Y))
cat(sprintf("EMT in matrix: %d | of these, NABA core matrisome: %d | matrisome-associated: %d | any matrisome: %d\n",
  length(iE),length(intersect(iE,core)),length(intersect(iE,assoc)),length(intersect(iE,allm))))
Hz<-Z%*%solve(crossprod(Z))%*%t(Z);F0<-Ys%*%t(Hz);R0<-Ys-F0
test<-function(idx,lab){
  if(length(idx)<10){cat(sprintf("  %-34s n=%d (too few)\n",lab,length(idx)));return(invisible())}
  obs<-mean(rank(t,na.last="keep")[idx],na.rm=TRUE)
  nl<-replicate(10000,{pm<-sample(ncol(Ys))
    mean(rank(tl(F0+R0[,pm],Xf),na.last="keep")[idx],na.rm=TRUE)})
  cat(sprintf("  %-34s n=%3d | rank=%.0f null=%.0f(sd %.0f) | p1=%.5f p2=%.5f\n",
    lab,length(idx),obs,mean(nl),sd(nl),(1+sum(nl>=obs))/10001,
    (1+sum(abs(nl-median(nl))>=abs(obs-median(nl))))/10001))}
cat("\n=== HIERARCHICAL SENSITIVITY (same patient-blocked Freedman-Lane permutation) ===\n")
test(which(rownames(Y)%in%iE),"full Hallmark EMT")
test(which(rownames(Y)%in%setdiff(iE,core)),"EMT minus NABA core matrisome")
test(which(rownames(Y)%in%setdiff(iE,allm)),"EMT minus ALL NABA matrisome")
test(which(rownames(Y)%in%intersect(iE,core)),"EMT ∩ core matrisome only")
cat("\n=== residual leading edge after removing ALL matrisome ===\n")
rest<-setdiff(iE,allm); tr<-sort(t[rest],decreasing=TRUE)
print(round(head(tr,20),2))
cat(sprintf("\n(of %d non-matrisome EMT genes, %d have positive t)\n",length(tr),sum(tr>0)))
cat("\n=== category overlap declared (fixing the ambiguous arithmetic) ===\n")
cat(sprintf("  EMT ∩ core: %d | EMT ∩ associated: %d | overlap core∩associated within EMT: %d\n",
  length(intersect(iE,core)),length(intersect(iE,assoc)),
  length(intersect(intersect(iE,core),intersect(iE,assoc)))))
