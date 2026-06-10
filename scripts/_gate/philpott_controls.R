suppressWarnings(try(compiler::enableJIT(0), silent=TRUE))
suppressPackageStartupMessages({library(readxl); library(limma); library(fgsea); library(msigdbr); library(ggplot2)})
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
H<-tryCatch(msigdbr(species="Homo sapiens",collection="H"),error=function(e)msigdbr(species="Homo sapiens",category="H"))
Hl<-split(H$gene_symbol,H$gs_name)

cat("=== FULL HALLMARK scan: more-vs-less pain per compartment (specificity check) ===\n")
for (cc in c("sub_int","vessel","lining")) {
  idx<-comp==cc; grp<-factor(pain[idx],levels=c("less","more"))
  fit<-eBayes(lmFit(logM[,idx], model.matrix(~grp)))
  tt<-topTable(fit,coef=2,number=Inf,sort.by="none")
  ranks<-sort(setNames(tt$t,rownames(tt)),decreasing=TRUE)
  fg<-NULL; invisible(capture.output(suppressWarnings(suppressMessages(
    fg<-fgsea(pathways=Hl,stats=ranks,minSize=10,maxSize=1000,eps=0)))))
  fg<-fg[order(fg$padj),]
  emt_rank<-which(fg$pathway=="HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION")
  cat(sprintf("\n-- %s -- significant Hallmark padj<0.05: %d/50 | padj<0.01: %d | EMT rank=%d/50\n",
              cc, sum(fg$padj<0.05), sum(fg$padj<0.01), emt_rank))
  cat("  top 8:\n"); print(fg[1:8, c("pathway","NES","padj")])
}

# ---- figure: module score by compartment x pain ----
res <- readRDS(file.path(OUT,"philpott_validation_results.rds")); df<-res$df
df$comp<-factor(df$comp, levels=c("lining","sub_int","vessel"),
                labels=c("Lining","Sublining","Vessel"))
df$pain<-factor(df$pain, levels=c("less","more"), labels=c("Less pain","More pain"))
p<-ggplot(df, aes(comp, score, fill=pain))+
  geom_boxplot(outlier.shape=NA, alpha=.7, position=position_dodge(.8))+
  geom_point(position=position_jitterdodge(jitter.width=.12,dodge.width=.8), size=1.3, alpha=.6,
             aes(color=pain), show.legend=FALSE)+
  scale_fill_manual(values=c("Less pain"="#4393C3","More pain"="#B2182B"))+
  scale_color_manual(values=c("Less pain"="#2166AC","More pain"="#7A0E1E"))+
  labs(title="GSE99662 pain-UP program in independent Philpott cohort (GSE248454)",
       subtitle="GeoMx WTA, 16 more-pain vs 16 less-pain; module score by synovial compartment",
       x=NULL, y="Pain-UP module score (mean z)", fill=NULL)+
  theme_classic(base_size=12)+theme(plot.title=element_text(face="bold",size=11))
ggsave(file.path(OUT,"philpott_module_score.png"), p, width=7.5, height=5, dpi=200)
cat("\nFigure saved: philpott_module_score.png\n")
