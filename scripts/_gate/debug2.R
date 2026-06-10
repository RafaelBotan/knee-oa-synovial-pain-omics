suppressPackageStartupMessages({library(DESeq2); library(limma); library(edgeR)})
ROOT <- "."
# (1) saved dds -> results() without re-running Wald
sv <- readRDS(file.path(ROOT,"data/processed/GSE99662_deseq2_results.rds"))
cat("saved RDS names:", paste(names(sv), collapse=", "), "\n")
dds <- sv$dds
cat("class(dds):", class(dds), "| resultsNames:", paste(resultsNames(dds), collapse=" | "), "\n")
res <- results(dds, name=resultsNames(dds)[2])
cat("results() OK | has stat:", "stat" %in% colnames(as.data.frame(res)),
    "| n non-NA stat:", sum(!is.na(res$stat)), "\n")
cat("top by stat:\n"); print(head(as.data.frame(res)[order(-abs(res$stat)),c("log2FoldChange","stat","pvalue")],3))

# (2) limma-voom on raw counts
dat <- readRDS(file.path(ROOT,"data/processed/GSE99662_preprocessed.rds"))
counts <- round(dat$counts_filtered); coldata <- dat$coldata
grp <- relevel(factor(coldata$pain_group), ref="low_pain")
d <- DGEList(counts); d <- calcNormFactors(d)
des <- model.matrix(~grp)
v <- voom(d, des); fit <- eBayes(lmFit(v, des))
tt <- topTable(fit, coef=2, number=Inf, sort.by="none")
cat("limma-voom OK | n genes:", nrow(tt), "| t col present:", "t" %in% colnames(tt), "\n")
cat("range t:", paste(round(range(tt$t),2),collapse=" .. "), "\n")
