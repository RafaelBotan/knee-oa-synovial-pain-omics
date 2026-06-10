suppressPackageStartupMessages({library(fgsea); library(msigdbr)})
set.seed(20260312)
ROOT <- "."
sv <- readRDS(file.path(ROOT,"data/processed/GSE99662_deseq2_results.rds"))
H <- tryCatch(msigdbr(species="Homo sapiens", collection="H"),
              error=function(e) msigdbr(species="Homo sapiens", category="H"))
H_list <- split(H$gene_symbol, H$gs_name)
EMT <- "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION"

run <- function(ranks, label) {
  ranks <- sort(ranks, decreasing=TRUE)
  fg <- suppressWarnings(suppressMessages(fgsea(pathways=H_list, stats=ranks, minSize=15, maxSize=500)))
  fg <- fg[order(fg$padj), ]
  cat(sprintf("\n[%s] n sig padj<0.05: %d | padj<0.10: %d\n", label,
              sum(fg$padj<0.05,na.rm=TRUE), sum(fg$padj<0.10,na.rm=TRUE)))
  e <- fg[fg$pathway==EMT, ]
  cat(sprintf("  EMT: NES=%.3f padj=%.4g | EMT rank by padj = %d/%d\n",
              e$NES, e$padj, which(fg$pathway==EMT), nrow(fg)))
  cat("  Top-6:\n"); print(fg[1:6, c("pathway","NES","padj")])
  invisible(fg)
}

# (A) Original paper metric: shrunken LFC / lfcSE
rdf <- sv$res_df
rdf <- rdf[!is.na(rdf$gene_symbol) & !is.na(rdf$log2FoldChange), ]
rdf$rm <- rdf$log2FoldChange / rdf$lfcSE; rdf$rm[is.na(rdf$rm)] <- 0
rdf <- rdf[order(-abs(rdf$rm)), ]; rdf <- rdf[!duplicated(rdf$gene_symbol), ]
run(setNames(rdf$rm, rdf$gene_symbol), "A: shrunken LFC/SE (paper's 03b code)")

# (B) True Wald stat from saved dds
res_w <- as.data.frame(DESeq2::results(sv$dds, name=DESeq2::resultsNames(sv$dds)[2]))
res_w$sym <- setNames(as.character(readRDS(file.path(ROOT,"data/processed/GSE99662_preprocessed.rds"))$gene_annot$gene_name),
                      as.character(readRDS(file.path(ROOT,"data/processed/GSE99662_preprocessed.rds"))$gene_annot$gene_id))[rownames(res_w)]
res_w <- res_w[!is.na(res_w$stat)&!is.na(res_w$sym)&res_w$sym!="", ]
res_w <- res_w[order(-abs(res_w$stat)), ]; res_w <- res_w[!duplicated(res_w$sym), ]
run(setNames(res_w$stat, res_w$sym), "B: true Wald stat (Methods says this)")
