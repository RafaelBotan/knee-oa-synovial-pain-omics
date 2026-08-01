#!/usr/bin/env Rscript
# Fig 3B — Reviewer #2: "include a heatmap showing gene expression in the different
# conditions ... Are certain genes within the programme driving the reduction in pain-UP
# genes or are they lower across the board?"  Answers with a per-gene view + a per-gene
# effect table so the question is answered numerically, not just visually.
suppressPackageStartupMessages({library(ggplot2)})
ROOT <- "."; OUT <- "./revision2"
p <- file.path(ROOT,"data/processed/GSE89408_preprocessed.rds")
stopifnot(file.exists(p))
obj <- readRDS(p)
cat("class:", class(obj), "| names:", paste(names(obj), collapse=", "), "\n")
str(obj, max.level=1)

# locate expression matrix and group vector
cnts <- obj$counts_filtered
E <- log2(as.matrix(cnts) / rep(colSums(as.matrix(obj$counts))/1e6, each=nrow(cnts)) + 1)  # log2 CPM
rownames(E) <- rownames(cnts)
cat("expr matrix:", dim(E), "\n")
pd <- obj$pdata
grp <- NULL
for (cn in names(pd)) {
  v <- as.character(pd[[cn]])
  if (length(v)==ncol(E) && length(unique(v))<=4 &&
      any(grepl("normal|healthy|control", v, ignore.case=TRUE))) {
    grp <- v; cat("group column:", cn, "|", paste(names(table(v)),table(v),sep="=",collapse=" "), "\n"); break }
}
if (is.null(grp)) { cat("\ncandidate pdata columns:\n")
  for (cn in names(pd)) { v <- as.character(pd[[cn]])
    if (length(unique(v))<=5) cat("  ", cn, ":", paste(unique(v), collapse=" | "), "\n") } }
stopifnot(!is.null(E), !is.null(grp))

up <- read.csv(file.path(ROOT,"results/tables/GSE99662_pain_up.csv"))
alias <- c(PPAP2B="PLPP3",PPAP2A="PLPP1",FAM65C="RIPOR3",KIAA1644="SHISAL1",FAM198A="GASK1A")
g0 <- na.omit(up$gene_symbol); g0 <- unique(ifelse(g0 %in% names(alias), alias[g0], g0))
gs <- intersect(g0, rownames(E)); cat(sprintf("pain-UP genes present: %d/%d\n", length(gs), length(g0)))

isOA <- grepl("OA|osteo", grp, ignore.case=TRUE) & !grepl("normal|healthy|control", grp, ignore.case=TRUE)
cat(sprintf("OA n=%d | non-OA n=%d\n", sum(isOA), sum(!isOA)))

X <- E[gs, , drop=FALSE]
lfc <- rowMeans(X[, isOA, drop=FALSE]) - rowMeans(X[, !isOA, drop=FALSE])
pv  <- apply(X, 1, function(v) tryCatch(t.test(v[isOA], v[!isOA])$p.value, error=function(e) NA))
tab <- data.frame(gene=gs, log2FC_OA_vs_healthy=round(lfc,3), p=signif(pv,3),
                  fdr=signif(p.adjust(pv,"BH"),3))
tab <- tab[order(tab$log2FC_OA_vs_healthy), ]
write.csv(tab, file.path(OUT,"Fig3B_per_gene_OA_vs_healthy.csv"), row.names=FALSE)
cat("\n=== ANSWER TO REVIEWER #2: is the reduction driven by particular genes? ===\n")
cat(sprintf("genes lower in OA: %d/%d (%.0f%%) | genes higher in OA: %d\n",
            sum(lfc<0), length(lfc), 100*mean(lfc<0), sum(lfc>0)))
cat(sprintf("median log2FC = %+.3f | IQR [%+.3f, %+.3f] | range [%+.3f, %+.3f]\n",
            median(lfc), quantile(lfc,.25), quantile(lfc,.75), min(lfc), max(lfc)))
cat(sprintf("individually significant at FDR<0.05: %d (%d down, %d up)\n",
            sum(tab$fdr<0.05, na.rm=TRUE), sum(tab$fdr<0.05 & tab$log2FC<0, na.rm=TRUE),
            sum(tab$fdr<0.05 & tab$log2FC>0, na.rm=TRUE)))
cat("\ntop 8 most reduced:\n"); print(head(tab,8), row.names=FALSE)
cat("\ntop 5 increased:\n"); print(tail(tab,5), row.names=FALSE)

suppressPackageStartupMessages(library(patchwork))
Z <- t(scale(t(X)))
ordg <- names(sort(lfc))
long <- expand.grid(gene=factor(ordg, levels=ordg), samp=colnames(Z), KEEP.OUT.ATTRS=FALSE)
long$z <- as.vector(Z[ordg, ]); long$grp <- ifelse(isOA,"OA","Healthy")[match(long$samp, colnames(Z))]
ordr <- colnames(Z)[order(long$grp[match(colnames(Z), long$samp)], colMeans(Z[ordg,]))]
long$samp <- factor(long$samp, levels=ordr)
hm <- ggplot(long, aes(samp, gene, fill=pmax(pmin(z,2),-2))) + geom_tile() +
  facet_grid(~ grp, scales="free_x", space="free_x") +
  scale_fill_gradient2(low="#1b6ca8", mid="white", high="#c0392b", midpoint=0,
                       name="z-score", limits=c(-2,2)) +
  labs(x="Sample", y=NULL) +
  theme_bw(base_size=8) +
  theme(axis.text.x=element_blank(), axis.ticks.x=element_blank(),
        panel.grid=element_blank(), axis.text.y=element_text(size=5.8),
        axis.title.x=element_text(size=7),
        strip.background=element_rect(fill="grey94", colour="grey70"),
        strip.text=element_text(size=7),
        legend.key.width=unit(.35,"lines"), legend.key.height=unit(.55,"lines"),
        legend.title=element_text(size=6.6), legend.text=element_text(size=6),
        plot.margin=margin(2,2,4,6))

# side strip: the per-gene difference itself, which is what the reviewer's question is about
bars <- data.frame(gene=factor(ordg, levels=ordg), lfc=lfc[ordg],
                   fdr=tab$fdr[match(ordg, tab$gene)])
bars$sig <- ifelse(!is.na(bars$fdr) & bars$fdr < 0.05, "FDR < 0.05", "ns")
st <- ggplot(bars, aes(lfc, gene, fill=sig)) +
  geom_vline(xintercept=0, colour="grey45", linewidth=.3) +
  geom_col(width=.75) +
  scale_fill_manual(values=c(`FDR < 0.05`="#c0392b", ns="grey72"), name=NULL) +
  scale_x_continuous(breaks=c(-1,0,1)) +
  labs(x=expression(paste(log[2], " OA - healthy")), y=NULL) +
  theme_bw(base_size=8) +
  theme(axis.text.y=element_blank(), axis.ticks.y=element_blank(),
        panel.grid.minor=element_blank(), panel.grid.major.y=element_blank(),
        axis.title.x=element_text(size=7), axis.text.x=element_text(size=6.4),
        legend.position="bottom", legend.key.height=unit(.4,"lines"),
        legend.text=element_text(size=6.2), legend.margin=margin(0,0,0,0),
        plot.margin=margin(2,6,4,0))

# the title lives on the composed panel so it can use the full panel width
g <- (hm + st + plot_layout(widths=c(1, .42))) +
  plot_annotation(
    title = "B   Per-gene expression, OA vs healthy synovium (GSE89408)",
    subtitle = sprintf(paste0("Genes ordered by the OA-minus-healthy difference. The reduction is ",
                              "neither driven by a few\ngenes nor present across the board: %d of ",
                              "%d genes are lower in OA and %d higher,\nmedian %+.2f log2 units."),
                       sum(lfc<0), length(lfc), sum(lfc>0), median(lfc)),
    theme = theme(plot.title = element_text(face="bold", size=10),
                  plot.subtitle = element_text(size=6.8, colour="grey30"),
                  plot.margin = margin(6,2,0,6)))
ggsave(file.path(OUT,"Fig3_pB.png"), g, width=4.50, height=4.20, dpi=300)
cat("\nsaved Fig3_pB.png (", round(4.5*300), "x", round(4.2*300), "px )\n")
