#!/usr/bin/env Rscript
# Every factual claim in the three figure legends, checked against the source data.
# This is the check the conselheira was asked for and could not complete (helper timed out);
# it is deterministic, so it is a real substitute for the numeric claims, though not for
# "does the rendered image look right", which was verified by eye.
ok <- 0; bad <- character()
chk <- function(label, got, want, tol = 0) {
  pass <- if (is.character(want)) identical(as.character(got), want) else abs(got - want) <= tol
  cat(sprintf("  [%s] %-62s got %-12s want %s\n", if (pass) "ok" else "FAIL", label,
              format(got), format(want)))
  if (pass) ok <<- ok + 1 else bad <<- c(bad, label)
}

cat("FIGURE 1\n")
o <- readRDS("data/processed/GSE99662_preprocessed.rds")
chk("legend: 'high vs low pain, n = 10'", nrow(o$coldata), 10)
d <- read.csv("results/tables/GSE99662_deseq2_all_results.csv")
d <- d[!is.na(d$padj) & !is.na(d$log2FoldChange), ]
deg <- d[d$padj < 0.10 & abs(d$log2FoldChange) > 0.5, ]
chk("legend: 'all 38 DEGs'", nrow(deg), 38)
chk("panel A subtitle: '35 up'", sum(deg$log2FoldChange > 0), 35)
chk("panel A subtitle: '3 down'", sum(deg$log2FoldChange < 0), 3)
en <- read.csv("revision2/enrichment_Hallmark_preranked_REGENERATED.csv")
chk("legend: 'EMT the only one of the 50 sets at FDR < 0.05'", sum(en$padj < 0.05), 1)
chk("legend: that one set is EMT", grepl("EPITHELIAL", en$pathway[which.min(en$padj)]), TRUE)
chk("legend: 50 Hallmark sets tested", nrow(en), 50)
chk("panel C subtitle: 'NES = 1.885'", round(en$NES[which.min(en$padj)], 3), 1.885, 5e-4)
chk("panel C subtitle: 'padj = 0.0022'", round(en$padj[which.min(en$padj)], 4), 0.0022, 5e-5)

cat("\nFIGURE 2\n")
f <- read.csv("revision2/final_four_models.csv")
chk("legend: two hypotheses tested", length(unique(f$set)), 2)
chk("legend: three compartments", length(unique(f$comp)), 3)
chk("legend: two detection universes", length(unique(f$thr)), 2)
adj <- f[f$model == "both", ]
# The pre-specified family is the SIX targeted tests (2 hypotheses x 3 compartments) WITHIN
# each detection universe, per the Table 2 caption -- not the 12 pooled across both.
chk("legend: family of six per detection universe", nrow(adj[adj$thr == 0.05, ]), 6)
holm <- unlist(lapply(split(adj, adj$thr), function(x) p.adjust(x$p1, "holm")))
chk("legend: 'two tests survive Holm'", sum(holm < 0.05), 2)
h05 <- p.adjust(adj$p1[adj$thr == 0.05], "holm")
h10 <- p.adjust(adj$p1[adj$thr == 0.10], "holm")
chk("panel C label 'Holm = 0.010' (>=5%)",  round(min(h05), 3), 0.010, 5e-4)
chk("panel C label 'Holm = 0.005' (>=10%)", round(min(h10), 3), 0.005, 5e-4)
chk("Table 2 row: Holm 0.0102 at >=5%",  round(min(h05), 4), 0.0102, 5e-5)
chk("Table 2 row: Holm 0.0054 at >=10%", round(min(h10), 4), 0.0054, 5e-5)
cm <- read.csv("revision2/camera_hallmark_family.csv")
# NB: this can only show WHICH sets CAMERA was run on. It cannot show that anything was
# pre-specified, and the manuscript's Analysis-plan status section declares the revision plan
# post hoc, so the legend must say "computed for", never "pre-specified for".
chk("legend: 'CAMERA computed for the Hallmark family only' (sets are all Hallmark)",
    all(grepl("^HALLMARK_", unique(cm$set))), TRUE)
leg <- paste(readLines("revision2/_audit5_legends.md", warn = FALSE), collapse = " ")
chk("legend does NOT claim pre-specification (contradicts post-hoc declaration)",
    !grepl("pre-specified", leg), TRUE)
chk("legend flags the dashed line as NOMINAL, not the inferential threshold",
    grepl("nominal", leg, ignore.case = TRUE), TRUE)

cat("\nFIGURE 3\n")
r <- readRDS("data/processed/GSE89408_dissociation_results.rds")
fg <- as.data.frame(r$fgsea); pu <- fg[fg$pathway == "pain_UP", ]
chk("legend: 'NES = -1.65'", round(pu$NES, 2), -1.65, 1e-9)
chk("legend: 'padj = 0.039'", round(pu$padj, 3), 0.039, 1e-9)
t3 <- read.csv("revision2/Fig3B_per_gene_OA_vs_healthy.csv")
chk("legend: '30 programme genes measurable'", nrow(t3), 30)
chk("legend: '16 of 30 lower in OA'", sum(t3$log2FC_OA_vs_healthy < 0), 16)
chk("legend: '14 higher'", sum(t3$log2FC_OA_vs_healthy > 0), 14)
chk("legend: 'median difference -0.04'", round(median(t3$log2FC_OA_vs_healthy), 2), -0.04, 1e-9)
sig <- t3[t3$fdr < 0.05, ]
chk("legend: 'four genes significant at FDR < 0.05'", nrow(sig), 4)
chk("legend: '...in both directions' (down)", sum(sig$log2FC_OA_vs_healthy < 0), 2)
chk("legend: '...in both directions' (up)", sum(sig$log2FC_OA_vs_healthy > 0), 2)
sc <- read.csv("results/tables/GSE283079_continuous_scores.csv")
chk("panel C: 'n = 36' OA regions", sum(sc$disease_group == "OA"), 36)
cr <- read.csv("results/tables/GSE283079_correlation_results.csv")
ci <- cr[cr$comparison == "pain_UP ~ inflammatory", ]
chk("panel C: 'rho = -0.56'", round(ci$rho, 2), -0.56, 1e-9)
chk("legend: correlation is inverse", ci$rho < 0, TRUE)

cat(sprintf("\n=== %d/%d legend claims verified against source data ===\n", ok, ok + length(bad)))
if (length(bad)) { cat("FAILED:\n"); cat(paste0("  - ", bad, collapse = "\n"), "\n"); quit(status = 1) }
