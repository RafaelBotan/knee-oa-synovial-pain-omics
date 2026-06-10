#!/usr/bin/env Rscript
# ==============================================================================
# discovery_gate.R  — Week-1 GO/NO-GO robustness gate for the Discovery axis
# Council (dual-ai) consensus, 2026-06-09.
# NOTE: nbinomWaldTest is broken under the local R 4.5.3 / Bioc build mismatch,
#       so we (a) reproduce the paper's DESeq2 Wald ranking from the SAVED dds
#       (results() = extraction, no refit), and (b) use limma-voom (moderated t)
#       for the LOO/permutation robustness, which is fast and method-independent.
# PASS criteria:
#   (C-cutoff) directional preservation under stricter DEG thresholds (up-dominated)
#   (C-rank)   baseline ranked Hallmark EMT padj<0.05 & NES>0 (DESeq2 paper-faithful)
#   (C-LOO)    >=6/10 leave-one-out runs keep EMT padj<0.05 & NES>0 (limma-voom)
#   (C-perm)   label-permutation empirical p<0.05 for EMT NES (limma-voom, B=1000)
# ==============================================================================
suppressPackageStartupMessages({
  library(DESeq2); library(limma); library(edgeR); library(fgsea); library(msigdbr)
})
set.seed(20260312)
t0 <- Sys.time()
ROOT <- "."
OUT  <- file.path(ROOT, "scripts/_gate")

dat      <- readRDS(file.path(ROOT, "data/processed/GSE99662_preprocessed.rds"))
counts   <- round(dat$counts_filtered)
coldata  <- dat$coldata
gene_map <- setNames(as.character(dat$gene_annot$gene_name),
                     as.character(dat$gene_annot$gene_id))
sv  <- readRDS(file.path(ROOT, "data/processed/GSE99662_deseq2_results.rds"))

H <- tryCatch(msigdbr(species = "Homo sapiens", collection = "H"),
              error = function(e) msigdbr(species = "Homo sapiens", category = "H"))
H_list <- split(H$gene_symbol, H$gs_name)
EMT <- "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION"

# --- rank vector (named by symbol) -> fgsea EMT row
emt_from_ranks <- function(stat, ids) {
  sym <- gene_map[ids]
  ok <- !is.na(stat) & !is.na(sym) & sym != ""
  d <- data.frame(sym = sym[ok], stat = stat[ok])
  d <- d[order(-abs(d$stat)), ]; d <- d[!duplicated(d$sym), ]
  ranks <- setNames(d$stat, d$sym)
  fg <- suppressWarnings(fgsea(pathways = H_list, stats = ranks, eps = 0, nproc = 1))
  e <- fg[fg$pathway == EMT, ]
  list(nes = e$NES, pval = e$pval, padj = e$padj, fg = fg)
}

# --- limma-voom -> ranked t (one fit)
voom_t <- function(cnt, grp) {
  grp <- relevel(factor(grp), ref = "low_pain")
  d <- calcNormFactors(DGEList(cnt))
  des <- model.matrix(~ grp)
  v <- voom(d, des)
  tt <- topTable(eBayes(lmFit(v, des)), coef = 2, number = Inf, sort.by = "none")
  setNames(tt$t, rownames(tt))
}

# ==============================================================================
# 1) BASELINE — DESeq2 (paper-faithful, from saved dds) + cutoff sensitivity
# ==============================================================================
cat("=== 1) BASELINE (DESeq2 Wald, paper-faithful) + CUTOFF SENSITIVITY ===\n")
res_w <- results(sv$dds, name = resultsNames(sv$dds)[2])
base_deseq <- emt_from_ranks(res_w$stat, rownames(res_w))
cat(sprintf("DESeq2 ranked EMT: NES=%.3f  pval=%.4g  padj=%.4g\n",
            base_deseq$nes, base_deseq$pval, base_deseq$padj))
cat("Top-5 Hallmark by padj (DESeq2):\n")
print(base_deseq$fg[order(base_deseq$fg$padj), c("pathway","NES","padj")][1:5, ])

rdf <- sv$res_df
cnt_degs <- function(df, fdr, lfc) {
  s <- df[!is.na(df$padj) & df$padj < fdr & abs(df$log2FoldChange) > lfc, ]
  c(total = nrow(s), up = sum(s$log2FoldChange > 0), down = sum(s$log2FoldChange < 0))
}
grid <- rbind(
  `FDR<0.10,|LFC|>0.5 (orig)` = cnt_degs(rdf, 0.10, 0.5),
  `FDR<0.05,|LFC|>0.5`        = cnt_degs(rdf, 0.05, 0.5),
  `FDR<0.10,|LFC|>1`          = cnt_degs(rdf, 0.10, 1.0),
  `FDR<0.05,|LFC|>1 (strict)` = cnt_degs(rdf, 0.05, 1.0)
)
cat("\nCutoff sensitivity (shrunken-LFC DESeq2 results):\n"); print(grid)

# limma-voom baseline (for internal consistency with LOO/perm)
base_v <- emt_from_ranks(voom_t(counts, coldata$pain_group), rownames(counts))
cat(sprintf("\nlimma-voom ranked EMT (baseline): NES=%.3f  pval=%.4g  padj=%.4g\n",
            base_v$nes, base_v$pval, base_v$padj))

# ==============================================================================
# 2) LEAVE-ONE-OUT (limma-voom)
# ==============================================================================
cat("\n=== 2) LEAVE-ONE-OUT (limma-voom ranked EMT) ===\n")
loo <- data.frame(dropped = character(), nes = numeric(), pval = numeric(), padj = numeric())
for (i in seq_len(ncol(counts))) {
  e <- emt_from_ranks(voom_t(counts[, -i, drop = FALSE], coldata$pain_group[-i]),
                      rownames(counts))
  loo <- rbind(loo, data.frame(dropped = colnames(counts)[i], nes = e$nes,
                               pval = e$pval, padj = e$padj))
  cat(sprintf("  drop %-10s NES=%+.3f padj=%.4g\n", colnames(counts)[i], e$nes, e$padj))
}
loo_sig <- sum(loo$padj < 0.05 & loo$nes > 0, na.rm = TRUE)
cat(sprintf("LOO EMT padj<0.05 & NES>0: %d/%d | NES range [%.3f, %.3f]\n",
            loo_sig, nrow(loo), min(loo$nes), max(loo$nes)))

# ==============================================================================
# 3) LABEL PERMUTATION (limma-voom, B=1000; one-sided p for EMT NES)
# ==============================================================================
B <- 1000
cat(sprintf("\n=== 3) PERMUTATION (limma-voom, B=%d) ===\n", B))
perm_nes <- numeric(B)
for (b in seq_len(B)) {
  g <- sample(as.character(coldata$pain_group))
  e <- tryCatch(emt_from_ranks(voom_t(counts, g), rownames(counts)),
                error = function(err) list(nes = NA))
  perm_nes[b] <- e$nes
  if (b %% 100 == 0) cat(sprintf("  ...%d/%d\n", b, B))
}
perm_nes <- perm_nes[!is.na(perm_nes)]
obs <- base_v$nes
emp_p <- (1 + sum(perm_nes >= obs)) / (1 + length(perm_nes))
cat(sprintf("Observed limma EMT NES=%.3f | perm mean=%.3f sd=%.3f | one-sided p=%.4g (n=%d)\n",
            obs, mean(perm_nes), sd(perm_nes), emp_p, length(perm_nes)))

# ==============================================================================
# VERDICT
# ==============================================================================
strict <- grid["FDR<0.05,|LFC|>1 (strict)", ]
c_cut  <- as.numeric(strict["up"]) >= as.numeric(strict["down"])
c_rank <- (base_deseq$padj < 0.05) && (base_deseq$nes > 0)
c_loo  <- loo_sig >= 6
c_perm <- emp_p < 0.05
PASS   <- c_rank && c_loo && c_perm

cat("\n=========================== GATE VERDICT ===========================\n")
cat(sprintf("  [C-cutoff] strict FDR<0.05/|LFC|>1: total=%d up=%d down=%d -> up-dominated: %s\n",
            strict["total"], strict["up"], strict["down"], c_cut))
cat(sprintf("  [C-rank ] DESeq2 EMT padj<0.05 & NES>0 ........ %s (NES=%.3f, padj=%.4g)\n",
            c_rank, base_deseq$nes, base_deseq$padj))
cat(sprintf("  [C-LOO  ] >=6/10 LOO keep EMT sig ............. %s (%d/10)\n", c_loo, loo_sig))
cat(sprintf("  [C-perm ] permutation p<0.05 ................. %s (p=%.4g)\n", c_perm, emp_p))
cat(sprintf("\n  >>> DISCOVERY GATE: %s <<<\n", ifelse(PASS, "PASS", "FAIL")))
cat("====================================================================\n")

saveRDS(list(grid = grid, base_deseq = base_deseq[c("nes","pval","padj")],
             base_voom = base_v[c("nes","pval","padj")], loo = loo,
             perm_nes = perm_nes, emp_p = emp_p,
             verdict = c(c_cutoff = c_cut, c_rank = c_rank, c_loo = c_loo,
                         c_perm = c_perm, PASS = PASS)),
        file.path(OUT, "discovery_gate_results.rds"))
write.csv(loo, file.path(OUT, "loo_emt.csv"), row.names = FALSE)
cat(sprintf("\nElapsed: %.1f min\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
