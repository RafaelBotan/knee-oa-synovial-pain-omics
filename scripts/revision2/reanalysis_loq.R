#!/usr/bin/env Rscript
# =============================================================================
# REANALYSIS FOR PLOS ONE REVISION 2 (PONE-D-26-14483R1)
# Addresses Reviewer #1: (i) LOQ/detection filtering of the 18,695 WTA targets;
# (ii) one declared multiplicity strategy; (iii) composition adjustment reported
# as sensitivity only, with effect size + CI instead of "p=0.97 => no confounding".
#
# THE ENTIRE PROTOCOL BELOW IS POST HOC. It was specified after the results of the
# previous round were known. Nothing here is pre-specified and it is reported as such.
#
# Run with R-4.5.3 (R-4.5.2 install on this machine is corrupt).
# =============================================================================
suppressWarnings(try(compiler::enableJIT(0), silent = TRUE))
suppressPackageStartupMessages({library(readxl); library(limma); library(msigdbr)})
set.seed(20260312)

DIR  <- "./data/raw/GSE248454"
ROOT <- "."
OUT  <- "./revision2"
dir.create(OUT, showWarnings = FALSE)

cat("=============================================================\n")
cat("REANALYSIS WITH LOQ DETECTION FILTER — post hoc protocol\n")
cat("=============================================================\n\n")

## ---------------------------------------------------------------- load ----
cnt <- suppressMessages(read_excel(file.path(DIR, "WTA_Q3.xlsx"), sheet = "TargetCountMatrix"))
genes <- cnt[[1]]; M <- as.matrix(cnt[, -1]); rownames(M) <- genes
seg <- suppressMessages(read_excel(file.path(DIR, "WTA_Q3.xlsx"), sheet = "SegmentProperties"))
seg <- seg[match(colnames(M), seg$SegmentDisplayName), ]

con <- gzfile(file.path(DIR, "series_GPL30173.txt.gz"), "rt"); L <- readLines(con); close(con)
ch <- L[startsWith(L, "!Sample_characteristics_ch1")]
ps <- gsub('"', '', strsplit(sub("^!Sample_characteristics_ch1\t", "", ch[grep("treatment", ch)]), "\t")[[1]])
ps <- ifelse(grepl("more", ps), "more", "less")
ord <- order(as.integer(seg$ROILabel))
stopifnot(all(seg$ROILabel[ord] == sprintf("%03d", 1:96)))
pain <- character(nrow(seg)); pain[ord] <- ps
comp <- seg$ROI_Type; patient <- as.character(seg$Patient)
cat(sprintf("Loaded: %d targets x %d ROIs\n", nrow(M), ncol(M)))
print(table(pain, comp)); cat("\n")

## ------------------------------------------------- LOQ scale validation ----
# DSP Q3 export: normalized = raw * NormalizationFactor, where
# NormalizationFactor = geomean(Q3 across segments) / Q3(segment).
# Therefore raw = normalized / NormalizationFactor.
# C3 (counselor): validate against the documented equation AND check integrality.
loq  <- suppressWarnings(as.numeric(seg[["LOQ (Dev Commercial Human WTA)"]]))
nf   <- suppressWarnings(as.numeric(seg[["NormalizationFactor"]]))
cat("--- LOQ / NormalizationFactor scale validation ---\n")
cat(sprintf("LOQ  : range [%.3g, %.3g] median %.3g | finite %d/%d\n",
            min(loq, na.rm = TRUE), max(loq, na.rm = TRUE), median(loq, na.rm = TRUE),
            sum(is.finite(loq)), length(loq)))
cat(sprintf("NF   : range [%.3g, %.3g] median %.3g\n",
            min(nf, na.rm = TRUE), max(nf, na.rm = TRUE), median(nf, na.rm = TRUE)))

int_frac <- function(X) mean(abs(X - round(X)) < 1e-6, na.rm = TRUE)
candA <- sweep(M, 2, nf, "/")   # raw = normalized / NF   (documented direction)
candB <- sweep(M, 2, nf, "*")   # raw = normalized * NF   (inverse; sanity check)
fA <- int_frac(candA); fB <- int_frac(candB); fM <- int_frac(M)
cat(sprintf("integrality: Q3 as-is=%.4f | /NF=%.4f | *NF=%.4f\n", fM, fA, fB))
# Q3 geometric consistency: Q3 of reconstructed raw should vary across ROIs, and
# NF * Q3(raw) should be constant (= reference Q3) if the direction is right.
q3 <- function(x) quantile(x[x > 0], 0.75, na.rm = TRUE)
q3A <- apply(candA, 2, q3); q3B <- apply(candB, 2, q3)
cvA <- sd(q3A * nf) / mean(q3A * nf); cvB <- sd(q3B * nf) / mean(q3B * nf)
cat(sprintf("CV of NF*Q3(reconstructed): /NF=%.5f | *NF=%.5f  (near 0 confirms direction)\n", cvA, cvB))
useA <- (cvA < cvB)
RAW <- if (useA) candA else candB
cat(sprintf("=> using raw = normalized %s NormalizationFactor\n\n", if (useA) "/" else "*"))

## ------------------------------------------------------ detection filter ----
det <- sweep(RAW, 2, loq, ">=")                     # gene x ROI detected?
det_rate <- rowMeans(det, na.rm = TRUE)
cat("--- Detection above LOQ ---\n")
cat(sprintf("median per-ROI genes detected: %.0f\n", median(colSums(det))))
for (thr in c(0.01, 0.05, 0.10, 0.20, 0.50)) {
  cat(sprintf("  genes detected in >=%3.0f%% of ROIs: %6d / %d (%.1f%%)\n",
              100 * thr, sum(det_rate >= thr), nrow(M), 100 * mean(det_rate >= thr)))
}
cat("\n")

## ------------------------------------------------------------ gene sets ----
H <- tryCatch(msigdbr(species = "Homo sapiens", collection = "H"),
              error = function(e) msigdbr(species = "Homo sapiens", category = "H"))
HALL <- split(H$gene_symbol, H$gs_name)
HALL <- lapply(HALL, unique)
EMT_NAME <- "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION"

up <- read.csv(file.path(ROOT, "results/tables/GSE99662_pain_up.csv"))
alias <- c(PPAP2B = "PLPP3", PPAP2A = "PLPP1", FAM65C = "RIPOR3",
           KIAA1644 = "SHISAL1", FAM198A = "GASK1A")
upg0 <- na.omit(up$gene_symbol); upg0 <- ifelse(upg0 %in% names(alias), alias[upg0], upg0)
upg0 <- unique(upg0)

## --------------------------------------------------- helper: permutation ----
# mean rank of the set in the two-sample t ranking; patient labels shuffled (16/16)
meanrank_stat <- function(Y, g, idx) {
  Y1 <- Y[, g == 1, drop = FALSE]; Y0 <- Y[, g == 0, drop = FALSE]
  n1 <- ncol(Y1); n0 <- ncol(Y0)
  m1 <- rowMeans(Y1); m0 <- rowMeans(Y0)
  v1 <- rowSums((Y1 - m1)^2) / (n1 - 1); v0 <- rowSums((Y0 - m0)^2) / (n0 - 1)
  se <- sqrt(v1 / n1 + v0 / n0); se[se <= 0 | !is.finite(se)] <- NA
  tt <- (m1 - m0) / se
  r <- rank(tt, na.last = "keep")
  mean(r[idx], na.rm = TRUE)
}
perm_p <- function(Y, grp, idx, B = 2000) {
  g <- as.integer(grp == "more")
  obs <- meanrank_stat(Y, g, idx)
  nullv <- numeric(B)
  for (b in seq_len(B)) nullv[b] <- meanrank_stat(Y, sample(g), idx)
  list(obs = obs, null_mean = mean(nullv), null_sd = sd(nullv),
       p = (1 + sum(nullv >= obs)) / (1 + B))
}

## ================== MAIN LOOP over the two detection universes ==============
COMPS <- c("sub_int", "lining", "vessel")
all_res <- list(); perm_res <- list(); summary_rows <- list()

for (thr in c(0.05, 0.10)) {                        # C2: reported symmetrically
  keep <- det_rate >= thr
  Mf <- M[keep, , drop = FALSE]
  logMf <- log2(Mf + 1)
  cat("=============================================================\n")
  cat(sprintf("UNIVERSE: genes detected above LOQ in >= %.0f%% of ROIs  -> %d genes\n",
              100 * thr, nrow(Mf)))
  cat("=============================================================\n")

  idxH <- limma::ids2indices(HALL, rownames(logMf), remove.empty = TRUE)
  idxH <- idxH[sapply(idxH, length) >= 10]
  upg  <- intersect(upg0, rownames(logMf))
  cat(sprintf("Hallmark sets testable: %d/50 | EMT genes: %d | discovery pain_UP genes: %d/35\n\n",
              length(idxH), length(idxH[[EMT_NAME]]), length(upg)))

  # ---- CAMERA across ALL Hallmark sets x 3 compartments (one declared family) ----
  cam_all <- NULL
  for (cc in COMPS) {
    s <- comp == cc
    grp <- factor(pain[s], levels = c("less", "more"))
    d0 <- model.matrix(~ grp)
    cm <- limma::camera(logMf[, s], idxH, d0, contrast = 2, inter.gene.cor = NA)
    cm$set <- rownames(cm); cm$comp <- cc; rownames(cm) <- NULL
    cam_all <- rbind(cam_all, cm[, c("comp", "set", "NGenes", "Direction", "PValue")])
  }
  # ONE declared correction: BH over the whole family (50 sets x 3 compartments)
  cam_all$FDR_family <- p.adjust(cam_all$PValue, method = "BH")
  cam_all <- cam_all[order(cam_all$PValue), ]
  cam_all$detect_thr <- thr
  all_res[[as.character(thr)]] <- cam_all

  cat(sprintf("--- CAMERA family = %d tests (%d sets x %d compartments), BH over the family ---\n",
              nrow(cam_all), length(idxH), length(COMPS)))
  cat("Top 12 by raw p:\n")
  top <- head(cam_all, 12)
  for (i in seq_len(nrow(top))) {
    cat(sprintf("  %-8s %-52s n=%3d %-5s p=%.3g  q=%.3g\n",
                top$comp[i], sub("^HALLMARK_", "", top$set[i]), top$NGenes[i],
                top$Direction[i], top$PValue[i], top$FDR_family[i]))
  }
  emt <- cam_all[cam_all$set == EMT_NAME, ]
  cat("\n  >>> EMT by compartment (family-BH):\n")
  for (i in seq_len(nrow(emt)))
    cat(sprintf("      %-8s %-5s p=%.4g  q_family=%.4g  %s\n", emt$comp[i], emt$Direction[i],
                emt$PValue[i], emt$FDR_family[i],
                ifelse(emt$FDR_family[i] < 0.05, "SURVIVES q<0.05", "does NOT survive q<0.05")))
  nsig <- tapply(cam_all$FDR_family < 0.05, cam_all$comp, sum)
  cat("\n  sets surviving q<0.05 per compartment: ")
  cat(paste(sprintf("%s=%d", names(nsig), nsig), collapse = " | "), "\n\n")

  # ---- discovery 35-gene signature (declared secondary) ----
  cat("--- Discovery pain_UP 35-gene signature (secondary) ---\n")
  for (cc in COMPS) {
    s <- comp == cc
    grp <- factor(pain[s], levels = c("less", "more"))
    d0 <- model.matrix(~ grp)
    cu <- limma::camera(logMf[, s], list(pain_UP = which(rownames(logMf) %in% upg)),
                        d0, contrast = 2, inter.gene.cor = NA)
    z <- t(scale(t(logMf[upg, s, drop = FALSE])))
    sc <- colMeans(z, na.rm = TRUE)
    w <- suppressWarnings(wilcox.test(sc[grp == "more"], sc[grp == "less"]))
    cat(sprintf("  %-8s CAMERA p=%.4g (%s) | module-score Wilcoxon p=%.4g\n",
                cc, cu$PValue[1], cu$Direction[1], w$p.value))
    summary_rows[[length(summary_rows) + 1]] <-
      data.frame(detect_thr = thr, comp = cc, test = "discovery_pain_UP",
                 p_camera = cu$PValue[1], dir = cu$Direction[1], p_wilcox = w$p.value)
  }
  cat("\n")

  # ---- patient-label permutation for EMT (supporting inference) ----
  cat("--- Patient-label permutation, EMT mean-rank (B=2000) ---\n")
  for (cc in COMPS) {
    s <- comp == cc
    pr <- perm_p(logMf[, s], pain[s], idxH[[EMT_NAME]], B = 2000)
    cat(sprintf("  %-8s obs=%.0f null=%.0f (sd %.0f) one-sided p=%.4f\n",
                cc, pr$obs, pr$null_mean, pr$null_sd, pr$p))
    perm_res[[length(perm_res) + 1]] <-
      data.frame(detect_thr = thr, comp = cc, obs = pr$obs, null_mean = pr$null_mean,
                 null_sd = pr$null_sd, perm_p = pr$p)
  }
  cat("\n")
}

## ------------------------- composition: effect size + CI (C1 correction) ----
cat("=============================================================\n")
cat("COMPOSITION — effect size with CI (NOT 'p=0.97 => no confounding')\n")
cat("=============================================================\n")
dpath <- file.path(ROOT, "scripts/_gate/decon_geomx_results.rds")
if (file.exists(dpath)) {
  dec <- readRDS(dpath); prop <- dec$prop
  okc <- is.finite(colSums(prop))
  for (cc in COMPS) {
    s <- comp == cc & okc
    cat(sprintf("-- %s (n=%d) --\n", cc, sum(s)))
    for (ct in c("fibroblasts", "macrophages", "endothelial.cells")) {
      a <- prop[ct, s & pain == "more"]; b <- prop[ct, s & pain == "less"]
      w <- suppressWarnings(wilcox.test(a, b, conf.int = TRUE))
      cat(sprintf("   %-18s more med=%.3f less med=%.3f | Hodges-Lehmann diff=%+.3f (95%% CI %+.3f to %+.3f) | p=%.3f\n",
                  ct, median(a), median(b), w$estimate, w$conf.int[1], w$conf.int[2], w$p.value))
    }
  }
  cat("\nNOTE: wide CIs mean the data cannot exclude compositional differences of the\n")
  cat("magnitude shown. Absence of a significant difference is NOT evidence of absence.\n")
} else cat("decon_geomx_results.rds not found — skipped.\n")

## --------------------------------------------------------------- output ----
cam_out <- do.call(rbind, all_res)
write.csv(cam_out, file.path(OUT, "camera_hallmark_family.csv"), row.names = FALSE)
write.csv(do.call(rbind, perm_res), file.path(OUT, "permutation_emt.csv"), row.names = FALSE)
write.csv(do.call(rbind, summary_rows), file.path(OUT, "discovery_signature.csv"), row.names = FALSE)
saveRDS(list(det_rate = det_rate, loq = loq, nf = nf, useA = useA),
        file.path(OUT, "detection_meta.rds"))
cat("\nSaved: camera_hallmark_family.csv, permutation_emt.csv, discovery_signature.csv\n")
cat("DONE.\n")
