#!/usr/bin/env Rscript
# Download a single GEO dataset
# Usage: Rscript 01a_download_single.R <accession> [supp]
# supp = TRUE/FALSE for supplementary files

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) stop("Usage: Rscript 01a_download_single.R <accession> [supp=TRUE]")

acc <- args[1]
download_supp <- ifelse(length(args) >= 2, as.logical(args[2]), TRUE)

library(GEOquery)

raw_dir <- "data/raw"
dest <- file.path(raw_dir, acc)
dir.create(dest, recursive = TRUE, showWarnings = FALSE)

cat(sprintf("=== Downloading %s ===\n", acc))
cat("Date:", as.character(Sys.time()), "\n")

# Series Matrix
tryCatch({
    cat("  Downloading Series Matrix...\n")
    gse <- getGEO(acc, destdir = dest, GSEMatrix = TRUE, getGPL = FALSE)
    saveRDS(gse, file.path(dest, paste0(acc, "_gse.rds")))
    cat("  Series Matrix: OK\n")
}, error = function(e) {
    cat("  Series Matrix ERROR:", e$message, "\n")
})

# Supplementary files
if (download_supp) {
    tryCatch({
        cat("  Downloading supplementary files...\n")
        getGEOSuppFiles(acc, baseDir = raw_dir, makeDirectory = TRUE)
        cat("  Supplementary: OK\n")
    }, error = function(e) {
        cat("  Supplementary ERROR:", e$message, "\n")
    })
}

cat("  Files in", dest, ":\n")
files <- list.files(dest, recursive = TRUE)
for (f in files) {
    sz <- file.size(file.path(dest, f))
    cat(sprintf("    %s (%.1f MB)\n", f, sz / 1e6))
}
cat(sprintf("=== %s complete ===\n\n", acc))
