#!/usr/bin/env Rscript
# ==============================================================================
# 00_install_packages.R
# Install all required packages for the knee-facet pain omics pipeline
# Run once before starting analysis
# ==============================================================================

cat("=== Installing required packages ===\n")
cat("R version:", R.version.string, "\n")
cat("Date:", as.character(Sys.time()), "\n\n")

# BiocManager (if not installed)
if (!requireNamespace("BiocManager", quietly = TRUE)) {
    install.packages("BiocManager", repos = "https://cloud.r-project.org")
}
BiocManager::install(version = "3.22", ask = FALSE, update = FALSE)

# --- CRAN packages ---
cran_pkgs <- c(
    # Pipeline & reproducibility
    "targets", "tarchetypes", "renv", "sessioninfo", "digest",
    # Data manipulation
    "tidyverse", "data.table", "openxlsx", "readxl",
    # Visualization (beautiful plots)
    "ggplot2", "ggrepel", "ggpubr", "patchwork", "scales",
    "pheatmap", "VennDiagram", "igraph", "ggraph",
    "viridis", "RColorBrewer", "ggsci",
    "circlize",  # for ComplexHeatmap
    # Statistics
    "WGCNA", "RobustRankAggreg",
    # miRNA
    "msigdbr"
)

cat("Installing CRAN packages...\n")
for (pkg in cran_pkgs) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
        cat("  Installing:", pkg, "\n")
        install.packages(pkg, repos = "https://cloud.r-project.org", quiet = TRUE)
    } else {
        cat("  Already installed:", pkg, "\n")
    }
}

# --- Bioconductor packages ---
bioc_pkgs <- c(
    # Core DE
    "DESeq2", "apeglm", "edgeR", "limma",
    # Enrichment
    "clusterProfiler", "fgsea", "ReactomePA", "enrichplot",
    # Gene set scoring
    "GSVA", "AUCell",
    # Annotation
    "org.Hs.eg.db", "org.Mm.eg.db", "AnnotationDbi",
    # GEO
    "GEOquery", "SummarizedExperiment", "Biobase",
    # Deconvolution
    "xCell",
    # miRNA targets
    "multiMiR",
    # Ortology
    "biomaRt",
    # Heatmaps
    "ComplexHeatmap",
    # scRNA
    "Seurat", "SeuratObject"
)

cat("\nInstalling Bioconductor packages...\n")
for (pkg in bioc_pkgs) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
        cat("  Installing:", pkg, "\n")
        BiocManager::install(pkg, ask = FALSE, update = FALSE, quiet = TRUE)
    } else {
        cat("  Already installed:", pkg, "\n")
    }
}

# --- GitHub packages (if needed) ---
# MCPcounter
if (!requireNamespace("MCPcounter", quietly = TRUE)) {
    cat("\nInstalling MCPcounter from GitHub...\n")
    if (!requireNamespace("devtools", quietly = TRUE)) {
        install.packages("devtools", repos = "https://cloud.r-project.org")
    }
    devtools::install_github("ebecht/MCPcounter",
                              ref = "master",
                              subdir = "Source",
                              quiet = TRUE)
}

# --- Verify all installed ---
cat("\n=== VERIFICATION ===\n")
all_pkgs <- c(cran_pkgs, bioc_pkgs, "MCPcounter")
results <- sapply(all_pkgs, requireNamespace, quietly = TRUE)
installed <- names(results[results])
missing <- names(results[!results])

cat("Installed:", length(installed), "/", length(all_pkgs), "\n")
if (length(missing) > 0) {
    cat("\nMISSING packages:\n")
    cat(paste(" -", missing, collapse = "\n"), "\n")
    cat("\nPlease install manually or check errors above.\n")
} else {
    cat("\nAll packages installed successfully!\n")
}

cat("\n=== Session Info ===\n")
sessioninfo::session_info()
