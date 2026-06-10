suppressWarnings(try(compiler::enableJIT(0), silent=TRUE))
suppressPackageStartupMessages(library(readxl))
DIR <- "./data/raw/GSE248454"
p <- file.path(DIR,"WTA_Q3.xlsx")

seg <- suppressMessages(read_excel(p, sheet="SegmentProperties"))
cat("SegmentProperties:", nrow(seg), "rows x", ncol(seg), "cols\n")
cat("ALL columns:\n"); print(colnames(seg))
# find a pain-related column
paincol <- grep("pain", colnames(seg), ignore.case=TRUE, value=TRUE)
cat("\npain-like columns:", paste(paincol, collapse=", "), "\n")
for (c in paincol) { cat("  table", c, ":\n"); print(table(seg[[c]])) }
cat("\nSegmentLabel table:\n"); print(table(seg$SegmentLabel))
cat("\nn unique SlideName (patients?):", length(unique(seg$SlideName)), "\n")
cat("head SegmentDisplayName:\n"); print(head(seg$SegmentDisplayName,6))
# show a compact view of key columns
show <- intersect(c("SlideName","ScanLabel","ROILabel","SegmentLabel","SegmentDisplayName",paincol), colnames(seg))
cat("\nfirst 8 rows key cols:\n"); print(as.data.frame(seg[1:8, show]))

cnt <- suppressMessages(read_excel(p, sheet="TargetCountMatrix"))
cat("\nTargetCountMatrix:", nrow(cnt), "genes x", ncol(cnt), "cols\n")
cat("col1 name:", colnames(cnt)[1], "| first genes:", paste(head(cnt[[1]],5),collapse=", "), "\n")
cat("ROI colnames (first 3):", paste(colnames(cnt)[2:4], collapse=" || "), "\n")

# our pain program
ROOT <- "."
up <- read.csv(file.path(ROOT,"results/tables/GSE99662_pain_up.csv"))
dn <- read.csv(file.path(ROOT,"results/tables/GSE99662_pain_down.csv"))
up_g <- unique(na.omit(up$gene_symbol)); dn_g <- unique(na.omit(dn$gene_symbol))
genes_wta <- cnt[[1]]
cat(sprintf("\nPain UP genes: %d | present in WTA: %d\n", length(up_g), sum(up_g %in% genes_wta)))
cat("UP missing:", paste(setdiff(up_g, genes_wta), collapse=", "), "\n")
cat(sprintf("Pain DOWN genes: %d | present in WTA: %d\n", length(dn_g), sum(dn_g %in% genes_wta)))
