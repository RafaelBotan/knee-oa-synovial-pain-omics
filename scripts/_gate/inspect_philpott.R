DIR <- "./data/raw/GSE248454"
dump <- function(f) {
  con <- gzfile(f,"rt"); L <- readLines(con); close(con)
  cat("\n######## ", basename(f), " (", length(L), "lines ) ########\n")
  for (k in c("!Series_title","!Series_summary","!Sample_geo_accession","!Sample_title",
              "!Sample_source_name_ch1","!Sample_characteristics_ch1","!Sample_description")) {
    h <- L[startsWith(L,k)]
    if (length(h)) { cat("\n== ", k, " ==\n"); for (x in h) cat(substr(x,1,1600),"\n") }
  }
}
dump(file.path(DIR,"series_GPL30173.txt.gz"))
dump(file.path(DIR,"series_GPL33947.txt.gz"))

cat("\n\n#### Q3 xlsx structure ####\n")
if (requireNamespace("readxl", quietly=TRUE)) {
  library(readxl)
  p <- file.path(DIR,"WTA_Q3.xlsx")
  sh <- excel_sheets(p); cat("sheets:", paste(sh, collapse=" | "), "\n")
  x <- suppressMessages(read_excel(p, sheet=sh[1], n_max=4))
  cat("sheet1 dim (first read):", nrow(x), "x", ncol(x), "\n")
  cat("first 8 colnames:", paste(head(colnames(x),8), collapse=" | "), "\n")
  cat("col1 first values:", paste(head(x[[1]],4), collapse=" | "), "\n")
} else cat("readxl NOT installed\n")
