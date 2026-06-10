f <- "./data/raw/GSE157364/GSE157364_series_matrix.txt.gz"
con <- gzfile(f, "rt"); L <- readLines(con); close(con)
keys <- c("!Series_title","!Series_summary","!Series_overall_design",
          "!Sample_title","!Sample_source_name_ch1","!Sample_characteristics_ch1",
          "!Sample_organism_ch1")
for (k in keys) {
  hit <- L[startsWith(L, k)]
  if (length(hit)) { cat("\n==== ", k, " ====\n"); for (h in hit) cat(substr(h, 1, 2000), "\n") }
}
