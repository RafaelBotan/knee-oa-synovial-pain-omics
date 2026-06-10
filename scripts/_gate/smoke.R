suppressPackageStartupMessages({library(fgsea); library(msigdbr)})
cat("msigdbr version:", as.character(packageVersion("msigdbr")), "\n")
H <- tryCatch({m <- msigdbr(species="Homo sapiens", collection="H"); cat("used collection=\n"); m},
              error=function(e){cat("collection failed:", conditionMessage(e), "\n trying category\n");
                                msigdbr(species="Homo sapiens", category="H")})
cat("cols:", paste(colnames(H), collapse=", "), "\n")
cat("n rows:", nrow(H), "| n sets:", length(unique(H$gs_name)), "\n")
emt <- "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION"
H_list <- split(H$gene_symbol, H$gs_name)
cat("EMT in list:", emt %in% names(H_list), "| EMT size:", length(H_list[[emt]]), "\n")
# tiny fgsea smoke
set.seed(1); ranks <- setNames(rnorm(2000), paste0("G", 1:2000))
fg <- suppressWarnings(fgsea(pathways=list(A=paste0("G",1:50)), stats=ranks, eps=0, nproc=1))
cat("fgsea OK, NES=", round(fg$NES,3), "\n")
