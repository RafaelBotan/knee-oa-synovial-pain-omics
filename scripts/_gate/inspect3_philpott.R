suppressWarnings(try(compiler::enableJIT(0), silent=TRUE))
suppressPackageStartupMessages(library(readxl))
DIR <- "./data/raw/GSE248454"
seg <- suppressMessages(read_excel(file.path(DIR,"WTA_Q3.xlsx"), sheet="SegmentProperties"))
for (c in c("Group","Group_1","ROI_Type","ROI_Type_1","Patient","Patient_ID","SubPatient")) {
  if (c %in% colnames(seg)) { cat("== ",c," ==\n"); print(table(seg[[c]], useNA="ifany")) }
}
cat("\nn unique Patient:", length(unique(seg$Patient)), "| n unique Patient_ID:", length(unique(seg$Patient_ID)), "\n")
cat("\ncross Group x ROI_Type:\n"); print(table(seg$Group, seg$ROI_Type))
cat("\nindicator cols lining/sub_int/vessel sums:",
    sum(seg$lining,na.rm=T), sum(seg$sub_int,na.rm=T), sum(seg$vessel,na.rm=T), "\n")
# patients per group (each patient = 3 ROIs)
pg <- unique(seg[,c("Patient","Group")])
cat("\npatients per Group:\n"); print(table(pg$Group))
# cross-check vs series matrix order (001..096)
con <- gzfile(file.path(DIR,"series_GPL30173.txt.gz"),"rt"); L<-readLines(con); close(con)
title <- strsplit(sub("^!Sample_title\\t","",L[startsWith(L,"!Sample_title")]),"\t")[[1]]
title <- gsub('"','',title)
ch <- L[startsWith(L,"!Sample_characteristics_ch1")]
pain <- gsub('"','',strsplit(sub("^!Sample_characteristics_ch1\\t","",ch[grep("treatment",ch)]),"\t")[[1]])
cat("\nseries-matrix compartment from title (first 6):", paste(head(title,6),collapse=", "),"\n")
cat("series-matrix pain counts:", paste(names(table(pain)),table(pain),collapse=" | "),"\n")
# does series order match seg ROILabel order?
cat("seg ROILabel order matches 001..096:", all(seg$ROILabel == sprintf("%03d",1:96)), "\n")
cat("agreement seg$Group vs series pain (by order):\n")
sgrp <- ifelse(grepl("more", seg$Group, ignore.case=TRUE),"more","less")
spain <- ifelse(grepl("more", pain),"more","less")
print(table(seg=sgrp, series=spain))
