#!/usr/bin/env Rscript
# Fig 2A — Reviewer #2: "a panel showing the location of the cells analysed in situ ...
# and its composition". No histology images were deposited with GSE248454 and the cohort
# is a tissue microarray, so we show (i) region placement on the array from the deposited
# ROI coordinates, and (ii) deconvolution-estimated composition per region. Labelled as
# placement + composition, NOT tissue architecture.
suppressPackageStartupMessages({library(readxl); library(ggplot2); library(patchwork)})
DIR <- "./data/raw/GSE248454"; OUT <- "./revision2"
cnt <- suppressMessages(read_excel(file.path(DIR,"WTA_Q3.xlsx"), sheet="TargetCountMatrix"))
M <- as.matrix(cnt[,-1]); rownames(M) <- cnt[[1]]
seg <- suppressMessages(read_excel(file.path(DIR,"WTA_Q3.xlsx"), sheet="SegmentProperties"))
seg <- seg[match(colnames(M), seg$SegmentDisplayName),]
pain <- ifelse(seg$Group==1,"More pain","Less pain")
comp <- factor(seg$ROI_Type, levels=c("lining","sub_int","vessel"),
               labels=c("Intimal lining","Sublining","Perivascular"))
d <- data.frame(x=as.numeric(seg$ROICoordinateX), y=as.numeric(seg$ROICoordinateY),
                comp=comp, pain=pain, nuc=as.numeric(seg$AOINucleiCount),
                area=as.numeric(seg$AOISurfaceArea), pat=as.character(seg$Patient))

pA <- ggplot(d, aes(x/1000, -y/1000, colour=comp, shape=pain)) +
  geom_point(size=2.6, alpha=.9, stroke=.8) +
  scale_colour_manual(values=c("Intimal lining"="#1b6ca8","Sublining"="#c0392b","Perivascular"="#1b8a5a")) +
  scale_shape_manual(values=c("Less pain"=1,"More pain"=16)) +
  labs(x="Array position X (mm)", y="Array position Y (mm)", colour="Compartment", shape="Pain group",
       title="A  Region placement on the tissue microarray",
       subtitle="Deposited ROI coordinates; 32 patients x 3 compartments on one slide.\nHistology images were not deposited: this shows placement, not tissue architecture.") +
  theme_bw(base_size=9) + theme(legend.position="right", panel.grid.minor=element_blank(),
        plot.title.position="plot", plot.title=element_text(face="bold", size=10.5),
        plot.subtitle=element_text(size=7, colour="grey30"))

dp <- file.path("scripts/_gate/decon_geomx_results.rds")
if (file.exists(dp)) {
  dec <- readRDS(dp); prop <- dec$prop
  keep <- c("fibroblasts","macrophages","endothelial.cells")
  other <- setdiff(rownames(prop), keep)
  P <- rbind(prop[keep,,drop=FALSE], other=colSums(prop[other,,drop=FALSE]))
  ok <- is.finite(colSums(P))
  long <- do.call(rbind, lapply(rownames(P), function(ct)
    data.frame(roi=colnames(P), ct=ct, val=as.numeric(P[ct,]), comp=comp, pain=pain, ok=ok)))
  long <- long[long$ok,]
  long$ct <- factor(long$ct, levels=c("fibroblasts","macrophages","endothelial.cells","other"),
                    labels=c("Fibroblasts","Macrophages","Endothelial","Other"))
  ordr <- with(subset(long, ct=="Fibroblasts"), roi[order(comp, pain, -val)])
  long$roi <- factor(long$roi, levels=ordr)
  pB <- ggplot(long, aes(roi, val, fill=ct)) + geom_col(width=1) +
    facet_grid(~ comp + pain, scales="free_x", space="free_x") +
    scale_fill_manual(values=c("Fibroblasts"="#c0392b","Macrophages"="#1b6ca8",
                               "Endothelial"="#1b8a5a","Other"="grey80")) +
    scale_y_continuous(expand=c(0,0), labels=scales::percent) +
    labs(x="Region of interest", y="Estimated composition", fill="Cell type",
         title="B  Deconvolution-estimated cellular composition of each region",
         subtitle="SpatialDecon with the tumour-derived safeTME reference (coarse compositional control only).") +
    theme_bw(base_size=9) + theme(axis.text.x=element_blank(), axis.ticks.x=element_blank(),
          panel.grid=element_blank(), strip.text=element_text(size=7),
          strip.background=element_rect(fill="grey94", colour="grey70"),
          plot.title.position="plot", plot.title=element_text(face="bold", size=10.5),
          plot.subtitle=element_text(size=7, colour="grey30"))
  g <- pA / pB + plot_layout(heights=c(1,1))
} else g <- pA

# individual panels at their final printed size, for composition with Fig 2C
ggsave(file.path(OUT,"Fig2_pA.png"), pA, width=7.5, height=2.60, dpi=300)
if (exists("pB")) ggsave(file.path(OUT,"Fig2_pB.png"), pB, width=7.5, height=2.60, dpi=300)
# stacked preview kept for quick visual checks
ggsave(file.path(OUT,"Fig2A_roi_map.png"), g, width=7.5, height=7.2, dpi=300)
cat("saved Fig2_pA.png, Fig2_pB.png, Fig2A_roi_map.png\n")
