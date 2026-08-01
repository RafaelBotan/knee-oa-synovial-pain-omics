#!/usr/bin/env Rscript
# Fig 1 panels A and C, rebuilt for the revision.
# Two rendering defects in the R1 figure are fixed here: a subtitle truncated at
# "apeglm-shrunken LF" and a pathway label clipped to "HELIAL MESENCHYMAL TRANSITION".
# Panel A now plots the apeglm-SHRUNKEN LFC on x, as Reviewer #1 asked, so the dashed
# guides at +-0.5 line up with the coloured DEG set (which is defined on that scale).
suppressPackageStartupMessages({library(ggplot2); library(ggrepel); library(patchwork)})

d <- read.csv("results/tables/GSE99662_deseq2_all_results.csv")
d <- d[!is.na(d$padj) & !is.na(d$log2FoldChange), ]
d$deg <- ifelse(d$padj < 0.10 & abs(d$log2FoldChange) > 0.5,
                ifelse(d$log2FoldChange > 0, "UP", "DOWN"), "NS")
cat("DEGs:", table(d$deg)["UP"], "up,", table(d$deg)["DOWN"], "down | x-range shrunken:",
    round(range(d$log2FoldChange), 2), "\n")
stopifnot(table(d$deg)["UP"] == 35, table(d$deg)["DOWN"] == 3)

lab <- d[d$deg != "NS", ]; lab <- lab[order(lab$padj), ][1:12, ]
pA <- ggplot(d, aes(log2FoldChange, -log10(pvalue), colour = deg)) +
  geom_point(size = .85, alpha = .75) +
  geom_vline(xintercept = c(-0.5, 0.5), linetype = "dashed", linewidth = .35, colour = "grey45") +
  scale_colour_manual(values = c(UP = "#c0392b", DOWN = "#1b6ca8", NS = "grey78"), name = NULL,
                      breaks = c("DOWN", "NS", "UP")) +
  ggrepel::geom_text_repel(data = lab, aes(label = gene_symbol), size = 2.5, max.overlaps = Inf,
                           seed = 1, segment.size = .22, min.segment.length = 0,
                           box.padding = .38, force = 3, show.legend = FALSE) +
  labs(title = "A   Discovery pain signature (GSE99662)",
       subtitle = "High vs low pain: 35 up, 3 down\nat FDR < 0.10 and |apeglm LFC| > 0.5",
       x = expression(paste("apeglm-shrunken ", log[2], " fold change")),
       y = expression(paste(-log[10], " p-value"))) +
  theme_bw(base_size = 9) +
  theme(legend.position = "bottom", panel.grid.minor = element_blank(),
        plot.title.position = "plot",
        plot.title = element_text(face = "bold", size = 10.5),
        plot.subtitle = element_text(size = 7.2, colour = "grey30"),
        legend.key.height = unit(.42, "lines"), plot.margin = margin(6, 10, 4, 6))

en <- read.csv("revision2/enrichment_Hallmark_preranked_REGENERATED.csv")
en <- en[order(en$pval), ][1:15, ]
en$lbl <- gsub("_", " ", sub("^HALLMARK_", "", en$pathway))
en$sig <- ifelse(en$padj < 0.05, "padj < 0.05", "NS")
en$lbl <- factor(en$lbl, levels = rev(en$lbl))
stopifnot(sum(en$padj < 0.05) == 1,
          grepl("EPITHELIAL", en$pathway[which.min(en$pval)]))
pC <- ggplot(en, aes(NES, lbl, fill = sig)) + geom_col(width = .72) +
  scale_fill_manual(values = c(`padj < 0.05` = "#c0392b", NS = "grey72"), name = NULL) +
  labs(title = "C   Hallmark preranked enrichment",
       subtitle = "EMT is the only set of 50 at FDR < 0.05\n(NES = 1.885, padj = 0.0022)",
       x = "Normalized enrichment score", y = NULL) +
  theme_bw(base_size = 9) +
  theme(legend.position = "bottom", panel.grid.minor = element_blank(),
        plot.title.position = "plot",
        axis.text.y = element_text(size = 6.4),
        plot.title = element_text(face = "bold", size = 10.5),
        plot.subtitle = element_text(size = 7.2, colour = "grey30"),
        legend.key.height = unit(.42, "lines"), plot.margin = margin(6, 10, 4, 6))

# individual panels, sized so that the composed figure prints at 7.5 in wide
ggsave("revision2/Fig1_pA.png", pA, width = 3.90, height = 3.53, dpi = 300)
ggsave("revision2/Fig1_pC.png", pC, width = 3.90, height = 3.53, dpi = 300)
# side-by-side preview kept for quick visual checks
ggsave("revision2/Fig1_A_C.png", (pA | pC) + plot_layout(widths = c(1.05, 1)),
       width = 11.5, height = 4.9, dpi = 300)
cat("salvo Fig1_pA.png, Fig1_pC.png, Fig1_A_C.png\n")
