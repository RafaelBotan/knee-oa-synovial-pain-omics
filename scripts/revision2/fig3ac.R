#!/usr/bin/env Rscript
# Fig 3A / 3C — specificity and context, restyled to match the rest of the revision figures.
# Panel A: competitive rank position of the 35-gene pain-UP module in OA vs healthy synovium.
# Panel C: module score vs canonical inflammatory activation in OA synovium.
# Numbers come from the CANONICAL pipeline outputs (06_disease_dissociation.R / 07_*), and are
# asserted against the manuscript before plotting.
suppressPackageStartupMessages({library(fgsea); library(ggplot2); library(patchwork)})

## ---- panel A -----------------------------------------------------------------
r   <- readRDS("data/processed/GSE89408_dissociation_results.rds")
fg  <- as.data.frame(r$fgsea)
row <- fg[fg$pathway == "pain_UP", ]
cat(sprintf("pain_UP: NES = %.4f, pval = %.5f, padj = %.5f, size = %d\n",
            row$NES, row$pval, row$padj, row$size))
stopifnot(abs(round(row$NES, 2) - (-1.65)) < 1e-8,       # manuscript: NES = -1.65
          abs(round(row$padj, 3) - 0.039) < 1e-8)        # manuscript: padj = 0.039

up    <- read.csv("results/tables/GSE99662_pain_up.csv")
gs    <- intersect(up$gene_symbol, names(r$ranks))
cat("pain-UP genes present in the GSE89408 ranking:", length(gs), "of", nrow(up), "\n")
stopifnot(length(gs) == row$size)

ranks <- r$ranks
stat  <- sort(ranks, decreasing = TRUE)
idx   <- which(names(stat) %in% gs)
# running enrichment score (fgsea's calcGseaStat returns the curve when returnAllExtremes/ scoreType)
gseaR <- fgsea::plotEnrichmentData(pathway = gs, stats = stat)
curve <- as.data.frame(gseaR$curve)
ticks <- as.data.frame(gseaR$ticks)

pA <- ggplot(curve, aes(rank, ES)) +
  geom_hline(yintercept = 0, colour = "grey55", linewidth = .35) +
  geom_hline(yintercept = gseaR$posES, colour = "#c0392b", linetype = "dotted", linewidth = .35) +
  geom_hline(yintercept = gseaR$negES, colour = "#c0392b", linetype = "dotted", linewidth = .35) +
  geom_line(colour = "#1b6ca8", linewidth = .55) +
  geom_segment(data = ticks, aes(x = rank, xend = rank),
               y = gseaR$negES * 1.13, yend = gseaR$negES * 1.03,
               inherit.aes = FALSE, colour = "grey25", linewidth = .3) +
  scale_x_continuous(expand = expansion(mult = c(.01, .01))) +
  labs(title = "A   35-gene pain-UP module in OA vs healthy synovium (GSE89408)",
       subtitle = sprintf(paste0("Competitive rank test: the module sits low in the OA-vs-healthy ",
                                 "ranking (NES = %.2f, adjusted p = %.3f).\nThis is a position in ",
                                 "a ranked list, not a coherent reduction — see panel B."),
                          row$NES, row$padj),
       x = "Rank in the OA-vs-healthy gene list (high → low in OA)",
       y = "Running enrichment score") +
  theme_bw(base_size = 9) +
  theme(panel.grid.minor = element_blank(),
        plot.title = element_text(face = "bold", size = 11),
        plot.subtitle = element_text(size = 7.7, colour = "grey30"),
        plot.margin = margin(6, 10, 4, 6))

## ---- panel C -----------------------------------------------------------------
sc <- read.csv("results/tables/GSE283079_continuous_scores.csv")
oa <- sc[sc$disease_group == "OA", ]
cr <- read.csv("results/tables/GSE283079_correlation_results.csv")
ci <- cr[cr$comparison == "pain_UP ~ inflammatory", ]
cat(sprintf("OA synovium: n = %d, rho = %.4f, p = %.3g\n", nrow(oa), ci$rho, ci$p_value))
stopifnot(nrow(oa) == 36, abs(round(ci$rho, 2) - (-0.56)) < 1e-8)

pC <- ggplot(oa, aes(infl_score, pain_UP_score)) +
  geom_smooth(method = "lm", formula = y ~ x, colour = "#1b6ca8",
              fill = "#1b6ca8", alpha = .13, linewidth = .55) +
  geom_point(colour = "#c0392b", fill = "#e8877f", shape = 21, size = 2.1, stroke = .4) +
  annotate("text", x = -Inf, y = -Inf, hjust = -0.06, vjust = -0.7, size = 2.5, fontface = "bold",
           label = sprintf("Spearman ρ = %.2f\np = %.4f  (n = %d)", ci$rho, ci$p_value, nrow(oa))) +
  labs(title = "C   Module score vs inflammatory\n      activation (GSE283079)",
       subtitle = paste0("OA synovium. Regions with more canonical\ninflammatory activation carry ",
                         "LESS of the pain-UP\nprogramme, so the programme is not simply\n",
                         "inflammation."),
       x = "Inflammatory activation score (ssGSEA)",
       y = "Pain-UP module score (ssGSEA)") +
  theme_bw(base_size = 8) +
  theme(panel.grid.minor = element_blank(),
        axis.title = element_text(size = 7.4), axis.text = element_text(size = 6.6),
        plot.title = element_text(face = "bold", size = 10),
        plot.subtitle = element_text(size = 6.8, colour = "grey30"),
        plot.margin = margin(6, 8, 4, 6))

ggsave("revision2/Fig3_pA.png", pA, width = 7.50, height = 2.50, dpi = 300)
ggsave("revision2/Fig3_pC.png", pC, width = 2.9333, height = 4.20, dpi = 300)
cat("salvo revision2/Fig3_pA.png, Fig3_pC.png\n")
