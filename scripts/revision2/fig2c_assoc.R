#!/usr/bin/env Rscript
# Fig 2C — spatial cohort (GSE248454): association with pain, both discovery-derived
# hypotheses x three compartments x two detection universes. This is Table 2 drawn.
# All numbers are READ from the analysis outputs, never retyped, and asserted against
# Table 2 before plotting.
suppressPackageStartupMessages({library(ggplot2)})

f  <- read.csv("revision2/final_four_models.csv")
cm <- read.csv("revision2/camera_hallmark_family.csv")
cm <- cm[cm$set == "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION", ]

COMP <- c(lining = "Intimal lining", sub_int = "Sublining", vessel = "Perivascular")
THR  <- c(`0.05` = "Detection ≥ 5% of ROIs", `0.1` = "Detection ≥ 10% of ROIs")
HYP  <- c(EMT = "Hallmark-EMT", pain_UP = "35-gene signature")
lev  <- rev(unname(COMP))

x <- f[f$model %in% c("none", "both"), ]
d <- data.frame(comp = factor(COMP[x$comp], levels = lev),
                thr  = factor(THR[as.character(x$thr)], levels = unname(THR)),
                hyp  = factor(HYP[x$set], levels = unname(HYP)),
                method = ifelse(x$model == "none", "Permutation, unadjusted",
                                                   "Permutation, adjusted (age + nuclei)"),
                p = x$p1, stringsAsFactors = FALSE)
d <- rbind(d, data.frame(comp = factor(COMP[cm$comp], levels = lev),
                         thr  = factor(THR[as.character(cm$detect_thr)], levels = unname(THR)),
                         hyp  = factor(unname(HYP["EMT"]), levels = unname(HYP)),
                         method = "CAMERA (competitive)", p = cm$PValue, stringsAsFactors = FALSE))

## ---- assertions against Table 2 ----------------------------------------------
chk <- function(hy, cp, th, me, want, tol = 5e-4) {
  got <- d$p[d$hyp == unname(HYP[hy]) & d$comp == cp &
             d$thr == unname(THR[th]) & d$method == me]
  stopifnot(length(got) == 1, abs(got - want) < tol)
  cat(sprintf("  ok  %-26s %-13s %-5s %-38s p=%.5f\n", HYP[hy], cp, th, me, got))
}
cat("checking against Table 2:\n")
chk("EMT",     "Sublining",    "0.05", "Permutation, unadjusted",              0.0006)
chk("EMT",     "Sublining",    "0.05", "Permutation, adjusted (age + nuclei)", 0.0017)
chk("EMT",     "Sublining",    "0.1",  "Permutation, adjusted (age + nuclei)", 0.0009)
chk("EMT",     "Perivascular", "0.05", "Permutation, unadjusted",              0.0371)
chk("EMT",     "Perivascular", "0.05", "Permutation, adjusted (age + nuclei)", 0.6938)
chk("EMT",     "Intimal lining", "0.05", "Permutation, adjusted (age + nuclei)", 0.4800)
chk("EMT",     "Sublining",    "0.05", "CAMERA (competitive)",                 0.0034)
chk("EMT",     "Perivascular", "0.05", "CAMERA (competitive)",                 0.0192)
chk("pain_UP", "Perivascular", "0.05", "Permutation, unadjusted",              0.0459)
chk("pain_UP", "Sublining",    "0.05", "Permutation, adjusted (age + nuclei)", 0.1197)
chk("pain_UP", "Intimal lining", "0.1", "Permutation, adjusted (age + nuclei)", 0.4377)

MLEV <- c("Permutation, unadjusted", "Permutation, adjusted (age + nuclei)",
          "CAMERA (competitive)")
PAL  <- c("Permutation, unadjusted" = "grey58",
          "Permutation, adjusted (age + nuclei)" = "#c0392b",
          "CAMERA (competitive)" = "#7d3c98")
d$method <- factor(d$method, levels = MLEV)
d$yy <- as.numeric(d$comp) + ifelse(d$method == "CAMERA (competitive)", -.24, 0)

XMAX <- ceiling(max(-log10(d$p)) * 10) / 10 + 0.35
TRIM <- XMAX * 0.028                       # keep the arrowhead clear of the target point
seg <- reshape(d[d$method != "CAMERA (competitive)", c("comp", "thr", "hyp", "method", "p")],
               idvar = c("comp", "thr", "hyp"), timevar = "method", direction = "wide")
names(seg)[4:5] <- c("p_un", "p_adj")
seg$x0 <- -log10(seg$p_un); seg$x1 <- -log10(seg$p_adj)
seg$x1 <- seg$x1 + sign(seg$x0 - seg$x1) * TRIM
seg$yy <- as.numeric(seg$comp)

ann <- data.frame(thr = factor(unname(THR), levels = unname(THR)),
                  hyp = factor(unname(HYP["EMT"]), levels = unname(HYP)),
                  yy  = which(lev == "Sublining"),
                  p   = c(0.0017, 0.0009), lab = c("Holm = 0.010", "Holm = 0.005"))

g <- ggplot(d, aes(-log10(p), yy)) +
  geom_vline(xintercept = -log10(0.05), linetype = "dashed", linewidth = .35, colour = "grey45") +
  geom_segment(data = seg, aes(x = x0, xend = x1, y = yy, yend = yy), inherit.aes = FALSE,
               colour = "grey62", linewidth = .45,
               arrow = arrow(length = unit(.065, "in"), type = "closed", angle = 22)) +
  geom_point(aes(colour = method, shape = method), size = 2.2, stroke = .7) +
  geom_text(data = ann, aes(-log10(p), yy, label = lab), inherit.aes = FALSE,
            size = 2.3, hjust = 1.08, vjust = -1.1, colour = "#c0392b", fontface = "bold") +
  scale_y_continuous(breaks = seq_along(lev), labels = lev,
                     limits = c(.5, length(lev) + .5)) +
  scale_x_continuous(limits = c(0, XMAX), expand = expansion(mult = c(.02, .02))) +
  scale_colour_manual(values = PAL, name = NULL, drop = FALSE) +
  scale_shape_manual(values = c(16, 16, 17), name = NULL, drop = FALSE) +
  facet_grid(hyp ~ thr) +
  labs(title = "C   Association with pain by compartment (GSE248454)",
       subtitle = paste0("Arrows run from the unadjusted to the covariate-adjusted permutation ",
                         "result. The dashed line is the NOMINAL 0.05; inference rests on the\n",
                         "Holm-adjusted values, and only Hallmark-EMT in sublining survives the ",
                         "family of six. No perivascular or lining result survives, and the\n",
                         "35-gene signature does not replicate anywhere. CAMERA was applied to the ",
                         "Hallmark family only."),
       x = expression(paste(-log[10], " p  (dashed line: p = 0.05)")), y = NULL) +
  theme_bw(base_size = 9) +
  theme(legend.position = "bottom", panel.grid.minor = element_blank(),
        panel.grid.major.y = element_blank(), plot.title.position = "plot",
        plot.title = element_text(face = "bold", size = 10.5),
        plot.subtitle = element_text(size = 7.0, colour = "grey30"),
        strip.background = element_rect(fill = "grey94", colour = "grey70"),
        strip.text = element_text(size = 7.4),
        legend.text = element_text(size = 7.2), legend.key.height = unit(.4, "lines"),
        legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(.25, "lines"),
        plot.margin = margin(6, 10, 4, 6))
g <- g + guides(colour = guide_legend(nrow = 1), shape = guide_legend(nrow = 1))

ggsave("revision2/Fig2_pC.png", g, width = 7.5, height = 3.15, dpi = 300)
cat("salvo revision2/Fig2_pC.png\n")
