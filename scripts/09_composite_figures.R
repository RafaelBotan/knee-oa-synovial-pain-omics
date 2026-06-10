#!/usr/bin/env Rscript
# ==============================================================================
# 09_composite_figures.R
# Compose final multipanel figures from individual panels
# Uses magick for image composition (avoids re-running analysis code)
# v2: Reviewer feedback — improved layout, Figure 2 simplified, Figure 3 reordered
# ==============================================================================

suppressPackageStartupMessages(library(magick))

cat("=== Compositing Final Figures (v2) ===\n")

outdir <- "results/figures"
figdir <- outdir
suppdir <- file.path(outdir, "supplement")
dir.create(suppdir, showWarnings = FALSE, recursive = TRUE)

# Helper: stack images side by side
hstack <- function(...) {
    imgs <- list(...)
    image_append(do.call(c, imgs), stack = FALSE)
}

# Helper: stack images vertically
vstack <- function(...) {
    imgs <- list(...)
    image_append(do.call(c, imgs), stack = TRUE)
}

# Helper: resize to common height
match_height <- function(img, target_height) {
    info <- image_info(img)
    new_width <- round(info$width * target_height / info$height)
    image_resize(img, paste0(new_width, "x", target_height))
}

# Helper: resize to common width
match_width <- function(img, target_width) {
    info <- image_info(img)
    new_height <- round(info$height * target_width / info$width)
    image_resize(img, paste0(target_width, "x", new_height))
}

# Helper: add panel label with white background box for visibility
add_label <- function(img, label, x = 10, y = 10, size = 48) {
    # Add white background rectangle then black bold text
    img <- image_annotate(img, label, size = size, weight = 700,
                          location = paste0("+", x, "+", y),
                          color = "black", boxcolor = "white")
    img
}

# ==============================================================================
# Figure 1: Discovery (A: volcano, B: heatmap, C: hallmark GSEA)
# Reviewer: move C label away from axis text; give heatmap B more width
# Layout: Top row [A (40%) + B (60%)], Bottom row [C full width]
# ==============================================================================
cat("--- Figure 1: Discovery ---\n")

f1a <- image_read(file.path(figdir, "fig1a_volcano_discovery.png"))
f1b <- image_read(file.path(figdir, "fig1b_heatmap_discovery.png"))
f1c <- image_read(file.path(figdir, "fig1c_hallmark_gsea.png"))

# Normalize to common height for top row
h <- 900
f1a <- match_height(f1a, h)
f1b <- match_height(f1b, h)

# Add panel labels (C label offset right to avoid axis text overlap)
f1a <- add_label(f1a, "A")
f1b <- add_label(f1b, "B")
f1c <- add_label(f1c, "C", x = 50, y = 10)

# Top row: A + B
top_row <- hstack(f1a, f1b)

# Bottom: C stretched to match top row width
f1c_wide <- match_width(f1c, image_info(top_row)$width)

fig1 <- vstack(top_row, f1c_wide)
image_write(fig1, file.path(outdir, "Figure1_Discovery.png"), format = "png")
cat("Saved: Figure1_Discovery.png\n")

# ==============================================================================
# Figure 2: Cellular localization (A: UMAP, B: pain score)
# Reviewer: simplify to 2 panels; DUSP4 moves to supplement
# Layout: [A | B] side by side, larger
# ==============================================================================
cat("--- Figure 2: Cellular Localization ---\n")

f2a <- image_read(file.path(figdir, "fig2a_umap_subsets.png"))
f2b <- image_read(file.path(figdir, "fig2b_pain_by_subset.png"))

h <- 900
f2a <- match_height(f2a, h)
f2b <- match_height(f2b, h)

f2a <- add_label(f2a, "A")
f2b <- add_label(f2b, "B")

fig2 <- hstack(f2a, f2b)
image_write(fig2, file.path(outdir, "Figure2_Localization.png"), format = "png")
cat("Saved: Figure2_Localization.png\n")

# Move DUSP4 panels to supplement
cat("--- Supplementary Figure S1: DUSP4 ---\n")
f2c_violin <- image_read(file.path(figdir, "fig2c_dusp4_violin.png"))
f2c_feature <- image_read(file.path(figdir, "fig2c_dusp4_featureplot.png"))

h_supp <- 700
f2c_violin <- match_height(f2c_violin, h_supp)
f2c_feature <- match_height(f2c_feature, h_supp)

f2c_violin <- add_label(f2c_violin, "A")
f2c_feature <- add_label(f2c_feature, "B")

figS1 <- hstack(f2c_violin, f2c_feature)
image_write(figS1, file.path(suppdir, "FigureS1_DUSP4.png"), format = "png")
cat("Saved: supplement/FigureS1_DUSP4.png\n")

# ==============================================================================
# Figure 3: ACP mechanism
# Reviewer: redesign — reorder for clarity
# New layout:  A = NES comparison (fibroblast vs macrophage) — the key message
#              B = Heatmap of pain gene fold-changes in fibroblasts
#              C = Leading-edge gene reversal (23/35 vs 2/35)
# Layout: [A] top, [B | C] bottom row
# ==============================================================================
cat("--- Figure 3: ACP Mechanism (redesigned) ---\n")

# Redesigned: A=NES bar (new), B=original heatmap (works well), C=reversal summary (new)
f3a <- image_read(file.path(figdir, "fig3a_nes_redesign.png"))
f3b <- image_read(file.path(figdir, "fig3a_acp_heatmap.png"))  # original heatmap
f3c <- image_read(file.path(figdir, "fig3c_reversal_redesign.png"))

# Layout: Left column [A over C], Right [B heatmap full height]
# Heatmap is naturally tall — give it the right side
h_b <- image_info(f3b)$height
h_half <- round(h_b / 2)

f3a <- match_height(f3a, h_half)
f3c <- match_height(f3c, h_half)

# Equalize widths of A and C
w_left <- max(image_info(f3a)$width, image_info(f3c)$width)
f3a <- match_width(f3a, w_left)
f3c <- match_width(f3c, w_left)

f3a <- add_label(f3a, "A")
f3c <- add_label(f3c, "C")

left_col <- vstack(f3a, f3c)

# Match heatmap height to left column
f3b <- match_height(f3b, image_info(left_col)$height)
f3b <- add_label(f3b, "B")

fig3 <- hstack(left_col, f3b)
image_write(fig3, file.path(outdir, "Figure3_ACP.png"), format = "png")
cat("Saved: Figure3_ACP.png\n")

# ==============================================================================
# Figure 4: Biological context (A: dissociation, B: dual correlation, C: partial)
# Reviewer: keep; fix dual-color explanation or remove color coding in B
# Layout: [A] top, [B] middle, [C] bottom — all same width
# ==============================================================================
cat("--- Figure 4: Biological Context ---\n")

f4a <- image_read(file.path(figdir, "fig4a_disease_dissociation.png"))
f4b <- image_read(file.path(figdir, "fig4b_dual_correlation.png"))
f4c <- image_read(file.path(figdir, "fig4c_partial_effect.png"))

# Use a common target width (based on the widest panel)
target_w <- max(image_info(f4a)$width, image_info(f4b)$width, image_info(f4c)$width)
target_w <- min(target_w, 2400)  # cap at reasonable width

f4a <- match_width(f4a, target_w)
f4b <- match_width(f4b, target_w)
f4c <- match_width(f4c, target_w)

f4a <- add_label(f4a, "A")
f4b <- add_label(f4b, "B")
f4c <- add_label(f4c, "C")

fig4 <- vstack(f4a, f4b, f4c)
image_write(fig4, file.path(outdir, "Figure4_Context.png"), format = "png")
cat("Saved: Figure4_Context.png\n")

cat("\n=== ALL COMPOSITE FIGURES DONE (v2) ===\n")
