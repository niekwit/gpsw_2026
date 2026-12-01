library(tidyverse)
library(cowplot)
library(patchwork)

# Combines the twin peak precision analyses into one figure:
# top row: dPSI and example profiles with/without twin peaks (Figure 4A/B,
#   twin_peaks_examples.R)
# bottom row: within-ORF barcode consistency (twin_peaks_consistency.R)
# Recovery of known CRL substrates is Figure 5 (figure_5.R)

# Run each analysis in its own environment, as they use the same plot names
examples <- new.env()
source("twin_peaks_examples.R", local = examples)

consistency <- new.env()
source("twin_peaks_consistency.R", local = consistency)

# The panels are designed with theme_cowplot(10); the figure is saved at
# 24 x 17.5 cm, so all text and points are scaled down by the same factor
base_size <- 7
shrink <- base_size / 10

# Same thin axis lines and ticks in all panels (as in Figure 3)
axis_linewidth <- 0.3

# Scale fixed sizes of points and text/label layers (in mm, not set by theme)
shrink_layers <- function(p) {
  p$layers <- lapply(p$layers, \(l) {
    if (!is.null(l$aes_params$size)) {
      l$aes_params$size <- l$aes_params$size * shrink
    }
    l
  })
  p
}

# Shared text sizes and line widths. Set on each panel rather than with
# `& theme()` on the patchwork, which does not reach the wrapped panel B
figure_theme <- theme(
  text = element_text(size = base_size),
  axis.text = element_text(size = base_size * 0.857),
  plot.subtitle = element_text(size = base_size * 0.857),
  plot.tag = element_text(size = 10, face = "bold"),
  axis.line = element_line(linewidth = axis_linewidth),
  axis.ticks = element_line(linewidth = axis_linewidth)
)

panels <- lapply(
  list(
    examples$p_a,
    examples$p_b,
    consistency$p_a,
    consistency$p_b_plot,
    consistency$p_c
  ),
  \(p) shrink_layers(p) + figure_theme
)

# B is not aligned with A, so its plots can use the space next to the title
# and subtitle of A. The wrapped panel needs the tag style set on the wrapper,
# and is made wider as its legend is now part of the panel
p <- ((panels[[1]] |
  wrap_elements(full = panels[[2]]) + figure_theme) +
  plot_layout(widths = c(1, 1.25))) /
  (panels[[3]] | panels[[4]] | panels[[5]]) +
  plot_annotation(tag_levels = "A")

ggsave(
  "figures/Figure_4.pdf",
  p,
  width = 24,
  height = 17.5,
  units = "cm",
  device = cairo_pdf # Unicode (Δ) in the labels
)

# Save session info
writeLines(
  capture.output(sessionInfo()),
  "session_info/Figure_4.txt"
)
