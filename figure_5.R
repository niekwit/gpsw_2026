library(tidyverse)
library(cowplot)
library(patchwork)

# Recovery of known CRL substrates with and without twin peak filtering
# (twin_peaks_crl_substrates.R). Layout and style follow Figure 4 (figure_4.R)

# Run the analysis in its own environment, as the plot names are generic
crl <- new.env()
source("twin_peaks_crl_substrates.R", local = crl)

# The panels are designed with theme_cowplot(10); the figure is saved at
# 24 x 8.75 cm, so all text and points are scaled down by the same factor
base_size <- 7
shrink <- base_size / 10

# Same thin axis lines and ticks in all panels (as in Figures 3 and 4)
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

panels <- lapply(
  list(
    crl$p_a,
    crl$p_b,
    crl$p_c
  ),
  shrink_layers
)

p <- (panels[[1]] | panels[[2]] | panels[[3]]) +
  plot_annotation(tag_levels = "A") &
  theme(
    text = element_text(size = base_size),
    axis.text = element_text(size = base_size * 0.857),
    plot.subtitle = element_text(size = base_size * 0.857),
    plot.tag = element_text(size = 10, face = "bold"),
    axis.line = element_line(linewidth = axis_linewidth),
    axis.ticks = element_line(linewidth = axis_linewidth)
  )

ggsave(
  "figures/Figure_5.pdf",
  p,
  width = 24,
  height = 8.75,
  units = "cm",
  device = cairo_pdf # Unicode (Δ) in the labels
)

# Save session info
writeLines(
  capture.output(sessionInfo()),
  "session_info/Figure_5.txt"
)
