# gridExtra and scales before tidyverse, so they do not mask
# dplyr::combine(), purrr::discard() and readr::col_factor()
library(grid)
library(gridExtra)
library(gtable)
library(scales)
library(tidyverse)
library(cowplot)
library(patchwork)

# Supplementary Figure S1: sensitivity of twin peak filtering to its ratio
# threshold (twin_peaks_sensitivity.R).
# A: ORFs whose hit status changes against the ratio threshold
# B: table of the other metrics for selected thresholds

# Run the analysis in its own environment, as in figure_5.R
sensitivity <- new.env()
source("twin_peaks_sensitivity.R", local = sensitivity)
results <- sensitivity$results
default_ratio <- 0.3

# A: hit calls affected by twin peak removal, against the ratio threshold
# (top axis: fraction of barcodes flagged; dashed line: default threshold)
# B: table of all other metrics for selected thresholds

# Top axis starts at the lowest threshold (0.05), so the capped axis covers
# all points
top_breaks <- c(0.05, 0.3, 0.5, 0.7)
flagged_at <- results$barcodes_flagged[match(top_breaks, results$ratio)]

p_hits <- ggplot(results, aes(ratio, hits_changed)) +
  geom_vline(
    xintercept = default_ratio,
    linetype = "dashed",
    colour = "grey50"
  ) +
  geom_line(linewidth = 0.5) +
  geom_point(size = 1.5) +
  labs(
    title = "ORFs whose hit status changes (|dPSI| >= 0.5)",
    x = "Ratio threshold (second / highest bin)",
    y = "ORFs"
  ) +
  # Bottom axis from 0, so the capped axis covers the first point (0.05)
  scale_x_continuous(
    limits = c(0, 0.7),
    breaks = round(seq(0, 0.7, 0.1), 1),
    guide = guide_axis(cap = "both"),
    sec.axis = dup_axis(
      breaks = top_breaks,
      labels = label_percent(1)(flagged_at),
      name = "Barcodes flagged as twin peaks"
    )
  ) +
  # Axis from 0 to the next 50 above the data, so no point lies beyond it
  scale_y_continuous(
    limits = c(0, ceiling(max(results$hits_changed) / 50) * 50),
    breaks = seq(0, 1000, 50),
    expand = expansion(0),
    guide = guide_axis(cap = "both")
  ) +
  theme_cowplot(9) +
  theme(
    plot.title = element_text(size = 9),
    axis.line = element_line(linewidth = 0.3),
    axis.ticks = element_line(linewidth = 0.3)
  )

# AUC gain with p-value, e.g. "+0.029 (p = 0.04)"; true minus sign
format_gain <- function(gain, p) {
  p_text <- if_else(p < 0.01, sprintf("%.3f", p), sprintf("%.2f", p))
  sprintf("%+.3f (p = %s)", gain, p_text) |> str_replace("^-", "\u2212")
}

table_data <- results |>
  filter(ratio %in% round(seq(0.1, 0.7, 0.1), 2)) |>
  transmute(
    `Ratio` = if_else(
      ratio == default_ratio,
      sprintf("%.2f (default)", ratio),
      sprintf("%.2f", ratio)
    ),
    `Barcodes\nflagged` = label_percent(1)(barcodes_flagged),
    `ORFs\nlost` = label_comma()(orfs_lost),
    `SD reduction\nvs random` = label_percent(1)(sd_gain_vs_random),
    `CRL AUC gain,\nall ORFs` = format_gain(auc_all_gain, auc_all_p),
    `CRL AUC gain,\ntwin peak ORFs` = format_gain(auc_twin_gain, auc_twin_p),
    `Non-CRL\nAUC gain` = format_gain(control_auc_gain, control_auc_p)
  )

# Default row in bold (core font faces are given column by column)
is_default <- results$ratio[results$ratio %in% round(seq(0.1, 0.7, 0.1), 2)] ==
  default_ratio
faces <- rep(if_else(is_default, "bold", "plain"), times = ncol(table_data))
table_theme <- ttheme_minimal(
  base_size = 8,
  core = list(
    fg_params = list(fontface = faces, hjust = 1, x = 0.95),
    padding = unit(c(4, 3), "mm")
  ),
  colhead = list(
    fg_params = list(fontface = "bold", hjust = 1, x = 0.95),
    padding = unit(c(4, 3), "mm")
  )
)
table_grob <- tableGrob(
  table_data,
  rows = NULL,
  theme = table_theme
)
# Rules above and below the header and below the last row
rule <- \(y) {
  segmentsGrob(
    x0 = 0,
    x1 = 1,
    y0 = y,
    y1 = y,
    gp = gpar(lwd = 0.8)
  )
}
n_rows <- nrow(table_grob)
table_grob <- table_grob |>
  gtable_add_grob(rule(1), t = 1, l = 1, r = ncol(table_grob)) |>
  gtable_add_grob(rule(0), t = 1, l = 1, r = ncol(table_grob)) |>
  gtable_add_grob(rule(0), t = n_rows, l = 1, r = ncol(table_grob))

# Place the table at the left of the panel instead of centring it
table_left <- grobTree(
  table_grob,
  vp = viewport(
    x = unit(0, "npc"),
    width = sum(table_grob$widths),
    just = "left"
  )
)

p <- (p_hits + plot_spacer() + plot_layout(widths = c(1, 0.6))) /
  wrap_elements(full = table_left) +
  plot_layout(heights = c(1, 0.9)) +
  # Methods details (bin gap, AUC gain, non-CRL set) go in the figure legend
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(size = 11, face = "bold"))

ggsave(
  "figures/Supplementary_Figure_S1.pdf",
  p,
  width = 9,
  height = 6.5,
  device = cairo_pdf
)

# Save session info
writeLines(
  capture.output(sessionInfo()),
  "session_info/Supplementary_Figure_S1.txt"
)
