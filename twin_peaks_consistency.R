library(tidyverse)
library(cowplot)
library(patchwork)

# Tests whether twin peak filtering improves within-ORF barcode consistency.
# Barcodes of the same ORF are independent measurements of the same protein,
# so they should agree on deltaPSI.
#
# A: Are twin peak barcodes outliers relative to their sibling barcodes?
# B: Does removing them reduce within-ORF deltaPSI SD more than removing
#    the same number of randomly chosen barcodes from the same ORF?

set.seed(42)
n_perm <- 1000
bc_threshold <- 2 # Minimum barcodes per ORF (as in the workflow)

barcodes <- read_csv(
  "data/MLN4924_vs_DMSO_barcode.summary.csv",
  show_col_types = FALSE
) |>
  select(barcode_id, orf_id, gene, twin_peaks, deltaPSI)

#### A: Leave-one-out deviation from sibling barcodes ####

# Reference for every barcode is the median deltaPSI of the other
# non-twin peak barcodes of its ORF, so twin peak barcodes never
# contaminate the reference. Requires at least 3 non-twin peak barcodes
# so each non-twin peak barcode still has 2 siblings to compare against.
loo <- barcodes |>
  group_by(orf_id) |>
  filter(any(twin_peaks), sum(!twin_peaks) >= 3) |>
  mutate(
    reference = map_dbl(
      row_number(),
      \(i) median(deltaPSI[!twin_peaks & row_number() != i])
    ),
    deviation = abs(deltaPSI - reference)
  ) |>
  ungroup()

# Paired per ORF: mean deviation of twin peak vs non-twin peak barcodes
loo_orf <- loo |>
  group_by(orf_id, twin_peaks) |>
  summarise(deviation = mean(deviation), .groups = "drop") |>
  pivot_wider(names_from = twin_peaks, values_from = deviation) |>
  rename(twin = `TRUE`, non_twin = `FALSE`)

test_a <- wilcox.test(
  loo_orf$twin,
  loo_orf$non_twin,
  paired = TRUE,
  conf.int = TRUE
)

#### B: Twin peak removal vs random removal ####

# ORFs where removing twin peak barcodes leaves enough barcodes for an SD
sd_orfs <- barcodes |>
  group_by(orf_id) |>
  filter(any(twin_peaks), sum(!twin_peaks) >= bc_threshold) |>
  summarise(
    dpsi = list(deltaPSI),
    twin = list(twin_peaks),
    n = n(),
    k = sum(twin_peaks),
    sd_all = sd(deltaPSI),
    sd_filtered = sd(deltaPSI[!twin_peaks])
  )

# For each ORF, SD after removing k random barcodes (n_perm draws)
sd_null <- map2(sd_orfs$dpsi, sd_orfs$k, \(x, k) {
  replicate(n_perm, sd(x[-sample.int(length(x), k)]))
}) |>
  do.call(what = rbind) # ORFs x permutations

# Global statistic: median within-ORF SD across ORFs
obs_stat <- median(sd_orfs$sd_filtered)
null_stat <- apply(sd_null, 2, median)
p_b <- (1 + sum(null_stat <= obs_stat)) / (1 + n_perm)

# Per-ORF: fraction of random removals that do better (mid-p, ties count
# half, as ORFs with few barcodes have few distinct removals).
# Uniform under the null; skewed towards 0 if twin peak removal helps.
ties <- abs(sd_null - sd_orfs$sd_filtered) < 1e-12
sd_orfs$perm_quantile <- rowMeans(sd_null < sd_orfs$sd_filtered & !ties) +
  0.5 * rowMeans(ties)
test_c <- wilcox.test(sd_orfs$perm_quantile, mu = 0.5)

#### Report ####

stats <- tibble(
  test = c(
    "A: deviation twin vs non-twin (paired Wilcoxon)",
    "B: median within-ORF SD, twin removal vs random removal (permutation)",
    "C: per-ORF fraction of random removals doing better (Wilcoxon vs 0.5)"
  ),
  n_orfs = c(nrow(loo_orf), nrow(sd_orfs), nrow(sd_orfs)),
  observed = c(
    median(loo_orf$twin - loo_orf$non_twin),
    obs_stat,
    median(sd_orfs$perm_quantile)
  ),
  null_or_reference = c(0, median(null_stat), 0.5),
  p_value = c(test_a$p.value, p_b, test_c$p.value)
)
print(stats, width = Inf)
write_csv(stats, "figures/twin_peaks_consistency_stats.csv")

#### Plots ####

# Style follows figures/v2/Figure_4 (figure_4.R)
# Statistics go in a plain subtitle, keeping the panel free
stat_label <- function(label) {
  list(
    labs(subtitle = str_replace_all(label, "\n", ", ")),
    theme(plot.subtitle = element_text(size = 9))
  )
}

# y axis that spans the full panel height, so no data falls outside it and
# panels in a row have equal axes. Limits: the plotted values rounded out to
# `step` (default: to the nearest breaks); ticks at `breaks` (default: round
# values within the limits)
full_y_axis <- function(values, n = 5, step = NULL, breaks = NULL) {
  values <- range(values, na.rm = TRUE)
  if (is.null(step)) {
    limits <- range(pretty(values, n = n))
  } else {
    limits <- c(floor(values[1] / step), ceiling(values[2] / step)) * step
  }
  if (is.null(breaks)) {
    breaks <- pretty(limits, n = n)
    breaks <- breaks[breaks >= limits[1] - 1e-9 & breaks <= limits[2] + 1e-9]
  }
  scale_y_continuous(
    limits = limits,
    breaks = breaks,
    expand = expansion(0)
  )
}

# A: paired deviations per ORF
p_a <- loo_orf |>
  pivot_longer(c(non_twin, twin), names_to = "type", values_to = "deviation") |>
  mutate(
    type = factor(
      type,
      levels = c("non_twin", "twin"),
      labels = c("No Twin Peaks", "Twin Peaks")
    )
  ) |>
  ggplot(aes(x = type, y = deviation)) +
  geom_line(aes(group = orf_id), colour = "grey85", linewidth = 0.2) +
  geom_boxplot(
    aes(fill = type),
    width = 0.4,
    outlier.shape = NA,
    alpha = 0.7
  ) +
  scale_fill_manual(
    values = c("grey50", "#ff0000"),
    guide = "none"
  ) +
  stat_label(paste0(
    "n = ",
    nrow(loo_orf),
    " ORFs\npaired Wilcoxon p ",
    format.pval(test_a$p.value, digits = 2) |> str_replace("^(?=\\d)", "= ")
  )) +
  labs(
    title = "Deviation from sibling barcodes",
    x = NULL,
    y = "|ΔPSI - median ΔPSI of\nother non-twin peak barcodes|"
  ) +
  theme_cowplot(10) +
  theme(axis.line.x = element_blank(), axis.ticks.x = element_blank()) +
  scale_x_discrete(guide = guide_axis(cap = "both")) +
  full_y_axis(c(0, loo_orf$non_twin, loo_orf$twin), step = 0.5)

# B: null distribution of the global statistic
p_b_plot <- ggplot(tibble(stat = null_stat), aes(x = stat)) +
  geom_histogram(bins = 40, fill = "#000000", alpha = 0.7, colour = "white") +
  geom_vline(xintercept = obs_stat, colour = "#ff0000", linetype = "dashed") +
  annotate(
    "text",
    x = obs_stat,
    y = Inf,
    label = "Twin peaks\nremoved",
    hjust = -0.1,
    vjust = 1.2,
    colour = "#ff0000",
    size = 3
  ) +
  stat_label(paste0(
    "n = ",
    nrow(sd_orfs),
    " ORFs, ",
    n_perm,
    " permutations\np ",
    format.pval(p_b, digits = 2, eps = 1 / n_perm) |>
      str_replace("^(?=\\d)", "= ")
  )) +
  labs(
    title = "Twin peak vs random removal",
    x = "Median within-ORF ΔPSI SD",
    y = "Permutations"
  ) +
  theme_cowplot(10) +
  # Axis from the observed statistic to the null distribution, rounded out to
  # 0.05, so the capped axis covers both (set on the coordinates, so the
  # histogram bins are still based on the null distribution only)
  coord_cartesian(
    xlim = c(
      floor(min(obs_stat, null_stat) * 20) / 20,
      ceiling(max(obs_stat, null_stat) * 20) / 20
    )
  ) +
  scale_x_continuous(
    breaks = seq(
      floor(min(obs_stat, null_stat) * 20) / 20,
      ceiling(max(obs_stat, null_stat) * 20) / 20,
      by = 0.05
    ),
    guide = guide_axis(cap = "both")
  ) +
  NULL
# Axis up to the highest histogram bar
p_b_plot <- p_b_plot + full_y_axis(c(0, layer_data(p_b_plot, 1)$count), n = 4)

# C: per-ORF permutation quantiles (uniform under the null)
p_c <- ggplot(sd_orfs, aes(x = perm_quantile)) +
  geom_histogram(
    breaks = seq(0, 1, 0.05),
    fill = "#000000",
    alpha = 0.7,
    colour = "white"
  ) +
  geom_hline(
    yintercept = nrow(sd_orfs) / 20,
    linetype = "dashed",
    colour = "grey50"
  ) +
  annotate(
    "text",
    x = 1,
    y = nrow(sd_orfs) / 20,
    label = "Expected under null",
    hjust = 1,
    vjust = -0.5,
    colour = "grey50",
    size = 3
  ) +
  stat_label(paste0(
    "Wilcoxon p ",
    format.pval(test_c$p.value, digits = 2) |> str_replace("^(?=\\d)", "= ")
  )) +
  labs(
    title = "Per-ORF comparison with random removal",
    x = "Fraction of random removals with\nlower SD than twin peak removal",
    y = "ORFs"
  ) +
  theme_cowplot(10) +
  scale_x_continuous(guide = guide_axis(cap = "both")) +
  NULL
p_c <- p_c +
  full_y_axis(
    c(0, layer_data(p_c, 1)$count),
    step = 100,
    breaks = seq(0, 700, 100)
  )

p <- (p_a | p_b_plot | p_c) +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(size = 14, face = "bold"))

ggsave(
  "figures/twin_peaks_consistency.pdf",
  p,
  width = 15,
  height = 5,
  device = cairo_pdf # Unicode (Δ) in the labels
)

# Save session info
writeLines(
  capture.output(sessionInfo()),
  "session_info/twin_peaks_consistency.txt"
)
