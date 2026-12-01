# MASS and scales before tidyverse, so they do not mask dplyr::select(),
# purrr::discard() and readr::col_factor()
library(MASS)
library(scales)
library(tidyverse)
library(cowplot)
library(patchwork)
library(ggrepel)

# A: dotplot of ORF-level dPSI from the published MLN4924 analysis (Timms,
# et al., 2023) vs GPSW with twin peaks included (i.e. without twin peak
# filtering, as in the original analysis). Only ORFs present in both data sets.
# B: bin profiles of the barcodes of the ORFs labelled in A, with the barcodes
# kept by the original and by the GPSW read filter.

published <- read_csv("data/mln4924_timms.csv", show_col_types = FALSE) |>
  select(orf_id = ORF_ID, dpsi_published = deltaPSI_MLN4924)

input <- "data/MLN4924_vs_DMSO_gene.summary_with_twin_peaks.csv"
counts_file <- "data/MLN4924_counts-aggregated.tsv"
output <- "figures/Figure_3"

dir.create("figures", showWarnings = FALSE)
dir.create("session_info", showWarnings = FALSE)

hit_threshold <- 0.5 # |dPSI| hit threshold (hit_threshold in the workflow)
# Example ORFs labelled in A and shown in B (in this order). Chosen as ORFs
# near zero in one analysis and a hit in the other, whose published dPSI is
# reproduced by applying the original read filter to the GPSW counts
examples <- c("ioh42412", "ioh36731", "ioh4038") # HMSD, FGFR2, RAD51

# Read filters (sum of normalised reads over the six bins per condition).
# GPSW: > 100 in both conditions (sob_threshold in the workflow).
# Original: > 100 in DMSO and > 1 in MLN4924, as stated by Timms, et al.
sob_threshold <- 100
original_threshold_dmso <- 100
original_threshold_mln4924 <- 1

#### Data ####

gpsw <- read_csv(input, show_col_types = FALSE) |>
  distinct(orf_id, gene, dpsi_gpsw = delta_PSI_mean)

data <- inner_join(published, gpsw, by = "orf_id")

# Local point density from a 2D kernel density estimate, looked up at the
# nearest grid point; densest points are drawn last so they stay visible
dens <- kde2d(data$dpsi_published, data$dpsi_gpsw, n = 200)
data <- data |>
  mutate(
    density = dens$z[cbind(
      findInterval(dpsi_published, dens$x, all.inside = TRUE),
      findInterval(dpsi_gpsw, dens$y, all.inside = TRUE)
    )],
    density = density / max(density)
  ) |>
  arrange(density)

# Normalise each sample to the sample with the most reads, as in the
# workflow (barcodes without reads in any sample are removed first)
counts <- read_tsv(counts_file, show_col_types = FALSE)
bins <- names(counts)[str_detect(names(counts), "^(DMSO|MLN4924)_\\d$")]
counts <- counts |> filter(if_any(all_of(bins), \(x) x > 0))
totals <- colSums(counts[bins])
counts <- counts |>
  mutate(across(all_of(bins), \(x) round(x * max(totals) / sum(x))))

labelled <- data |>
  filter(orf_id %in% examples) |>
  arrange(match(orf_id, examples)) |>
  mutate(
    # Genes can have several ORFs, so the ORF ID is shown as well
    label = paste0(gene, " (", orf_id, ")")
  )

#### A: published vs GPSW dPSI ####

r <- cor(data$dpsi_published, data$dpsi_gpsw)
# Whole-number limits, so the capped axes cover all points
limits <- range(c(data$dpsi_published, data$dpsi_gpsw))
limits <- c(floor(limits[1]), ceiling(limits[2]))
breaks <- seq(limits[1], limits[2], 1)

p_a <- ggplot(data, aes(x = dpsi_published, y = dpsi_gpsw)) +
  geom_abline(
    slope = 1,
    intercept = 0,
    linetype = "dashed",
    colour = "grey50"
  ) +
  geom_hline(
    yintercept = c(-hit_threshold, hit_threshold),
    linetype = "dotted",
    colour = "grey70"
  ) +
  geom_vline(
    xintercept = c(-hit_threshold, hit_threshold),
    linetype = "dotted",
    colour = "grey70"
  ) +
  geom_point(aes(colour = density), size = 1.5, alpha = 0.8) +
  geom_point(data = labelled, shape = 21, size = 2.5, colour = "black") +
  geom_label_repel(
    data = labelled,
    aes(label = label),
    size = 3,
    fill = alpha("white", 0.8),
    linewidth = 0,
    label.padding = 0.1,
    min.segment.length = 0,
    box.padding = 0.6,
    seed = 1
  ) +
  scale_colour_viridis_c(
    limits = c(0, 1),
    breaks = c(0, 1),
    labels = c("low", "high")
  ) +
  # Number of ORFs and correlation in the empty top-left corner
  annotate(
    "text",
    x = limits[1],
    y = limits[2],
    label = sprintf(
      "n = %s ORFs\nPearson r = %.2f",
      format(nrow(data), big.mark = ","),
      r
    ),
    hjust = 0,
    vjust = 1,
    size = 3,
    lineheight = 0.9
  ) +
  labs(
    x = "ΔPSI (Timms, et al., 2023)",
    y = "ΔPSI (GPSW, no twin peak filtering)",
    colour = "Density"
  ) +
  coord_equal(xlim = limits, ylim = limits) +
  theme_cowplot(10) +
  theme(
    # Density legend inside the plot, in the empty bottom-right corner
    legend.position = "inside",
    legend.position.inside = c(0.97, 0.03),
    legend.justification = c(1, 0),
    legend.key.height = unit(0.4, "cm"),
    legend.key.width = unit(0.3, "cm"),
    legend.title = element_text(size = 9),
    legend.text = element_text(size = 8)
  ) +
  scale_x_continuous(breaks = breaks, guide = guide_axis(cap = "both")) +
  scale_y_continuous(breaks = breaks, guide = guide_axis(cap = "both"))

#### B: barcode bin profiles of the labelled ORFs ####

profiles <- counts |>
  filter(orf_id %in% labelled$orf_id) |>
  pivot_longer(
    all_of(bins),
    names_to = c("condition", "bin"),
    names_sep = "_",
    values_to = "reads"
  ) |>
  group_by(barcode_id, condition) |>
  mutate(sob = sum(reads), proportion = reads / sob) |>
  group_by(barcode_id) |>
  mutate(
    sob_dmso = sob[condition == "DMSO"][1],
    sob_mln4924 = sob[condition == "MLN4924"][1],
    psi = NA_real_
  ) |>
  ungroup() |>
  # PSI per barcode and condition
  group_by(barcode_id, condition) |>
  mutate(psi = sum(proportion * as.integer(bin))) |>
  ungroup() |>
  filter(sob_dmso > 0, sob_mln4924 > 0)

# Barcodes kept by each filter
profiles <- bind_rows(
  profiles |>
    mutate(
      filter = "Original read filter",
      kept = sob_dmso > original_threshold_dmso &
        sob_mln4924 > original_threshold_mln4924
    ),
  profiles |>
    mutate(
      filter = "GPSW read filter",
      kept = sob_dmso > sob_threshold & sob_mln4924 > sob_threshold
    )
) |>
  mutate(
    filter = factor(
      filter,
      levels = c("Original read filter", "GPSW read filter")
    )
  )

# Colour gradient per barcode within each ORF, as in Figure 4B
profiles <- profiles |>
  group_by(orf_id) |>
  mutate(
    barcode_number = dense_rank(barcode_id),
    n_barcodes = max(barcode_number)
  ) |>
  ungroup() |>
  mutate(
    colour = if_else(
      condition == "DMSO",
      seq_gradient_pal("black", "grey70", "Lab")(
        (barcode_number - 1) / pmax(n_barcodes - 1, 1)
      ),
      seq_gradient_pal("red4", "red", "Lab")(
        (barcode_number - 1) / pmax(n_barcodes - 1, 1)
      )
    ),
    # Bold strip labels (plotmath, so bold is set in the expression)
    orf = factor(
      orf_id,
      levels = labelled$orf_id,
      labels = paste0("bold('", labelled$gene, " (", labelled$orf_id, ")')")
    )
  )

# dPSI of the kept barcodes per ORF and filter (mean of barcode dPSIs)
dpsi_labels <- profiles |>
  filter(kept) |>
  distinct(orf, orf_id, filter, barcode_id, condition, psi) |>
  pivot_wider(names_from = condition, values_from = psi) |>
  group_by(orf, orf_id, filter) |>
  summarise(
    dpsi = mean(MLN4924 - DMSO),
    n = n(),
    .groups = "drop"
  ) |>
  mutate(text = sprintf("ΔPSI %.2f\n%d barcodes", dpsi, n))

# Invisible points to create the legend entries
legend_df <- tibble(
  bin = "1",
  proportion = 0,
  colour = c("#000000", "#8B0000")
)

# One row per ORF, with its gene and ORF ID in a strip left of the y axis;
# filter names only above the top row, axis titles only once
profile_row <- function(i) {
  o <- labelled$orf_id[i]
  first <- i == 1
  last <- i == nrow(labelled)
  middle <- i == ceiling(nrow(labelled) / 2)

  ggplot(
    filter(profiles, orf_id == o),
    aes(
      x = bin,
      y = proportion,
      group = interaction(barcode_id, condition),
      colour = colour,
      alpha = kept
    )
  ) +
    facet_grid(
      vars(orf),
      vars(filter),
      switch = "y",
      labeller = labeller(orf = label_parsed)
    ) +
    geom_line(linewidth = 0.5) +
    geom_point(size = 1.2) +
    geom_point(
      data = legend_df,
      aes(x = bin, y = proportion, colour = colour),
      size = 0,
      inherit.aes = FALSE
    ) +
    geom_text(
      data = filter(dpsi_labels, orf_id == o),
      aes(x = 0.6, y = 1, label = text),
      hjust = 0,
      vjust = 1,
      size = 2.8,
      lineheight = 0.9,
      colour = "black",
      inherit.aes = FALSE
    ) +
    scale_colour_identity(
      guide = "legend",
      breaks = c("#000000", "#8B0000"),
      labels = c("DMSO", "MLN4924"),
      name = "Treatment"
    ) +
    scale_alpha_manual(
      values = c(`TRUE` = 1, `FALSE` = 0.12),
      breaks = c(TRUE, FALSE),
      # The filters are minimum read counts per condition
      labels = c("Kept", "Removed\n(too few reads)"),
      name = "Barcode"
    ) +
    scale_y_continuous(
      limits = c(0, 1),
      breaks = c(0, 0.5, 1),
      guide = guide_axis(cap = "both")
    ) +
    scale_x_discrete(guide = guide_axis(cap = "both")) +
    labs(
      tag = if (first) "B" else NULL,
      x = if (last) "Bin" else NULL,
      y = if (middle) "Proportion of reads" else NULL
    ) +
    theme_cowplot(10) +
    theme(
      strip.background = element_blank(),
      strip.placement = "outside",
      strip.text.y.left = element_text(angle = 90),
      strip.text.x = if (first) element_text() else element_blank()
    )
}

p_b <- map(seq_len(nrow(labelled)), profile_row) |>
  wrap_plots(ncol = 1) +
  # Collect the legends of B only, so the density legend stays inside A
  plot_layout(guides = "collect")

#### C: read counts per bin of the HMSD barcodes ####

# Normalised reads per bin and condition, the sum per condition (which the
# read filters use), the barcode dPSI and whether each filter keeps the
# barcode
table_gene <- "HMSD"
table_orf <- labelled$orf_id[labelled$gene == table_gene]

reads <- counts |>
  filter(orf_id == table_orf) |>
  mutate(
    # Barcodes numbered 1 to n in the order of their IDs
    barcode = as.character(dense_rank(barcode_id)),
    sob_dmso = rowSums(pick(starts_with("DMSO_"))),
    sob_mln4924 = rowSums(pick(starts_with("MLN4924_"))),
    dpsi = as.vector(as.matrix(pick(starts_with("MLN4924_"))) %*% 1:6) /
      sob_mln4924 -
      as.vector(as.matrix(pick(starts_with("DMSO_"))) %*% 1:6) / sob_dmso,
    original = if_else(
      sob_dmso > original_threshold_dmso &
        sob_mln4924 > original_threshold_mln4924,
      "Kept",
      "Removed"
    ),
    gpsw = if_else(
      sob_dmso > sob_threshold & sob_mln4924 > sob_threshold,
      "Kept",
      "Removed"
    )
  )

# Table columns (x positions), with gaps between the column groups
columns <- tibble(
  column = c(
    "barcode",
    paste0("DMSO_", 1:6),
    "sob_dmso",
    paste0("MLN4924_", 1:6),
    "sob_mln4924",
    "dpsi",
    "original",
    "gpsw"
  ),
  header = c(
    "Barcode",
    1:6,
    "Sum",
    1:6,
    "Sum",
    "ΔPSI",
    "Original\nread filter",
    "GPSW\nread filter"
  ),
  x = c(0, 1:7 + 0.6, 1:7 + 8.2, 16.4, 18, 19.9)
)

cells <- reads |>
  mutate(
    across(c(all_of(bins), sob_dmso, sob_mln4924), as.character),
    dpsi = sprintf("%.2f", dpsi),
    row = row_number()
  ) |>
  select(row, all_of(columns$column)) |>
  pivot_longer(-row, names_to = "column", values_to = "text") |>
  left_join(columns, by = "column") |>
  mutate(
    fontface = if_else(str_starts(column, "sob_"), "bold", "plain"),
    colour = case_when(
      text == "Removed" ~ "grey60",
      str_starts(column, "MLN4924_|sob_mln4924") ~ "red4",
      .default = "black"
    )
  )

# Condition headers above the bins, as in B
groups <- tibble(
  label = c("DMSO", "MLN4924"),
  x = c(mean(columns$x[2:8]), mean(columns$x[9:15])),
  xmin = c(columns$x[2], columns$x[9]) - 0.4,
  xmax = c(columns$x[8], columns$x[15]) + 0.4,
  colour = c("black", "red4")
)
n_rows <- nrow(reads)
header_y <- 0
group_y <- -1.1

p_c <- ggplot() +
  geom_text(
    data = cells,
    aes(x = x, y = row, label = text, fontface = fontface, colour = colour),
    size = 3
  ) +
  geom_text(
    data = columns,
    aes(x = x, y = header_y + 0.4, label = header),
    # Bottom-aligned, so two-line headers stay above the line
    vjust = 0,
    size = 3,
    fontface = "bold",
    lineheight = 0.9
  ) +
  geom_text(
    data = groups,
    aes(x = x, y = group_y, label = label, colour = colour),
    size = 3,
    fontface = "bold"
  ) +
  geom_segment(
    data = groups,
    aes(x = xmin, xend = xmax, y = group_y + 0.5, yend = group_y + 0.5),
    linewidth = 0.3
  ) +
  # Lines below the headers and below the last row
  annotate(
    "segment",
    x = -0.6,
    xend = max(columns$x) + 0.8,
    y = c(header_y + 0.6, n_rows + 0.5),
    yend = c(header_y + 0.6, n_rows + 0.5),
    linewidth = 0.3
  ) +
  annotate(
    "text",
    x = -0.6,
    y = group_y - 1.1,
    label = paste0(table_gene, " (", table_orf, "), normalised reads per bin"),
    hjust = 0,
    size = 3,
    fontface = "bold"
  ) +
  scale_colour_identity() +
  scale_y_reverse() +
  coord_cartesian(clip = "off") +
  labs(tag = "C") +
  # Tag as in A and B, without axes
  theme_cowplot(10) +
  theme(
    axis.line = element_blank(),
    axis.ticks = element_blank(),
    axis.text = element_blank(),
    axis.title = element_blank()
  )

#### Combine and save ####

# Same thin axis lines and ticks in all panels (as in Figure 4)
axis_linewidth <- 0.3

p_top <- (p_a + labs(tag = "A")) +
  p_b +
  plot_layout(widths = c(1.15, 1)) &
  theme(
    axis.line = element_line(linewidth = axis_linewidth),
    axis.ticks = element_line(linewidth = axis_linewidth)
  )

p <- p_top / p_c + plot_layout(heights = c(5.2, 1.7))

ggsave(
  paste0(output, ".pdf"),
  p,
  width = 11,
  height = 6.9,
  device = cairo_pdf # Unicode (Δ) in the labels
)

# Save session info
writeLines(
  capture.output(sessionInfo()),
  "session_info/Figure_3.txt"
)
