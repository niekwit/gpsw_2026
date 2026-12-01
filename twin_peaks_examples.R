# scales before tidyverse, so it does not mask purrr::discard() and
# readr::col_factor()
library(scales)
library(tidyverse)
library(cowplot)
library(ggrepel)

# Example panels for the combined twin peak figure, built from the same
# barcode data as the other twin peak analyses, so all panels come from one
# run. A follows ddPSI.R, B is Figure 4B (figure_4.R).
# ORF-level dPSI with twin peaks included is the mean over all barcodes,
# which is what the workflow computes with exclude_twin_peaks: False.

barcodes <- read_csv(
  "data/MLN4924_vs_DMSO_barcode.summary.csv",
  show_col_types = FALSE
)

#### A: dPSI difference, twin peaks included vs excluded (ddPSI.R) ####

cutoff <- 0.5

# Genes shown in the profile plots (B)
genes <- c("CAPZA1", "RILP", "CALCOCO1")

ddPSI <- barcodes |>
  group_by(orf_id, gene) |>
  summarise(
    twin_peaks_included_FALSE = first(delta_PSI_mean),
    twin_peaks_included_TRUE = mean(deltaPSI),
    .groups = "drop"
  ) |>
  mutate(
    deltaPSI_difference = twin_peaks_included_TRUE - twin_peaks_included_FALSE,
    # Order once here so every plot layer shares the same x positions
    name = fct_reorder(paste(gene, orf_id, sep = "_"), deltaPSI_difference),
    # |dPSI| passes the cutoff in one analysis but not the other
    crosses_cutoff = (abs(twin_peaks_included_FALSE) > cutoff) !=
      (abs(twin_peaks_included_TRUE) > cutoff)
  )

# Label the flagged genes with the largest change at each end
flagged <- filter(ddPSI, crosses_cutoff, !gene %in% genes)
to_label <- bind_rows(
  slice_min(flagged, deltaPSI_difference, n = 5),
  slice_max(flagged, deltaPSI_difference, n = 5)
)
gene_labels <- filter(ddPSI, gene %in% genes)

# All labels in one repel layer, so they avoid each other; the example ORFs
# shown in (B) are boxed. Labels are pushed from the ends of the curve
# towards the empty middle of the plot
all_labels <- bind_rows(
  mutate(to_label, example = FALSE),
  mutate(gene_labels, example = TRUE)
) |>
  mutate(nudge = if_else(deltaPSI_difference < 0, 1500, -1000))

# Labels of one end of the curve, stacked in a column (moving only
# vertically), so they keep the order of their points and the segments do
# not cross; ylim keeps the column clear of the curve and the annotation
label_column <- function(labels, ylim) {
  geom_label_repel(
    data = labels,
    aes(label = gene, linewidth = example),
    size = 2.5,
    nudge_x = labels$nudge,
    direction = "y",
    hjust = if_else(labels$nudge > 0, 0, 1),
    ylim = ylim,
    fill = NA,
    label.padding = 0.15,
    box.padding = 0.2,
    force = 3,
    min.segment.length = 0,
    segment.color = "grey50",
    max.overlaps = Inf,
    seed = 1
  )
}

# x positions of the contiguous block of ORFs with ddPSI = 0, i.e. without
# twin peaks (tolerance guards against floating point noise)
zero_pos <- which(
  levels(ddPSI$name) %in%
    ddPSI$name[abs(ddPSI$deltaPSI_difference) < 1e-8]
)
zero_start <- min(zero_pos) - 0.5
zero_end <- max(zero_pos) + 0.5

# Round limits out to the next 0.5 so the capped axis spans all points
y_limits <- c(
  floor(min(ddPSI$deltaPSI_difference) / 0.5) * 0.5,
  ceiling(max(ddPSI$deltaPSI_difference) / 0.5) * 0.5
)

p_a <- ggplot(ddPSI, aes(x = name, y = deltaPSI_difference)) +
  geom_vline(
    xintercept = c(zero_start, zero_end),
    linetype = "dotted"
  ) +
  annotate(
    "text",
    x = (zero_start + zero_end) / 2,
    y = y_limits[2],
    label = paste0(
      "ΔΔPSI = 0 (no twin peaks)\nn = ",
      format(length(zero_pos), big.mark = ",")
    ),
    vjust = 1,
    size = 3
  ) +
  # One layer so all points share the x order; sorting draws red on top
  geom_point(
    data = arrange(ddPSI, crosses_cutoff),
    aes(colour = crosses_cutoff),
    size = 1.5,
    alpha = 0.7
  ) +
  scale_colour_manual(
    values = c(`FALSE` = "grey70", `TRUE` = "#ff0000"),
    guide = "none"
  ) +
  # Left end: column right of the curve, below it (y <= -0.35)
  label_column(filter(all_labels, deltaPSI_difference < 0), c(NA, -0.35)) +
  # Right end: column left of the curve, below the "ddPSI = 0" annotation
  label_column(filter(all_labels, deltaPSI_difference > 0), c(0, 0.75)) +
  # Border only around the example ORFs shown in (B)
  scale_linewidth_manual(
    values = c(`FALSE` = 0, `TRUE` = 0.4),
    guide = "none"
  ) +
  labs(
    title = "ΔPSI difference, twin peaks included vs excluded",
    subtitle = paste0(
      "Red: |ΔPSI| crosses ",
      cutoff,
      " in only one analysis (n = ",
      sum(ddPSI$crosses_cutoff),
      ")"
    ),
    x = "ORFs, ranked by ΔΔPSI",
    y = "ΔΔPSI (ΔPSI Twin Peaks Included -\nΔPSI Twin Peaks Excluded)"
  ) +
  theme_cowplot(10) +
  theme(
    plot.subtitle = element_text(size = 9),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.line.x = element_blank()
  ) +
  scale_x_discrete(expand = expansion(mult = c(0.02, 0.02))) +
  scale_y_continuous(
    limits = y_limits,
    breaks = seq(y_limits[1], y_limits[2], by = 0.5),
    expand = expansion(mult = c(0.05, 0)),
    guide = guide_axis(cap = "both")
  )

#### B: bin profiles of example genes ####

# Same style as Figure 3B: one row per ORF with its gene and ORF ID in a strip
# left of the y axis, one column per analysis, excluded barcodes faded

example_orfs <- ddPSI |>
  filter(gene %in% genes) |>
  mutate(gene = factor(gene, levels = genes)) |>
  arrange(gene) |>
  mutate(gene = as.character(gene))

example_barcodes <- barcodes |>
  filter(orf_id %in% example_orfs$orf_id) |>
  select(
    barcode_id,
    orf_id,
    gene,
    matches("^(DMSO|MLN4924)_\\d$"),
    twin_peaks,
    deltaPSI
  )

# Twin peaks included: all barcodes count. Twin peaks excluded: twin peak
# barcodes are not used (shown faded)
profiles <- bind_rows(
  example_barcodes |>
    mutate(analysis = "Twin peaks included", kept = TRUE),
  example_barcodes |>
    mutate(analysis = "Twin peaks excluded", kept = !twin_peaks)
) |>
  mutate(
    analysis = factor(
      analysis,
      levels = c("Twin peaks included", "Twin peaks excluded")
    )
  )

# dPSI of the kept barcodes per ORF and analysis (mean of barcode dPSIs)
dpsi_labels <- profiles |>
  filter(kept) |>
  group_by(orf_id, analysis) |>
  summarise(dpsi = mean(deltaPSI), n = n(), .groups = "drop") |>
  mutate(text = sprintf("ΔPSI %.2f\n%d barcodes", dpsi, n))

# Colour gradient per barcode within each ORF, as in Figure 3B
profiles <- profiles |>
  pivot_longer(
    matches("^(DMSO|MLN4924)_\\d$"),
    names_to = c("condition", "bin"),
    names_sep = "_",
    values_to = "proportion"
  ) |>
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
    )
  )

# Bold italic gene names as strip labels (plotmath, so the font face is set
# in the expression); the ORF ID is left out to keep the strips narrow
orf_levels <- paste0("bolditalic('", example_orfs$gene, "')")
orf_label <- \(x) {
  factor(
    x,
    levels = example_orfs$orf_id,
    labels = orf_levels
  )
}
profiles <- mutate(profiles, orf = orf_label(orf_id))
dpsi_labels <- mutate(dpsi_labels, orf = orf_label(orf_id))

# Invisible points to create the legend entries
legend_df <- tibble(
  bin = "1",
  proportion = 0,
  colour = c("#000000", "#8B0000")
)

p_b <- ggplot(
  profiles,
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
    vars(analysis),
    switch = "y",
    # x axis under every row, as in Figure 3B
    axes = "all_x",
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
    data = dpsi_labels,
    aes(x = 0.6, y = 1, label = text),
    hjust = 0,
    vjust = 1,
    size = 3.2,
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
    labels = c("Kept", "Excluded (twin peaks)"),
    name = "Barcode"
  ) +
  scale_y_continuous(
    limits = c(0, 1),
    breaks = c(0, 0.5, 1),
    guide = guide_axis(cap = "both")
  ) +
  scale_x_discrete(guide = guide_axis(cap = "both")) +
  labs(x = "Bin", y = "Proportion of reads") +
  theme_cowplot(10) +
  theme(
    strip.background = element_blank(),
    strip.placement = "outside",
    strip.text.y.left = element_text(angle = 90)
  )
