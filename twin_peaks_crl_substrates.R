library(tools)
library(tidyverse)
library(cowplot)
library(patchwork)
library(pROC)

# Tests whether twin peak filtering improves recovery of known biology.
# MLN4924 inhibits neddylation and thereby all cullin-RING ligases (CRLs),
# so known CRL substrates should be stabilised (deltaPSI > 0).
#
# Reference: literature-curated human E3-substrate pairs from UbiBrowser 2.0
# (http://ubibrowser.bio-it.cn), independent of this screen.
# Control: substrates of HECT E3s and the APC/C, which do not depend on
# neddylation and should not be (as strongly) recovered.
#
# ORF-level deltaPSI is computed from the same barcodes with and without
# twin peak barcodes, so both rankings cover the same ORFs.

#### Reference sets ####

# Downloaded if missing; the MD5 check ensures the same database version
# (downloaded 2026-10-02) is used
ubi_file <- "data/ubibrowser_literature.E3.txt.gz"
ubi_url <- paste0(
  "http://ubibrowser.bio-it.cn/ubibrowser_v3/Public/download/literature/",
  "literature.E3.txt.gz"
)
if (!file.exists(ubi_file)) {
  dir.create("data", showWarnings = FALSE)
  download.file(ubi_url, ubi_file, mode = "wb")
}
stopifnot(unname(md5sum(ubi_file)) == "cf615a483201653fa82e39caff7d00fc")

ubi <- read_tsv(
  ubi_file,
  show_col_types = FALSE
) |>
  filter(str_trim(species) == "H.sapiens") |>
  select(e3 = `Gene Symbol (E3)`, substrate = `Gene Symbol (Substrate)`, E3TYPE)

# CRL substrate receptor classes (CUL1: F-box, CUL3: BTB, CUL4: DWD/DCAF,
# CUL2/5: SOCS/VHL BC-box) and the cullin/RBX scaffolds themselves
crl_types <- c(
  "F-box",
  "BTB_3",
  "BTB_OTHER",
  "DWD",
  "DCAF",
  "RING | DCAF",
  "SOCS_VHL_BC-box"
)
crl_substrates <- ubi |>
  filter(
    E3TYPE %in% crl_types | str_detect(e3, "^(CUL[1-9]|CUL4[AB]|RBX[12])$")
  ) |>
  pull(substrate) |>
  unique()

control_substrates <- ubi |>
  filter(E3TYPE %in% c("HECT", "CDC20")) |>
  pull(substrate) |>
  unique() |>
  setdiff(crl_substrates)

#### ORF-level deltaPSI with and without twin peak filtering ####

orfs <- read_csv(
  "data/MLN4924_vs_DMSO_barcode.summary.csv",
  show_col_types = FALSE
) |>
  group_by(orf_id, gene) |>
  summarise(
    has_twin_peaks = any(twin_peaks),
    dpsi_filtered = mean(deltaPSI[!twin_peaks]),
    dpsi_unfiltered = mean(deltaPSI),
    .groups = "drop"
  ) |>
  mutate(
    crl = gene %in% crl_substrates,
    control = gene %in% control_substrates
  )

#### AUC with paired DeLong test ####

# AUCs, confidence intervals and DeLong tests with pROC (Robin, et al., 2011;
# doi:10.1186/1471-2105-12-77). Higher dPSI predicts a known substrate.
roc_obj <- function(score, label) {
  roc(
    label,
    score,
    levels = c(FALSE, TRUE),
    direction = "<",
    quiet = TRUE
  )
}

# Paired DeLong test: the same ORFs scored with and without twin peak filtering
delong_paired <- function(score1, score2, label) {
  roc1 <- roc_obj(score1, label)
  roc2 <- roc_obj(score2, label)
  test <- roc.test(roc1, roc2, method = "delong", paired = TRUE)
  tibble(
    auc_filtered = as.numeric(auc(roc1)),
    auc_unfiltered = as.numeric(auc(roc2)),
    difference = auc_filtered - auc_unfiltered,
    ci_low = test$conf.int[1],
    ci_high = test$conf.int[2],
    p_value = test$p.value,
    n_positive = sum(label),
    n_negative = sum(!label)
  )
}

# Filtering raises dPSI of ORFs with twin peaks overall, and CRL substrates
# have twin peaks slightly more often. Two checks that the gain is not just
# that: restrict to ORFs with twin peaks (all subject to the filter), and
# compare against shifting every twin peak ORF by the median shift.
tp <- filter(orfs, has_twin_peaks)
median_shift <- median(tp$dpsi_filtered - tp$dpsi_unfiltered)
dpsi_shifted <- orfs$dpsi_unfiltered +
  if_else(orfs$has_twin_peaks, median_shift, 0)

auc_stats <- bind_rows(
  delong_paired(orfs$dpsi_filtered, orfs$dpsi_unfiltered, orfs$crl) |>
    mutate(set = "CRL substrates, all ORFs", .before = 1),
  delong_paired(tp$dpsi_filtered, tp$dpsi_unfiltered, tp$crl) |>
    mutate(set = "CRL substrates, ORFs with twin peaks only", .before = 1),
  delong_paired(orfs$dpsi_filtered, dpsi_shifted, orfs$crl) |>
    mutate(
      set = "CRL substrates, all ORFs, vs uniform shift (unfiltered column = shifted)",
      .before = 1
    ),
  delong_paired(orfs$dpsi_filtered, orfs$dpsi_unfiltered, orfs$control) |>
    mutate(set = "HECT/APC/C substrates (control), all ORFs", .before = 1)
)

#### Ceiling: ORFs without twin peaks ####

# ORFs without twin peaks are identical in both analyses, so their AUC is
# the best this assay and reference set achieve. Compare ORFs with twin
# peaks against it, with and without filtering.
auc_ci <- function(roc) {
  ci <- ci.auc(roc, method = "delong")
  tibble(
    auc = ci[2],
    ci_low = ci[1],
    ci_high = ci[3],
    n_positive = length(roc$cases),
    n_negative = length(roc$controls)
  )
}

no_tp <- filter(orfs, !has_twin_peaks)
roc_without <- roc_obj(no_tp$dpsi_filtered, no_tp$crl)
roc_included <- roc_obj(tp$dpsi_unfiltered, tp$crl)
roc_excluded <- roc_obj(tp$dpsi_filtered, tp$crl)

# Unpaired DeLong test against ORFs without twin peaks (independent ORF sets)
p_vs_without <- function(roc) {
  roc.test(roc, roc_without, method = "delong", paired = FALSE)$p.value
}

ceiling_stats <- bind_rows(
  auc_ci(roc_without) |>
    mutate(group = "Without twin peaks", p_vs_without = NA, .before = 1),
  auc_ci(roc_included) |>
    mutate(
      group = "With twin peaks, Twin Peaks Included",
      p_vs_without = p_vs_without(roc_included),
      .before = 1
    ),
  auc_ci(roc_excluded) |>
    mutate(
      group = "With twin peaks, Twin Peaks Excluded",
      p_vs_without = p_vs_without(roc_excluded),
      .before = 1
    )
)

#### Targeted test: ORFs changed by the filter ####

# Only ORFs with twin peak barcodes change. Among them, does filtering
# shift known CRL substrates towards stabilisation more than other ORFs?
changed <- orfs |>
  filter(has_twin_peaks) |>
  mutate(shift = dpsi_filtered - dpsi_unfiltered)

test_shift <- wilcox.test(
  changed$shift[changed$crl],
  changed$shift[!changed$crl],
  conf.int = TRUE
)

shift_stats <- tibble(
  set = "CRL substrates with twin peaks: dPSI shift vs other ORFs with twin peaks",
  median_shift_crl = median(changed$shift[changed$crl]),
  median_shift_other = median(changed$shift[!changed$crl]),
  location_shift = unname(test_shift$estimate),
  ci_low = test_shift$conf.int[1],
  ci_high = test_shift$conf.int[2],
  p_value = test_shift$p.value,
  n_crl = sum(changed$crl),
  n_other = sum(!changed$crl)
)

print(auc_stats, width = Inf)
print(shift_stats, width = Inf)
print(ceiling_stats, width = Inf)
write_csv(auc_stats, "figures/twin_peaks_crl_auc_stats.csv")
write_csv(shift_stats, "figures/twin_peaks_crl_shift_stats.csv")
write_csv(ceiling_stats, "figures/twin_peaks_crl_ceiling_stats.csv")

#### Plots ####

# Style follows figures/v2/Figure_5 (figure_5.R)
analysis_colours <- c(
  "Twin Peaks Excluded" = "#ff0000",
  "Twin Peaks Included" = "#000000"
)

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

p_label <- function(p) {
  format.pval(p, digits = 2) |> str_replace("^(?=\\d)", "= ")
}

# ROC curve: ORFs ranked by dPSI (most stabilised first)
roc_curve <- function(score, label) {
  o <- order(score, decreasing = TRUE)
  tibble(
    fpr = c(0, cumsum(!label[o]) / sum(!label)),
    tpr = c(0, cumsum(label[o]) / sum(label))
  )
}

roc <- bind_rows(
  roc_curve(orfs$dpsi_filtered, orfs$crl) |>
    mutate(analysis = "Twin Peaks Excluded"),
  roc_curve(orfs$dpsi_unfiltered, orfs$crl) |>
    mutate(analysis = "Twin Peaks Included")
)

crl_auc <- filter(auc_stats, set == "CRL substrates, all ORFs")

p_a <- ggplot(roc, aes(fpr, tpr, colour = analysis)) +
  geom_abline(linetype = "dashed", colour = "grey50") +
  geom_step(linewidth = 0.5, alpha = 0.7) +
  scale_colour_manual(values = analysis_colours, name = NULL) +
  stat_label(paste0(
    "AUC ",
    round(crl_auc$auc_filtered, 3),
    " vs ",
    round(crl_auc$auc_unfiltered, 3),
    "\npaired DeLong p ",
    p_label(crl_auc$p_value)
  )) +
  labs(
    title = "Recovery of known CRL substrates",
    x = "False positive rate",
    y = "True positive rate"
  ) +
  theme_cowplot(10) +
  theme(
    legend.position = "inside",
    legend.position.inside = c(0.98, 0.02),
    legend.justification = c(1, 0)
  ) +
  scale_x_continuous(guide = guide_axis(cap = "both")) +
  full_y_axis(c(0, 1))

# AUC of ORFs with twin peaks relative to the ceiling set by ORFs without
tp_auc <- filter(auc_stats, set == "CRL substrates, ORFs with twin peaks only")

p_b <- ceiling_stats |>
  mutate(
    group = factor(
      group,
      levels = group,
      labels = c(
        # The last two are the same ORFs, before and after filtering
        paste0("ORFs without\ntwin peaks\n(n = ", n_positive[1], ")"),
        paste0(
          "ORFs with\ntwin peaks,\nall barcodes\n(n = ",
          n_positive[2],
          ")"
        ),
        paste0(
          "ORFs with\ntwin peaks,\ntwin peaks\nremoved\n(n = ",
          n_positive[3],
          ")"
        )
      )
    )
  ) |>
  ggplot(aes(group, auc, colour = group)) +
  geom_hline(yintercept = 0.5, linetype = "dashed", colour = "grey50") +
  annotate(
    "text",
    # Left of the first interval, clear of the error bars
    x = 0.5,
    y = 0.5,
    label = "Random",
    hjust = 0,
    vjust = -0.5,
    colour = "grey50",
    size = 3
  ) +
  geom_hline(
    yintercept = ceiling_stats$auc[1],
    linetype = "dotted",
    colour = "grey50"
  ) +
  geom_errorbar(aes(ymin = ci_low, ymax = ci_high), width = 0.15) +
  geom_point(size = 2.5, alpha = 0.7) +
  scale_colour_manual(
    values = c("grey50", "#000000", "#ff0000"),
    guide = "none"
  ) +
  stat_label(paste0(
    "Twin peaks included vs excluded: paired DeLong p ",
    p_label(tp_auc$p_value)
  )) +
  labs(
    title = "CRL substrate recovery by ORF group",
    x = "Known CRL substrates in ORFs",
    y = "AUC (95% CI)"
  ) +
  theme_cowplot(10) +
  theme(axis.line.x = element_blank(), axis.ticks.x = element_blank()) +
  scale_x_discrete(guide = guide_axis(cap = "both")) +
  full_y_axis(c(ceiling_stats$ci_low, ceiling_stats$ci_high, 0.5), n = 4)

# dPSI shift caused by filtering, ORFs with twin peaks only
p_c <- changed |>
  mutate(
    group = if_else(crl, "Known CRL\nsubstrates", "Other ORFs"),
    group = fct_relevel(group, "Other ORFs")
  ) |>
  ggplot(aes(group, shift)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50") +
  geom_violin(aes(fill = group), colour = NA, alpha = 0.3) +
  geom_boxplot(
    aes(fill = group),
    width = 0.2,
    outlier.shape = NA,
    alpha = 0.7
  ) +
  scale_fill_manual(values = c("grey50", "#ff0000"), guide = "none") +
  stat_label(paste0(
    "ORFs with twin peaks (n = ",
    shift_stats$n_crl,
    " vs ",
    shift_stats$n_other,
    ")\nWilcoxon p ",
    p_label(shift_stats$p_value)
  )) +
  labs(
    title = "Effect of twin peak filtering on ΔPSI",
    x = NULL,
    y = "ΔPSI (Twin Peaks Excluded) -\nΔPSI (Twin Peaks Included)"
  ) +
  theme_cowplot(10) +
  theme(axis.line.x = element_blank(), axis.ticks.x = element_blank()) +
  scale_x_discrete(guide = guide_axis(cap = "both")) +
  full_y_axis(changed$shift, n = 4, step = 0.25)

p <- (p_a | p_b | p_c) +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(size = 14, face = "bold"))

ggsave(
  "figures/twin_peaks_crl_substrates.pdf",
  p,
  width = 15,
  height = 5,
  device = cairo_pdf # Unicode (Δ) in the labels
)

# Save session info
writeLines(
  capture.output(sessionInfo()),
  "session_info/twin_peaks_crl_substrates.txt"
)
