library(tools)
library(tidyverse)
library(pROC)

# Sensitivity of twin peak filtering to its ratio threshold (reviewer point:
# the default is not justified). Twin peaks are called again from the
# barcode counts for a range of ratio thresholds, with the minimum bin gap
# fixed at 2 as in the workflow and the same processing as the workflow,
# and each threshold is scored on:
# - cost: barcodes flagged, ORFs lost (< 2 barcodes left after filtering)
# - precision: within-ORF dPSI SD after removing the flagged barcodes,
#   relative to removing the same number of random barcodes (as Fig. 4D)
# - accuracy: recovery of known CRL substrates (AUC, filtered vs unfiltered,
#   paired DeLong), for all ORFs and for ORFs with twin peaks (as Fig. 5A,B)
# - specificity: the same AUC gain for the HECT/APC/C control set, which
#   does not depend on neddylation
# - hits: ORFs with |dPSI| >= 0.5
#
# Twin peak rule (workflow, calculate_psi.py): in either condition, the
# second highest bin has more than `ratio` x the reads of the highest bin and
# lies at least `gap` bins away from it. Workflow: ratio 0.3 (configurable),
# gap 2 (fixed).

set.seed(42)
n_perm <- 100 # random removals per ORF (the null median is very stable)
bc_threshold <- 2 # minimum barcodes per ORF (as in the workflow)
sob_threshold <- 100 # minimum normalised reads per condition (workflow)
hit_threshold <- 0.5

# Rounded, so the default (0.3) can be matched exactly
ratios <- round(seq(0.05, 0.7, by = 0.05), 2)
gap <- 2 # fixed, as in the workflow
default_ratio <- 0.3

#### Reference sets (as in twin_peaks_crl_substrates.R) ####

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

#### Barcode data, processed as in the workflow ####

counts <- read_tsv("data/MLN4924_counts-aggregated.tsv", show_col_types = FALSE)
conditions <- c("DMSO", "MLN4924")
bins <- map(conditions, \(x) paste0(x, "_", 1:6)) |> set_names(conditions)
# Plain (unnamed) vector: a named selection would make across() write the
# results to new, renamed columns
bin_cols <- unname(unlist(bins))

# Remove barcodes without reads, normalise each sample to the sample with
# the most reads (rounded), keep barcodes with > sob_threshold reads in both
# conditions and ORFs with at least bc_threshold barcodes
counts <- counts |> filter(if_any(all_of(bin_cols), \(x) x > 0))
totals <- colSums(counts[bin_cols])
counts <- counts |>
  mutate(across(all_of(bin_cols), \(x) round(x * max(totals) / sum(x))))

reads <- map(bins, \(b) as.matrix(counts[b]))
sob <- map(reads, rowSums)
keep <- sob$DMSO > sob_threshold & sob$MLN4924 > sob_threshold

# Per barcode and condition: highest and second highest bin (first bin wins
# ties, as in the workflow) and the ratio of their read proportions
peaks <- function(m) {
  ord <- t(apply(m, 1, \(v) order(-v, seq_along(v))))
  top <- m[cbind(seq_len(nrow(m)), ord[, 1])]
  second <- m[cbind(seq_len(nrow(m)), ord[, 2])]
  tibble(
    gap = abs(ord[, 1] - ord[, 2]),
    ratio = if_else(top > 0, second / top, 0)
  )
}

psi <- \(m) as.vector(m %*% 1:6) / rowSums(m)

barcodes <- counts |>
  select(barcode_id, orf_id, gene) |>
  mutate(
    dpsi = psi(reads$MLN4924) - psi(reads$DMSO),
    peaks_dmso = peaks(reads$DMSO),
    peaks_mln = peaks(reads$MLN4924)
  ) |>
  unnest_wider(c(peaks_dmso, peaks_mln), names_sep = "_") |>
  filter(keep) |>
  group_by(orf_id) |>
  filter(n() >= bc_threshold) |>
  ungroup() |>
  mutate(
    crl = gene %in% crl_substrates,
    control = gene %in% control_substrates
  )

#### Statistics ####

# Paired DeLong test with pROC (Robin, et al., 2011;
# doi:10.1186/1471-2105-12-77), as in twin_peaks_crl_substrates.R: the same
# ORFs scored with and without twin peak filtering. Higher dPSI predicts a
# known substrate.
delong_paired <- function(score1, score2, label) {
  roc1 <- roc(
    label,
    score1,
    levels = c(FALSE, TRUE),
    direction = "<",
    quiet = TRUE
  )
  roc2 <- roc(
    label,
    score2,
    levels = c(FALSE, TRUE),
    direction = "<",
    quiet = TRUE
  )
  test <- roc.test(roc1, roc2, method = "delong", paired = TRUE)
  c(
    auc_filtered = as.numeric(auc(roc1)),
    auc_unfiltered = as.numeric(auc(roc2)),
    gain = as.numeric(auc(roc1) - auc(roc2)),
    ci_low = test$conf.int[1],
    ci_high = test$conf.int[2],
    p = test$p.value
  )
}

evaluate <- function(ratio, gap) {
  bc <- barcodes |>
    mutate(
      twin = (peaks_dmso_ratio > ratio & peaks_dmso_gap >= gap) |
        (peaks_mln_ratio > ratio & peaks_mln_gap >= gap)
    )

  # ORFs kept by the workflow: at least bc_threshold barcodes without twin
  # peaks; dPSI with (all barcodes) and without twin peaks on the same ORFs
  orfs <- bc |>
    group_by(orf_id, gene, crl, control) |>
    summarise(
      n = n(),
      k = sum(twin),
      dpsi_all = list(dpsi),
      twin_flags = list(twin),
      dpsi_filtered = mean(dpsi[!twin]),
      dpsi_unfiltered = mean(dpsi),
      .groups = "drop"
    ) |>
    filter(n - k >= bc_threshold)

  # Precision: SD after twin peak removal vs after random removal
  tp <- filter(orfs, k > 0)
  sd_twin <- map2_dbl(tp$dpsi_all, tp$twin_flags, \(x, t) sd(x[!t]))
  sd_null <- map2(tp$dpsi_all, tp$k, \(x, k) {
    replicate(n_perm, sd(x[-sample.int(length(x), k)]))
  }) |>
    do.call(what = rbind)
  null_median <- apply(sd_null, 2, median)

  crl_all <- delong_paired(orfs$dpsi_filtered, orfs$dpsi_unfiltered, orfs$crl)
  crl_twin <- delong_paired(tp$dpsi_filtered, tp$dpsi_unfiltered, tp$crl)
  control_all <- delong_paired(
    orfs$dpsi_filtered,
    orfs$dpsi_unfiltered,
    orfs$control
  )

  tibble(
    ratio = ratio,
    gap = gap,
    barcodes_flagged = mean(bc$twin),
    orfs_kept = nrow(orfs),
    orfs_lost = n_distinct(bc$orf_id) - nrow(orfs),
    orfs_with_twin = nrow(tp),
    sd_twin_removed = median(sd_twin),
    sd_random_removed = median(null_median),
    sd_all = median(map_dbl(tp$dpsi_all, sd)),
    # Reduction in median SD by twin peak removal beyond random removal
    sd_gain_vs_random = 1 - median(sd_twin) / median(null_median),
    crl_substrates_twin = sum(tp$crl),
    auc_all_filtered = crl_all[["auc_filtered"]],
    auc_all_gain = crl_all[["gain"]],
    auc_all_ci_low = crl_all[["ci_low"]],
    auc_all_ci_high = crl_all[["ci_high"]],
    auc_all_p = crl_all[["p"]],
    auc_twin_unfiltered = crl_twin[["auc_unfiltered"]],
    auc_twin_filtered = crl_twin[["auc_filtered"]],
    auc_twin_gain = crl_twin[["gain"]],
    auc_twin_ci_low = crl_twin[["ci_low"]],
    auc_twin_ci_high = crl_twin[["ci_high"]],
    auc_twin_p = crl_twin[["p"]],
    control_auc_gain = control_all[["gain"]],
    control_auc_ci_low = control_all[["ci_low"]],
    control_auc_ci_high = control_all[["ci_high"]],
    control_auc_p = control_all[["p"]],
    hits_filtered = sum(abs(orfs$dpsi_filtered) >= hit_threshold),
    hits_unfiltered = sum(abs(orfs$dpsi_unfiltered) >= hit_threshold),
    hits_changed = sum(
      (abs(orfs$dpsi_filtered) >= hit_threshold) !=
        (abs(orfs$dpsi_unfiltered) >= hit_threshold)
    )
  )
}

results <- map(ratios, \(r) evaluate(r, gap), .progress = TRUE) |>
  list_rbind()

# Plotted in Supplementary Figure S1 (supplementary_figure_s1.R)
write_csv(results, "figures/twin_peaks_sensitivity.csv")
print(
  results |>
    select(
      ratio,
      barcodes_flagged,
      orfs_lost,
      sd_gain_vs_random,
      auc_all_gain,
      auc_all_p,
      auc_twin_gain,
      control_auc_gain,
      hits_changed
    ) |>
    mutate(across(where(is.double) & !c(ratio), \(x) signif(x, 3))),
  n = Inf,
  width = Inf
)

writeLines(
  capture.output(sessionInfo()),
  "session_info/twin_peaks_sensitivity.txt"
)
