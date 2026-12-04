#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(tidyr)
  library(RRatepol)
})

root <- normalizePath(getwd())

input_path <- file.path(root, "data/workflow/02_proxy/analysis_proxy_core_5cm.csv")
out_dir <- file.path(root, "outputs/paper1_workflow/06_changepoint_cluster")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

analysis_lo <- 6.45
analysis_hi <- 125
petm_lo <- 65
petm_hi <- 78
target_depth_m <- 72.15

# RRatepol requires integer bin sizes, so depth is passed to estimate_roc()
# in centimetres. time_standardisation = 100 reports RoC per metre.
depth_scale_cm <- 100
bin_size_cm <- 100
number_of_shifts <- 10
positive_epsilon <- 1e-6

matrix_defs <- list(
  Main_proxy_set = c("z_Ti_Ca_smooth", "z_Rb_Sr_smooth", "z_Ca_Sr_smooth", "z_MS_smooth"),
  Matrix_A_carbonate_redox_ms = c("z_Ca_Fe_smooth", "z_Rb_Sr_smooth", "z_Ca_Sr_smooth", "z_MS_smooth"),
  Matrix_B_detrital_carbonate_ms = c("z_Ti_Ca_smooth", "z_K_Ca_smooth", "z_Rb_Sr_smooth", "z_Ca_Sr_smooth", "z_MS_smooth"),
  Matrix_PC1_MS = c("z_PC1_smooth", "z_MS_smooth")
)

matrix_labels <- c(
  Main_proxy_set = "Ti/Ca + Rb/Sr + Ca/Sr + scan MS",
  Matrix_A_carbonate_redox_ms = "Ca/Fe + Rb/Sr + Ca/Sr + MS",
  Matrix_B_detrital_carbonate_ms = "Ti/Ca + K/Ca + Rb/Sr + Ca/Sr + MS",
  Matrix_PC1_MS = "PC1 + MS"
)

core <- read_csv(input_path, show_col_types = FALSE) %>%
  filter(Depth >= analysis_lo, Depth <= analysis_hi) %>%
  arrange(Depth)

shift_to_positive <- function(df, cols) {
  df %>%
    mutate(across(all_of(cols), ~ .x - min(.x, na.rm = TRUE) + positive_epsilon))
}

run_rratepol <- function(matrix_name, cols) {
  work <- core %>%
    select(Depth, all_of(cols)) %>%
    drop_na() %>%
    shift_to_positive(cols) %>%
    mutate(
      sample_id = sprintf("d_%07.2f", Depth),
      age_cm = Depth * depth_scale_cm
    )

  community <- work %>%
    select(sample_id, all_of(cols))
  age <- work %>%
    select(sample_id, age = age_cm)

  roc <- RRatepol::estimate_roc(
    data_source_community = as.data.frame(community),
    data_source_age = as.data.frame(age),
    age_uncertainty = NULL,
    smooth_method = "none",
    working_units = "MW",
    bin_size = bin_size_cm,
    number_of_shifts = number_of_shifts,
    bin_selection = "first",
    standardise = FALSE,
    dissimilarity_coefficient = "gower",
    tranform_to_proportions = FALSE,
    rand = NULL,
    time_standardisation = depth_scale_cm,
    silent = TRUE
  ) %>%
    mutate(
      matrix = matrix_name,
      matrix_label = matrix_labels[[matrix_name]],
      Depth = Age / depth_scale_cm,
      in_petm_65_78 = Depth >= petm_lo & Depth <= petm_hi
    ) %>%
    select(matrix, matrix_label, Working_Unit, Depth, ROC, ROC_up, ROC_dw, in_petm_65_78)

  roc
}

roc_scores <- bind_rows(lapply(names(matrix_defs), function(name) {
  run_rratepol(name, matrix_defs[[name]])
}))

rank_rows <- roc_scores %>%
  group_by(matrix, matrix_label) %>%
  group_modify(function(.x, .y) {
    finite <- .x %>%
      filter(is.finite(ROC))
    target <- finite %>%
      slice_min(abs(Depth - target_depth_m), n = 1, with_ties = FALSE)
    petm_peak <- finite %>%
      filter(in_petm_65_78) %>%
      slice_max(ROC, n = 1, with_ties = FALSE)
    tibble(
      target_depth_m = target_depth_m,
      depth_nearest_target_m = target$Depth,
      roc_at_target = target$ROC,
      percentile_at_target = mean(finite$ROC <= target$ROC) * 100,
      rank_desc_at_target = sum(finite$ROC > target$ROC) + 1,
      n_valid_centers = nrow(finite),
      petm_peak_depth_m = petm_peak$Depth,
      petm_peak_roc = petm_peak$ROC,
      petm_peak_percentile = mean(finite$ROC <= petm_peak$ROC) * 100
    )
  }) %>%
  ungroup()

write_csv(roc_scores, file.path(out_dir, "rratepol_multivariate_roc_scores.csv"))
write_csv(rank_rows, file.path(out_dir, "rratepol_multivariate_roc_target_rank.csv"))

report <- c(
  "# RRatepol multivariate RoC for Extended Data Fig. 4",
  "",
  sprintf("- RRatepol version: %s", as.character(packageVersion("RRatepol"))),
  sprintf("- Input: %s", input_path),
  sprintf("- Analysis interval: %.2f-%.2f m", analysis_lo, analysis_hi),
  sprintf("- Working units: MW; bin_size = %d cm; number_of_shifts = %d; bin_selection = first", bin_size_cm, number_of_shifts),
  "- Dissimilarity coefficient: gower",
  "- Primary displayed proxy set: Ti/Ca + Rb/Sr + Ca/Sr + scan MS",
  "- Data handling: smoothed robust-z proxy columns were linearly shifted to positive values before RRatepol because the package removes working units with non-positive row sums; no proportion transform; no rarefaction/standardisation within RRatepol",
  "- Depth was passed as centimetres to satisfy integer bin-size requirements; output depth is converted back to metres.",
  "",
  "## Target-depth summary",
  "",
  capture.output(print(rank_rows %>% mutate(across(where(is.numeric), ~ round(.x, 3))), n = 20))
)

writeLines(report, file.path(out_dir, "rratepol_multivariate_roc_report.md"))

message("Wrote RRatepol RoC scores and summary to: ", out_dir)
