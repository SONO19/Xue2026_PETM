#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(ggplot2)
  library(patchwork)
  library(dtw)
  library(zoo)
})

root <- normalizePath(getwd())
scan_path <- file.path(root, "data/source_standardized/scan_ms_cleaned_standardized.csv")
ams_path <- file.path(root, "data/source_standardized/ams_discrete_ms_for_dtw.csv")
core_path <- file.path(root, "data/source_standardized/core_run_parameters_standardized.csv")

align_dir <- file.path(root, "data/workflow/01_alignment")
fig_dir <- file.path(root, "outputs/paper1_workflow/07_figures")
dir.create(align_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

analysis_lo <- 6.45
analysis_hi <- 125.0
petm_lo <- 65.0
petm_hi <- 78.0
cie_plot_lo <- 60.0
cie_plot_hi <- 80.0
etm2_lo <- 0.0
etm2_hi <- 20.0
transition_depth <- 72.0
grid_step_m <- 0.05
smooth_window_m <- 0.25
dtw_bands_m <- c(0.25, 0.50, 1.00)
reference_band_m <- 0.50

robust_z <- function(x) {
  center <- median(x, na.rm = TRUE)
  scale <- mad(x, constant = 1.4826, na.rm = TRUE)
  if (!is.finite(scale) || scale == 0) {
    scale <- sd(x, na.rm = TRUE)
  }
  (x - center) / scale
}

roll_smooth <- function(x, window_m, step_m) {
  k <- max(3, round(window_m / step_m))
  if (k %% 2 == 0) {
    k <- k + 1
  }
  zoo::rollapply(
    x,
    width = k,
    FUN = function(v) median(v, na.rm = TRUE),
    fill = "extend",
    align = "center"
  )
}

nearest_value <- function(depth, value, target) {
  i <- which.min(abs(depth - target))
  value[i]
}

scan <- read_csv(scan_path, show_col_types = FALSE) %>%
  transmute(Depth_scan = as.numeric(Depth_scan), MS_scan = as.numeric(MS_scan)) %>%
  filter(!is.na(Depth_scan), !is.na(MS_scan)) %>%
  arrange(Depth_scan)

ams <- read_csv(ams_path, show_col_types = FALSE) %>%
  transmute(sample_ID, Depth_sample = as.numeric(Depth_sample), MS_disc = as.numeric(MS_disc)) %>%
  filter(!is.na(Depth_sample), !is.na(MS_disc)) %>%
  arrange(Depth_sample)

scan_fun <- approxfun(scan$Depth_scan, scan$MS_scan, rule = 2)
plot_grid <- seq(0, 125, by = grid_step_m)

scan_plot <- tibble(
  Depth = plot_grid,
  MS_raw = scan_fun(plot_grid)
) %>%
  mutate(
    MS_smooth = roll_smooth(MS_raw, smooth_window_m, grid_step_m),
    MS_z = robust_z(MS_smooth),
    dataset = "Scan MS"
  )

ams_plot <- ams %>%
  filter(Depth_sample >= 0, Depth_sample <= 125) %>%
  mutate(
    MS_z = robust_z(MS_disc),
    dataset = "AMS discrete MS"
  )

direct_compare <- ams %>%
  filter(Depth_sample >= analysis_lo, Depth_sample <= analysis_hi) %>%
  mutate(scan_at_sample = scan_fun(Depth_sample))

petm_compare <- direct_compare %>%
  filter(Depth_sample >= petm_lo, Depth_sample <= petm_hi)

input_summary <- tibble(
  metric = c(
    "scan_rows_total",
    "ams_rows_total",
    "scan_depth_min_m",
    "scan_depth_max_m",
    "ams_depth_min_m",
    "ams_depth_max_m",
    "direct_pearson_6.45_125",
    "direct_spearman_6.45_125",
    "direct_pearson_65_78",
    "n_ams_6.45_125",
    "n_ams_65_78"
  ),
  value = c(
    nrow(scan),
    nrow(ams),
    min(scan$Depth_scan),
    max(scan$Depth_scan),
    min(ams$Depth_sample),
    max(ams$Depth_sample),
    cor(direct_compare$scan_at_sample, direct_compare$MS_disc, use = "complete.obs"),
    cor(direct_compare$scan_at_sample, direct_compare$MS_disc, method = "spearman", use = "complete.obs"),
    cor(petm_compare$scan_at_sample, petm_compare$MS_disc, use = "complete.obs"),
    nrow(direct_compare),
    nrow(petm_compare)
  )
)
write_csv(input_summary, file.path(align_dir, "ms_alignment_input_summary.csv"))

plot_ms_window <- function(lo, hi, file_stem, title) {
  scan_win <- scan_plot %>% filter(Depth >= lo, Depth <= hi)
  ams_win <- ams_plot %>% filter(Depth_sample >= lo, Depth_sample <= hi)

  p <- ggplot() +
    geom_path(
      data = scan_win,
      aes(x = MS_z, y = Depth, color = "Scan MS"),
      linewidth = 0.45
    ) +
    geom_point(
      data = ams_win,
      aes(x = MS_z, y = Depth_sample, color = "AMS discrete MS"),
      size = 1.9,
      alpha = 0.95
    ) +
    scale_y_reverse(limits = c(hi, lo), expand = expansion(mult = c(0.01, 0.01))) +
    scale_x_continuous(expand = expansion(mult = c(0.08, 0.08))) +
    scale_color_manual(values = c("Scan MS" = "grey25", "AMS discrete MS" = "#c55a32")) +
    labs(title = title, x = "Robust z-score", y = "Depth (m)", color = NULL) +
    theme_classic(base_size = 10) +
    theme(
      plot.title = element_text(size = 13, hjust = 0.5),
      legend.position = "top",
      axis.text = element_text(size = 8),
      panel.grid.major = element_line(color = "grey88", linewidth = 0.25),
      panel.grid.minor = element_blank()
    )

  png_path <- file.path(fig_dir, paste0(file_stem, ".png"))
  pdf_path <- file.path(fig_dir, paste0(file_stem, ".pdf"))
  ggsave(png_path, p, width = 5.2, height = 7.2, dpi = 300, bg = "white")
  ggsave(pdf_path, p, width = 5.2, height = 7.2, bg = "white")
  png_path
}

comparison_figs <- c(
  plot_ms_window(analysis_lo, analysis_hi, "ms_scan_vs_ams_overview_6_45_125m", "Scan MS vs AMS discrete MS: 6.45-125 m"),
  plot_ms_window(cie_plot_lo, cie_plot_hi, "ms_scan_vs_ams_CIE_60_80m", "Scan MS vs AMS discrete MS: 60-80 m"),
  plot_ms_window(etm2_lo, etm2_hi, "ms_scan_vs_ams_ETM2_0_20m", "Scan MS vs AMS discrete MS: 0-20 m")
)

dtw_grid <- seq(analysis_lo, analysis_hi, by = grid_step_m)
scan_grid <- scan_fun(dtw_grid)
ams_fun <- approxfun(ams$Depth_sample, ams$MS_disc, rule = 2)
ams_grid <- ams_fun(dtw_grid)

scan_dtw <- robust_z(roll_smooth(scan_grid, smooth_window_m, grid_step_m))
ams_dtw <- robust_z(roll_smooth(ams_grid, smooth_window_m, grid_step_m))

dtw_input <- tibble(
  Depth = dtw_grid,
  scan_ms = scan_grid,
  ams_ms_interp = ams_grid,
  scan_z = scan_dtw,
  ams_z = ams_dtw
)
write_csv(dtw_input, file.path(align_dir, "path_B_dtw_input_common_grid.csv"))

run_dtw_band <- function(band_m) {
  window_size <- max(1, round(band_m / grid_step_m))
  fit <- dtw::dtw(
    scan_dtw,
    ams_dtw,
    keep = TRUE,
    distance.only = FALSE,
    step.pattern = symmetric2,
    window.type = "sakoechiba",
    window.size = window_size
  )

  path <- tibble(
    band_m = band_m,
    window_size = window_size,
    path_order = seq_along(fit$index1),
    scan_index = fit$index1,
    sample_index = fit$index2,
    scan_depth_m = dtw_grid[fit$index1],
    sample_depth_m = dtw_grid[fit$index2],
    delta_m = scan_depth_m - sample_depth_m,
    delta_cm = delta_m * 100,
    scan_z = scan_dtw[fit$index1],
    ams_z = ams_dtw[fit$index2]
  )

  delta_by_depth <- path %>%
    group_by(band_m, window_size, sample_depth_m) %>%
    summarise(
      delta_cm = median(delta_cm, na.rm = TRUE),
      delta_m = delta_cm / 100,
      .groups = "drop"
    )

  petm_delta <- delta_by_depth %>%
    filter(sample_depth_m >= petm_lo, sample_depth_m <= petm_hi)

  summary <- tibble(
    band_m = band_m,
    window_size = window_size,
    distance = fit$distance,
    normalized_distance = fit$normalizedDistance,
    n_path_points = nrow(path),
    petm_median_abs_delta_cm = median(abs(petm_delta$delta_cm), na.rm = TRUE),
    petm_p95_abs_delta_cm = quantile(abs(petm_delta$delta_cm), 0.95, na.rm = TRUE),
    petm_max_abs_delta_cm = max(abs(petm_delta$delta_cm), na.rm = TRUE),
    petm_mean_signed_delta_cm = mean(petm_delta$delta_cm, na.rm = TRUE),
    delta_at_72_cm = nearest_value(delta_by_depth$sample_depth_m, delta_by_depth$delta_cm, transition_depth),
    delta_at_cie_peak_72_15_cm = nearest_value(delta_by_depth$sample_depth_m, delta_by_depth$delta_cm, 72.15)
  )

  list(path = path, delta_by_depth = delta_by_depth, summary = summary)
}

dtw_results <- lapply(dtw_bands_m, run_dtw_band)
dtw_paths <- bind_rows(lapply(dtw_results, `[[`, "path"))
dtw_delta <- bind_rows(lapply(dtw_results, `[[`, "delta_by_depth"))
dtw_summary <- bind_rows(lapply(dtw_results, `[[`, "summary")) %>%
  mutate(
    sanity_petm_offset_gt_1m = petm_max_abs_delta_cm > 100
  )

delta_72_range_cm <- max(dtw_summary$delta_at_72_cm, na.rm = TRUE) -
  min(dtw_summary$delta_at_72_cm, na.rm = TRUE)
dtw_summary <- dtw_summary %>%
  mutate(
    delta_72_band_range_cm = delta_72_range_cm,
    stability_72_within_5cm = delta_72_range_cm <= 5
  )

write_csv(dtw_paths, file.path(align_dir, "path_B_warping_paths_all_bands.csv"))
write_csv(dtw_delta, file.path(align_dir, "path_B_delta_by_depth_all_bands.csv"))
write_csv(dtw_summary, file.path(align_dir, "path_B_dtw_bandwidth_summary.csv"))

ref_path <- dtw_paths %>% filter(band_m == reference_band_m)
ref_delta <- dtw_delta %>% filter(band_m == reference_band_m)
write_csv(ref_path, file.path(align_dir, "path_B_warping_path_reference_0_50m.csv"))
write_csv(ref_delta, file.path(align_dir, "path_B_delta_by_depth_reference_0_50m.csv"))

sample_dtw_input <- direct_compare %>%
  transmute(
    Depth_sample,
    scan_at_sample,
    MS_disc,
    scan_z = robust_z(scan_at_sample),
    ams_z = robust_z(MS_disc)
  )
sample_step_m <- median(diff(sample_dtw_input$Depth_sample), na.rm = TRUE)
sample_grid_bands_m <- c(0.50, 1.00, 1.50, 2.00)

run_sample_grid_dtw <- function(band_m) {
  window_size <- max(1, round(band_m / sample_step_m))
  fit <- dtw::dtw(
    sample_dtw_input$scan_z,
    sample_dtw_input$ams_z,
    keep = TRUE,
    distance.only = FALSE,
    step.pattern = symmetric2,
    window.type = "sakoechiba",
    window.size = window_size
  )
  path <- tibble(
    band_m = band_m,
    window_size = window_size,
    path_order = seq_along(fit$index1),
    scan_index = fit$index1,
    sample_index = fit$index2,
    scan_depth_m = sample_dtw_input$Depth_sample[fit$index1],
    sample_depth_m = sample_dtw_input$Depth_sample[fit$index2],
    delta_m = scan_depth_m - sample_depth_m,
    delta_cm = delta_m * 100
  )
  petm <- path %>% filter(sample_depth_m >= petm_lo, sample_depth_m <= petm_hi)
  summary <- tibble(
    band_m = band_m,
    window_size = window_size,
    distance = fit$distance,
    normalized_distance = fit$normalizedDistance,
    n_path_points = nrow(path),
    petm_median_abs_delta_cm = median(abs(petm$delta_cm), na.rm = TRUE),
    petm_p95_abs_delta_cm = quantile(abs(petm$delta_cm), 0.95, na.rm = TRUE),
    petm_max_abs_delta_cm = max(abs(petm$delta_cm), na.rm = TRUE),
    petm_mean_signed_delta_cm = mean(petm$delta_cm, na.rm = TRUE),
    delta_at_72_cm = nearest_value(path$sample_depth_m, path$delta_cm, transition_depth),
    delta_at_cie_peak_72_15_cm = nearest_value(path$sample_depth_m, path$delta_cm, 72.15)
  )
  list(path = path, summary = summary)
}

sample_grid_results <- lapply(sample_grid_bands_m, run_sample_grid_dtw)
sample_grid_paths <- bind_rows(lapply(sample_grid_results, `[[`, "path"))
sample_grid_summary <- bind_rows(lapply(sample_grid_results, `[[`, "summary")) %>%
  mutate(
    delta_72_band_range_cm = max(delta_at_72_cm, na.rm = TRUE) - min(delta_at_72_cm, na.rm = TRUE),
    stability_72_within_5cm = delta_72_band_range_cm <= 5
  )

write_csv(sample_dtw_input, file.path(align_dir, "path_B_sample_grid_dtw_input.csv"))
write_csv(sample_grid_paths, file.path(align_dir, "path_B_sample_grid_warping_paths_all_bands.csv"))
write_csv(sample_grid_summary, file.path(align_dir, "path_B_sample_grid_dtw_bandwidth_summary.csv"))

lag_scan_vs_ams <- function(lo, hi, shift_seq) {
  bind_rows(lapply(shift_seq, function(shift_m) {
    vals <- ams %>%
      filter(Depth_sample >= lo, Depth_sample <= hi) %>%
      mutate(scan_shifted = scan_fun(Depth_sample + shift_m))
    tibble(
      window = paste0(lo, "-", hi, "m"),
      shift_m = shift_m,
      shift_cm = shift_m * 100,
      pearson = cor(vals$scan_shifted, vals$MS_disc, use = "complete.obs"),
      spearman = cor(vals$scan_shifted, vals$MS_disc, method = "spearman", use = "complete.obs"),
      n = nrow(vals)
    )
  }))
}

lag_correlation <- bind_rows(
  lag_scan_vs_ams(petm_lo, petm_hi, seq(-1.0, 1.0, by = 0.05)),
  lag_scan_vs_ams(cie_plot_lo, cie_plot_hi, seq(-1.0, 1.0, by = 0.05)),
  lag_scan_vs_ams(etm2_lo, etm2_hi, seq(-1.0, 1.0, by = 0.05))
) %>%
  group_by(window) %>%
  mutate(
    best_pearson = pearson == max(pearson, na.rm = TRUE),
    best_spearman = spearman == max(spearman, na.rm = TRUE)
  ) %>%
  ungroup()
lag_best <- lag_correlation %>% filter(best_pearson)

write_csv(lag_correlation, file.path(align_dir, "path_B_lag_correlation_scan_vs_ams.csv"))
write_csv(lag_best, file.path(align_dir, "path_B_lag_correlation_best_offsets.csv"))

path_fig <- ggplot(ref_path, aes(x = sample_depth_m, y = scan_depth_m)) +
  geom_abline(slope = 1, intercept = 0, color = "grey40", linewidth = 0.4, linetype = "dashed") +
  geom_path(color = "#345f9f", linewidth = 0.45, alpha = 0.95) +
  coord_equal(xlim = c(analysis_lo, analysis_hi), ylim = c(analysis_lo, analysis_hi)) +
  labs(
    title = "Reference DTW warping path (band = 0.50 m)",
    x = "AMS/sample-grid depth (m)",
    y = "Scan-grid depth (m)"
  ) +
  theme_classic(base_size = 10) +
  theme(
    plot.title = element_text(size = 13, hjust = 0.5),
    panel.grid.major = element_line(color = "grey88", linewidth = 0.25)
  )
ggsave(file.path(fig_dir, "path_B_dtw_warping_path_reference_0_50m.png"), path_fig, width = 6, height = 6, dpi = 300, bg = "white")
ggsave(file.path(fig_dir, "path_B_dtw_warping_path_reference_0_50m.pdf"), path_fig, width = 6, height = 6, bg = "white")

delta_plot <- function(lo, hi, file_stem, title) {
  plot_data <- dtw_delta %>%
    filter(sample_depth_m >= lo, sample_depth_m <= hi) %>%
    mutate(band_label = paste0("band ", sprintf("%.2f", band_m), " m"))

  p <- ggplot(plot_data, aes(x = delta_cm, y = sample_depth_m, color = band_label)) +
    geom_vline(xintercept = 0, color = "grey35", linewidth = 0.35, linetype = "dashed") +
    geom_hline(yintercept = transition_depth, color = "grey60", linewidth = 0.3, linetype = "dotted") +
    geom_path(linewidth = 0.45, alpha = 0.95) +
    scale_y_reverse(limits = c(hi, lo), expand = expansion(mult = c(0.01, 0.01))) +
    scale_color_brewer(palette = "Dark2") +
    labs(title = title, x = "Delta = scan depth - sample depth (cm)", y = "Depth (m)", color = NULL) +
    theme_classic(base_size = 10) +
    theme(
      plot.title = element_text(size = 13, hjust = 0.5),
      legend.position = "top",
      panel.grid.major = element_line(color = "grey88", linewidth = 0.25),
      panel.grid.minor = element_blank()
    )

  png_path <- file.path(fig_dir, paste0(file_stem, ".png"))
  pdf_path <- file.path(fig_dir, paste0(file_stem, ".pdf"))
  ggsave(png_path, p, width = 5.6, height = 7.2, dpi = 300, bg = "white")
  ggsave(pdf_path, p, width = 5.6, height = 7.2, bg = "white")
  png_path
}

delta_figs <- c(
  delta_plot(analysis_lo, analysis_hi, "path_B_dtw_delta_by_depth_6_45_125m", "DTW offset by depth: 6.45-125 m"),
  delta_plot(cie_plot_lo, cie_plot_hi, "path_B_dtw_delta_by_depth_CIE_60_80m", "DTW offset by depth: 60-80 m")
)

cores <- read_csv(core_path, show_col_types = FALSE) %>%
  mutate(
    footage_length_calc_m = footage_bottom_m - footage_top_m,
    core_length_from_L_m = L_mm / 1000,
    recovery_ratio = core_length_from_L_m / footage_length_calc_m,
    length_mismatch_m = footage_length_calc_m - core_length_from_L_m,
    max_core_geometric_upper_bound_cm = abs(length_mismatch_m) * 100,
    overlaps_petm = footage_top_m <= petm_hi & footage_bottom_m >= petm_lo,
    contains_72m = footage_top_m <= transition_depth & footage_bottom_m >= transition_depth,
    local_72_offset_upper_bound_cm = if_else(
      contains_72m,
      abs((transition_depth - footage_top_m) * (1 - recovery_ratio)) * 100,
      NA_real_
    )
  )

route_a_petm <- cores %>% filter(overlaps_petm)
route_a_summary <- tibble(
  metric = c(
    "petm_max_core_geometric_upper_bound_cm",
    "petm_median_core_geometric_upper_bound_cm",
    "local_72m_geometric_upper_bound_cm",
    "n_petm_cores",
    "n_petm_cores_gt_5cm_mismatch"
  ),
  value = c(
    max(route_a_petm$max_core_geometric_upper_bound_cm, na.rm = TRUE),
    median(route_a_petm$max_core_geometric_upper_bound_cm, na.rm = TRUE),
    max(route_a_petm$local_72_offset_upper_bound_cm, na.rm = TRUE),
    nrow(route_a_petm),
    sum(route_a_petm$max_core_geometric_upper_bound_cm > 5, na.rm = TRUE)
  )
)

write_csv(cores, file.path(align_dir, "path_A_geometric_upper_bound_by_core.csv"))
write_csv(route_a_summary, file.path(align_dir, "path_A_geometric_upper_bound_summary.csv"))

route_a_fig <- ggplot(route_a_petm, aes(x = max_core_geometric_upper_bound_cm, y = reorder(core_id, footage_top_m))) +
  geom_col(fill = "#6b7f3f", width = 0.65) +
  geom_vline(xintercept = 5, color = "grey45", linewidth = 0.35, linetype = "dashed") +
  labs(
    title = "Route A geometry-only upper bound for PETM-overlapping cores",
    x = "Core-scale geometric upper bound (cm)",
    y = NULL
  ) +
  theme_classic(base_size = 10) +
  theme(
    plot.title = element_text(size = 12, hjust = 0.5),
    panel.grid.major.x = element_line(color = "grey88", linewidth = 0.25)
  )
ggsave(file.path(fig_dir, "path_A_geometric_upper_bound_petm_cores.png"), route_a_fig, width = 6, height = 4, dpi = 300, bg = "white")
ggsave(file.path(fig_dir, "path_A_geometric_upper_bound_petm_cores.pdf"), route_a_fig, width = 6, height = 4, bg = "white")

ref_summary <- dtw_summary %>% filter(band_m == reference_band_m)
sample_ref_summary <- sample_grid_summary %>% filter(band_m == 1.00)
petm_best_lag <- lag_best %>% filter(window == paste0(petm_lo, "-", petm_hi, "m"))
report <- paste0(
  "# Magnetic Susceptibility Alignment Diagnostics\n\n",
  "## Inputs\n\n",
  "- Analysis interval: ", analysis_lo, "-", analysis_hi, " m\n",
  "- Scan MS rows: ", nrow(scan), "\n",
  "- AMS rows: ", nrow(ams), "\n",
  "- Direct Pearson correlation at AMS depths, 6.45-125 m: ",
  sprintf("%.3f", input_summary$value[input_summary$metric == "direct_pearson_6.45_125"]), "\n",
  "- Direct Pearson correlation at AMS depths, 65-78 m: ",
  sprintf("%.3f", input_summary$value[input_summary$metric == "direct_pearson_65_78"]), "\n\n",
  "## Route B DTW\n\n",
  "- Common grid step: ", grid_step_m, " m\n",
  "- Smoothing window: ", smooth_window_m, " m\n",
  "- Reference band: ", reference_band_m, " m\n",
  "- Reference PETM median absolute offset: ",
  sprintf("%.2f", ref_summary$petm_median_abs_delta_cm), " cm\n",
  "- Reference PETM 95th-percentile absolute offset: ",
  sprintf("%.2f", ref_summary$petm_p95_abs_delta_cm), " cm\n",
  "- Reference PETM max absolute offset: ",
  sprintf("%.2f", ref_summary$petm_max_abs_delta_cm), " cm\n",
  "- Reference Delta at 72.00 m: ", sprintf("%.2f", ref_summary$delta_at_72_cm), " cm\n",
  "- Delta at 72.00 m range across bands: ", sprintf("%.2f", delta_72_range_cm), " cm\n",
  "- Stability by 5 cm rule: ", ifelse(delta_72_range_cm <= 5, "stable", "unstable"), "\n\n",
  "## Conservative Sample-Grid Check\n\n",
  "- Sample-grid reference band: 1.00 m\n",
  "- Sample-grid PETM median absolute offset: ",
  sprintf("%.2f", sample_ref_summary$petm_median_abs_delta_cm), " cm\n",
  "- Sample-grid PETM max absolute offset: ",
  sprintf("%.2f", sample_ref_summary$petm_max_abs_delta_cm), " cm\n",
  "- Sample-grid Delta at 72.00 m: ",
  sprintf("%.2f", sample_ref_summary$delta_at_72_cm), " cm\n",
  "- Sample-grid 72 m stability by 5 cm rule: ",
  ifelse(isTRUE(sample_ref_summary$stability_72_within_5cm), "stable", "unstable"), "\n",
  "- PETM lag-correlation best shift: ",
  sprintf("%.2f", petm_best_lag$shift_cm[1]), " cm",
  " (Pearson r = ", sprintf("%.3f", petm_best_lag$pearson[1]), ")\n\n",
  "## Route A Geometry Upper Bound\n\n",
  "- PETM core-scale max upper bound: ",
  sprintf("%.2f", route_a_summary$value[route_a_summary$metric == "petm_max_core_geometric_upper_bound_cm"]), " cm\n",
  "- Local 72 m upper bound: ",
  sprintf("%.2f", route_a_summary$value[route_a_summary$metric == "local_72m_geometric_upper_bound_cm"]), " cm\n"
)

writeLines(report, file.path(align_dir, "ms_alignment_diagnostics_report.md"))

cat(report)
cat("\nFigures:\n")
cat(paste0("- ", c(comparison_figs, delta_figs, file.path(fig_dir, "path_B_dtw_warping_path_reference_0_50m.png"), file.path(fig_dir, "path_A_geometric_upper_bound_petm_cores.png")), collapse = "\n"))
cat("\n")
