#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(ggplot2)
  library(dtw)
  library(zoo)
  library(scales)
})

root <- normalizePath(getwd())
scan_path <- file.path(root, "data/source_standardized/scan_ms_cleaned_standardized.csv")
ams_path <- file.path(root, "data/source_standardized/ams_discrete_ms_for_dtw.csv")

align_dir <- file.path(root, "data/workflow/01_alignment")
fig_dir <- file.path(root, "outputs/paper1_workflow/07_figures")
dir.create(align_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

grid_step_m <- 0.05
smooth_window_m <- 0.25
dtw_bands_m <- c(0.25, 0.50, 1.00, 2.00)
reference_band_m <- 0.50
petm_lo <- 65.0
petm_hi <- 78.0
analysis_lo <- 6.45
analysis_hi <- 125.0
transition_depth <- 72.0
cie_peak_depth <- 72.15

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
  if (k %% 2 == 0) k <- k + 1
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

summarise_delta_window <- function(delta_tbl, lo, hi, label) {
  delta_tbl %>%
    filter(sample_depth_m >= lo, sample_depth_m <= hi) %>%
    group_by(band_m, window_size) %>%
    summarise(
      window = label,
      n_depths = n(),
      median_abs_delta_cm = median(abs(delta_cm), na.rm = TRUE),
      p95_abs_delta_cm = as.numeric(quantile(abs(delta_cm), 0.95, na.rm = TRUE)),
      max_abs_delta_cm = max(abs(delta_cm), na.rm = TRUE),
      mean_signed_delta_cm = mean(delta_cm, na.rm = TRUE),
      .groups = "drop"
    )
}

scan <- read_csv(scan_path, show_col_types = FALSE) %>%
  transmute(Depth_scan = as.numeric(Depth_scan), MS_scan = as.numeric(MS_scan)) %>%
  filter(is.finite(Depth_scan), is.finite(MS_scan)) %>%
  arrange(Depth_scan)

ams <- read_csv(ams_path, show_col_types = FALSE) %>%
  transmute(sample_ID, Depth_sample = as.numeric(Depth_sample), MS_disc = as.numeric(MS_disc)) %>%
  filter(is.finite(Depth_sample), is.finite(MS_disc)) %>%
  arrange(Depth_sample)

full_lo <- max(0, min(scan$Depth_scan, na.rm = TRUE), min(ams$Depth_sample, na.rm = TRUE))
full_hi <- min(max(scan$Depth_scan, na.rm = TRUE), max(ams$Depth_sample, na.rm = TRUE))
dtw_grid <- seq(full_lo, full_hi, by = grid_step_m)

scan_fun <- approxfun(scan$Depth_scan, scan$MS_scan, rule = 2)
ams_fun <- approxfun(ams$Depth_sample, ams$MS_disc, rule = 2)

scan_grid <- scan_fun(dtw_grid)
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
write_csv(dtw_input, file.path(align_dir, "path_B_full_core_dtw_input_common_grid.csv"))

direct_compare <- ams %>%
  filter(Depth_sample >= full_lo, Depth_sample <= full_hi) %>%
  mutate(scan_at_sample = scan_fun(Depth_sample))

full_input_summary <- tibble(
  metric = c(
    "full_core_depth_min_m",
    "full_core_depth_max_m",
    "grid_step_m",
    "smoothing_window_m",
    "scan_rows_total",
    "ams_rows_total",
    "ams_rows_full_core",
    "direct_pearson_full_core",
    "direct_spearman_full_core"
  ),
  value = c(
    full_lo,
    full_hi,
    grid_step_m,
    smooth_window_m,
    nrow(scan),
    nrow(ams),
    nrow(direct_compare),
    cor(direct_compare$scan_at_sample, direct_compare$MS_disc, use = "complete.obs"),
    cor(direct_compare$scan_at_sample, direct_compare$MS_disc, method = "spearman", use = "complete.obs")
  )
)
write_csv(full_input_summary, file.path(align_dir, "path_B_full_core_input_summary.csv"))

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

  summary <- tibble(
    band_m = band_m,
    window_size = window_size,
    distance = fit$distance,
    normalized_distance = fit$normalizedDistance,
    n_path_points = nrow(path),
    delta_at_72_cm = nearest_value(delta_by_depth$sample_depth_m, delta_by_depth$delta_cm, transition_depth),
    delta_at_cie_peak_72_15_cm = nearest_value(delta_by_depth$sample_depth_m, delta_by_depth$delta_cm, cie_peak_depth)
  )

  list(path = path, delta_by_depth = delta_by_depth, summary = summary)
}

dtw_results <- lapply(dtw_bands_m, run_dtw_band)
dtw_paths <- bind_rows(lapply(dtw_results, `[[`, "path"))
dtw_delta <- bind_rows(lapply(dtw_results, `[[`, "delta_by_depth"))
dtw_summary_core <- bind_rows(lapply(dtw_results, `[[`, "summary"))

window_summary <- bind_rows(
  summarise_delta_window(dtw_delta, full_lo, full_hi, "0-150.29 m full core"),
  summarise_delta_window(dtw_delta, analysis_lo, analysis_hi, "6.45-125 m analysis interval"),
  summarise_delta_window(dtw_delta, petm_lo, petm_hi, "65-78 m PETM interval")
)

delta_72_range_cm <- max(dtw_summary_core$delta_at_72_cm, na.rm = TRUE) -
  min(dtw_summary_core$delta_at_72_cm, na.rm = TRUE)

dtw_summary <- dtw_summary_core %>%
  left_join(window_summary, by = c("band_m", "window_size")) %>%
  mutate(
    delta_72_band_range_cm = delta_72_range_cm,
    stability_72_within_5cm = delta_72_range_cm <= 5
  ) %>%
  relocate(window, .after = window_size)

write_csv(dtw_paths, file.path(align_dir, "path_B_full_core_warping_paths_all_bands.csv"))
write_csv(dtw_delta, file.path(align_dir, "path_B_full_core_delta_by_depth_all_bands.csv"))
write_csv(dtw_summary, file.path(align_dir, "path_B_full_core_dtw_bandwidth_window_summary.csv"))

ref_path <- dtw_paths %>% filter(band_m == reference_band_m)
ref_delta <- dtw_delta %>% filter(band_m == reference_band_m)
write_csv(ref_path, file.path(align_dir, "path_B_full_core_warping_path_reference_0_50m.csv"))
write_csv(ref_delta, file.path(align_dir, "path_B_full_core_delta_by_depth_reference_0_50m.csv"))

scan_plot <- tibble(
  Depth = dtw_grid,
  MS_z = scan_dtw,
  dataset = "Scan MS"
)
ams_plot <- direct_compare %>%
  mutate(
    MS_z = robust_z(MS_disc),
    dataset = "AMS discrete MS"
  )

ms_compare_plot <- ggplot() +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = petm_lo, ymax = petm_hi, fill = "#f3d477", alpha = 0.18) +
  geom_path(data = scan_plot, aes(x = MS_z, y = Depth, color = "Scan MS"), linewidth = 0.28) +
  geom_point(data = ams_plot, aes(x = MS_z, y = Depth_sample, color = "AMS discrete MS"), size = 1.1, alpha = 0.9) +
  scale_y_reverse(limits = c(full_hi, full_lo), expand = expansion(mult = c(0.005, 0.005))) +
  scale_color_manual(values = c("Scan MS" = "#303835", "AMS discrete MS" = "#b4532a"), name = NULL) +
  labs(
    title = "Full-core scan MS vs AMS discrete MS",
    subtitle = sprintf("Common interval %.2f-%.2f m; PETM interval shaded", full_lo, full_hi),
    x = "Robust z-score",
    y = "Depth (m)"
  ) +
  theme_classic(base_size = 12) +
  theme(
    plot.title = element_text(size = 17, face = "bold", color = "#162019"),
    plot.subtitle = element_text(size = 11, color = "#59645d"),
    legend.position = "top",
    panel.grid.major = element_line(color = "grey88", linewidth = 0.25),
    panel.grid.minor = element_blank()
  )

path_fig <- ggplot(ref_path, aes(x = sample_depth_m, y = scan_depth_m)) +
  geom_abline(slope = 1, intercept = 0, color = "grey45", linewidth = 0.45, linetype = "dashed") +
  geom_path(color = "#315f8f", linewidth = 0.42, alpha = 0.95) +
  coord_equal(xlim = c(full_lo, full_hi), ylim = c(full_lo, full_hi), expand = TRUE) +
  labs(
    title = "Full-core reference DTW warping path",
    subtitle = "Band = 0.50 m; dashed line = one-to-one depth relation",
    x = "AMS/sample-grid depth (m)",
    y = "Scan-grid depth (m)"
  ) +
  theme_classic(base_size = 12) +
  theme(
    plot.title = element_text(size = 17, face = "bold", color = "#162019"),
    plot.subtitle = element_text(size = 11, color = "#59645d"),
    panel.grid.major = element_line(color = "grey88", linewidth = 0.25)
  )

delta_plot_data <- dtw_delta %>%
  mutate(band_label = paste0("band ", sprintf("%.2f", band_m), " m"))

delta_fig <- ggplot(delta_plot_data, aes(x = delta_cm, y = sample_depth_m, color = band_label)) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = petm_lo, ymax = petm_hi, fill = "#f3d477", alpha = 0.16) +
  geom_vline(xintercept = 0, color = "grey35", linewidth = 0.4, linetype = "dashed") +
  geom_hline(yintercept = transition_depth, color = "#59645d", linewidth = 0.4, linetype = "dotted") +
  geom_path(linewidth = 0.36, alpha = 0.95) +
  scale_y_reverse(limits = c(full_hi, full_lo), expand = expansion(mult = c(0.005, 0.005))) +
  scale_x_continuous(breaks = pretty_breaks(7)) +
  scale_color_brewer(palette = "Dark2", name = NULL) +
  labs(
    title = "Full-core DTW offset by depth",
    subtitle = "Delta = scan depth - sample depth; PETM interval shaded",
    x = "Delta (cm)",
    y = "Depth (m)"
  ) +
  theme_classic(base_size = 12) +
  theme(
    plot.title = element_text(size = 17, face = "bold", color = "#162019"),
    plot.subtitle = element_text(size = 11, color = "#59645d"),
    legend.position = "top",
    panel.grid.major = element_line(color = "grey88", linewidth = 0.25),
    panel.grid.minor = element_blank()
  )

ref_delta_fig <- ggplot(ref_delta, aes(x = delta_cm, y = sample_depth_m)) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = petm_lo, ymax = petm_hi, fill = "#f3d477", alpha = 0.16) +
  geom_vline(xintercept = 0, color = "grey35", linewidth = 0.4, linetype = "dashed") +
  geom_hline(yintercept = transition_depth, color = "#59645d", linewidth = 0.4, linetype = "dotted") +
  geom_path(color = "#d95f02", linewidth = 0.45, alpha = 0.96) +
  scale_y_reverse(limits = c(full_hi, full_lo), expand = expansion(mult = c(0.005, 0.005))) +
  scale_x_continuous(limits = c(-70, 70), breaks = seq(-50, 50, by = 25), expand = expansion(mult = c(0.02, 0.02))) +
  labs(
    title = "Full-core DTW offset by depth",
    subtitle = "Reference band = 0.50 m; Delta = scan depth - sample depth",
    x = "Delta (cm)",
    y = "Depth (m)"
  ) +
  theme_classic(base_size = 12) +
  theme(
    plot.title = element_text(size = 17, face = "bold", color = "#162019"),
    plot.subtitle = element_text(size = 11, color = "#59645d"),
    panel.grid.major = element_line(color = "grey88", linewidth = 0.25),
    panel.grid.minor = element_blank()
  )

ggsave(file.path(fig_dir, "ms_scan_vs_ams_full_core_0_150m.png"), ms_compare_plot, width = 5.6, height = 8.6, dpi = 320, bg = "white")
ggsave(file.path(fig_dir, "ms_scan_vs_ams_full_core_0_150m.pdf"), ms_compare_plot, width = 5.6, height = 8.6, bg = "white")
ggsave(file.path(fig_dir, "path_B_full_core_dtw_warping_path_reference_0_50m.png"), path_fig, width = 7.2, height = 6.8, dpi = 320, bg = "white")
ggsave(file.path(fig_dir, "path_B_full_core_dtw_warping_path_reference_0_50m.pdf"), path_fig, width = 7.2, height = 6.8, bg = "white")
ggsave(file.path(fig_dir, "path_B_full_core_dtw_delta_by_depth.png"), delta_fig, width = 6.4, height = 8.6, dpi = 320, bg = "white")
ggsave(file.path(fig_dir, "path_B_full_core_dtw_delta_by_depth.pdf"), delta_fig, width = 6.4, height = 8.6, bg = "white")
ggsave(file.path(fig_dir, "path_B_full_core_dtw_delta_by_depth_reference_0_50m.png"), ref_delta_fig, width = 5.6, height = 8.6, dpi = 320, bg = "white")
ggsave(file.path(fig_dir, "path_B_full_core_dtw_delta_by_depth_reference_0_50m.pdf"), ref_delta_fig, width = 5.6, height = 8.6, bg = "white")

report <- paste0(
  "# Full-Core DTW Alignment\n\n",
  "- Common depth interval: ", sprintf("%.2f", full_lo), "-", sprintf("%.2f", full_hi), " m\n",
  "- Grid step: ", grid_step_m, " m\n",
  "- Smoothing window: ", smooth_window_m, " m\n",
  "- Reference band: ", reference_band_m, " m\n",
  "- Direct Pearson correlation at AMS depths: ",
  sprintf("%.3f", full_input_summary$value[full_input_summary$metric == "direct_pearson_full_core"]), "\n",
  "- Direct Spearman correlation at AMS depths: ",
  sprintf("%.3f", full_input_summary$value[full_input_summary$metric == "direct_spearman_full_core"]), "\n",
  "- 72 m band sensitivity: ", sprintf("%.2f", delta_72_range_cm), " cm\n"
)
writeLines(report, file.path(align_dir, "path_B_full_core_dtw_report.md"))

message("Saved: ", file.path(fig_dir, "path_B_full_core_dtw_delta_by_depth.png"))
message("Saved summary: ", file.path(align_dir, "path_B_full_core_dtw_bandwidth_window_summary.csv"))
