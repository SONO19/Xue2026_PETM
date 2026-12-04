#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(patchwork)
})

root <- normalizePath(getwd())
xrf_path <- file.path(root, "data/source_standardized/xrf_qc_filtered.csv")
scan_ms_path <- file.path(root, "data/source_standardized/scan_ms_cleaned_standardized.csv")
carb_path <- file.path(root, "data/source_standardized/carbon_isotope_standardized.csv")
org_path <- file.path(root, "data/source_standardized/organic_carbon_isotope_standardized.csv")
align_summary_path <- file.path(root, "data/workflow/01_alignment/path_B_dtw_bandwidth_summary.csv")

proxy_dir <- file.path(root, "data/workflow/02_proxy")
fig_dir <- file.path(root, "outputs/paper1_workflow/07_figures")
dir.create(proxy_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

bin_width_m <- 0.05
plot_smooth_bins <- 3
overview_lo <- 6.45
overview_hi <- 125.0
cie_lo <- 60.0
cie_hi <- 80.0
etm2_lo <- 0.0
etm2_hi <- 20.0
petm_lo <- 65.0
petm_hi <- 78.0
transition_depth <- 72.0

safe_log10_ratio <- function(numerator, denominator) {
  out <- rep(NA_real_, length(numerator))
  ok <- is.finite(numerator) & is.finite(denominator) & numerator > 0 & denominator > 0
  out[ok] <- log10(numerator[ok] / denominator[ok])
  out
}

robust_z <- function(x) {
  center <- median(x, na.rm = TRUE)
  scale <- mad(x, constant = 1.4826, na.rm = TRUE)
  if (!is.finite(scale) || scale == 0) {
    scale <- sd(x, na.rm = TRUE)
  }
  (x - center) / scale
}

roll_median <- function(x, k = 3) {
  if (k <= 1) {
    return(x)
  }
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

nearest <- function(depth, value, target) {
  i <- which.min(abs(depth - target))
  value[i]
}

xrf <- read_csv(xrf_path, show_col_types = FALSE) %>%
  mutate(across(c(Depth, Ti, Ca, Fe, K, Rb, Sr), as.numeric)) %>%
  filter(!is.na(Depth)) %>%
  mutate(
    log_Ti_Ca = safe_log10_ratio(Ti, Ca),
    log_Fe_Ca = safe_log10_ratio(Fe, Ca),
    log_K_Ca = safe_log10_ratio(K, Ca),
    log_Rb_Sr = safe_log10_ratio(Rb, Sr),
    log_Ca_Sr = safe_log10_ratio(Ca, Sr),
    Depth_bin = round(Depth / bin_width_m) * bin_width_m
  )

scan <- read_csv(scan_ms_path, show_col_types = FALSE) %>%
  transmute(
    Depth_scan = as.numeric(Depth_scan),
    MS_scan = as.numeric(MS_scan),
    Depth_bin = round(Depth_scan / bin_width_m) * bin_width_m
  ) %>%
  filter(!is.na(Depth_scan), !is.na(MS_scan))

carb <- read_csv(carb_path, show_col_types = FALSE) %>%
  transmute(
    sample_ID,
    Depth_sample = as.numeric(Depth_sample),
    d13C_bulk = as.numeric(d13C),
    d18O = as.numeric(d18O)
  ) %>%
  filter(!is.na(Depth_sample))

org <- read_csv(org_path, show_col_types = FALSE) %>%
  transmute(
    sample_ID,
    Depth_sample = as.numeric(Depth_sample),
    d13C_org = as.numeric(d13C_org),
    original_Depth_sample = as.numeric(original_Depth_sample),
    depth_correction_m = as.numeric(depth_correction_m)
  ) %>%
  filter(!is.na(Depth_sample))

xrf_binned <- xrf %>%
  group_by(Depth_bin) %>%
  summarise(
    n_xrf = n(),
    log_Ti_Ca = median(log_Ti_Ca, na.rm = TRUE),
    log_Fe_Ca = median(log_Fe_Ca, na.rm = TRUE),
    log_K_Ca = median(log_K_Ca, na.rm = TRUE),
    log_Rb_Sr = median(log_Rb_Sr, na.rm = TRUE),
    log_Ca_Sr = median(log_Ca_Sr, na.rm = TRUE),
    Ti = median(Ti, na.rm = TRUE),
    Ca = median(Ca, na.rm = TRUE),
    Fe = median(Fe, na.rm = TRUE),
    K = median(K, na.rm = TRUE),
    Rb = median(Rb, na.rm = TRUE),
    Sr = median(Sr, na.rm = TRUE),
    .groups = "drop"
  )

scan_binned <- scan %>%
  group_by(Depth_bin) %>%
  summarise(
    n_scan_ms = n(),
    MS_scan = median(MS_scan, na.rm = TRUE),
    .groups = "drop"
  )

depth_bins <- tibble(Depth = seq(0, 125, by = bin_width_m)) %>%
  mutate(Depth_bin = Depth)

proxy_master <- depth_bins %>%
  left_join(xrf_binned, by = "Depth_bin") %>%
  left_join(scan_binned, by = "Depth_bin") %>%
  mutate(
    MS_scan_z = robust_z(MS_scan),
    log_Ti_Ca_smooth = roll_median(log_Ti_Ca, plot_smooth_bins),
    log_Fe_Ca_smooth = roll_median(log_Fe_Ca, plot_smooth_bins),
    log_K_Ca_smooth = roll_median(log_K_Ca, plot_smooth_bins),
    log_Rb_Sr_smooth = roll_median(log_Rb_Sr, plot_smooth_bins),
    log_Ca_Sr_smooth = roll_median(log_Ca_Sr, plot_smooth_bins),
    MS_scan_z_smooth = roll_median(MS_scan_z, plot_smooth_bins)
  ) %>%
  select(-Depth_bin)

write_csv(xrf %>% select(Depth, filename, cps, MSE, Data_validity_workflow, starts_with("log_"), Ti, Ca, Fe, K, Rb, Sr),
          file.path(proxy_dir, "xrf_log_ratio_point_table.csv"))
write_csv(xrf_binned, file.path(proxy_dir, "xrf_log_ratio_5cm_binned.csv"))
write_csv(scan_binned, file.path(proxy_dir, "scan_ms_5cm_binned.csv"))
write_csv(proxy_master, file.path(proxy_dir, "proxy_master_5cm_depth_grid.csv"))
write_csv(carb, file.path(proxy_dir, "carbonate_isotope_points_for_fig2.csv"))
write_csv(org, file.path(proxy_dir, "organic_isotope_points_for_fig2.csv"))

isotope_summary <- bind_rows(
  carb %>%
    transmute(proxy = "Whole-rock d13C", Depth_sample, value = d13C_bulk, sample_ID),
  carb %>%
    transmute(proxy = "d18O", Depth_sample, value = d18O, sample_ID),
  org %>%
    transmute(proxy = "Organic d13C", Depth_sample, value = d13C_org, sample_ID)
) %>%
  filter(!is.na(value)) %>%
  crossing(window = c("CIE_60_80m", "ETM2_0_20m")) %>%
  mutate(
    lo = if_else(window == "CIE_60_80m", cie_lo, etm2_lo),
    hi = if_else(window == "CIE_60_80m", cie_hi, etm2_hi)
  ) %>%
  filter(Depth_sample >= lo, Depth_sample <= hi) %>%
  group_by(window, proxy) %>%
  summarise(
    n = n(),
    min_value = value[which.min(value)],
    min_depth_m = Depth_sample[which.min(value)],
    min_sample_ID = sample_ID[which.min(value)],
    max_value = value[which.max(value)],
    max_depth_m = Depth_sample[which.max(value)],
    max_sample_ID = sample_ID[which.max(value)],
    .groups = "drop"
  )

transition_summary <- proxy_master %>%
  filter(Depth >= 70.5, Depth <= 73.5) %>%
  summarise(
    across(
      c(log_Ti_Ca, log_Fe_Ca, log_K_Ca, log_Rb_Sr, log_Ca_Sr, MS_scan_z),
      list(
        pre_70_5_71_5 = ~ median(.x[Depth >= 70.5 & Depth <= 71.5], na.rm = TRUE),
        post_72_5_73_5 = ~ median(.x[Depth >= 72.5 & Depth <= 73.5], na.rm = TRUE)
      ),
      .names = "{.col}_{.fn}"
    )
  ) %>%
  pivot_longer(everything(), names_to = "metric", values_to = "value") %>%
  separate(
    metric,
    into = c("proxy", "window"),
    sep = "_(?=pre|post)",
    remove = TRUE
  ) %>%
  pivot_wider(names_from = window, values_from = value) %>%
  mutate(delta_post_minus_pre = post_72_5_73_5 - pre_70_5_71_5)

write_csv(isotope_summary, file.path(proxy_dir, "isotope_event_depth_summary.csv"))
write_csv(transition_summary, file.path(proxy_dir, "proxy_72m_pre_post_summary.csv"))

dtw_note <- "DTW not applied"
if (file.exists(align_summary_path)) {
  dtw_summary <- read_csv(align_summary_path, show_col_types = FALSE)
  range_cm <- unique(dtw_summary$delta_72_band_range_cm)[1]
  stable <- unique(dtw_summary$stability_72_within_5cm)[1]
  dtw_note <- paste0(
    "MS-DTW diagnostic: ",
    ifelse(isTRUE(stable), "stable", "unstable"),
    "; 72 m band range = ",
    sprintf("%.1f", range_cm),
    " cm; no DTW correction applied"
  )
}

cie_bulk_peak <- isotope_summary %>%
  filter(window == "CIE_60_80m", proxy == "Whole-rock d13C") %>%
  pull(min_depth_m)
cie_org_peak <- isotope_summary %>%
  filter(window == "CIE_60_80m", proxy == "Organic d13C") %>%
  pull(min_depth_m)
etm2_bulk_peak <- isotope_summary %>%
  filter(window == "ETM2_0_20m", proxy == "Whole-rock d13C") %>%
  pull(min_depth_m)
etm2_org_peak <- isotope_summary %>%
  filter(window == "ETM2_0_20m", proxy == "Organic d13C") %>%
  pull(min_depth_m)

proxy_labels <- c(
  log_Ti_Ca_smooth = "log10(Ti/Ca)",
  log_Fe_Ca_smooth = "log10(Fe/Ca)",
  log_K_Ca_smooth = "log10(K/Ca)",
  log_Rb_Sr_smooth = "log10(Rb/Sr)",
  log_Ca_Sr_smooth = "log10(Ca/Sr)",
  MS_scan_z_smooth = "Scan MS (robust z)",
  d13C_bulk = "Whole-rock d13C",
  d13C_org = "Organic d13C"
)

proxy_colors <- c(
  log_Ti_Ca_smooth = "#7c6f2f",
  log_Fe_Ca_smooth = "#8a4f2a",
  log_K_Ca_smooth = "#8d6a9f",
  log_Rb_Sr_smooth = "#2c7a7b",
  log_Ca_Sr_smooth = "#4c7f2f",
  MS_scan_z_smooth = "#404040",
  d13C_bulk = "#9a4f2a",
  d13C_org = "#2f6b4f"
)

make_proxy_panel <- function(proxy_name, lo, hi, show_ylabel = FALSE, event_lines = TRUE) {
  p <- ggplot() +
    scale_y_reverse(limits = c(hi, lo), expand = expansion(mult = c(0.01, 0.01))) +
    scale_x_continuous(expand = expansion(mult = c(0.08, 0.12))) +
    labs(
      title = proxy_labels[[proxy_name]],
      x = NULL,
      y = if (show_ylabel) "Depth (m)" else NULL
    ) +
    theme_classic(base_size = 9) +
    theme(
      plot.title = element_text(size = 9.5, hjust = 0.5),
      axis.text = element_text(size = 7.5),
      axis.title.y = element_text(size = 9),
      panel.grid.major = element_line(color = "grey88", linewidth = 0.22),
      panel.grid.minor = element_blank()
    )

  if (lo <= petm_hi && hi >= petm_lo) {
    p <- p +
      annotate("rect", xmin = -Inf, xmax = Inf, ymin = petm_lo, ymax = petm_hi, fill = "#f3d477", alpha = 0.18)
  }
  if (event_lines) {
    if (lo <= transition_depth && hi >= transition_depth) {
      p <- p + geom_hline(yintercept = transition_depth, linewidth = 0.35, linetype = "dashed", color = "#b91c1c")
    }
    if (lo <= cie_bulk_peak && hi >= cie_bulk_peak) {
      p <- p + geom_hline(yintercept = cie_bulk_peak, linewidth = 0.25, linetype = "dotted", color = "#9a4f2a")
    }
    if (lo <= cie_org_peak && hi >= cie_org_peak) {
      p <- p + geom_hline(yintercept = cie_org_peak, linewidth = 0.25, linetype = "dotted", color = "#2f6b4f")
    }
    if (lo <= etm2_bulk_peak && hi >= etm2_bulk_peak) {
      p <- p + geom_hline(yintercept = etm2_bulk_peak, linewidth = 0.25, linetype = "dotted", color = "#9a4f2a")
    }
    if (lo <= etm2_org_peak && hi >= etm2_org_peak) {
      p <- p + geom_hline(yintercept = etm2_org_peak, linewidth = 0.25, linetype = "dotted", color = "#2f6b4f")
    }
  }

  if (proxy_name %in% c("d13C_bulk", "d13C_org")) {
    point_data <- if (proxy_name == "d13C_bulk") {
      carb %>% transmute(Depth = Depth_sample, value = d13C_bulk)
    } else {
      org %>% transmute(Depth = Depth_sample, value = d13C_org)
    }
    point_data <- point_data %>% filter(Depth >= lo, Depth <= hi, !is.na(value))
    p <- p +
      geom_path(data = point_data, aes(x = value, y = Depth), color = proxy_colors[[proxy_name]], linewidth = 0.45) +
      geom_point(data = point_data, aes(x = value, y = Depth), color = proxy_colors[[proxy_name]], size = 1.5, alpha = 0.95)
  } else {
    line_data <- proxy_master %>%
      filter(Depth >= lo, Depth <= hi) %>%
      transmute(Depth, value = .data[[proxy_name]]) %>%
      filter(!is.na(value))
    p <- p +
      geom_path(data = line_data, aes(x = value, y = Depth), color = proxy_colors[[proxy_name]], linewidth = 0.42)
  }
  p
}

plot_stack <- function(lo, hi, file_stem, title, width = 13.8, height = 7.8) {
  variables <- c(
    "log_Ti_Ca_smooth",
    "log_Fe_Ca_smooth",
    "log_K_Ca_smooth",
    "log_Rb_Sr_smooth",
    "log_Ca_Sr_smooth",
    "MS_scan_z_smooth",
    "d13C_bulk",
    "d13C_org"
  )
  panels <- lapply(seq_along(variables), function(i) {
    make_proxy_panel(variables[[i]], lo, hi, show_ylabel = i == 1)
  })
  p <- wrap_plots(panels, nrow = 1) +
    plot_annotation(
      title = title,
      subtitle = dtw_note,
      theme = theme(
        plot.title = element_text(size = 13, hjust = 0.5),
        plot.subtitle = element_text(size = 8.5, hjust = 0.5, color = "grey30")
      )
    )
  png_path <- file.path(fig_dir, paste0(file_stem, ".png"))
  pdf_path <- file.path(fig_dir, paste0(file_stem, ".pdf"))
  ggsave(png_path, p, width = width, height = height, dpi = 300, bg = "white")
  ggsave(pdf_path, p, width = width, height = height, bg = "white")
  png_path
}

figs <- c(
  plot_stack(overview_lo, overview_hi, "fig2_proxy_stack_overview_6_45_125m", "Fig 2 draft: independent proxies, 6.45-125 m", height = 8.6),
  plot_stack(cie_lo, cie_hi, "fig2_proxy_stack_CIE_60_80m", "Fig 2 draft: PETM/CIE interval, 60-80 m", height = 7.8),
  plot_stack(etm2_lo, etm2_hi, "fig2_proxy_stack_ETM2_0_20m", "ETM2 context: independent proxies, 0-20 m", height = 7.8)
)

report <- paste0(
  "# Proxy Master Table and Fig 2 Draft\n\n",
  "## Inputs\n\n",
  "- XRF filtered rows: ", nrow(xrf), "\n",
  "- Scan MS rows: ", nrow(scan), "\n",
  "- Carbonate isotope samples: ", nrow(carb), "\n",
  "- Organic isotope samples: ", nrow(org), "\n",
  "- Depth grid/bin width: ", bin_width_m, " m\n\n",
  "## Event Depths From Isotope Minima\n\n",
  "- PETM organic d13C minimum: ", sprintf("%.2f", cie_org_peak), " m\n",
  "- PETM whole-rock d13C minimum: ", sprintf("%.2f", cie_bulk_peak), " m\n",
  "- ETM2 organic d13C minimum: ", sprintf("%.2f", etm2_org_peak), " m\n",
  "- ETM2 whole-rock d13C minimum: ", sprintf("%.2f", etm2_bulk_peak), " m\n\n",
  "## Alignment Policy\n\n",
  "- ", dtw_note, "\n",
  "- Fig 2 draft is plotted in observed depth domain; PC1 is not included.\n\n",
  "## Outputs\n\n",
  "- `proxy_master_5cm_depth_grid.csv`\n",
  "- `xrf_log_ratio_5cm_binned.csv`\n",
  "- `proxy_72m_pre_post_summary.csv`\n",
  "- `isotope_event_depth_summary.csv`\n"
)

writeLines(report, file.path(proxy_dir, "proxy_master_and_fig2_report.md"))

cat(report)
cat("\nFigures:\n")
cat(paste0("- ", figs, collapse = "\n"), "\n", sep = "")
