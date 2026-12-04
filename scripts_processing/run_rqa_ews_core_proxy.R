#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(patchwork)
})

root <- normalizePath(getwd())

core_path <- file.path(root, "data/workflow/02_proxy/analysis_proxy_core_5cm.csv")
stage_path <- file.path(root, "data/workflow/02_proxy/petm_cie_stages_from_carbonate_d13c.csv")

rqa_dir <- file.path(root, "outputs/paper1_workflow/04_rqa")
ews_dir <- file.path(root, "outputs/paper1_workflow/05_ews")
fig_dir <- file.path(root, "outputs/paper1_workflow/07_figures")
dir.create(rqa_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(ews_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

analysis_lo <- 6.45
analysis_hi <- 125
event_lo <- 65
event_hi <- 78
transition_depth <- 72
main_window_m <- 3.0
main_step_m <- 0.25
bin_width_m <- 0.05
surrogate_n <- 99
iaaft_iter <- 50

proxy_def <- tibble(
  proxy = c("Ca_Fe", "Ti_Ca", "K_Ca", "Rb_Sr", "Ca_Sr", "MS", "PC1"),
  label = c("Ca/Fe inverted", "Ti/Ca", "K/Ca", "Rb/Sr", "Ca/Sr inverted", "MS scan", "PC1"),
  column = c(
    "z_Ca_Fe_smooth",
    "z_Ti_Ca_smooth",
    "z_K_Ca_smooth",
    "z_Rb_Sr_smooth",
    "z_Ca_Sr_smooth",
    "z_MS_smooth",
    "z_PC1_smooth"
  ),
  orientation = c(-1, 1, 1, 1, -1, 1, 1)
)

matrix_def <- list(
  Matrix_A = c("Ca_Fe", "Rb_Sr", "Ca_Sr", "MS"),
  Matrix_B = c("Ti_Ca", "K_Ca", "Rb_Sr", "Ca_Sr", "MS"),
  PC1_MS = c("PC1", "MS")
)

series_labels <- c(
  Ca_Fe = "Ca/Fe inverted",
  Ti_Ca = "Ti/Ca",
  K_Ca = "K/Ca",
  Rb_Sr = "Rb/Sr",
  Ca_Sr = "Ca/Sr inverted",
  MS = "MS scan",
  PC1 = "PC1",
  Matrix_A = "Matrix A",
  Matrix_B = "Matrix B",
  PC1_MS = "PC1 + MS"
)

main_series <- c("Matrix_A", "Matrix_B", "PC1")
surrogate_series <- main_series
main_colors <- c(
  Matrix_A = "#d95f02",
  Matrix_B = "#1b9e77",
  PC1 = "#4f83cc"
)

metric_names <- c(
  DET = "RQA DET",
  LAM = "RQA LAM",
  ENTR = "RQA ENTR",
  variance = "EWS variance",
  ar1 = "EWS AR1"
)

message("Reading proxy table...")
core <- read_csv(core_path, show_col_types = FALSE)
stages <- read_csv(stage_path, show_col_types = FALSE)

required_cols <- c("Depth", proxy_def$column)
missing_cols <- setdiff(required_cols, names(core))
if (length(missing_cols) > 0) {
  stop("Missing required columns in analysis proxy table: ", paste(missing_cols, collapse = ", "))
}

stage_depth_range <- range(c(stages$top_depth_m, stages$base_depth_m), na.rm = TRUE)
poe <- stages %>% filter(stage_short == "POE")
onset <- stages %>% filter(stage_short == "Onset")
approach_old_depth <- if (nrow(poe) > 0) max(poe$base_depth_m, poe$top_depth_m, na.rm = TRUE) else 77
approach_young_depth <- if (nrow(onset) > 0) min(onset$base_depth_m, onset$top_depth_m, na.rm = TRUE) else 72.3

rescale01 <- function(x) {
  rng <- range(x, na.rm = TRUE)
  if (!all(is.finite(rng)) || diff(rng) == 0) {
    return(rep(NA_real_, length(x)))
  }
  (x - rng[1]) / diff(rng)
}

zscore <- function(x) {
  s <- sd(x, na.rm = TRUE)
  if (!is.finite(s) || s == 0) {
    return(rep(NA_real_, length(x)))
  }
  (x - mean(x, na.rm = TRUE)) / s
}

stage_for_depth <- function(depth) {
  vapply(depth, function(d) {
    hit <- stages %>%
      filter(d >= pmin(top_depth_m, base_depth_m), d <= pmax(top_depth_m, base_depth_m))
    if (nrow(hit) == 0) {
      return(NA_character_)
    }
    hit$stage_short[1]
  }, character(1))
}

make_series_table <- function(core) {
  base <- core %>%
    filter(Depth >= analysis_lo, Depth <= analysis_hi) %>%
    arrange(desc(Depth)) %>%
    mutate(time_index = row_number())

  for (i in seq_len(nrow(proxy_def))) {
    p <- proxy_def$proxy[i]
    base[[p]] <- base[[proxy_def$column[i]]] * proxy_def$orientation[i]
  }

  for (nm in names(matrix_def)) {
    cols <- matrix_def[[nm]]
    base[[nm]] <- rowMeans(base[, cols, drop = FALSE], na.rm = TRUE)
    base[[nm]][rowSums(is.finite(as.matrix(base[, cols, drop = FALSE]))) < 2] <- NA_real_
  }

  base %>%
    select(Depth, time_index, all_of(c(proxy_def$proxy, names(matrix_def)))) %>%
    pivot_longer(-c(Depth, time_index), names_to = "series", values_to = "value") %>%
    mutate(
      series_label = unname(series_labels[series]),
      in_event_window = Depth >= event_lo & Depth <= event_hi,
      stage_short = stage_for_depth(Depth)
    )
}

run_lengths_true <- function(v) {
  if (length(v) == 0) {
    return(integer())
  }
  r <- rle(as.logical(v))
  r$lengths[which(r$values)]
}

diag_vector <- function(mat, offset) {
  n <- nrow(mat)
  if (offset >= 0) {
    len <- n - offset
    if (len <= 0) {
      return(logical())
    }
    return(mat[cbind(seq_len(len), seq_len(len) + offset)])
  }
  offset <- abs(offset)
  len <- n - offset
  if (len <= 0) {
    return(logical())
  }
  mat[cbind(seq_len(len) + offset, seq_len(len))]
}

rqa_one_window <- function(y, embed_dim = 2, delay = 2, recurrence_rate = 0.10, min_line = 2) {
  y <- y[is.finite(y)]
  if (length(y) < embed_dim * delay + 12 || sd(y) == 0) {
    return(c(RR = NA_real_, DET = NA_real_, LAM = NA_real_, ENTR = NA_real_, threshold = NA_real_, n_embed = NA_real_))
  }

  y <- as.numeric(zscore(y))
  n_embed <- length(y) - (embed_dim - 1) * delay
  if (n_embed < 12) {
    return(c(RR = NA_real_, DET = NA_real_, LAM = NA_real_, ENTR = NA_real_, threshold = NA_real_, n_embed = n_embed))
  }

  emb <- sapply(seq_len(embed_dim), function(k) {
    start <- 1 + (k - 1) * delay
    y[start:(start + n_embed - 1)]
  })
  d <- as.matrix(dist(emb, method = "euclidean"))
  dist_vals <- d[upper.tri(d)]
  dist_vals <- dist_vals[is.finite(dist_vals)]
  if (length(dist_vals) == 0 || all(dist_vals == 0)) {
    return(c(RR = NA_real_, DET = NA_real_, LAM = NA_real_, ENTR = NA_real_, threshold = NA_real_, n_embed = n_embed))
  }

  threshold <- as.numeric(quantile(dist_vals, probs = recurrence_rate, names = FALSE, na.rm = TRUE))
  rec <- d <= threshold
  diag(rec) <- FALSE
  recurrent_points <- sum(rec, na.rm = TRUE)
  possible_points <- length(rec) - nrow(rec)
  rr <- recurrent_points / possible_points
  if (recurrent_points == 0) {
    return(c(RR = rr, DET = NA_real_, LAM = NA_real_, ENTR = NA_real_, threshold = threshold, n_embed = n_embed))
  }

  diag_lengths <- unlist(lapply(setdiff(seq(-(n_embed - 1), n_embed - 1), 0), function(k) {
    run_lengths_true(diag_vector(rec, k))
  }))
  diag_lengths <- diag_lengths[diag_lengths >= min_line]
  det_points <- sum(diag_lengths)
  det <- det_points / recurrent_points

  vertical_lengths <- unlist(lapply(seq_len(ncol(rec)), function(j) {
    run_lengths_true(rec[, j])
  }))
  vertical_lengths <- vertical_lengths[vertical_lengths >= min_line]
  lam_points <- sum(vertical_lengths)
  lam <- lam_points / recurrent_points

  entr <- NA_real_
  if (length(diag_lengths) > 1) {
    p <- as.numeric(table(diag_lengths))
    p <- p / sum(p)
    entr <- -sum(p * log(p))
  }

  c(RR = rr, DET = det, LAM = lam, ENTR = entr, threshold = threshold, n_embed = n_embed)
}

sliding_rqa <- function(series_df, window_m, step_m, embed_dim, delay, recurrence_rate) {
  x <- series_df %>%
    filter(is.finite(value)) %>%
    arrange(desc(Depth))
  if (nrow(x) < 30) {
    return(tibble())
  }

  centers <- seq(
    from = max(x$Depth, na.rm = TRUE) - window_m / 2,
    to = min(x$Depth, na.rm = TRUE) + window_m / 2,
    by = -step_m
  )

  bind_rows(lapply(centers, function(center) {
    window <- x %>%
      filter(Depth <= center + window_m / 2, Depth >= center - window_m / 2) %>%
      arrange(desc(Depth))
    metrics <- rqa_one_window(
      window$value,
      embed_dim = embed_dim,
      delay = delay,
      recurrence_rate = recurrence_rate
    )
    tibble(
      series = window$series[1],
      series_label = window$series_label[1],
      center_depth_m = center,
      time_mid = mean(window$time_index, na.rm = TRUE),
      window_m = window_m,
      step_m = step_m,
      embed_dim = embed_dim,
      delay = delay,
      recurrence_rate = recurrence_rate,
      n_points = nrow(window),
      RR = metrics[["RR"]],
      DET = metrics[["DET"]],
      LAM = metrics[["LAM"]],
      ENTR = metrics[["ENTR"]],
      threshold = metrics[["threshold"]],
      n_embed = metrics[["n_embed"]],
      stage_short = stage_for_depth(center)
    )
  }))
}

gaussian_kernel <- function(sigma_points) {
  radius <- max(3, ceiling(4 * sigma_points))
  x <- -radius:radius
  k <- exp(-0.5 * (x / sigma_points)^2)
  k / sum(k)
}

gaussian_smooth <- function(y, sigma_points) {
  k <- gaussian_kernel(sigma_points)
  as.numeric(stats::filter(y, filter = k, sides = 2))
}

detrend_series <- function(y, method, smooth_span_m = 8, bin_width_m = 0.05) {
  ok <- is.finite(y)
  out <- rep(NA_real_, length(y))
  if (sum(ok) < 40) {
    return(out)
  }

  yy <- y[ok]
  if (method == "gaussian") {
    sigma_points <- max(3, smooth_span_m / bin_width_m / 4)
    trend <- gaussian_smooth(yy, sigma_points)
    if (any(!is.finite(trend))) {
      idx <- seq_along(yy)
      good <- is.finite(trend)
      trend[!good] <- approx(idx[good], trend[good], idx[!good], rule = 2)$y
    }
    out[ok] <- yy - trend
  } else if (method == "loess") {
    t <- seq_along(yy)
    span <- min(0.75, max(0.08, smooth_span_m / length(yy)))
    fit <- loess(yy ~ t, span = span, degree = 1, family = "symmetric", control = loess.control(surface = "direct"))
    out[ok] <- yy - predict(fit, newdata = data.frame(t = t))
  } else {
    stop("Unsupported detrending method: ", method)
  }
  out
}

rolling_metric <- function(depth, time_index, residual, window_m, step_m) {
  x <- tibble(Depth = depth, time_index = time_index, residual = residual) %>%
    filter(is.finite(residual)) %>%
    arrange(desc(Depth))
  if (nrow(x) < 30) {
    return(tibble())
  }

  centers <- seq(
    from = max(x$Depth, na.rm = TRUE) - window_m / 2,
    to = min(x$Depth, na.rm = TRUE) + window_m / 2,
    by = -step_m
  )

  bind_rows(lapply(centers, function(center) {
    window <- x %>%
      filter(Depth <= center + window_m / 2, Depth >= center - window_m / 2) %>%
      arrange(desc(Depth))
    y <- window$residual
    ar1 <- NA_real_
    if (length(y) > 6 && sd(y, na.rm = TRUE) > 0) {
      ar1 <- suppressWarnings(cor(y[-length(y)], y[-1], use = "complete.obs"))
    }
    tibble(
      center_depth_m = center,
      time_mid = mean(window$time_index, na.rm = TRUE),
      n_points = nrow(window),
      variance = var(y, na.rm = TRUE),
      ar1 = ar1,
      stage_short = stage_for_depth(center)
    )
  }))
}

sliding_ews <- function(series_df, detrending, window_m, step_m, smooth_span_m = 8) {
  x <- series_df %>%
    filter(is.finite(value)) %>%
    arrange(desc(Depth))
  if (nrow(x) < 40) {
    return(tibble())
  }

  residual <- detrend_series(x$value, method = detrending, smooth_span_m = smooth_span_m)
  rolling_metric(x$Depth, x$time_index, residual, window_m = window_m, step_m = step_m) %>%
    mutate(
      series = x$series[1],
      series_label = x$series_label[1],
      detrending = detrending,
      window_m = window_m,
      step_m = step_m,
      smooth_span_m = smooth_span_m
    )
}

kendall_summary <- function(curve_df, metric_col, old_depth, young_depth) {
  sub <- curve_df %>%
    filter(
      center_depth_m <= old_depth,
      center_depth_m >= young_depth,
      is.finite(.data[[metric_col]])
    ) %>%
    arrange(time_mid)
  if (nrow(sub) < 5 || sd(sub[[metric_col]], na.rm = TRUE) == 0) {
    return(tibble(
      metric = metric_col,
      n_windows = nrow(sub),
      tau_old_to_young = NA_real_,
      p_value = NA_real_
    ))
  }
  test <- suppressWarnings(cor.test(sub$time_mid, sub[[metric_col]], method = "kendall", exact = FALSE))
  tibble(
    metric = metric_col,
    n_windows = nrow(sub),
    tau_old_to_young = unname(test$estimate),
    p_value = test$p.value
  )
}

iaaft_surrogate <- function(x, n_iter = 50) {
  x <- as.numeric(x)
  n <- length(x)
  sorted_x <- sort(x)
  target_amp <- Mod(fft(x))
  y <- sample(x, n, replace = FALSE)
  for (i in seq_len(n_iter)) {
    fy <- fft(y)
    y <- Re(fft(target_amp * exp(1i * Arg(fy)), inverse = TRUE) / n)
    ranks <- rank(y, ties.method = "first")
    y <- sorted_x[ranks]
  }
  y
}

surrogate_ews_summary <- function(series_df, detrending = "loess", window_m = main_window_m, step_m = main_step_m) {
  x <- series_df %>%
    filter(is.finite(value)) %>%
    arrange(desc(Depth))
  if (nrow(x) < 80) {
    return(tibble())
  }

  residual <- detrend_series(x$value, method = detrending, smooth_span_m = 8)
  ok <- is.finite(residual)
  x <- x[ok, ]
  residual <- residual[ok]
  if (length(residual) < 80 || sd(residual) == 0) {
    return(tibble())
  }

  observed_curve <- rolling_metric(x$Depth, x$time_index, residual, window_m, step_m)
  observed_tau <- bind_rows(
    kendall_summary(observed_curve, "variance", approach_old_depth, approach_young_depth),
    kendall_summary(observed_curve, "ar1", approach_old_depth, approach_young_depth)
  ) %>%
    rename(observed_tau = tau_old_to_young, observed_p_value = p_value)

  null_taus <- bind_rows(lapply(seq_len(surrogate_n), function(i) {
    s <- iaaft_surrogate(residual, n_iter = iaaft_iter)
    curve <- rolling_metric(x$Depth, x$time_index, s, window_m, step_m)
    bind_rows(
      kendall_summary(curve, "variance", approach_old_depth, approach_young_depth),
      kendall_summary(curve, "ar1", approach_old_depth, approach_young_depth)
    ) %>%
      mutate(surrogate_id = i)
  }))

  null_taus %>%
    left_join(observed_tau %>% select(metric, observed_tau), by = "metric") %>%
    group_by(metric) %>%
    summarise(
      surrogate_n = sum(is.finite(tau_old_to_young)),
      surrogate_tau_median = median(tau_old_to_young, na.rm = TRUE),
      surrogate_tau_q025 = quantile(tau_old_to_young, 0.025, na.rm = TRUE),
      surrogate_tau_q975 = quantile(tau_old_to_young, 0.975, na.rm = TRUE),
      surrogate_p_two_sided = (sum(abs(tau_old_to_young) >= abs(first(observed_tau)), na.rm = TRUE) + 1) /
        (sum(is.finite(tau_old_to_young)) + 1),
      .groups = "drop"
    ) %>%
    right_join(observed_tau, by = "metric") %>%
    mutate(
      series = x$series[1],
      series_label = x$series_label[1],
      detrending = detrending,
      window_m = window_m,
      step_m = step_m,
      approach_old_depth_m = approach_old_depth,
      approach_young_depth_m = approach_young_depth
    )
}

stage_rect_layers <- lapply(seq_len(nrow(stages)), function(i) {
  annotate(
    "rect",
    xmin = -Inf,
    xmax = Inf,
    ymin = stages$top_depth_m[i],
    ymax = stages$base_depth_m[i],
    fill = stages$fill[i],
    alpha = 0.22
  )
})

depth_layers <- c(
  stage_rect_layers,
  list(
    geom_hline(yintercept = transition_depth, linetype = "dashed", color = "#1f1f1f", linewidth = 0.35),
    geom_hline(yintercept = unique(c(stages$top_depth_m, stages$base_depth_m)), color = "white", linewidth = 0.25)
  )
)

theme_depth_panel <- function() {
  theme_minimal(base_size = 9) +
    theme(
      panel.grid.minor = element_blank(),
      panel.grid.major.y = element_line(color = "grey88", linewidth = 0.2),
      legend.position = "bottom",
      legend.title = element_blank(),
      plot.title = element_text(face = "bold", size = 10),
      axis.title.y = element_blank()
    )
}

message("Preparing oriented proxy and matrix series...")
series_long <- make_series_table(core)
write_csv(series_long, file.path(rqa_dir, "rqa_ews_input_oriented_proxy_series.csv"))

message("Running sliding-window RQA...")
rqa_grid <- expand_grid(
  series = unique(series_long$series),
  window_m = c(2.0, 3.0, 4.0),
  recurrence_rate = c(0.05, 0.10, 0.15)
) %>%
  mutate(embed_dim = 2, delay = 2, step_m = main_step_m)

rqa_metrics <- bind_rows(lapply(seq_len(nrow(rqa_grid)), function(i) {
  cfg <- rqa_grid[i, ]
  message(
    "  RQA ", cfg$series, " window=", cfg$window_m,
    "m RR=", cfg$recurrence_rate
  )
  sliding_rqa(
    series_long %>% filter(series == cfg$series),
    window_m = cfg$window_m,
    step_m = cfg$step_m,
    embed_dim = cfg$embed_dim,
    delay = cfg$delay,
    recurrence_rate = cfg$recurrence_rate
  )
}))

write_csv(rqa_metrics, file.path(rqa_dir, "rqa_sliding_window_metrics_core_proxy.csv"))

rqa_stage_summary <- rqa_metrics %>%
  filter(recurrence_rate == 0.10, window_m == main_window_m) %>%
  select(series, series_label, center_depth_m, stage_short, RR, DET, LAM, ENTR) %>%
  pivot_longer(c(RR, DET, LAM, ENTR), names_to = "metric", values_to = "value") %>%
  filter(!is.na(stage_short), is.finite(value)) %>%
  group_by(series, series_label, metric, stage_short) %>%
  summarise(
    n_windows = n(),
    median_value = median(value, na.rm = TRUE),
    q25 = quantile(value, 0.25, na.rm = TRUE),
    q75 = quantile(value, 0.75, na.rm = TRUE),
    .groups = "drop"
  )
write_csv(rqa_stage_summary, file.path(rqa_dir, "rqa_stage_summary_core_proxy.csv"))

rqa_transition_summary <- rqa_metrics %>%
  filter(recurrence_rate == 0.10, window_m == main_window_m) %>%
  mutate(distance_to_72_m = abs(center_depth_m - transition_depth)) %>%
  group_by(series, series_label) %>%
  slice_min(distance_to_72_m, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  select(series, series_label, center_depth_m, distance_to_72_m, RR, DET, LAM, ENTR, threshold, n_points, n_embed)
write_csv(rqa_transition_summary, file.path(rqa_dir, "rqa_transition_72m_summary_core_proxy.csv"))

rqa_sensitivity <- rqa_metrics %>%
  filter(abs(center_depth_m - transition_depth) <= 1.0) %>%
  group_by(series, series_label, window_m, recurrence_rate) %>%
  summarise(
    n_windows = n(),
    DET_median_72pm1m = median(DET, na.rm = TRUE),
    LAM_median_72pm1m = median(LAM, na.rm = TRUE),
    ENTR_median_72pm1m = median(ENTR, na.rm = TRUE),
    .groups = "drop"
  )
write_csv(rqa_sensitivity, file.path(rqa_dir, "rqa_parameter_sensitivity_72pm1m_core_proxy.csv"))

message("Running sliding-window EWS...")
ews_grid <- expand_grid(
  series = unique(series_long$series),
  detrending = c("loess", "gaussian"),
  window_m = c(2.0, 3.0, 4.0)
) %>%
  mutate(step_m = main_step_m, smooth_span_m = 8)

ews_metrics <- bind_rows(lapply(seq_len(nrow(ews_grid)), function(i) {
  cfg <- ews_grid[i, ]
  message(
    "  EWS ", cfg$series, " detrending=", cfg$detrending,
    " window=", cfg$window_m, "m"
  )
  sliding_ews(
    series_long %>% filter(series == cfg$series),
    detrending = cfg$detrending,
    window_m = cfg$window_m,
    step_m = cfg$step_m,
    smooth_span_m = cfg$smooth_span_m
  )
}))

write_csv(ews_metrics, file.path(ews_dir, "ews_sliding_window_metrics_core_proxy.csv"))

ews_kendall <- ews_metrics %>%
  group_by(series, series_label, detrending, window_m) %>%
  group_modify(~ bind_rows(
    kendall_summary(.x, "variance", approach_old_depth, approach_young_depth),
    kendall_summary(.x, "ar1", approach_old_depth, approach_young_depth)
  )) %>%
  ungroup() %>%
  mutate(
    approach_old_depth_m = approach_old_depth,
    approach_young_depth_m = approach_young_depth
  )
write_csv(ews_kendall, file.path(ews_dir, "ews_kendall_approach_summary_core_proxy.csv"))

message("Running IAAFT surrogate checks for main EWS setting...")
set.seed(20260510)
ews_surrogate <- bind_rows(lapply(surrogate_series, function(s) {
  message("  IAAFT EWS ", s)
  surrogate_ews_summary(
    series_long %>% filter(series == s),
    detrending = "loess",
    window_m = main_window_m,
    step_m = main_step_m
  )
}))
write_csv(ews_surrogate, file.path(ews_dir, "ews_iaaft_surrogate_summary_core_proxy.csv"))

ews_transition_summary <- ews_metrics %>%
  filter(detrending == "loess", window_m == main_window_m) %>%
  mutate(distance_to_72_m = abs(center_depth_m - transition_depth)) %>%
  group_by(series, series_label) %>%
  slice_min(distance_to_72_m, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  select(series, series_label, center_depth_m, distance_to_72_m, variance, ar1, n_points)
write_csv(ews_transition_summary, file.path(ews_dir, "ews_transition_72m_summary_core_proxy.csv"))

message("Drawing RQA/EWS figures...")
rqa_main <- rqa_metrics %>%
  filter(
    series %in% main_series,
    window_m == main_window_m,
    recurrence_rate == 0.10,
    center_depth_m >= event_lo,
    center_depth_m <= event_hi
  )

ews_main <- ews_metrics %>%
  filter(
    series %in% main_series,
    detrending == "loess",
    window_m == main_window_m,
    center_depth_m >= event_lo,
    center_depth_m <= event_hi
  ) %>%
  group_by(series) %>%
  mutate(
    variance_scaled = rescale01(variance),
    ar1_scaled = rescale01(ar1)
  ) %>%
  ungroup()

p_det <- ggplot(rqa_main, aes(x = DET, y = center_depth_m, color = series)) +
  depth_layers +
  geom_path(linewidth = 0.75, na.rm = TRUE) +
  scale_y_reverse(limits = c(event_hi, event_lo), expand = c(0.01, 0.01)) +
  scale_x_continuous(limits = c(0, 1), expand = expansion(mult = c(0.02, 0.04))) +
  scale_color_manual(values = main_colors, labels = unname(series_labels[main_series])) +
  labs(title = "RQA determinism", x = "DET") +
  theme_depth_panel()

p_lam <- ggplot(rqa_main, aes(x = LAM, y = center_depth_m, color = series)) +
  depth_layers +
  geom_path(linewidth = 0.75, na.rm = TRUE) +
  scale_y_reverse(limits = c(event_hi, event_lo), expand = c(0.01, 0.01)) +
  scale_x_continuous(limits = c(0, 1), expand = expansion(mult = c(0.02, 0.04))) +
  scale_color_manual(values = main_colors, labels = unname(series_labels[main_series])) +
  labs(title = "RQA laminarity", x = "LAM") +
  theme_depth_panel()

p_var <- ggplot(ews_main, aes(x = variance_scaled, y = center_depth_m, color = series)) +
  depth_layers +
  geom_path(linewidth = 0.75, na.rm = TRUE) +
  scale_y_reverse(limits = c(event_hi, event_lo), expand = c(0.01, 0.01)) +
  scale_x_continuous(limits = c(0, 1), expand = expansion(mult = c(0.02, 0.04))) +
  scale_color_manual(values = main_colors, labels = unname(series_labels[main_series])) +
  labs(title = "EWS variance", x = "0-1 scaled variance") +
  theme_depth_panel()

p_ar1 <- ggplot(ews_main, aes(x = ar1_scaled, y = center_depth_m, color = series)) +
  depth_layers +
  geom_path(linewidth = 0.75, na.rm = TRUE) +
  scale_y_reverse(limits = c(event_hi, event_lo), expand = c(0.01, 0.01)) +
  scale_x_continuous(limits = c(0, 1), expand = expansion(mult = c(0.02, 0.04))) +
  scale_color_manual(values = main_colors, labels = unname(series_labels[main_series])) +
  labs(title = "EWS lag-1 autocorrelation", x = "0-1 scaled AR1") +
  theme_depth_panel()

fig6 <- (p_det | p_lam | p_var | p_ar1) +
  plot_layout(guides = "collect") +
  plot_annotation(
    title = "Fig. 6 draft - RQA and EWS around PETM CIE",
    subtitle = sprintf(
      "Window %.1f m, step %.2f m. RQA: m=2, delay=2, recurrence rate=0.10. EWS: LOWESS detrending; old-to-young direction follows decreasing depth.",
      main_window_m,
      main_step_m
    ),
    theme = theme(plot.title = element_text(face = "bold", size = 12))
  )

ggsave(file.path(fig_dir, "fig6_main_rqa_ews_65_78m.png"), fig6, width = 12, height = 6, dpi = 300)
ggsave(file.path(fig_dir, "fig6_main_rqa_ews_65_78m.pdf"), fig6, width = 12, height = 6)

rqa_si <- rqa_metrics %>%
  filter(window_m == main_window_m, recurrence_rate == 0.10, series %in% c(proxy_def$proxy, "Matrix_A", "Matrix_B")) %>%
  select(series, series_label, center_depth_m, DET, LAM, ENTR) %>%
  pivot_longer(c(DET, LAM, ENTR), names_to = "metric", values_to = "value") %>%
  group_by(series, metric) %>%
  mutate(value_scaled = rescale01(value)) %>%
  ungroup()

fig_rqa_si <- ggplot(rqa_si, aes(x = value_scaled, y = center_depth_m, color = metric)) +
  depth_layers +
  geom_path(linewidth = 0.45, na.rm = TRUE) +
  facet_wrap(~ series_label, ncol = 3) +
  scale_y_reverse(limits = c(analysis_hi, analysis_lo), expand = c(0.005, 0.005)) +
  scale_x_continuous(limits = c(0, 1), expand = expansion(mult = c(0.02, 0.04))) +
  scale_color_manual(values = c(DET = "#1b9e77", LAM = "#d95f02", ENTR = "#7570b3")) +
  labs(
    title = "SI draft - full-depth RQA metric curves",
    subtitle = "Metrics are scaled within each proxy for visual comparison.",
    x = "0-1 scaled metric",
    y = "Depth (m)"
  ) +
  theme_depth_panel() +
  theme(legend.position = "bottom")

ggsave(file.path(fig_dir, "figS_rqa_full_depth_core_proxy.png"), fig_rqa_si, width = 10, height = 9, dpi = 300)
ggsave(file.path(fig_dir, "figS_rqa_full_depth_core_proxy.pdf"), fig_rqa_si, width = 10, height = 9)

ews_si <- ews_metrics %>%
  filter(detrending == "loess", window_m == main_window_m, series %in% c(proxy_def$proxy, "Matrix_A", "Matrix_B")) %>%
  select(series, series_label, center_depth_m, variance, ar1) %>%
  pivot_longer(c(variance, ar1), names_to = "metric", values_to = "value") %>%
  group_by(series, metric) %>%
  mutate(value_scaled = rescale01(value)) %>%
  ungroup()

fig_ews_si <- ggplot(ews_si, aes(x = value_scaled, y = center_depth_m, color = metric)) +
  depth_layers +
  geom_path(linewidth = 0.45, na.rm = TRUE) +
  facet_wrap(~ series_label, ncol = 3) +
  scale_y_reverse(limits = c(analysis_hi, analysis_lo), expand = c(0.005, 0.005)) +
  scale_x_continuous(limits = c(0, 1), expand = expansion(mult = c(0.02, 0.04))) +
  scale_color_manual(values = c(variance = "#e7298a", ar1 = "#66a61e"), labels = c(variance = "Variance", ar1 = "AR1")) +
  labs(
    title = "SI draft - full-depth EWS metric curves",
    subtitle = "LOWESS detrending, 3 m window; metrics are scaled within each proxy.",
    x = "0-1 scaled metric",
    y = "Depth (m)"
  ) +
  theme_depth_panel() +
  theme(legend.position = "bottom")

ggsave(file.path(fig_dir, "figS_ews_full_depth_core_proxy.png"), fig_ews_si, width = 10, height = 9, dpi = 300)
ggsave(file.path(fig_dir, "figS_ews_full_depth_core_proxy.pdf"), fig_ews_si, width = 10, height = 9)

report_path <- file.path(rqa_dir, "rqa_ews_core_proxy_report.md")

main_rqa_report <- rqa_transition_summary %>%
  filter(series %in% main_series) %>%
  transmute(
    item = sprintf(
      "- %s: center %.2f m, DET %.2f, LAM %.2f, ENTR %.2f",
      series_labels[series],
      center_depth_m,
      DET,
      LAM,
      ENTR
    )
  ) %>%
  pull(item)

main_ews_report <- ews_surrogate %>%
  filter(series %in% main_series, metric %in% c("variance", "ar1")) %>%
  arrange(series, metric) %>%
  transmute(
    item = sprintf(
      "- %s %s: tau %.2f, IAAFT p %.3f",
      series_labels[series],
      metric,
      observed_tau,
      surrogate_p_two_sided
    )
  ) %>%
  pull(item)

writeLines(
  c(
    "# Paper 1 RQA/EWS first-pass report",
    "",
    sprintf("Input table: `%s`", core_path),
    sprintf("Depth interval: %.2f-%.2f m; event figure interval: %.2f-%.2f m.", analysis_lo, analysis_hi, event_lo, event_hi),
    sprintf("Time direction for RQA/EWS: old to young = decreasing depth. EWS approach interval: %.2f -> %.2f m.", approach_old_depth, approach_young_depth),
    "",
    "## RQA setting",
    "",
    sprintf("- Main setting: %.1f m window, %.2f m step, embedding dimension 2, delay 2, recurrence rate 0.10.", main_window_m, main_step_m),
    "- RQA was run for all individual proxy series and Matrix A/Matrix B/PC1+MS composites.",
    "- Primary metrics: DET, LAM, ENTR. RR is retained as a diagnostic because fixed recurrence rate makes it less informative.",
    "",
    "## RQA at 72 m, main displayed series",
    "",
    main_rqa_report,
    "",
    "## EWS setting",
    "",
    sprintf("- Main displayed setting: LOWESS detrending, %.1f m rolling window, %.2f m step.", main_window_m, main_step_m),
    sprintf("- Robustness curves also use Gaussian detrending and 2/3/4 m windows."),
    sprintf("- IAAFT surrogate count: %d; iterations per surrogate: %d.", surrogate_n, iaaft_iter),
    "",
    "## EWS old-to-young trend toward the transition",
    "",
    main_ews_report,
    "",
    "## Generated files",
    "",
    "- `outputs/paper1_workflow/04_rqa/rqa_sliding_window_metrics_core_proxy.csv`",
    "- `outputs/paper1_workflow/04_rqa/rqa_stage_summary_core_proxy.csv`",
    "- `outputs/paper1_workflow/04_rqa/rqa_parameter_sensitivity_72pm1m_core_proxy.csv`",
    "- `outputs/paper1_workflow/05_ews/ews_sliding_window_metrics_core_proxy.csv`",
    "- `outputs/paper1_workflow/05_ews/ews_kendall_approach_summary_core_proxy.csv`",
    "- `outputs/paper1_workflow/05_ews/ews_iaaft_surrogate_summary_core_proxy.csv`",
    "- `outputs/paper1_workflow/07_figures/fig6_main_rqa_ews_65_78m.png`",
    "- `outputs/paper1_workflow/07_figures/figS_rqa_full_depth_core_proxy.png`",
    "- `outputs/paper1_workflow/07_figures/figS_ews_full_depth_core_proxy.png`"
  ),
  report_path
)

message("Done.")
message("Report: ", report_path)
