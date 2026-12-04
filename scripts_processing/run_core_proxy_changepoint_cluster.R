#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(patchwork)
  library(zoo)
  library(changepoint)
})

root <- normalizePath(getwd())

proxy_master_path <- file.path(root, "data/workflow/02_proxy/proxy_master_5cm_depth_grid.csv")
pca_scores_path <- file.path(root, "data/workflow/03_pca/pca_scores_5cm_all_methods.csv")

proxy_dir <- file.path(root, "data/workflow/02_proxy")
out_dir <- file.path(root, "outputs/paper1_workflow/06_changepoint_cluster")
fig_dir <- file.path(root, "outputs/paper1_workflow/07_figures")
dir.create(proxy_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

analysis_lo <- 6.45
analysis_hi <- 125
petm_lo <- 65
petm_hi <- 78
transition_depth <- 72
bin_width_m <- 0.05
smooth_window_m <- 0.25
min_ordered_segment_m <- 1.0
ordered_candidate_step_m <- 0.25
jump_pre <- c(-1.5, -0.5)
jump_post <- c(0.5, 1.5)
top_event_spacing_m <- 2

core_raw_cols <- c(
  "log_Ca_Fe",
  "log_Ti_Ca",
  "log_K_Ca",
  "log_Rb_Sr",
  "log_Ca_Sr",
  "MS_scan_z",
  "PC1_original"
)

proxy_labels <- c(
  log_Ca_Fe = "log10(Ca/Fe)",
  log_Ti_Ca = "log10(Ti/Ca)",
  log_K_Ca = "log10(K/Ca)",
  log_Rb_Sr = "log10(Rb/Sr)",
  log_Ca_Sr = "log10(Ca/Sr)",
  MS_scan_z = "MS scan (z)",
  PC1_original = "PC1 original"
)

short_names <- c(
  log_Ca_Fe = "Ca_Fe",
  log_Ti_Ca = "Ti_Ca",
  log_K_Ca = "K_Ca",
  log_Rb_Sr = "Rb_Sr",
  log_Ca_Sr = "Ca_Sr",
  MS_scan_z = "MS",
  PC1_original = "PC1"
)

matrix_defs <- list(
  Matrix_A_carbonate_redox_ms = c("z_Ca_Fe", "z_Rb_Sr", "z_Ca_Sr", "z_MS"),
  Matrix_B_detrital_carbonate_ms = c("z_Ti_Ca", "z_K_Ca", "z_Rb_Sr", "z_Ca_Sr", "z_MS"),
  Matrix_PC1_MS = c("z_PC1", "z_MS")
)

matrix_label <- c(
  Matrix_A_carbonate_redox_ms = "Matrix A: Ca/Fe + Rb/Sr + Ca/Sr + MS",
  Matrix_B_detrital_carbonate_ms = "Matrix B: Ti/Ca + K/Ca + Rb/Sr + Ca/Sr + MS",
  Matrix_PC1_MS = "PC1 + MS"
)

robust_z_ref <- function(x, ref_mask) {
  ref <- x[ref_mask & is.finite(x)]
  center <- median(ref, na.rm = TRUE)
  scale <- mad(ref, constant = 1.4826, na.rm = TRUE)
  if (!is.finite(scale) || scale == 0) {
    scale <- sd(ref, na.rm = TRUE)
  }
  if (!is.finite(scale) || scale == 0) {
    return(rep(NA_real_, length(x)))
  }
  (x - center) / scale
}

roll_median <- function(x, width_m = smooth_window_m, step_m = bin_width_m) {
  k <- max(3, round(width_m / step_m))
  if (k %% 2 == 0) {
    k <- k + 1
  }
  zoo::rollapply(
    x,
    width = k,
    FUN = function(v) median(v, na.rm = TRUE),
    fill = NA_real_,
    align = "center"
  )
}

window_median <- function(depth, value, lo, hi) {
  v <- value[depth >= lo & depth <= hi]
  if (sum(is.finite(v)) < 4) {
    return(NA_real_)
  }
  median(v, na.rm = TRUE)
}

choose_top_nonoverlap <- function(df, n = 10, min_spacing_m = top_event_spacing_m) {
  ordered <- df %>%
    filter(is.finite(score)) %>%
    arrange(desc(score))
  chosen <- ordered[0, ]
  for (i in seq_len(nrow(ordered))) {
    row <- ordered[i, ]
    if (nrow(chosen) == 0 || all(abs(row$center_depth_m - chosen$center_depth_m) >= min_spacing_m)) {
      chosen <- bind_rows(chosen, row)
    }
    if (nrow(chosen) >= n) {
      break
    }
  }
  chosen
}

run_single_changepoints <- function(core, proxy_col, proxy_label) {
  df <- core %>%
    filter(in_analysis_6_45_125, is.finite(.data[[proxy_col]])) %>%
    select(Depth, value = all_of(proxy_col)) %>%
    arrange(Depth)

  if (nrow(df) < 40) {
    return(tibble())
  }

  methods <- list(
    PELT_mean_MBIC = function(y) changepoint::cpt.mean(
      y,
      method = "PELT",
      penalty = "MBIC",
      class = FALSE
    ),
    PELT_meanvar_MBIC = function(y) changepoint::cpt.meanvar(
      y,
      method = "PELT",
      penalty = "MBIC",
      class = FALSE
    )
  )

  y <- df$value
  bind_rows(lapply(names(methods), function(method_name) {
    result <- tryCatch(methods[[method_name]](y), error = function(e) e)
    if (inherits(result, "error")) {
      return(tibble(
        proxy = proxy_label,
        proxy_col = proxy_col,
        method = method_name,
        error = conditionMessage(result)
      ))
    }
    cpts <- as.integer(result)
    cpts <- cpts[is.finite(cpts) & cpts > 1 & cpts < nrow(df)]
    if (length(cpts) == 0) {
      return(tibble(
        proxy = proxy_label,
        proxy_col = proxy_col,
        method = method_name,
        changepoint_index = integer(),
        changepoint_depth_m = numeric()
      ))
    }
    tibble(
      proxy = proxy_label,
      proxy_col = proxy_col,
      error = NA_character_,
      method = method_name,
      changepoint_index = cpts,
      changepoint_depth_m = df$Depth[cpts],
      distance_to_72_m = abs(df$Depth[cpts] - transition_depth),
      in_petm_65_78 = df$Depth[cpts] >= petm_lo & df$Depth[cpts] <= petm_hi,
      near_72_pm_1m = abs(df$Depth[cpts] - transition_depth) <= 1,
      near_72_pm_2m = abs(df$Depth[cpts] - transition_depth) <= 2
    )
  }))
}

multivariate_jump_scores <- function(core, matrix_name, cols) {
  depth <- core$Depth
  centers <- depth[core$in_analysis_6_45_125]
  bind_rows(lapply(centers, function(center) {
    diffs <- vapply(cols, function(col) {
      value <- core[[paste0(col, "_smooth")]]
      pre <- window_median(depth, value, center + jump_pre[1], center + jump_pre[2])
      post <- window_median(depth, value, center + jump_post[1], center + jump_post[2])
      post - pre
    }, numeric(1))
    valid <- is.finite(diffs)
    score <- if (sum(valid) >= 2) sqrt(sum(diffs[valid]^2)) else NA_real_
    direction <- if (sum(valid) >= 2) paste(names(diffs)[valid], sprintf("%+.2f", diffs[valid]), collapse = "; ") else NA_character_
    tibble(
      matrix = matrix_name,
      matrix_label = matrix_label[[matrix_name]],
      center_depth_m = center,
      n_valid_proxy = sum(valid),
      score = score,
      signed_components = direction,
      distance_to_72_m = abs(center - transition_depth),
      in_petm_65_78 = center >= petm_lo & center <= petm_hi
    )
  }))
}

segment_sse <- function(prefix_sum, prefix_sq, start, stop) {
  len <- stop - start + 1
  sums <- prefix_sum[stop + 1, , drop = FALSE] - prefix_sum[start, , drop = FALSE]
  sqs <- prefix_sq[stop + 1] - prefix_sq[start]
  max(0, as.numeric(sqs - sum(sums * sums) / len))
}

ordered_partition <- function(df, cols, matrix_name, k_values = 2:5, min_seg_points = 20, candidate_step_points = 5) {
  data <- df %>%
    filter(in_analysis_6_45_125) %>%
    select(Depth, all_of(cols)) %>%
    drop_na() %>%
    arrange(Depth)

  if (nrow(data) < min_seg_points * max(2, min(k_values)) || length(cols) < 2) {
    return(list(models = tibble(), segments = tibble(), assignments = tibble()))
  }

  x <- as.matrix(data[, cols, drop = FALSE])
  depth <- data$Depth
  n <- nrow(x)
  p <- ncol(x)
  prefix_sum <- rbind(rep(0, p), apply(x, 2, cumsum))
  prefix_sq <- c(0, cumsum(rowSums(x * x)))
  candidate_ends <- sort(unique(c(
    seq(min_seg_points, n, by = candidate_step_points),
    n
  )))
  n_candidates <- length(candidate_ends)

  models <- list()
  segments <- list()
  assignments <- list()

  for (k in k_values) {
    dp <- matrix(Inf, nrow = k, ncol = n_candidates)
    back <- matrix(NA_integer_, nrow = k, ncol = n_candidates)

    for (j_i in seq_len(n_candidates)) {
      j <- candidate_ends[j_i]
      dp[1, j_i] <- segment_sse(prefix_sum, prefix_sq, 1, j)
    }

    if (k > 1) {
      for (kk in 2:k) {
        for (j_i in seq_len(n_candidates)) {
          j <- candidate_ends[j_i]
          if (j < kk * min_seg_points) {
            next
          }
          prev_i <- which(candidate_ends <= j - min_seg_points)
          prev_i <- prev_i[is.finite(dp[kk - 1, prev_i])]
          if (length(prev_i) == 0) {
            next
          }
          costs <- vapply(prev_i, function(p_i) {
            prev_end <- candidate_ends[p_i]
            dp[kk - 1, p_i] + segment_sse(prefix_sum, prefix_sq, prev_end + 1, j)
          }, numeric(1))
          best <- which.min(costs)
          dp[kk, j_i] <- costs[best]
          back[kk, j_i] <- prev_i[best]
        }
      }
    }

    end_i <- which(candidate_ends == n)
    if (length(end_i) != 1 || !is.finite(dp[k, end_i])) {
      next
    }

    ends <- integer(k)
    starts <- integer(k)
    current_i <- end_i
    for (kk in k:1) {
      ends[kk] <- candidate_ends[current_i]
      if (kk == 1) {
        starts[kk] <- 1
      } else {
        current_i <- back[kk, current_i]
        starts[kk] <- candidate_ends[current_i] + 1
      }
    }

    sse <- dp[k, end_i]
    n_obs <- n * p
    n_parameters <- k * p + (k - 1)
    bic <- n_obs * log(max(sse / n_obs, .Machine$double.eps)) + n_parameters * log(n_obs)

    models[[as.character(k)]] <- tibble(
      matrix = matrix_name,
      matrix_label = matrix_label[[matrix_name]],
      k = k,
      n_depths = n,
      n_variables = p,
      min_segment_m = min_ordered_segment_m,
      candidate_step_m = ordered_candidate_step_m,
      sse = sse,
      bic = bic,
      boundary_depths = paste(sprintf("%.2f", depth[starts[-1]]), collapse = "; ")
    )

    segments[[as.character(k)]] <- bind_rows(lapply(seq_len(k), function(seg) {
      rows <- starts[seg]:ends[seg]
      seg_x <- x[rows, , drop = FALSE]
      tibble(
        matrix = matrix_name,
        matrix_label = matrix_label[[matrix_name]],
        k = k,
        regime = seg,
        start_depth_m = min(depth[rows]),
        end_depth_m = max(depth[rows]),
        n_depths = length(rows),
        boundary_depth_m = if (seg == 1) NA_real_ else min(depth[rows]),
        mean_score = mean(rowMeans(seg_x), na.rm = TRUE)
      )
    }))

    labels <- rep(NA_integer_, n)
    for (seg in seq_len(k)) {
      labels[starts[seg]:ends[seg]] <- seg
    }
    assignments[[as.character(k)]] <- tibble(
      matrix = matrix_name,
      matrix_label = matrix_label[[matrix_name]],
      k = k,
      Depth = depth,
      regime = labels
    )
  }

  list(
    models = bind_rows(models),
    segments = bind_rows(segments),
    assignments = bind_rows(assignments)
  )
}

write_report <- function(path, core, cpts, jump_rank, jump_top, cluster_models, cluster_segments) {
  near_cpts <- cpts %>%
    filter(is.na(error), near_72_pm_2m %in% TRUE) %>%
    arrange(distance_to_72_m, proxy, method)

  best_models <- cluster_models %>%
    group_by(matrix) %>%
    slice_min(bic, n = 1, with_ties = FALSE) %>%
    ungroup()

  best_boundaries <- cluster_segments %>%
    semi_join(best_models %>% select(matrix, k), by = c("matrix", "k")) %>%
    filter(!is.na(boundary_depth_m)) %>%
    mutate(distance_to_72_m = abs(boundary_depth_m - transition_depth)) %>%
    arrange(matrix, distance_to_72_m)

  lines <- c(
    "# Core proxy changepoint and ordered clustering first pass",
    "",
    sprintf("- Analysis interval: %.2f-%.2f m", analysis_lo, analysis_hi),
    sprintf("- PETM/CIE working interval: %.2f-%.2f m", petm_lo, petm_hi),
    sprintf("- Transition reference depth: %.2f m", transition_depth),
    sprintf("- Core table rows: %s", nrow(core)),
    "",
    "## Core proxies",
    "",
    "- `log10(Ca/Fe)`: carbonate dilution/redox-sensitive Fe enrichment, intentionally inverted from Fe/Ca for carbonate-loss view.",
    "- `log10(Ti/Ca)`, `log10(K/Ca)`: detrital or clay enrichment relative to carbonate.",
    "- `log10(Rb/Sr)`: clay/weathering/carbonate dilution contrast.",
    "- `log10(Ca/Sr)`: carbonate-system contrast.",
    "- `MS_scan_z`: independent magnetic-susceptibility scan signal.",
    "- `PC1_original`: 10-element original log1p+z PCA structural axis, kept separate from Fig 2.",
    "",
    "## Matrix definitions",
    "",
    "- Matrix A: `Ca/Fe + Rb/Sr + Ca/Sr + MS`.",
    "- Matrix B: `Ti/Ca + K/Ca + Rb/Sr + Ca/Sr + MS`.",
    "- PC1 + MS: compact structural-vs-independent-physical check.",
    "",
    "## Nearest single-proxy changepoints within +-2 m of 72 m",
    "",
    "Primary localization uses `PELT_mean_MBIC`; `PELT_meanvar_MBIC` is retained as a variance-sensitive diagnostic table because it can over-segment noisy high-resolution curves.",
    ""
  )

  if (nrow(near_cpts) == 0) {
    lines <- c(lines, "No penalized PELT changepoints were detected within +-2 m of 72 m.")
  } else {
    lines <- c(
      lines,
      capture.output(print(
        near_cpts %>%
          select(proxy, method, changepoint_depth_m, distance_to_72_m) %>%
          mutate(across(where(is.numeric), ~ round(.x, 3))),
        n = 50
      ))
    )
  }

  lines <- c(
    lines,
    "",
    "## Multivariate jump-score at 72 m",
    "",
    capture.output(print(
      jump_rank %>%
        select(matrix, depth_nearest_72_m, score_at_72, percentile_at_72, rank_desc_at_72, n_valid_centers) %>%
        mutate(across(where(is.numeric), ~ round(.x, 3))),
      n = 20
    )),
    "",
    "## Top multivariate jump events",
    "",
    capture.output(print(
      jump_top %>%
        select(matrix, event_rank, center_depth_m, score, in_petm_65_78) %>%
        mutate(across(where(is.numeric), ~ round(.x, 3))) %>%
        arrange(matrix, event_rank),
      n = 40
    )),
    "",
    "## Ordered clustering best-BIC models",
    "",
    capture.output(print(
      best_models %>%
        select(matrix, k, sse, bic, boundary_depths) %>%
        mutate(across(where(is.numeric), ~ round(.x, 3))),
      n = 20
    )),
    "",
    "## Best-model boundaries nearest 72 m",
    "",
    capture.output(print(
      best_boundaries %>%
        select(matrix, k, regime, boundary_depth_m, distance_to_72_m) %>%
        mutate(across(where(is.numeric), ~ round(.x, 3))) %>%
        group_by(matrix) %>%
        slice_min(distance_to_72_m, n = 3, with_ties = FALSE) %>%
        ungroup(),
      n = 30
    )),
    "",
    "## Interpretation note",
    "",
    "This is a first-pass mechanical analysis. It should be read as a localization and regime-screening layer, not yet as final Fig. 4 evidence. RQA and EWS should be run next on the same core table before strengthening the tipping-point wording."
  )

  writeLines(lines, path)
}

proxy_master <- read_csv(proxy_master_path, show_col_types = FALSE) %>%
  mutate(Depth_key = round(as.numeric(Depth), 6))

pca_scores <- read_csv(pca_scores_path, show_col_types = FALSE) %>%
  filter(method == "planned10_original_log1p_zscore") %>%
  mutate(Depth_key = round(as.numeric(Depth), 6)) %>%
  select(Depth_key, PC1_original = PC1)

core <- proxy_master %>%
  left_join(pca_scores, by = "Depth_key") %>%
  transmute(
    Depth = as.numeric(Depth),
    in_analysis_6_45_125 = Depth >= analysis_lo & Depth <= analysis_hi,
    in_petm_65_78 = Depth >= petm_lo & Depth <= petm_hi,
    near_72_pm_1m = abs(Depth - transition_depth) <= 1,
    near_72_pm_2m = abs(Depth - transition_depth) <= 2,
    log_Ca_Fe = -log_Fe_Ca,
    log_Ti_Ca = log_Ti_Ca,
    log_K_Ca = log_K_Ca,
    log_Rb_Sr = log_Rb_Sr,
    log_Ca_Sr = log_Ca_Sr,
    MS_scan_z = MS_scan_z,
    PC1_original = PC1_original
  ) %>%
  arrange(Depth)

ref_mask <- core$in_analysis_6_45_125
for (raw_col in core_raw_cols) {
  short <- short_names[[raw_col]]
  z_col <- paste0("z_", short)
  smooth_col <- paste0(z_col, "_smooth")
  core[[z_col]] <- robust_z_ref(core[[raw_col]], ref_mask)
  core[[smooth_col]] <- roll_median(core[[z_col]])
}

write_csv(core, file.path(proxy_dir, "analysis_proxy_core_5cm.csv"))

single_changepoints <- bind_rows(lapply(names(short_names), function(raw_col) {
  short <- short_names[[raw_col]]
  run_single_changepoints(
    core = core,
    proxy_col = paste0("z_", short, "_smooth"),
    proxy_label = proxy_labels[[raw_col]]
  )
})) %>%
  mutate(
    error = if ("error" %in% names(.)) error else NA_character_,
    analysis_interval = sprintf("%.2f-%.2f m", analysis_lo, analysis_hi),
    transition_reference_m = transition_depth
  )

write_csv(single_changepoints, file.path(out_dir, "core_proxy_single_changepoints.csv"))

jump_scores <- bind_rows(lapply(names(matrix_defs), function(matrix_name) {
  multivariate_jump_scores(core, matrix_name, matrix_defs[[matrix_name]])
}))

jump_rank <- jump_scores %>%
  group_by(matrix, matrix_label) %>%
  mutate(
    percentile = percent_rank(score),
    rank_desc = rank(-score, ties.method = "min"),
    n_valid_centers = sum(is.finite(score))
  ) %>%
  ungroup() %>%
  group_by(matrix, matrix_label) %>%
  slice_min(abs(center_depth_m - transition_depth), n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  transmute(
    matrix,
    matrix_label,
    depth_nearest_72_m = center_depth_m,
    score_at_72 = score,
    percentile_at_72 = 100 * percentile,
    rank_desc_at_72 = rank_desc,
    n_valid_centers,
    signed_components_at_72 = signed_components
  )

jump_top <- jump_scores %>%
  group_by(matrix, matrix_label) %>%
  group_modify(~ choose_top_nonoverlap(.x, n = 10)) %>%
  ungroup() %>%
  group_by(matrix, matrix_label) %>%
  arrange(desc(score), .by_group = TRUE) %>%
  mutate(event_rank = row_number()) %>%
  ungroup() %>%
  left_join(jump_rank %>% select(matrix, percentile_at_72, rank_desc_at_72), by = "matrix")

write_csv(jump_scores, file.path(out_dir, "core_proxy_multivariate_jump_scores.csv"))
write_csv(jump_rank, file.path(out_dir, "core_proxy_multivariate_jump_score_72m_rank.csv"))
write_csv(jump_top, file.path(out_dir, "core_proxy_multivariate_top_events.csv"))

min_seg_points <- max(5, round(min_ordered_segment_m / bin_width_m))
candidate_step_points <- max(1, round(ordered_candidate_step_m / bin_width_m))
cluster_results <- lapply(names(matrix_defs), function(matrix_name) {
  ordered_partition(
    df = core,
    cols = paste0(matrix_defs[[matrix_name]], "_smooth"),
    matrix_name = matrix_name,
    k_values = 2:5,
    min_seg_points = min_seg_points,
    candidate_step_points = candidate_step_points
  )
})
names(cluster_results) <- names(matrix_defs)

cluster_models <- bind_rows(lapply(cluster_results, `[[`, "models"))
cluster_segments <- bind_rows(lapply(cluster_results, `[[`, "segments"))
cluster_assignments <- bind_rows(lapply(cluster_results, `[[`, "assignments"))

write_csv(cluster_models, file.path(out_dir, "core_proxy_ordered_cluster_model_selection.csv"))
write_csv(cluster_segments, file.path(out_dir, "core_proxy_ordered_cluster_segments.csv"))
write_csv(cluster_assignments, file.path(out_dir, "core_proxy_ordered_cluster_assignments.csv"))

best_cluster_models <- cluster_models %>%
  group_by(matrix) %>%
  slice_min(bic, n = 1, with_ties = FALSE) %>%
  ungroup()

best_cluster_assignments <- cluster_assignments %>%
  semi_join(best_cluster_models %>% select(matrix, k), by = c("matrix", "k"))

cp_plot_data <- single_changepoints %>%
  filter(is.na(error), method == "PELT_mean_MBIC") %>%
  mutate(
    depth_class = case_when(
      abs(changepoint_depth_m - transition_depth) <= 1 ~ "within 1 m of 72 m",
      in_petm_65_78 ~ "inside 65-78 m",
      TRUE ~ "outside PETM interval"
    )
  )

p_cp <- ggplot(cp_plot_data, aes(y = changepoint_depth_m, color = depth_class)) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = petm_lo, ymax = petm_hi, fill = "#f4c7a1", alpha = 0.24) +
  geom_vline(xintercept = 0, color = "grey88", linewidth = 0.3) +
  geom_point(
    aes(x = proxy),
    position = position_jitter(width = 0.12, height = 0),
    alpha = 0.85,
    size = 1.8
  ) +
  geom_hline(yintercept = transition_depth, linetype = "dashed", color = "#222222") +
  scale_y_reverse(limits = c(125, analysis_lo), expand = expansion(mult = c(0.01, 0.01))) +
  scale_color_manual(values = c(
    "within 1 m of 72 m" = "#2166ac",
    "inside 65-78 m" = "#c45a39",
    "outside PETM interval" = "grey55"
  )) +
  labs(x = NULL, y = "Depth (m)", color = NULL, title = "Primary single-proxy mean changepoints") +
  theme_bw(base_size = 10) +
  theme(axis.text.x = element_text(angle = 35, hjust = 1), legend.position = "bottom")

jump_plot_data <- jump_scores %>%
  group_by(matrix) %>%
  mutate(score_scaled = score / max(score, na.rm = TRUE)) %>%
  ungroup()

jump_top_scaled <- jump_top %>%
  left_join(
    jump_scores %>%
      group_by(matrix) %>%
      summarise(score_max = max(score, na.rm = TRUE), .groups = "drop"),
    by = "matrix"
  ) %>%
  mutate(score_scaled = score / score_max)

p_jump <- ggplot(jump_plot_data, aes(x = score_scaled, y = center_depth_m, color = matrix_label)) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = petm_lo, ymax = petm_hi, fill = "#f4c7a1", alpha = 0.24) +
  geom_path(linewidth = 0.45, alpha = 0.9) +
  geom_hline(yintercept = transition_depth, linetype = "dashed", color = "#222222") +
  geom_point(
    data = jump_top_scaled %>% filter(event_rank <= 5),
    aes(x = score_scaled, y = center_depth_m, color = matrix_label),
    size = 1.8,
    inherit.aes = FALSE
  ) +
  scale_y_reverse(limits = c(125, analysis_lo), expand = expansion(mult = c(0.01, 0.01))) +
  scale_x_continuous(limits = c(0, 1.02)) +
  labs(x = "Scaled multivariate jump score", y = NULL, color = NULL, title = "Multivariate jump-score") +
  theme_bw(base_size = 10) +
  theme(legend.position = "bottom")

p_cluster <- ggplot(best_cluster_assignments, aes(x = factor(regime), y = Depth, fill = factor(regime))) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = petm_lo, ymax = petm_hi, fill = "#f4c7a1", alpha = 0.24) +
  geom_tile(width = 0.9, height = bin_width_m, alpha = 0.94) +
  geom_hline(yintercept = transition_depth, linetype = "dashed", color = "#222222") +
  facet_wrap(~ matrix_label, nrow = 1) +
  scale_y_reverse(limits = c(125, analysis_lo), expand = expansion(mult = c(0.01, 0.01))) +
  scale_fill_brewer(palette = "Set2") +
  labs(x = "Ordered regime", y = "Depth (m)", fill = NULL, title = "Best-BIC ordered segmentation") +
  theme_bw(base_size = 10) +
  theme(legend.position = "none", axis.text.x = element_text(size = 8))

combined <- (p_cp | p_jump) / p_cluster + plot_annotation(
  title = "Core proxy changepoint and ordered clustering first pass",
  subtitle = "Shaded interval: 65-78 m PETM/CIE working interval; dashed line: 72 m reference depth"
)

ggsave(
  file.path(fig_dir, "fig4_core_proxy_changepoint_cluster_first_pass.png"),
  combined,
  width = 12,
  height = 9,
  dpi = 320
)
ggsave(
  file.path(fig_dir, "fig4_core_proxy_changepoint_cluster_first_pass.pdf"),
  combined,
  width = 12,
  height = 9
)

write_report(
  path = file.path(out_dir, "core_proxy_changepoint_cluster_report.md"),
  core = core,
  cpts = single_changepoints,
  jump_rank = jump_rank,
  jump_top = jump_top,
  cluster_models = cluster_models,
  cluster_segments = cluster_segments
)

message("Wrote core proxy changepoint/cluster outputs to: ", out_dir)
message("Wrote figure to: ", file.path(fig_dir, "fig4_core_proxy_changepoint_cluster_first_pass.png"))
