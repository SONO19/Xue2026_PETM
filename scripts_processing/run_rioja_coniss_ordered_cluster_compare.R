#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(patchwork)
  library(rioja)
})

root <- normalizePath(getwd())
input_path <- file.path(root, "data/workflow/02_proxy/analysis_proxy_core_5cm.csv")
self_segments_path <- file.path(root, "outputs/paper1_workflow/06_changepoint_cluster/proxy_record_ordered_cluster_segments_no_matrices.csv")
out_dir <- file.path(root, "outputs/paper1_workflow/06_changepoint_cluster")
fig_dir <- file.path(root, "outputs/paper1_workflow/07_figures")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

analysis_lo <- 6.45
analysis_hi <- 125
transition_depth <- 72
petm_lo <- 65
petm_hi <- 78

proxy_cols <- c(
  "z_Ca_Fe_smooth",
  "z_Ti_Ca_smooth",
  "z_K_Ca_smooth",
  "z_Rb_Sr_smooth",
  "z_Ca_Sr_smooth",
  "z_MS_smooth",
  "z_PC1_smooth"
)

proxy_labels <- c(
  z_Ca_Fe_smooth = "Ca/Fe",
  z_Ti_Ca_smooth = "Ti/Ca",
  z_K_Ca_smooth = "K/Ca",
  z_Rb_Sr_smooth = "Rb/Sr",
  z_Ca_Sr_smooth = "Ca/Sr",
  z_MS_smooth = "MS",
  z_PC1_smooth = "PC1"
)

segment_sse_matrix <- function(x, groups) {
  sum(vapply(split(seq_len(nrow(x)), groups), function(idx) {
    seg <- x[idx, , drop = FALSE]
    center <- colMeans(seg, na.rm = TRUE)
    sum(rowSums((sweep(seg, 2, center, "-"))^2), na.rm = TRUE)
  }, numeric(1)))
}

assignments_to_segments <- function(depth, groups, source, k) {
  change <- c(TRUE, groups[-1] != groups[-length(groups)])
  starts <- which(change)
  ends <- c(starts[-1] - 1, length(groups))
  bind_rows(lapply(seq_along(starts), function(i) {
    rows <- starts[i]:ends[i]
    tibble(
      source = source,
      k = k,
      regime = i,
      start_depth_m = min(depth[rows]),
      end_depth_m = max(depth[rows]),
      n_depths = length(rows),
      boundary_depth_m = if (i == 1) NA_real_ else min(depth[rows])
    )
  }))
}

core <- read_csv(input_path, show_col_types = FALSE) %>%
  filter(
    Depth >= analysis_lo,
    Depth <= analysis_hi
  ) %>%
  select(Depth, all_of(proxy_cols)) %>%
  drop_na() %>%
  arrange(Depth)

x <- as.matrix(core[, proxy_cols, drop = FALSE])
depth <- core$Depth

coniss <- rioja::chclust(dist(x, method = "euclidean"), method = "coniss")

all_assignments <- list()
all_segments <- list()
model_rows <- list()

for (k in 2:8) {
  groups <- as.integer(cutree(coniss, k = k))
  all_assignments[[as.character(k)]] <- tibble(
    source = "rioja_CONISS",
    k = k,
    Depth = depth,
    regime = groups
  )
  all_segments[[as.character(k)]] <- assignments_to_segments(depth, groups, "rioja_CONISS", k)
  sse <- segment_sse_matrix(x, groups)
  n_obs <- nrow(x) * ncol(x)
  n_parameters <- k * ncol(x) + (k - 1)
  bic <- n_obs * log(max(sse / n_obs, .Machine$double.eps)) + n_parameters * log(n_obs)
  model_rows[[as.character(k)]] <- tibble(
    source = "rioja_CONISS",
    k = k,
    n_depths = nrow(x),
    n_variables = ncol(x),
    sse = sse,
    bic = bic,
    boundary_depths = all_segments[[as.character(k)]] %>%
      filter(!is.na(boundary_depth_m)) %>%
      pull(boundary_depth_m) %>%
      sprintf("%.2f", .) %>%
      paste(collapse = "; ")
  )
}

rioja_assignments <- bind_rows(all_assignments)
rioja_segments <- bind_rows(all_segments) %>%
  mutate(distance_to_72_m = abs(boundary_depth_m - transition_depth))
rioja_models <- bind_rows(model_rows)

self_segments <- read_csv(self_segments_path, show_col_types = FALSE) %>%
  mutate(
    source = "custom_ordered_partition",
    k = max(regime, na.rm = TRUE),
    distance_to_72_m = abs(boundary_depth_m - transition_depth)
  ) %>%
  select(source, k, regime, start_depth_m, end_depth_m, n_depths, boundary_depth_m, distance_to_72_m)

rioja_segments_k5 <- rioja_segments %>%
  filter(k == 5)

boundary_compare <- bind_rows(
  self_segments,
  rioja_segments_k5
) %>%
  filter(!is.na(boundary_depth_m)) %>%
  arrange(source, distance_to_72_m)

nearest_compare <- boundary_compare %>%
  group_by(source) %>%
  slice_min(distance_to_72_m, n = 3, with_ties = FALSE) %>%
  ungroup()

write_csv(rioja_models, file.path(out_dir, "rioja_coniss_model_summary_no_matrices.csv"))
write_csv(rioja_segments, file.path(out_dir, "rioja_coniss_segments_no_matrices.csv"))
write_csv(rioja_assignments, file.path(out_dir, "rioja_coniss_assignments_no_matrices.csv"))
write_csv(boundary_compare, file.path(out_dir, "rioja_coniss_vs_custom_boundary_compare_no_matrices.csv"))
write_csv(nearest_compare, file.path(out_dir, "rioja_coniss_vs_custom_nearest_72m_no_matrices.csv"))

plot_assignments <- bind_rows(
  read_csv(file.path(out_dir, "proxy_record_ordered_cluster_assignments_no_matrices.csv"), show_col_types = FALSE) %>%
    mutate(source = "custom ordered partition", k = max(regime, na.rm = TRUE)) %>%
    select(source, k, Depth, regime),
  rioja_assignments %>%
    filter(k == 5) %>%
    mutate(source = "rioja CONISS")
)

p_seg <- ggplot(plot_assignments, aes(x = factor(regime), y = Depth, fill = factor(regime))) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = petm_lo, ymax = petm_hi, fill = "#f4c7a1", alpha = 0.24) +
  geom_tile(width = 0.90, height = 0.05, alpha = 0.95) +
  geom_hline(yintercept = transition_depth, linetype = "dashed", color = "#222222", linewidth = 0.35) +
  facet_wrap(~ source, nrow = 1) +
  scale_y_reverse(limits = c(125, analysis_lo), expand = expansion(mult = c(0.01, 0.01))) +
  scale_fill_brewer(palette = "Set2") +
  labs(
    x = "Ordered regime",
    y = "Depth (m)",
    fill = NULL,
    title = "Ordered-clustering cross-check: custom dynamic partition vs rioja CONISS",
    subtitle = "Same 5 cm smoothed proxy matrix; both panels cut to k = 5. Orange band: 65-78 m; dashed line: 72 m."
  ) +
  theme_bw(base_size = 11) +
  theme(legend.position = "none")

p_bound <- ggplot(boundary_compare, aes(x = source, y = boundary_depth_m, color = source)) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = petm_lo, ymax = petm_hi, fill = "#f4c7a1", alpha = 0.20) +
  geom_hline(yintercept = transition_depth, linetype = "dashed", color = "#222222", linewidth = 0.35) +
  geom_point(size = 2.4, alpha = 0.9, position = position_jitter(width = 0.05, height = 0)) +
  scale_y_reverse(limits = c(125, analysis_lo), expand = expansion(mult = c(0.01, 0.01))) +
  scale_color_manual(values = c(
    custom_ordered_partition = "#064E3B",
    rioja_CONISS = "#2563EB"
  )) +
  labs(
    x = NULL,
    y = "Boundary depth (m)",
    color = NULL,
    title = "Boundary-depth comparison",
    subtitle = "Nearest boundaries to 72 m: custom = 72.50 m; rioja CONISS = see table."
  ) +
  theme_bw(base_size = 11) +
  theme(legend.position = "none", axis.text.x = element_text(angle = 12, hjust = 1))

combined <- p_seg / p_bound + plot_layout(heights = c(1.4, 1))

ggsave(file.path(fig_dir, "figS_rioja_coniss_ordered_cluster_compare_no_matrices.png"), combined, width = 11, height = 10, dpi = 320)
ggsave(file.path(fig_dir, "figS_rioja_coniss_ordered_cluster_compare_no_matrices.pdf"), combined, width = 11, height = 10)

report <- c(
  "# rioja CONISS ordered-clustering cross-check",
  "",
  sprintf("- Package: rioja %s", as.character(packageVersion("rioja"))),
  "- Method: `rioja::chclust(dist(x), method = \"coniss\")`",
  "- Input: same 5 cm smoothed, robust-z proxy matrix used by the custom ordered partition.",
  "- Comparison cut: k = 5, matching the custom BIC-selected ordered partition.",
  "",
  "## rioja model summary",
  "",
  capture.output(print(rioja_models %>% mutate(across(where(is.numeric), ~ round(.x, 3))), n = 20)),
  "",
  "## Boundaries nearest 72 m",
  "",
  capture.output(print(nearest_compare %>% mutate(across(where(is.numeric), ~ round(.x, 3))), n = 20)),
  "",
  "## Interpretation",
  "",
  "This cross-check uses an established stratigraphically constrained clustering implementation (CONISS). It should be read as an independent package-based check on whether a regime boundary occurs near the 72-73 m interval."
)

writeLines(report, file.path(out_dir, "rioja_coniss_ordered_cluster_compare_report.md"))

message("Wrote rioja CONISS cross-check outputs to: ", out_dir)
message("Wrote figure to: ", file.path(fig_dir, "figS_rioja_coniss_ordered_cluster_compare_no_matrices.png"))
