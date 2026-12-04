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
proxy_path <- file.path(root, "data/workflow/02_proxy/proxy_master_5cm_depth_grid.csv")

pca_dir <- file.path(root, "data/workflow/03_pca")
fig_dir <- file.path(root, "outputs/paper1_workflow/07_figures")
dir.create(pca_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

analysis_lo <- 6.45
analysis_hi <- 125.0
petm_lo <- 65.0
petm_hi <- 78.0
cie_lo <- 60.0
cie_hi <- 80.0
transition_depth <- 72.0
bulk_cie_peak_depth <- 72.15
bin_width_m <- 0.05
pseudocount <- 0.5

planned_elements <- c("Si", "K", "Ca", "Ti", "Fe", "Ni", "Cu", "Rb", "Sr", "Zr")
conservative_elements <- c("Si", "K", "Ca", "Ti", "V", "Cr", "Fe", "Rb", "Sr", "Zr")
terrigenous_anchor <- c("Si", "K", "Ti", "Fe", "Rb", "Zr")

safe_z <- function(x) {
  s <- sd(x, na.rm = TRUE)
  if (!is.finite(s) || s == 0) {
    return(rep(NA_real_, length(x)))
  }
  (x - mean(x, na.rm = TRUE)) / s
}

wide_cor <- function(data, variables, method) {
  mat <- cor(data[, variables], use = "pairwise.complete.obs", method = method)
  as.data.frame(mat) %>%
    tibble::rownames_to_column("variable")
}

long_cor <- function(data, variables, method, window_name) {
  mat <- cor(data[, variables], use = "pairwise.complete.obs", method = method)
  as.data.frame(mat) %>%
    tibble::rownames_to_column("var1") %>%
    pivot_longer(-var1, names_to = "var2", values_to = "correlation") %>%
    mutate(method = method, window = window_name, .before = 1)
}

prepare_matrix <- function(data, elements, method_name) {
  x <- as.matrix(data[, elements])
  x[x < 0] <- NA_real_
  if (method_name == "original_log1p_zscore") {
    transformed <- log1p(x)
  } else if (method_name == "clr_zscore") {
    positive <- x + pseudocount
    logx <- log(positive)
    transformed <- logx - rowMeans(logx, na.rm = TRUE)
  } else {
    stop("Unknown method: ", method_name)
  }
  transformed <- apply(transformed, 2, safe_z)
  as.data.frame(transformed)
}

run_pca_method <- function(data, elements, method_name, method_label) {
  matrix_df <- prepare_matrix(data, elements, method_name)
  ok <- complete.cases(matrix_df)
  pca <- prcomp(matrix_df[ok, , drop = FALSE], center = FALSE, scale. = FALSE)

  scores <- as.data.frame(pca$x[, 1:min(4, ncol(pca$x)), drop = FALSE])
  scores$Depth <- data$Depth[ok]
  scores$method <- method_label

  loadings <- as.data.frame(pca$rotation[, 1:min(4, ncol(pca$rotation)), drop = FALSE]) %>%
    tibble::rownames_to_column("element") %>%
    mutate(method = method_label, .before = 1)

  variance <- tibble(
    method = method_label,
    PC = paste0("PC", seq_along(pca$sdev)),
    explained_variance = pca$sdev^2 / sum(pca$sdev^2),
    cumulative_variance = cumsum(pca$sdev^2 / sum(pca$sdev^2))
  )

  anchor_elements <- intersect(terrigenous_anchor, elements)
  anchor_signal <- rowMeans(matrix_df[ok, anchor_elements, drop = FALSE], na.rm = TRUE)
  sign_pc1 <- sign(cor(scores$PC1, anchor_signal, use = "complete.obs"))
  if (!is.finite(sign_pc1) || sign_pc1 == 0) {
    sign_pc1 <- 1
  }
  scores$PC1 <- scores$PC1 * sign_pc1
  loadings$PC1 <- loadings$PC1 * sign_pc1

  list(scores = scores, loadings = loadings, variance = variance, matrix = matrix_df)
}

summarise_transition <- function(scores) {
  scores %>%
    group_by(method) %>%
    summarise(
      pre_70_5_71_5 = median(PC1[Depth >= 70.5 & Depth <= 71.5], na.rm = TRUE),
      post_72_5_73_5 = median(PC1[Depth >= 72.5 & Depth <= 73.5], na.rm = TRUE),
      delta_post_minus_pre = post_72_5_73_5 - pre_70_5_71_5,
      pc1_at_72m = PC1[which.min(abs(Depth - transition_depth))],
      pc1_min_60_80 = min(PC1[Depth >= cie_lo & Depth <= cie_hi], na.rm = TRUE),
      pc1_max_60_80 = max(PC1[Depth >= cie_lo & Depth <= cie_hi], na.rm = TRUE),
      n_points = n(),
      .groups = "drop"
    )
}

xrf <- read_csv(xrf_path, show_col_types = FALSE) %>%
  mutate(Depth = as.numeric(Depth)) %>%
  filter(!is.na(Depth), Depth >= analysis_lo, Depth <= analysis_hi)

available_planned <- planned_elements[planned_elements %in% names(xrf)]
available_conservative <- conservative_elements[conservative_elements %in% names(xrf)]

if (length(available_planned) < 5) {
  stop("Too few planned PCA elements found in XRF table.")
}

xrf_binned <- xrf %>%
  mutate(
    Depth_bin = round(Depth / bin_width_m) * bin_width_m,
    across(all_of(unique(c(available_planned, available_conservative))), as.numeric)
  ) %>%
  group_by(Depth_bin) %>%
  summarise(
    n_xrf = n(),
    across(all_of(unique(c(available_planned, available_conservative))), ~ median(.x, na.rm = TRUE)),
    .groups = "drop"
  ) %>%
  rename(Depth = Depth_bin) %>%
  arrange(Depth)

planned_matrix <- xrf_binned %>%
  select(Depth, n_xrf, all_of(available_planned)) %>%
  filter(if_all(all_of(available_planned), ~ is.finite(.x) & .x >= 0))

conservative_matrix <- xrf_binned %>%
  select(Depth, n_xrf, all_of(available_conservative)) %>%
  filter(if_all(all_of(available_conservative), ~ is.finite(.x) & .x >= 0))

write_csv(planned_matrix, file.path(pca_dir, "pca_element_matrix_5cm_planned10_raw.csv"))
write_csv(conservative_matrix, file.path(pca_dir, "pca_element_matrix_5cm_conservative_raw.csv"))

planned_original <- run_pca_method(
  planned_matrix,
  available_planned,
  "original_log1p_zscore",
  "planned10_original_log1p_zscore"
)
planned_clr <- run_pca_method(
  planned_matrix,
  available_planned,
  "clr_zscore",
  "planned10_clr_zscore"
)
no_ca_sr_elements <- setdiff(available_planned, c("Ca", "Sr"))
planned_clr_no_ca_sr <- run_pca_method(
  planned_matrix,
  no_ca_sr_elements,
  "clr_zscore",
  "planned10_clr_noCaSr_zscore"
)
conservative_original <- run_pca_method(
  conservative_matrix,
  available_conservative,
  "original_log1p_zscore",
  "conservative_original_log1p_zscore"
)

scores_all <- bind_rows(
  planned_original$scores,
  planned_clr$scores,
  planned_clr_no_ca_sr$scores,
  conservative_original$scores
)
loadings_all <- bind_rows(
  planned_original$loadings,
  planned_clr$loadings,
  planned_clr_no_ca_sr$loadings,
  conservative_original$loadings
)
variance_all <- bind_rows(
  planned_original$variance,
  planned_clr$variance,
  planned_clr_no_ca_sr$variance,
  conservative_original$variance
)
transition_summary <- summarise_transition(scores_all) %>%
  mutate(
    same_direction_as_original = sign(delta_post_minus_pre) ==
      sign(delta_post_minus_pre[method == "planned10_original_log1p_zscore"])
  )

write_csv(scores_all, file.path(pca_dir, "pca_scores_5cm_all_methods.csv"))
write_csv(loadings_all, file.path(pca_dir, "pca_loadings_all_methods.csv"))
write_csv(variance_all, file.path(pca_dir, "pca_explained_variance_all_methods.csv"))
write_csv(transition_summary, file.path(pca_dir, "pca_72m_transition_summary.csv"))

original_matrix <- planned_original$matrix %>%
  mutate(Depth = planned_matrix$Depth, .before = 1)
write_csv(original_matrix, file.path(pca_dir, "pca_element_matrix_5cm_planned10_log1p_zscore.csv"))

full_log <- planned_matrix %>%
  mutate(across(all_of(available_planned), log1p))
petm_log <- full_log %>% filter(Depth >= petm_lo, Depth <= petm_hi)

pearson_full <- wide_cor(full_log, available_planned, "pearson")
spearman_full <- wide_cor(full_log, available_planned, "spearman")
pearson_petm <- wide_cor(petm_log, available_planned, "pearson")
spearman_petm <- wide_cor(petm_log, available_planned, "spearman")

write_csv(pearson_full, file.path(pca_dir, "correlation_elements_pearson_log1p_6_45_125m.csv"))
write_csv(spearman_full, file.path(pca_dir, "correlation_elements_spearman_log1p_6_45_125m.csv"))
write_csv(pearson_petm, file.path(pca_dir, "correlation_elements_pearson_log1p_65_78m.csv"))
write_csv(spearman_petm, file.path(pca_dir, "correlation_elements_spearman_log1p_65_78m.csv"))

cor_long <- bind_rows(
  long_cor(full_log, available_planned, "spearman", "6.45-125m"),
  long_cor(petm_log, available_planned, "spearman", "65-78m")
)
write_csv(cor_long, file.path(pca_dir, "correlation_elements_spearman_log1p_long.csv"))

if (file.exists(proxy_path)) {
  proxy <- read_csv(proxy_path, show_col_types = FALSE)
  original_scores <- scores_all %>%
    filter(method == "planned10_original_log1p_zscore") %>%
    select(Depth, PC1_original = PC1, PC2_original = PC2)
  proxy_corr_data <- proxy %>%
    left_join(original_scores, by = "Depth") %>%
    filter(Depth >= analysis_lo, Depth <= analysis_hi) %>%
    select(
      Depth,
      log_Ti_Ca,
      log_Fe_Ca,
      log_K_Ca,
      log_Rb_Sr,
      log_Ca_Sr,
      MS_scan_z,
      PC1_original,
      PC2_original
    )
  proxy_vars <- setdiff(names(proxy_corr_data), "Depth")
  proxy_cor <- wide_cor(proxy_corr_data, proxy_vars, "spearman")
  write_csv(proxy_cor, file.path(pca_dir, "correlation_proxy_spearman_5cm_6_45_125m.csv"))
}

cor_plot_data <- cor_long %>%
  mutate(
    var1 = factor(var1, levels = rev(available_planned)),
    var2 = factor(var2, levels = available_planned)
  )

heatmap_plot <- ggplot(cor_plot_data, aes(x = var2, y = var1, fill = correlation)) +
  geom_tile(color = "white", linewidth = 0.25) +
  geom_text(aes(label = sprintf("%.2f", correlation)), size = 2.3) +
  facet_wrap(~ window, nrow = 1) +
  scale_fill_gradient2(
    low = "#3b6fb6",
    mid = "white",
    high = "#b64b3b",
    midpoint = 0,
    limits = c(-1, 1),
    name = "Spearman r"
  ) +
  coord_equal() +
  labs(
    title = "Element correlation matrix (log1p, 5 cm bins)",
    x = NULL,
    y = NULL
  ) +
  theme_classic(base_size = 9) +
  theme(
    plot.title = element_text(size = 13, hjust = 0.5),
    axis.text.x = element_text(angle = 45, hjust = 1),
    strip.background = element_blank(),
    strip.text = element_text(size = 10)
  )
ggsave(file.path(fig_dir, "fig3_element_correlation_heatmaps.png"), heatmap_plot, width = 9.8, height = 5.2, dpi = 300, bg = "white")
ggsave(file.path(fig_dir, "fig3_element_correlation_heatmaps.pdf"), heatmap_plot, width = 9.8, height = 5.2, bg = "white")

score_plot_data <- scores_all %>%
  filter(method %in% c(
    "planned10_original_log1p_zscore",
    "planned10_clr_zscore",
    "planned10_clr_noCaSr_zscore"
  )) %>%
  mutate(
    method_label = recode(
      method,
      planned10_original_log1p_zscore = "Original log1p+z",
      planned10_clr_zscore = "CLR+z",
      planned10_clr_noCaSr_zscore = "CLR no Ca/Sr+z"
    )
  )

pc1_cie_plot <- ggplot(score_plot_data %>% filter(Depth >= cie_lo, Depth <= cie_hi),
                       aes(x = PC1, y = Depth, color = method_label)) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = petm_lo, ymax = petm_hi, fill = "#f3d477", alpha = 0.18) +
  geom_hline(yintercept = transition_depth, color = "#b91c1c", linewidth = 0.35, linetype = "dashed") +
  geom_hline(yintercept = bulk_cie_peak_depth, color = "#9a4f2a", linewidth = 0.28, linetype = "dotted") +
  geom_path(linewidth = 0.55) +
  scale_y_reverse(limits = c(cie_hi, cie_lo), expand = expansion(mult = c(0.01, 0.01))) +
  scale_color_manual(values = c(
    "Original log1p+z" = "#1f4e79",
    "CLR+z" = "#b35c2e",
    "CLR no Ca/Sr+z" = "#397a4f"
  )) +
  labs(
    title = "PCA PC1 robustness around PETM/CIE",
    subtitle = "PC1 sign aligned so terrigenous-anchor elements load positively",
    x = "PC1 score",
    y = "Depth (m)",
    color = NULL
  ) +
  theme_classic(base_size = 10) +
  theme(
    plot.title = element_text(size = 13, hjust = 0.5),
    plot.subtitle = element_text(size = 8.5, hjust = 0.5, color = "grey35"),
    legend.position = "top",
    panel.grid.major = element_line(color = "grey88", linewidth = 0.25),
    panel.grid.minor = element_blank()
  )
ggsave(file.path(fig_dir, "fig3_pca_pc1_robustness_CIE_60_80m.png"), pc1_cie_plot, width = 5.8, height = 7.2, dpi = 300, bg = "white")
ggsave(file.path(fig_dir, "fig3_pca_pc1_robustness_CIE_60_80m.pdf"), pc1_cie_plot, width = 5.8, height = 7.2, bg = "white")

pc1_overview_plot <- ggplot(score_plot_data %>% filter(Depth >= analysis_lo, Depth <= analysis_hi),
                            aes(x = PC1, y = Depth, color = method_label)) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = petm_lo, ymax = petm_hi, fill = "#f3d477", alpha = 0.18) +
  geom_hline(yintercept = transition_depth, color = "#b91c1c", linewidth = 0.35, linetype = "dashed") +
  geom_path(linewidth = 0.35) +
  scale_y_reverse(limits = c(analysis_hi, analysis_lo), expand = expansion(mult = c(0.01, 0.01))) +
  scale_color_manual(values = c(
    "Original log1p+z" = "#1f4e79",
    "CLR+z" = "#b35c2e",
    "CLR no Ca/Sr+z" = "#397a4f"
  )) +
  labs(
    title = "PCA PC1 robustness: 6.45-125 m",
    x = "PC1 score",
    y = "Depth (m)",
    color = NULL
  ) +
  theme_classic(base_size = 10) +
  theme(
    plot.title = element_text(size = 13, hjust = 0.5),
    legend.position = "top",
    panel.grid.major = element_line(color = "grey88", linewidth = 0.25),
    panel.grid.minor = element_blank()
  )
ggsave(file.path(fig_dir, "fig3_pca_pc1_robustness_overview_6_45_125m.png"), pc1_overview_plot, width = 5.8, height = 8.2, dpi = 300, bg = "white")
ggsave(file.path(fig_dir, "fig3_pca_pc1_robustness_overview_6_45_125m.pdf"), pc1_overview_plot, width = 5.8, height = 8.2, bg = "white")

load_plot_data <- loadings_all %>%
  filter(method %in% c(
    "planned10_original_log1p_zscore",
    "planned10_clr_zscore",
    "planned10_clr_noCaSr_zscore"
  )) %>%
  mutate(
    method_label = recode(
      method,
      planned10_original_log1p_zscore = "Original log1p+z",
      planned10_clr_zscore = "CLR+z",
      planned10_clr_noCaSr_zscore = "CLR no Ca/Sr+z"
    ),
    element = factor(element, levels = rev(unique(element)))
  )

loadings_plot <- ggplot(load_plot_data, aes(x = PC1, y = element, fill = PC1 > 0)) +
  geom_col(width = 0.7) +
  geom_vline(xintercept = 0, linewidth = 0.35, color = "grey35") +
  facet_wrap(~ method_label, nrow = 1, scales = "free_y") +
  scale_fill_manual(values = c("TRUE" = "#397a4f", "FALSE" = "#9a4f2a"), guide = "none") +
  labs(
    title = "PC1 loadings across PCA transforms",
    x = "PC1 loading",
    y = NULL
  ) +
  theme_classic(base_size = 9) +
  theme(
    plot.title = element_text(size = 13, hjust = 0.5),
    strip.background = element_blank(),
    strip.text = element_text(size = 9.5)
  )
ggsave(file.path(fig_dir, "fig3_pca_pc1_loadings_all_methods.png"), loadings_plot, width = 9.5, height = 4.8, dpi = 300, bg = "white")
ggsave(file.path(fig_dir, "fig3_pca_pc1_loadings_all_methods.pdf"), loadings_plot, width = 9.5, height = 4.8, bg = "white")

fig3_combined <- heatmap_plot / (pc1_cie_plot | loadings_plot) +
  plot_layout(heights = c(1, 1.1)) +
  plot_annotation(
    title = "Fig 3 draft: correlation matrix and PCA robustness",
    theme = theme(plot.title = element_text(size = 14, hjust = 0.5))
  )
ggsave(file.path(fig_dir, "fig3_correlation_pca_draft.png"), fig3_combined, width = 13.2, height = 10.5, dpi = 300, bg = "white")
ggsave(file.path(fig_dir, "fig3_correlation_pca_draft.pdf"), fig3_combined, width = 13.2, height = 10.5, bg = "white")

variance_pc1 <- variance_all %>%
  filter(PC == "PC1") %>%
  select(method, pc1_explained_variance = explained_variance)

report <- paste0(
  "# Correlation and PCA Analysis\n\n",
  "## PCA Element Sets\n\n",
  "- Planned 10 elements: ", paste(available_planned, collapse = ", "), "\n",
  "- CLR no Ca/Sr subset: ", paste(no_ca_sr_elements, collapse = ", "), "\n",
  "- Conservative comparison set: ", paste(available_conservative, collapse = ", "), "\n",
  "- Depth bin width: ", bin_width_m, " m\n",
  "- Analysis interval: ", analysis_lo, "-", analysis_hi, " m\n\n",
  "## PC1 Explained Variance\n\n",
  paste0(
    "- ", variance_pc1$method, ": ",
    sprintf("%.1f%%", 100 * variance_pc1$pc1_explained_variance),
    collapse = "\n"
  ),
  "\n\n",
  "## 72 m Robustness Check\n\n",
  paste0(
    "- ", transition_summary$method,
    ": delta(post 72.5-73.5 minus pre 70.5-71.5) = ",
    sprintf("%.2f", transition_summary$delta_post_minus_pre),
    "; same direction as original = ",
    transition_summary$same_direction_as_original,
    collapse = "\n"
  ),
  "\n\n",
  "## Outputs\n\n",
  "- `correlation_elements_spearman_log1p_6_45_125m.csv`\n",
  "- `correlation_elements_spearman_log1p_65_78m.csv`\n",
  "- `pca_scores_5cm_all_methods.csv`\n",
  "- `pca_loadings_all_methods.csv`\n",
  "- `pca_explained_variance_all_methods.csv`\n",
  "- `pca_72m_transition_summary.csv`\n"
)
writeLines(report, file.path(pca_dir, "correlation_pca_report.md"))

cat(report)
cat("\nFigures:\n")
cat(paste0(
  "- ", file.path(fig_dir, c(
    "fig3_element_correlation_heatmaps.png",
    "fig3_pca_pc1_robustness_CIE_60_80m.png",
    "fig3_pca_pc1_loadings_all_methods.png",
    "fig3_correlation_pca_draft.png"
  )),
  collapse = "\n"
))
cat("\n")
