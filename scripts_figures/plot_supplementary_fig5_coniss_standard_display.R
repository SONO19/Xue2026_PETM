#!/usr/bin/env Rscript

# Supplementary Fig. 5 - standard stratigraphic CONISS display.

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(patchwork)
  library(rioja)
})

root <- normalizePath(getwd())
archive_workflow <- file.path(root, "data/workflow")
current_workflow <- file.path(root, "outputs/paper1_workflow")
workflow_dir <- if (dir.exists(file.path(current_workflow, "06_changepoint_cluster"))) current_workflow else archive_workflow

input_path <- file.path(workflow_dir, "02_proxy/analysis_proxy_core_5cm.csv")
out_dir <- file.path(root, "outputs/supplementary_figures")
data_dir <- file.path(root, "data/active_si_figure_data")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(data_dir, recursive = TRUE, showWarnings = FALSE)

out_stem <- "supp_fig5_coniss_clustering_sensitivity"
analysis_lo <- 6.45
analysis_hi <- 125
petm_lo <- 65
petm_hi <- 78
display_k <- 5
depth_limits <- c(analysis_hi + 0.05, analysis_lo - 0.05)
convergence_lo <- 72
convergence_hi <- 73

proxy_cols <- c("z_Ti_Ca_smooth", "z_Rb_Sr_smooth", "z_Ca_Sr_smooth", "z_PC1_smooth")
proxy_labels <- c(
  z_Ti_Ca_smooth = "Ti/Ca",
  z_Rb_Sr_smooth = "Rb/Sr",
  z_Ca_Sr_smooth = "Ca/Sr",
  z_PC1_smooth = "PC1"
)

zone_palette <- c(
  "1" = "#d9e6f2",
  "2" = "#eadfc7",
  "3" = "#d7ead2",
  "4" = "#ead7df",
  "5" = "#d8d6ea"
)

theme_coniss_panel <- function(base_size = 7) {
  theme_bw(base_size = base_size) +
    theme(
      panel.grid.minor = element_blank(),
      panel.grid.major.x = element_blank(),
      panel.grid.major.y = element_line(linewidth = 0.14, colour = "#e9e9e9"),
      strip.background = element_blank(),
      strip.text = element_text(size = base_size + 0.2),
      axis.title = element_text(size = base_size),
      axis.text = element_text(size = base_size - 0.4),
      legend.position = "none",
      plot.margin = margin(1.5, 2.0, 1.5, 2.0)
    )
}

assignments_to_segments <- function(depth, groups, k) {
  change <- c(TRUE, groups[-1] != groups[-length(groups)])
  starts <- which(change)
  ends <- c(starts[-1] - 1, length(groups))
  bind_rows(lapply(seq_along(starts), function(i) {
    rows <- starts[i]:ends[i]
    tibble(
      k = k,
      regime = i,
      start_depth_m = min(depth[rows]),
      end_depth_m = max(depth[rows]),
      n_depths = length(rows),
      boundary_depth_m = if (i == 1) NA_real_ else min(depth[rows])
    )
  }))
}

hclust_to_depth_segments <- function(hc, depth) {
  merge <- hc$merge
  height <- hc$height
  n_merge <- nrow(merge)
  node_y <- numeric(n_merge)
  segments <- vector("list", n_merge * 3)
  seg_i <- 1

  child_info <- function(child) {
    if (child < 0) {
      idx <- -child
      return(list(x = 0, y = depth[idx]))
    }
    list(x = height[child], y = node_y[child])
  }

  for (i in seq_len(n_merge)) {
    left <- child_info(merge[i, 1])
    right <- child_info(merge[i, 2])
    parent_x <- height[i]
    parent_y <- mean(c(left$y, right$y))

    segments[[seg_i]] <- tibble(x = left$x, xend = parent_x, y = left$y, yend = left$y)
    seg_i <- seg_i + 1
    segments[[seg_i]] <- tibble(x = right$x, xend = parent_x, y = right$y, yend = right$y)
    seg_i <- seg_i + 1
    segments[[seg_i]] <- tibble(x = parent_x, xend = parent_x, y = min(left$y, right$y), yend = max(left$y, right$y))
    seg_i <- seg_i + 1

    node_y[i] <- parent_y
  }

  bind_rows(segments)
}

core <- read_csv(input_path, show_col_types = FALSE) %>%
  filter(Depth >= analysis_lo, Depth <= analysis_hi) %>%
  arrange(Depth) %>%
  select(Depth, all_of(proxy_cols)) %>%
  drop_na()

x <- as.matrix(core[, proxy_cols, drop = FALSE])
depth <- core$Depth
coniss <- rioja::chclust(dist(x, method = "euclidean"), method = "coniss")
groups <- as.integer(cutree(coniss, k = display_k))
segments <- assignments_to_segments(depth, groups, display_k) %>%
  mutate(near_72_73 = !is.na(boundary_depth_m) & boundary_depth_m >= convergence_lo & boundary_depth_m <= convergence_hi)
dendro_segments <- hclust_to_depth_segments(coniss, depth)

proxy_long <- core %>%
  pivot_longer(all_of(proxy_cols), names_to = "proxy", values_to = "value") %>%
  mutate(proxy = factor(proxy, levels = proxy_cols, labels = unname(proxy_labels[proxy_cols])))

boundaries <- segments %>%
  filter(!is.na(boundary_depth_m)) %>%
  mutate(class = if_else(near_72_73, "transition", "other"))

zone_data <- core %>%
  mutate(zone = factor(groups), x = 1)

p_proxy <- ggplot(proxy_long, aes(x = value, y = Depth)) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = petm_lo, ymax = petm_hi, fill = "#f3b7a7", alpha = 0.12) +
  geom_path(linewidth = 0.28, colour = "#3f3f3f") +
  geom_hline(data = boundaries, aes(yintercept = boundary_depth_m, colour = class), linewidth = 0.45) +
  facet_grid(. ~ proxy) +
  scale_colour_manual(values = c(other = "#a8a8a8", transition = "#8f4f2c")) +
  scale_y_reverse(limits = depth_limits, breaks = c(20, 40, 60, 80, 100, 120), expand = expansion(mult = c(0.004, 0.004))) +
  scale_x_continuous(breaks = c(-2, 0, 2)) +
  coord_cartesian(xlim = c(-3.2, 3.2)) +
  labs(x = "z score", y = "Depth (m)") +
  theme_coniss_panel() +
  theme(
    panel.spacing.x = grid::unit(0.8, "mm"),
    axis.title.x = element_text(margin = margin(t = 2.2))
  )

p_zone <- ggplot(zone_data, aes(x = x, y = Depth, fill = zone)) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = petm_lo, ymax = petm_hi, fill = "#f3b7a7", alpha = 0.12) +
  geom_tile(width = 0.82, height = 0.05, alpha = 0.98) +
  geom_hline(data = boundaries, aes(yintercept = boundary_depth_m, colour = class), linewidth = 0.45) +
  scale_fill_manual(values = zone_palette) +
  scale_colour_manual(values = c(other = "#a8a8a8", transition = "#8f4f2c")) +
  scale_y_reverse(limits = depth_limits, expand = expansion(mult = c(0.004, 0.004))) +
  scale_x_continuous(limits = c(0.5, 1.5), expand = c(0, 0)) +
  labs(x = NULL, y = NULL, title = paste0("k = ", display_k, "\nzones")) +
  theme_coniss_panel() +
  theme(
    axis.text = element_blank(),
    axis.ticks = element_blank(),
    panel.grid = element_blank(),
    plot.title = element_text(size = 7.0, hjust = 0.5, lineheight = 0.9)
  )

p_dendro <- ggplot(dendro_segments) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = petm_lo, ymax = petm_hi, fill = "#f3b7a7", alpha = 0.12) +
  geom_segment(aes(x = x, xend = xend, y = y, yend = yend), linewidth = 0.12, colour = "#575757", alpha = 0.72) +
  geom_hline(data = boundaries, aes(yintercept = boundary_depth_m, colour = class), linewidth = 0.48) +
  scale_colour_manual(values = c(other = "#a8a8a8", transition = "#8f4f2c")) +
  scale_y_reverse(limits = depth_limits, expand = expansion(mult = c(0.004, 0.004))) +
  scale_x_continuous(expand = expansion(mult = c(0.02, 0.04))) +
  labs(x = "CONISS height", y = NULL, title = "CONISS dendrogram") +
  theme_coniss_panel() +
  theme(
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    panel.grid.major.y = element_blank(),
    axis.title.x = element_text(margin = margin(t = 2.2)),
    plot.title = element_text(size = 7.0, hjust = 0.5)
  )

fig <- p_proxy + p_zone + p_dendro + plot_layout(widths = c(6.0, 0.58, 1.85))

pdf_path <- file.path(out_dir, paste0(out_stem, ".pdf"))
png_path <- file.path(out_dir, paste0(out_stem, ".png"))
ggsave(pdf_path, fig, width = 183 / 25.4, height = 116 / 25.4, device = grDevices::cairo_pdf, bg = "white")
ggsave(png_path, fig, width = 183 / 25.4, height = 116 / 25.4, dpi = 450, bg = "white")

write_csv(segments, file.path(data_dir, paste0(out_stem, "_k5_segments.csv")))

message("Wrote ", pdf_path)
message("Wrote ", png_path)
