# RRatepol multivariate RoC for Extended Data Fig. 4

- RRatepol version: 1.3.0
- Input: [original-project]/outputs/paper1_workflow/02_proxy/analysis_proxy_core_5cm.csv
- Analysis interval: 6.45-125.00 m
- Working units: MW; bin_size = 100 cm; number_of_shifts = 10; bin_selection = first
- Dissimilarity coefficient: gower
- Primary displayed proxy set: Ti/Ca + Rb/Sr + Ca/Sr + scan MS
- Data handling: smoothed robust-z proxy columns were linearly shifted to positive values before RRatepol because the package removes working units with non-positive row sums; no proportion transform; no rarefaction/standardisation within RRatepol
- Depth was passed as centimetres to satisfy integer bin-size requirements; output depth is converted back to metres.

## Target-depth summary

# A tibble: 4 × 11
  matrix        matrix_label target_depth_m depth_nearest_target_m roc_at_target
  <chr>         <chr>                 <dbl>                  <dbl>         <dbl>
1 Main_proxy_s… Ti/Ca + Rb/…           72.2                   72.2         0.221
2 Matrix_A_car… Ca/Fe + Rb/…           72.2                   72.2         0.225
3 Matrix_B_det… Ti/Ca + K/C…           72.2                   72.2         0.222
4 Matrix_PC1_MS PC1 + MS               72.2                   72.2         0.153
# ℹ 6 more variables: percentile_at_target <dbl>, rank_desc_at_target <dbl>,
#   n_valid_centers <dbl>, petm_peak_depth_m <dbl>, petm_peak_roc <dbl>,
#   petm_peak_percentile <dbl>
