# RRatepol RoC sensitivity for Supplementary Figure

- RRatepol version: 1.3.0
- Input: [original-project]/outputs/paper1_workflow/02_proxy/analysis_proxy_core_5cm.csv
- Analysis interval: 6.45-125.00 m
- Working units: MW; bin_selection = first; dissimilarity = Gower
- Window sizes tested: 0.5, 1.0, 1.5 and 2.0 m
- Data handling: smoothed robust-z proxy columns were linearly shifted to positive values before RRatepol; no internal standardisation or proportion transform was applied.

## PETM-window RoC peak summary

# A tibble: 16 × 17
   proxy_set       proxy_set_label      proxy_set_detail    window_m bin_size_cm
   <chr>           <fct>                <chr>                  <dbl>       <dbl>
 1 ca_fe_alternate Ca/Fe alternate + MS Ca/Fe, Rb/Sr, Ca/S…      0.5          50
 2 ca_fe_alternate Ca/Fe alternate + MS Ca/Fe, Rb/Sr, Ca/S…      1           100
 3 ca_fe_alternate Ca/Fe alternate + MS Ca/Fe, Rb/Sr, Ca/S…      1.5         150
 4 ca_fe_alternate Ca/Fe alternate + MS Ca/Fe, Rb/Sr, Ca/S…      2           200
 5 k_ca_expanded   K/Ca expanded + MS   Ti/Ca, K/Ca, Rb/Sr…      0.5          50
 6 k_ca_expanded   K/Ca expanded + MS   Ti/Ca, K/Ca, Rb/Sr…      1           100
 7 k_ca_expanded   K/Ca expanded + MS   Ti/Ca, K/Ca, Rb/Sr…      1.5         150
 8 k_ca_expanded   K/Ca expanded + MS   Ti/Ca, K/Ca, Rb/Sr…      2           200
 9 main            Main inorganic + MS  Ti/Ca, Rb/Sr, Ca/S…      0.5          50
10 main            Main inorganic + MS  Ti/Ca, Rb/Sr, Ca/S…      1           100
11 main            Main inorganic + MS  Ti/Ca, Rb/Sr, Ca/S…      1.5         150
12 main            Main inorganic + MS  Ti/Ca, Rb/Sr, Ca/S…      2           200
13 pc1_ms          PC1 + MS             PC1, scan MS             0.5          50
14 pc1_ms          PC1 + MS             PC1, scan MS             1           100
15 pc1_ms          PC1 + MS             PC1, scan MS             1.5         150
16 pc1_ms          PC1 + MS             PC1, scan MS             2           200
# ℹ 12 more variables: number_of_shifts <dbl>, target_depth_m <dbl>,
#   depth_nearest_target_m <dbl>, roc_at_target <dbl>,
#   percentile_at_target <dbl>, rank_desc_at_target <dbl>,
#   n_valid_centers <dbl>, petm_peak_depth_m <dbl>, petm_peak_roc <dbl>,
#   petm_peak_percentile <dbl>, petm_peak_rank_desc <dbl>, window_label <chr>
