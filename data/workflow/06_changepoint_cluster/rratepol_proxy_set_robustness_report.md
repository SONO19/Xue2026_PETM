# RRatepol multivariate RoC for Extended Data Fig. 4 and SI robustness

- RRatepol version: 1.3.0
- Input: [original-project]/outputs/paper1_workflow/02_proxy/analysis_proxy_core_5cm.csv
- Analysis interval: 6.45-125.00 m
- Primary ED/Fig. 3 proxy set: PC1 + Ti/Ca + Rb/Sr + Ca/Sr
- Sensitivity proxy sets are retained only for SI robustness figures.
- Data handling: smoothed robust-z proxy columns were linearly shifted to positive values before RRatepol; no proportion transform or internal standardisation.

## Primary 1.0 m window summary

# A tibble: 1 × 16
  proxy_set    proxy_set_label             proxy_set_detail window_m bin_size_cm
  <chr>        <chr>                       <chr>               <dbl>       <dbl>
1 primary_four Primary four: PC1 + Ti/Ca … PC1, Ti/Ca, Rb/…        1         100
# ℹ 11 more variables: number_of_shifts <dbl>, target_depth_m <dbl>,
#   depth_nearest_target_m <dbl>, roc_at_target <dbl>,
#   percentile_at_target <dbl>, rank_desc_at_target <dbl>,
#   n_valid_centers <dbl>, petm_peak_depth_m <dbl>, petm_peak_roc <dbl>,
#   petm_peak_percentile <dbl>, petm_peak_rank_desc <dbl>

## Proxy-set and window sensitivity summary

# A tibble: 20 × 16
   proxy_set       proxy_set_label         proxy_set_detail window_m bin_size_cm
   <chr>           <chr>                   <chr>               <dbl>       <dbl>
 1 ca_fe_alternate Ca/Fe alternate + scan… Ca/Fe, Rb/Sr, C…      0.5          50
 2 ca_fe_alternate Ca/Fe alternate + scan… Ca/Fe, Rb/Sr, C…      1           100
 3 ca_fe_alternate Ca/Fe alternate + scan… Ca/Fe, Rb/Sr, C…      1.5         150
 4 ca_fe_alternate Ca/Fe alternate + scan… Ca/Fe, Rb/Sr, C…      2           200
 5 inorganic_ms    Inorganic + scan MS     Ti/Ca, Rb/Sr, C…      0.5          50
 6 inorganic_ms    Inorganic + scan MS     Ti/Ca, Rb/Sr, C…      1           100
 7 inorganic_ms    Inorganic + scan MS     Ti/Ca, Rb/Sr, C…      1.5         150
 8 inorganic_ms    Inorganic + scan MS     Ti/Ca, Rb/Sr, C…      2           200
 9 k_ca_expanded   K/Ca expanded + scan MS Ti/Ca, K/Ca, Rb…      0.5          50
10 k_ca_expanded   K/Ca expanded + scan MS Ti/Ca, K/Ca, Rb…      1           100
11 k_ca_expanded   K/Ca expanded + scan MS Ti/Ca, K/Ca, Rb…      1.5         150
12 k_ca_expanded   K/Ca expanded + scan MS Ti/Ca, K/Ca, Rb…      2           200
13 pc1_ms          PC1 + scan MS           PC1, scan MS          0.5          50
14 pc1_ms          PC1 + scan MS           PC1, scan MS          1           100
15 pc1_ms          PC1 + scan MS           PC1, scan MS          1.5         150
16 pc1_ms          PC1 + scan MS           PC1, scan MS          2           200
17 primary_four    Primary four: PC1 + Ti… PC1, Ti/Ca, Rb/…      0.5          50
18 primary_four    Primary four: PC1 + Ti… PC1, Ti/Ca, Rb/…      1           100
19 primary_four    Primary four: PC1 + Ti… PC1, Ti/Ca, Rb/…      1.5         150
20 primary_four    Primary four: PC1 + Ti… PC1, Ti/Ca, Rb/…      2           200
# ℹ 11 more variables: number_of_shifts <dbl>, target_depth_m <dbl>,
#   depth_nearest_target_m <dbl>, roc_at_target <dbl>,
#   percentile_at_target <dbl>, rank_desc_at_target <dbl>,
#   n_valid_centers <dbl>, petm_peak_depth_m <dbl>, petm_peak_roc <dbl>,
#   petm_peak_percentile <dbl>, petm_peak_rank_desc <dbl>
