# CONISS proxy-set robustness

- Package: rioja 1.0.7
- Input: [original-project]/outputs/paper1_workflow/02_proxy/analysis_proxy_core_5cm.csv
- Primary ED/Fig. 3 proxy set: PC1 + Ti/Ca + Rb/Sr + Ca/Sr
- Sensitivity sets are retained for SI only.

## Nearest boundary to 72 m by proxy set and k

# A tibble: 35 × 10
   proxy_set     proxy_set_label     k regime start_depth_m end_depth_m n_depths
   <chr>         <chr>           <dbl>  <dbl>         <dbl>       <dbl>    <dbl>
 1 ca_fe_altern… Ca/Fe alternat…     2      2          72.6       125.      1044
 2 ca_fe_altern… Ca/Fe alternat…     3      2          72.6       105.       652
 3 ca_fe_altern… Ca/Fe alternat…     4      3          72.6       105.       652
 4 ca_fe_altern… Ca/Fe alternat…     5      3          72.6       105.       652
 5 ca_fe_altern… Ca/Fe alternat…     6      4          72.6       105.       652
 6 ca_fe_altern… Ca/Fe alternat…     7      4          72.6        94.4      437
 7 ca_fe_altern… Ca/Fe alternat…     8      5          72.6        94.4      437
 8 full_support… Primary plus s…     2      2          72.6       125.      1044
 9 full_support… Primary plus s…     3      2          72.6       105.       648
10 full_support… Primary plus s…     4      3          72.6       105.       648
11 full_support… Primary plus s…     5      3          72.6       105.       648
12 full_support… Primary plus s…     6      4          72.6       105.       648
13 full_support… Primary plus s…     7      5          72.6       105.       648
14 full_support… Primary plus s…     8      5          72.6        94.4      437
15 inorganic_ms  Inorganic + sc…     2      2          72.6       125.      1044
16 inorganic_ms  Inorganic + sc…     3      2          72.6       105.       652
17 inorganic_ms  Inorganic + sc…     4      3          72.6       105.       652
18 inorganic_ms  Inorganic + sc…     5      3          72.6       105.       652
19 inorganic_ms  Inorganic + sc…     6      3          72.6        94.4      437
20 inorganic_ms  Inorganic + sc…     7      4          72.6        94.4      437
21 inorganic_ms  Inorganic + sc…     8      4          72.6        78.2      113
22 k_ca_expanded K/Ca expanded …     2      2          72.6       125.      1044
23 k_ca_expanded K/Ca expanded …     3      2          72.6       105.       648
24 k_ca_expanded K/Ca expanded …     4      3          72.6       105.       648
25 k_ca_expanded K/Ca expanded …     5      3          72.6       105.       648
26 k_ca_expanded K/Ca expanded …     6      4          72.6       105.       648
27 k_ca_expanded K/Ca expanded …     7      4          72.6        94.4      437
28 k_ca_expanded K/Ca expanded …     8      4          72.6        77.2       94
29 primary_four  Primary four: …     2      2          72.6       125.      1044
30 primary_four  Primary four: …     3      2          72.6       105.       648
31 primary_four  Primary four: …     4      3          72.6       105.       648
32 primary_four  Primary four: …     5      3          72.6       105.       648
33 primary_four  Primary four: …     6      4          72.6       105.       648
34 primary_four  Primary four: …     7      4          72.6        94.4      437
35 primary_four  Primary four: …     8      5          72.6        94.4      437
# ℹ 3 more variables: boundary_depth_m <dbl>, distance_to_72_m <dbl>,
#   near_72_73 <lgl>
