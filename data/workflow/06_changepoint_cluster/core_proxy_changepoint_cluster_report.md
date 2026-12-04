# Core proxy changepoint and ordered clustering first pass

- Analysis interval: 6.45-125.00 m
- PETM/CIE working interval: 65.00-78.00 m
- Transition reference depth: 72.00 m
- Core table rows: 2501

## Core proxies

- `log10(Ca/Fe)`: carbonate dilution/redox-sensitive Fe enrichment, intentionally inverted from Fe/Ca for carbonate-loss view.
- `log10(Ti/Ca)`, `log10(K/Ca)`: detrital or clay enrichment relative to carbonate.
- `log10(Rb/Sr)`: clay/weathering/carbonate dilution contrast.
- `log10(Ca/Sr)`: carbonate-system contrast.
- `MS_scan_z`: independent magnetic-susceptibility scan signal.
- `PC1_original`: 10-element original log1p+z PCA structural axis, kept separate from Fig 2.

## Matrix definitions

- Matrix A: `Ca/Fe + Rb/Sr + Ca/Sr + MS`.
- Matrix B: `Ti/Ca + K/Ca + Rb/Sr + Ca/Sr + MS`.
- PC1 + MS: compact structural-vs-independent-physical check.

## Nearest single-proxy changepoints within +-2 m of 72 m

Primary localization uses `PELT_mean_MBIC`; `PELT_meanvar_MBIC` is retained as a variance-sensitive diagnostic table because it can over-segment noisy high-resolution curves.

# A tibble: 129 × 4
   proxy        method            changepoint_depth_m distance_to_72_m
   <chr>        <chr>                           <dbl>            <dbl>
 1 log10(Rb/Sr) PELT_meanvar_MBIC                72               0   
 2 log10(Ca/Fe) PELT_meanvar_MBIC                72.0             0.05
 3 log10(Ca/Sr) PELT_meanvar_MBIC                72.0             0.05
 4 log10(Ca/Sr) PELT_meanvar_MBIC                72.0             0.05
 5 log10(K/Ca)  PELT_meanvar_MBIC                72.0             0.05
 6 log10(K/Ca)  PELT_meanvar_MBIC                72.0             0.05
 7 log10(Ti/Ca) PELT_meanvar_MBIC                72.0             0.05
 8 log10(Ti/Ca) PELT_meanvar_MBIC                72.0             0.05
 9 MS scan (z)  PELT_meanvar_MBIC                71.9             0.1 
10 log10(Rb/Sr) PELT_meanvar_MBIC                72.1             0.1 
11 PC1 original PELT_meanvar_MBIC                71.8             0.15
12 log10(Ca/Sr) PELT_meanvar_MBIC                71.8             0.15
13 log10(Ca/Sr) PELT_meanvar_MBIC                72.2             0.15
14 log10(K/Ca)  PELT_meanvar_MBIC                72.2             0.15
15 log10(Ti/Ca) PELT_meanvar_MBIC                72.2             0.15
16 MS scan (z)  PELT_meanvar_MBIC                71.8             0.2 
17 log10(Ca/Fe) PELT_meanvar_MBIC                72.2             0.2 
18 log10(Rb/Sr) PELT_meanvar_MBIC                72.2             0.2 
19 PC1 original PELT_meanvar_MBIC                71.8             0.25
20 log10(Ca/Sr) PELT_meanvar_MBIC                71.8             0.25
21 log10(Ca/Fe) PELT_meanvar_MBIC                71.7             0.3 
22 log10(Ca/Fe) PELT_meanvar_MBIC                72.3             0.3 
23 log10(Ca/Sr) PELT_meanvar_MBIC                72.3             0.3 
24 log10(K/Ca)  PELT_meanvar_MBIC                72.3             0.3 
25 log10(Ti/Ca) PELT_meanvar_MBIC                72.3             0.3 
26 MS scan (z)  PELT_meanvar_MBIC                71.6             0.4 
27 log10(Ca/Fe) PELT_meanvar_MBIC                71.6             0.4 
28 log10(Ca/Sr) PELT_meanvar_MBIC                71.6             0.4 
29 log10(Ca/Sr) PELT_meanvar_MBIC                72.4             0.4 
30 log10(Ca/Fe) PELT_meanvar_MBIC                71.5             0.5 
31 log10(Ca/Sr) PELT_meanvar_MBIC                71.5             0.5 
32 log10(Rb/Sr) PELT_mean_MBIC                   72.5             0.5 
33 PC1 original PELT_mean_MBIC                   72.6             0.55
34 PC1 original PELT_meanvar_MBIC                71.4             0.55
35 log10(Ca/Fe) PELT_mean_MBIC                   72.6             0.55
36 log10(Ca/Sr) PELT_mean_MBIC                   72.6             0.55
37 log10(K/Ca)  PELT_mean_MBIC                   72.6             0.55
38 log10(K/Ca)  PELT_meanvar_MBIC                71.4             0.55
39 log10(Ti/Ca) PELT_mean_MBIC                   72.6             0.55
40 log10(Ti/Ca) PELT_meanvar_MBIC                71.4             0.55
41 MS scan (z)  PELT_meanvar_MBIC                72.6             0.6 
42 PC1 original PELT_meanvar_MBIC                72.6             0.6 
43 log10(Ti/Ca) PELT_meanvar_MBIC                72.6             0.6 
44 PC1 original PELT_meanvar_MBIC                71.4             0.65
45 log10(K/Ca)  PELT_meanvar_MBIC                71.4             0.65
46 log10(Ti/Ca) PELT_meanvar_MBIC                71.4             0.65
47 MS scan (z)  PELT_meanvar_MBIC                72.7             0.7 
48 PC1 original PELT_meanvar_MBIC                72.7             0.7 
49 log10(Ti/Ca) PELT_meanvar_MBIC                72.7             0.7 
50 log10(Ca/Fe) PELT_meanvar_MBIC                71.2             0.75
# ℹ 79 more rows

## Multivariate jump-score at 72 m

# A tibble: 3 × 6
  matrix         depth_nearest_72_m score_at_72 percentile_at_72 rank_desc_at_72
  <chr>                       <dbl>       <dbl>            <dbl>           <dbl>
1 Matrix_A_carb…                 72        2.39             99.8               6
2 Matrix_B_detr…                 72        2.84             99.8               6
3 Matrix_PC1_MS                  72        1.10             90.6             220
# ℹ 1 more variable: n_valid_centers <dbl>

## Top multivariate jump events

# A tibble: 30 × 5
   matrix                         event_rank center_depth_m score in_petm_65_78
   <chr>                               <dbl>          <dbl> <dbl> <lgl>        
 1 Matrix_A_carbonate_redox_ms             1         106.    2.51 FALSE        
 2 Matrix_A_carbonate_redox_ms             2          72.0   2.49 TRUE         
 3 Matrix_A_carbonate_redox_ms             3         118.    2.28 FALSE        
 4 Matrix_A_carbonate_redox_ms             4         114.    2.15 FALSE        
 5 Matrix_A_carbonate_redox_ms             5          53.6   2.15 FALSE        
 6 Matrix_A_carbonate_redox_ms             6          99     2.08 FALSE        
 7 Matrix_A_carbonate_redox_ms             7         101.    2.06 FALSE        
 8 Matrix_A_carbonate_redox_ms             8         120.    2.03 FALSE        
 9 Matrix_A_carbonate_redox_ms             9          93.4   1.87 FALSE        
10 Matrix_A_carbonate_redox_ms            10           6.75  1.85 FALSE        
11 Matrix_B_detrital_carbonate_ms          1         106.    2.98 FALSE        
12 Matrix_B_detrital_carbonate_ms          2          72.0   2.92 TRUE         
13 Matrix_B_detrital_carbonate_ms          3         118.    2.74 FALSE        
14 Matrix_B_detrital_carbonate_ms          4         114.    2.54 FALSE        
15 Matrix_B_detrital_carbonate_ms          5         120.    2.47 FALSE        
16 Matrix_B_detrital_carbonate_ms          6         101.    2.45 FALSE        
17 Matrix_B_detrital_carbonate_ms          7          90.2   2.41 FALSE        
18 Matrix_B_detrital_carbonate_ms          8          99     2.35 FALSE        
19 Matrix_B_detrital_carbonate_ms          9          53.6   2.17 FALSE        
20 Matrix_B_detrital_carbonate_ms         10           6.75  2.08 FALSE        
21 Matrix_PC1_MS                           1          53.6   2.13 FALSE        
22 Matrix_PC1_MS                           2          99.8   1.66 FALSE        
23 Matrix_PC1_MS                           3          93.2   1.58 FALSE        
24 Matrix_PC1_MS                           4         104.    1.54 FALSE        
25 Matrix_PC1_MS                           5          55.6   1.53 FALSE        
26 Matrix_PC1_MS                           6         114.    1.50 FALSE        
27 Matrix_PC1_MS                           7           7.05  1.41 FALSE        
28 Matrix_PC1_MS                           8          73.4   1.32 TRUE         
29 Matrix_PC1_MS                           9         118.    1.30 FALSE        
30 Matrix_PC1_MS                          10          48.0   1.26 FALSE        

## Ordered clustering best-BIC models

# A tibble: 3 × 5
  matrix                             k   sse     bic boundary_depths            
  <chr>                          <dbl> <dbl>   <dbl> <chr>                      
1 Matrix_A_carbonate_redox_ms        5 1751. -15760. 45.45; 72.70; 104.95; 114.…
2 Matrix_B_detrital_carbonate_ms     5 2166. -19825. 45.45; 72.70; 104.95; 114.…
3 Matrix_PC1_MS                      5  980.  -7337. 45.45; 73.70; 103.95; 114.…

## Best-model boundaries nearest 72 m

# A tibble: 9 × 5
  matrix                             k regime boundary_depth_m distance_to_72_m
  <chr>                          <dbl>  <dbl>            <dbl>            <dbl>
1 Matrix_A_carbonate_redox_ms        5      3             72.7              0.7
2 Matrix_A_carbonate_redox_ms        5      2             45.4             26.6
3 Matrix_A_carbonate_redox_ms        5      4            105.              33.0
4 Matrix_B_detrital_carbonate_ms     5      3             72.7              0.7
5 Matrix_B_detrital_carbonate_ms     5      2             45.4             26.6
6 Matrix_B_detrital_carbonate_ms     5      4            105.              33.0
7 Matrix_PC1_MS                      5      3             73.7              1.7
8 Matrix_PC1_MS                      5      2             45.4             26.6
9 Matrix_PC1_MS                      5      4            104.              32.0

## Interpretation note

This is a first-pass mechanical analysis. It should be read as a localization and regime-screening layer, not yet as final Fig. 4 evidence. RQA and EWS should be run next on the same core table before strengthening the tipping-point wording.
