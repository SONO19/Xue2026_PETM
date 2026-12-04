# EWS Package Comparison

## Packages
- earlywarnings 1.1.29 (CRAN Archive version)
- EWSmethods 1.3.3

## Setup
- Depth interval used to build series: 6.45-125.00 m.
- Approach interval tested by Kendall tau: 77.0-72.3 m, old to young.
- Proxies: Ca/Fe inverted, Ti/Ca, K/Ca, Rb/Sr, Ca/Sr inverted, MS scan, PC1.
- Package rolling windows are endpoint-based; center depth is approximated from the window midpoint for interval filtering.
- earlywarnings uses generic_ews with loess detrending; EWSmethods uses detrend_ts plus uniEWS rolling metrics.

## Main 3 m Window Counts
# A tibble: 8 × 7
  implementation             window_m metric       n positive_n sig_n median_tau
  <fct>                         <dbl> <fct>    <int>      <int> <int>      <dbl>
1 self-coded centered               3 Variance     7          6     7     0.930 
2 self-coded trailing               3 Variance     7          7     6     0.860 
3 earlywarnings::generic_ews        3 Variance     7          6     7     0.870 
4 EWSmethods::uniEWS                3 Variance     7          6     7     0.870 
5 self-coded centered               3 AR1          7          5     4     0.287 
6 self-coded trailing               3 AR1          7          4     0     0.0643
7 earlywarnings::generic_ews        3 AR1          7          6     6     0.253 
8 EWSmethods::uniEWS                3 AR1          7          6     6     0.253 

## 3 m Summary By Implementation

### self-coded centered / Variance
- 3 m: positive 6/7, significant 7/7, median tau 0.93

### self-coded centered / AR1
- 3 m: positive 5/7, significant 4/7, median tau 0.29

### self-coded trailing / Variance
- 3 m: positive 7/7, significant 6/7, median tau 0.86

### self-coded trailing / AR1
- 3 m: positive 4/7, significant 0/7, median tau 0.06

### earlywarnings::generic_ews / Variance
- 3 m: positive 6/7, significant 7/7, median tau 0.87

### earlywarnings::generic_ews / AR1
- 3 m: positive 6/7, significant 6/7, median tau 0.25

### EWSmethods::uniEWS / Variance
- 3 m: positive 6/7, significant 7/7, median tau 0.87

### EWSmethods::uniEWS / AR1
- 3 m: positive 6/7, significant 6/7, median tau 0.25

## Outputs
- `outputs/paper1_workflow/05_ews/package_compare/ews_package_versions.csv`
- `outputs/paper1_workflow/05_ews/package_compare/ews_package_only_kendall.csv`
- `outputs/paper1_workflow/05_ews/package_compare/ews_package_vs_self_kendall.csv`
- `outputs/paper1_workflow/05_ews/package_compare/ews_package_vs_self_counts.csv`
- `outputs/paper1_workflow/07_figures/figS_ews_package_compare_earlywarnings_EWSmethods.png`
