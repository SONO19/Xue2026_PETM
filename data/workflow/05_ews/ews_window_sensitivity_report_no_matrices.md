# EWS Window Sensitivity Supplement

Approach interval: old-to-young 77.00 -> 72.30 m. Individual proxy records only; no matrix/composite rows.

## Main Interpretation

- Variance is robust across window sizes: most non-MS proxy records show positive, surrogate-significant old-to-young increases toward 72 m.
- AR1 strengthens with larger centered windows, but remains much less robust than variance. It is window-sensitive and does not provide uniform surrogate-significant evidence across the proxy set.
- Old-side trailing windows reduce the risk that the 72 m jump itself is inside the calculation window. Under this stricter setting, variance remains the stronger signal; AR1 support is weaker and less consistent.

## LOESS Centered Windows

Variance:
- 2 m: positive 6/7, surrogate-significant 6/7, median tau 0.85
- 3 m: positive 6/7, surrogate-significant 6/7, median tau 0.93
- 4 m: positive 6/7, surrogate-significant 5/7, median tau 0.93
- 5 m: positive 6/7, surrogate-significant 5/7, median tau 0.92
- 6 m: positive 7/7, surrogate-significant 0/7, median tau 0.82
- 8 m: positive 7/7, surrogate-significant 0/7, median tau 0.52

AR1:
- 2 m: positive 5/7, surrogate-significant 0/7, median tau 0.08
- 3 m: positive 5/7, surrogate-significant 0/7, median tau 0.29
- 4 m: positive 6/7, surrogate-significant 0/7, median tau 0.45
- 5 m: positive 6/7, surrogate-significant 0/7, median tau 0.61
- 6 m: positive 6/7, surrogate-significant 1/7, median tau 0.75
- 8 m: positive 6/7, surrogate-significant 4/7, median tau 0.82

## LOESS Old-Side Trailing Windows

Variance:
- 2 m: positive 6/7, surrogate-significant 3/7, median tau 0.71
- 3 m: positive 7/7, surrogate-significant 5/7, median tau 0.86
- 4 m: positive 7/7, surrogate-significant 4/7, median tau 0.93
- 5 m: positive 7/7, surrogate-significant 3/7, median tau 0.85
- 6 m: positive 6/7, surrogate-significant 1/7, median tau 0.38
- 8 m: positive 6/7, surrogate-significant 0/7, median tau 0.42

AR1:
- 2 m: positive 0/7, surrogate-significant 0/7, median tau -0.22
- 3 m: positive 4/7, surrogate-significant 0/7, median tau 0.06
- 4 m: positive 4/7, surrogate-significant 0/7, median tau 0.18
- 5 m: positive 4/7, surrogate-significant 0/7, median tau 0.03
- 6 m: positive 1/7, surrogate-significant 0/7, median tau -0.25
- 8 m: positive 1/7, surrogate-significant 0/7, median tau -0.70

## Outputs

- `outputs/paper1_workflow/05_ews/ews_window_sensitivity_sliding_metrics_no_matrices.csv`
- `outputs/paper1_workflow/05_ews/ews_window_sensitivity_kendall_no_matrices.csv`
- `outputs/paper1_workflow/05_ews/ews_window_sensitivity_iaaft_no_matrices.csv`
- `outputs/paper1_workflow/05_ews/ews_window_sensitivity_counts_no_matrices.csv`
- `outputs/paper1_workflow/07_figures/figS_ews_window_sensitivity_77_72m_no_matrices.png`
