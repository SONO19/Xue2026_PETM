# pyunicorn RQA Comparison

## Package
- pyunicorn 0.9.0
- API: `pyunicorn.timeseries.RecurrencePlot`

## Setup
- Depth interval: 6.45-125.00 m.
- Proxies: Ca/Fe inverted, Ti/Ca, K/Ca, Rb/Sr, Ca/Sr inverted, MS scan, PC1.
- Main setting: window 3 m, step 0.25 m, embedding dimension 2, delay 2, fixed recurrence rate 0.10.
- Sensitivity grid: windows 2/3/4 m and recurrence rates 5/10/15%.
- Distance metric: Euclidean; each window is normalized by pyunicorn.

## 72 m Nearest-Window Summary
series   series_label  center_depth_m  distance_to_72_m       RR      DET      LAM     ENTR  n_points  n_embed
 Ca_Fe Ca/Fe inverted            71.9               0.1 0.099684 0.756944 0.864553 1.511179        61     59.0
 Ca_Sr Ca/Sr inverted            71.9               0.1 0.099684 0.791667 0.936599 1.653484        61     59.0
  K_Ca           K/Ca            71.9               0.1 0.099109 0.720280 0.860870 1.595254        61     59.0
    MS        MS scan            71.9               0.1 0.099684 0.486111 0.789625 1.362246        61     59.0
   PC1            PC1            71.9               0.1 0.099684 0.618056 0.832853 1.232770        61     59.0
 Rb_Sr          Rb/Sr            71.9               0.1 0.099109 0.664336 0.872464 1.769495        61     59.0
 Ti_Ca          Ti/Ca            71.9               0.1 0.099684 0.784722 0.913545 1.614081        61     59.0

## pyunicorn vs self-coded curve correlation
        median_curve_r  min_curve_r  max_curve_r
metric                                          
DET           0.952798     0.926807     0.964102
ENTR          0.888420     0.872627     0.890511
LAM           0.837020     0.749487     0.862887

## Interpretation
- pyunicorn reproduces the same fixed-RR RQA workflow using a dedicated RQA implementation.
- Absolute DET/LAM/ENTR values differ from the self-coded version because line-length accounting and recurrence-matrix conventions differ between implementations.
- Therefore the robust comparison target is the depth-wise structure and sensitivity pattern, not exact equality of metric values.

## Outputs
- `outputs/paper1_workflow/04_rqa/pyunicorn/rqa_pyunicorn_sliding_window_metrics_proxy_records.csv`
- `outputs/paper1_workflow/04_rqa/pyunicorn/rqa_pyunicorn_transition_72m_proxy_records.csv`
- `outputs/paper1_workflow/04_rqa/pyunicorn/rqa_pyunicorn_stage_summary_proxy_records.csv`
- `outputs/paper1_workflow/04_rqa/pyunicorn/rqa_pyunicorn_parameter_sensitivity_72pm1m_proxy_records.csv`
- `outputs/paper1_workflow/04_rqa/pyunicorn/rqa_pyunicorn_vs_self_curve_comparison.csv`
- `outputs/paper1_workflow/07_figures/figS_pyunicorn_rqa_tracks_65_78m_proxy_records.png`