# Paper 1 RQA/EWS first-pass report

Input: `outputs/paper1_workflow/02_proxy/analysis_proxy_core_5cm.csv`
Depth interval: 6.45-125.00 m; event figure interval: 65.00-78.00 m.
Time direction for RQA/EWS: old to young = decreasing depth. EWS approach interval: 77.00 -> 72.30 m.

## RQA at 72 m, main displayed series

- Matrix A: center 71.90 m, DET 0.77, LAM 0.81, ENTR 1.61
- Matrix B: center 71.90 m, DET 0.78, LAM 0.85, ENTR 1.58
- PC1: center 71.90 m, DET 0.70, LAM 0.74, ENTR 1.51

## EWS old-to-young trend toward the transition

- Matrix A ar1: tau 0.32, IAAFT p 0.606
- Matrix A variance: tau 0.71, IAAFT p 0.111
- Matrix B ar1: tau 0.38, IAAFT p 0.525
- Matrix B variance: tau 0.75, IAAFT p 0.141
- PC1 ar1: tau 0.26, IAAFT p 0.667
- PC1 variance: tau 0.95, IAAFT p 0.010

## Generated figures

- `outputs/paper1_workflow/07_figures/fig6_main_rqa_ews_65_78m.png`
- `outputs/paper1_workflow/07_figures/figS_rqa_full_depth_core_proxy.png`
- `outputs/paper1_workflow/07_figures/figS_ews_full_depth_core_proxy.png`
