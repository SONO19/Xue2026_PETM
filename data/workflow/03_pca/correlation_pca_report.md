# Correlation and PCA Analysis

## PCA Element Sets

- Planned 10 elements: Si, K, Ca, Ti, Fe, Ni, Cu, Rb, Sr, Zr
- CLR no Ca/Sr subset: Si, K, Ti, Fe, Ni, Cu, Rb, Zr
- Conservative comparison set: Si, K, Ca, Ti, V, Cr, Fe, Rb, Sr, Zr
- Depth bin width: 0.05 m
- Analysis interval: 6.45-125 m

## PC1 Explained Variance

- planned10_original_log1p_zscore: 77.4%
- planned10_clr_zscore: 66.4%
- planned10_clr_noCaSr_zscore: 58.0%
- conservative_original_log1p_zscore: 81.4%

## 72 m Robustness Check

- conservative_original_log1p_zscore: delta(post 72.5-73.5 minus pre 70.5-71.5) = 3.11; same direction as original = TRUE
- planned10_clr_noCaSr_zscore: delta(post 72.5-73.5 minus pre 70.5-71.5) = 2.18; same direction as original = TRUE
- planned10_clr_zscore: delta(post 72.5-73.5 minus pre 70.5-71.5) = 3.80; same direction as original = TRUE
- planned10_original_log1p_zscore: delta(post 72.5-73.5 minus pre 70.5-71.5) = 3.01; same direction as original = TRUE

## Outputs

- `correlation_elements_spearman_log1p_6_45_125m.csv`
- `correlation_elements_spearman_log1p_65_78m.csv`
- `pca_scores_5cm_all_methods.csv`
- `pca_loadings_all_methods.csv`
- `pca_explained_variance_all_methods.csv`
- `pca_72m_transition_summary.csv`

