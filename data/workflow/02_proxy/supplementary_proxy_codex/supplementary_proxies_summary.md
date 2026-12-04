# Supplementary proxy summary for Paper 1

## 核心结论

1. **Fe/Al boundary condition**: PETM body raw Fe/Al median = 718.621，判定为 **可讨论但需 XRF-count caveat**。Fe/Al 高于 0.55，未显示 count-level Fe limitation；但 XRF counts 不能等同浓度。
2. **K/Rb changepoint**: ln(K/Rb) best changepoint = 72.325 m，95% CI = [72.124, 72.325] m；pre-CIE 到 post-recovery shift = -0.430，95% CI = [-0.471, -0.378]。
3. **Differential diagnosis**: Ti/Zr 与 onset 区间存在同步或近同步强转变；K/Rb 解释需要降级为可能混合粒度/物源贡献。

## 建议 discussion 文本

首先，Fe/Al 被用作 Ni-Cu 生产力解释的边界条件诊断。在 QMG 5 cm XRF 序列中，Fe/Al 在 PETM body 及相邻窗口均明显高于 0.5 风险线，说明 Ni/Cu 讨论没有被 count-level Fe limitation 直接否定。由于该判断基于 XRF counts 而不是校准浓度，Fe/Al 应作为内部 safeguard 使用，而不是独立地球化学结论。

其次，K/Rb 被用作补充性的 K decoupling proxy。单断点 piecewise model 将 ln(K/Rb) 的最强转变定位在 72.325 m，bootstrap 95% 区间为 [72.124, 72.325] m。持续性 bootstrap 给出的 post-recovery minus pre-CIE shift 为 -0.430，95% CI = [-0.471, -0.378]。这支持将 K/Rb 作为 K-bearing phase change 的测试指标，但在没有 XRD 之前不能直接写成 kaolinite proxy。

第三，Si/Al、Zr/Rb 和 Ti/Zr 被用作 silica enrichment、grain-size/heavy-mineral sorting 和 provenance 的 differential diagnostics。Ti/Zr 与 onset 区间存在同步或近同步强转变；K/Rb 解释需要降级为可能混合粒度/物源贡献。因此，主结论不应依赖 K/Rb 单一指标，而应写成 carbonate-detrital 主线 proxy、粒度/物源校验 proxy 与 trace-metal diagnostic 共同约束的结果。

## Cu 段落

Cu/Al、Cu/Ti、Cu/Fe 与 Cu/Ca、Cu/Sr 并未全部同步增强，因此 Cu 不宜单独作为正文主结论。更稳妥的写法是把 Cu 放在 trace-metal diagnostic 中，用来检验有机质通量、还原保存和碳酸盐稀释三者的混合效应。

| ratio | pre_CIE_median | PETM_body_median | body_minus_pre | same_direction_positive |
| --- | --- | --- | --- | --- |
| Cu/Al | 0.189 | 0.429 | 0.240 | True |
| Cu/Ti | -2.681 | -2.838 | -0.156 | False |
| Cu/Fe | -5.965 | -6.160 | -0.195 | False |
| Cu/Ca | -5.685 | -3.851 | 1.834 | True |
| Cu/Sr | -2.366 | -1.506 | 0.860 | True |

## 输出清单

- `feal_diagnostic_summary.md`
- `krb_changepoint_summary.md`
- `differential_diagnosis_summary.md`
- `supplementary_proxies_summary.md`
- `figs/feal_profile.pdf`
- `figs/krb_profile_changepoint.pdf`
- `figs/krb_persistence.pdf`
- `figs/differential_diagnosis.pdf`
- `diagnostics/mcmc_summary.csv`

## 建议引用文献

- Weltje & Tjallingii (2008)
- Croudace & Rothwell (2015)
- Hennekam & de Lange (2012)
- Gebregiorgis et al. (2020)
- Young & Nesbitt (1998)
- Wu et al. (2020)
- Tribovillard et al. (2006)
- Tribovillard (2021)
