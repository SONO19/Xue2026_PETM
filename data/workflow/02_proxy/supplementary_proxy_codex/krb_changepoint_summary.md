# K/Rb changepoint and persistence summary

## 结论

K/Rb 单断点拟合的最佳 changepoint = 72.325 m，bootstrap 95% CI = [72.124, 72.325] m。K/Rb 的 changepoint 95% CI 覆盖 PETM onset envelope。

pre-CIE 到 post-recovery 的 ln(K/Rb) shift = -0.430，95% CI = [-0.471, -0.378]，判定为：**支持持续性转变**。

## 本岩心数据证据

| 指标 | 数值 |
|---|---|
| K/Rb best changepoint | 72.325 m |
| K/Rb changepoint 95% CI | [72.124, 72.325] m |
| Onset envelope | 72.3-72.5 m |
| pre-CIE mean ln(K/Rb) | 2.060 |
| post-recovery mean ln(K/Rb) | 1.630 |
| post - pre shift | -0.430 |
| shift 95% CI | [-0.471, -0.378] |

## 与主线 proxy 的 changepoint 对照

| metric | method | n | changepoint_m | changepoint_ci95_low_m | changepoint_ci95_high_m | overlaps_onset_envelope | effect_right_minus_left | status |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| PC1_CLR | frequentist_piecewise_bootstrap | 149.000 | 72.475 | 72.225 | 72.600 | True | 3.377 | onset_consistent_shift |
| Ti/Al | frequentist_piecewise_bootstrap | 149.000 | 72.275 | 72.075 | 72.325 | True | 0.383 | onset_consistent_shift |
| Ca/Ti | frequentist_piecewise_bootstrap | 149.000 | 72.475 | 72.275 | 72.600 | True | -1.956 | onset_consistent_shift |
| Sr/Ba | frequentist_piecewise_bootstrap | 149.000 | 72.325 | 72.075 | 72.600 | True | -1.374 | onset_consistent_shift |

## 写作建议

K/Rb 可以作为 K-bearing phases 相对 Rb-bearing clay/feldspar 端元变化的 supplementary diagnostic。若正文使用该结果，建议写成 K decoupling 或 weathering-clay shift 的 XRF working hypothesis，而不是直接命名为 kaolinite proxy。K/Rb 下降/上升的方向需要结合 K/Ti、K/Al、XRD 或黏土矿物证据进一步约束。

## 限制条件与参考

- K 与 Rb 都可进入 illite/K-feldspar 等 K-bearing phases，K/Rb 不是单一矿物指标。
- 如果 K/Rb 与 PC1、Ti/Al、Ca/Ti 或 Sr/Ba 同步，说明它可能混合了碳酸盐稀释或陆源端元变化。
- 参考：Weltje & Tjallingii (2008); Croudace & Rothwell (2015); Young & Nesbitt (1998); Gebregiorgis et al. (2020); Tribovillard (2021, for Fe/Ni-Cu boundary logic)。
- 图件：`figs/krb_profile_changepoint.pdf`; `figs/krb_persistence.pdf`。
