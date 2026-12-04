# Differential diagnosis summary

## 结论

Ti/Zr 与 onset 区间存在同步或近同步强转变；K/Rb 解释需要降级为可能混合粒度/物源贡献。

K/Rb 最佳 changepoint = 72.325 m，95% CI = [72.124, 72.325] m。下面三个指标用于检查替代解释：Si/Al 代表石英/硅质组分相对 Al-bearing 背景，Zr/Rb 代表粒度/重矿物分选，Ti/Zr 代表 Ti-bearing 与 zircon/heavy-mineral 端元差异。

## 本岩心数据证据

| metric | proxy_group | n | changepoint_m | changepoint_ci95_low_m | changepoint_ci95_high_m | overlaps_onset_envelope | effect_right_minus_left | effect_ci95_low | effect_ci95_high | status |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Si/Al | differential grain-size/silica | 149.000 | 75.125 | 68.575 | 75.525 | True | 0.043 | -0.045 | 0.095 | weak_or_uncertain_shift |
| Zr/Rb | differential grain-size/heavy-mineral | 149.000 | 69.175 | 68.875 | 69.525 | False | -0.104 | -0.137 | -0.079 | shift_outside_onset_envelope |
| Ti/Zr | differential provenance/heavy-mineral | 149.000 | 72.175 | 71.275 | 73.925 | True | 0.136 | 0.087 | 0.197 | onset_consistent_shift |

## 写作建议

discussion 可把这组结果放在 K/Rb 之后，作为机制排查：如果 Si/Al、Zr/Rb 和 Ti/Zr 没有与 K/Rb 同步的强断点，则 K/Rb 的变化不太可能只是粗粒输入、重矿物分选或物源转换造成；如果其中某一项同步增强，则要把 K/Rb 解释写成 mixed signal。

## 限制条件与参考

- Si/Al 受 Al 轻元素效应影响，也可能混合石英和生物硅。
- Zr/Rb 对重矿物和水动力分选敏感，不等同于单纯粒径。
- Ti/Zr 可提示 immobile-element 端元差异，但不能直接给出物源岩性。
- 参考：Croudace & Rothwell (2015); Gebregiorgis et al. (2020); Young & Nesbitt (1998); Wu et al. (2020)。
- 图件：`figs/differential_diagnosis.pdf`。
