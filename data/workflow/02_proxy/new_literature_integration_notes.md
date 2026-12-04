# 新增三篇文献调研整合记录

## 输入文件

- `[local-user]/Desktop/PETM_Clay_Mineralogy_and_K_Decoupling.docx`
- `[local-user]/Desktop/PETM_Shelf_XRF_Case_Library_Analysis.docx`
- `[local-user]/Desktop/Trace_Metal_Proxy_Research_Deep_Dive.pdf`

## 已落实到 workflow 的改动

1. 新增本地文献提取脚本：`scripts/extract_literature_review_inputs.py`。
2. 新增/更新 5 cm proxy 序列中的 clay-weathering diagnostics：
   - `K/Rb`
   - `K/Ti`
   - `K/Al`
   - `K/nonK_detrital = ln(K / (Si+Ti+Fe+Rb+Zr))`
   - `Ti/Zr`
3. 新增 20 元素 redox follow-up：
   - `V/Cr`
   - `S/Fe`
4. 新增 K 解耦相关性检验：
   - `outputs/paper1_workflow/02_proxy/literature_integrated_k_decoupling_summary.csv`
5. 新增 K 解耦诊断图：
   - `outputs/paper1_workflow/07_figures/fig_literature_integrated_k_decoupling.png`

## 关键结论

- `K/Rb` 在 72 m 附近为强负异常：支持 K-bearing phases 被选择性破坏或黏土矿物组合转变。
- `K/nonK_detrital` 是目前最强的 K 解耦数据证据：72 m z-jump = -1.67，full-depth percentile = 99.8%，rank = 1。
- PETM 窗口内，K 与非 K 陆源元素的中位 Spearman 相关系数降至 0.59；但非 K 陆源元素之间仍保持高相关，中位值 0.92。
- 这支持一个保守但很有力的解释：QMG 的 PETM 转换不是单纯物源或粒度变化，而是叠加了 K-bearing minerals 的选择性变化。
- 但正文中仍应写成 XRF-based working hypothesis；不能直接宣称 kaolinite pulse，除非后续 XRD 或黏土矿物数据支撑。

## Discussion 建议

正文主线仍保持：

1. `Ca/Ti`：碳酸盐减少/陆源相对增强。
2. `Rb/Sr`：风化-陆源输入与 Sr 碳酸盐端元混合信号。
3. `K/Rb` + `K/nonK_detrital`：K-bearing phases 选择性变化，作为 clay-weathering 子段。
4. `(Ni+Cu)/Ti` + `Ni_EF_Ti` + `Cu_EF_Ti`：生产力/有机质通量的谨慎诊断。
5. `Mn/Fe`, `V/Cr`, `S/Fe`, `Sr/Ba`, `Ba/Ti`：20 元素 follow-up，不压到 10 元素主图里。
