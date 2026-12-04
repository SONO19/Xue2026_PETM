# XRF Ratio Proxy 与参考文献溯源矩阵

解释框架：Qimugen PETM 浅海碳酸盐-陆源碎屑混合体系。

计算说明：ratio 均按 `ln(元素1/元素2)` 计算；XRF counts 不直接作为浓度解释。 数据证据来自 QC 后 XRF 表，按 5 cm bin 中位数、robust z-score 和 0.25 m rolling median 计算；72 m 响应使用 `median(z+0.5 到 z+1.5 m) - median(z-1.5 到 z-0.5 m)`。

## Proxy Matrix

| ratio | proxy_group | role | QMG_data_status | risk | references |
| --- | --- | --- | --- | --- | --- |
| Ti/Al | 碳酸盐-陆源稀释 | 主线/敏感性 | QMG 5 cm 数据：72 m 平滑 z-jump = 1.20，全深度 percentile = 97.3，rank = 54，PETM ln-range = 1.03，raw missing = 0.0%；数据表现为强。 70.5-71.5 到 72.5-73.5 m 的 ln-ratio 中位数变化 = 0.38。 | 中：Al 受 XRF 轻元素吸收、含水量和表面状态影响，适合作为敏感性而非唯一主轴。 | R1; R3; R5 |
| Ti/Ca | 碳酸盐-陆源稀释 | 主线 | QMG 5 cm 数据：72 m 平滑 z-jump = 1.77，全深度 percentile = 100.0，rank = 1，PETM ln-range = 4.58，raw missing = 0.0%；数据表现为强。 70.5-71.5 到 72.5-73.5 m 的 ln-ratio 中位数变化 = 2.33。 | 中：同时受 Ca 碳酸盐端元和 Ti 陆源端元控制，需要与 Ca/Ti、PC1 和岩性共同解释。 | R3; R4; R6 |
| Fe/Ca | 碳酸盐-陆源稀释 | 主线 | QMG 5 cm 数据：72 m 平滑 z-jump = 1.55，全深度 percentile = 100.0，rank = 1，PETM ln-range = 4.48，raw missing = 0.0%；数据表现为强。 70.5-71.5 到 72.5-73.5 m 的 ln-ratio 中位数变化 = 2.35。 | 中-高：Fe 也参与氧化还原和成岩迁移，需与 Mn/Fe、S/Fe 分开解释。 | R3; R4; R6 |
| K/Ca | 碳酸盐-陆源稀释 | 主线 | QMG 5 cm 数据：72 m 平滑 z-jump = 1.54，全深度 percentile = 99.8，rank = 6，PETM ln-range = 3.79，raw missing = 0.0%；数据表现为强。 70.5-71.5 到 72.5-73.5 m 的 ln-ratio 中位数变化 = 1.81。 | 中：K 受黏土矿物和长石端元共同控制，不能直接等同单一风化强度。 | R3; R4; R6 |
| Ca/Ti | 碳酸盐-陆源稀释 | 主线反向指标 | QMG 5 cm 数据：72 m 平滑 z-jump = -1.77，全深度 percentile = 100.0，rank = 1，PETM ln-range = 4.58，raw missing = 0.0%；数据表现为强。 70.5-71.5 到 72.5-73.5 m 的 ln-ratio 中位数变化 = -2.33。 | 中：是 Ti/Ca 的反向表达，避免与 Ti/Ca 同时当作独立证据。 | R3; R4 |
| Ca/Fe | 碳酸盐-陆源稀释 | 主线反向指标 | QMG 5 cm 数据：72 m 平滑 z-jump = -1.55，全深度 percentile = 100.0，rank = 1，PETM ln-range = 4.48，raw missing = 0.0%；数据表现为强。 70.5-71.5 到 72.5-73.5 m 的 ln-ratio 中位数变化 = -2.35。 | 中-高：Fe 可受氧化还原和成岩影响，需与 Fe/Ca、Mn/Fe 共同判读。 | R3; R4 |
| Rb/Sr | 风化/陆源输入 | 支撑 | QMG 5 cm 数据：72 m 平滑 z-jump = 1.15，全深度 percentile = 98.9，rank = 27，PETM ln-range = 2.44，raw missing = 0.0%；数据表现为强。 70.5-71.5 到 72.5-73.5 m 的 ln-ratio 中位数变化 = 1.06。 | 中-高：Sr 可进入碳酸盐和蒸发盐/盐度相关相，不能单独等同风化强度。 | R7 |
| Sr/Ba | 盐度/水体开放性 | 支撑/谨慎解释 | QMG 5 cm 数据：72 m 平滑 z-jump = -1.07，全深度 percentile = 97.9，rank = 52，PETM ln-range = 4.24，raw missing = 5.3%；数据表现为强。 70.5-71.5 到 72.5-73.5 m 的 ln-ratio 中位数变化 = -1.36。 | 高：强烈受碳酸盐 Sr、Ba 相、粒度和成岩影响，必须与 Ca、Ba/Al、粒度 proxy 交叉验证。 | R8; R9 |
| Ba/Sr | 盐度/水体开放性 | 支撑/谨慎解释 | QMG 5 cm 数据：72 m 平滑 z-jump = 1.07，全深度 percentile = 97.9，rank = 52，PETM ln-range = 4.24，raw missing = 5.3%；数据表现为强。 70.5-71.5 到 72.5-73.5 m 的 ln-ratio 中位数变化 = 1.36。 | 高：不可直接等同低盐度；需排除 Ba 生产力、粒度和成岩保存效应。 | R8; R9 |
| K/Ti | 岩性/物源校验 | 岩性背景 | QMG 5 cm 数据：72 m 平滑 z-jump = -2.14，全深度 percentile = 98.6，rank = 26，PETM ln-range = 1.08，raw missing = 0.0%；数据表现为强。 70.5-71.5 到 72.5-73.5 m 的 ln-ratio 中位数变化 = -0.56。 | 中：受矿物组成和物源控制，适合说明岩性背景而不是独立环境驱动。 | R6 |
| Si/Ti | 岩性/物源校验 | 岩性背景 | QMG 5 cm 数据：72 m 平滑 z-jump = -1.21，全深度 percentile = 97.8，rank = 54，PETM ln-range = 0.83，raw missing = 0.0%；数据表现为强。 70.5-71.5 到 72.5-73.5 m 的 ln-ratio 中位数变化 = -0.39。 | 中：Si 可能来自石英、黏土或生物硅，需结合 Zr/Rb、K/Ti 判断。 | R2; R4 |
| Zr/Rb | 粒度/分选校验 | 粒度校验 | QMG 5 cm 数据：72 m 平滑 z-jump = -0.12，全深度 percentile = 25.7，rank = 1789，PETM ln-range = 0.42，raw missing = 0.0%；数据表现为弱/背景型。 70.5-71.5 到 72.5-73.5 m 的 ln-ratio 中位数变化 = -0.03。 | 中：Zr 也受物源和重矿物输入影响，不宜只解释为粒度。 | R4; R10 |
| Zr/Ti | 粒度/分选校验 | 粒度校验 | QMG 5 cm 数据：72 m 平滑 z-jump = -0.98，全深度 percentile = 91.0，rank = 218，PETM ln-range = 1.00，raw missing = 0.0%；数据表现为中等。 70.5-71.5 到 72.5-73.5 m 的 ln-ratio 中位数变化 = -0.17。 | 中：更像物源/分选背景指标，不能单独解释环境事件。 | R4; R10 |
| Mn/Fe | 氧化还原/成岩 | 重要诊断 proxy | QMG 5 cm 数据：72 m 平滑 z-jump = -1.91，全深度 percentile = 99.9，rank = 2，PETM ln-range = 1.88，raw missing = 0.0%；数据表现为强。 70.5-71.5 到 72.5-73.5 m 的 ln-ratio 中位数变化 = -1.13。 | 高：Mn 和 Fe 都可成岩迁移，必须结合岩性、S/Fe 和 Fe/Ca 判断。 | R11; R12 |
| V/Cr | 氧化还原/成岩 | SI/交叉验证 | QMG 5 cm 数据：72 m 平滑 z-jump = 1.40，全深度 percentile = 93.5，rank = 157，PETM ln-range = 0.89，raw missing = 0.0%；数据表现为中等。 70.5-71.5 到 72.5-73.5 m 的 ln-ratio 中位数变化 = 0.32。 | 高：V、Cr counts 与碎屑输入、粒度和检测噪声耦合，适合辅助而非主结论。 | R13 |
| Cu/Ca | Cu-微量金属诊断 | Cu 重点候选 | QMG 5 cm 数据：72 m 平滑 z-jump = 1.65，全深度 percentile = 99.9，rank = 2，PETM ln-range = 4.39，raw missing = 0.0%；数据表现为强。 70.5-71.5 到 72.5-73.5 m 的 ln-ratio 中位数变化 = 2.04。 | 高：必须与 Cu/Al、Cu/Ti、Cu/Fe 同步性一起判断 Cu 是否独立富集。 | R13; R14 |
| Cu/Sr | Cu-微量金属诊断 | Cu 重点候选 | QMG 5 cm 数据：72 m 平滑 z-jump = 1.40，全深度 percentile = 99.4，rank = 16，PETM ln-range = 2.42，raw missing = 0.0%；数据表现为强。 70.5-71.5 到 72.5-73.5 m 的 ln-ratio 中位数变化 = 0.92。 | 高：受 Sr 碳酸盐/盐度相影响，需与 Cu/Al、Cu/Ti、Sr/Ba 共同判断。 | R13; R14 |
| Cu/Fe | Cu-微量金属诊断 | Cu 机制判别 | QMG 5 cm 数据：72 m 平滑 z-jump = -1.02，全深度 percentile = 97.9，rank = 52，PETM ln-range = 0.58，raw missing = 0.0%；数据表现为强。 70.5-71.5 到 72.5-73.5 m 的 ln-ratio 中位数变化 = -0.23。 | 高：Fe 本身有氧化还原/成岩敏感性，不能单独作为 Cu 校正端元。 | R13; R14 |
| Cu/Ti | Cu-微量金属诊断 | Cu 机制判别 | QMG 5 cm 数据：72 m 平滑 z-jump = -1.40，全深度 percentile = 96.8，rank = 78，PETM ln-range = 0.84，raw missing = 0.0%；数据表现为强。 70.5-71.5 到 72.5-73.5 m 的 ln-ratio 中位数变化 = -0.21。 | 高：Cu counts 在 QC 中自相关偏低，适合机制判别而非主轴。 | R13; R14 |
| Cu/Al | Cu-微量金属诊断 | Cu 机制判别 | QMG 5 cm 数据：72 m 平滑 z-jump = 0.82，全深度 percentile = 85.9，rank = 343，PETM ln-range = 1.29，raw missing = 0.0%；数据表现为中等。 70.5-71.5 到 72.5-73.5 m 的 ln-ratio 中位数变化 = 0.17。 | 高：Al 轻元素效应和 Cu 噪声共同增加不确定性。 | R13; R14 |
| Cu/Ni | Cu-微量金属诊断 | SI/探索项 | QMG 5 cm 数据：72 m 平滑 z-jump = 0.31，全深度 percentile = 47.5，rank = 1273，PETM ln-range = 1.40，raw missing = 0.0%；数据表现为弱/背景型。 70.5-71.5 到 72.5-73.5 m 的 ln-ratio 中位数变化 = 0.09。 | 高：本岩心 72 m 响应不应预设为强，且 Cu/Ni 不宜单独支撑主结论。 | R13; R14 |
| Cu/Zn | Cu-微量金属诊断 | SI/探索项 | QMG 5 cm 数据：72 m 平滑 z-jump = -0.46，全深度 percentile = 69.4，rank = 743，PETM ln-range = 1.51，raw missing = 0.0%；数据表现为弱/背景型。 70.5-71.5 到 72.5-73.5 m 的 ln-ratio 中位数变化 = -0.05。 | 很高：Zn 在 QC 中全段自相关较低，建议只作为探索项。 | R13; R14 |
| Ba/Al | 生产力/非陆源 Ba | SI，需排除陆源和成岩 | QMG 5 cm 数据：72 m 平滑 z-jump = 0.66，全深度 percentile = 86.6，rank = 320，PETM ln-range = 3.24，raw missing = 5.3%；数据表现为中等。 70.5-71.5 到 72.5-73.5 m 的 ln-ratio 中位数变化 = 0.55。 | 高：Ba 有低 counts/零值风险，且保存受硫酸盐还原和成岩控制。 | R15; R16 |
| Ba/Ti | 生产力/非陆源 Ba | SI，需排除陆源和成岩 | QMG 5 cm 数据：72 m 平滑 z-jump = 0.57，全深度 percentile = 73.2，rank = 638，PETM ln-range = 2.28，raw missing = 5.3%；数据表现为弱/背景型。 70.5-71.5 到 72.5-73.5 m 的 ln-ratio 中位数变化 = 0.23。 | 高：与 Ba/Al 同样有 Ba 保存和低 counts 风险。 | R15; R16 |
| S/Fe | 硫化/黄铁矿化 | SI，不能单独代表底水缺氧 | QMG 5 cm 数据：72 m 平滑 z-jump = -1.31，全深度 percentile = 87.8，rank = 291，PETM ln-range = 3.51，raw missing = 0.5%；数据表现为中等。 70.5-71.5 到 72.5-73.5 m 的 ln-ratio 中位数变化 = -0.47。 | 很高：S counts 全段有零值风险，S/Fe 只能作为诊断，不能单独代表底水缺氧。 | R17 |

## Discussion 组织建议

1. 先写碳酸盐-陆源稀释：`Ti/Ca`, `Fe/Ca`, `K/Ca` 与 `Ca/Ti`, `Ca/Fe` 的反向关系；`Ti/Al` 作为敏感性。
2. 再写粒度/物源校验：`K/Ti`, `Si/Ti`, `Zr/Rb`, `Zr/Ti` 用于排查主信号是否由粒度或重矿物端元造成。
3. 最后写盐度、氧化还原和微量金属诊断：`Sr/Ba`, `Ba/Sr`, `Mn/Fe`, `V/Cr`, `S/Fe`, `Ba/Al`, `Ba/Ti` 和 Cu ratios 只在交叉验证后给出机制解释。

Cu 诊断：Cu/Ca z-jump=1.65; Cu/Sr z-jump=1.40; Cu/Fe z-jump=-1.02; Cu/Ti z-jump=-1.40; Cu/Al z-jump=0.82。Cu/Ca、Cu/Sr 增强，但 Cu/Fe、Cu/Ti、Cu/Al 不完全同步；更稳妥的写法是 Cu 相对碳酸盐/Sr 增强，独立有机质或还原保存意义需保留条件句。

## 可直接改写的句子

- **Ti/Al**：Ti/Al 用于约束：陆源碎屑输入、物源端元；Al 可作为硅铝碎屑归一化端元；解释时采用 log-ratio 框架并结合本岩心 72 m 响应（R1; R3; R5）。本岩心该指标的数据等级为：强。
- **Ti/Ca**：Ti/Ca 用于约束：陆源碎屑输入增强或碳酸盐相对稀释；解释时采用 log-ratio 框架并结合本岩心 72 m 响应（R3; R4; R6）。本岩心该指标的数据等级为：强。
- **Fe/Ca**：Fe/Ca 用于约束：陆源输入、Fe-bearing 碎屑或 Fe 相相对碳酸盐增强；解释时采用 log-ratio 框架并结合本岩心 72 m 响应（R3; R4; R6）。本岩心该指标的数据等级为：强。
- **K/Ca**：K/Ca 用于约束：K-bearing 黏土/长石输入相对碳酸盐增强；解释时采用 log-ratio 框架并结合本岩心 72 m 响应（R3; R4; R6）。本岩心该指标的数据等级为：强。
- **Ca/Ti**：Ca/Ti 用于约束：碳酸盐相对富集，或陆源 Ti-bearing 碎屑减弱；解释时采用 log-ratio 框架并结合本岩心 72 m 响应（R3; R4）。本岩心该指标的数据等级为：强。
- **Ca/Fe**：Ca/Fe 用于约束：碳酸盐相对富集，或 Fe-bearing 陆源/成岩相减弱；解释时采用 log-ratio 框架并结合本岩心 72 m 响应（R3; R4）。本岩心该指标的数据等级为：强。
- **Rb/Sr**：Rb/Sr 用于约束：风化强度、陆源黏土/碎屑输入以及 Sr 碳酸盐效应的混合信号；解释时采用 log-ratio 框架并结合本岩心 72 m 响应（R7）。本岩心该指标的数据等级为：强。
- **Sr/Ba**：Sr/Ba 可作为盐度/水体开放性候选指标，但在浅海碳酸盐体系中必须排除碳酸盐 Sr、Ba 相、粒度和成岩影响（R8; R9）。本岩心该指标的数据等级为：强。
- **Ba/Sr**：Ba/Sr 可作为盐度/水体开放性候选指标，但在浅海碳酸盐体系中必须排除碳酸盐 Sr、Ba 相、粒度和成岩影响（R8; R9）。本岩心该指标的数据等级为：强。
- **K/Ti**：K/Ti 用于约束：K-bearing 黏土/长石比例、物源或风化差异；解释时采用 log-ratio 框架并结合本岩心 72 m 响应（R6）。本岩心该指标的数据等级为：强。
- **Si/Ti**：Si/Ti 用于约束：石英/硅质组分相对 Ti-bearing 陆源端元变化；解释时采用 log-ratio 框架并结合本岩心 72 m 响应（R2; R4）。本岩心该指标的数据等级为：强。
- **Zr/Rb**：Zr/Rb 用于约束：粒度、分选或重矿物输入；用于排查主 proxy 是否只是粒度效应；解释时采用 log-ratio 框架并结合本岩心 72 m 响应（R4; R10）。本岩心该指标的数据等级为：弱/背景型。
- **Zr/Ti**：Zr/Ti 用于约束：Zr-bearing 重矿物相相对 Ti-bearing 碎屑端元变化；解释时采用 log-ratio 框架并结合本岩心 72 m 响应（R4; R10）。本岩心该指标的数据等级为：中等。
- **Mn/Fe**：Mn/Fe 可用于讨论氧化还原或成岩响应，但不能单独代表底水缺氧；本文将其与碳酸盐-陆源 ratios 以及 V/Cr、S/Fe 等诊断指标交叉验证（R11; R12）。本岩心该指标的数据等级为：强。
- **V/Cr**：V/Cr 可用于讨论氧化还原或成岩响应，但不能单独代表底水缺氧；本文将其与碳酸盐-陆源 ratios 以及 Mn/Fe、S/Fe 等诊断指标交叉验证（R13）。本岩心该指标的数据等级为：中等。
- **Cu/Ca**：Cu/Ca 在本文中作为“Cu 重点候选”使用；Cu 组指标只有在 Cu/Ca、Cu/Sr 与 Cu/Al、Cu/Ti、Cu/Fe 共同显示同步富集时，才适合讨论 Cu 的独立有机质通量或还原保存意义（R13; R14）。本岩心该指标的数据等级为：强。
- **Cu/Sr**：Cu/Sr 在本文中作为“Cu 重点候选”使用；Cu 组指标只有在 Cu/Ca、Cu/Sr 与 Cu/Al、Cu/Ti、Cu/Fe 共同显示同步富集时，才适合讨论 Cu 的独立有机质通量或还原保存意义（R13; R14）。本岩心该指标的数据等级为：强。
- **Cu/Fe**：Cu/Fe 在本文中作为“Cu 机制判别”使用；Cu 组指标只有在 Cu/Ca、Cu/Sr 与 Cu/Al、Cu/Ti、Cu/Fe 共同显示同步富集时，才适合讨论 Cu 的独立有机质通量或还原保存意义（R13; R14）。本岩心该指标的数据等级为：强。
- **Cu/Ti**：Cu/Ti 在本文中作为“Cu 机制判别”使用；Cu 组指标只有在 Cu/Ca、Cu/Sr 与 Cu/Al、Cu/Ti、Cu/Fe 共同显示同步富集时，才适合讨论 Cu 的独立有机质通量或还原保存意义（R13; R14）。本岩心该指标的数据等级为：强。
- **Cu/Al**：Cu/Al 在本文中作为“Cu 机制判别”使用；Cu 组指标只有在 Cu/Ca、Cu/Sr 与 Cu/Al、Cu/Ti、Cu/Fe 共同显示同步富集时，才适合讨论 Cu 的独立有机质通量或还原保存意义（R13; R14）。本岩心该指标的数据等级为：中等。
- **Cu/Ni**：Cu/Ni 在本文中作为“SI/探索项”使用；Cu 组指标只有在 Cu/Ca、Cu/Sr 与 Cu/Al、Cu/Ti、Cu/Fe 共同显示同步富集时，才适合讨论 Cu 的独立有机质通量或还原保存意义（R13; R14）。本岩心该指标的数据等级为：弱/背景型。
- **Cu/Zn**：Cu/Zn 在本文中作为“SI/探索项”使用；Cu 组指标只有在 Cu/Ca、Cu/Sr 与 Cu/Al、Cu/Ti、Cu/Fe 共同显示同步富集时，才适合讨论 Cu 的独立有机质通量或还原保存意义（R13; R14）。本岩心该指标的数据等级为：弱/背景型。
- **Ba/Al**：Ba/Al 用于约束：可能的非陆源 Ba 或古生产力信号；解释时采用 log-ratio 框架并结合本岩心 72 m 响应（R15; R16）。本岩心该指标的数据等级为：中等。
- **Ba/Ti**：Ba/Ti 用于约束：Ba 相对 Ti-bearing 陆源端元增强，可作为 Ba/Al 的敏感性；解释时采用 log-ratio 框架并结合本岩心 72 m 响应（R15; R16）。本岩心该指标的数据等级为：弱/背景型。
- **S/Fe**：S/Fe 可用于讨论氧化还原或成岩响应，但不能单独代表底水缺氧；本文将其与碳酸盐-陆源 ratios 以及 Mn/Fe、V/Cr 等诊断指标交叉验证（R17）。本岩心该指标的数据等级为：中等。

## Reference Library

| reference_id | citation | topic | url |
| --- | --- | --- | --- |
| R1 | Weltje & Tjallingii, 2008 | XRF counts 与 log-ratio 方法基础 | https://www.sciencedirect.com/science/article/pii/S0012821X08004974 |
| R2 | Croudace & Rothwell, 2015 | XRF core scanning proxy 总论 | https://link.springer.com/book/10.1007/978-94-017-9849-5 |
| R3 | Hennekam & de Lange, 2012 | 湿沉积物 XRF 质量控制、Ca/Ti、Ca/K 稳定性 | https://dspace.library.uu.nl/handle/1874/282967 |
| R4 | Gebregiorgis et al., 2020 | Ti/Ca、Fe/Ca、Zr/Rb 在海洋岩心中的解释与风险 | https://doi.pangaea.de/10.1594/PANGAEA.910533 |
| R5 | Young & Nesbitt, 1998 | Ti/Al 物源与风化稳定性 | https://eurekamag.com/research/018/421/018421404.php |
| R6 | Wei et al., 2003 | K/Ti、Al/Ti、Ti 作为陆源端元 | https://cir.nii.ac.jp/crid/1390001204549324416?lang=en |
| R7 | Xu et al., 2010 | Rb/Sr 风化/陆源输入解释及湖盆差异 | https://geochemicaltransactions.biomedcentral.com/articles/10.1186/1467-4866-11-3 |
| R8 | Wei & Algeo, 2020 | Sr/Ba 古盐度理论与限制 | https://www.sciencedirect.com/science/article/pii/S0016703719303837 |
| R9 | Wang et al., 2021 | Sr/Ba 对盐度响应的实验/三角洲验证 | https://www.sciencedirect.com/science/article/pii/S0009254120304629 |
| R10 | Wu et al., 2020 | Zr/Rb 粒度 proxy | https://discovery.ucl.ac.uk/id/eprint/10113285/ |
| R11 | Naeher et al., 2013 | Mn/Fe 底水含氧/氧化还原 proxy | https://www.sciencedirect.com/science/article/pii/S0009254113002635 |
| R12 | Makri et al., 2021 | Mn/Fe 解释风险与 Fe-Mn 分相 | https://www.sciencedirect.com/science/article/pii/S0048969720369497 |
| R13 | Tribovillard et al., 2006 | V、Cr、Ni、Cu、Zn 等微量金属氧化还原/生产力综述 | https://www.sciencedirect.com/science/article/pii/S000925410600132X |
| R14 | Tribovillard, 2021 | Cu、Ni 作为古生产力 proxy 的再评估 | https://www.bsgf.fr/articles/bsgf/full_html/2021/01/bsgf200047/bsgf200047.html |
| R15 | Dymond et al., 1992 | Ba 古生产力 proxy | https://cir.nii.ac.jp/crid/1364233268248239488 |
| R16 | McManus et al., 1998 | Ba 保存/成岩风险 | https://www.sciencedirect.com/science/article/pii/S0016703798002488 |
| R17 | Roychoudhury et al., 2003 | S-Fe 黄铁矿化/氧化还原 proxy 风险 | https://www.sciencedirect.com/science/article/abs/pii/S0272771403000581 |
