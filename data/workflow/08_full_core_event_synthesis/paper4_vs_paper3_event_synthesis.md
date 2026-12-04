# QMG full-core event-depth synthesis

目的：把目前已经用过的 proxy 滑动突变、PELT 变点、有序聚类/CONISS、Bayesian local changepoint、RQA/EWS 和 pyunicorn RQA 放在同一张证据表里，判断除 PETM 外还有哪些深度位置值得进一步写成独立故事。

注意：这里的深度窗是统计证据聚集窗，不等同于精确地层界线；后续写机制时仍需要岩相、同位素、磁化率和区域年代框架共同约束。

方法说明：PELT_meanvar_MBIC 在本记录中过度分割，容易把整条 6.45-125 m 曲线串成一个连续事件，因此 consensus 打分只使用 PELT_mean_MBIC；meanvar 结果保留为“噪声/方差敏感诊断”，不作为独立深度定位证据。

## 用于 Paper 决策的主要深度窗

| depth window (m) | median (m) | strength | anchor/all methods | interpretation | paper role |
|---|---:|---|---:|---|---|
| 45.45-47.45 | 45.500 | strong | 3/5 | PETM 之后的中上部岩心边界，反映从恢复段向更年轻碳酸盐富集背景的转换。 | Paper1/SI 可作为全岩心背景；若结合区域层序或同位素约束，可并入 Paper4 论证。 |
| 53.65-53.70 | 53.700 | strong | 3/6 | 磁化率和若干 proxy 的局部异常，可能是短期沉积/成岩扰动或物源脉冲。 | 暂不单独成文；适合 Paper1/SI 作为后 PETM 次级扰动。 |
| 71.45-72.70 | 72.550 | very strong | 5/7 | PETM/CIE onset 主边界，碳酸盐-陆源体系的最大同步重组。 | Paper1 主线；Paper3 可作为 PETM 对比端元。 |
| 103.60-106.15 | 104.950 | very strong | 4/7 | 老地层段的强边界，碳酸盐/陆源和 K-Ca-Sr 体系同步改变。 | 有 Paper4 潜力，但需要年代/层序或岩相证据把机制讲清楚。 |
| 113.85-114.95 | 114.750 | strong | 3/6 | 下部岩心的方差/RQA 与有序聚类边界，可能代表较老背景中的环境或岩相转换。 | Paper4 候选核心之一；当前更像独立问题而不是 Paper3 的 ETM2 对比。 |
| 116.65-116.65 | 116.650 | weak | 1/3 | 下部岩心的方差/RQA 与有序聚类边界，可能代表较老背景中的环境或岩相转换。 | Paper4 候选核心之一；当前更像独立问题而不是 Paper3 的 ETM2 对比。 |
| 117.75-119.80 | 118.350 | weak | 1/3 | 下部岩心的方差/RQA 与有序聚类边界，可能代表较老背景中的环境或岩相转换。 | Paper4 候选核心之一；当前更像独立问题而不是 Paper3 的 ETM2 对比。 |
| 120.75-121.15 | 121.050 | moderate | 2/3 | 最老端粒度/物源相关 proxy 的强变化，局部性强，需警惕边界效应和样品覆盖。 | Paper4 可作为下部背景段的一部分，不宜单独主张全球事件。 |

## Paper3 / Paper4 判断

- Paper3 已经是 PETM vs ETM2，对 10-35 m 这类年轻端事件最自然的归宿是 Paper3，前提是 ETM2 或其它年轻事件的同位素/年代锚点能立住。
- Paper4 不应该只是“把剩下的变化再讲一遍”。它只有在 45-55 m、105 m、115-121 m 这些非 PETM 窗口能被组织成一个独立问题时才值得单独写，例如“PETM 之后浅海碳酸盐-陆源系统的长期恢复与多阶段重组”，或“Qimugen 全岩心环境状态转换记录”。
- 就当前证据强度看，105 m 与 115-121 m 是 Paper4 的真正候选核心；45-55 m 是连接 post-PETM 恢复和年轻碳酸盐富集背景的辅助节点；10-35 m 更像 Paper3 的比较材料。
- 因此建议：先把 Paper4 当作候选项目保留，但不要立刻从 Paper3 拆出。下一步优先给 105 m 和 115-121 m 补年代/岩相/薄片或区域文献锚点；如果能讲出非 PETM 的独立机制，就单独 Paper4；如果只能作为 ETM2/PETM 对照背景，就并入 Paper3 或 SI。

## 全部 consensus event windows

| event | depth window (m) | median (m) | score | anchor methods | all methods | variables | strength | confidence |
|---:|---|---:|---:|---:|---:|---:|---|---|
| 1 | 6.55-6.55 | 6.550 | 1.80 | 1 | 2 | 2 | weak | low |
| 2 | 10.80-11.25 | 11.050 | 13.90 | 2 | 5 | 8 | moderate | low |
| 3 | 19.10-19.10 | 19.100 | 2.80 | 1 | 2 | 3 | weak | low-moderate |
| 4 | 24.30-24.30 | 24.300 | 2.70 | 1 | 3 | 3 | weak | low-moderate |
| 5 | 27.70-27.70 | 27.700 | 3.50 | 1 | 4 | 3 | weak | low-moderate |
| 6 | 41.70-41.70 | 41.700 | 15.00 | 1 | 4 | 7 | weak | low-moderate |
| 7 | 45.45-47.45 | 45.500 | 23.60 | 3 | 5 | 15 | strong | moderate-high |
| 8 | 53.65-53.70 | 53.700 | 21.20 | 3 | 6 | 10 | strong | moderate |
| 9 | 71.45-72.70 | 72.550 | 46.10 | 5 | 7 | 24 | very strong | very high |
| 10 | 73.70-73.70 | 73.700 | 5.20 | 1 | 2 | 5 | weak | low-moderate |
| 11 | 74.65-74.65 | 74.650 | 2.40 | 1 | 2 | 2 | weak | low-moderate |
| 12 | 77.25-77.25 | 77.250 | 3.20 | 1 | 2 | 3 | weak | low-moderate |
| 13 | 90.15-90.15 | 90.150 | 8.50 | 1 | 4 | 6 | weak | low-moderate |
| 14 | 93.10-93.10 | 93.100 | 3.60 | 1 | 3 | 3 | weak | low |
| 15 | 94.40-94.45 | 94.425 | 6.20 | 2 | 4 | 5 | moderate | low |
| 16 | 99.15-99.80 | 99.700 | 20.40 | 2 | 5 | 9 | moderate | low-moderate |
| 17 | 101.25-101.25 | 101.250 | 11.90 | 1 | 4 | 6 | weak | low-moderate |
| 18 | 103.60-106.15 | 104.950 | 51.40 | 4 | 7 | 24 | very strong | high |
| 19 | 111.55-112.05 | 111.800 | 11.70 | 1 | 4 | 5 | weak | low-moderate |
| 20 | 113.85-114.95 | 114.750 | 30.50 | 3 | 6 | 17 | strong | moderate-high |
| 21 | 116.65-116.65 | 116.650 | 7.60 | 1 | 3 | 7 | weak | moderate-high |
| 22 | 117.75-119.80 | 118.350 | 28.10 | 1 | 3 | 11 | weak | moderate-high |
| 23 | 120.75-121.15 | 121.050 | 10.60 | 2 | 3 | 10 | moderate | moderate |
| 24 | 123.50-123.50 | 123.500 | 3.80 | 1 | 2 | 3 | weak | moderate |

## 方法覆盖

| method family | n |
|---|---:|
| Bayesian local changepoint | 4 |
| EWS window-sensitivity top | 672 |
| Ordered clustering: custom | 34 |
| Ordered clustering: rioja CONISS | 32 |
| PELT mean changepoint | 32 |
| Proxy sliding-jump | 52 |
| RQA/EWS top windows | 118 |
| pyunicorn RQA top windows | 63 |

## 输出文件

- `event_method_evidence_long.csv`: 每条方法证据的原始深度、proxy/series、metric 和来源文件。
- `full_core_event_consensus.csv`: 聚合后的 consensus 深度窗与 paper 取舍建议。
- `figs/full_core_event_evidence_rug.png`: 所有方法证据的深度 rug 图。
