# Literature-integrated QMG XRF Proxy Framework

## 我读完新增文献调研后的执行判断

- 主线从“泛扩展 ratio 库”收束为 **10 元素主框架**：`PC1_CLR + MS + Ca/Ti + Rb/Sr + Ni/Cu productivity`。
- 新增 clay/K-decoupling 调研要求把 `K/Rb`, `K/Ti`, `K/Al`, `K/nonK_detrital` 单列为 clay-weathering diagnostic；其中 `K/Rb` 优先级最高。
- 新增 shelf case library 强化了 QMG 的定位：连续浅海-陆源混合记录、3 mm XRF、高沉积速率和连续碳酸盐同位素，是 Eastern Tethys gap-filling 记录，而不是简单复刻 New Jersey 或 Dababiya。
- 新增 trace-metal deep dive 强化了 EF 规则：Ni/Cu 可以讲 productivity / organic-carbon flux，但必须受 EF>3、Ti normalizer sanity 和 redox proxies 约束。
- `Ti` 是 10 元素框架的核心 normalizer，但需要报告 Ti raw sanity check；如果 Ti 自身强烈跃迁，所有 Ti 分母 ratio 都要保守解释。
- `Ni` 和 `Cu` 是这套 10 元素数据的真正增量：它们可以把 narrative 从“碳酸盐/陆源二元变化”推进到“可能的 productivity / organic-carbon flux 响应”，但必须通过 EF 和 Ti-normalized tests 约束。
- `Mn/Fe`, `V/Cr`, `S/Fe`, `Sr/Ba`, `Ba/Ti` 很有价值，但它们属于 **20 元素 follow-up**，不应混入 10 元素主图，避免框架变散。

## 关键数据结果

- `K/Rb`: 72 m z-jump=-1.08, full-depth percentile=98.6%, rank=33, PETM range=1.05, data class=强. 进入 SI clay/weathering diagnostic；用于支撑 K 解耦，但正文保守写成 XRF-based working hypothesis。
- `K/nonK_detrital`: 72 m z-jump=-1.67, full-depth percentile=99.8%, rank=1, PETM range=0.86, data class=强. 进入 SI clay/weathering diagnostic；用于支撑 K 解耦，但正文保守写成 XRF-based working hypothesis。
- `(Ni+Cu)/Ti`: 72 m z-jump=-1.05, full-depth percentile=95.2%, rank=117, PETM range=0.80, data class=强.
- `Ni-EF`: PETM max EF = 2.78; EF>3 = False。
- `Cu-EF`: PETM max EF = 2.15; EF>3 = False。
- EF baseline sensitivity：77-80 m background 与 73-77 m POE baseline 下，Ni、Cu、Ni+Cu 和 Ba 的 PETM max EF 都未超过 3；因此正文应写 relative enhancement / relative suppression，而不是 detectable authigenic enrichment。
- `Ti raw sanity`: 72 m z-jump=1.28, full-depth percentile=99.9%, rank=4, PETM range=10451.00, data class=强. 必须在方法和 discussion 中说明 Ti 分母不是完全惰性；用 detrital_sum 作交叉验证。
- `Zr/Rb 粒度校验`: 72 m z-jump=-0.10, full-depth percentile=22.1%, rank=1884, PETM range=0.44, data class=弱/背景型. 因 72 m 响应弱，它更适合说明主跃迁不是简单粗粒化事件。

## 主图建议

| proxy | formula | story_role | data_evidence_sentence | recommendation | references |
| --- | --- | --- | --- | --- | --- |
| PC1_CLR | planned10 CLR-PCA PC1 | 10 元素复合 headline proxy | 72 m z-jump=1.44, full-depth percentile=100.0%, rank=1, PETM range=8.70, data class=强. | 进入主图/主叙事。 | Aitchison1986; Weltje2008 |
| MS_scan_z | scanning magnetic susceptibility z-score | 独立物理参数，与 XRF 化学 proxy 交叉验证 | 72 m z-jump=1.02, full-depth percentile=92.4%, rank=184, PETM range=4.13, data class=中等. | 进入主图/主叙事。 | Croudace2015 |
| Ca/Ti | ln(Ca/Ti) | 碳酸盐 vs 陆源碎屑二元核心指标 | 72 m z-jump=-1.76, full-depth percentile=100.0%, rank=1, PETM range=4.57, data class=强. | 进入主图/主叙事。 | Calvert2007; Croudace2015; Hennekam2012; John2008; Bornemann2014 |
| Rb/Sr | ln(Rb/Sr) | 以陆源端为参考的化学风化/黏土-碳酸盐混合信号 | 72 m z-jump=1.17, full-depth percentile=99.2%, rank=20, PETM range=2.46, data class=强. | 进入主图/主叙事。 | Chen1999; Jin2006 |
| NiCu/Ti | ln((Ni+Cu)/Ti) | Ni/Cu organic-carbon flux 或 productivity 组合信号 | 72 m z-jump=-1.05, full-depth percentile=95.2%, rank=117, PETM range=0.80, data class=强. | 进入主图/主叙事。 | Tribovillard2006; AlgeoTribovillard2009; Tribovillard2021 |

## SI / Robustness 建议

| proxy | formula | story_role | data_evidence_sentence | recommendation | references |
| --- | --- | --- | --- | --- | --- |
| K/Rb | ln(K/Rb) | K 解耦与 K-bearing phases 破坏的关键判别指标 | 72 m z-jump=-1.08, full-depth percentile=98.6%, rank=33, PETM range=1.05, data class=强. | 进入 SI clay/weathering diagnostic；用于支撑 K 解耦，但正文保守写成 XRF-based working hypothesis。 | ClayMineralsPETM2020; SelfTrail2012_2017 |
| K/Ti | ln(K/Ti) | K-bearing clay/feldspar 相对 Ti-bearing detrital baseline | 72 m z-jump=-2.12, full-depth percentile=99.2%, rank=19, PETM range=1.06, data class=强. | 进入 SI clay/weathering diagnostic；用于支撑 K 解耦，但正文保守写成 XRF-based working hypothesis。 | Bahr2008; ClayMineralsPETM2020; Gebregiorgis2020 |
| K/Al | ln(K/Al) | K-bearing phases 相对 aluminosilicate/clay background | 72 m z-jump=-1.71, full-depth percentile=94.8%, rank=126, PETM range=0.40, data class=中等. | 进入 SI clay/weathering diagnostic；用于支撑 K 解耦，但正文保守写成 XRF-based working hypothesis。 | ClayMineralsPETM2020; Hennekam2012 |
| K/nonK_detrital | ln(K / (Si+Ti+Fe+Rb+Zr)) | K 相对非 K 陆源端元的直接 decoupling 指标 | 72 m z-jump=-1.67, full-depth percentile=99.8%, rank=1, PETM range=0.86, data class=强. | 进入 SI clay/weathering diagnostic；用于支撑 K 解耦，但正文保守写成 XRF-based working hypothesis。 | Weltje2008; ClayMineralsPETM2020 |
| Ni_EF_Ti | exp(ln(Ni/Ti) - median ln(Ni/Ti) baseline) | Ni productivity/reduced preservation EF | 72 m z-jump=-0.90, full-depth percentile=84.3%, rank=380, PETM range=1.85, data class=弱/背景型. PETM max EF=2.78; EF>3=False. | 保留在 SI；正文只写 Ni/Cu 相对增强，不写强自生富集。 | Tribovillard2006; AlgeoTribovillard2009; Tribovillard2021 |
| Cu_EF_Ti | exp(ln(Cu/Ti) - median ln(Cu/Ti) baseline) | Cu productivity/reduced preservation EF | 72 m z-jump=-1.36, full-depth percentile=94.6%, rank=133, PETM range=1.26, data class=中等. PETM max EF=2.15; EF>3=False. | 保留在 SI；正文只写 Ni/Cu 相对增强，不写强自生富集。 | Tribovillard2006; AlgeoTribovillard2009; Tribovillard2021 |
| Si/Ti | ln(Si/Ti) | 石英/硅质组分 vs Ti-bearing detrital 端元 | 72 m z-jump=-1.15, full-depth percentile=97.4%, rank=63, PETM range=0.81, data class=强. | 进入 SI robustness panel。 | Croudace2015 |
| Zr/Rb | ln(Zr/Rb) | 水动力能量、粗粒/重矿物 vs 细粒黏土 | 72 m z-jump=-0.10, full-depth percentile=22.1%, rank=1884, PETM range=0.44, data class=弱/背景型. | 进入 SI robustness panel。 | DypvikHarris2001; Gebregiorgis2020 |
| Ti/Zr | ln(Ti/Zr) | 保守重矿物/物源稳定性校验 | 72 m z-jump=0.86, full-depth percentile=87.7%, rank=297, PETM range=1.02, data class=中等. | 进入 SI provenance/grain-size 校验；用于排除物源或水动力伪信号。 | ClayMineralsPETM2020; Gebregiorgis2020 |
| Ca/Fe | ln(Ca/Fe) | 替代 carbonate vs detrital ratio，带 redox caveat | 72 m z-jump=-1.55, full-depth percentile=100.0%, rank=1, PETM range=4.48, data class=强. | 进入 SI robustness panel。 | Croudace2015; Hennekam2012 |
| Ti_raw | Ti cps, 5 cm binned | Ti normalizer sanity check | 72 m z-jump=1.28, full-depth percentile=99.9%, rank=4, PETM range=10451.00, data class=强. | 必须在方法和 discussion 中说明 Ti 分母不是完全惰性；用 detrital_sum 作交叉验证。 | Croudace2015; Gebregiorgis2020 |
| detrital_sum | Ti + K + Fe + Rb | 多元素陆源端元替代 sanity check | 72 m z-jump=1.03, full-depth percentile=99.3%, rank=11, PETM range=292410.50, data class=强. | 可作为诊断性强证据，但按风险等级保守表述。 | Weltje2008; Croudace2015 |

## K Decoupling Correlation Test

| window | depth_range_m | n | median_spearman_K_vs_nonK_detrital | median_spearman_among_nonK_detrital | k_vs_elements |
| --- | --- | --- | --- | --- | --- |
| background_excluding_petm | 0.0-125.0 excluding 65-78 | 2152 | 0.89 | 0.83 | Si=0.58; Ti=0.89; Fe=0.91; Rb=0.93; Zr=0.69 |
| pre_petm | 60.0-65.0 | 101 | 0.80 | 0.97 | Si=0.80; Ti=0.81; Fe=0.80; Rb=0.87; Zr=0.79 |
| petm | 65.0-78.0 | 246 | 0.59 | 0.92 | Si=0.60; Ti=0.57; Fe=0.59; Rb=0.59; Zr=0.57 |
| post_petm | 78.0-85.0 | 139 | 0.52 | 0.36 | Si=-0.25; Ti=0.65; Fe=0.67; Rb=0.52; Zr=0.08 |

## EF baseline sensitivity

| metric | petm_median | petm_max | n_points_gt_3 | detectable_enrichment |
| --- | --- | --- | --- | --- |
| Ni_EF_Ti | 1.38 | 2.78 | 0 | False |
| Cu_EF_Ti | 1.14 | 2.15 | 0 | False |
| NiCu_EF_Ti | 1.29 | 2.05 | 0 | False |
| Ba_EF_Ti | 0.75 | 1.06 | 0 | False |
| Ni_EF_Ti_poe_baseline | 1.29 | 2.60 | 0 | False |
| Cu_EF_Ti_poe_baseline | 1.10 | 2.06 | 0 | False |
| NiCu_EF_Ti_poe_baseline | 1.22 | 1.93 | 0 | False |
| Ba_EF_Ti_poe_baseline | 0.82 | 1.15 | 0 | False |

## 20 元素 Follow-up 建议

| proxy | formula | story_role | data_evidence_sentence | recommendation | references |
| --- | --- | --- | --- | --- | --- |
| Mn/Fe | ln(Mn/Fe) | redox/dysoxia follow-up | 72 m z-jump=-1.88, full-depth percentile=100.0%, rank=2, PETM range=1.87, data class=强. | 作为 20 元素 follow-up/机制增强，不进入 10 元素主图。 | Calvert2007; Tribovillard2006 |
| V/Cr | ln(V/Cr) | 辅助 redox / dysoxia 指标 | 72 m z-jump=1.09, full-depth percentile=89.1%, rank=265, PETM range=0.87, data class=中等. | 作为 20 元素 redox follow-up；必须与 Mn/Fe、S/Fe 或 trace-metal EF 共同解释。 | Tribovillard2006; AlgeoTribovillard2009; Khozyem2014_2015 |
| S/Fe | ln(S/Fe) | 黄铁矿化/硫化还原成岩诊断 | 72 m z-jump=-1.37, full-depth percentile=88.0%, rank=286, PETM range=3.53, data class=中等. | 作为 20 元素 redox follow-up；必须与 Mn/Fe、S/Fe 或 trace-metal EF 共同解释。 | Tribovillard2006; Khozyem2014_2015 |
| Sr/Ba | ln(Sr/Ba) | salinity/freshwater influence follow-up | 72 m z-jump=-1.10, full-depth percentile=98.2%, rank=42, PETM range=4.64, data class=强. | 作为 20 元素 follow-up/机制增强，不进入 10 元素主图。 | Croudace2015 |
| Ba/Ti | ln(Ba/Ti), Ba-EF optional | barite/productivity follow-up | 72 m z-jump=0.59, full-depth percentile=69.6%, rank=705, PETM range=2.53, data class=弱/背景型. | 作为 20 元素 follow-up/机制增强，不进入 10 元素主图。 | Tribovillard2006 |

## Discussion 写法

1. 先写 `Ca/Ti`：72 m 附近 Ca/Ti 下降是 carbonate loss / detrital input 增强的核心证据。
2. 再写 `Rb/Sr`：作为浅海体系中的 weathering/detrital-endmember proxy，但明确 Sr 受 carbonate 端元控制。
3. 单列 `K decoupling`：若 `K/Rb` 与 `K/nonK_detrital` 在 PETM 窗口同步下降，且 `Zr/Rb` / `Ti/Zr` 不显示强物源或粒度跃迁，可写成 K-bearing phases 被强化风化/黏土矿物转换破坏的 XRF working hypothesis；不要直接宣称 kaolinite，除非后续 XRD 支撑。
4. 接着写 `Ni/Cu`：`(Ni+Cu)/Ti` 支持生产力或有机碳沉降通量变化；若 `Ni-EF` 或 `Cu-EF` 未超过 3，只写 relative enhancement，不写 strong authigenic enrichment。
5. 最后用 `Si/Ti`, `K/Ti`, `Zr/Rb`, `Ti/Zr`, `Ca/Fe` 做 robustness，说明主结论不是单一 ratio 的 artifacts。
6. Mn/Ba/Al 与 redox 相关 proxy 作为补充机制：Mn/Fe、V/Cr、S/Fe 回答 dysoxia/sulfidic preservation，Sr/Ba 回答 salinity/freshwater，Ba/Ti 回答第二 productivity proxy。

## Reference Notes

- **Aitchison1986**: Aitchison, 1986: compositional data / CLR 基础。
- **Weltje2008**: Weltje & Tjallingii, 2008: XRF counts 的 log-ratio calibration。
- **Croudace2015**: Croudace & Rothwell, 2015: XRF core scanning 方法与 proxy 总论。
- **Hennekam2012**: Hennekam & de Lange, 2012: 湿沉积物 Itrax XRF 数据质量与 Ca/Ti 等 ratio。
- **Calvert2007**: Calvert & Pedersen, 2007: marine sediment elemental proxies。
- **Tribovillard2006**: Tribovillard et al., 2006: trace metals as paleoredox/paleoproductivity proxies。
- **AlgeoTribovillard2009**: Algeo & Tribovillard, 2009: trace-metal EF 方法学与 EF>3 富集阈值。
- **Tribovillard2021**: Tribovillard, 2021: Cu/Ni paleoproductivity proxy 的再评估与 caveats。
- **DypvikHarris2001**: Dypvik & Harris, 2001: Zr/Rb 等细粒硅质碎屑地球化学 facies 指标。
- **Bahr2008**: Bahr et al., 2008: K/Ti 作为 K-bearing clay/mineralogical proxy。
- **Chen1999**: Chen et al., 1999: Rb/Sr weathering proxy。
- **Jin2006**: Jin et al., 2006: Rb/Sr catchment weathering proxy。
- **ClayMineralsPETM2020**: Clay Minerals at the PETM review, 2020: PETM kaolinite pulse, clay-switch interpretations and XRD caveats。
- **SelfTrail2012_2017**: Self-Trail et al., 2012/2017: Mid-Atlantic shelf Marlboro Clay, kaolinite-rich terrestrial mud influx。
- **Babila2022**: Babila et al., 2022: South Dover Bridge POE, shelf acidification and environmental tipping-point context。
- **Khozyem2014_2015**: Khozyem et al., 2014/2015: Dababiya PETM trace-metal redox/productivity and Al normalization examples。
- **John2008**: John et al., 2008: PETM Wilson Lake 浅海记录的 XRF proxy 框架参照。
- **Bornemann2014**: Bornemann et al., 2014: PETM DSDP 401 浅海/陆缘记录参照。
- **Gebregiorgis2020**: Gebregiorgis et al., 2020: Ti/Ca, Fe/Ca, Zr/Rb 等 log-ratio XRF 应用。