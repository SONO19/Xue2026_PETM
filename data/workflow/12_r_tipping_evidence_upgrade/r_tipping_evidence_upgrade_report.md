# Paper 1 R-tipping evidence upgrade 结果

## 结论

新测试增强了 rate-induced tipping-like 解释，但还不能把主张升级为不加限定的 R-tipping。

现在最稳妥的表述：

> rate-induced tipping-like reorganization

暂时不要写成：

> demonstrated R-tipping

## Analysis A: forced-response residual test

- 基线窗口：77.00-90.00 m，拟合 proxy ~ carbonate d13C。
- Bootstrap：连续深度块 mean CI，默认块长 = 10 个 5-cm bins，n_boot = 2000；小窗口自动缩短有效块长，避免退化 CI。
- 事件阶段的大 residual：16/16。
- Recovery 阶段 CI 排除 0 的 proxy：4/4。

这是本轮最强的新证据，因为它直接检验 carbonate-detrital proxy 是否还能沿着 pre-CIE 的 proxy-d13C 关系准静态跟踪。

## Analysis B: onset-gradient versus magnitude comparison

PETM depth-gradient rank = 1, proxy-jump rank = 2 among 2 isotope-defined events. Excluding Sr/Ba, PETM core-proxy jump rank = 1.

Only two isotope-defined events are available; regression cannot distinguish rate from magnitude.

这个结果只能作为筛查：PETM 的 depth-domain d13C gradient 最强；但事件数太少，不能正式证明 rate 比 magnitude 更能解释 proxy shift。

## Analysis C: minimal non-autonomous model

本轮没有把动态模型作为确认性证据拟合。真正的 R-tipping 模型需要年龄模型或沉积速率范围，以及可辩护的 forcing timescale。当前 depth-domain 数据下强行拟合只能算示意模型，不能作为结论证据。

## Analysis D: alternative-mechanism checks

- QC、DTW、PCA robustness、EWS、full-core event context 和 DeltaZ timing 已汇总到 `alternative_mechanism_checks.csv`。
- 这些检查能削弱一些简单 artifact 解释，但不能替代缺失的 rate/time-axis 证据。

## Claim ladder

| Claim | 本轮状态 |
|---|---|
| abrupt and persistent carbonate-detrital regime shift | 支持 |
| rate-induced tipping-like reorganization | 支持，但需要谨慎措辞 |
| evidence for R-tipping | 部分支持，仍有条件 |
| demonstrated R-tipping / critical R-tipping threshold | 不支持 |

## 输出文件

- `forced_response_model_coefficients.csv`
- `forced_response_residual_summary.csv`
- `forced_response_path_dependence.csv`
- `event_rate_magnitude_proxy_shift.csv`
- `rate_vs_magnitude_model_comparison.csv`
- `alternative_mechanism_checks.csv`
- `figs/forced_response_residual_panels.png`
- `figs/event_rate_vs_proxy_jump.png`
