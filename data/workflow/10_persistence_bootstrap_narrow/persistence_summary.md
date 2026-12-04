# Persistence bootstrap summary

Moving block bootstrap test for mean(post-recovery) - mean(pre-CIE).

- Boundary source: `cie_piecewise_posterior:outputs/paper1_workflow/10_delta_z/cie_piecewise_posterior.csv:scenario=main_68_76`
- Boundary mode: `posterior_ordered_cp`
- DTW mean offset used for sample-to-scan conversion: 0.0433 m
- Pre-CIE older/deep boundary used for the default window: 75.032 m
- Middle/peak changepoint used for plotting context: 72.894 m
- Recovery interpolation anchors: 75.032 to 71.098 m
- Boundary note: Posterior columns are ordered mcp changepoints in increasing depth. For persistence windows, the deepest cp is treated as the older/pre-CIE boundary and the shallowest cp as the recovery/post-recovery anchor. Recovery thresholds are linear interpolations between those anchors because recovery slope parameters are not in this CSV.
- Pre-CIE clip window: 75.500-90.000 m
- Post-recovery clip window: 65.000-71.400 m

| proxy   | mu_pre | sigma_pre | mu_post | sigma_post | delta_mu_median | delta_mu_ci_low | delta_mu_ci_high | block_length_points | result           |
| ------- | ------ | --------- | ------- | ---------- | --------------- | --------------- | ---------------- | ------------------- | ---------------- |
| PC1_CLR | 2.876  | 0.6091    | -0.2566 | 0.7679     | -3.114          | -3.421          | -2.823           | 150                 | persistent_shift |
| Ti_Al   | 3.315  | 0.09506   | 2.815   | 0.1233     | -0.4972         | -0.5237         | -0.472           | 150                 | persistent_shift |
| Ca_Ti   | 0.5052 | 0.6538    | 3.376   | 0.3674     | 2.875           | 2.656           | 3.084            | 150                 | persistent_shift |
| Sr_Ba   | 2.225  | 0.3633    | 4.288   | 1.113      | 2.029           | 1.73            | 2.349            | 150                 | persistent_shift |

Decision rules: CI excluding zero = persistent_shift; CI including zero and |median delta| > 0.3 sigma_pre = weak_persistent_or_uncertain; otherwise returned_to_pre_CIE. Underpowered post-recovery windows are downgraded.

Caveats: this is a frequentist confidence interval on the mean shift only; PC1 sign was oriented to positive Ti/Al correlation for readability; this CSV does not contain the recovery-line slope parameters requested in the PDF, so the post-recovery threshold is approximated from ordered changepoint anchors.
