# Persistence bootstrap summary

Moving block bootstrap test for mean(post-recovery) - mean(pre-CIE).

- Boundary source: `cie_piecewise_posterior:outputs/paper1_workflow/10_delta_z/cie_piecewise_posterior.csv:scenario=main_68_76`
- Boundary mode: `posterior_ordered_cp`
- DTW mean offset used for sample-to-scan conversion: 0.0433 m
- Pre-CIE older/deep boundary used for the default window: 75.032 m
- Middle/peak changepoint used for plotting context: 72.894 m
- Recovery interpolation anchors: 75.032 to 71.098 m
- Boundary note: Posterior columns are ordered mcp changepoints in increasing depth. For persistence windows, the deepest cp is treated as the older/pre-CIE boundary and the shallowest cp as the recovery/post-recovery anchor. Recovery thresholds are linear interpolations between those anchors because recovery slope parameters are not in this CSV.

| proxy   | mu_pre | sigma_pre | mu_post | sigma_post | delta_mu_median | delta_mu_ci_low | delta_mu_ci_high | block_length_points | result           |
| ------- | ------ | --------- | ------- | ---------- | --------------- | --------------- | ---------------- | ------------------- | ---------------- |
| PC1_CLR | 1.419  | 2.432     | -1.04   | 1.591      | -2.535          | -2.981          | -2.08            | 150                 | persistent_shift |
| Ti_Al   | 3.11   | 0.3814    | 2.82    | 0.2235     | -0.3034         | -0.3599         | -0.2443          | 150                 | persistent_shift |
| Ca_Ti   | 1.67   | 1.501     | 3.637   | 0.6894     | 1.992           | 1.689           | 2.286            | 150                 | persistent_shift |
| Sr_Ba   | 2.912  | 1.323     | 4.597   | 1.627      | 1.714           | 1.43            | 1.986            | 150                 | persistent_shift |

Decision rules: CI excluding zero = persistent_shift; CI including zero and |median delta| > 0.3 sigma_pre = weak_persistent_or_uncertain; otherwise returned_to_pre_CIE. Underpowered post-recovery windows are downgraded.

Caveats: this is a frequentist confidence interval on the mean shift only; PC1 sign was oriented to positive Ti/Al correlation for readability; this CSV does not contain the recovery-line slope parameters requested in the PDF, so the post-recovery threshold is approximated from ordered changepoint anchors.
