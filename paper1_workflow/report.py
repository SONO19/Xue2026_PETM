from __future__ import annotations

from pathlib import Path

import pandas as pd

from .io import write_markdown


def write_master_summary(
    out_dir: Path,
    pca_robustness: pd.DataFrame,
    path_b_stats: pd.DataFrame | None,
    rqa_summary: pd.DataFrame,
    ews_summary: pd.DataFrame,
    changepoints: pd.DataFrame,
) -> None:
    lines = ["# Paper 1 Workflow Run Summary", ""]
    if path_b_stats is not None and not path_b_stats.empty:
        ref = path_b_stats.iloc[path_b_stats["window_size"].sub(path_b_stats["window_size"].median()).abs().idxmin()]
        lines.extend(
            [
                "## Depth Alignment",
                f"- DTW PETM median |offset|: {ref['median_abs_delta_cm']:.2f} cm",
                f"- DTW offset at transition: {ref['delta_at_transition_cm']:.2f} cm",
                "",
            ]
        )
    if not pca_robustness.empty:
        all_same = bool(pca_robustness["same_transition_direction_as_original"].all())
        lines.extend(
            [
                "## PCA Robustness",
                f"- CLR/original transition direction consistent: {all_same}",
                "",
            ]
        )
    if not rqa_summary.empty:
        n = int(rqa_summary["n_local_windows"].fillna(0).gt(0).sum())
        lines.extend(["## RQA", f"- Proxies with local transition windows: {n}", ""])
    if not ews_summary.empty:
        sig_var = int((ews_summary["variance_surrogate_p"] < 0.05).sum())
        sig_ar = int((ews_summary["ar1_surrogate_p"] < 0.05).sum())
        lines.extend(
            [
                "## EWS",
                f"- Significant variance trends by surrogate test: {sig_var}",
                f"- Significant AR1 trends by surrogate test: {sig_ar}",
                "",
            ]
        )
    if not changepoints.empty and "changepoint_depth" in changepoints.columns:
        cp = changepoints["changepoint_depth"].dropna()
        near = cp.between(71, 73).sum()
        lines.extend(["## Changepoints", f"- Changepoints between 71-73 m: {int(near)}", ""])
    lines.extend(
        [
            "## Interpretation Guardrail",
            "- Use strong 'precise CIE peak synchrony' language only if DTW robustness is stable and offsets remain small.",
            "- If EWS is weak but RQA is strong, frame the result as more consistent with R-tipping than pure B-tipping.",
        ]
    )
    write_markdown("\n".join(lines), out_dir / "workflow_summary.md")
