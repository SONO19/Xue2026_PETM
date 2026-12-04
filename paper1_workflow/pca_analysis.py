from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler

from .io import write_csv
from .utils import centered_log_ratio, safe_log1p_matrix


@dataclass
class PcaResult:
    proxy_with_scores: pd.DataFrame
    scores: pd.DataFrame
    loadings: pd.DataFrame
    explained_variance: pd.DataFrame
    robustness: pd.DataFrame


def _fit_pca(matrix: pd.DataFrame, depth: pd.Series, prefix: str) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    clean = matrix.dropna()
    depth_clean = depth.loc[clean.index]
    scaled = StandardScaler().fit_transform(clean)
    n_components = min(scaled.shape[0], scaled.shape[1])
    pca = PCA(n_components=n_components)
    scores_arr = pca.fit_transform(scaled)
    scores = pd.DataFrame(scores_arr, columns=[f"{prefix}{i+1}" for i in range(n_components)], index=clean.index)
    scores.insert(0, "Depth", depth_clean.to_numpy())
    loadings = pd.DataFrame(
        pca.components_.T,
        index=clean.columns,
        columns=[f"{prefix}{i+1}" for i in range(n_components)],
    ).reset_index(names="variable")
    explained = pd.DataFrame(
        {
            "component": [f"{prefix}{i+1}" for i in range(n_components)],
            "explained_variance_ratio": pca.explained_variance_ratio_,
            "explained_variance_pct": pca.explained_variance_ratio_ * 100,
        }
    )
    return scores, loadings, explained


def _transition_delta(scores: pd.DataFrame, column: str, before: tuple[float, float], after: tuple[float, float]) -> float:
    pre = scores[scores["Depth"].between(before[0], before[1])][column]
    post = scores[scores["Depth"].between(after[0], after[1])][column]
    return float(post.mean() - pre.mean())


def _align_pc1_sign(
    reference_scores: pd.DataFrame,
    target_scores: pd.DataFrame,
    target_loadings: pd.DataFrame,
    target_col: str,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    merged = reference_scores[["Depth", "PC1"]].merge(
        target_scores[["Depth", target_col]], on="Depth", how="inner"
    ).dropna()
    if len(merged) < 3:
        return target_scores, target_loadings
    corr = merged["PC1"].corr(merged[target_col])
    if np.isfinite(corr) and corr < 0:
        target_scores = target_scores.copy()
        target_loadings = target_loadings.copy()
        target_scores[target_col] = -target_scores[target_col]
        if target_col in target_loadings.columns:
            target_loadings[target_col] = -target_loadings[target_col]
    return target_scores, target_loadings


def run_pca(proxy: pd.DataFrame, settings: dict[str, Any], xrf_settings: dict[str, Any]) -> PcaResult:
    elements = [col for col in xrf_settings.get("pca_elements", []) if col in proxy.columns]
    if len(elements) < 2:
        raise ValueError("Need at least two PCA element columns in proxy table.")
    depth = proxy["Depth"]
    before = tuple(settings.get("transition_before", [70.5, 71.5]))
    after = tuple(settings.get("transition_after", [72.5, 73.5]))

    original_matrix = safe_log1p_matrix(proxy[elements])
    original_scores, original_loadings, original_explained = _fit_pca(original_matrix, depth, "PC")

    pseudocount = float(settings.get("clr_pseudocount", 0.5))
    clr_matrix = centered_log_ratio(proxy[elements], pseudocount)
    clr_scores, clr_loadings, clr_explained = _fit_pca(clr_matrix, depth, "CLR_PC")
    clr_scores, clr_loadings = _align_pc1_sign(
        original_scores, clr_scores, clr_loadings, "CLR_PC1"
    )

    subset_elements = [e for e in elements if e not in {"Ca", "Sr"}]
    if len(subset_elements) >= 2:
        clr_subset_matrix = centered_log_ratio(proxy[subset_elements], pseudocount)
        clr_subset_scores, clr_subset_loadings, clr_subset_explained = _fit_pca(
            clr_subset_matrix, depth, "CLR_noCaSr_PC"
        )
        clr_subset_scores, clr_subset_loadings = _align_pc1_sign(
            original_scores, clr_subset_scores, clr_subset_loadings, "CLR_noCaSr_PC1"
        )
    else:
        clr_subset_scores = pd.DataFrame()
        clr_subset_loadings = pd.DataFrame()
        clr_subset_explained = pd.DataFrame()

    proxy_with_scores = proxy.copy()
    for source, col in [(original_scores, "PC1"), (clr_scores, "CLR_PC1")]:
        proxy_with_scores = proxy_with_scores.merge(source[["Depth", col]], on="Depth", how="left")
    if not clr_subset_scores.empty:
        proxy_with_scores = proxy_with_scores.merge(
            clr_subset_scores[["Depth", "CLR_noCaSr_PC1"]], on="Depth", how="left"
        )

    robustness_rows = [
        {
            "series": "PC1_original_log1p_zscore",
            "transition_delta": _transition_delta(original_scores, "PC1", before, after),
            "explained_variance_pct": original_explained.loc[0, "explained_variance_pct"],
        },
        {
            "series": "CLR_PC1",
            "transition_delta": _transition_delta(clr_scores, "CLR_PC1", before, after),
            "explained_variance_pct": clr_explained.loc[0, "explained_variance_pct"],
        },
    ]
    if not clr_subset_scores.empty:
        robustness_rows.append(
            {
                "series": "CLR_noCaSr_PC1",
                "transition_delta": _transition_delta(
                    clr_subset_scores, "CLR_noCaSr_PC1", before, after
                ),
                "explained_variance_pct": clr_subset_explained.loc[0, "explained_variance_pct"],
            }
        )
    robustness = pd.DataFrame(robustness_rows)
    signs = np.sign(robustness["transition_delta"].dropna())
    robustness["same_transition_direction_as_original"] = np.sign(
        robustness["transition_delta"]
    ) == signs.iloc[0]

    scores = original_scores.merge(clr_scores, on="Depth", how="outer")
    if not clr_subset_scores.empty:
        scores = scores.merge(clr_subset_scores, on="Depth", how="outer")
    loadings = pd.concat(
        [
            original_loadings.assign(method="original_log1p_zscore"),
            clr_loadings.assign(method="clr"),
            clr_subset_loadings.assign(method="clr_noCaSr") if not clr_subset_loadings.empty else pd.DataFrame(),
        ],
        ignore_index=True,
    )
    explained = pd.concat(
        [
            original_explained.assign(method="original_log1p_zscore"),
            clr_explained.assign(method="clr"),
            clr_subset_explained.assign(method="clr_noCaSr") if not clr_subset_explained.empty else pd.DataFrame(),
        ],
        ignore_index=True,
    )
    return PcaResult(proxy_with_scores, scores, loadings, explained, robustness)


def write_pca_outputs(result: PcaResult, out_dir: Path) -> None:
    write_csv(result.proxy_with_scores, out_dir / "proxy_table_with_pca.csv")
    write_csv(result.scores, out_dir / "pca_scores.csv")
    write_csv(result.loadings, out_dir / "pca_loadings.csv")
    write_csv(result.explained_variance, out_dir / "pca_explained_variance.csv")
    write_csv(result.robustness, out_dir / "pca_clr_robustness.csv")
