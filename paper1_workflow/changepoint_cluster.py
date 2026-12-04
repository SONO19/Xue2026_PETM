from __future__ import annotations

from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import ruptures as rpt
from scipy.spatial.distance import squareform
from scipy.stats import pearsonr
from sklearn.preprocessing import StandardScaler

from .io import write_csv
from .utils import finite_frame


def run_changepoints(proxy: pd.DataFrame, settings: dict[str, Any]) -> pd.DataFrame:
    proxies = [p for p in settings.get("proxies", []) if p in proxy.columns]
    models = settings.get("changepoint_models", ["l2"])
    max_cpts = int(settings.get("max_changepoints", 5))
    rows = []
    for series in proxies:
        data = finite_frame(proxy, ["Depth", series])
        if len(data) < 30:
            continue
        y = StandardScaler().fit_transform(data[[series]].to_numpy())
        depths = data["Depth"].to_numpy(dtype=float)
        for model in models:
            try:
                algo = rpt.Binseg(model=model).fit(y)
                bkps = algo.predict(n_bkps=min(max_cpts, max(1, len(data) // 20)))
            except Exception as exc:
                rows.append({"proxy": series, "model": model, "error": str(exc)})
                continue
            for rank, bkp in enumerate(bkps, start=1):
                if bkp >= len(depths):
                    continue
                rows.append(
                    {
                        "proxy": series,
                        "model": model,
                        "rank": rank,
                        "changepoint_index": int(bkp),
                        "changepoint_depth": float(depths[bkp]),
                    }
                )
    return pd.DataFrame(rows)


def _segment_sse(prefix_sum: np.ndarray, prefix_sq: np.ndarray, start: int, stop: int) -> float:
    n = stop - start
    if n <= 0:
        return np.inf
    sums = prefix_sum[stop] - prefix_sum[start]
    sqs = prefix_sq[stop] - prefix_sq[start]
    return float(np.sum(sqs - sums * sums / n))


def ordered_segmentation(proxy: pd.DataFrame, settings: dict[str, Any]) -> tuple[pd.DataFrame, pd.DataFrame]:
    proxies = [p for p in settings.get("proxies", []) if p in proxy.columns]
    data = finite_frame(proxy, ["Depth", *proxies]).sort_values("Depth")
    if len(data) < 20 or len(proxies) < 2:
        return pd.DataFrame(), pd.DataFrame()
    x = StandardScaler().fit_transform(data[proxies].to_numpy())
    depth = data["Depth"].to_numpy(dtype=float)
    n, p = x.shape
    prefix_sum = np.vstack([np.zeros(p), np.cumsum(x, axis=0)])
    prefix_sq = np.vstack([np.zeros(p), np.cumsum(x * x, axis=0)])
    k_values = [int(k) for k in settings.get("ordered_cluster_k", [2, 3, 4, 5])]
    model_rows = []
    assignments_frames = []
    min_seg = max(5, n // 100)

    for k in k_values:
        dp = np.full((k + 1, n + 1), np.inf)
        back = np.full((k + 1, n + 1), -1, dtype=int)
        dp[0, 0] = 0
        for kk in range(1, k + 1):
            for stop in range(kk * min_seg, n + 1):
                starts = range((kk - 1) * min_seg, stop - min_seg + 1)
                best_cost = np.inf
                best_start = -1
                for start in starts:
                    cost = dp[kk - 1, start] + _segment_sse(prefix_sum, prefix_sq, start, stop)
                    if cost < best_cost:
                        best_cost = cost
                        best_start = start
                dp[kk, stop] = best_cost
                back[kk, stop] = best_start
        if not np.isfinite(dp[k, n]):
            continue
        boundaries = [n]
        kk = k
        stop = n
        while kk > 0:
            start = back[kk, stop]
            boundaries.append(start)
            stop = start
            kk -= 1
        boundaries = sorted(boundaries)
        bic = dp[k, n] + (k * p) * np.log(n)
        model_rows.append(
            {
                "k": k,
                "sse": dp[k, n],
                "bic": bic,
                "boundary_depths": ";".join(f"{depth[b]:.4f}" for b in boundaries[1:-1] if b < n),
            }
        )
        labels = np.zeros(n, dtype=int)
        for regime, (start, stop) in enumerate(zip(boundaries[:-1], boundaries[1:]), start=1):
            labels[start:stop] = regime
        assignments_frames.append(
            pd.DataFrame({"Depth": depth, "regime": labels, "k": k})
        )
    models = pd.DataFrame(model_rows)
    assignments = pd.concat(assignments_frames, ignore_index=True) if assignments_frames else pd.DataFrame()
    return models, assignments


def correlation_matrix_persistence(
    proxy: pd.DataFrame,
    proxies: list[str],
    segments: dict[str, tuple[float, float]],
    permutations: int,
    rng: np.random.Generator,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    available = [p for p in proxies if p in proxy.columns]
    matrices = {}
    matrix_rows = []
    for name, interval in segments.items():
        sub = finite_frame(proxy[proxy["Depth"].between(interval[0], interval[1])], available)
        if len(sub) < 5:
            continue
        corr = sub[available].corr()
        matrices[name] = corr
        for i in available:
            for j in available:
                matrix_rows.append({"segment": name, "var1": i, "var2": j, "correlation": corr.loc[i, j]})

    tests = []
    names = list(matrices)
    for a_i, a in enumerate(names):
        for b in names[a_i + 1 :]:
            va = squareform(1 - matrices[a].fillna(0).to_numpy(), checks=False)
            vb = squareform(1 - matrices[b].fillna(0).to_numpy(), checks=False)
            if len(va) < 3:
                continue
            r_obs = pearsonr(va, vb).statistic
            null = []
            for _ in range(permutations):
                perm = rng.permutation(len(vb))
                null.append(pearsonr(va, vb[perm]).statistic)
            null = np.asarray(null)
            p = float((np.abs(null) >= abs(r_obs)).mean())
            tests.append({"segment_a": a, "segment_b": b, "mantel_r": r_obs, "permutation_p": p})
    return pd.DataFrame(matrix_rows), pd.DataFrame(tests)


def write_changepoint_outputs(
    changepoints: pd.DataFrame,
    cluster_models: pd.DataFrame,
    cluster_assignments: pd.DataFrame,
    corr_matrices: pd.DataFrame,
    mantel_tests: pd.DataFrame,
    out_dir: Path,
) -> None:
    write_csv(changepoints, out_dir / "changepoint_depths.csv")
    write_csv(cluster_models, out_dir / "ordered_cluster_model_selection.csv")
    write_csv(cluster_assignments, out_dir / "ordered_cluster_assignments.csv")
    write_csv(corr_matrices, out_dir / "segmented_correlation_matrices.csv")
    write_csv(mantel_tests, out_dir / "correlation_matrix_mantel_tests.csv")
