from __future__ import annotations

from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy.ndimage import gaussian_filter1d
from scipy.stats import kendalltau
from statsmodels.nonparametric.smoothers_lowess import lowess

from .io import write_csv
from .utils import finite_frame


def detrend(depth: np.ndarray, values: np.ndarray, method: str, settings: dict[str, Any]) -> np.ndarray:
    if method == "gaussian":
        sigma = float(settings.get("gaussian_sigma_points", 12))
        trend = gaussian_filter1d(values, sigma=sigma, mode="nearest")
        return values - trend
    if method == "lowess":
        frac = float(settings.get("lowess_frac", 0.2))
        trend = lowess(values, depth, frac=frac, return_sorted=False)
        return values - trend
    if method == "none":
        return values - np.nanmean(values)
    raise ValueError(f"Unknown detrending method: {method}")


def rolling_ews(depth: np.ndarray, values: np.ndarray, window: int, step: int = 1) -> pd.DataFrame:
    rows = []
    step = max(1, int(step))
    for start in range(0, len(values) - window + 1, step):
        stop = start + window
        y = values[start:stop]
        z = depth[start:stop]
        if np.isfinite(y).sum() < max(10, window // 2):
            continue
        y = y[np.isfinite(y)]
        if len(y) < 3:
            continue
        ar1 = np.corrcoef(y[:-1], y[1:])[0, 1] if np.nanstd(y[:-1]) > 0 and np.nanstd(y[1:]) > 0 else np.nan
        rows.append(
            {
                "depth_mid": float(np.nanmedian(z)),
                "depth_min": float(np.nanmin(z)),
                "depth_max": float(np.nanmax(z)),
                "variance": float(np.nanvar(y, ddof=1)),
                "ar1": float(ar1),
            }
        )
    return pd.DataFrame(rows)


def phase_randomized_surrogate(values: np.ndarray, rng: np.random.Generator) -> np.ndarray:
    values = np.asarray(values, dtype=float)
    centered = values - np.nanmean(values)
    spectrum = np.fft.rfft(centered)
    phases = rng.uniform(0, 2 * np.pi, len(spectrum))
    phases[0] = 0
    if len(phases) > 1:
        phases[-1] = 0
    randomized = np.abs(spectrum) * np.exp(1j * phases)
    return np.fft.irfft(randomized, n=len(values)) + np.nanmean(values)


def _trend_stats(curve: pd.DataFrame, interval: tuple[float, float]) -> dict[str, float]:
    sub = curve[curve["depth_mid"].between(interval[0], interval[1])]
    out = {}
    for metric in ["variance", "ar1"]:
        if len(sub) < 4:
            tau, pval = np.nan, np.nan
        else:
            tau, pval = kendalltau(sub["depth_mid"], sub[metric], nan_policy="omit")
        out[f"{metric}_kendall_tau"] = float(tau) if tau is not None else np.nan
        out[f"{metric}_kendall_p"] = float(pval) if pval is not None else np.nan
    return out


def run_ews(
    proxy: pd.DataFrame,
    settings: dict[str, Any],
    pre_transition: tuple[float, float],
    rng: np.random.Generator,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    proxies = [p for p in settings.get("proxies", []) if p in proxy.columns]
    windows = [int(w) for w in settings.get("window_points", [51])]
    step_points = int(settings.get("step_points", 1))
    methods = list(settings.get("detrending", ["gaussian"]))
    surrogate_count = int(settings.get("surrogate_count", 1000))
    curves = []
    summaries = []
    for series in proxies:
        data = finite_frame(proxy, ["Depth", series])
        depth = data["Depth"].to_numpy(dtype=float)
        values = data[series].to_numpy(dtype=float)
        for method in methods:
            residual = detrend(depth, values, method, settings)
            for window in windows:
                curve = rolling_ews(depth, residual, window, step_points)
                if curve.empty:
                    continue
                curve.insert(0, "window_points", window)
                curve.insert(0, "detrending", method)
                curve.insert(0, "proxy", series)
                curves.append(curve)
                stats = _trend_stats(curve, pre_transition)
                surrogate_rows = []
                # Keep the default reviewer run large; allow small synthetic configs.
                for _ in range(surrogate_count):
                    surrogate = phase_randomized_surrogate(residual, rng)
                    s_curve = rolling_ews(depth, surrogate, window, step_points)
                    if s_curve.empty:
                        continue
                    surrogate_rows.append(_trend_stats(s_curve, pre_transition))
                s_df = pd.DataFrame(surrogate_rows)
                for metric in ["variance", "ar1"]:
                    tau = stats[f"{metric}_kendall_tau"]
                    null = s_df.get(f"{metric}_kendall_tau", pd.Series(dtype=float)).dropna()
                    p_sur = float((np.abs(null) >= abs(tau)).mean()) if len(null) and np.isfinite(tau) else np.nan
                    stats[f"{metric}_surrogate_p"] = p_sur
                summaries.append(
                    {
                        "proxy": series,
                        "detrending": method,
                        "window_points": window,
                        **stats,
                    }
                )
    curves_df = pd.concat(curves, ignore_index=True) if curves else pd.DataFrame()
    summary_df = pd.DataFrame(summaries)
    return curves_df, summary_df


def write_ews_outputs(curves: pd.DataFrame, summary: pd.DataFrame, out_dir: Path) -> None:
    write_csv(curves, out_dir / "ews_sliding_window_curves.csv")
    write_csv(summary, out_dir / "ews_kendall_surrogate_summary.csv")
