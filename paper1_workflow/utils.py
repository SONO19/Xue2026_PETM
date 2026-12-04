from __future__ import annotations

import os
from pathlib import Path
from typing import Iterable

import numpy as np
import pandas as pd


def configure_matplotlib_cache(project_root: Path) -> None:
    cache_dir = project_root / ".cache" / "matplotlib"
    cache_dir.mkdir(parents=True, exist_ok=True)
    os.environ.setdefault("MPLCONFIGDIR", str(cache_dir))


def zscore(values: Iterable[float]) -> np.ndarray:
    arr = np.asarray(values, dtype=float)
    mean = np.nanmean(arr)
    std = np.nanstd(arr)
    if not np.isfinite(std) or std == 0:
        return np.full_like(arr, np.nan, dtype=float)
    return (arr - mean) / std


def safe_log10_ratio(num: pd.Series, den: pd.Series) -> pd.Series:
    num = pd.to_numeric(num, errors="coerce")
    den = pd.to_numeric(den, errors="coerce")
    out = np.log10(num / den)
    out[(num <= 0) | (den <= 0)] = np.nan
    return pd.Series(out, index=num.index)


def safe_log1p_matrix(df: pd.DataFrame) -> pd.DataFrame:
    out = df.apply(pd.to_numeric, errors="coerce")
    out = out.mask(out < 0)
    return np.log1p(out)


def centered_log_ratio(df: pd.DataFrame, pseudocount: float = 0.5) -> pd.DataFrame:
    values = df.apply(pd.to_numeric, errors="coerce")
    values = values.mask(values < 0)
    values = values + pseudocount
    logs = np.log(values)
    return logs.sub(logs.mean(axis=1), axis=0)


def interval_mask(depth: pd.Series | np.ndarray, interval: tuple[float, float]) -> np.ndarray:
    arr = np.asarray(depth, dtype=float)
    lo, hi = interval
    return (arr >= lo) & (arr <= hi)


def nearest_value(x: np.ndarray, y: np.ndarray, target: float) -> float:
    ok = np.isfinite(x) & np.isfinite(y)
    if not ok.any():
        return float("nan")
    idx = np.argmin(np.abs(x[ok] - target))
    return float(y[ok][idx])


def rolling_linear_detrend(depth: np.ndarray, values: np.ndarray, window_m: float) -> np.ndarray:
    depth = np.asarray(depth, dtype=float)
    values = np.asarray(values, dtype=float)
    detrended = np.full_like(values, np.nan, dtype=float)
    half = window_m / 2
    for i, z in enumerate(depth):
        mask = (depth >= z - half) & (depth <= z + half) & np.isfinite(values)
        if mask.sum() < 4:
            continue
        x = depth[mask]
        y = values[mask]
        slope, intercept = np.polyfit(x, y, 1)
        detrended[i] = values[i] - (slope * z + intercept)
    return detrended


def run_lengths(binary: np.ndarray) -> list[int]:
    lengths: list[int] = []
    count = 0
    for value in binary.astype(bool):
        if value:
            count += 1
        elif count:
            lengths.append(count)
            count = 0
    if count:
        lengths.append(count)
    return lengths


def finite_frame(df: pd.DataFrame, columns: list[str]) -> pd.DataFrame:
    out = df.copy()
    for col in columns:
        out[col] = pd.to_numeric(out[col], errors="coerce")
    return out.dropna(subset=columns)
