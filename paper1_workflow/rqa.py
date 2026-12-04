from __future__ import annotations

from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy.spatial.distance import pdist, squareform

from .io import write_csv
from .utils import finite_frame, run_lengths


def _embed(values: np.ndarray, dimension: int, delay: int) -> np.ndarray:
    n = len(values) - (dimension - 1) * delay
    if n <= 2:
        return np.empty((0, dimension))
    return np.column_stack([values[i * delay : i * delay + n] for i in range(dimension)])


def _line_entropy(lengths: list[int]) -> float:
    if not lengths:
        return np.nan
    values, counts = np.unique(lengths, return_counts=True)
    probs = counts / counts.sum()
    return float(-(probs * np.log(probs)).sum())


def recurrence_metrics(
    values: np.ndarray,
    embedding_dimension: int,
    delay: int,
    recurrence_rate: float,
    min_diagonal_line: int,
    min_vertical_line: int,
) -> dict[str, float]:
    clean = np.asarray(values, dtype=float)
    clean = clean[np.isfinite(clean)]
    embedded = _embed(clean, embedding_dimension, delay)
    if len(embedded) < 8:
        return {"RR": np.nan, "DET": np.nan, "LAM": np.nan, "ENTR": np.nan}
    distances = squareform(pdist(embedded, metric="euclidean"))
    upper = distances[np.triu_indices_from(distances, k=1)]
    if not np.isfinite(upper).any():
        return {"RR": np.nan, "DET": np.nan, "LAM": np.nan, "ENTR": np.nan}
    threshold = np.nanquantile(upper, recurrence_rate)
    recurrence = (distances <= threshold).astype(int)
    np.fill_diagonal(recurrence, 0)
    recurrent_points = recurrence.sum()
    rr = recurrent_points / (recurrence.size - len(recurrence))

    diag_lengths: list[int] = []
    n = recurrence.shape[0]
    for offset in range(-n + 1, n):
        if offset == 0:
            continue
        lengths = [l for l in run_lengths(np.diag(recurrence, k=offset)) if l >= min_diagonal_line]
        diag_lengths.extend(lengths)
    det_points = sum(diag_lengths)
    det = det_points / recurrent_points if recurrent_points else np.nan

    vertical_lengths: list[int] = []
    for col in range(n):
        lengths = [l for l in run_lengths(recurrence[:, col]) if l >= min_vertical_line]
        vertical_lengths.extend(lengths)
    lam_points = sum(vertical_lengths)
    lam = lam_points / recurrent_points if recurrent_points else np.nan

    return {
        "RR": float(rr),
        "DET": float(det),
        "LAM": float(lam),
        "ENTR": _line_entropy(diag_lengths),
        "threshold": float(threshold),
    }


def run_rqa(proxy: pd.DataFrame, settings: dict[str, Any]) -> pd.DataFrame:
    proxies = [p for p in settings.get("proxies", []) if p in proxy.columns]
    window = int(settings.get("window_points", 80))
    step = int(settings.get("step_points", 10))
    dimension = int(settings.get("embedding_dimension", 2))
    delay = int(settings.get("delay", 1))
    rr = float(settings.get("recurrence_rate", 0.1))
    lmin = int(settings.get("min_diagonal_line", 2))
    vmin = int(settings.get("min_vertical_line", 2))
    rows = []
    for series in proxies:
        data = finite_frame(proxy, ["Depth", series])
        values = data[series].to_numpy(dtype=float)
        depths = data["Depth"].to_numpy(dtype=float)
        for start in range(0, len(data) - window + 1, step):
            stop = start + window
            chunk = values[start:stop]
            z_chunk = depths[start:stop]
            metrics = recurrence_metrics(chunk, dimension, delay, rr, lmin, vmin)
            rows.append(
                {
                    "proxy": series,
                    "depth_mid": float(np.nanmedian(z_chunk)),
                    "depth_min": float(np.nanmin(z_chunk)),
                    "depth_max": float(np.nanmax(z_chunk)),
                    "n_points": int(len(chunk)),
                    **metrics,
                }
            )
    return pd.DataFrame(rows)


def summarize_rqa_near_transition(rqa: pd.DataFrame, transition_depth: float, radius_m: float = 0.75) -> pd.DataFrame:
    rows = []
    for proxy, group in rqa.groupby("proxy"):
        local = group[group["depth_mid"].between(transition_depth - radius_m, transition_depth + radius_m)]
        before = group[group["depth_mid"] < transition_depth - radius_m]
        after = group[group["depth_mid"] > transition_depth + radius_m]
        rows.append(
            {
                "proxy": proxy,
                "local_DET_median": local["DET"].median(),
                "before_DET_median": before["DET"].median(),
                "after_DET_median": after["DET"].median(),
                "local_LAM_median": local["LAM"].median(),
                "local_ENTR_median": local["ENTR"].median(),
                "n_local_windows": len(local),
            }
        )
    return pd.DataFrame(rows)


def write_rqa_outputs(rqa: pd.DataFrame, summary: pd.DataFrame, out_dir: Path) -> None:
    write_csv(rqa, out_dir / "rqa_sliding_window_metrics.csv")
    write_csv(summary, out_dir / "rqa_transition_summary.csv")
