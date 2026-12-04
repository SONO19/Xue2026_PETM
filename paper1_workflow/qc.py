from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from .io import write_csv, write_markdown
from .utils import interval_mask


@dataclass
class QcResult:
    raw: pd.DataFrame
    flagged: pd.DataFrame
    filtered: pd.DataFrame
    step_summary: pd.DataFrame
    depth_bin_summary: pd.DataFrame
    monotonic_summary: pd.DataFrame


def check_depth_monotonicity(df: pd.DataFrame, depth_col: str, label: str) -> pd.DataFrame:
    depth = pd.to_numeric(df[depth_col], errors="coerce")
    diffs = depth.diff()
    negative = diffs[diffs < 0]
    positive = diffs[diffs > 0]
    median_step = float(positive.median()) if len(positive) else float("nan")
    worst_reversal = float(abs(negative.min())) if len(negative) else 0.0
    return pd.DataFrame(
        [
            {
                "dataset": label,
                "rows": len(df),
                "depth_min": float(depth.min()),
                "depth_max": float(depth.max()),
                "median_positive_step_m": median_step,
                "n_reversals": int(len(negative)),
                "worst_reversal_m": worst_reversal,
                "reversal_exceeds_median_step": bool(
                    np.isfinite(median_step) and worst_reversal > median_step
                ),
                "n_duplicate_depths": int(depth.duplicated().sum()),
                "n_missing_depths": int(depth.isna().sum()),
            }
        ]
    )


def _step_row(name: str, before: pd.DataFrame, after: pd.DataFrame) -> dict[str, Any]:
    removed = len(before) - len(after)
    return {
        "step": name,
        "n_before": len(before),
        "n_after": len(after),
        "n_removed": removed,
        "removed_pct": removed / len(before) * 100 if len(before) else np.nan,
        "retained_pct_of_raw": len(after) / len(before) * 100 if len(before) else np.nan,
    }


def apply_xrf_qc(
    xrf: pd.DataFrame,
    columns: dict[str, str],
    settings: dict[str, Any],
    petm_interval: tuple[float, float],
    bad_zones: list[list[float]] | None = None,
) -> QcResult:
    df = xrf.copy()
    depth_col = columns["depth"]
    cps_col = columns["cps"]
    mse_col = columns["mse"]
    ar_col = columns["ar"]
    validity_col = columns["validity"]
    surface_col = columns.get("sample_surface")
    position_col = columns.get("position")

    for col in [depth_col, cps_col, mse_col, ar_col, validity_col]:
        df[col] = pd.to_numeric(df[col], errors="coerce")
    if surface_col and surface_col in df.columns:
        df[surface_col] = pd.to_numeric(df[surface_col], errors="coerce")
    if position_col and position_col in df.columns:
        df[position_col] = pd.to_numeric(df[position_col], errors="coerce")

    flagged = df.copy()
    summaries = []

    current = flagged.dropna(subset=[depth_col, cps_col]).copy()
    cps_mean = current[cps_col].mean()
    cps_sd = current[cps_col].std()
    cps_sigma = float(settings.get("cps_sigma", 3))
    flagged["flag_cps"] = flagged[cps_col].between(
        cps_mean - cps_sigma * cps_sd, cps_mean + cps_sigma * cps_sd
    )
    before = current
    current = current[current.index.isin(flagged.index[flagged["flag_cps"]])].copy()
    summaries.append(_step_row("cps_pm_sigma", before, current))

    mse_max = float(settings.get("mse_max", 5))
    flagged["flag_mse"] = flagged[mse_col] <= mse_max
    before = current
    current = current[current.index.isin(flagged.index[flagged["flag_mse"]])].copy()
    summaries.append(_step_row("mse_max", before, current))

    flagged["surface_slope"] = np.nan
    flagged["flag_surface_slope"] = True
    if surface_col and surface_col in flagged.columns:
        slope_source = current.copy()
        slope = slope_source[surface_col].diff()
        if position_col and position_col in slope_source.columns:
            # Match the original R script exactly:
            # replace(slope, lag(position)-position > 500, 0)
            position_jump = (slope_source[position_col].shift(1) - slope_source[position_col]) > 500
            slope = slope.mask(position_jump, 0)
        flagged.loc[slope_source.index, "surface_slope"] = slope.fillna(0)
        slope_abs_max = float(settings.get("surface_slope_abs_max", 0.1))
        flagged.loc[slope_source.index, "flag_surface_slope"] = (
            flagged.loc[slope_source.index, "surface_slope"].abs() <= slope_abs_max
        )
    before = current
    current = current[current.index.isin(flagged.index[flagged["flag_surface_slope"]])].copy()
    summaries.append(_step_row("surface_slope", before, current))

    ar_mean = current[ar_col].mean()
    ar_sd = current[ar_col].std()
    ar_sigma = float(settings.get("ar_sigma", 2))
    high_ar_limit = ar_mean + ar_sigma * ar_sd
    flagged["flag_ar"] = flagged[ar_col] <= high_ar_limit
    before = current
    current = current[current.index.isin(flagged.index[flagged["flag_ar"]])].copy()
    summaries.append(_step_row("ar_high", before, current))

    flagged["flag_validity"] = flagged[validity_col] == 1
    before = current
    current = current[current.index.isin(flagged.index[flagged["flag_validity"]])].copy()
    summaries.append(_step_row("validity_flag", before, current))

    flag_cols = [
        "flag_cps",
        "flag_mse",
        "flag_surface_slope",
        "flag_ar",
        "flag_validity",
    ]
    flagged["Data_validity_workflow"] = flagged[flag_cols].all(axis=1)
    filtered = flagged[flagged["Data_validity_workflow"]].copy()

    step_summary = pd.DataFrame(summaries)
    if len(step_summary):
        raw_n = len(flagged.dropna(subset=[depth_col, cps_col]))
        step_summary["retained_pct_of_initial"] = step_summary["n_after"] / raw_n * 100

    bin_size = float(settings.get("depth_bin_m", 1))
    flagged["_depth_bin"] = np.floor(flagged[depth_col] / bin_size) * bin_size
    depth_bin_summary = (
        flagged.groupby("_depth_bin", dropna=True)
        .agg(
            depth_bin_start=("_depth_bin", "first"),
            n_total=(depth_col, "size"),
            n_valid=("Data_validity_workflow", "sum"),
        )
        .reset_index(drop=True)
    )
    depth_bin_summary["n_removed"] = depth_bin_summary["n_total"] - depth_bin_summary["n_valid"]
    depth_bin_summary["removed_pct"] = (
        depth_bin_summary["n_removed"] / depth_bin_summary["n_total"] * 100
    )
    depth_bin_summary["in_petm"] = depth_bin_summary["depth_bin_start"].between(
        petm_interval[0], petm_interval[1]
    )

    bad_zones = bad_zones or []
    for idx, zone in enumerate(bad_zones, start=1):
        lo, hi = float(zone[0]), float(zone[1])
        mask = flagged[depth_col].between(lo, hi)
        if mask.any():
            depth_bin_summary.loc[
                depth_bin_summary["depth_bin_start"].between(np.floor(lo), np.floor(hi)),
                f"overlaps_bad_zone_{idx}",
            ] = True

    monotonic_summary = check_depth_monotonicity(flagged, depth_col, "xrf_scan")
    return QcResult(
        raw=df,
        flagged=flagged.drop(columns=["_depth_bin"]),
        filtered=filtered.drop(columns=["_depth_bin"], errors="ignore"),
        step_summary=step_summary,
        depth_bin_summary=depth_bin_summary,
        monotonic_summary=monotonic_summary,
    )


def write_qc_outputs(result: QcResult, out_dir: Path, columns: dict[str, str], petm_interval: tuple[float, float]) -> None:
    depth_col = columns["depth"]
    write_csv(result.flagged, out_dir / "xrf_qc_flagged.csv")
    write_csv(result.filtered, out_dir / "xrf_qc_filtered.csv")
    write_csv(result.step_summary, out_dir / "xrf_qc_step_summary.csv")
    write_csv(result.depth_bin_summary, out_dir / "xrf_qc_depth_bin_summary.csv")
    write_csv(result.monotonic_summary, out_dir / "depth_monotonicity_summary.csv")

    raw_petm = result.flagged[interval_mask(result.flagged[depth_col], petm_interval)]
    filtered_petm = result.filtered[interval_mask(result.filtered[depth_col], petm_interval)]
    raw_n = len(result.flagged)
    filtered_n = len(result.filtered)
    petm_n = len(raw_petm)
    petm_valid_n = len(filtered_petm)
    text = f"""
# XRF QC Summary

- Whole-core retained: {filtered_n} / {raw_n} ({filtered_n / raw_n * 100:.1f}%)
- PETM interval retained: {petm_valid_n} / {petm_n} ({petm_valid_n / petm_n * 100:.1f}%)
- PETM interval: {petm_interval[0]}-{petm_interval[1]} m

See `xrf_qc_step_summary.csv` and `xrf_qc_depth_bin_summary.csv` for reviewer-facing details.
"""
    write_markdown(text, out_dir / "xrf_qc_summary.md")
