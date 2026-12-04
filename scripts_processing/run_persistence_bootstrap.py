#!/usr/bin/env python3
from __future__ import annotations

import argparse
import math
import os
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable

_mpl_cache = Path.cwd() / ".cache" / "matplotlib"
_mpl_cache.mkdir(parents=True, exist_ok=True)
_xdg_cache = Path.cwd() / ".cache" / "xdg"
_xdg_cache.mkdir(parents=True, exist_ok=True)
os.environ["MPLCONFIGDIR"] = str(_mpl_cache)
os.environ.setdefault("XDG_CACHE_HOME", str(_xdg_cache))

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler
from statsmodels.tsa.stattools import acf


DEFAULT_XRF = Path("data/source_standardized/xrf_qc_filtered.csv")
DEFAULT_CIE_POSTERIOR = Path("data/workflow/10_delta_z/cie_piecewise_posterior.csv.gz")
DEFAULT_STAGE_TABLE = Path("data/workflow/02_proxy/petm_cie_stages_from_carbonate_d13c.csv")
DEFAULT_DTW_SUMMARY = Path("data/workflow/01_alignment/path_B_dtw_bandwidth_summary.csv")
DEFAULT_OUT_DIR = Path("outputs/paper1_workflow/10_persistence_bootstrap")


@dataclass(frozen=True)
class BoundarySet:
    source: str
    mode: str
    dtw_offset_mean_m: float
    z_onset_scan: float
    z_peak_scan: float
    z_recovery_start_scan: float
    z_recovery_full_scan: float
    note: str


@dataclass(frozen=True)
class SegmentConfig:
    buffer_m: float
    recovery_threshold: float
    pre_window: tuple[float, float] | None = None
    post_window: tuple[float, float] | None = None


def _read_csv(path: Path) -> pd.DataFrame:
    if not path.exists():
        raise FileNotFoundError(path)
    return pd.read_csv(path)


def _safe_stage_row(stage: pd.DataFrame, key: str) -> pd.Series:
    stage_cols = [c for c in ("stage", "stage_short") if c in stage.columns]
    for col in stage_cols:
        hit = stage[stage[col].astype(str).str.contains(key, case=False, na=False)]
        if not hit.empty:
            return hit.iloc[0]
    raise ValueError(f"Could not find stage matching {key!r} in stage table.")


def _dtw_offset_from_summary(path: Path, preferred_band_m: float = 0.5) -> float:
    if not path.exists():
        return 0.0
    summary = pd.read_csv(path)
    value_col = None
    for candidate in ("mean_signed_delta_cm", "petm_mean_signed_delta_cm"):
        if candidate in summary.columns:
            value_col = candidate
            break
    if value_col is None:
        return 0.0
    sub = summary.copy()
    if "band_m" in sub.columns:
        sub = sub[np.isclose(pd.to_numeric(sub["band_m"], errors="coerce"), preferred_band_m)]
    if "window" in sub.columns:
        petm = sub[sub["window"].astype(str).str.contains("PETM", case=False, na=False)]
        if not petm.empty:
            sub = petm
    if sub.empty:
        sub = summary
    return float(pd.to_numeric(sub.iloc[0][value_col], errors="coerce") / 100.0)


def load_boundaries_from_posterior(posterior_path: Path, scenario: str, dtw_summary: Path) -> BoundarySet:
    posterior = _read_csv(posterior_path)
    needed = {"z_onset_sample_m", "z_peak_sample_m", "z_recovery_start_sample_m", "scenario"}
    missing = needed.difference(posterior.columns)
    if missing:
        raise ValueError(f"CIE posterior is missing required columns: {sorted(missing)}")
    sub = posterior[posterior["scenario"].astype(str) == scenario].copy()
    if sub.empty:
        choices = ", ".join(sorted(posterior["scenario"].dropna().astype(str).unique()))
        raise ValueError(f"Scenario {scenario!r} not found in {posterior_path}. Available: {choices}")
    medians = sub[["z_onset_sample_m", "z_peak_sample_m", "z_recovery_start_sample_m"]].median()
    ordered = sorted(float(v) for v in medians.to_numpy(dtype=float))
    shallow_sample, middle_sample, deep_sample = ordered[0], ordered[1], ordered[2]
    dtw_offset = _dtw_offset_from_summary(dtw_summary)
    note = (
        "Posterior columns are ordered mcp changepoints in increasing depth. "
        "For persistence windows, the deepest cp is treated as the older/pre-CIE boundary and "
        "the shallowest cp as the recovery/post-recovery anchor. Recovery thresholds are "
        "linear interpolations between those anchors because recovery slope parameters are not in this CSV."
    )
    return BoundarySet(
        source=f"cie_piecewise_posterior:{posterior_path}:scenario={scenario}",
        mode="posterior_ordered_cp",
        dtw_offset_mean_m=dtw_offset,
        z_onset_scan=deep_sample - dtw_offset,
        z_peak_scan=middle_sample - dtw_offset,
        z_recovery_start_scan=deep_sample - dtw_offset,
        z_recovery_full_scan=shallow_sample - dtw_offset,
        note=note,
    )


def load_boundaries_from_stage_table(stage_table: Path, dtw_summary: Path) -> BoundarySet:
    stage = _read_csv(stage_table)
    onset = _safe_stage_row(stage, "onset")
    peak = _safe_stage_row(stage, "peak")
    recovery = _safe_stage_row(stage, "recovery")

    dtw_offset = _dtw_offset_from_summary(dtw_summary)
    z_onset_sample = float(onset["base_depth_m"])
    z_peak_sample = float(peak.get("mid_depth_m", (peak["top_depth_m"] + peak["base_depth_m"]) / 2))
    z_recovery_start_sample = float(recovery["base_depth_m"])
    z_recovery_full_sample = float(recovery["top_depth_m"])

    return BoundarySet(
        source=f"stage_table_fallback:{stage_table}",
        mode="stage_table_named_boundaries",
        dtw_offset_mean_m=dtw_offset,
        z_onset_scan=z_onset_sample - dtw_offset,
        z_peak_scan=z_peak_sample - dtw_offset,
        z_recovery_start_scan=z_recovery_start_sample - dtw_offset,
        z_recovery_full_scan=z_recovery_full_sample - dtw_offset,
        note="Named carbonate stage-table boundaries were used because no CIE posterior was available.",
    )


def load_boundaries(cie_posterior: Path | None, scenario: str, stage_table: Path, dtw_summary: Path) -> BoundarySet:
    if cie_posterior is not None and cie_posterior.exists():
        return load_boundaries_from_posterior(cie_posterior, scenario, dtw_summary)
    return load_boundaries_from_stage_table(stage_table, dtw_summary)


def derive_proxy_table(xrf_path: Path, pseudocount: float = 0.5) -> pd.DataFrame:
    xrf = _read_csv(xrf_path)
    if "Depth" not in xrf.columns:
        raise ValueError("XRF table must contain a Depth column.")

    ratio_elements = ["Al", "Ti", "Ca", "Sr", "Ba"]
    missing = [c for c in ratio_elements if c not in xrf.columns]
    if missing:
        raise ValueError(f"Missing required XRF element columns: {missing}")

    clr_elements = [c for c in ["Al", "Si", "K", "Ca", "Ti", "Fe", "Ni", "Cu", "Rb", "Sr", "Zr", "Ba"] if c in xrf.columns]
    if len(clr_elements) < 4:
        raise ValueError("Need at least four element columns for CLR PC1.")

    df = xrf[["Depth", *sorted(set(ratio_elements + clr_elements))]].copy()
    df["Depth"] = pd.to_numeric(df["Depth"], errors="coerce")
    for col in sorted(set(ratio_elements + clr_elements)):
        df[col] = pd.to_numeric(df[col], errors="coerce")
    df = df.dropna(subset=["Depth"]).sort_values("Depth")

    ratio_base = df[ratio_elements].clip(lower=0) + pseudocount
    out = pd.DataFrame({"Depth": df["Depth"].to_numpy(dtype=float)})
    out["Ti_Al"] = np.log(ratio_base["Ti"] / ratio_base["Al"])
    out["Ca_Ti"] = np.log(ratio_base["Ca"] / ratio_base["Ti"])
    out["Sr_Ba"] = np.log(ratio_base["Sr"] / ratio_base["Ba"])

    clr_base = df[clr_elements].clip(lower=0) + pseudocount
    finite = clr_base.replace([np.inf, -np.inf], np.nan).dropna()
    if finite.empty:
        raise ValueError("No finite CLR element rows available.")
    log_x = np.log(clr_base)
    clr = log_x.sub(log_x.mean(axis=1), axis=0)
    ok = clr.replace([np.inf, -np.inf], np.nan).notna().all(axis=1)
    pc1 = np.full(len(df), np.nan)
    scaled = StandardScaler().fit_transform(clr.loc[ok, clr_elements].to_numpy(dtype=float))
    pc1_vals = PCA(n_components=1, random_state=0).fit_transform(scaled)[:, 0]
    orient_ref = out.loc[ok.to_numpy(), "Ti_Al"].to_numpy(dtype=float)
    corr = np.corrcoef(pc1_vals[np.isfinite(orient_ref)], orient_ref[np.isfinite(orient_ref)])[0, 1]
    if np.isfinite(corr) and corr < 0:
        pc1_vals = -pc1_vals
    pc1[np.flatnonzero(ok.to_numpy())] = pc1_vals
    out["PC1_CLR"] = pc1

    return out[["Depth", "PC1_CLR", "Ti_Al", "Ca_Ti", "Sr_Ba"]]


def first_zero_block_length(values: np.ndarray, max_lag: int = 200) -> tuple[int, int | None, str, np.ndarray]:
    x = np.asarray(values, dtype=float)
    x = x[np.isfinite(x)]
    if len(x) < 10:
        return 1, None, "too_few_points", np.array([1.0])
    x = x - np.nanmean(x)
    nlags = min(max_lag, len(x) - 2)
    acf_values = acf(x, nlags=nlags, fft=True, missing="drop")
    first = None
    for lag, val in enumerate(acf_values[1:], start=1):
        if np.isfinite(val) and val < 0:
            first = lag
            break
    if first is None:
        fallback = int(round(math.sqrt(len(x))))
        fallback = max(10, min(150, fallback))
        return fallback, None, "sqrt_n_fallback_no_acf_zero", acf_values
    return max(1, 5 * first), first, "acf_first_zero_x5", acf_values


def block_bootstrap_mean(values: np.ndarray, block_len: int, n_boot: int, rng: np.random.Generator) -> np.ndarray:
    x = np.asarray(values, dtype=float)
    x = x[np.isfinite(x)]
    n = len(x)
    if n == 0:
        return np.full(n_boot, np.nan)
    block_len = max(1, min(int(block_len), n))
    csum = np.concatenate([[0.0], np.cumsum(x)])
    max_start = n - block_len
    n_full = n // block_len
    rem = n % block_len
    totals = np.zeros(n_boot, dtype=float)
    if n_full:
        starts = rng.integers(0, max_start + 1, size=(n_boot, n_full))
        totals += (csum[starts + block_len] - csum[starts]).sum(axis=1)
    if rem:
        rem_max_start = n - rem
        starts = rng.integers(0, rem_max_start + 1, size=n_boot)
        totals += csum[starts + rem] - csum[starts]
    return totals / n


def bootstrap_delta(
    pre_values: np.ndarray,
    post_values: np.ndarray,
    block_len: int,
    n_boot: int,
    rng: np.random.Generator,
) -> np.ndarray:
    pre_means = block_bootstrap_mean(pre_values, block_len, n_boot, rng)
    post_means = block_bootstrap_mean(post_values, block_len, n_boot, rng)
    return post_means - pre_means


def segment_masks(depth: np.ndarray, boundaries: BoundarySet, config: SegmentConfig) -> tuple[np.ndarray, np.ndarray, float]:
    rec_span = boundaries.z_recovery_start_scan - boundaries.z_recovery_full_scan
    z_post_start = boundaries.z_recovery_start_scan - config.recovery_threshold * rec_span
    pre = depth > boundaries.z_onset_scan + config.buffer_m
    post = depth < z_post_start - config.buffer_m
    if config.pre_window is not None:
        lo, hi = sorted(config.pre_window)
        pre = pre & (depth >= lo) & (depth <= hi)
    if config.post_window is not None:
        lo, hi = sorted(config.post_window)
        post = post & (depth >= lo) & (depth <= hi)
    return pre, post, z_post_start


def classify_result(ci_low: float, ci_high: float, median_delta: float, sigma_pre: float, underpowered: bool) -> str:
    if underpowered:
        return "underpowered"
    if ci_low > 0 or ci_high < 0:
        return "persistent_shift"
    if np.isfinite(sigma_pre) and abs(median_delta) > 0.3 * sigma_pre:
        return "weak_persistent_or_uncertain"
    return "returned_to_pre_CIE"


def describe_span(depth: np.ndarray) -> float:
    d = depth[np.isfinite(depth)]
    if len(d) == 0:
        return 0.0
    return float(np.nanmax(d) - np.nanmin(d))


def run_single_proxy(
    data: pd.DataFrame,
    proxy: str,
    boundaries: BoundarySet,
    config: SegmentConfig,
    n_boot: int,
    rng: np.random.Generator,
    block_override: int | None = None,
) -> tuple[pd.DataFrame, dict[str, object], np.ndarray, tuple[np.ndarray, str, int | None]]:
    sub = data[["Depth", proxy]].replace([np.inf, -np.inf], np.nan).dropna().sort_values("Depth")
    depth = sub["Depth"].to_numpy(dtype=float)
    values = sub[proxy].to_numpy(dtype=float)
    pre_mask, post_mask, z_post_start = segment_masks(depth, boundaries, config)
    pre_values = values[pre_mask]
    post_values = values[post_mask]
    block_len_default, first_zero, method, acf_values = first_zero_block_length(values)
    block_len = int(block_override or block_len_default)
    delta = bootstrap_delta(pre_values, post_values, block_len, n_boot, rng)

    ci_low, ci_high = np.nanquantile(delta, [0.025, 0.975])
    med = float(np.nanmedian(delta))
    sigma_pre = float(np.nanstd(pre_values, ddof=1)) if len(pre_values) > 1 else np.nan
    post_span = describe_span(depth[post_mask])
    underpowered = len(post_values) < 300 or post_span < 1.0
    result = classify_result(float(ci_low), float(ci_high), med, sigma_pre, underpowered)

    row = {
        "proxy": proxy,
        "n_pre": len(pre_values),
        "n_post": len(post_values),
        "pre_depth_min": float(np.nanmin(depth[pre_mask])) if len(pre_values) else np.nan,
        "pre_depth_max": float(np.nanmax(depth[pre_mask])) if len(pre_values) else np.nan,
        "post_depth_min": float(np.nanmin(depth[post_mask])) if len(post_values) else np.nan,
        "post_depth_max": float(np.nanmax(depth[post_mask])) if len(post_values) else np.nan,
        "post_depth_span_m": post_span,
        "mu_pre": float(np.nanmean(pre_values)) if len(pre_values) else np.nan,
        "sigma_pre": sigma_pre,
        "mu_post": float(np.nanmean(post_values)) if len(post_values) else np.nan,
        "sigma_post": float(np.nanstd(post_values, ddof=1)) if len(post_values) > 1 else np.nan,
        "delta_mu_median": med,
        "delta_mu_ci_low": float(ci_low),
        "delta_mu_ci_high": float(ci_high),
        "zero_in_ci": bool(ci_low <= 0 <= ci_high),
        "abs_delta_over_sigma_pre": float(abs(med) / sigma_pre) if np.isfinite(sigma_pre) and sigma_pre else np.nan,
        "block_length_points": block_len,
        "block_length_default_points": block_len_default,
        "acf_first_zero_lag": first_zero,
        "block_length_method": method,
        "buffer_m": config.buffer_m,
        "recovery_threshold": config.recovery_threshold,
        "pre_window_min_m": config.pre_window[0] if config.pre_window is not None else np.nan,
        "pre_window_max_m": config.pre_window[1] if config.pre_window is not None else np.nan,
        "post_window_min_m": config.post_window[0] if config.post_window is not None else np.nan,
        "post_window_max_m": config.post_window[1] if config.post_window is not None else np.nan,
        "z_post_recovery_start_scan": z_post_start,
        "underpowered": underpowered,
        "result": result,
    }
    samples = pd.DataFrame({"proxy": proxy, "boot_id": np.arange(1, n_boot + 1), "delta_mu": delta})
    return samples, row, acf_values, (depth, values, first_zero)


def plot_acf(proxy: str, acf_values: np.ndarray, first_zero: int | None, block_len: int, out_path: Path) -> None:
    fig, ax = plt.subplots(figsize=(7, 3.8))
    ax.plot(np.arange(len(acf_values)), acf_values, color="#2f5d62", lw=1.5)
    ax.axhline(0, color="#777777", lw=0.8)
    if first_zero is not None:
        ax.axvline(first_zero, color="#b35638", ls="--", lw=1.0, label=f"first zero lag={first_zero}")
    ax.set_title(f"{proxy} ACF; block length={block_len} points")
    ax.set_xlabel("Lag (points)")
    ax.set_ylabel("ACF")
    if first_zero is not None:
        ax.legend(loc="best", fontsize=8)
    fig.tight_layout()
    fig.savefig(out_path)
    plt.close(fig)


def plot_proxy_result(
    proxy: str,
    data: pd.DataFrame,
    boundaries: BoundarySet,
    config: SegmentConfig,
    summary: dict[str, object],
    delta: np.ndarray,
    out_path: Path,
) -> None:
    sub = data[["Depth", proxy]].replace([np.inf, -np.inf], np.nan).dropna().sort_values("Depth")
    depth = sub["Depth"].to_numpy(dtype=float)
    values = sub[proxy].to_numpy(dtype=float)
    pre_mask, post_mask, z_post_start = segment_masks(depth, boundaries, config)

    fig, axes = plt.subplots(1, 2, figsize=(11, 4.2), gridspec_kw={"width_ratios": [1.25, 1]})
    ax = axes[0]
    ax.plot(depth, values, lw=0.6, color="#2f5d62", alpha=0.75)
    ax.scatter(depth[pre_mask], values[pre_mask], s=4, color="#2457a6", alpha=0.25, label="pre-CIE")
    ax.scatter(depth[post_mask], values[post_mask], s=4, color="#b35638", alpha=0.25, label="post-recovery")
    ax.axvline(boundaries.z_onset_scan, color="#2457a6", ls="--", lw=1.0)
    ax.axvline(z_post_start, color="#b35638", ls="--", lw=1.0)
    ax.invert_xaxis()
    ax.set_xlabel("Scan depth (m, deeper to left)")
    ax.set_ylabel(proxy)
    ax.set_title(f"{proxy} segment windows")
    ax.legend(loc="best", fontsize=8)

    axh = axes[1]
    axh.hist(delta[np.isfinite(delta)], bins=55, color="#8fb7a5", edgecolor="white", alpha=0.9)
    axh.axvline(0, color="#333333", lw=1.0)
    axh.axvline(summary["delta_mu_ci_low"], color="#b35638", ls="--", lw=1.0)
    axh.axvline(summary["delta_mu_ci_high"], color="#b35638", ls="--", lw=1.0)
    axh.axvline(summary["delta_mu_median"], color="#2f5d62", lw=1.4)
    axh.set_title(f"Delta mu bootstrap: {summary['result']}")
    axh.set_xlabel("mean(post) - mean(pre)")
    axh.set_ylabel("Bootstrap count")
    fig.tight_layout()
    fig.savefig(out_path)
    plt.close(fig)


def plot_panel(
    data: pd.DataFrame,
    summaries: pd.DataFrame,
    bootstrap: pd.DataFrame,
    boundaries: BoundarySet,
    config: SegmentConfig,
    out_path: Path,
) -> None:
    proxies = summaries["proxy"].tolist()
    fig, axes = plt.subplots(len(proxies), 2, figsize=(11, 3.0 * len(proxies)), gridspec_kw={"width_ratios": [1.25, 1]})
    if len(proxies) == 1:
        axes = np.array([axes])
    for row_idx, proxy in enumerate(proxies):
        row = summaries[summaries["proxy"] == proxy].iloc[0].to_dict()
        sub = data[["Depth", proxy]].replace([np.inf, -np.inf], np.nan).dropna().sort_values("Depth")
        depth = sub["Depth"].to_numpy(dtype=float)
        values = sub[proxy].to_numpy(dtype=float)
        pre_mask, post_mask, z_post_start = segment_masks(depth, boundaries, config)
        ax = axes[row_idx, 0]
        ax.plot(depth, values, lw=0.55, color="#2f5d62", alpha=0.75)
        ax.scatter(depth[pre_mask], values[pre_mask], s=3, color="#2457a6", alpha=0.18)
        ax.scatter(depth[post_mask], values[post_mask], s=3, color="#b35638", alpha=0.18)
        ax.axvline(boundaries.z_onset_scan, color="#2457a6", ls="--", lw=0.8)
        ax.axvline(z_post_start, color="#b35638", ls="--", lw=0.8)
        ax.invert_xaxis()
        ax.set_title(proxy)
        ax.set_xlabel("Scan depth (m)")
        ax.set_ylabel("Value")

        axh = axes[row_idx, 1]
        delta = bootstrap.loc[bootstrap["proxy"] == proxy, "delta_mu"].to_numpy(dtype=float)
        axh.hist(delta[np.isfinite(delta)], bins=45, color="#8fb7a5", edgecolor="white", alpha=0.9)
        axh.axvline(0, color="#333333", lw=0.9)
        axh.axvline(row["delta_mu_ci_low"], color="#b35638", ls="--", lw=0.9)
        axh.axvline(row["delta_mu_ci_high"], color="#b35638", ls="--", lw=0.9)
        axh.axvline(row["delta_mu_median"], color="#2f5d62", lw=1.2)
        axh.set_title(row["result"])
        axh.set_xlabel("Delta mu")
        axh.set_ylabel("Count")
    fig.tight_layout()
    fig.savefig(out_path)
    plt.close(fig)


def write_markdown_summary(out_path: Path, summaries: pd.DataFrame, boundaries: BoundarySet) -> None:
    cols = [
        "proxy",
        "mu_pre",
        "sigma_pre",
        "mu_post",
        "sigma_post",
        "delta_mu_median",
        "delta_mu_ci_low",
        "delta_mu_ci_high",
        "block_length_points",
        "result",
    ]
    table = summaries[cols].copy()
    for col in table.columns:
        if pd.api.types.is_float_dtype(table[col]):
            table[col] = table[col].map(lambda v: "" if pd.isna(v) else f"{v:.4g}")
    markdown_table = dataframe_to_markdown(table)
    first = summaries.iloc[0] if not summaries.empty else pd.Series(dtype=object)
    clip_lines = []
    if pd.notna(first.get("pre_window_min_m", np.nan)):
        clip_lines.append(
            f"- Pre-CIE clip window: {float(first['pre_window_min_m']):.3f}-{float(first['pre_window_max_m']):.3f} m"
        )
    if pd.notna(first.get("post_window_min_m", np.nan)):
        clip_lines.append(
            f"- Post-recovery clip window: {float(first['post_window_min_m']):.3f}-{float(first['post_window_max_m']):.3f} m"
        )
    text = [
        "# Persistence bootstrap summary",
        "",
        "Moving block bootstrap test for mean(post-recovery) - mean(pre-CIE).",
        "",
        f"- Boundary source: `{boundaries.source}`",
        f"- Boundary mode: `{boundaries.mode}`",
        f"- DTW mean offset used for sample-to-scan conversion: {boundaries.dtw_offset_mean_m:.4f} m",
        f"- Pre-CIE older/deep boundary used for the default window: {boundaries.z_onset_scan:.3f} m",
        f"- Middle/peak changepoint used for plotting context: {boundaries.z_peak_scan:.3f} m",
        f"- Recovery interpolation anchors: {boundaries.z_recovery_start_scan:.3f} to {boundaries.z_recovery_full_scan:.3f} m",
        f"- Boundary note: {boundaries.note}",
        *clip_lines,
        "",
        markdown_table,
        "",
        "Decision rules: CI excluding zero = persistent_shift; CI including zero and |median delta| > 0.3 sigma_pre = weak_persistent_or_uncertain; otherwise returned_to_pre_CIE. Underpowered post-recovery windows are downgraded.",
        "",
        "Caveats: this is a frequentist confidence interval on the mean shift only; PC1 sign was oriented to positive Ti/Al correlation for readability; this CSV does not contain the recovery-line slope parameters requested in the PDF, so the post-recovery threshold is approximated from ordered changepoint anchors.",
        "",
    ]
    out_path.write_text("\n".join(text), encoding="utf-8")


def dataframe_to_markdown(df: pd.DataFrame) -> str:
    display = df.astype(str)
    headers = list(display.columns)
    rows = display.values.tolist()
    widths = []
    for idx, header in enumerate(headers):
        values = [row[idx] for row in rows]
        widths.append(max(len(header), *(len(v) for v in values)))
    header_line = "| " + " | ".join(header.ljust(widths[i]) for i, header in enumerate(headers)) + " |"
    sep_line = "| " + " | ".join("-" * widths[i] for i in range(len(headers))) + " |"
    row_lines = [
        "| " + " | ".join(row[i].ljust(widths[i]) for i in range(len(headers))) + " |"
        for row in rows
    ]
    return "\n".join([header_line, sep_line, *row_lines])


def sensitivity_grid(
    data: pd.DataFrame,
    proxy: str,
    boundaries: BoundarySet,
    base_config: SegmentConfig,
    default_summary: dict[str, object],
    n_boot: int,
    rng: np.random.Generator,
) -> pd.DataFrame:
    rows = []
    default_block = int(default_summary["block_length_default_points"])
    for block_multiplier in [0.5, 1.0, 2.0]:
        for threshold in [0.5, 0.8, 0.95]:
            for buffer_m in [0.5]:
                block_len = max(1, int(round(default_block * block_multiplier)))
                _, summary, _, _ = run_single_proxy(
                    data,
                    proxy,
                    boundaries,
                    SegmentConfig(
                        buffer_m=buffer_m,
                        recovery_threshold=threshold,
                        pre_window=base_config.pre_window,
                        post_window=base_config.post_window,
                    ),
                    n_boot,
                    rng,
                    block_override=block_len,
                )
                summary["block_multiplier"] = block_multiplier
                rows.append(summary)
    for buffer_m in [0.2, 1.0]:
        _, summary, _, _ = run_single_proxy(
            data,
            proxy,
            boundaries,
            SegmentConfig(
                buffer_m=buffer_m,
                recovery_threshold=0.8,
                pre_window=base_config.pre_window,
                post_window=base_config.post_window,
            ),
            n_boot,
            rng,
            block_override=default_block,
        )
        summary["block_multiplier"] = 1.0
        rows.append(summary)
    return pd.DataFrame(rows)


def ensure_dirs(out_dir: Path) -> tuple[Path, Path]:
    fig_dir = out_dir / "figs"
    diag_dir = out_dir / "diagnostics"
    fig_dir.mkdir(parents=True, exist_ok=True)
    diag_dir.mkdir(parents=True, exist_ok=True)
    return fig_dir, diag_dir


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Run Paper 1 post-CIE persistence moving-block bootstrap tests.")
    parser.add_argument("--xrf", type=Path, default=DEFAULT_XRF, help="Cleaned 3 mm XRF CSV with Depth and element columns.")
    parser.add_argument("--cie-posterior", type=Path, default=DEFAULT_CIE_POSTERIOR, help="Task #1 CIE posterior CSV.")
    parser.add_argument("--scenario", default="main_68_76", help="CIE posterior scenario to use.")
    parser.add_argument("--stage-table", type=Path, default=DEFAULT_STAGE_TABLE, help="Carbonate CIE stage table fallback.")
    parser.add_argument("--dtw-summary", type=Path, default=DEFAULT_DTW_SUMMARY, help="DTW summary containing mean_signed_delta_cm.")
    parser.add_argument("--out-dir", type=Path, default=DEFAULT_OUT_DIR, help="Output directory.")
    parser.add_argument("--pre-window", nargs=2, type=float, metavar=("MIN_M", "MAX_M"), help="Optional finite pre-CIE depth clip.")
    parser.add_argument("--post-window", nargs=2, type=float, metavar=("MIN_M", "MAX_M"), help="Optional finite post-recovery depth clip.")
    parser.add_argument("--n-boot", type=int, default=10000, help="Bootstrap replicate count.")
    parser.add_argument("--seed", type=int, default=20260511, help="Random seed.")
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    fig_dir, diag_dir = ensure_dirs(args.out_dir)
    rng = np.random.default_rng(args.seed)

    boundaries = load_boundaries(args.cie_posterior, args.scenario, args.stage_table, args.dtw_summary)
    data = derive_proxy_table(args.xrf)
    data.to_csv(args.out_dir / "persistence_proxy_input.csv", index=False)

    default_config = SegmentConfig(
        buffer_m=0.5,
        recovery_threshold=0.8,
        pre_window=tuple(args.pre_window) if args.pre_window is not None else None,
        post_window=tuple(args.post_window) if args.post_window is not None else None,
    )
    proxies = ["PC1_CLR", "Ti_Al", "Ca_Ti", "Sr_Ba"]
    all_samples = []
    summary_rows = []

    for proxy in proxies:
        samples, summary, acf_values, (_, _, first_zero) = run_single_proxy(
            data, proxy, boundaries, default_config, args.n_boot, rng
        )
        all_samples.append(samples)
        summary_rows.append(summary)
        plot_acf(
            proxy,
            acf_values,
            int(first_zero) if first_zero is not None else None,
            int(summary["block_length_points"]),
            diag_dir / f"acf_{proxy}.pdf",
        )
        plot_proxy_result(
            proxy,
            data,
            boundaries,
            default_config,
            summary,
            samples["delta_mu"].to_numpy(dtype=float),
            fig_dir / f"persistence_{proxy}.pdf",
        )
        sens = sensitivity_grid(data, proxy, boundaries, default_config, summary, args.n_boot, rng)
        sens.to_csv(diag_dir / f"sensitivity_{proxy}.csv", index=False)

    bootstrap = pd.concat(all_samples, ignore_index=True)
    summaries = pd.DataFrame(summary_rows)
    bootstrap.to_csv(args.out_dir / "persistence_bootstrap_results.csv", index=False)
    summaries.to_csv(args.out_dir / "persistence_summary.csv", index=False)
    write_markdown_summary(args.out_dir / "persistence_summary.md", summaries, boundaries)
    plot_panel(data, summaries, bootstrap, boundaries, default_config, fig_dir / "persistence_panels.pdf")

    boundary_rows = pd.DataFrame(
        [
            {
                "source": boundaries.source,
                "mode": boundaries.mode,
                "dtw_offset_mean_m": boundaries.dtw_offset_mean_m,
                "z_onset_scan": boundaries.z_onset_scan,
                "z_peak_scan": boundaries.z_peak_scan,
                "z_recovery_start_scan": boundaries.z_recovery_start_scan,
                "z_recovery_full_scan": boundaries.z_recovery_full_scan,
                "default_buffer_m": default_config.buffer_m,
                "default_recovery_threshold": default_config.recovery_threshold,
                "pre_window_min_m": default_config.pre_window[0] if default_config.pre_window is not None else np.nan,
                "pre_window_max_m": default_config.pre_window[1] if default_config.pre_window is not None else np.nan,
                "post_window_min_m": default_config.post_window[0] if default_config.post_window is not None else np.nan,
                "post_window_max_m": default_config.post_window[1] if default_config.post_window is not None else np.nan,
                "note": boundaries.note,
            }
        ]
    )
    boundary_rows.to_csv(diag_dir / "segment_definitions.csv", index=False)
    print(f"Wrote persistence bootstrap outputs to: {args.out_dir}")


if __name__ == "__main__":
    main()
