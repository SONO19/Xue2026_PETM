#!/usr/bin/env python3
"""
Supplementary Fig. 3 - PELT changepoint sensitivity.

Caption draft:
Supplementary Fig. 3. PELT changepoint sensitivity. a, Standardized smoothed
proxy profiles and PELT mean-shift segment means for Ti/Ca, Rb/Sr, Ca/Sr,
scanning magnetic susceptibility and PC1. Horizontal lines mark detected
changepoints, with PETM-window changepoints highlighted.
"""
from __future__ import annotations

import os
import sys
from pathlib import Path

SCRIPT_DIR = Path(__file__).resolve().parent
PROJECT_ROOT = Path(__file__).resolve().parents[1]
FIGURE_PACKAGE = PROJECT_ROOT
STYLE_DIR = PROJECT_ROOT / "scripts_figures"
sys.path.insert(0, str(STYLE_DIR))

mpl_cache = PROJECT_ROOT / "outputs" / ".cache" / "matplotlib"
mpl_cache.mkdir(parents=True, exist_ok=True)
os.environ.setdefault("MPLCONFIGDIR", str(mpl_cache))

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from figure_style import COLORS, TEXT_WIDTH_MM, mm_to_inches, panel_label, setup_style


ARCHIVE_WORKFLOW = PROJECT_ROOT / "data" / "workflow"
CURRENT_WORKFLOW = PROJECT_ROOT / "data" / "workflow"
WORKFLOW_DIR = PROJECT_ROOT / "data" / "workflow"

PROXY_DIR = PROJECT_ROOT / "data" / "workflow" / "02_proxy"
CLUSTER_DIR = PROJECT_ROOT / "data" / "workflow" / "06_changepoint_cluster"
OUT_DIR = PROJECT_ROOT / "outputs" / "figures"
FIGURE_DATA_DIR = PROJECT_ROOT / "data" / "active_si_figure_data"
OUT_STEM = 'Supplementary_Fig4_pelt_changepoint_sensitivity'

CORE_DATA = PROXY_DIR / "analysis_proxy_core_5cm.csv"
STANDARD_CPTS = CLUSTER_DIR / "core_proxy_single_changepoints.csv"
RAW_CPTS = CLUSTER_DIR / "si_pelt_raw_proxy_changepoint_sensitivity_changepoints.csv"

ANALYSIS_INTERVAL = (6.45, 125.0)
PETM_INTERVAL = (65.0, 78.0)
NEAR_INTERVAL = (70.0, 75.0)

PROFILE_PROXIES = [
    ("log10(Ti/Ca)", "z_Ti_Ca_smooth", "Ti/Ca", COLORS["ti"]),
    ("log10(Rb/Sr)", "z_Rb_Sr_smooth", "Rb/Sr", COLORS["sr"]),
    ("log10(Ca/Sr)", "z_Ca_Sr_smooth", "Ca/Sr", COLORS["ca"]),
    ("MS scan (z)", "z_MS_smooth", "Scan MS", COLORS["ms"]),
    ("PC1 original", "z_PC1_smooth", "PC1", COLORS["pc1"]),
]

SENSITIVITY_ORDER = [
    ("log10(Ti/Ca)", "Ti/Ca", COLORS["ti"]),
    ("log10(Rb/Sr)", "Rb/Sr", COLORS["sr"]),
    ("log10(Ca/Sr)", "Ca/Sr", COLORS["ca"]),
    ("MS scan (z)", "Scan MS", COLORS["ms"]),
    ("PC1 original", "PC1", COLORS["pc1"]),
]

PROFILE_LOOKUP = {proxy: (col, label, color) for proxy, col, label, color in PROFILE_PROXIES}
SENS_LABELS = {proxy: label for proxy, label, _color in SENSITIVITY_ORDER}
SENS_COLORS = {proxy: color for proxy, _label, color in SENSITIVITY_ORDER}


def clean_axes(ax: plt.Axes) -> None:
    ax.grid(False)
    ax.tick_params(axis="both", length=2.0, pad=1.4)
    for spine in ["top", "right"]:
        ax.spines[spine].set_visible(False)
    for spine in ["left", "bottom"]:
        ax.spines[spine].set_linewidth(0.65)


def add_petm_band(ax: plt.Axes) -> None:
    ax.axhspan(*PETM_INTERVAL, color="#f3b7a7", alpha=0.16, lw=0, zorder=0)


def segment_bounds(cp_depths: np.ndarray) -> np.ndarray:
    return np.array([ANALYSIS_INTERVAL[0], *cp_depths, ANALYSIS_INTERVAL[1]], dtype=float)


def plot_profile(ax: plt.Axes, core: pd.DataFrame, cpts: pd.DataFrame, proxy: str, col: str, label: str, color: str) -> None:
    data = core[["Depth", col]].dropna().sort_values("Depth")
    cp_depths = (
        cpts.loc[cpts["proxy"].eq(proxy), "changepoint_depth_m"]
        .dropna()
        .astype(float)
        .sort_values()
        .to_numpy()
    )
    add_petm_band(ax)
    ax.plot(data[col], data["Depth"], color=color, lw=0.62, alpha=0.78, zorder=2)
    for lo, hi in zip(segment_bounds(cp_depths)[:-1], segment_bounds(cp_depths)[1:]):
        mask = data["Depth"].between(lo, hi, inclusive="both")
        mean_value = data.loc[mask, col].mean()
        if np.isfinite(mean_value):
            ax.plot([mean_value, mean_value], [lo, hi], color="#111111", lw=1.05, alpha=0.80, zorder=4)

    for depth_m in cp_depths:
        in_petm = PETM_INTERVAL[0] <= depth_m <= PETM_INTERVAL[1]
        ax.axhline(
            depth_m,
            color=COLORS["carbon"] if in_petm else "#b6b6b6",
            lw=0.85 if in_petm else 0.45,
            alpha=0.90 if in_petm else 0.56,
            zorder=3,
        )

    ax.axvline(0, color="#d0d0d0", lw=0.45, zorder=1)
    ax.set_xlim(-3.2, 3.0)
    ax.set_ylim(ANALYSIS_INTERVAL[1], ANALYSIS_INTERVAL[0])
    ax.set_xlabel("z score")
    ax.set_title(label, pad=7)
    clean_axes(ax)


def sensitivity_points(std_cpts: pd.DataFrame, raw_cpts: pd.DataFrame) -> pd.DataFrame:
    rows = []
    std = std_cpts[
        std_cpts["method"].eq("PELT_mean_MBIC")
        & std_cpts["proxy"].isin(SENS_LABELS)
        & std_cpts["changepoint_depth_m"].between(*NEAR_INTERVAL)
    ].copy()
    for _, row in std.iterrows():
        rows.append(
            {
                "proxy": row["proxy"],
                "label": SENS_LABELS[row["proxy"]],
                "depth": float(row["changepoint_depth_m"]),
                "analysis": "standardized",
                "color": SENS_COLORS[row["proxy"]],
            }
        )

    raw_keep = {"log10(Ti/Ca)", "log10(Rb/Sr)", "log10(Ca/Sr)", "PC1 original"}
    raw = raw_cpts[
        raw_cpts["error"].isna()
        & raw_cpts["proxy"].isin(raw_keep)
        & raw_cpts["changepoint_depth_m"].between(*NEAR_INTERVAL)
    ].copy()
    for _, row in raw.iterrows():
        rows.append(
            {
                "proxy": row["proxy"],
                "label": SENS_LABELS[row["proxy"]],
                "depth": float(row["changepoint_depth_m"]),
                "analysis": "raw proxy",
                "color": SENS_COLORS[row["proxy"]],
            }
        )
    return pd.DataFrame(rows)


def plot_sensitivity(ax: plt.Axes, points: pd.DataFrame) -> None:
    ordered = [proxy for proxy, _label, _color in SENSITIVITY_ORDER]
    y_lookup = {proxy: i for i, proxy in enumerate(ordered)}
    ax.axvspan(72.0, 73.0, color="#f3b7a7", alpha=0.16, lw=0, zorder=0)
    for proxy in ordered:
        ax.axhline(y_lookup[proxy], color="#eeeeee", lw=0.45, zorder=0)

    for analysis, marker, size, fill in [("standardized", "o", 38, True), ("raw proxy", "^", 42, False)]:
        sub = points[points["analysis"].eq(analysis)]
        if sub.empty:
            continue
        facecolors = sub["color"].to_list() if fill else "white"
        ax.scatter(
            sub["depth"],
            [y_lookup[p] for p in sub["proxy"]],
            s=size,
            marker=marker,
            facecolors=facecolors,
            edgecolors=sub["color"].to_list(),
            linewidth=0.75,
            alpha=0.95,
            label=analysis,
            zorder=3,
        )

    ax.set_xlim(*NEAR_INTERVAL)
    ax.set_xticks([70, 71, 72, 73, 74, 75])
    ax.set_yticks(np.arange(len(ordered)), [SENS_LABELS[p] for p in ordered])
    ax.invert_yaxis()
    ax.set_xlabel("Changepoint depth (m)")
    ax.set_title("Sensitivity", pad=7)
    ax.legend(frameon=False, loc="upper right", fontsize=6.1, handletextpad=0.35)
    clean_axes(ax)


def write_summary(points: pd.DataFrame) -> None:
    FIGURE_DATA_DIR.mkdir(parents=True, exist_ok=True)
    points.to_csv(FIGURE_DATA_DIR / f"{OUT_STEM}_near_transition_points.csv", index=False)


def main() -> None:
    setup_style()
    core = pd.read_csv(CORE_DATA)
    core = core[core["Depth"].between(*ANALYSIS_INTERVAL)].copy()
    std_cpts = pd.read_csv(STANDARD_CPTS)
    std_cpts = std_cpts[std_cpts["method"].eq("PELT_mean_MBIC")].copy()

    fig = plt.figure(figsize=mm_to_inches(TEXT_WIDTH_MM, 116))
    gs = fig.add_gridspec(1, 5, wspace=0.34)
    profile_axes = [fig.add_subplot(gs[0, i]) for i in range(5)]

    for i, (proxy, col, label, color) in enumerate(PROFILE_PROXIES):
        plot_profile(profile_axes[i], core, std_cpts, proxy, col, label, color)
        if i == 0:
            profile_axes[i].set_ylabel("Depth (m)")
        else:
            profile_axes[i].tick_params(axis="y", labelleft=False)

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUT_DIR / f"{OUT_STEM}.pdf", bbox_inches="tight")
    fig.savefig(OUT_DIR / f"{OUT_STEM}.png", dpi=300, bbox_inches="tight")
    plt.close(fig)

    print(f"Wrote {OUT_DIR / (OUT_STEM + '.pdf')}")
    print(f"Wrote {OUT_DIR / (OUT_STEM + '.png')}")


if __name__ == "__main__":
    main()
