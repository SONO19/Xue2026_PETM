#!/usr/bin/env python3
from __future__ import annotations

import shutil
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parents[1]

import numpy as np
import pandas as pd

from figure_style import COLORS, DATA_DIR, DEPTH_LIM_CORE, TEXT_WIDTH_MM, add_reference_line_labels, add_reference_lines, clean_depth_axis, minmax01, mm_to_inches, panel_label, save_figure, setup_style
from proxy_roles import PRIMARY_CHANGEPOINT_NAMES, PRIMARY_COLOR_BY_LABEL, PRIMARY_LABELS, PRIMARY_PROXIES
import matplotlib.pyplot as plt


FIG3_STAGE_FILLS = {
    "Recovery": "#94c985",
    "Core": "#e2c64f",
    "Peak": "#e57d67",
    "Onset": "#eda653",
    "POE": "#98c4e3",
}
FIG3_MAIN_STAGE_ALPHA = 0.18
FIG3_STAGE_STRIP_ALPHA = 0.48
FIG3_STAGE_LABELS = {
    "POE": "Pre-onset",
}
EVENT_STACK_PROXIES = [
    (proxy.label, proxy.fig3_col, proxy.color) for proxy in PRIMARY_PROXIES
]
SHIFT_PROXIES = [
    (proxy.label, proxy.fig3_col, proxy.color) for proxy in PRIMARY_PROXIES
]

CLUSTER_DIR = PROJECT_ROOT / "data" / "workflow" / "06_changepoint_cluster"
PRIMARY_CONISS_SEGMENTS = CLUSTER_DIR / "coniss_primary4_segments.csv"
PRIMARY_RRATEPOL_RANK = CLUSTER_DIR / "rratepol_primary4_roc_target_rank.csv"
PACKAGE_MAIN_DIR = PROJECT_ROOT / "outputs" / "main_figures"


def add_fig3_stage_bands(ax: plt.Axes, stages: pd.DataFrame, alpha: float = 0.34) -> None:
    for _, row in stages.iterrows():
        lo = min(float(row["top_depth_m"]), float(row["base_depth_m"]))
        hi = max(float(row["top_depth_m"]), float(row["base_depth_m"]))
        stage_short = str(row.get("stage_short", row.get("stage", "")))
        fill = FIG3_STAGE_FILLS.get(stage_short, str(row.get("fill", "#eeeeee")))
        ax.axhspan(lo, hi, color=fill, alpha=alpha, lw=0, zorder=0)


def add_stage_strip(ax: plt.Axes, stages: pd.DataFrame, alpha: float = 0.52) -> None:
    add_fig3_stage_bands(ax, stages, alpha=alpha)
    ax.set_xlim(0, 1)
    ax.set_ylim(*DEPTH_LIM_CORE)
    ax.set_xticks([])
    ax.set_yticks([])

    for _, row in stages.iterrows():
        mid = float(row["mid_depth_m"])
        if not DEPTH_LIM_CORE[1] <= mid <= DEPTH_LIM_CORE[0]:
            continue
        ax.annotate(
            FIG3_STAGE_LABELS.get(str(row["stage_short"]), str(row["stage_short"])),
            xy=(0.50, mid),
            xycoords=ax.get_yaxis_transform(),
            ha="center",
            va="center",
            fontsize=5.1,
            fontweight="bold",
            color="#333333",
            clip_on=False,
            zorder=6,
        )

    for spine in ["top", "right", "bottom", "left"]:
        ax.spines[spine].set_visible(False)


def plot_proxy_track(ax: plt.Axes, depth: pd.Series, values: pd.Series, title: str, color: str, lw: float = 0.45) -> None:
    ax.plot(values, depth, color=color, lw=lw, alpha=0.95)
    ax.axvline(0, color="#999999", lw=0.55)
    ax.set_xlim(-3.2, 3.2)
    ax.set_title(title)
    clean_depth_axis(ax, DEPTH_LIM_CORE, ylabel=False)


def plot_event_proxy_stack(fig: plt.Figure, outer_spec, stages: pd.DataFrame) -> None:
    iso = pd.read_csv(DATA_DIR / "fig2_carbonate_isotope_60_80m.csv")
    xrf = pd.read_csv(DATA_DIR / "fig2_xrf_processed_raw_60_80m.csv")
    scan_ms = pd.read_csv(DATA_DIR / "fig2_scan_ms_processed_raw_60_80m.csv")

    iso = iso[iso["Depth_sample"].between(65, 78)].copy()
    xrf = xrf[xrf["Depth"].between(65, 78)].copy()
    scan_ms = scan_ms[scan_ms["Depth"].between(65, 78)].copy()

    gs = outer_spec.subgridspec(
        1,
        7,
        width_ratios=[1.15, 1.0, 1.0, 1.0, 1.0, 1.0, 0.66],
        wspace=0.18,
    )
    axes = [fig.add_subplot(gs[0, i]) for i in range(6)]
    ax_stage = fig.add_subplot(gs[0, 6])

    for ax in axes:
        add_fig3_stage_bands(ax, stages, alpha=FIG3_MAIN_STAGE_ALPHA)
        add_reference_lines(ax)
    add_stage_strip(ax_stage, stages, alpha=FIG3_STAGE_STRIP_ALPHA)

    axes[0].plot(iso["d13C_bulk"], iso["Depth_sample"], color=COLORS["carbon"], lw=1.05)
    axes[0].scatter(iso["d13C_bulk"], iso["Depth_sample"], color=COLORS["carbon"], s=8, zorder=3)
    axes[0].set_title("Carbonate\n$\\delta^{13}$C")
    axes[0].set_xlabel("\u2030 (VPDB)")
    axes[0].set_xlim(-3.0, 3.0)
    clean_depth_axis(axes[0], DEPTH_LIM_CORE, ylabel=True)
    add_reference_line_labels(axes[0])
    panel_label(axes[0], "a", x=-0.28)

    for ax, (title, col, color) in zip(axes[1:4], EVENT_STACK_PROXIES[:3]):
        plot_proxy_track(ax, xrf["Depth"], xrf[col], title, color)

    plot_proxy_track(axes[4], scan_ms["Depth"], scan_ms["std_MS_scan_raw"], "Scan MS", COLORS["ms"], lw=0.42)
    pc1_title, pc1_col, pc1_color = EVENT_STACK_PROXIES[3]
    plot_proxy_track(axes[5], xrf["Depth"], xrf[pc1_col], pc1_title, pc1_color)

    left = axes[1].get_position().x0
    right = axes[5].get_position().x1
    y = axes[1].get_position().y0 - 0.038
    fig.text((left + right) / 2, y, "standardized proxy value (z score)", ha="center", va="center", fontsize=7)


def proxy_shift_scores() -> dict[str, pd.DataFrame]:
    xrf = pd.read_csv(DATA_DIR / "fig2_xrf_processed_raw_60_80m.csv")
    xrf = xrf[xrf["Depth"].between(65, 78)].copy()
    centers = np.round(np.arange(65.55, 77.451, 0.05), 3)
    out: dict[str, pd.DataFrame] = {}

    for label, col, _color in SHIFT_PROXIES:
        rows = []
        for center in centers:
            shallow = xrf[(xrf["Depth"] >= center - 0.55) & (xrf["Depth"] < center - 0.05)][col]
            deep = xrf[(xrf["Depth"] > center + 0.05) & (xrf["Depth"] <= center + 0.55)][col]
            if len(shallow) < 20 or len(deep) < 20:
                score = np.nan
            else:
                score = abs(float(np.nanmedian(shallow)) - float(np.nanmedian(deep)))
            rows.append({"center_depth_m": center, "score": score})

        scores = pd.DataFrame(rows)
        scores["score_smooth"] = scores["score"].rolling(9, center=True, min_periods=3).median()
        scores["score01"] = minmax01(scores["score_smooth"])
        out[label] = scores

    return out


def plot_proxy_shift_intensity(ax: plt.Axes, stages: pd.DataFrame, scores_by_proxy: dict[str, pd.DataFrame]) -> None:
    add_fig3_stage_bands(ax, stages, alpha=FIG3_MAIN_STAGE_ALPHA)
    add_reference_lines(ax)

    for label, _col, color in SHIFT_PROXIES:
        sub = scores_by_proxy[label].sort_values("center_depth_m")
        ax.plot(sub["score01"], sub["center_depth_m"], color=color, lw=1.12, label=label)

    ax.set_xlim(-0.02, 1.03)
    ax.set_xlabel("0-1 scaled local median shift")
    ax.set_title("Proxy-wise transition intensity", pad=18)
    clean_depth_axis(ax, DEPTH_LIM_CORE, ylabel=True)
    add_reference_line_labels(ax)
    ax.legend(
        loc="lower center",
        bbox_to_anchor=(0.5, 1.010),
        frameon=False,
        ncol=4,
        handlelength=1.6,
        columnspacing=0.9,
        borderaxespad=0.0,
    )
    panel_label(ax, "b")


def add_stage_bands_depth_x(ax: plt.Axes, stages: pd.DataFrame, alpha: float = 0.18) -> None:
    for _, row in stages.iterrows():
        lo = min(float(row["top_depth_m"]), float(row["base_depth_m"]))
        hi = max(float(row["top_depth_m"]), float(row["base_depth_m"]))
        ax.axvspan(lo, hi, color=str(row.get("fill", "#eeeeee")), alpha=alpha, lw=0, zorder=0)


def primary_coniss_depth() -> float:
    if not PRIMARY_CONISS_SEGMENTS.exists():
        return np.nan
    segments = pd.read_csv(PRIMARY_CONISS_SEGMENTS)
    near = segments.dropna(subset=["boundary_depth_m"])
    near = near[near["k"].between(2, 8) & near["boundary_depth_m"].between(71.0, 74.0)]
    if near.empty:
        return np.nan
    return float(near["boundary_depth_m"].median())


def primary_rratepol_depth() -> tuple[float, float]:
    if not PRIMARY_RRATEPOL_RANK.exists():
        return np.nan, np.nan
    rank = pd.read_csv(PRIMARY_RRATEPOL_RANK)
    if rank.empty:
        return np.nan, np.nan
    row = rank.iloc[0]
    return float(row["petm_peak_depth_m"]), float(row["petm_peak_percentile"])


def plot_transition_estimates(ax: plt.Axes, stages: pd.DataFrame, cp: pd.DataFrame, scores_by_proxy: dict[str, pd.DataFrame]) -> None:
    proxy_order = PRIMARY_LABELS
    cp_map = {proxy.label: proxy.changepoint_proxy for proxy in PRIMARY_PROXIES}
    color_map = PRIMARY_COLOR_BY_LABEL

    cp_use = cp[cp["method"].eq("PELT_mean_MBIC") & cp["proxy"].isin(PRIMARY_CHANGEPOINT_NAMES)].copy()
    cp_use = cp_use[cp_use["changepoint_depth_m"].between(71.8, 72.9)].copy()
    pelt_by_proxy = {label: np.nan for label in proxy_order}
    for label, proxy_name in cp_map.items():
        values = cp_use.loc[cp_use["proxy"].eq(proxy_name), "changepoint_depth_m"].dropna()
        if not values.empty:
            pelt_by_proxy[label] = float(values.iloc[0])

    peak_by_proxy = {}
    for label in proxy_order:
        scores = scores_by_proxy[label]
        near = scores[scores["center_depth_m"].between(71.8, 72.9)]
        if near.empty:
            continue
        row = near.loc[near["score01"].idxmax()]
        peak_by_proxy[label] = float(row["center_depth_m"])

    ax.axhspan(72.0, 73.0, color="#f3b7a7", alpha=0.18, lw=0, zorder=0)
    ax.axhline(72.15, color="#222222", lw=0.7, ls=(0, (3, 3)), zorder=1)

    coniss_depth = primary_coniss_depth()
    if np.isfinite(coniss_depth):
        ax.hlines(
            coniss_depth,
            -0.45,
            len(proxy_order) - 0.55,
            color="#178f55",
            lw=1.05,
            ls=(0, (3, 2)),
            zorder=2,
        )

    rratepol_depth, _ = primary_rratepol_depth()
    if np.isfinite(rratepol_depth):
        ax.hlines(
            rratepol_depth,
            -0.45,
            len(proxy_order) - 0.55,
            color="#9f3f2a",
            lw=1.05,
            ls=(0, (1.5, 2.0)),
            zorder=2,
        )

    for xpos, label in enumerate(proxy_order):
        color = color_map[label]
        pelt_depth = pelt_by_proxy.get(label, np.nan)
        peak_depth = peak_by_proxy.get(label, np.nan)
        if np.isfinite(pelt_depth):
            ax.scatter(xpos - 0.06, pelt_depth, s=30, color=color, edgecolor="white", linewidth=0.45, zorder=4)
        if np.isfinite(peak_depth):
            ax.scatter(xpos + 0.06, peak_depth, marker="D", s=36, facecolor="white", edgecolor=color, linewidth=1.0, zorder=5)

    ax.set_xticks(range(len(proxy_order)))
    ax.set_xticklabels(proxy_order)
    ax.set_xlim(-0.55, len(proxy_order) - 0.45)
    ax.set_ylim(73.15, 71.45)
    ax.set_ylabel("Depth (m)")
    ax.grid(False)
    ax.scatter([], [], marker="D", s=36, facecolor="white", edgecolor="#555555", linewidth=1.0, label="Local-shift peak")
    ax.scatter([], [], s=30, color="#555555", edgecolor="white", linewidth=0.45, label="PELT changepoint")
    ax.plot([], [], color="#178f55", lw=1.05, ls=(0, (3, 2)), label="Stratigraphically constrained clustering")
    ax.plot([], [], color="#9f3f2a", lw=1.05, ls=(0, (1.5, 2.0)), label="RRatepol RoC peak")
    ax.set_title("Four-method transition-depth estimates")
    ax.legend(
        loc="upper left",
        frameon=True,
        facecolor="white",
        edgecolor="none",
        framealpha=0.86,
        fontsize=5.6,
        handlelength=1.45,
        borderpad=0.25,
        labelspacing=0.28,
    )
    for spine in ["top", "right"]:
        ax.spines[spine].set_visible(False)
    panel_label(ax, "c")


def main() -> None:
    setup_style()
    stages = pd.read_csv(DATA_DIR / "fig3_cie_stage_bands_review_v1.csv")
    cp = pd.read_csv(DATA_DIR / "fig3_single_changepoints_65_78m.csv")
    scores_by_proxy = proxy_shift_scores()

    fig = plt.figure(figsize=mm_to_inches(TEXT_WIDTH_MM, 164))
    outer = fig.add_gridspec(2, 1, height_ratios=[1.03, 1.0], hspace=0.38)

    plot_event_proxy_stack(fig, outer[0], stages)

    bottom = outer[1].subgridspec(1, 2, width_ratios=[1.16, 1.0], wspace=0.28)
    b_group = bottom[0, 0].subgridspec(1, 2, width_ratios=[1.0, 0.24], wspace=0.035)
    ax_b = fig.add_subplot(b_group[0, 0])
    ax_b_stage = fig.add_subplot(b_group[0, 1])
    ax_c = fig.add_subplot(bottom[0, 1])
    plot_proxy_shift_intensity(ax_b, stages, scores_by_proxy)
    add_stage_strip(ax_b_stage, stages, alpha=FIG3_STAGE_STRIP_ALPHA)
    plot_transition_estimates(ax_c, stages, cp, scores_by_proxy)

    save_figure(fig, "fig3_transition_convergence_v2")
    PACKAGE_MAIN_DIR.mkdir(parents=True, exist_ok=True)
    for suffix in ("pdf", "png"):
        src = DATA_DIR.parents[1] / "outputs" / "figures" / f"fig3_transition_convergence_v2.{suffix}"
        shutil.copy2(src, PACKAGE_MAIN_DIR / src.name)
    plt.close(fig)


if __name__ == "__main__":
    main()
