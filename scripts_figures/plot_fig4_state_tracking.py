#!/usr/bin/env python3
from __future__ import annotations

import os
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parents[1]
STYLE_DIR = PROJECT_ROOT / "scripts_figures"
sys.path.insert(0, str(STYLE_DIR))

mpl_cache = PROJECT_ROOT / ".cache" / "matplotlib"
mpl_cache.mkdir(parents=True, exist_ok=True)
os.environ.setdefault("MPLCONFIGDIR", str(mpl_cache))

from figure_style import (
    COLORS,
    DATA_DIR,
    DEPTH_LIM_FORCED,
    TEXT_WIDTH_MM,
    add_reference_lines,
    add_stage_bands,
    clean_depth_axis,
    mm_to_inches,
    panel_label,
    save_figure,
    setup_style,
)
import matplotlib.pyplot as plt


STAGES_FILE = "fig3_cie_stage_bands_review_v1.csv"
SEGMENT_LABELS = {"POE": "Pre-onset"}
STAGE_ORDER = ["Recovery", "Core", "Peak", "Onset", "POE"]
STAGE_DISPLAY = {"POE": "Pre-onset"}
COMMON_PROXIES = [
    ("Ti/Ca", "z_Ti_Ca", COLORS["ti"]),
    ("Rb/Sr", "z_Rb_Sr", COLORS["sr"]),
    ("Ca/Sr", "z_Ca_Sr", COLORS["ca"]),
    ("PC1", "z_PC1", COLORS["pc1"]),
]


def load_review_stages() -> pd.DataFrame:
    stages = pd.read_csv(DATA_DIR / STAGES_FILE)
    stages["display_stage"] = stages["stage_short"].map(SEGMENT_LABELS).fillna(stages["stage_short"])
    return stages


def compute_common_proxy_departures(proxy_df: pd.DataFrame) -> pd.DataFrame:
    df = proxy_df[proxy_df["Depth"].between(60.0, 90.0)].copy()
    baseline = df[df["Depth"].between(75.5, 90.0)]
    rows = []

    for label, col, _color in COMMON_PROXIES:
        base = baseline.dropna(subset=[col])
        use = df.dropna(subset=[col])
        if len(base) < 2 or use.empty:
            continue
        baseline_mean = float(base[col].mean())
        baseline_std = float(base[col].std(ddof=1))
        departure = (use[col] - baseline_mean) / baseline_std if baseline_std else use[col] * np.nan
        rows.append(
            pd.DataFrame(
                {
                    "Depth": use["Depth"].to_numpy(float),
                    "proxy": label,
                    "observed_z": use[col].to_numpy(float),
                    "baseline_mean": baseline_mean,
                    "baseline_std": baseline_std,
                    "departure": departure.to_numpy(float),
                }
            )
        )

    return pd.concat(rows, ignore_index=True)


def recompute_stage_departures(departures: pd.DataFrame, stages: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for proxy, sub_proxy in departures.groupby("proxy"):
        sub_proxy = sub_proxy.dropna(subset=["Depth", "departure"]).copy()
        for _, stage in stages.iterrows():
            lo = min(float(stage["top_depth_m"]), float(stage["base_depth_m"]))
            hi = max(float(stage["top_depth_m"]), float(stage["base_depth_m"]))
            sub = sub_proxy[(sub_proxy["Depth"] >= lo) & (sub_proxy["Depth"] < hi)]
            if sub.empty:
                continue
            rows.append(
                {
                    "proxy": proxy,
                    "stage_short": str(stage["stage_short"]),
                    "display_stage": str(stage["display_stage"]),
                    "stage_mid_m": float(stage["mid_depth_m"]),
                    "mean_departure": float(sub["departure"].mean()),
                    "n": int(len(sub)),
                }
            )
    return pd.DataFrame(rows)


def plot_persistence(ax: plt.Axes, proxy_df: pd.DataFrame) -> None:
    pre_window = (75.5, 90.0)
    post_window = (65.0, 71.4)
    rows = []
    for label, col, _color in COMMON_PROXIES:
        pre = proxy_df[proxy_df["Depth"].between(*pre_window)][col].dropna()
        post = proxy_df[proxy_df["Depth"].between(*post_window)][col].dropna()
        if pre.empty or post.empty:
            continue
        rows.append({"label": label, "pre_mean": float(pre.mean()), "post_mean": float(post.mean())})

    summary = pd.DataFrame(rows)
    y = np.arange(len(summary))
    for yi, row in summary.iterrows():
        ax.annotate(
            "",
            xy=(row["post_mean"], yi),
            xytext=(row["pre_mean"], yi),
            arrowprops={"arrowstyle": "->", "lw": 0.8, "color": "#777777", "shrinkA": 5, "shrinkB": 5},
            zorder=2,
        )
    ax.scatter(summary["pre_mean"], y, s=28, facecolor="white", edgecolor="#333333", linewidth=0.9, label="pre-CIE ref.", zorder=3)
    ax.scatter(
        summary["post_mean"],
        y,
        s=31,
        color=COLORS["pos"],
        edgecolor="white",
        linewidth=0.5,
        label="upper comparison",
        zorder=4,
    )

    ax.set_yticks(y)
    ax.set_yticklabels(summary["label"])
    ax.set_ylim(len(summary) - 0.5, -0.5)
    xmin = float(min(summary["pre_mean"].min(), summary["post_mean"].min())) - 0.55
    xmax = float(max(summary["pre_mean"].max(), summary["post_mean"].max())) + 0.55
    ax.set_xlim(xmin, xmax)
    ax.axvline(0, color="#333333", lw=0.7)
    ax.set_xlabel("Mean standardized proxy value")
    ax.set_title("Pre-CIE ref. 75.5-90 m vs\nupper comparison 65.0-71.4 m", fontsize=7.1, pad=4)
    ax.legend(loc="upper left", frameon=False, handlelength=1.1, fontsize=6.0)
    ax.grid(False)
    for spine in ["top", "right"]:
        ax.spines[spine].set_visible(False)


def plot_stage_departure_index(ax: plt.Axes, stage_departures: pd.DataFrame) -> None:
    y_map = {stage: i for i, stage in enumerate(STAGE_ORDER)}
    stage_summary = (
        stage_departures.assign(abs_departure=lambda d: d["mean_departure"].abs())
        .groupby("stage_short", as_index=False)
        .agg(mean_abs_departure=("abs_departure", "mean"))
    )
    stage_summary["y"] = stage_summary["stage_short"].map(y_map)

    use = stage_summary.sort_values("y")
    ax.plot(use["mean_abs_departure"], use["y"], color=COLORS["pos"], lw=1.1, zorder=3)
    ax.scatter(use["mean_abs_departure"], use["y"], s=36, color=COLORS["pos"], edgecolor="white", linewidth=0.55, zorder=4)

    ax.set_yticks(range(len(STAGE_ORDER)))
    ax.set_yticklabels([STAGE_DISPLAY.get(s, s) for s in STAGE_ORDER])
    ax.set_ylim(len(STAGE_ORDER) - 0.5, -0.5)
    ax.set_xlim(0, max(6.5, float(use["mean_abs_departure"].max()) + 0.7))
    ax.set_xlabel("Mean |departure| (σ)")
    ax.set_title("Departure through stages")
    ax.grid(False)
    ax.scatter([], [], s=36, color=COLORS["pos"], edgecolor="white", linewidth=0.55, label="stage mean")
    ax.legend(loc="lower right", frameon=False)
    for spine in ["top", "right"]:
        ax.spines[spine].set_visible(False)


def plot_proxy_departure_paths(ax: plt.Axes, stage_departures: pd.DataFrame) -> None:
    y_map = {stage: i for i, stage in enumerate(STAGE_ORDER)}
    color_map = {label: color for label, _col, color in COMMON_PROXIES}

    ax.axvline(0, color="#333333", lw=0.75)
    for label, _col, _color in COMMON_PROXIES:
        sub = stage_departures[stage_departures["proxy"].eq(label)].copy()
        sub["y"] = sub["stage_short"].map(y_map)
        sub = sub.dropna(subset=["y"]).sort_values("y")
        ax.plot(sub["mean_departure"], sub["y"], color=color_map[label], lw=1.0, marker="o", ms=3.2, label=label)

    ax.set_yticks(range(len(STAGE_ORDER)))
    ax.set_yticklabels([STAGE_DISPLAY.get(s, s) for s in STAGE_ORDER])
    ax.set_ylim(len(STAGE_ORDER) - 0.5, -0.5)
    ax.set_xlabel("Mean departure (σ)")
    ax.set_title("Proxy-specific departure paths")
    ax.grid(False)
    ax.legend(loc="lower left", frameon=False, handlelength=1.4)
    for spine in ["top", "right"]:
        ax.spines[spine].set_visible(False)


def add_baseline_window_bracket(ax: plt.Axes) -> None:
    y0, y1 = 75.5, 90.0
    x = 1.01
    cap0, cap1 = 1.0, 1.02
    transform = ax.get_yaxis_transform()
    bracket_color = "#9a9a9a"

    ax.plot([x, x], [y0, y1], color=bracket_color, lw=1.1, transform=transform, clip_on=False, zorder=5)
    ax.plot([cap0, cap1], [y0, y0], color=bracket_color, lw=1.1, transform=transform, clip_on=False, zorder=5)
    ax.plot([cap0, cap1], [y1, y1], color=bracket_color, lw=1.1, transform=transform, clip_on=False, zorder=5)
    ax.text(
        1.095,
        (y0 + y1) / 2,
        "baseline window\n75.5-90 m",
        transform=transform,
        rotation=270,
        ha="center",
        va="center",
        fontsize=5.8,
        color="#777777",
        bbox={"boxstyle": "square,pad=0.12", "fc": "white", "ec": "none", "alpha": 0.86},
        clip_on=False,
        zorder=6,
    )


def plot_depth_profile(
    ax: plt.Axes,
    departures: pd.DataFrame,
    stages: pd.DataFrame,
    proxy: str,
    color: str,
    *,
    ylabel: bool,
    baseline_bracket: bool = False,
    show_stage_bands: bool = False,
) -> None:
    if show_stage_bands:
        add_stage_bands(ax, stages, alpha=0.13)
    ax.axvspan(-2, 2, color="#e8e8e8", alpha=0.4, lw=0, zorder=0.2)
    add_reference_lines(ax)
    sub = departures[departures["proxy"].eq(proxy)].dropna(subset=["Depth", "departure"]).sort_values("Depth")
    ax.plot(sub["departure"], sub["Depth"], color=color, lw=1.0, zorder=2)
    ax.axvline(0, color="#333333", lw=0.7)
    ax.set_title(f"{proxy} departure profile")
    ax.set_xlabel("Departure (σ)")
    clean_depth_axis(ax, DEPTH_LIM_FORCED, ylabel=ylabel)
    if baseline_bracket:
        add_baseline_window_bracket(ax)


def main() -> None:
    setup_style()
    stages = load_review_stages()
    proxy_df = pd.read_csv(DATA_DIR / "fig2_analysis_proxy_6_45_125m.csv")
    departures = compute_common_proxy_departures(proxy_df)
    stage_departures = recompute_stage_departures(departures, stages)

    fig = plt.figure(figsize=mm_to_inches(TEXT_WIDTH_MM, 140))
    gs = fig.add_gridspec(2, 2, height_ratios=[0.95, 1.05], hspace=0.58, wspace=0.36)
    ax_a = fig.add_subplot(gs[0, 0])
    ax_b = fig.add_subplot(gs[0, 1])
    ax_c = fig.add_subplot(gs[1, 0])
    ax_d = fig.add_subplot(gs[1, 1])

    plot_persistence(ax_a, proxy_df)
    plot_stage_departure_index(ax_b, stage_departures)
    plot_proxy_departure_paths(ax_c, stage_departures)
    plot_depth_profile(ax_d, departures, stages, "PC1", COLORS["pc1"], ylabel=True, baseline_bracket=True)

    for label, ax in zip(["a", "b", "c", "d"], [ax_a, ax_b, ax_c, ax_d]):
        panel_label(ax, label, x=-0.12)

    stem = "fig4_state_tracking_review"
    save_figure(fig, stem)
    package_main_dir = DATA_DIR.parents[1] / "outputs" / "main_figures"
    package_main_dir.mkdir(parents=True, exist_ok=True)
    for suffix in ("pdf", "png"):
        src = DATA_DIR.parents[1] / "outputs" / "figures" / f"{stem}.{suffix}"
        shutil.copy2(src, package_main_dir / src.name)
    plt.close(fig)

    si_fig = plt.figure(figsize=mm_to_inches(TEXT_WIDTH_MM, 78))
    si_gs = si_fig.add_gridspec(1, 3, wspace=0.34)
    si_profiles = [
        ("Ti/Ca", COLORS["ti"]),
        ("Rb/Sr", COLORS["sr"]),
        ("Ca/Sr", COLORS["ca"]),
    ]
    for idx, (proxy, color) in enumerate(si_profiles):
        ax = si_fig.add_subplot(si_gs[0, idx])
        plot_depth_profile(ax, departures, stages, proxy, color, ylabel=(idx == 0), show_stage_bands=True)
        panel_label(ax, chr(ord("a") + idx), x=-0.18)
    save_figure(si_fig, "si_baseline_departure_depth_profiles")
    plt.close(si_fig)


if __name__ == "__main__":
    main()
