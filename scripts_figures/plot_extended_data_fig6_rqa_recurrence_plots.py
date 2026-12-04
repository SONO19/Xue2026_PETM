#!/usr/bin/env python3
"""
Supplementary Fig. 4 - proxy-specific recurrence plots.

Caption draft:
Supplementary Fig. 4 | Proxy-specific recurrence plots through the PETM
transition interval. Full-segment recurrence plots for Ti/Ca, Rb/Sr,
Ca/Sr, scanning magnetic susceptibility and PC1 through 65-78 m.
Recurrence plots use embedding dimension 2, delay 2 and a fixed recurrence rate
of 0.10. Black cells mark recurrent state pairs in the embedded trajectory;
outer colour strips show the working PETM-stage framework. Data sources:
outputs/paper1_workflow/04_rqa/rqa_sliding_window_metrics_core_proxy.csv and
data/active_figure_data/
fig2_analysis_proxy_60_80m.csv.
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
from matplotlib.colors import ListedColormap, to_rgba
from matplotlib.patches import Rectangle

from figure_style import COLORS, TEXT_WIDTH_MM, add_reference_lines, add_stage_bands, mm_to_inches, setup_style


ARCHIVE_WORKFLOW = PROJECT_ROOT / "data" / "workflow"
CURRENT_WORKFLOW = PROJECT_ROOT / "data" / "workflow"
WORKFLOW_DIR = PROJECT_ROOT / "data" / "workflow"
RQA_DIR = PROJECT_ROOT / "data" / "workflow" / "04_rqa"
OUT_DIR = PROJECT_ROOT / "outputs" / "figures"
FIGURE_DATA_DIR = PROJECT_ROOT / "data" / "active_si_figure_data"
OUT_STEM = 'extended_data_fig6_rqa_recurrence_plots'

CURVE_FILE = RQA_DIR / "rqa_sliding_window_metrics_core_proxy.csv"
PROXY_FILE = PROJECT_ROOT / "data" / "active_figure_data" / "fig2_analysis_proxy_60_80m.csv"
STAGE_FILE = WORKFLOW_DIR / "02_proxy" / "petm_cie_stages_from_carbonate_d13c.csv"

EVENT_MIN = 65.0
EVENT_MAX = 78.0
WINDOW_M = 3.0
MAIN_RR = 0.10
EMBED_DIM = 2
DELAY = 2

PROXIES = [
    ("Ti_Ca", "Ti/Ca", COLORS["ti"]),
    ("Rb_Sr", "Rb/Sr", COLORS["sr"]),
    ("Ca_Sr", "Ca/Sr", COLORS["ca"]),
    ("MS", "Scan MS", COLORS["ms"]),
    ("PC1", "PC1", COLORS["pc1"]),
]
PROXY_ORDER = [p[0] for p in PROXIES]
PROXY_LABELS = {p[0]: p[1] for p in PROXIES}
PROXY_COLORS = {p[0]: p[2] for p in PROXIES}
PROXY_VALUE_COLUMNS = {
    "Ti_Ca": "z_Ti_Ca_smooth",
    "Rb_Sr": "z_Rb_Sr_smooth",
    "Ca_Sr": "z_Ca_Sr_smooth",
    "MS": "z_MS_smooth",
    "PC1": "z_PC1_smooth",
}
DET_LIMIT = (0.38, 1.0)


def zscore(values: np.ndarray) -> np.ndarray:
    values = np.asarray(values, dtype=float)
    sd = np.nanstd(values, ddof=1)
    if not np.isfinite(sd) or sd == 0:
        return values * np.nan
    return (values - np.nanmean(values)) / sd


def load_curves() -> pd.DataFrame:
    curves = pd.read_csv(CURVE_FILE)
    curves = curves[
        curves["series"].isin(PROXY_ORDER)
        & curves["window_m"].eq(WINDOW_M)
        & curves["recurrence_rate"].round(3).eq(MAIN_RR)
        & curves["center_depth_m"].between(EVENT_MIN, EVENT_MAX)
    ].copy()
    curves["series"] = pd.Categorical(curves["series"], categories=PROXY_ORDER, ordered=True)
    curves["display_label"] = curves["series"].astype(str).map(PROXY_LABELS)
    return curves.sort_values(["series", "center_depth_m"])


def load_proxy_series() -> pd.DataFrame:
    wide = pd.read_csv(PROXY_FILE)
    wide = wide[wide["Depth"].between(EVENT_MIN, EVENT_MAX)].copy()
    wide = wide.sort_values("Depth", ascending=False).reset_index(drop=True)
    wide["time_index"] = np.arange(1, len(wide) + 1)

    frames: list[pd.DataFrame] = []
    for series, column in PROXY_VALUE_COLUMNS.items():
        frames.append(
            pd.DataFrame(
                {
                    "Depth": wide["Depth"],
                    "time_index": wide["time_index"],
                    "series": series,
                    "value": pd.to_numeric(wide[column], errors="coerce"),
                }
            )
        )
    return pd.concat(frames, ignore_index=True)


def embedded_recurrence_for_segment(series_long: pd.DataFrame, series: str) -> tuple[np.ndarray, np.ndarray, float]:
    sub = series_long[
        series_long["series"].eq(series)
        & series_long["Depth"].between(EVENT_MIN, EVENT_MAX)
        & np.isfinite(series_long["value"])
    ].copy()
    sub = sub.sort_values("time_index")
    values = zscore(sub["value"].to_numpy(float))
    depths = sub["Depth"].to_numpy(float)
    ok = np.isfinite(values)
    values = values[ok]
    depths = depths[ok]
    n_embed = len(values) - (EMBED_DIM - 1) * DELAY
    if n_embed < 12:
        return np.zeros((1, 1), dtype=bool), np.array([np.nan]), np.nan

    embedded = np.column_stack([values[(k * DELAY) : (k * DELAY + n_embed)] for k in range(EMBED_DIM)])
    depth_embed = depths[:n_embed]
    diff = embedded[:, None, :] - embedded[None, :, :]
    dist = np.sqrt(np.sum(diff * diff, axis=2))
    upper = dist[np.triu_indices_from(dist, k=1)]
    threshold = float(np.nanquantile(upper, MAIN_RR))
    recurrence = dist <= threshold
    np.fill_diagonal(recurrence, True)
    return recurrence, depth_embed, threshold


def depth_to_index(depths: np.ndarray, depth: float) -> float:
    valid = np.isfinite(depths)
    if valid.sum() < 2:
        return np.nan
    return float(np.interp(depth, depths[valid][::-1], np.arange(len(depths))[valid][::-1]))


def stage_color_for_depth(depth: float, stages: pd.DataFrame) -> str:
    hit = stages[
        (depth >= np.minimum(stages["top_depth_m"], stages["base_depth_m"]))
        & (depth <= np.maximum(stages["top_depth_m"], stages["base_depth_m"]))
    ]
    if hit.empty:
        return "#ffffff"
    return str(hit.iloc[0].get("fill", "#ffffff"))


def add_stage_strips(ax: plt.Axes, depths: np.ndarray, stages: pd.DataFrame) -> None:
    colors = np.array([to_rgba(stage_color_for_depth(float(depth), stages), alpha=0.95) for depth in depths])
    n = len(depths)

    top_ax = ax.inset_axes([0, 1.012, 1, 0.045], transform=ax.transAxes)
    top_ax.imshow(colors[np.newaxis, :, :], aspect="auto", interpolation="nearest", origin="lower", extent=(-0.5, n - 0.5, 0, 1))
    top_ax.set_axis_off()

    side_ax = ax.inset_axes([1.012, 0, 0.035, 1], transform=ax.transAxes)
    side_ax.imshow(colors[:, np.newaxis, :], aspect="auto", interpolation="nearest", origin="lower", extent=(0, 1, -0.5, n - 0.5))
    side_ax.set_axis_off()

    boundary_depths = sorted(
        {
            round(float(v), 2)
            for _, row in stages.iterrows()
            for v in (row["top_depth_m"], row["base_depth_m"])
            if EVENT_MIN <= float(v) <= EVENT_MAX
        },
        reverse=True,
    )
    for boundary in boundary_depths:
        pos = depth_to_index(depths, boundary)
        if np.isfinite(pos):
            top_ax.axvline(pos - 0.5, color="#ffffff", lw=0.65)
            side_ax.axhline(pos - 0.5, color="#ffffff", lw=0.65)


def add_stage_key(fig: plt.Figure, stages: pd.DataFrame) -> None:
    key_ax = fig.add_axes([0.735, 0.285, 0.205, 0.185])
    key_ax.set_axis_off()

    labels = {
        "POE": "Pre-onset",
        "Onset": "Onset",
        "Peak": "Peak",
        "Core": "Core",
        "Recovery": "Recovery",
    }
    ordered = stages.sort_values("temporal_order_old_to_young", ascending=False)
    y0 = 0.78
    dy = 0.18
    for idx, row in enumerate(ordered.itertuples()):
        y = y0 - idx * dy
        key_ax.add_patch(Rectangle((0.0, y - 0.055), 0.16, 0.085, facecolor=row.fill, edgecolor="#ffffff", lw=0.5))
        stage_label = labels.get(str(row.stage_short), str(row.stage_short))
        key_ax.text(0.20, y, stage_label, transform=key_ax.transAxes, ha="left", va="center", fontsize=6.1)


def plot_full_rp(ax: plt.Axes, recurrence: np.ndarray, depths: np.ndarray, stages: pd.DataFrame, series: str, threshold: float) -> None:
    cmap = ListedColormap(["#ffffff", "#111111"])
    ax.imshow(recurrence.astype(int), cmap=cmap, interpolation="nearest", origin="lower", aspect="equal")
    n = recurrence.shape[0]
    add_stage_strips(ax, depths, stages)

    tick_depths = [78, 72, 66]
    ticks = [depth_to_index(depths, d) for d in tick_depths]
    ax.set_xticks(ticks, [f"{d:g}" for d in tick_depths])
    ax.set_yticks(ticks, [f"{d:g}" for d in tick_depths])
    ax.set_xlabel("Depth (m)")
    ax.set_ylabel("Depth (m)")
    ax.tick_params(axis="both", length=2.0, pad=1.3)

    ax.set_xlim(-0.5, n - 0.5)
    ax.set_ylim(-0.5, n - 0.5)
    ax.set_title(PROXY_LABELS[series], pad=7)
    for spine in ["top", "right"]:
        ax.spines[spine].set_visible(False)
    for spine in ["left", "bottom"]:
        ax.spines[spine].set_linewidth(0.65)


def write_summary(curves: pd.DataFrame, rp_rows: list[dict[str, float | str]]) -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    FIGURE_DATA_DIR.mkdir(parents=True, exist_ok=True)
    curves[
        ["series", "display_label", "center_depth_m", "window_m", "recurrence_rate", "DET", "stage_short"]
    ].to_csv(FIGURE_DATA_DIR / f"{OUT_STEM}_individual_det_curve_values.csv", index=False)
    pd.DataFrame(rp_rows).to_csv(FIGURE_DATA_DIR / f"{OUT_STEM}_individual_rp_thresholds.csv", index=False)


def main() -> None:
    setup_style()
    if not RQA_DIR.exists():
        raise FileNotFoundError(f"RQA data directory not found: {RQA_DIR}")
    stages = pd.read_csv(STAGE_FILE)
    series_long = load_proxy_series()

    fig = plt.figure(figsize=mm_to_inches(TEXT_WIDTH_MM, 126))
    gs = fig.add_gridspec(
        2,
        6,
        hspace=0.58,
        wspace=0.42,
    )
    panel_specs = [
        (0, slice(0, 2), "Ti_Ca"),
        (0, slice(2, 4), "Rb_Sr"),
        (0, slice(4, 6), "Ca_Sr"),
        (1, slice(0, 2), "MS"),
        (1, slice(2, 4), "PC1"),
    ]

    rp_rows: list[dict[str, float | str]] = []
    for idx, (row, col_slice, series) in enumerate(panel_specs):
        ax_rp = fig.add_subplot(gs[row, col_slice])
        recurrence, depths, threshold = embedded_recurrence_for_segment(series_long, series)
        plot_full_rp(ax_rp, recurrence, depths, stages, series, threshold)
        rp_rows.append(
            {
                "series": series,
                "display_label": PROXY_LABELS[series],
                "segment_top_m": EVENT_MIN,
                "segment_base_m": EVENT_MAX,
                "recurrence_rate": MAIN_RR,
                "epsilon_threshold": threshold,
                "n_embed": int(recurrence.shape[0]),
            }
        )

    add_stage_key(fig, stages)
    curves = load_curves()
    write_summary(curves, rp_rows)
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUT_DIR / f"{OUT_STEM}.pdf", bbox_inches="tight")
    fig.savefig(OUT_DIR / f"{OUT_STEM}.png", dpi=300, bbox_inches="tight")
    plt.close(fig)

    print(f"Wrote {OUT_DIR / (OUT_STEM + '.pdf')}")
    print(f"Wrote {OUT_DIR / (OUT_STEM + '.png')}")


if __name__ == "__main__":
    main()
