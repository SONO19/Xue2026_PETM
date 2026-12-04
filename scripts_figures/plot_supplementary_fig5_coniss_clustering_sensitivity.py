#!/usr/bin/env python3
"""
Supplementary Fig. 4 - CONISS clustering sensitivity.

Caption draft:
Supplementary Fig. 4. CONISS clustering sensitivity. k = 5 CONISS zones are
shown for the primary proxy matrix and four sensitivity matrices. Horizontal
lines mark cluster boundaries; brown lines mark boundaries in the 72-73 m
transition-convergence interval. The shaded interval marks 65-78 m.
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
import pandas as pd
from matplotlib.patches import Rectangle

from figure_style import COLORS, TEXT_WIDTH_MM, mm_to_inches, panel_label, setup_style


ARCHIVE_WORKFLOW = PROJECT_ROOT / "data" / "workflow"
CURRENT_WORKFLOW = PROJECT_ROOT / "data" / "workflow"
WORKFLOW_DIR = PROJECT_ROOT / "data" / "workflow"

CLUSTER_DIR = PROJECT_ROOT / "data" / "workflow" / "06_changepoint_cluster"
SEGMENTS_FILE = CLUSTER_DIR / "coniss_proxy_set_segments.csv"
OUT_DIR = PROJECT_ROOT / "outputs" / "figures"
FIGURE_DATA_DIR = PROJECT_ROOT / "data" / "active_si_figure_data"
OUT_STEM = 'Supplementary_Fig5_coniss_clustering_sensitivity'

ANALYSIS_INTERVAL = (6.45, 125.0)
PETM_INTERVAL = (65.0, 78.0)
DISPLAY_K = 5

SET_ORDER = [
    ("primary_four", "Primary"),
    ("inorganic_ms", "Inorg+MS"),
    ("ca_fe_alternate", "Ca/Fe+MS"),
    ("k_ca_expanded", "K/Ca+MS"),
    ("full_supporting", "All proxies"),
]

ZONE_COLORS = {
    1: "#66c2a5",
    2: "#fc8d62",
    3: "#8da0cb",
    4: "#e78ac3",
    5: "#a6d854",
}


def clean_axes(ax: plt.Axes) -> None:
    ax.grid(False)
    ax.tick_params(axis="both", length=2.0, pad=1.4)
    for spine in ["top", "right"]:
        ax.spines[spine].set_visible(False)
    for spine in ["left", "bottom"]:
        ax.spines[spine].set_linewidth(0.65)


def load_segments() -> pd.DataFrame:
    segments = pd.read_csv(SEGMENTS_FILE)
    segments = segments[segments["k"].eq(DISPLAY_K)].copy()
    set_labels = {key: label for key, label in SET_ORDER}
    segments = segments[segments["proxy_set"].isin(set_labels)].copy()
    segments["display_label"] = segments["proxy_set"].map(set_labels)
    segments["xpos"] = segments["proxy_set"].map({key: i for i, (key, _label) in enumerate(SET_ORDER)})
    return segments.sort_values(["xpos", "regime"])


def draw_zone_column(ax: plt.Axes, sub: pd.DataFrame, x: float) -> None:
    width = 0.70
    for row in sub.itertuples():
        start = float(row.start_depth_m)
        end = float(row.end_depth_m)
        y0 = min(start, end)
        height = abs(end - start)
        ax.add_patch(
            Rectangle(
                (x - width / 2, y0),
                width,
                height,
                facecolor=ZONE_COLORS[int(row.regime)],
                edgecolor="none",
                alpha=0.95,
                zorder=1,
            )
        )

    boundaries = sub.dropna(subset=["boundary_depth_m"]).copy()
    for row in boundaries.itertuples():
        depth = float(row.boundary_depth_m)
        near_transition = 72.0 <= depth <= 73.0
        ax.plot(
            [x - width / 2, x + width / 2],
            [depth, depth],
            color=COLORS["carbon"] if near_transition else "#f2f2f2",
            lw=1.15 if near_transition else 0.72,
            alpha=0.98 if near_transition else 0.88,
            zorder=3,
        )


def write_summary(segments: pd.DataFrame) -> None:
    FIGURE_DATA_DIR.mkdir(parents=True, exist_ok=True)
    segments.to_csv(FIGURE_DATA_DIR / f"{OUT_STEM}_k5_segments.csv", index=False)


def main() -> None:
    setup_style()
    segments = load_segments()
    write_summary(segments)

    fig, ax = plt.subplots(figsize=mm_to_inches(118, 118))
    ax.axhspan(*PETM_INTERVAL, color="#f3b7a7", alpha=0.14, lw=0, zorder=0)

    for key, _label in SET_ORDER:
        sub = segments[segments["proxy_set"].eq(key)]
        if sub.empty:
            continue
        draw_zone_column(ax, sub, float(sub["xpos"].iloc[0]))

    ax.set_xlim(-0.6, len(SET_ORDER) - 0.4)
    ax.set_ylim(ANALYSIS_INTERVAL[1], ANALYSIS_INTERVAL[0])
    ax.set_ylabel("Depth (m)")
    ax.set_xticks([i for i, _item in enumerate(SET_ORDER)], [label for _key, label in SET_ORDER])
    ax.set_xlabel("")
    clean_axes(ax)
    panel_label(ax, "a", x=-0.08, y=1.04)

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUT_DIR / f"{OUT_STEM}.pdf", bbox_inches="tight")
    fig.savefig(OUT_DIR / f"{OUT_STEM}.png", dpi=300, bbox_inches="tight")
    plt.close(fig)

    print(f"Wrote {OUT_DIR / (OUT_STEM + '.pdf')}")
    print(f"Wrote {OUT_DIR / (OUT_STEM + '.png')}")


if __name__ == "__main__":
    main()
