from __future__ import annotations

import os
from pathlib import Path

import numpy as np
import pandas as pd


WORKFLOW_DIR = Path(__file__).resolve().parents[1]
DATA_DIR = WORKFLOW_DIR / "data" / "active_figure_data"
FIG_DIR = WORKFLOW_DIR / "outputs" / "figures"
OUT_DIR = WORKFLOW_DIR / "outputs" / "analysis_outputs"
CACHE_DIR = WORKFLOW_DIR / "outputs" / ".cache" / "matplotlib"
CACHE_DIR.mkdir(parents=True, exist_ok=True)
os.environ.setdefault("MPLCONFIGDIR", str(CACHE_DIR))

import matplotlib.pyplot as plt

MM_PER_INCH = 25.4
A4_WIDTH_MM = 210.0
A4_HEIGHT_MM = 297.0
TEXT_WIDTH_MM = 183.0
SINGLE_COLUMN_WIDTH_MM = 89.0
PAGE_MARGIN_X_MM = (A4_WIDTH_MM - TEXT_WIDTH_MM) / 2
PAGE_MARGIN_TOP_MM = 18.0
PAGE_MARGIN_BOTTOM_MM = 18.0
CAPTION_BOX_HEIGHT_MM = 48.0

DEPTH_LIM_PETM = (80.0, 60.0)
DEPTH_LIM_CORE = (78.0, 65.0)
DEPTH_LIM_FORCED = (90.0, 60.0)

COLORS = {
    "carbon": "#8f4f2c",
    "organic": "#2f6f55",
    "pc1": "#4b80d0",
    "ti": "#75682a",
    "ca": "#4a7c35",
    "sr": "#2f7f82",
    "ms": "#424242",
    "matrix_a": "#d95f02",
    "matrix_b": "#1b9e77",
    "pc1_ms": "#4b80d0",
    "pos": "#b65a3a",
    "neg": "#2f6f8f",
    "neutral": "#777777",
}

STAGE_ALPHA = 0.22


def mm_to_inches(width_mm: float, height_mm: float) -> tuple[float, float]:
    return width_mm / MM_PER_INCH, height_mm / MM_PER_INCH


def setup_style() -> None:
    plt.rcParams.update(
        {
            "font.family": "Arial",
            "font.size": 7,
            "axes.titlesize": 8,
            "axes.labelsize": 7,
            "xtick.labelsize": 6.5,
            "ytick.labelsize": 6.5,
            "legend.fontsize": 6.5,
            "axes.linewidth": 0.8,
            "xtick.major.width": 0.7,
            "ytick.major.width": 0.7,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
        }
    )


def panel_label(ax, label: str, x: float = -0.12, y: float = 1.04) -> None:
    ax.text(
        x,
        y,
        label,
        transform=ax.transAxes,
        fontsize=9,
        fontweight="bold",
        ha="left",
        va="bottom",
    )


def add_stage_bands(ax, stages: pd.DataFrame, alpha: float = STAGE_ALPHA) -> None:
    for _, row in stages.iterrows():
        lo = min(float(row["top_depth_m"]), float(row["base_depth_m"]))
        hi = max(float(row["top_depth_m"]), float(row["base_depth_m"]))
        fill = str(row.get("fill", "#eeeeee"))
        ax.axhspan(lo, hi, color=fill, alpha=alpha, lw=0, zorder=0)


def add_reference_lines(ax) -> None:
    ax.axhline(72.15, color="#222222", lw=0.8, ls=(0, (3, 3)), zorder=1)


def add_reference_line_labels(ax) -> None:
    labels = [
        (72.15, "72.15 m", "#222222", 5, "bottom"),
    ]
    for depth, label, color, y_offset, va in labels:
        ax.annotate(
            label,
            xy=(0.97, depth),
            xycoords=ax.get_yaxis_transform(),
            xytext=(0, y_offset),
            textcoords="offset points",
            ha="right",
            va=va,
            color=color,
            fontsize=6.2,
            bbox={"boxstyle": "round,pad=0.12", "fc": "white", "ec": "none", "alpha": 0.72},
            zorder=6,
        )


def clean_depth_axis(ax, ylim=DEPTH_LIM_PETM, ylabel: bool = False) -> None:
    ax.set_ylim(*ylim)
    ax.grid(False)
    if ylabel:
        ax.set_ylabel("Depth (m)")
    else:
        ax.set_ylabel("")
    ax.tick_params(axis="y", labelleft=ylabel)
    for spine in ["top", "right"]:
        ax.spines[spine].set_visible(False)


def minmax01(values: pd.Series) -> pd.Series:
    arr = pd.to_numeric(values, errors="coerce")
    vmin = arr.min(skipna=True)
    vmax = arr.max(skipna=True)
    if not np.isfinite(vmin) or not np.isfinite(vmax) or vmax == vmin:
        return arr * np.nan
    return (arr - vmin) / (vmax - vmin)


def save_figure(fig, stem: str) -> None:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    fig.savefig(FIG_DIR / f"{stem}.pdf", bbox_inches="tight")
    fig.savefig(FIG_DIR / f"{stem}.png", dpi=450, bbox_inches="tight")
