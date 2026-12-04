#!/usr/bin/env python3
from __future__ import annotations

import os
import shutil
import sys
from pathlib import Path

import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parents[1]
STYLE_DIR = PROJECT_ROOT / "scripts_figures"
sys.path.insert(0, str(STYLE_DIR))

mpl_cache = PROJECT_ROOT / ".cache" / "matplotlib"
mpl_cache.mkdir(parents=True, exist_ok=True)
os.environ.setdefault("MPLCONFIGDIR", str(mpl_cache))

from figure_style import COLORS, DATA_DIR, TEXT_WIDTH_MM, add_reference_line_labels, add_reference_lines, mm_to_inches, save_figure, setup_style
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle


FULL_CORE_YLIM = (125.0, 6.45)
FULL_CORE_YTICKS = [10, 25, 50, 75, 100, 125]


def clean_full_depth_axis(ax: plt.Axes, ylabel: bool = False) -> None:
    ax.set_ylim(*FULL_CORE_YLIM)
    ax.set_yticks(FULL_CORE_YTICKS)
    ax.grid(False)
    if ylabel:
        ax.set_ylabel("Depth (m)")
    else:
        ax.set_ylabel("")
    ax.tick_params(axis="y", labelleft=ylabel)
    for spine in ["top", "right"]:
        ax.spines[spine].set_visible(False)


def plot_photo_lithology(ax: plt.Axes, lith_bins: pd.DataFrame) -> None:
    for _, row in lith_bins.iterrows():
        top = float(row["bin_top_m"])
        base = float(row["bin_base_m"])
        ax.add_patch(
            Rectangle(
                (0.0, top),
                1.0,
                base - top,
                facecolor=str(row["hex"]),
                edgecolor=str(row["hex"]),
                linewidth=0.0,
                antialiased=False,
            )
        )

    ax.set_xlim(0, 1)
    ax.set_xticks([])
    ax.set_title("Lithology")
    clean_full_depth_axis(ax, ylabel=True)
    for spine in ["top", "right", "bottom"]:
        ax.spines[spine].set_visible(False)
    ax.spines["left"].set_linewidth(0.8)


def plot_proxy_track(
    ax: plt.Axes,
    depth: pd.Series,
    values: pd.Series,
    title: str,
    color: str,
    xlabel: str = "",
    lw: float = 0.45,
) -> None:
    ax.plot(values, depth, color=color, lw=lw, alpha=0.95)
    ax.axvline(0, color="#999999", lw=0.55)
    ax.set_title(title)
    ax.set_xlabel(xlabel)
    clean_full_depth_axis(ax, ylabel=False)


def add_right_reference_legend(ax: plt.Axes) -> None:
    handles = [
        Line2D([0], [0], color="#222222", lw=0.75, ls=(0, (3, 3)), label="72.15 m"),
    ]
    ax.legend(
        handles=handles,
        loc="upper left",
        bbox_to_anchor=(1.02, 1.0),
        frameon=True,
        facecolor="white",
        edgecolor="none",
        framealpha=0.78,
        fontsize=5.7,
        handlelength=1.5,
        borderpad=0.22,
        labelspacing=0.25,
    )


def main() -> None:
    setup_style()
    lith_bins = pd.read_csv(DATA_DIR / "fig2_lithology_photo_bins_0_5m.csv")
    iso = pd.read_csv(DATA_DIR / "fig2_carbonate_isotope_6_45_125m.csv")
    proxy = pd.read_csv(DATA_DIR / "fig2_xrf_processed_raw_6_45_125m.csv")
    scan_ms = pd.read_csv(DATA_DIR / "fig2_scan_ms_processed_raw_6_45_125m.csv")

    fig, axes = plt.subplots(
        1,
        7,
        figsize=mm_to_inches(TEXT_WIDTH_MM, 170),
        sharey=True,
        gridspec_kw={
            "width_ratios": [0.70, 1.10, 1.0, 1.0, 1.0, 1.0, 1.0],
            "wspace": 0.18,
        },
    )
    fig.subplots_adjust(bottom=0.10)

    plot_photo_lithology(axes[0], lith_bins)

    for ax in axes[1:]:
        add_reference_lines(ax)

    axes[1].plot(iso["d13C_bulk"], iso["Depth_sample"], color=COLORS["carbon"], lw=0.9)
    axes[1].scatter(iso["d13C_bulk"], iso["Depth_sample"], color=COLORS["carbon"], s=7, zorder=3)
    axes[1].set_title("Carbonate\n$\\delta^{13}$C")
    axes[1].set_xlabel("\u2030 (VPDB)")
    axes[1].set_xlim(-3.0, 3.0)
    clean_full_depth_axis(axes[1], ylabel=False)
    add_reference_line_labels(axes[1])

    tracks = [
        ("Ti/Ca", "std_Ti_Ca_raw", COLORS["ti"]),
        ("Rb/Sr", "std_Rb_Sr_raw", COLORS["sr"]),
        ("Ca/Sr", "std_Ca_Sr_raw", COLORS["ca"]),
        ("Scan MS", "std_MS_scan_raw", COLORS["ms"]),
        ("PC1", "std_PC1_raw", COLORS["pc1"]),
    ]
    for ax, (title, col, color) in zip(axes[2:], tracks):
        if col == "std_MS_scan_raw":
            plot_proxy_track(ax, scan_ms["Depth"], scan_ms[col], title, color, lw=0.42)
        else:
            plot_proxy_track(ax, proxy["Depth"], proxy[col], title, color)
        ax.set_xlim(-3.2, 3.2)


    left = axes[2].get_position().x0
    right = axes[6].get_position().x1
    fig.text((left + right) / 2, 0.055, "standardized proxy value (z score)", ha="center", va="center", fontsize=7)

    stem = "fig2_full_core_lith_proxy_photo_v2"
    save_figure(fig, stem)
    package_main_dir = DATA_DIR.parents[1] / "outputs" / "main_figures"
    package_main_dir.mkdir(parents=True, exist_ok=True)
    for suffix in ("pdf", "png"):
        src = DATA_DIR.parents[1] / "outputs" / "figures" / f"{stem}.{suffix}"
        shutil.copy2(src, package_main_dir / src.name)
    plt.close(fig)


if __name__ == "__main__":
    main()
