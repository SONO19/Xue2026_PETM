#!/usr/bin/env python3
from __future__ import annotations

import textwrap

import numpy as np
import pandas as pd

from figure_style import A4_HEIGHT_MM, A4_WIDTH_MM, COLORS, DATA_DIR, FIG_DIR, TEXT_WIDTH_MM, mm_to_inches, setup_style
from plot_det_dynamics_maintext_candidate import (
    PRIMARY_SERIES,
    SERIES_COLORS,
    SERIES_LABELS,
    SIG_COLORS,
    load_det,
    load_isotope,
    load_proxy_inputs,
    marwan_det_significance,
)

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.ticker import MaxNLocator


OUT_STEM = "fig_det_dynamics_ng_a4_vertical_tracks"
DEPTH_LIM = (78.0, 65.0)
CARBON_XLIM = (-2.55, 0.20)
DET_XLIM = (0.36, 1.00)
VISUAL_STAGE_INTERVALS = [
    ("POE", 73.0, 77.0, "#dbe9f6"),
    ("Onset", 72.3, 73.0, "#fdd9a8"),
    ("Peak", 71.6, 72.3, "#f3b7a7"),
    ("Core", 69.6, 71.6, "#f6e7b7"),
    ("Recovery", 65.1, 69.6, "#d9ead3"),
]
VISUAL_STAGE_BOUNDARIES = [77.0, 73.0, 72.3, 71.6, 69.6, 65.1]


def add_stage_label(ax: plt.Axes, label: str, y: float, x: float) -> None:
    ax.text(
        x,
        y,
        label,
        transform=ax.get_yaxis_transform(),
        ha="left",
        va="center",
        fontsize=5.8,
        bbox={"boxstyle": "round,pad=0.12", "fc": "white", "ec": "none", "alpha": 0.72},
        zorder=7,
    )


def add_stage_bands(ax: plt.Axes, *, label_track: bool = False) -> None:
    for stage, top, base, color in VISUAL_STAGE_INTERVALS:
        lo, hi = sorted((top, base))
        ax.axhspan(lo, hi, color=color, alpha=0.34, lw=0, zorder=0)
        if label_track:
            y = (top + base) / 2.0
            if stage == "POE":
                add_stage_label(ax, "POE", y, 0.04)
                add_stage_label(ax, "Pre-onset", y, 0.58)
            else:
                add_stage_label(ax, stage.replace("\n", " "), y, 0.68)
    for depth in VISUAL_STAGE_BOUNDARIES:
        ax.axhline(depth, color="white", lw=0.55, alpha=0.96, zorder=1)
    ax.axhline(72.15, color="#222222", lw=0.75, ls=(0, (2.4, 2.4)), zorder=2)


def style_depth_axis(ax: plt.Axes, *, ylabel: bool = False) -> None:
    ax.set_ylim(*DEPTH_LIM)
    ax.grid(False)
    ax.tick_params(axis="both", length=2.2, width=0.65)
    ax.yaxis.set_major_locator(MaxNLocator(nbins=7))
    if ylabel:
        ax.set_ylabel("Depth (m)")
    else:
        ax.tick_params(axis="y", labelleft=False)
    for spine in ["top", "right"]:
        ax.spines[spine].set_visible(False)
    for spine in ["left", "bottom"]:
        ax.spines[spine].set_linewidth(0.72)


def plot_carbon_track(ax: plt.Axes, isotope: pd.DataFrame) -> None:
    add_stage_bands(ax, label_track=True)
    ax.plot(
        isotope["d13C_bulk"],
        isotope["Depth_sample"],
        color=COLORS["carbon"],
        lw=1.35,
        marker="o",
        ms=2.8,
        mec=COLORS["carbon"],
        mfc="white",
        mew=0.55,
        zorder=5,
    )
    ax.set_xlim(*CARBON_XLIM)
    ax.set_xlabel(r"$\delta^{13}$C")
    ax.set_title("Carbon\nisotope", fontweight="bold", pad=6)
    ax.tick_params(axis="x", colors=COLORS["carbon"])
    ax.xaxis.set_major_locator(MaxNLocator(nbins=3))
    style_depth_axis(ax, ylabel=True)


def plot_det_track(ax: plt.Axes, sig: pd.DataFrame, series: str) -> None:
    add_stage_bands(ax)
    sub = sig[sig["series"].eq(series)].sort_values("center_depth_m")
    y = sub["center_depth_m"].to_numpy(dtype=float)
    observed = sub["observed_det"].to_numpy(dtype=float)
    ci_low = sub["ci_low_90"].to_numpy(dtype=float)
    ci_high = sub["ci_high_90"].to_numpy(dtype=float)
    color = SERIES_COLORS[series]

    ax.fill_betweenx(y, ci_low, ci_high, color=color, alpha=0.20, lw=0, zorder=2)
    ax.fill_betweenx(
        y,
        observed,
        ci_low,
        where=observed < ci_low,
        interpolate=True,
        color=SIG_COLORS["low"],
        alpha=0.88,
        lw=0,
        zorder=3,
    )
    ax.fill_betweenx(
        y,
        observed,
        ci_high,
        where=observed > ci_high,
        interpolate=True,
        color=SIG_COLORS["high"],
        alpha=0.88,
        lw=0,
        zorder=3,
    )
    ax.plot(observed, y, color=color, lw=1.25, zorder=5)

    ax.set_xlim(*DET_XLIM)
    ax.set_xlabel("DET")
    ax.set_title(SERIES_LABELS[series], fontweight="bold", pad=6)
    ax.xaxis.set_major_locator(MaxNLocator(nbins=3))
    style_depth_axis(ax, ylabel=False)


def add_consensus_markers(fig: plt.Figure, axes: list[plt.Axes], intervals: pd.DataFrame) -> None:
    right_ax = axes[-1]
    x = right_ax.get_position().x1 + 0.014
    y_bottom = right_ax.get_position().y0
    y_top = right_ax.get_position().y1
    marker_ax = fig.add_axes([x, y_bottom, 0.022, y_top - y_bottom])
    marker_ax.set_ylim(*DEPTH_LIM)
    marker_ax.set_xlim(0, 1)
    marker_ax.axis("off")
    for _, row in intervals.iterrows():
        sig_name = str(row["significance"])
        color = SIG_COLORS[sig_name]
        lo, hi = sorted((float(row["top_depth_m"]), float(row["base_depth_m"])))
        marker_ax.fill_betweenx([lo, hi], 0.12, 0.88, color=color, alpha=0.96, lw=0)
        marker_ax.text(
            0.5,
            (lo + hi) / 2.0,
            "3/5\n" + sig_name,
            ha="center",
            va="center",
            fontsize=5.4,
            color="white",
            fontweight="bold",
            rotation=90,
            linespacing=0.92,
        )


def add_page_text(fig: plt.Figure) -> None:
    fig.text(
        0.065,
        0.810,
        "a  Carbon isotope and Marwan-style DET significance",
        ha="left",
        va="top",
        fontsize=9.0,
        fontweight="bold",
    )

    legend_handles = [
        Line2D([0], [0], color="#444444", lw=1.2, label="DET"),
        Patch(facecolor="#777777", alpha=0.20, edgecolor="none", label="90% CI"),
        Patch(facecolor=SIG_COLORS["low"], alpha=0.88, edgecolor="none", label="below CI"),
        Patch(facecolor=SIG_COLORS["high"], alpha=0.88, edgecolor="none", label="above CI"),
    ]
    fig.legend(
        handles=legend_handles,
        frameon=False,
        ncol=4,
        loc="upper right",
        bbox_to_anchor=(0.95, 0.810),
        handlelength=1.25,
        columnspacing=0.85,
        borderaxespad=0,
    )

    note = (
        "Depth increases downward. Coloured intervals define the working PETM stage framework; "
        "dashed line marks the carbonate \u03b413C nadir at 72.15 m. DET tracks show observed values, "
        "90% pooled line-length bootstrap confidence intervals and significant excursions following "
        "the Marwan-style display convention."
    )
    fig.text(
        0.065,
        0.275,
        "\n".join(textwrap.wrap(note, width=150)),
        ha="left",
        va="bottom",
        fontsize=6.3,
        color="#333333",
    )


def write_caption() -> None:
    caption = (
        "Fig. X | Carbon isotope and Marwan-style DET significance. "
        "Six vertical depth tracks show whole-rock carbonate d13C and recurrence determinism "
        "(DET) for Ti/Ca, Rb/Sr, Ca/Sr, scanning magnetic susceptibility and PC1 through 65-78 m. "
        "Depth increases downward. Pale coloured stage bands show the working PETM event framework; "
        "the dashed line marks the carbonate d13C nadir at 72.15 m. In the DET tracks, pale bands "
        "show the 90% confidence interval from pooled diagonal line-length bootstrap resampling, "
        "and saturated blue and green areas mark values below and above this interval, respectively. "
        "RQA used 3 m sliding windows, 0.25 m steps, embedding dimension 2, delay 2, minimum diagonal "
        "line length 2 and fixed recurrence rate 0.10; the bootstrap used 5000 resamples."
    )
    (FIG_DIR / f"{OUT_STEM}_caption.md").write_text(caption + "\n")


def main() -> None:
    setup_style()
    plt.rcParams.update({"axes.titlesize": 7.2, "axes.labelsize": 6.8, "xtick.labelsize": 5.8, "ytick.labelsize": 6.0})

    det = load_det()
    isotope = load_isotope()
    proxy = load_proxy_inputs()
    sig, intervals = marwan_det_significance(det, proxy)
    sig.to_csv(DATA_DIR / f"{OUT_STEM}_marwan_det_significance.csv", index=False)
    intervals.to_csv(DATA_DIR / f"{OUT_STEM}_marwan_det_consensus_intervals.csv", index=False)
    write_caption()

    fig = plt.figure(figsize=mm_to_inches(A4_WIDTH_MM, A4_HEIGHT_MM))
    left = (A4_WIDTH_MM - TEXT_WIDTH_MM) / 2 / A4_WIDTH_MM
    right = 1.0 - left - 0.025
    gs = fig.add_gridspec(
        1,
        6,
        left=left,
        right=right,
        bottom=0.350,
        top=0.770,
        width_ratios=[0.92, 1.0, 1.0, 1.0, 1.0, 1.0],
        wspace=0.11,
    )
    axes = [fig.add_subplot(gs[0, i]) for i in range(6)]

    plot_carbon_track(axes[0], isotope)
    for ax, series in zip(axes[1:], PRIMARY_SERIES, strict=True):
        plot_det_track(ax, sig, series)

    add_consensus_markers(fig, axes, intervals)
    add_page_text(fig)

    FIG_DIR.mkdir(parents=True, exist_ok=True)
    fig.savefig(FIG_DIR / f"{OUT_STEM}.pdf")
    fig.savefig(FIG_DIR / f"{OUT_STEM}.png", dpi=600)
    plt.close(fig)


if __name__ == "__main__":
    main()
