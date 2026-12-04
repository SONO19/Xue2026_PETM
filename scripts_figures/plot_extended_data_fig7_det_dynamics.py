#!/usr/bin/env python3
from __future__ import annotations

from figure_style import DATA_DIR, FIG_DIR, TEXT_WIDTH_MM, mm_to_inches, setup_style
from plot_det_dynamics_maintext_candidate import (
    PRIMARY_SERIES,
    SIG_COLORS,
    load_det,
    load_isotope,
    load_proxy_inputs,
    marwan_det_significance,
)
from plot_det_dynamics_ng_a4_vertical_tracks import plot_carbon_track, plot_det_track

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch


OUT_STEM = "extended_data_fig7_det_dynamics"
FIG_HEIGHT_MM = 90.0


def add_page_text(fig: plt.Figure) -> None:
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
        bbox_to_anchor=(0.970, 0.955),
        handlelength=1.0,
        columnspacing=0.65,
        borderaxespad=0,
        fontsize=5.8,
    )


def write_caption() -> None:
    caption = (
        "Extended Data Fig. 7 | Carbon isotope and Marwan-style DET significance. Six vertical depth tracks show "
        "whole-rock carbonate d13C and recurrence determinism (DET) for Ti/Ca, Rb/Sr, Ca/Sr, "
        "scanning magnetic susceptibility and PC1 through 65-78 m. Depth increases downward. "
        "Pale stage bands show the working PETM event framework; the dashed line marks the "
        "carbonate d13C nadir at 72.15 m. In the DET tracks, pale bands show the 90% confidence "
        "interval from pooled diagonal line-length bootstrap resampling, and saturated blue and "
        "green areas mark values below and above this interval, respectively. RQA used 3 m sliding "
        "windows, 0.25 m steps, embedding dimension 2, delay 2, minimum diagonal line length 2 and "
        "fixed recurrence rate 0.10; the bootstrap used 5000 resamples."
    )
    (FIG_DIR / f"{OUT_STEM}_caption.md").write_text(caption + "\n")


def main() -> None:
    setup_style()
    plt.rcParams.update(
        {
            "axes.titlesize": 6.4,
            "axes.labelsize": 6.0,
            "xtick.labelsize": 5.2,
            "ytick.labelsize": 5.4,
            "legend.fontsize": 5.8,
        }
    )

    det = load_det()
    isotope = load_isotope()
    proxy = load_proxy_inputs()
    sig, intervals = marwan_det_significance(det, proxy)
    sig.to_csv(DATA_DIR / f"{OUT_STEM}_marwan_det_significance.csv", index=False)
    intervals.to_csv(DATA_DIR / f"{OUT_STEM}_marwan_det_consensus_intervals.csv", index=False)
    write_caption()

    fig = plt.figure(figsize=mm_to_inches(TEXT_WIDTH_MM, FIG_HEIGHT_MM))
    gs = fig.add_gridspec(
        1,
        6,
        left=0.045,
        right=0.970,
        bottom=0.145,
        top=0.875,
        width_ratios=[0.92, 1.0, 1.0, 1.0, 1.0, 1.0],
        wspace=0.11,
    )
    axes = [fig.add_subplot(gs[0, i]) for i in range(6)]

    plot_carbon_track(axes[0], isotope)
    for ax, series in zip(axes[1:], PRIMARY_SERIES, strict=True):
        plot_det_track(ax, sig, series)

    add_page_text(fig)

    FIG_DIR.mkdir(parents=True, exist_ok=True)
    fig.savefig(FIG_DIR / f"{OUT_STEM}.pdf")
    fig.savefig(FIG_DIR / f"{OUT_STEM}.png", dpi=600)
    plt.close(fig)


if __name__ == "__main__":
    main()
