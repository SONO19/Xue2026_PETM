#!/usr/bin/env python3
"""
Extended Data Fig. 4 - Proxy-specific departure profiles.

Caption draft:
Extended Data Fig. 4 | Proxy-specific departures from the pre-event baseline.
Depth profiles of Ti/Ca, Rb/Sr, Ca/Sr, scan magnetic susceptibility and PC1
departures calculated relative to each proxy's own pre-event
distribution in the 75.5-90 m baseline window. Departure is expressed as
(observed - baseline mean) / baseline standard deviation. The grey vertical
band marks +/-2 sigma of each proxy's pre-event baseline. The black dashed
line marks the sampled carbonate d13C nadir at 72.15 m. These proxy-level
profiles support the PC1 departure profile shown in Fig. 4d and show that the
post-onset state departure is distributed across multiple geochemical and
physical proxies. Data source: data/active_figure_data.
"""
from __future__ import annotations

import os
import shutil
import sys
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parents[1]
STYLE_DIR = PROJECT_ROOT / "scripts_figures"
sys.path.insert(0, str(STYLE_DIR))

mpl_cache = PROJECT_ROOT / ".cache" / "matplotlib"
mpl_cache.mkdir(parents=True, exist_ok=True)
os.environ.setdefault("MPLCONFIGDIR", str(mpl_cache))

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from figure_style import COLORS, TEXT_WIDTH_MM, add_reference_lines, mm_to_inches, setup_style


DATA_DIR = PROJECT_ROOT / "data" / "active_figure_data"
OUT_DIR = PROJECT_ROOT / "outputs" / "figures"
PACKAGE_ED_DIR = PROJECT_ROOT / "outputs" / "extended_data"
OUT_STEM = "extended_data_fig4_proxy_departure_profiles"

PROXY_FILE = DATA_DIR / "fig2_analysis_proxy_6_45_125m.csv"

BASELINE_WINDOW = (75.5, 90.0)
PLOT_DEPTH_WINDOW = (60.0, 90.0)

PROXIES = [
    ("Ti/Ca", "z_Ti_Ca", COLORS["ti"]),
    ("Rb/Sr", "z_Rb_Sr", COLORS["sr"]),
    ("Ca/Sr", "z_Ca_Sr", COLORS["ca"]),
    ("Scan MS", "z_MS", COLORS["ms"]),
    ("PC1", "z_PC1", COLORS["pc1"]),
]


def compute_departures(proxy_df: pd.DataFrame) -> pd.DataFrame:
    df = proxy_df[proxy_df["Depth"].between(*PLOT_DEPTH_WINDOW)].copy()
    baseline = df[df["Depth"].between(*BASELINE_WINDOW)]
    frames = []
    for label, col, _color in PROXIES:
        base = baseline.dropna(subset=[col])
        use = df.dropna(subset=[col])
        if len(base) < 2 or use.empty:
            continue
        mean = float(base[col].mean())
        std = float(base[col].std(ddof=1))
        frames.append(
            pd.DataFrame(
                {
                    "Depth": use["Depth"].to_numpy(float),
                    "proxy": label,
                    "departure": ((use[col] - mean) / std).to_numpy(float),
                    "baseline_mean": mean,
                    "baseline_std": std,
                }
            )
        )
    return pd.concat(frames, ignore_index=True)


def clean_depth_axis(ax: plt.Axes, *, ylabel: bool) -> None:
    ax.set_ylim(90, 60)
    ax.grid(False)
    if ylabel:
        ax.set_ylabel("Depth (m)")
    else:
        ax.set_ylabel("")
        ax.tick_params(axis="y", labelleft=False)
    for spine in ["top", "right"]:
        ax.spines[spine].set_visible(False)


def add_baseline_window_bracket(ax: plt.Axes) -> None:
    y0, y1 = BASELINE_WINDOW
    transform = ax.get_yaxis_transform()
    x = 1.025
    color = "#9a9a9a"
    ax.plot([x, x], [y0, y1], color=color, lw=0.9, transform=transform, clip_on=False, zorder=5)
    ax.plot([1.008, 1.042], [y0, y0], color=color, lw=0.9, transform=transform, clip_on=False, zorder=5)
    ax.plot([1.008, 1.042], [y1, y1], color=color, lw=0.9, transform=transform, clip_on=False, zorder=5)
    ax.text(
        1.135,
        (y0 + y1) / 2,
        "baseline\n75.5-90 m",
        transform=transform,
        rotation=270,
        ha="center",
        va="center",
        fontsize=5.2,
        color="#777777",
        bbox={"boxstyle": "square,pad=0.12", "fc": "white", "ec": "none", "alpha": 0.86},
        clip_on=False,
    )


def plot_profile(
    ax: plt.Axes,
    departures: pd.DataFrame,
    proxy: str,
    color: str,
    *,
    ylabel: bool,
    xlabel: bool,
    bracket: bool,
) -> None:
    ax.axvspan(-2, 2, color="#e8e8e8", alpha=0.42, lw=0, zorder=0.2)
    sub = departures[departures["proxy"].eq(proxy)].dropna(subset=["Depth", "departure"]).sort_values("Depth")
    ax.plot(sub["departure"], sub["Depth"], color=color, lw=0.95, zorder=2)
    ax.axvline(0, color="#333333", lw=0.7, zorder=1)
    add_reference_lines(ax)
    ax.set_title(proxy)
    ax.set_xlabel("Departure (σ)" if xlabel else "")
    clean_depth_axis(ax, ylabel=ylabel)
    if bracket:
        add_baseline_window_bracket(ax)


def main() -> None:
    setup_style()
    proxy_df = pd.read_csv(PROXY_FILE)
    departures = compute_departures(proxy_df)

    fig, axes = plt.subplots(
        1,
        5,
        figsize=mm_to_inches(TEXT_WIDTH_MM, 82),
        sharey=True,
        gridspec_kw={"wspace": 0.24},
    )
    axes = np.atleast_1d(axes).ravel()

    for idx, (ax, (proxy, _col, color)) in enumerate(zip(axes, PROXIES)):
        plot_profile(
            ax,
            departures,
            proxy,
            color,
            ylabel=(idx == 0),
            xlabel=True,
            bracket=(idx == len(PROXIES) - 1),
        )

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    pdf_path = OUT_DIR / f"{OUT_STEM}.pdf"
    png_path = OUT_DIR / f"{OUT_STEM}.png"
    fig.savefig(pdf_path, bbox_inches="tight")
    fig.savefig(png_path, dpi=300, bbox_inches="tight")
    plt.close(fig)

    PACKAGE_ED_DIR.mkdir(parents=True, exist_ok=True)
    shutil.copy2(pdf_path, PACKAGE_ED_DIR / pdf_path.name)
    shutil.copy2(png_path, PACKAGE_ED_DIR / png_path.name)

    print(f"Wrote {pdf_path}")
    print(f"Wrote {png_path}")


if __name__ == "__main__":
    main()
