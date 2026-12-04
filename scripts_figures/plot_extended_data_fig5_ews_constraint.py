#!/usr/bin/env python3
"""
Extended Data Fig. 5 - Classical early-warning constraints.

Caption draft:
Extended Data Fig. 5 | Early-warning metrics constrain the transition signal and
the tipping interpretation. a, Kendall's tau trends for variance and
lag-1 autocorrelation (AR1) across the old-to-young approach interval
(77.0-72.3 m), tested against IAAFT surrogates. Filled symbols indicate
surrogate p <= 0.05. Variance is more consistently positive and
surrogate-significant than AR1; scan magnetic susceptibility does not
show the same positive approach trend. b, Window-sensitivity summary for the
same selected proxies using loess detrending. Lines show median Kendall's tau
across proxies for centered and old-side trailing windows. The window dependence
of AR1 limits a classical bifurcation-tipping diagnosis based on critical
slowing down alone; the EWS results are used as a constraint on mechanism. Data
sources: outputs/paper1_workflow/05_ews/ews_iaaft_surrogate_summary_core_proxy.csv
and ews_window_sensitivity_kendall_no_matrices.csv.
"""
from __future__ import annotations

import os
import shutil
import sys
from pathlib import Path


def find_project_root() -> Path:
    here = Path(__file__).resolve()
    candidates = [here.parents[1], here.parents[2], here.parents[3]]
    for candidate in candidates:
        if (candidate / "data" / "workflow" / "05_ews").exists():
            return candidate
    return here.parents[1]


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
from matplotlib.lines import Line2D

from figure_style import COLORS, TEXT_WIDTH_MM, mm_to_inches, panel_label, setup_style


CURRENT_EWS_DIR = PROJECT_ROOT / "data" / "workflow" / "05_ews"
ARCHIVE_EWS_DIR = PROJECT_ROOT / "data" / "workflow" / "05_ews"
EWS_DIR = PROJECT_ROOT / "data" / "workflow" / "05_ews"
OUT_DIR = PROJECT_ROOT / "outputs" / "figures"
PACKAGE_ED_DIR = PROJECT_ROOT / "outputs" / "extended_data"
OUT_STEM = "extended_data_fig5_ews_constraint"

SURROGATE_FILE = EWS_DIR / "ews_iaaft_surrogate_summary_core_proxy.csv"
SENSITIVITY_FILE = EWS_DIR / "ews_window_sensitivity_kendall_no_matrices.csv"

SELECTED_SERIES = ["Ti_Ca", "Rb_Sr", "Ca_Sr", "MS", "PC1"]
LABELS = {
    "PC1": "PC1",
    "MS": "Scan MS",
    "Ti_Ca": "Ti/Ca",
    "Rb_Sr": "Rb/Sr",
    "Ca_Sr": "Ca/Sr",
}
METRIC_LABELS = {"variance": "Variance", "ar1": "AR1"}
METRIC_COLORS = {"variance": COLORS["pos"], "ar1": COLORS["neg"]}
METRIC_MARKERS = {"variance": "o", "ar1": "D"}


def load_surrogate() -> pd.DataFrame:
    data = pd.read_csv(SURROGATE_FILE)
    data = data[data["series"].isin(SELECTED_SERIES)].copy()
    data = data[data["metric"].isin(["variance", "ar1"])].copy()
    data["series"] = pd.Categorical(data["series"], categories=SELECTED_SERIES, ordered=True)
    data["metric"] = pd.Categorical(data["metric"], categories=["variance", "ar1"], ordered=True)
    return data.sort_values(["series", "metric"])


def load_sensitivity() -> pd.DataFrame:
    data = pd.read_csv(SENSITIVITY_FILE)
    data = data[
        data["series"].isin(SELECTED_SERIES)
        & data["metric"].isin(["variance", "ar1"])
        & data["detrending"].eq("loess")
        & data["window_m"].isin([2.0, 3.0, 4.0, 5.0, 6.0, 8.0])
    ].copy()
    return data


def plot_surrogate_panel(ax: plt.Axes, data: pd.DataFrame) -> None:
    y_lookup = {series: i for i, series in enumerate(SELECTED_SERIES)}
    offsets = {"variance": -0.16, "ar1": 0.16}
    ax.axvline(0, color="#444444", lw=0.75, zorder=0)

    for _, row in data.iterrows():
        metric = str(row["metric"])
        series = str(row["series"])
        y = y_lookup[series] + offsets[metric]
        tau = float(row["observed_tau"])
        sig = float(row["surrogate_p_two_sided"]) <= 0.05
        color = METRIC_COLORS[metric]
        marker = METRIC_MARKERS[metric]
        ax.scatter(
            tau,
            y,
            s=43,
            marker=marker,
            facecolor=color if sig else "white",
            edgecolor=color,
            linewidth=1.0,
            zorder=3,
        )
        ax.plot(
            [float(row["surrogate_tau_q025"]), float(row["surrogate_tau_q975"])],
            [y, y],
            color="#c8c8c8",
            lw=0.85,
            zorder=1,
        )

    ax.set_yticks(range(len(SELECTED_SERIES)), [LABELS[s] for s in SELECTED_SERIES])
    ax.invert_yaxis()
    ax.set_xlim(-1.02, 1.02)
    ax.set_xlabel(r"Kendall's $\tau$ toward transition")
    ax.set_title("Surrogate-tested EWS trends")
    ax.grid(False)
    for spine in ["top", "right", "left"]:
        ax.spines[spine].set_visible(False)
    ax.tick_params(axis="y", length=0)

    handles = [
        Line2D([0], [0], marker="o", color="none", markerfacecolor=METRIC_COLORS["variance"], markeredgecolor=METRIC_COLORS["variance"], markersize=5.5, label="Variance"),
        Line2D([0], [0], marker="D", color="none", markerfacecolor=METRIC_COLORS["ar1"], markeredgecolor=METRIC_COLORS["ar1"], markersize=5.2, label="AR1"),
        Line2D([0], [0], marker="o", color="none", markerfacecolor="#555555", markeredgecolor="#555555", markersize=5.2, label="filled: p ≤ 0.05"),
        Line2D([0], [0], marker="o", color="none", markerfacecolor="white", markeredgecolor="#555555", markersize=5.2, label="open: p > 0.05"),
        Line2D([0], [0], color="#c8c8c8", lw=1.0, label="IAAFT surrogate 95% range"),
    ]
    ax.legend(
        handles=handles,
        loc="upper left",
        bbox_to_anchor=(0.0, -0.15),
        ncol=3,
        frameon=False,
        borderaxespad=0.0,
        handletextpad=0.45,
        columnspacing=0.85,
        labelspacing=0.35,
        handlelength=1.4,
    )


def plot_sensitivity_panel(ax: plt.Axes, data: pd.DataFrame) -> None:
    summary = (
        data.groupby(["metric", "window_type", "window_m"], as_index=False)
        .agg(median_tau=("tau_old_to_young", "median"), positive_fraction=("tau_old_to_young", lambda x: float(np.mean(np.asarray(x) > 0))))
    )
    line_styles = {"centered": "-", "trailing_old_side": (0, (3, 2))}
    labels = {"centered": "centered", "trailing_old_side": "old-side trailing"}
    for metric in ["variance", "ar1"]:
        for window_type in ["centered", "trailing_old_side"]:
            sub = summary[(summary["metric"].eq(metric)) & (summary["window_type"].eq(window_type))].sort_values("window_m")
            if sub.empty:
                continue
            ax.plot(
                sub["window_m"],
                sub["median_tau"],
                color=METRIC_COLORS[metric],
                lw=1.15,
                ls=line_styles[window_type],
                marker=METRIC_MARKERS[metric],
                markersize=3.8,
                label=f"{METRIC_LABELS[metric]}, {labels[window_type]}",
            )

    ax.axhline(0, color="#444444", lw=0.75)
    ax.set_ylim(-0.9, 1.0)
    ax.set_xlim(1.7, 9.65)
    ax.set_xticks([2, 3, 4, 5, 6, 8])
    ax.set_xlabel("Window length (m)")
    ax.set_ylabel(r"Median Kendall's $\tau$")
    ax.set_title("Window sensitivity")
    ax.grid(False)
    for spine in ["top", "right"]:
        ax.spines[spine].set_visible(False)

    end_labels = {
        ("variance", "centered"): ("Variance, centered", -0.07),
        ("variance", "trailing_old_side"): ("Variance, trailing", 0.08),
        ("ar1", "centered"): ("AR1, centered", 0.00),
        ("ar1", "trailing_old_side"): ("AR1, trailing", -0.03),
    }
    for metric in ["variance", "ar1"]:
        for window_type in ["centered", "trailing_old_side"]:
            sub = summary[(summary["metric"].eq(metric)) & (summary["window_type"].eq(window_type))].sort_values("window_m")
            if sub.empty:
                continue
            last = sub.iloc[-1]
            label, y_offset = end_labels[(metric, window_type)]
            ax.text(
                float(last["window_m"]) + 0.16,
                float(last["median_tau"]) + y_offset,
                label,
                color=METRIC_COLORS[metric],
                ha="left",
                va="center",
                fontsize=5.4,
                bbox={"boxstyle": "square,pad=0.08", "fc": "white", "ec": "none", "alpha": 0.78},
                clip_on=False,
            )


def write_summary(data: pd.DataFrame, sensitivity: pd.DataFrame) -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    rows = []
    for metric, sub in data.groupby("metric", observed=False):
        rows.append(
            {
                "metric": metric,
                "selected_proxy_n": int(sub["series"].nunique()),
                "positive_tau_n": int((sub["observed_tau"] > 0).sum()),
                "surrogate_p_le_0p05_n": int((sub["surrogate_p_two_sided"] <= 0.05).sum()),
                "median_tau": float(sub["observed_tau"].median()),
            }
        )
    pd.DataFrame(rows).to_csv(OUT_DIR / f"{OUT_STEM}_summary.csv", index=False)
    sensitivity.to_csv(OUT_DIR / f"{OUT_STEM}_window_sensitivity_input.csv", index=False)


def main() -> None:
    setup_style()
    surrogate = load_surrogate()
    sensitivity = load_sensitivity()
    write_summary(surrogate, sensitivity)

    fig, axes = plt.subplots(
        1,
        2,
        figsize=mm_to_inches(TEXT_WIDTH_MM, 94),
        gridspec_kw={"width_ratios": [1.03, 1.28], "wspace": 0.34},
    )
    plot_surrogate_panel(axes[0], surrogate)
    plot_sensitivity_panel(axes[1], sensitivity)
    panel_label(axes[0], "a", x=-0.14, y=1.04)
    panel_label(axes[1], "b", x=-0.12, y=1.04)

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
