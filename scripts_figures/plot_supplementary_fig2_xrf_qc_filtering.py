#!/usr/bin/env python3
"""
Supplementary Fig. 5 - XRF quality-control filtering.

Caption draft:
Supplementary Fig. 5. XRF quality-control filtering. a, Retained XRF rows per
1 m depth bin across the analysed core interval. b, Rows removed per 1 m depth
bin after the sequential QC workflow. c, Sequential QC removals by depth and
QC step. The shaded interval marks 65-78 m. The PETM interval retained 3,221
of 3,481 rows (92.5%), compared with 35,003 of 45,335 rows (77.2%) across the
analysed core interval.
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

import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from figure_style import COLORS, TEXT_WIDTH_MM, mm_to_inches, panel_label, setup_style


ARCHIVE_QC = PROJECT_ROOT / "data" / "qc"
CURRENT_QC = PROJECT_ROOT / "data" / "qc"
QC_DIR = PROJECT_ROOT / "data" / "qc"

FLAGGED_CSV = QC_DIR / "xrf_qc_flagged.csv"
OUT_DIR = PROJECT_ROOT / "outputs" / "figures"
FIGURE_DATA_DIR = PROJECT_ROOT / "data" / "active_si_figure_data"
OUT_STEM = 'Supplementary_Fig2_xrf_qc_filtering'

DEPTH_COL = "Depth"
PETM_INTERVAL = (65.0, 78.0)
DEPTH_LIM = (151.0, 0.0)
EXPORT_WIDTH_MM = 95.0
EXPORT_HEIGHT_MM = 184.0

EXPECTED_COUNTS = {
    "whole_total": 45335,
    "whole_retained": 35003,
    "petm_total": 3481,
    "petm_retained": 3221,
    "steps": {
        "cps total": 457,
        "MSE > 5": 7772,
        "|surface slope| > 0.1": 262,
        "Ar": 1770,
        "validity != 1": 71,
    },
}

STEP_DEFS = [
    ("cps total", "flag_cps", "#6f6f6f"),
    ("MSE > 5", "flag_mse", COLORS["pos"]),
    ("|surface slope| > 0.1", "flag_surface_slope", COLORS["pc1"]),
    ("Ar", "flag_ar", COLORS["sr"]),
    ("validity != 1", "flag_validity", "#7a4e9d"),
]

STEP_DISPLAY = {
    "cps total": "cps total",
    "MSE > 5": "MSE",
    "|surface slope| > 0.1": "surface slope",
    "Ar": "Ar",
    "validity != 1": "validity",
}


def classify_sequential_qc(flagged: pd.DataFrame) -> pd.DataFrame:
    df = flagged.copy()
    df[DEPTH_COL] = pd.to_numeric(df[DEPTH_COL], errors="coerce")
    df["cps"] = pd.to_numeric(df["cps"], errors="coerce")
    df = df.dropna(subset=[DEPTH_COL, "cps"]).copy()

    active = pd.Series(True, index=df.index)
    df["qc_state"] = "retained"
    df["removal_step"] = "retained"

    for step_label, flag_col, _color in STEP_DEFS:
        flag = df[flag_col].astype(bool)
        removed = active & ~flag
        df.loc[removed, "qc_state"] = "removed"
        df.loc[removed, "removal_step"] = step_label
        active &= flag

    return df


def validate_counts(qc: pd.DataFrame) -> None:
    retained = int(qc["qc_state"].eq("retained").sum())
    petm = qc[qc[DEPTH_COL].between(*PETM_INTERVAL)]
    petm_retained = int(petm["qc_state"].eq("retained").sum())
    checks = [
        ("whole_total", len(qc), EXPECTED_COUNTS["whole_total"]),
        ("whole_retained", retained, EXPECTED_COUNTS["whole_retained"]),
        ("petm_total", len(petm), EXPECTED_COUNTS["petm_total"]),
        ("petm_retained", petm_retained, EXPECTED_COUNTS["petm_retained"]),
    ]
    for name, observed, expected in checks:
        if observed != expected:
            raise ValueError(f"{name} mismatch: observed {observed}, expected {expected}")

    step_counts = qc.loc[qc["qc_state"].eq("removed"), "removal_step"].value_counts().to_dict()
    for step, expected in EXPECTED_COUNTS["steps"].items():
        observed = int(step_counts.get(step, 0))
        if observed != expected:
            raise ValueError(f"{step} removal count mismatch: observed {observed}, expected {expected}")


def one_m_retention(qc: pd.DataFrame) -> pd.DataFrame:
    edges = np.arange(0.0, 152.0, 1.0)
    work = qc[(qc[DEPTH_COL] >= 0.0) & (qc[DEPTH_COL] <= 151.0)].copy()
    work["bin_1m"] = pd.cut(work[DEPTH_COL], bins=edges, include_lowest=True, right=False)
    grouped = (
        work.groupby("bin_1m", observed=False)
        .agg(n_total=(DEPTH_COL, "size"), n_retained=("qc_state", lambda s: int((s == "retained").sum())))
        .reset_index()
    )
    grouped["depth_mid"] = grouped["bin_1m"].map(lambda interval: (float(interval.left) + float(interval.right)) / 2.0).astype(float)
    grouped["retention_pct"] = np.where(grouped["n_total"].gt(0), grouped["n_retained"] / grouped["n_total"] * 100.0, np.nan)
    grouped["n_removed"] = grouped["n_total"] - grouped["n_retained"]
    grouped["in_petm"] = grouped["depth_mid"].between(*PETM_INTERVAL)
    return grouped


def one_m_step_counts(qc: pd.DataFrame) -> pd.DataFrame:
    edges = np.arange(0.0, 152.0, 1.0)
    removed = qc[qc["qc_state"].eq("removed")].copy()
    removed["bin_1m"] = pd.cut(removed[DEPTH_COL], bins=edges, include_lowest=True, right=False)
    rows = []
    for step_label, _flag_col, color in STEP_DEFS:
        sub = removed[removed["removal_step"].eq(step_label)]
        counts = sub.groupby("bin_1m", observed=False).size()
        for interval in pd.IntervalIndex(counts.index):
            rows.append(
                {
                    "step": step_label,
                    "display_step": STEP_DISPLAY[step_label],
                    "depth_mid": (float(interval.left) + float(interval.right)) / 2.0,
                    "n_removed": int(counts.loc[interval]),
                    "color": color,
                }
            )
    return pd.DataFrame(rows)


def step_totals(qc: pd.DataFrame) -> pd.DataFrame:
    counts = qc.loc[qc["qc_state"].eq("removed"), "removal_step"].value_counts().reindex([step[0] for step in STEP_DEFS], fill_value=0)
    return pd.DataFrame(
        {
            "step": counts.index.astype(str),
            "n_removed": counts.to_numpy(int),
            "color": [step[2] for step in STEP_DEFS],
        }
    )


def shade_petm(ax: plt.Axes) -> None:
    ax.axhspan(PETM_INTERVAL[0], PETM_INTERVAL[1], color="#f3b7a7", alpha=0.18, lw=0, zorder=0)


def style_depth_axis(ax: plt.Axes) -> None:
    ax.set_ylim(*DEPTH_LIM)
    ax.set_ylabel("Depth (m)")
    ax.tick_params(axis="both", length=2.0, pad=1.4)
    for spine in ["top", "right"]:
        ax.spines[spine].set_visible(False)
    for spine in ["left", "bottom"]:
        ax.spines[spine].set_linewidth(0.65)


def plot_retention(ax: plt.Axes, retention: pd.DataFrame) -> None:
    shade_petm(ax)
    valid = retention.dropna(subset=["retention_pct"]).copy()
    ax.scatter(valid.loc[~valid["in_petm"], "retention_pct"], valid.loc[~valid["in_petm"], "depth_mid"], s=8, color="#9a9a9a", alpha=0.62, lw=0)
    ax.scatter(valid.loc[valid["in_petm"], "retention_pct"], valid.loc[valid["in_petm"], "depth_mid"], s=11, color=COLORS["carbon"], alpha=0.88, lw=0)
    ax.axvline(EXPECTED_COUNTS["whole_retained"] / EXPECTED_COUNTS["whole_total"] * 100.0, color="#303030", lw=0.75, ls=(0, (3, 3)))
    ax.set_xlim(0, 100)
    ax.set_xticks([0, 50, 100])
    ax.set_xlabel("Retained rows (%)")
    ax.set_title("Retention", pad=7)
    style_depth_axis(ax)


def plot_removed_depth(ax: plt.Axes, retention: pd.DataFrame) -> None:
    shade_petm(ax)
    colors = np.where(retention["in_petm"], COLORS["carbon"], "#8e8e8e")
    ax.barh(retention["depth_mid"], retention["n_removed"], height=0.78, color=colors, alpha=0.72, lw=0)
    ax.set_xlim(0, max(20.0, float(retention["n_removed"].max()) * 1.08))
    ax.set_xticks([0, 100, 200, 300])
    ax.set_xlabel("Rows removed")
    ax.set_title("Removed rows", pad=7)
    style_depth_axis(ax)


def plot_steps_by_depth(ax: plt.Axes, step_counts: pd.DataFrame) -> None:
    shade_petm(ax)
    wide = (
        step_counts.pivot_table(index="depth_mid", columns="step", values="n_removed", aggfunc="sum", fill_value=0)
        .reset_index()
        .sort_values("depth_mid")
    )
    left = np.zeros(len(wide), dtype=float)
    for step_label, _flag_col, color in STEP_DEFS:
        vals = wide.get(step_label, pd.Series(0, index=wide.index)).to_numpy(float)
        ax.barh(wide["depth_mid"], vals, left=left, height=0.78, color=color, alpha=0.76, lw=0)
        left += vals
    ax.set_xlim(0, max(20.0, float(left.max()) * 1.08))
    ax.set_xticks([0, 100, 200, 300])
    ax.set_xlabel("Rows removed")
    ax.set_title("QC steps", pad=7)
    handles = [mpatches.Patch(color=color, alpha=0.76, label=STEP_DISPLAY[step_label]) for step_label, _flag_col, color in STEP_DEFS]
    ax.legend(
        handles=handles,
        loc="upper center",
        bbox_to_anchor=(0.5, -0.30),
        frameon=True,
        facecolor="white",
        edgecolor="none",
        framealpha=0.84,
        fontsize=6.0,
        ncol=3,
        columnspacing=0.7,
        handlelength=0.9,
        borderpad=0.24,
        labelspacing=0.25,
    )
    style_depth_axis(ax)


def write_summary(retention: pd.DataFrame, totals: pd.DataFrame, step_counts: pd.DataFrame) -> None:
    FIGURE_DATA_DIR.mkdir(parents=True, exist_ok=True)
    retention.to_csv(FIGURE_DATA_DIR / f"{OUT_STEM}_retention_by_1m_bin.csv", index=False)
    totals.to_csv(FIGURE_DATA_DIR / f"{OUT_STEM}_qc_step_totals.csv", index=False)
    step_counts.to_csv(FIGURE_DATA_DIR / f"{OUT_STEM}_qc_step_counts_by_1m_bin.csv", index=False)


def main() -> None:
    setup_style()
    flagged = pd.read_csv(FLAGGED_CSV)
    qc = classify_sequential_qc(flagged)
    validate_counts(qc)
    retention = one_m_retention(qc)
    totals = step_totals(qc)
    step_counts = one_m_step_counts(qc)
    write_summary(retention, totals, step_counts)

    fig, axes = plt.subplots(
        3,
        1,
        figsize=mm_to_inches(EXPORT_WIDTH_MM, EXPORT_HEIGHT_MM),
        sharey=True,
        gridspec_kw={"height_ratios": [0.9, 0.86, 1.05], "hspace": 0.56},
    )

    plot_retention(axes[0], retention)
    plot_removed_depth(axes[1], retention)
    plot_steps_by_depth(axes[2], step_counts)

    for label, ax in zip(["a", "b", "c"], axes):
        panel_label(ax, label, x=-0.075, y=1.06)

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUT_DIR / f"{OUT_STEM}.pdf", bbox_inches="tight")
    fig.savefig(OUT_DIR / f"{OUT_STEM}.png", dpi=300, bbox_inches="tight")
    plt.close(fig)

    print(f"Wrote {OUT_DIR / (OUT_STEM + '.pdf')}")
    print(f"Wrote {OUT_DIR / (OUT_STEM + '.png')}")


if __name__ == "__main__":
    main()
