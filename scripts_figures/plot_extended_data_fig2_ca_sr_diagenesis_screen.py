#!/usr/bin/env python3
"""
SI figure - Ca/Sr diagenesis screen.

Caption draft:
Supplementary Fig. X | Ca/Sr preservation screen for the Qimugen PETM
interval. a, Depth profiles of carbonate delta13Ccarb, carbonate delta18Ocarb,
XRF Ca/Sr and XRF Mn/Sr across the working PETM interval. XRF ratios are shown as depth-binned
median values; isotope data are discrete carbonate samples. b, Carbonate
delta13Ccarb-delta18Ocarb cross-plot, with samples from 65.1-77.0 m coloured by working CIE
stage and all other samples shown in grey. c, XRF Ca/Sr and Mn/Sr departures
from the pre-CIE median, using the same binned XRF series as in panel a and plotted on
an XRF scanner ln-ratio scale. PETM Ca/Sr rises without a matching Mn/Sr
increase. PETM Ca/Sr-d18O correlation is calculated after linear interpolation
of the binned XRF Ca/Sr series to discrete carbonate-isotope depths.
"""
from __future__ import annotations

import os
import sys
from pathlib import Path

SCRIPT_DIR = Path(__file__).resolve().parent
PROJECT_ROOT = Path(__file__).resolve().parents[1]
FIGURE_PACKAGE = PROJECT_ROOT
WORKFLOW_DIR = PROJECT_ROOT / "data" / "workflow"
ROOT = PROJECT_ROOT
STYLE_DIR = PROJECT_ROOT / "scripts_figures"
sys.path.insert(0, str(STYLE_DIR))
CACHE_DIR = PROJECT_ROOT / "outputs" / ".cache" / "matplotlib"
CACHE_DIR.mkdir(parents=True, exist_ok=True)
os.environ.setdefault("MPLCONFIGDIR", str(CACHE_DIR))
os.environ.setdefault("XDG_CACHE_HOME", str(CACHE_DIR))

import matplotlib

matplotlib.use("Agg")

import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats

from figure_style import (
    COLORS,
    TEXT_WIDTH_MM,
    add_reference_line_labels,
    add_reference_lines,
    add_stage_bands,
    mm_to_inches,
    panel_label,
    setup_style,
)


OUT_STEM = 'extended_data_fig2_ca_sr_diagenesis_screen'
SI_DIR = PROJECT_ROOT / "outputs" / "supplementary_figures"
FIGURE_DATA_DIR = PROJECT_ROOT / "data" / "active_si_figure_data"

XRF_FILE = ROOT / "data" / "source_standardized" / "xrf_qc_filtered.csv"
ISOTOPE_FILE = ROOT / "data" / "source_standardized" / "carbon_isotope_standardized.csv"
STAGES_FILE = PROJECT_ROOT / "data" / "active_figure_data" / "fig3_cie_stage_bands_review_v1.csv"

PLOT_WINDOW = (65.1, 77.0)
PETM_WINDOW = (65.1, 73.0)
PRE_CIE_WINDOW = (73.0, 77.0)
Y_LIM = (77.2, 64.9)
BIN_SIZE_M = 0.05

TRACKS = [
    ("d13C", "d13C", "Depth_sample", COLORS["carbon"], "$\\delta^{13}C_{\\rm carb}$\n(‰ VPDB)", "isotope"),
    ("d18O", "d18O", "Depth_sample", COLORS["neutral"], "$\\delta^{18}O_{\\rm carb}$\n(‰ VPDB)", "isotope"),
    ("Ca/Sr", "Ca_Sr", "Depth", COLORS["ca"], "Ca/Sr\nXRF ratio", "xrf"),
    ("Mn/Sr", "Mn_Sr", "Depth", COLORS["sr"], "Mn/Sr\nXRF ratio", "xrf"),
]

STAGE_ORDER = ["POE", "Onset", "Peak", "Core", "Recovery"]
STAGE_DISPLAY = {
    "POE": "Pre-onset",
    "Onset": "Onset",
    "Peak": "Peak",
    "Core": "Core",
    "Recovery": "Recovery",
}


def load_stages() -> pd.DataFrame:
    stages = pd.read_csv(STAGES_FILE)
    for col in ["top_depth_m", "base_depth_m"]:
        stages[col] = pd.to_numeric(stages[col], errors="coerce")
    return stages.dropna(subset=["top_depth_m", "base_depth_m"]).copy()


def stage_for_depth(depth: float, stages: pd.DataFrame) -> str:
    for _, row in stages.iterrows():
        lo = min(float(row["top_depth_m"]), float(row["base_depth_m"]))
        hi = max(float(row["top_depth_m"]), float(row["base_depth_m"]))
        if lo <= depth <= hi:
            return str(row["stage_short"])
    return "outside"


def stage_palette(stages: pd.DataFrame) -> dict[str, str]:
    return {str(row["stage_short"]): str(row["fill"]) for _, row in stages.iterrows()}


def stage_display(stage: str) -> str:
    return STAGE_DISPLAY.get(str(stage), str(stage))


def stage_depth_range(row: pd.Series) -> str:
    lo = min(float(row["top_depth_m"]), float(row["base_depth_m"]))
    hi = max(float(row["top_depth_m"]), float(row["base_depth_m"]))
    return f"{hi:.1f}-{lo:.1f} m"


def stage_tick_label(stage: str, stages: pd.DataFrame) -> str:
    match = stages[stages["stage_short"].astype(str).eq(stage)]
    if match.empty:
        return stage_display(stage)
    return f"{stage_display(stage)}\n{stage_depth_range(match.iloc[0])}"


def load_xrf_binned() -> pd.DataFrame:
    xrf = pd.read_csv(XRF_FILE)
    for col in ["Depth", "Ca", "Sr", "Mn", "Fe"]:
        xrf[col] = pd.to_numeric(xrf[col], errors="coerce")
    xrf = xrf.dropna(subset=["Depth", "Ca", "Sr", "Mn", "Fe"]).copy()
    xrf = xrf[(xrf["Ca"] > 0) & (xrf["Sr"] > 0) & (xrf["Mn"] >= 0)].copy()
    xrf["Depth_5cm"] = np.round(xrf["Depth"] / BIN_SIZE_M) * BIN_SIZE_M
    xrf["Ca_Sr_row"] = xrf["Ca"] / xrf["Sr"]
    xrf["Mn_Sr_row"] = xrf["Mn"] / xrf["Sr"]
    binned = (
        xrf.groupby("Depth_5cm", as_index=False)
        .agg(
            Depth=("Depth_5cm", "first"),
            n_xrf=("Depth", "size"),
            Ca_Sr=("Ca_Sr_row", "median"),
            Mn_Sr=("Mn_Sr_row", "median"),
            Ca=("Ca", "median"),
            Sr=("Sr", "median"),
            Mn=("Mn", "median"),
            Fe=("Fe", "median"),
        )
        .sort_values("Depth")
    )
    binned["ln_Ca_Sr"] = np.log(binned["Ca_Sr"])
    binned["ln_Mn_Sr"] = np.log(binned["Mn_Sr"])
    return binned


def load_isotope() -> pd.DataFrame:
    iso = pd.read_csv(ISOTOPE_FILE)
    for col in ["Depth_sample", "d13C", "d18O"]:
        iso[col] = pd.to_numeric(iso[col], errors="coerce")
    return iso.dropna(subset=["Depth_sample", "d13C", "d18O"]).sort_values("Depth_sample")


def add_stage_labels_on_depth_axis(ax: plt.Axes, stages: pd.DataFrame) -> None:
    transform = ax.get_yaxis_transform()
    for _, row in stages.iterrows():
        lo = min(float(row["top_depth_m"]), float(row["base_depth_m"]))
        hi = max(float(row["top_depth_m"]), float(row["base_depth_m"]))
        if hi < PLOT_WINDOW[0] or lo > PLOT_WINDOW[1]:
            continue
        mid = (max(lo, PLOT_WINDOW[0]) + min(hi, PLOT_WINDOW[1])) / 2.0
        ax.text(1.025, mid, stage_display(str(row["stage_short"])), transform=transform, ha="left", va="center", fontsize=4.6, color="#505050", clip_on=False)


def clean_depth_axis(ax: plt.Axes, *, ylabel: bool) -> None:
    ax.set_ylim(*Y_LIM)
    ax.grid(False)
    ax.set_ylabel("Depth (m)" if ylabel else "")
    ax.tick_params(axis="y", labelleft=ylabel)
    ax.set_yticks([65, 67, 69, 71, 73, 75, 77])
    for spine in ["top", "right"]:
        ax.spines[spine].set_visible(False)


def plot_profile_group(fig: plt.Figure, spec, xrf: pd.DataFrame, iso: pd.DataFrame, stages: pd.DataFrame) -> list[plt.Axes]:
    subgs = spec.subgridspec(1, 4, wspace=0.16)
    axes = [fig.add_subplot(subgs[0, i]) for i in range(4)]
    data_map = {"xrf": xrf[xrf["Depth"].between(*PLOT_WINDOW)], "isotope": iso[iso["Depth_sample"].between(*PLOT_WINDOW)]}
    for idx, (ax, (label, value_col, depth_col, color, title, source)) in enumerate(zip(axes, TRACKS)):
        add_stage_bands(ax, stages, alpha=0.16)
        add_reference_lines(ax)
        sub = data_map[source].dropna(subset=[value_col, depth_col]).sort_values(depth_col)
        if source == "xrf":
            ax.plot(sub[value_col], sub[depth_col], color=color, lw=0.92, zorder=3)
        else:
            ax.plot(sub[value_col], sub[depth_col], color=color, lw=0.55, alpha=0.38, zorder=2)
            ax.scatter(sub[value_col], sub[depth_col], s=12, color=color, edgecolor="white", linewidth=0.35, zorder=4)
        ax.set_title(title, fontweight="bold", pad=3.2)
        ax.tick_params(axis="x", colors=color)
        ax.spines["bottom"].set_color(color)
        clean_depth_axis(ax, ylabel=(idx == 0))
        if idx == 3:
            add_reference_line_labels(ax)
            add_stage_labels_on_depth_axis(ax, stages)
    panel_label(axes[0], "a", x=-0.34, y=1.03)
    return axes


def corr_text(df: pd.DataFrame, x_col: str, y_col: str) -> str:
    sub = df[[x_col, y_col]].replace([np.inf, -np.inf], np.nan).dropna()
    if len(sub) < 3 or sub[x_col].nunique() < 2 or sub[y_col].nunique() < 2:
        return "r = NA"
    r, p = stats.pearsonr(sub[x_col], sub[y_col])
    if p < 0.001:
        p_txt = "p < 0.001"
    else:
        p_txt = f"p = {p:.3f}"
    return f"r = {r:.2f}, {p_txt}, n = {len(sub)}"


def corr_values(df: pd.DataFrame, x_col: str, y_col: str) -> dict[str, float]:
    sub = df[[x_col, y_col]].replace([np.inf, -np.inf], np.nan).dropna()
    out = {"n": float(len(sub)), "pearson_r": np.nan, "r_squared": np.nan, "p": np.nan}
    if len(sub) >= 3 and sub[x_col].nunique() > 1 and sub[y_col].nunique() > 1:
        r, p = stats.pearsonr(sub[x_col], sub[y_col])
        out.update({"pearson_r": float(r), "r_squared": float(r * r), "p": float(p)})
    return out


def format_corr_short(values: dict[str, float]) -> str:
    if np.isnan(values["pearson_r"]):
        return "r = NA"
    p = values["p"]
    p_txt = "p < 0.001" if p < 0.001 else f"p = {p:.3f}"
    return f"r = {values['pearson_r']:.2f}, {p_txt}, n = {int(values['n'])}"


def interpolate_xrf_to_isotope_depths(xrf: pd.DataFrame, iso: pd.DataFrame) -> pd.DataFrame:
    source = xrf.dropna(subset=["Depth", "Ca_Sr", "ln_Ca_Sr"]).sort_values("Depth")
    target = iso.dropna(subset=["Depth_sample", "d18O"]).copy().sort_values("Depth_sample")
    if source.empty or target.empty:
        target["Ca_Sr_interp_5cm"] = np.nan
        target["ln_Ca_Sr_interp_5cm"] = np.nan
        return target
    target["Ca_Sr_interp_5cm"] = np.interp(
        target["Depth_sample"].to_numpy(),
        source["Depth"].to_numpy(),
        source["Ca_Sr"].to_numpy(),
        left=np.nan,
        right=np.nan,
    )
    target["ln_Ca_Sr_interp_5cm"] = np.interp(
        target["Depth_sample"].to_numpy(),
        source["Depth"].to_numpy(),
        source["ln_Ca_Sr"].to_numpy(),
        left=np.nan,
        right=np.nan,
    )
    return target


def add_stage_legend(ax: plt.Axes, stages: pd.DataFrame, *, loc: str) -> None:
    handles = []
    for _, row in stages.iterrows():
        if str(row["stage_short"]) in set(STAGE_ORDER):
            handles.append(
                mpatches.Patch(
                    facecolor=str(row["fill"]),
                    edgecolor="#777777",
                    linewidth=0.25,
                    label=stage_display(str(row["stage_short"])),
                )
            )
    ax.legend(
        handles=handles,
        loc=loc,
        frameon=True,
        facecolor="white",
        edgecolor="none",
        framealpha=0.82,
        fontsize=5.6,
        ncol=2,
        columnspacing=0.7,
        handlelength=0.9,
        borderpad=0.24,
        labelspacing=0.25,
    )


def plot_d13c_d18o(ax: plt.Axes, iso: pd.DataFrame, stages: pd.DataFrame, palette: dict[str, str]) -> None:
    work = iso.copy()
    work["stage_short"] = work["Depth_sample"].map(lambda d: stage_for_depth(float(d), stages))
    outside = work[work["stage_short"].eq("outside")]
    ax.scatter(outside["d18O"], outside["d13C"], s=12, color="#b8b8b8", alpha=0.38, linewidths=0, zorder=1)
    for stage in STAGE_ORDER:
        sub = work[work["stage_short"].eq(stage)]
        if sub.empty:
            continue
        ax.scatter(
            sub["d18O"],
            sub["d13C"],
            s=22,
            color=palette[stage],
            edgecolor="#555555",
            linewidth=0.35,
            alpha=0.98,
            zorder=3,
        )
    interval = work[work["Depth_sample"].between(*PLOT_WINDOW)]
    ax.text(
        0.97,
        0.05,
        "65.1-77.0 m\n" + corr_text(interval, "d18O", "d13C"),
        transform=ax.transAxes,
        ha="right",
        va="bottom",
        fontsize=5.4,
        color="#404040",
        bbox=dict(facecolor="white", edgecolor="none", alpha=0.78, pad=1.0),
    )
    ax.set_xlabel("$\\delta^{18}O_{\\rm carb}$ (‰ VPDB)")
    ax.set_ylabel("$\\delta^{13}C_{\\rm carb}$ (‰ VPDB)")
    ax.set_title("Carbonate isotope covariation", fontweight="bold", pad=3.2)
    for spine in ["top", "right"]:
        ax.spines[spine].set_visible(False)
    add_stage_legend(ax, stages, loc="upper left")
    panel_label(ax, "b", x=-0.16, y=1.03)


def stage_departures(xrf: pd.DataFrame, stages: pd.DataFrame) -> pd.DataFrame:
    work = xrf.copy()
    work["stage_short"] = work["Depth"].map(lambda d: stage_for_depth(float(d), stages))
    baseline = work[work["Depth"].between(*PRE_CIE_WINDOW)]
    baselines = {
        "ln(Ca/Sr)": float(baseline["ln_Ca_Sr"].median()),
        "ln(Mn/Sr)": float(baseline["ln_Mn_Sr"].median()),
    }
    rows = []
    for stage in STAGE_ORDER:
        sub = work[work["stage_short"].eq(stage)]
        for proxy, col, color in [
            ("ln(Ca/Sr)", "ln_Ca_Sr", COLORS["ca"]),
            ("ln(Mn/Sr)", "ln_Mn_Sr", COLORS["sr"]),
        ]:
            values = sub[col].dropna() - baselines[proxy]
            rows.append(
                {
                    "stage": stage,
                    "proxy": proxy,
                    "color": color,
                    "n": int(values.size),
                    "median": float(values.median()) if values.size else np.nan,
                    "q25": float(values.quantile(0.25)) if values.size else np.nan,
                    "q75": float(values.quantile(0.75)) if values.size else np.nan,
                }
            )
    return pd.DataFrame(rows)


def plot_xrf_departures(
    ax: plt.Axes,
    xrf: pd.DataFrame,
    iso_interp: pd.DataFrame,
    stages: pd.DataFrame,
) -> None:
    summary = stage_departures(xrf, stages)
    stages_order = STAGE_ORDER
    x_positions = {stage: idx for idx, stage in enumerate(stages_order)}
    offsets = {"ln(Ca/Sr)": -0.11, "ln(Mn/Sr)": 0.11}
    markers = {"ln(Ca/Sr)": "o", "ln(Mn/Sr)": "s"}
    labels_added: set[str] = set()

    ax.axhline(0, color="#777777", lw=0.75, ls=(0, (3, 3)), zorder=1)
    for _, row in summary.iterrows():
        if np.isnan(row["median"]):
            continue
        x = x_positions[row["stage"]] + offsets[row["proxy"]]
        yerr = np.array([[row["median"] - row["q25"]], [row["q75"] - row["median"]]])
        label = row["proxy"] if row["proxy"] not in labels_added else None
        ax.errorbar(
            x,
            row["median"],
            yerr=yerr,
            fmt=markers[row["proxy"]],
            ms=5.2,
            mfc=row["color"],
            mec="#4d4d4d",
            mew=0.35,
            ecolor=row["color"],
            elinewidth=1.0,
            capsize=2.4,
            label=label,
            zorder=4,
        )
        labels_added.add(row["proxy"])
    petm = xrf[xrf["Depth"].between(*PETM_WINDOW)]
    petm_iso = iso_interp[iso_interp["Depth_sample"].between(*PETM_WINDOW)]
    ca_d18o = corr_values(petm_iso, "d18O", "ln_Ca_Sr_interp_5cm")
    ax.text(
        0.03,
        0.05,
        "PETM ln ratios: " + corr_text(petm, "ln_Mn_Sr", "ln_Ca_Sr")
        + "\nPETM ln(Ca/Sr)-d18O: " + format_corr_short(ca_d18o),
        transform=ax.transAxes,
        ha="left",
        va="bottom",
        fontsize=5.2,
        color="#404040",
        bbox=dict(facecolor="white", edgecolor="none", alpha=0.78, pad=1.0),
    )
    ax.set_xlim(-0.55, len(stages_order) - 0.45)
    ax.set_ylim(-0.58, 1.54)
    ax.set_xticks(range(len(stages_order)))
    compact_labels = ["Pre\n77-73", "Onset\n73-72.5", "Peak\n72.5-71.6", "Core\n71.6-69.6", "Rec.\n69.6-65.1"]
    ax.set_xticklabels(compact_labels)
    ax.tick_params(axis="x", labelsize=4.8)
    ax.set_ylabel("Departure from pre-CIE median\n(ln XRF ratio)")
    ax.set_title("XRF ln-ratio departures", fontweight="bold", pad=3.2)
    ax.legend(
        loc="upper left",
        frameon=True,
        facecolor="white",
        edgecolor="none",
        framealpha=0.82,
        fontsize=5.8,
        borderpad=0.24,
        labelspacing=0.25,
        handlelength=1.0,
    )
    for spine in ["top", "right"]:
        ax.spines[spine].set_visible(False)
    panel_label(ax, "c", x=-0.16, y=1.03)


def summarize_for_figure(xrf: pd.DataFrame, iso: pd.DataFrame, iso_interp: pd.DataFrame, stages: pd.DataFrame) -> pd.DataFrame:
    rows = []
    specs = [
        ("isotope_all", iso, "d18O", "d13C", "all"),
        ("isotope_65p1_77", iso[iso["Depth_sample"].between(*PLOT_WINDOW)], "d18O", "d13C", "65.1-77.0"),
        ("isotope_petm", iso[iso["Depth_sample"].between(*PETM_WINDOW)], "d18O", "d13C", "65.1-73.0"),
        ("xrf_5cm_all", xrf, "Mn_Sr", "Ca_Sr", "all"),
        ("xrf_5cm_65p1_77", xrf[xrf["Depth"].between(*PLOT_WINDOW)], "Mn_Sr", "Ca_Sr", "65.1-77.0"),
        ("xrf_5cm_petm", xrf[xrf["Depth"].between(*PETM_WINDOW)], "Mn_Sr", "Ca_Sr", "65.1-73.0"),
        ("xrf_5cm_logratio_all", xrf, "ln_Mn_Sr", "ln_Ca_Sr", "all"),
        ("xrf_5cm_logratio_65p1_77", xrf[xrf["Depth"].between(*PLOT_WINDOW)], "ln_Mn_Sr", "ln_Ca_Sr", "65.1-77.0"),
        ("xrf_5cm_logratio_petm", xrf[xrf["Depth"].between(*PETM_WINDOW)], "ln_Mn_Sr", "ln_Ca_Sr", "65.1-73.0"),
        (
            "isotope_depth_xrf_interp_petm",
            iso_interp[iso_interp["Depth_sample"].between(*PETM_WINDOW)],
            "d18O",
            "ln_Ca_Sr_interp_5cm",
            "65.1-73.0",
        ),
    ]
    for frame, df, x_col, y_col, window in specs:
        corr = corr_values(df, x_col, y_col)
        rows.append(
            {
                "frame": frame,
                "window": window,
                "x": x_col,
                "y": y_col,
                "n": int(corr["n"]),
                "pearson_r": corr["pearson_r"],
                "r_squared": corr["r_squared"],
                "p": corr["p"],
            }
        )

    for _, row in stage_departures(xrf, stages).iterrows():
        rows.append(
            {
                "frame": "xrf_5cm_logratio_departure",
                "window": stage_display(str(row["stage"])),
                "x": "pre_CIE_median",
                "y": str(row["proxy"]),
                "n": int(row["n"]),
                "pearson_r": float(row["median"]),
                "r_squared": float(row["q25"]),
                "p": float(row["q75"]),
            }
        )

    return pd.DataFrame(rows)


def main() -> None:
    setup_style()
    stages = load_stages()
    palette = stage_palette(stages)
    xrf = load_xrf_binned()
    iso = load_isotope()
    iso_interp = interpolate_xrf_to_isotope_depths(xrf, iso)

    FIGURE_DATA_DIR.mkdir(parents=True, exist_ok=True)
    xrf.to_csv(FIGURE_DATA_DIR / f"{OUT_STEM}_xrf_5cm_binned.csv", index=False)
    iso.to_csv(FIGURE_DATA_DIR / f"{OUT_STEM}_carbonate_isotopes.csv", index=False)
    iso_interp.to_csv(FIGURE_DATA_DIR / f"{OUT_STEM}_isotope_depth_xrf_interp.csv", index=False)
    summarize_for_figure(xrf, iso, iso_interp, stages).to_csv(FIGURE_DATA_DIR / f"{OUT_STEM}_stats.csv", index=False)

    fig = plt.figure(figsize=mm_to_inches(TEXT_WIDTH_MM, 124.0))
    gs = fig.add_gridspec(
        2,
        2,
        width_ratios=[1.50, 1.0],
        height_ratios=[1.0, 1.0],
        left=0.06,
        right=0.985,
        bottom=0.085,
        top=0.955,
        wspace=0.42,
        hspace=0.38,
    )

    plot_profile_group(fig, gs[:, 0], xrf, iso, stages)
    ax_b = fig.add_subplot(gs[0, 1])
    ax_c = fig.add_subplot(gs[1, 1])
    plot_d13c_d18o(ax_b, iso, stages, palette)
    plot_xrf_departures(ax_c, xrf, iso_interp, stages)

    SI_DIR.mkdir(parents=True, exist_ok=True)
    pdf_path = SI_DIR / f"{OUT_STEM}.pdf"
    png_path = SI_DIR / f"{OUT_STEM}.png"
    fig.savefig(pdf_path, bbox_inches="tight")
    fig.savefig(png_path, dpi=450, bbox_inches="tight")
    plt.close(fig)

    print(f"Wrote {pdf_path}")
    print(f"Wrote {png_path}")


if __name__ == "__main__":
    main()
