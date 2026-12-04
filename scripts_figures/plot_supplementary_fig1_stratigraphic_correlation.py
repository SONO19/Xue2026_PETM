"""Three-section PETM correlation with lithostratigraphy and biostratigraphy emphasized."""
from pathlib import Path
import json
import shutil

import matplotlib.pyplot as plt
from matplotlib.patches import Patch, Rectangle
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1] / "data" / "supplementary_fig1"
OUT = Path(__file__).resolve().parents[1] / "outputs" / "supplementary_figures"
OUT.mkdir(parents=True, exist_ok=True)
LI = pd.read_csv(ROOT / "li2021_qimugen_d13c.csv")
JIANG = pd.read_csv(ROOT / "jiang2025_kuzigongsu_d13c.csv")
with (ROOT / "section_metadata.json").open() as f:
    META = json.load(f)

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "font.size": 6.5,
    "axes.linewidth": 0.45,
    "xtick.direction": "out",
    "ytick.direction": "out",
    "xtick.major.size": 2,
    "ytick.major.size": 2,
    "xtick.major.width": 0.4,
    "ytick.major.width": 0.4,
    "hatch.linewidth": 0.3,
    "pdf.fonttype": 42,
})

C_TEXT = "#222222"
C_MUTED = "#686868"
C_BOUNDARY = "#9A9E9F"
C_PETM = "#EEECE7"
C_POE = "#F2F5F6"
C_LI = "#287D8E"
C_JIANG = "#B65E6F"
C_BASHI = "#756A91"
Y_MAX = 65.0
J_OFFSET = 26.6 - 19.9
B_OFFSET = META["cao2018"]["alignment_offset_m"]

LITH_STYLES = {
    "gypsum": {"facecolor": "#FCFCFC", "hatch": "..", "edgecolor": "#888888"},
    "limestone": {"facecolor": "#F7F7F5", "hatch": "//", "edgecolor": "#777777"},
    "marlstone": {"facecolor": "#ECECE9", "hatch": "--", "edgecolor": "#777777"},
    "mudstone": {"facecolor": "#D9DAD8", "hatch": "", "edgecolor": "#777777"},
    "calcareous_mudstone": {"facecolor": "#E4E5DF", "hatch": "--", "edgecolor": "#777777"},
    "black_mudstone": {"facecolor": "#686966", "hatch": "", "edgecolor": "#555555"},
    "red_mudstone": {"facecolor": "#E8DEDA", "hatch": "--", "edgecolor": "#887B75"},
}

fig = plt.figure(figsize=(183 / 25.4, 120 / 25.4), facecolor="white")
outer = fig.add_gridspec(
    1, 3, width_ratios=[1.18, 0.97, 1.0], wspace=0.15,
    left=0.055, right=0.977, top=0.81, bottom=0.14,
)


def clean_axis(ax):
    ax.set_xlim(0, 1)
    ax.set_ylim(0, Y_MAX)
    ax.set_xticks([])
    ax.set_yticks([])
    for spine in ax.spines.values():
        spine.set_visible(False)


def setup_events(axes, petm, poe=None):
    for ax in axes:
        ax.set_ylim(0, Y_MAX)
        ax.axhspan(*petm, color=C_PETM, zorder=-4)
        if poe:
            ax.axhspan(*poe, color=C_POE, zorder=-5)
        ax.axhline(26.6, color="#929697", lw=0.6, ls=(0, (2, 2)), zorder=0)


def draw_formation(ax, records, shift=0):
    clean_axis(ax)
    for bottom, top, name in records:
        bottom += shift
        top += shift
        if bottom >= Y_MAX or top <= 0:
            continue
        bottom, top = max(0, bottom), min(Y_MAX, top)
        ax.add_patch(Rectangle((0.12, bottom), 0.76, top - bottom,
                               facecolor="#FAFAF8", edgecolor=C_BOUNDARY,
                               linewidth=0.4, zorder=1))
        ax.text(0.5, (bottom + top) / 2, name.removesuffix(" Fm."),
                ha="center", va="center", rotation=90, fontsize=5.0,
                color=C_TEXT, zorder=2)
    ax.set_title("Formation", fontsize=5.5, pad=3, color=C_TEXT)


def draw_lith(ax, records, shift=0):
    clean_axis(ax)
    for bottom, top, _name, pattern in records:
        bottom += shift
        top += shift
        if bottom >= Y_MAX or top <= 0:
            continue
        bottom, top = max(0, bottom), min(Y_MAX, top)
        style = LITH_STYLES[pattern]
        ax.add_patch(Rectangle((0.30, bottom), 0.40, top - bottom,
                               facecolor=style["facecolor"], edgecolor=style["edgecolor"],
                               linewidth=0.45, hatch=style["hatch"], zorder=2))
    ax.set_title("Lithology", fontsize=5.5, pad=3, color=C_TEXT)


def draw_beds(ax, records, shift=0):
    clean_axis(ax)
    for bottom, top, label in records:
        bottom += shift
        top += shift
        if bottom >= Y_MAX or top <= 0:
            continue
        bottom, top = max(0, bottom), min(Y_MAX, top)
        ax.plot([0.25, 0.75], [bottom, bottom], color=C_BOUNDARY, lw=0.35)
        if top - bottom >= 0.9:
            ax.text(0.5, (bottom + top) / 2, label, ha="center", va="center",
                    fontsize=4.4, color=C_TEXT,
                    zorder=4)
    ax.set_title("Bed", fontsize=5.5, pad=3, color=C_TEXT)


def draw_bio(ax, records, code, title, shift=0):
    clean_axis(ax)
    ax.set_title(title, fontsize=5.3, pad=3, color=C_TEXT)
    for bottom, top, zone, group in records:
        if group != code:
            continue
        bottom += shift
        top += shift
        if bottom >= Y_MAX or top <= 0:
            continue
        bottom, top = max(0, bottom), min(Y_MAX, top)
        height = top - bottom
        ax.plot([0.07, 0.93], [bottom, bottom], color=C_BOUNDARY, lw=0.4)
        ax.plot([0.07, 0.93], [top, top], color=C_BOUNDARY, lw=0.4)
        if height >= 3.5:
            ax.text(0.5, (bottom + top) / 2, zone, ha="center", va="center",
                    fontsize=5.1 if len(zone) <= 6 else 4.6,
                    rotation=0, color=C_TEXT)


def draw_curve(ax, data, color, shift=0):
    ax.set_ylim(0, Y_MAX)
    # The published Kuzigongsu record reaches +4.66‰; keep every sample visible.
    ax.set_xlim(-6, 5)
    ax.set_xticks([-6, -4, -2, 0, 2, 4])
    ax.tick_params(axis="x", labelsize=5.2, length=2, width=0.4,
                   color=C_TEXT, labelcolor=C_TEXT, pad=2)
    ax.tick_params(axis="y", labelleft=False, labelright=False, length=0)
    for side in ["top", "right", "left"]:
        ax.spines[side].set_visible(False)
    ax.spines["bottom"].set_color(C_TEXT)
    ax.spines["bottom"].set_linewidth(0.45)
    ax.set_title(r"$\delta^{13}\mathrm{C}_{\mathrm{carb}}$ (‰, VPDB)",
                 fontsize=5.1, pad=3, color=C_TEXT)
    plot = data.copy()
    plot["depth_m"] += shift
    plot = plot[(plot["depth_m"] >= 0) & (plot["depth_m"] <= Y_MAX)]
    dense = len(plot) > 200
    ax.plot(plot["d13C_VPDB"], plot["depth_m"], color=color,
            lw=0.6 if dense else 0.8, marker="o", ms=1.0 if dense else 1.65,
            markerfacecolor=color, markeredgecolor="white",
            markeredgewidth=0.15 if dense else 0.2, zorder=4)


# a — Qimugen: retain the published NP and planktonic-foraminiferal framework.
g = outer[0, 0].subgridspec(
    1, 5, width_ratios=[0.58, 0.42, 0.72, 0.88, 1.15], wspace=0.05)
a_form = fig.add_subplot(g[0, 0])
a_lith = fig.add_subplot(g[0, 1], sharey=a_form)
a_np = fig.add_subplot(g[0, 2], sharey=a_form)
a_p = fig.add_subplot(g[0, 3], sharey=a_form)
a_c = fig.add_subplot(g[0, 4], sharey=a_form)
a_axes = [a_form, a_lith, a_np, a_p, a_c]
setup_events(a_axes, (26.6, 57.6), (7.2, 20.3))
draw_formation(a_form, [(0, 18, "Aertashi Fm."), (18, 115, "Qimugen Fm.")])
draw_lith(a_lith, META["li2021"]["lithology"])
draw_bio(a_np, META["li2021"]["biostratigraphy"], "NP", "Nannofossils")
draw_bio(a_p, META["li2021"]["biostratigraphy"], "P", "Planktonic forams")
draw_curve(a_c, LI, C_LI)
a_lith.plot(0.5, 18, marker="*", ms=5.2, markerfacecolor="#8A3B38",
            markeredgecolor="white", markeredgewidth=0.3, zorder=5)
a_c.text(-5.7, 54.5, "PETM", fontsize=6.3, fontweight="bold", color=C_TEXT)
a_c.text(-5.7, 18.1, "POE", fontsize=5.4, color=C_MUTED)

# b — Kuzigongsu: independent isotope curve, identical isotope scale.
g = outer[0, 1].subgridspec(
    1, 4, width_ratios=[0.58, 0.42, 0.72, 1.15], wspace=0.05)
b_form = fig.add_subplot(g[0, 0])
b_lith = fig.add_subplot(g[0, 1], sharey=b_form)
b_np = fig.add_subplot(g[0, 2], sharey=b_form)
b_c = fig.add_subplot(g[0, 3], sharey=b_form)
b_axes = [b_form, b_lith, b_np, b_c]
setup_events(b_axes, (19.9 + J_OFFSET, 30 + J_OFFSET), (10.3 + J_OFFSET, 11.5 + J_OFFSET))
draw_formation(b_form, [(0, 55, "Qimugen Fm.")], shift=J_OFFSET)
draw_lith(b_lith, META["jiang2025"]["lithology"], shift=J_OFFSET)
draw_bio(b_np, META["jiang2025"]["biostratigraphy"], "NP", "Nannofossils", shift=J_OFFSET)
draw_curve(b_c, JIANG, C_JIANG, shift=J_OFFSET)
b_c.text(-5.7, 38.0, "PETM", fontsize=6.3, fontweight="bold", color=C_TEXT)
b_c.text(-5.7, 16.6, "POE", fontsize=5.4, color=C_MUTED)
b_form.text(0.16, 2.2, "+6.7 m", fontsize=4.5, ha="left", va="bottom",
            color=C_MUTED, zorder=5)

# c — Bashibulake: formation, six beds, NP zones and d13Ccarb.
g = outer[0, 2].subgridspec(
    1, 5, width_ratios=[0.58, 0.44, 0.27, 0.72, 1.12], wspace=0.12)
c_form = fig.add_subplot(g[0, 0])
c_lith = fig.add_subplot(g[0, 1], sharey=c_form)
c_bed = fig.add_subplot(g[0, 2], sharey=c_form)
c_np = fig.add_subplot(g[0, 3], sharey=c_form)
c_rd = fig.add_subplot(g[0, 4], sharey=c_form)
c_axes = [c_form, c_lith, c_bed, c_np, c_rd]
c_petm = tuple(v + B_OFFSET for v in META["cao2018"]["events"]["PETM"])
setup_events(c_axes, c_petm)
draw_formation(c_form, META["cao2018"]["formations"], shift=B_OFFSET)
draw_lith(c_lith, META["cao2018"]["lithology"], shift=B_OFFSET)
draw_beds(c_bed, META["cao2018"]["beds"], shift=B_OFFSET)
draw_bio(c_np, META["cao2018"]["biostratigraphy"], "NP", "Nannofossils", shift=B_OFFSET)
BASHI = pd.read_csv(ROOT / "cao2018_bashibulake_d13c.csv")
draw_curve(c_rd, BASHI, C_BASHI, shift=B_OFFSET)
c_rd.text(-5.7, 31.6, "PETM", fontsize=6.3, fontweight="bold", color=C_TEXT)
c_form.text(0.16, 2.2, f"+{B_OFFSET:.1f} m", fontsize=4.5, ha="left", va="bottom",
            color=C_MUTED, zorder=5)

# All sections retain their depth ticks and axis bars; only one axis title is needed.
for ax in a_axes + b_axes + c_axes:
    if ax not in [a_form, b_form, c_form]:
        ax.set_yticks([])
        ax.tick_params(axis="y", labelleft=False, labelright=False, length=0)
for ax in [a_form, b_form, c_form]:
    ax.set_yticks(np.arange(0, 61, 10))
    ax.tick_params(axis="y", labelleft=True, direction="out", length=2,
                   width=0.4, labelsize=5.2, color=C_TEXT, labelcolor=C_TEXT, pad=2)
    ax.spines["left"].set_visible(True)
    ax.spines["left"].set_bounds(0, Y_MAX)
    ax.spines["left"].set_linewidth(0.45)
    ax.spines["left"].set_color(C_TEXT)
a_form.set_ylabel("Aligned height (m)", fontsize=5.8, color=C_TEXT, labelpad=4)

# Single-line headers avoid breaking individual words across lines.
for ax in [a_form, b_form, c_form]:
    ax.set_title("Formation", fontsize=4.6, pad=3, color=C_TEXT)
for ax in [a_lith, b_lith, c_lith]:
    ax.set_title("Lithology", fontsize=4.6, pad=3, color=C_TEXT)
for ax in [a_np, b_np, c_np]:
    ax.set_title("Nannofossils", fontsize=4.6, pad=3, color=C_TEXT)
a_p.set_title("Planktonic forams", fontsize=4.2, pad=3, color=C_TEXT)
c_bed.set_title("Bed", fontsize=5.0, pad=3, color=C_TEXT)
c_np.text(0.5, np.mean(c_petm), "NP9b", ha="center", va="center",
          fontsize=4.5, color=C_TEXT, zorder=5)

# Group titles positioned from the actual axes after the layout changes.
for form_ax, curve_ax, letter, name, ref in [
    (a_form, a_c, "a", "Qimugen section", "Li et al. (2021)"),
    (b_form, b_c, "b", "Kuzigongsu section", "Jiang et al. (2025)"),
    (c_form, c_rd, "c", "Bashibulake section", "Cao et al. (2018)"),
]:
    left = form_ax.get_position().x0
    center = (left + curve_ax.get_position().x1) / 2
    fig.text(left, 0.928, letter, fontsize=7, fontweight="bold", color=C_TEXT)
    fig.text(center, 0.928, name, fontsize=6.4, fontweight="bold", ha="center", color=C_TEXT)
    fig.text(center, 0.890, ref, fontsize=5.6, ha="center", color=C_MUTED)

legend_handles = [
    Patch(facecolor="#F7F7F5", edgecolor="#777777", hatch="//", label="Limestone"),
    Patch(facecolor="#ECECE9", edgecolor="#777777", hatch="--", label="Marlstone / calcareous mudstone"),
    Patch(facecolor="#D9DAD8", edgecolor="#777777", label="Mudstone"),
    Patch(facecolor="#686966", edgecolor="#555555", label="Black mudstone"),
    Patch(facecolor="#FCFCFC", edgecolor="#888888", hatch="..", label="Gypsum / dolomite"),
    Patch(facecolor="#E8DEDA", edgecolor="#887B75", hatch="--", label="Gaijitage mudstone–gypsum"),
]
fig.legend(handles=legend_handles, loc="lower center", bbox_to_anchor=(0.515, 0.018),
           ncol=3, frameon=False, fontsize=5.0, handlelength=1.35,
           handleheight=0.85, columnspacing=1.2)

png = OUT / "Supplementary_Fig1_stratigraphic_correlation.png"
pdf = OUT / "Supplementary_Fig1_stratigraphic_correlation.pdf"
fig.savefig(png, dpi=600, facecolor="white")
fig.savefig(pdf, facecolor="white")
plt.close(fig)

print(f"Figure saved: {png}")
print(f"PDF saved: {pdf}")
