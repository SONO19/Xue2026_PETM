#!/usr/bin/env python3
"""Build Extended Data Fig. 1: proxy screening and PCA diagnostics.

This figure combines the old Extended Data PCA panel and the older SI PCA
diagnostics into one SI figure. It reuses existing workflow outputs and does
not recompute PCA.
"""
from __future__ import annotations

import os
import sys
from pathlib import Path


THIS_FILE = Path(__file__).resolve()
PROJECT_ROOT = Path(__file__).resolve().parents[1]
FIGURE_PACKAGE = PROJECT_ROOT
STYLE_DIR = PROJECT_ROOT / "scripts_figures"
sys.path.insert(0, str(STYLE_DIR))

mpl_cache = PROJECT_ROOT / ".cache" / "matplotlib"
mpl_cache.mkdir(parents=True, exist_ok=True)
os.environ.setdefault("MPLCONFIGDIR", str(mpl_cache))
os.environ.setdefault("XDG_CACHE_HOME", str(PROJECT_ROOT / ".cache"))

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from figure_style import COLORS, TEXT_WIDTH_MM, mm_to_inches, panel_label, setup_style


OUT_DIR = PROJECT_ROOT / "outputs" / "figures"
OUT_STEM = "extended_data_fig1_pca_structure_sensitivity"

WORKFLOW_CANDIDATES = [
    PROJECT_ROOT / "outputs" / "paper1_workflow",
    PROJECT_ROOT / "data" / "workflow",
]

MAIN_GEOCHEM_PROXIES = {"Ti_Ca", "Rb_Sr", "Ca_Sr"}
SUPPORTING_PROXIES = {"Ca_Fe"}
MAIN_CONTEXT_PROXIES = {"PC1", "MS_scan_z"}

PCA_METHOD = "planned10_original_log1p_zscore"
METHOD_ORDER = [
    "planned10_original_log1p_zscore",
    "conservative_original_log1p_zscore",
    "planned10_clr_zscore",
    "planned10_clr_noCaSr_zscore",
]
METHOD_LABELS = {
    "planned10_original_log1p_zscore": "10 elements log1p-z",
    "conservative_original_log1p_zscore": "conservative V/Cr log1p-z",
    "planned10_clr_zscore": "10 elements CLR-z",
    "planned10_clr_noCaSr_zscore": "CLR-z no Ca/Sr",
}
SHORT_METHOD_LABELS = {
    "planned10_original_log1p_zscore": "10 elements\nlog1p-z",
    "conservative_original_log1p_zscore": "conservative\nV/Cr log1p-z",
    "planned10_clr_zscore": "10 elements\nCLR-z",
    "planned10_clr_noCaSr_zscore": "CLR-z\nno Ca/Sr",
}
METHOD_COLORS = {
    "planned10_original_log1p_zscore": COLORS["pc1"],
    "conservative_original_log1p_zscore": COLORS["pos"],
    "planned10_clr_zscore": COLORS["ca"],
    "planned10_clr_noCaSr_zscore": COLORS["sr"],
}

PROXY_LABELS = {
    "Ti_Ca": "Ti/Ca",
    "Rb_Sr": "Rb/Sr",
    "Ca_Sr": "Ca/Sr",
    "Ca_Fe": "Ca/Fe",
    "K_Ca": "K/Ca",
    "K_Ti": "K/Ti",
    "Si_Ti": "Si/Ti",
    "Zr_Ti": "Zr/Ti",
    "Zr_Rb": "Zr/Rb",
    "Al_Si": "Al/Si",
    "Ba_Sr": "Ba/Sr",
    "Mn_Fe": "Mn/Fe",
    "V_Cr": "V/Cr",
    "PC1": "PC1",
    "MS_scan_z": "Scan MS",
    "log_Ti_Ca": "Ti/Ca",
    "log_Rb_Sr": "Rb/Sr",
    "log_Ca_Sr": "Ca/Sr",
    "PC1_original": "PC1",
}

ELEMENT_GROUPS = {
    "Si": "siliciclastic / detrital",
    "K": "siliciclastic / detrital",
    "Ti": "siliciclastic / detrital",
    "Fe": "siliciclastic / detrital",
    "Rb": "siliciclastic / detrital",
    "Zr": "siliciclastic / detrital",
    "Ca": "carbonate / Sr",
    "Sr": "carbonate / Sr",
    "Cu": "trace metals",
    "Ni": "trace metals",
    "V": "trace metals",
    "Cr": "trace metals",
}
GROUP_COLORS = {
    "siliciclastic / detrital": COLORS["pc1"],
    "carbonate / Sr": COLORS["pos"],
    "trace metals": COLORS["sr"],
}


def find_workflow_dir() -> Path:
    for candidate in WORKFLOW_CANDIDATES:
        if (candidate / "03_pca" / "pca_loadings_all_methods.csv").exists():
            return candidate
    searched = "\n".join(str(path) for path in WORKFLOW_CANDIDATES)
    raise FileNotFoundError(f"Could not find PCA workflow outputs. Searched:\n{searched}")


def proxy_label(name: str) -> str:
    return PROXY_LABELS.get(name, name.replace("_", "/"))


def clean_axes(ax: plt.Axes) -> None:
    ax.grid(False)
    for spine in ("top", "right"):
        ax.spines[spine].set_visible(False)


def pc_number(pc: str) -> int:
    return int(str(pc).replace("PC", ""))


def plot_primary_scree(ax: plt.Axes, explained: pd.DataFrame) -> None:
    data = explained[explained["method"].eq(PCA_METHOD)].copy()
    data["pc_number"] = data["PC"].map(pc_number)
    data = data.sort_values("pc_number")
    x = data["pc_number"].to_numpy()
    y = data["explained_variance"].to_numpy() * 100.0
    colors = [COLORS["pc1"] if pc == 1 else "#b9b9b9" for pc in x]
    ax.bar(x, y, width=0.72, color=colors, edgecolor="white", linewidth=0.35)
    ax.plot(x, y, color="#333333", lw=0.65, marker="o", ms=2.5, zorder=3)
    ax.text(1.18, y[0] - 3.4, f"{y[0]:.1f}%", ha="left", va="center", fontsize=5.6)
    ax.text(2.16, y[1] + 2.0, f"{y[1]:.1f}%", ha="left", va="bottom", fontsize=5.4)
    ax.set_xlim(0.35, 10.65)
    ax.set_ylim(0, 86)
    ax.set_xticks(np.arange(1, 11))
    ax.set_xlabel("Principal component")
    ax.set_ylabel("Explained variance (%)")
    ax.set_title("Primary PCA scree plot")
    ax.set_box_aspect(1)
    clean_axes(ax)


def plot_proxy_jump_screen(ax: plt.Axes, screen: pd.DataFrame) -> None:
    data = screen.sort_values("cie_percentile", ascending=True).copy()
    y = np.arange(len(data))
    colors = []
    for proxy in data["proxy"]:
        if proxy in MAIN_GEOCHEM_PROXIES:
            colors.append(COLORS["pc1"])
        elif proxy in SUPPORTING_PROXIES:
            colors.append(COLORS["pos"])
        elif proxy in MAIN_CONTEXT_PROXIES:
            colors.append(COLORS["ms"])
        else:
            colors.append("#b9b9b9")

    ax.barh(y, data["cie_percentile"], height=0.62, color=colors, edgecolor="white", linewidth=0.35)
    ax.axvline(95.0, color="#333333", lw=0.7, ls=(0, (3, 3)))
    ax.text(94.2, 1.0, "95th\npercentile", ha="right", va="bottom", fontsize=5.6, color="#333333")
    ax.set_yticks(y, [proxy_label(v) for v in data["proxy"]])
    ax.set_xlim(20, 101)
    ax.set_xlabel("72 m jump percentile (%)")
    ax.set_title("Candidate proxy screening")
    clean_axes(ax)


def plot_proxy_correlation(ax: plt.Axes, corr: pd.DataFrame) -> None:
    variables = ["log_Ti_Ca", "log_Rb_Sr", "log_Ca_Sr", "MS_scan_z", "PC1_original"]
    matrix = corr.set_index("variable").loc[variables, variables].astype(float)
    im = ax.imshow(matrix.values, cmap="RdBu_r", vmin=-1, vmax=1, aspect="equal")
    labels = [proxy_label(v) for v in variables]
    ax.set_xticks(np.arange(len(labels)), labels, rotation=45, ha="right")
    ax.set_yticks(np.arange(len(labels)), labels)
    ax.set_title("Main-proxy correlation")
    for i in range(matrix.shape[0]):
        for j in range(matrix.shape[1]):
            value = matrix.values[i, j]
            color = "white" if abs(value) > 0.72 else "#222222"
            ax.text(j, i, f"{value:.2f}", ha="center", va="center", fontsize=5.4, color=color)
    for spine in ax.spines.values():
        spine.set_visible(False)
    ax.tick_params(length=0)
    cbar = plt.colorbar(im, ax=ax, fraction=0.046, pad=0.03)
    cbar.set_label("Spearman rho", rotation=270, labelpad=9)
    cbar.ax.tick_params(labelsize=5.4, width=0.6, length=2.5)


def plot_loading_map(ax: plt.Axes, loadings: pd.DataFrame, explained: pd.DataFrame) -> None:
    data = loadings[loadings["method"].eq(PCA_METHOD)].copy()
    data["group"] = data["element"].map(ELEMENT_GROUPS).fillna("other")
    pc1 = (
        explained.loc[explained["method"].eq(PCA_METHOD) & explained["PC"].eq("PC1"), "explained_variance"].iloc[0]
        * 100.0
    )
    pc2 = (
        explained.loc[explained["method"].eq(PCA_METHOD) & explained["PC"].eq("PC2"), "explained_variance"].iloc[0]
        * 100.0
    )
    theta = np.linspace(0, 2 * np.pi, 361)
    ax.plot(0.5 * np.cos(theta), 0.5 * np.sin(theta), color="#d6d6d6", lw=0.55, zorder=0)
    ax.axhline(0, color="#888888", lw=0.45, ls=(0, (3, 3)), zorder=0)
    ax.axvline(0, color="#888888", lw=0.45, ls=(0, (3, 3)), zorder=0)

    label_positions = {
        "Ca": (-0.35, 0.37, "right", "center"),
        "Sr": (-0.31, 0.69, "right", "center"),
        "Si": (0.31, 0.49, "left", "center"),
        "Ni": (0.42, 0.38, "left", "center"),
        "Zr": (0.48, 0.22, "left", "center"),
        "K": (0.48, 0.135, "left", "center"),
        "Cu": (0.48, 0.055, "left", "center"),
        "Ti": (0.48, -0.025, "left", "center"),
        "Rb": (0.48, -0.105, "left", "center"),
        "Fe": (0.48, -0.185, "left", "center"),
    }
    for _, row in data.iterrows():
        color = GROUP_COLORS.get(row["group"], "#777777")
        ax.annotate(
            "",
            xy=(row["PC1"], row["PC2"]),
            xytext=(0, 0),
            arrowprops={"arrowstyle": "-|>", "lw": 0.7, "color": color, "shrinkA": 0, "shrinkB": 0},
            zorder=2,
        )
        ax.scatter(row["PC1"], row["PC2"], s=14, color=color, edgecolor="white", lw=0.35, zorder=3)
        label_x, label_y, ha, va = label_positions[row["element"]]
        ax.annotate(
            row["element"],
            xy=(row["PC1"], row["PC2"]),
            xytext=(label_x, label_y),
            textcoords="data",
            ha=ha,
            va=va,
            fontsize=4.8,
            color=color,
            arrowprops={"arrowstyle": "-", "color": color, "lw": 0.28, "shrinkA": 0, "shrinkB": 2},
        )

    ax.set_aspect("equal", adjustable="box")
    ax.set_xlim(-0.43, 0.65)
    ax.set_ylim(-0.21, 0.76)
    ax.set_xlabel(f"PC1 loading ({pc1:.1f}%)")
    ax.set_ylabel(f"PC2 loading ({pc2:.1f}%)")
    ax.set_title("PC1-PC2 loadings")
    clean_axes(ax)


def plot_pca_transition_robustness(
    ax: plt.Axes, explained: pd.DataFrame, transition: pd.DataFrame
) -> None:
    pc1 = explained[explained["PC"].eq("PC1")][["method", "explained_variance"]].copy()
    data = transition.merge(pc1, on="method", how="left")
    data = data[data["method"].isin(METHOD_ORDER)].copy()
    data["explained_pct"] = data["explained_variance"] * 100.0
    data["method"] = pd.Categorical(data["method"], categories=METHOD_ORDER, ordered=True)
    data = data.sort_values("method")
    for _, row in data.iterrows():
        method = row["method"]
        ax.scatter(
            row["explained_pct"],
            row["delta_post_minus_pre"],
            s=34,
            color=METHOD_COLORS[str(method)],
            edgecolor="white",
            linewidth=0.55,
            zorder=3,
        )
        offsets = {
            "planned10_original_log1p_zscore": (-6, -17, "right", "top"),
            "conservative_original_log1p_zscore": (7, 8, "left", "bottom"),
            "planned10_clr_zscore": (6, 8, "left", "bottom"),
            "planned10_clr_noCaSr_zscore": (7, -2, "left", "center"),
        }
        dx, dy, ha, va = offsets[str(method)]
        label = SHORT_METHOD_LABELS[str(method)]
        if str(method) == "conservative_original_log1p_zscore":
            label = "conservative\nV/Cr"
        elif str(method) == "planned10_original_log1p_zscore":
            label = "10 elements\nlog1p-z"
        ax.annotate(
            label,
            xy=(row["explained_pct"], row["delta_post_minus_pre"]),
            xytext=(dx, dy),
            textcoords="offset points",
            ha=ha,
            va=va,
            fontsize=4.8,
            color="#333333",
            arrowprops={"arrowstyle": "-", "color": "#9a9a9a", "lw": 0.35, "shrinkA": 0, "shrinkB": 3},
        )
    ax.axhline(0, color="#333333", lw=0.65, ls=(0, (3, 3)))
    ax.set_xlim(53.5, 87)
    ax.set_ylim(0, 4.55)
    ax.set_xlabel("PC1 explained variance (%)")
    ax.set_ylabel("72 m PC1 step\n(post - pre)")
    ax.set_title("PCA transition robustness")
    ax.set_box_aspect(1)
    clean_axes(ax)


def plot_pc1_loadings_across_methods(ax: plt.Axes, loadings: pd.DataFrame) -> None:
    data = loadings[loadings["method"].isin(METHOD_ORDER)].copy()
    data["method"] = pd.Categorical(data["method"], categories=METHOD_ORDER, ordered=True)
    elements = ["Ca", "Sr", "Ni", "Cu", "V", "Cr", "Si", "K", "Zr", "Fe", "Rb", "Ti"]
    data = data[data["element"].isin(elements)].copy()
    y_base = np.arange(len(elements))
    element_to_y = {element: idx for idx, element in enumerate(elements)}
    offsets = np.linspace(-0.24, 0.24, len(METHOD_ORDER))
    for offset, method in zip(offsets, METHOD_ORDER):
        sub = data[data["method"].eq(method)].copy()
        sub["y"] = sub["element"].map(element_to_y).astype(float) + offset
        ax.scatter(
            sub["PC1"],
            sub["y"],
            s=14,
            color=METHOD_COLORS[method],
            edgecolor="white",
            lw=0.35,
            label=METHOD_LABELS[method],
            zorder=3,
        )
    ax.axvline(0, color="#333333", lw=0.65)
    ax.set_yticks(y_base, elements)
    ax.set_xlim(-0.47, 0.46)
    ax.set_ylim(-0.7, len(elements) - 0.15)
    ax.set_xlabel("PC1 loading")
    ax.set_title("PC1 loadings across PCA variants")
    clean_axes(ax)
    ax.legend(
        loc="upper center",
        bbox_to_anchor=(0.5, -0.25),
        ncol=4,
        frameon=False,
        fontsize=5.4,
        handlelength=1.0,
        columnspacing=1.0,
    )


def plot_pc1_loading_heatmap(ax: plt.Axes, loadings: pd.DataFrame, fig: plt.Figure) -> None:
    data = loadings[loadings["method"].isin(METHOD_ORDER)].copy()
    elements = ["Ca", "Sr", "Ni", "Cu", "V", "Cr", "Si", "K", "Zr", "Fe", "Rb", "Ti"]
    matrix = (
        data.pivot_table(index="element", columns="method", values="PC1", aggfunc="first")
        .reindex(index=elements, columns=METHOD_ORDER)
    )

    values = matrix.to_numpy(dtype=float)
    masked = np.ma.masked_invalid(values)
    cmap = plt.get_cmap("RdBu_r").copy()
    cmap.set_bad("#f2f2f2")
    im = ax.imshow(masked, cmap=cmap, vmin=-0.45, vmax=0.45, aspect="auto")

    ax.set_yticks(np.arange(len(elements)), elements)
    ax.set_xticks(
        np.arange(len(METHOD_ORDER)),
        ["10 elements\nlog1p-z", "conservative\nlog1p-z", "10 elements\nCLR-z", "CLR-z\nno Ca/Sr"],
    )
    ax.tick_params(axis="x", labeltop=True, labelbottom=False, top=True, bottom=False, length=0)
    ax.tick_params(axis="y", length=0)
    ax.set_title("PC1 loadings across PCA variants", pad=26)

    ax.set_xticks(np.arange(-0.5, len(METHOD_ORDER), 1), minor=True)
    ax.set_yticks(np.arange(-0.5, len(elements), 1), minor=True)
    ax.grid(which="minor", color="white", linewidth=0.75)
    ax.tick_params(which="minor", bottom=False, left=False)
    for spine in ax.spines.values():
        spine.set_visible(False)

    cbar = fig.colorbar(im, ax=ax, fraction=0.025, pad=0.02)
    cbar.set_label("PC1 loading", rotation=270, labelpad=9)
    cbar.ax.tick_params(labelsize=5.7, width=0.6, length=2.5)


def main() -> None:
    setup_style()
    workflow_dir = find_workflow_dir()
    pca_dir = workflow_dir / "03_pca"

    explained = pd.read_csv(pca_dir / "pca_explained_variance_all_methods.csv")
    loadings = pd.read_csv(pca_dir / "pca_loadings_all_methods.csv")
    transition = pd.read_csv(pca_dir / "pca_72m_transition_summary.csv")

    fig = plt.figure(figsize=mm_to_inches(TEXT_WIDTH_MM, 68))
    gs = fig.add_gridspec(
        1,
        3,
        wspace=0.58,
    )
    ax_a = fig.add_subplot(gs[0, 0])
    ax_b = fig.add_subplot(gs[0, 1])
    ax_c = fig.add_subplot(gs[0, 2])

    plot_primary_scree(ax_a, explained)
    plot_loading_map(ax_b, loadings, explained)
    plot_pca_transition_robustness(ax_c, explained, transition)

    for label, ax in zip(("a", "b", "c"), (ax_a, ax_b, ax_c)):
        panel_label(ax, label, x=-0.18, y=1.05)

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    for ext, kwargs in {
        "pdf": {},
        "png": {"dpi": 450},
    }.items():
        fig.savefig(OUT_DIR / f"{OUT_STEM}.{ext}", bbox_inches="tight", **kwargs)
    plt.close(fig)
    print(f"Wrote {OUT_DIR / (OUT_STEM + '.pdf')}")
    print(f"Wrote {OUT_DIR / (OUT_STEM + '.png')}")


if __name__ == "__main__":
    main()
