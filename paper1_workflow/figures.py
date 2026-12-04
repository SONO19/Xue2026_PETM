from __future__ import annotations

import os
from pathlib import Path
from typing import Any

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns


def _save(fig: plt.Figure, out_base: Path, formats: list[str], dpi: int) -> None:
    out_base.parent.mkdir(parents=True, exist_ok=True)
    for fmt in formats:
        fig.savefig(out_base.with_suffix(f".{fmt}"), dpi=dpi, bbox_inches="tight")
    plt.close(fig)


def _shade_petm(ax: plt.Axes, petm_interval: tuple[float, float], transition_depth: float) -> None:
    ax.axhspan(petm_interval[0], petm_interval[1], color="#FDE68A", alpha=0.25, lw=0)
    ax.axhline(transition_depth, color="#B91C1C", lw=1.2, ls="--")
    ax.invert_yaxis()


def fig2_money_proxy(
    proxy: pd.DataFrame,
    petm_interval: tuple[float, float],
    transition_depth: float,
    out_dir: Path,
    settings: dict[str, Any],
) -> None:
    variables = [v for v in ["Ti_Ca", "Fe_Ca", "K_Ca", "Rb_Sr", "Ca_Sr", "MS_scan", "d13C_aligned"] if v in proxy.columns]
    if not variables:
        return
    dpi = int(settings.get("dpi", 300))
    formats = settings.get("formats", ["png"])
    fig, axes = plt.subplots(1, len(variables), figsize=(2.2 * len(variables), 8), sharey=True)
    if len(variables) == 1:
        axes = [axes]
    palette = sns.color_palette("colorblind", len(variables))
    for ax, var, color in zip(axes, variables, palette):
        data = proxy[["Depth", var]].dropna()
        ax.plot(data[var], data["Depth"], color=color, lw=1)
        _shade_petm(ax, petm_interval, transition_depth)
        ax.set_xlabel(var)
        ax.grid(alpha=0.2)
    axes[0].set_ylabel("Depth (m)")
    fig.suptitle("Fig 2 draft: independent proxies at the 72 m transition", y=0.995)
    _save(fig, out_dir / "fig2_money_proxy", formats, dpi)


def fig3_pca_corr(
    proxy: pd.DataFrame,
    pca_loadings: pd.DataFrame,
    petm_interval: tuple[float, float],
    transition_depth: float,
    out_dir: Path,
    settings: dict[str, Any],
) -> None:
    variables = [v for v in ["Si", "K", "Ca", "Ti", "Fe", "Ni", "Cu", "Rb", "Sr", "Zr"] if v in proxy.columns]
    if not variables:
        return
    dpi = int(settings.get("dpi", 300))
    formats = settings.get("formats", ["png"])
    fig, axes = plt.subplots(1, 3, figsize=(15, 6), gridspec_kw={"width_ratios": [1.2, 0.9, 0.8]})
    corr = proxy[variables].corr()
    sns.heatmap(corr, ax=axes[0], cmap="vlag", center=0, square=True, cbar_kws={"shrink": 0.7})
    axes[0].set_title("Element correlation")
    if "PC1" in proxy.columns:
        axes[1].plot(proxy["PC1"], proxy["Depth"], color="#2563EB", lw=1)
        _shade_petm(axes[1], petm_interval, transition_depth)
        axes[1].set_xlabel("PC1")
        axes[1].set_ylabel("Depth (m)")
        axes[1].set_title("PC1 depth profile")
    load = pca_loadings[(pca_loadings["method"] == "original_log1p_zscore")][["variable", "PC1"]].dropna()
    if not load.empty:
        load = load.sort_values("PC1")
        axes[2].barh(load["variable"], load["PC1"], color="#0F766E")
        axes[2].axvline(0, color="black", lw=0.8)
        axes[2].set_title("PC1 loadings")
    fig.suptitle("Fig 3 draft: correlation and PCA robustness anchor", y=0.99)
    _save(fig, out_dir / "fig3_pca_corr", formats, dpi)


def fig4_nonlinear(
    proxy: pd.DataFrame,
    rqa: pd.DataFrame,
    ews: pd.DataFrame,
    changepoints: pd.DataFrame,
    cluster_assignments: pd.DataFrame,
    petm_interval: tuple[float, float],
    transition_depth: float,
    out_dir: Path,
    settings: dict[str, Any],
) -> None:
    dpi = int(settings.get("dpi", 300))
    formats = settings.get("formats", ["png"])
    fig, axes = plt.subplots(1, 4, figsize=(18, 7), sharey=False)
    if not rqa.empty:
        det = rqa.pivot_table(index="depth_mid", columns="proxy", values="DET", aggfunc="median")
        axes[0].plot(det.median(axis=1), det.index, color="#7C2D12", lw=1.2)
        _shade_petm(axes[0], petm_interval, transition_depth)
        axes[0].set_xlabel("Median DET")
        axes[0].set_ylabel("Depth (m)")
        axes[0].set_title("RQA")
    if not ews.empty:
        sub = ews[(ews["detrending"] == ews["detrending"].iloc[0]) & (ews["window_points"] == ews["window_points"].iloc[0])]
        var = sub.pivot_table(index="depth_mid", columns="proxy", values="variance", aggfunc="median")
        axes[1].plot(var.median(axis=1), var.index, color="#2563EB", lw=1.2)
        _shade_petm(axes[1], petm_interval, transition_depth)
        axes[1].set_xlabel("Median variance")
        axes[1].set_title("EWS")
    if not changepoints.empty and "changepoint_depth" in changepoints.columns:
        cp = changepoints.dropna(subset=["changepoint_depth"])
        axes[2].hist(cp["changepoint_depth"], bins=30, color="#4B5563")
        axes[2].axvspan(petm_interval[0], petm_interval[1], color="#FDE68A", alpha=0.25, lw=0)
        axes[2].axvline(transition_depth, color="#B91C1C", lw=1.2, ls="--")
        axes[2].set_xlabel("Depth (m)")
        axes[2].set_ylabel("Count")
        axes[2].set_title("Changepoints")
    if not cluster_assignments.empty:
        best_k = cluster_assignments["k"].median()
        sub = cluster_assignments[cluster_assignments["k"] == best_k]
        axes[3].plot(sub["regime"], sub["Depth"], color="#0F766E", lw=1.2)
        _shade_petm(axes[3], petm_interval, transition_depth)
        axes[3].set_xlabel("Regime")
        axes[3].set_title(f"Ordered clustering k={int(best_k)}")
    fig.suptitle("Fig 4 draft: nonlinear dynamics and regime evidence", y=0.99)
    _save(fig, out_dir / "fig4_nonlinear", formats, dpi)
