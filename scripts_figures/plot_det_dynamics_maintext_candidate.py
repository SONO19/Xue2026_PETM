#!/usr/bin/env python3
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy.spatial.distance import pdist, squareform

from figure_style import COLORS, DATA_DIR, FIG_DIR, TEXT_WIDTH_MM, mm_to_inches, setup_style

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator


DET_FILE = DATA_DIR / "ng_petm_individual_det_curve_values.csv"
ISOTOPE_FILE = DATA_DIR / "fig2_carbonate_isotope_60_80m.csv"
PROXY_FILE = DATA_DIR / "fig2_analysis_proxy_60_80m.csv"
OUT_STEM = "fig_det_dynamics_maintext_candidate"

DEPTH_LIM = (78.0, 65.0)
PRIMARY_SERIES = ["Ti_Ca", "Rb_Sr", "Ca_Sr", "MS", "PC1"]
SERIES_LABELS = {
    "Ti_Ca": "Ti/Ca",
    "Rb_Sr": "Rb/Sr",
    "Ca_Sr": "Ca/Sr",
    "MS": "Scan MS",
    "PC1": "PC1",
}
SERIES_COLORS = {
    "Ti_Ca": COLORS["ti"],
    "Rb_Sr": COLORS["sr"],
    "Ca_Sr": COLORS["ca"],
    "MS": COLORS["ms"],
    "PC1": COLORS["pc1"],
}
SERIES_INPUTS = {
    "Ti_Ca": ("z_Ti_Ca_smooth", 1.0),
    "Rb_Sr": ("z_Rb_Sr_smooth", 1.0),
    "Ca_Sr": ("z_Ca_Sr_smooth", 1.0),
    "MS": ("z_MS_smooth", 1.0),
    "PC1": ("z_PC1_smooth", 1.0),
}
MARWAN_BOOTSTRAP_N = 5000
MARWAN_RANDOM_SEED = 20260525
MARWAN_MIN_DIAGONAL_LINE = 2
MARWAN_SIG_PROXY_COUNT = 3
MARWAN_SIG_MIN_WINDOWS = 2
SIG_COLORS = {"low": "#2f6f8f", "high": "#2f6f55"}
STAGE_INTERVALS = [
    ("Pre-POE\nflank", 77.0, 78.0, "#f2f2f2"),
    ("POE", 73.0, 77.0, "#dbe9f6"),
    ("CIE\nonset", 72.5, 73.0, "#fdd9a8"),
    ("Peak", 71.6, 72.5, "#f3b7a7"),
    ("Core", 69.6, 71.6, "#f6e7b7"),
    ("Recovery", 65.1, 69.6, "#d9ead3"),
]
STAGE_ORDER = [stage for stage, _, _, _ in STAGE_INTERVALS]


def assign_stage(depth: float) -> str | None:
    for stage, top, base, _color in STAGE_INTERVALS:
        lo, hi = sorted((top, base))
        if lo <= depth <= hi:
            return stage
    return None


def load_det() -> pd.DataFrame:
    det = pd.read_csv(DET_FILE)
    det = det[det["series"].isin(PRIMARY_SERIES)].copy()
    det["center_depth_m"] = pd.to_numeric(det["center_depth_m"], errors="coerce")
    det["DET"] = pd.to_numeric(det["DET"], errors="coerce")
    det = det.dropna(subset=["center_depth_m", "DET"])
    det = det[det["center_depth_m"].between(65.0, 78.0)].copy()
    det["stage"] = det["center_depth_m"].map(assign_stage)
    return det.dropna(subset=["stage"])


def load_isotope() -> pd.DataFrame:
    isotope = pd.read_csv(ISOTOPE_FILE)
    isotope["Depth_sample"] = pd.to_numeric(isotope["Depth_sample"], errors="coerce")
    isotope["d13C_bulk"] = pd.to_numeric(isotope["d13C_bulk"], errors="coerce")
    isotope = isotope.dropna(subset=["Depth_sample", "d13C_bulk"])
    return isotope[isotope["Depth_sample"].between(65.0, 78.0)].sort_values("Depth_sample")


def load_proxy_inputs() -> pd.DataFrame:
    proxy = pd.read_csv(PROXY_FILE)
    proxy["Depth"] = pd.to_numeric(proxy["Depth"], errors="coerce")
    for column, _sign in SERIES_INPUTS.values():
        proxy[column] = pd.to_numeric(proxy[column], errors="coerce")
    return proxy.dropna(subset=["Depth"])


def stage_proxy_table(det: pd.DataFrame) -> pd.DataFrame:
    table = (
        det.groupby(["stage", "series"], observed=False)["DET"]
        .median()
        .unstack()
        .reindex(STAGE_ORDER)
        .reindex(columns=PRIMARY_SERIES)
    )
    return table


def paired_state_table(stage_table: pd.DataFrame) -> pd.DataFrame:
    low = stage_table.loc[["POE", "CIE\nonset"]].mean(axis=0)
    high = stage_table.loc[["Core", "Recovery"]].mean(axis=0)
    out = pd.DataFrame(
        {
            "series": PRIMARY_SERIES,
            "series_label": [SERIES_LABELS[s] for s in PRIMARY_SERIES],
            "low_det_transition_neighbourhood": [low[s] for s in PRIMARY_SERIES],
            "high_det_petm_state": [high[s] for s in PRIMARY_SERIES],
        }
    )
    out["delta_high_minus_low"] = out["high_det_petm_state"] - out["low_det_transition_neighbourhood"]
    return out


def run_lengths_true(values: np.ndarray) -> list[int]:
    lengths: list[int] = []
    current = 0
    for value in values:
        if bool(value):
            current += 1
        elif current:
            lengths.append(current)
            current = 0
    if current:
        lengths.append(current)
    return lengths


def diagonal_line_lengths(
    values: pd.Series,
    *,
    embed_dim: int = 2,
    delay: int = 2,
    recurrence_rate: float = 0.10,
) -> tuple[list[int], float, int]:
    y = pd.to_numeric(values, errors="coerce").to_numpy(dtype=float)
    y = y[np.isfinite(y)]
    if len(y) < embed_dim * delay + 12:
        return [], np.nan, 0
    sd = np.std(y, ddof=1)
    if not np.isfinite(sd) or sd == 0:
        return [], np.nan, 0

    y = (y - np.mean(y)) / sd
    n_embed = len(y) - (embed_dim - 1) * delay
    if n_embed < 12:
        return [], np.nan, n_embed

    embedded = np.column_stack([y[i * delay : i * delay + n_embed] for i in range(embed_dim)])
    distances = squareform(pdist(embedded, metric="euclidean"))
    distance_values = distances[np.triu_indices_from(distances, k=1)]
    distance_values = distance_values[np.isfinite(distance_values)]
    if len(distance_values) == 0 or np.all(distance_values == 0):
        return [], np.nan, n_embed

    threshold = np.nanquantile(distance_values, recurrence_rate)
    recurrence = distances <= threshold
    np.fill_diagonal(recurrence, False)
    recurrent_points = int(np.sum(recurrence))
    if recurrent_points == 0:
        return [], np.nan, n_embed

    line_lengths: list[int] = []
    for offset in range(-(n_embed - 1), n_embed):
        if offset == 0:
            continue
        line_lengths.extend(run_lengths_true(np.diag(recurrence, k=offset)))

    det = sum(length for length in line_lengths if length >= MARWAN_MIN_DIAGONAL_LINE) / recurrent_points
    return line_lengths, float(det), n_embed


def marwan_det_significance(det: pd.DataFrame, proxy: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    rng = np.random.default_rng(MARWAN_RANDOM_SEED)
    rows: list[dict[str, object]] = []

    for series in PRIMARY_SERIES:
        column, sign = SERIES_INPUTS[series]
        records: list[dict[str, object]] = []
        pooled_lengths: list[int] = []
        series_det = det[det["series"] == series].sort_values("center_depth_m")

        for _, row in series_det.iterrows():
            center = float(row["center_depth_m"])
            window_m = float(row["window_m"])
            window = proxy[
                (proxy["Depth"] <= center + window_m / 2.0)
                & (proxy["Depth"] >= center - window_m / 2.0)
            ].sort_values("Depth", ascending=False)
            line_lengths, det_recomputed, n_embed = diagonal_line_lengths(
                window[column] * sign,
                embed_dim=2,
                delay=2,
                recurrence_rate=float(row["recurrence_rate"]),
            )
            records.append(
                {
                    "series": series,
                    "series_label": SERIES_LABELS[series],
                    "center_depth_m": center,
                    "window_m": window_m,
                    "observed_det": float(row["DET"]),
                    "recomputed_det": det_recomputed,
                    "n_diagonal_lines": len(line_lengths),
                    "n_embed": n_embed,
                    "line_lengths": line_lengths,
                    "stage": assign_stage(center),
                }
            )
            pooled_lengths.extend(line_lengths)

        pooled = np.asarray(pooled_lengths, dtype=int)
        if len(pooled) == 0:
            continue

        for record in records:
            line_lengths = record.pop("line_lengths")
            n_lines = len(line_lengths)
            if n_lines == 0:
                continue
            samples = rng.choice(pooled, size=(MARWAN_BOOTSTRAP_N, n_lines), replace=True)
            denominators = samples.sum(axis=1)
            numerators = (samples * (samples >= MARWAN_MIN_DIAGONAL_LINE)).sum(axis=1)
            bootstrap_det = np.divide(
                numerators,
                denominators,
                out=np.full(MARWAN_BOOTSTRAP_N, np.nan, dtype=float),
                where=denominators > 0,
            )
            ci_low, ci_high = np.nanquantile(bootstrap_det, [0.05, 0.95])
            observed = float(record["observed_det"])
            p_low = (np.sum(bootstrap_det <= observed) + 1.0) / (np.sum(np.isfinite(bootstrap_det)) + 1.0)
            p_high = (np.sum(bootstrap_det >= observed) + 1.0) / (np.sum(np.isfinite(bootstrap_det)) + 1.0)
            if observed < ci_low:
                significance = "low"
            elif observed > ci_high:
                significance = "high"
            else:
                significance = "inside"
            rows.append(
                {
                    **record,
                    "ci_low_90": float(ci_low),
                    "ci_high_90": float(ci_high),
                    "significance": significance,
                    "p_low_empirical": float(p_low),
                    "p_high_empirical": float(p_high),
                    "bootstrap_n": MARWAN_BOOTSTRAP_N,
                    "min_diagonal_line": MARWAN_MIN_DIAGONAL_LINE,
                }
            )

    significance = pd.DataFrame(rows)
    consensus = marwan_consensus_intervals(significance)
    return significance, consensus


def marwan_consensus_intervals(significance: pd.DataFrame) -> pd.DataFrame:
    if significance.empty:
        return pd.DataFrame()

    counts = (
        significance.assign(
            sig_low=lambda d: d["significance"].eq("low").astype(int),
            sig_high=lambda d: d["significance"].eq("high").astype(int),
        )
        .groupby("center_depth_m", as_index=False)
        .agg(sig_low_proxy_n=("sig_low", "sum"), sig_high_proxy_n=("sig_high", "sum"))
        .sort_values("center_depth_m")
    )
    centers = np.sort(counts["center_depth_m"].unique())
    step = float(np.nanmedian(np.diff(centers))) if len(centers) > 1 else 0.25

    intervals: list[dict[str, object]] = []
    for sig_name, count_column in [("low", "sig_low_proxy_n"), ("high", "sig_high_proxy_n")]:
        active = counts[counts[count_column] >= MARWAN_SIG_PROXY_COUNT].copy()
        if active.empty:
            continue
        run: list[pd.Series] = []
        previous_center: float | None = None
        for _, row in active.iterrows():
            center = float(row["center_depth_m"])
            if previous_center is None or center - previous_center <= step * 1.1:
                run.append(row)
            else:
                intervals.extend(consensus_run_to_interval(run, sig_name, count_column, step))
                run = [row]
            previous_center = center
        intervals.extend(consensus_run_to_interval(run, sig_name, count_column, step))

    return pd.DataFrame(intervals)


def consensus_run_to_interval(
    run: list[pd.Series],
    sig_name: str,
    count_column: str,
    step: float,
) -> list[dict[str, object]]:
    if len(run) < MARWAN_SIG_MIN_WINDOWS:
        return []
    centers = np.asarray([float(row["center_depth_m"]) for row in run])
    counts = np.asarray([int(row[count_column]) for row in run])
    shallow = float(np.min(centers) - step / 2.0)
    deep = float(np.max(centers) + step / 2.0)
    return [
        {
            "significance": sig_name,
            "top_depth_m": shallow,
            "base_depth_m": deep,
            "center_depth_min_m": float(np.min(centers)),
            "center_depth_max_m": float(np.max(centers)),
            "n_windows": int(len(run)),
            "min_proxy_count": int(np.min(counts)),
            "max_proxy_count": int(np.max(counts)),
            "proxy_count_rule": MARWAN_SIG_PROXY_COUNT,
            "min_consecutive_windows_rule": MARWAN_SIG_MIN_WINDOWS,
            "bootstrap_n": MARWAN_BOOTSTRAP_N,
        }
    ]


def add_stage_bands(ax: plt.Axes, *, labels: bool = False) -> None:
    for stage, top, base, color in STAGE_INTERVALS:
        lo, hi = sorted((top, base))
        ax.axhspan(lo, hi, color=color, alpha=0.42, lw=0, zorder=0)
        if labels:
            ax.text(
                0.97,
                (top + base) / 2.0,
                stage,
                transform=ax.get_yaxis_transform(),
                ha="right",
                va="center",
                fontsize=6.0,
                bbox={"boxstyle": "round,pad=0.12", "fc": "white", "ec": "none", "alpha": 0.72},
                zorder=5,
            )
    for depth in [77.0, 73.0, 72.5, 71.6, 69.6, 65.1]:
        ax.axhline(depth, color="white", lw=0.6, alpha=0.95, zorder=1)
    ax.axhline(72.15, color="#222222", lw=0.75, ls=(0, (2.5, 2.5)), zorder=2)


def plot_isotope_track(ax: plt.Axes, isotope: pd.DataFrame) -> None:
    add_stage_bands(ax, labels=True)
    ax.plot(
        isotope["d13C_bulk"],
        isotope["Depth_sample"],
        color=COLORS["carbon"],
        lw=1.35,
        alpha=0.95,
        marker="o",
        ms=3.0,
        mec=COLORS["carbon"],
        mfc="white",
        mew=0.65,
        zorder=4,
    )
    ax.set_xlim(-2.5, 0.15)
    ax.set_ylim(*DEPTH_LIM)
    ax.set_xlabel(r"$\delta^{13}$C (per mil)", color=COLORS["carbon"])
    ax.set_ylabel("Depth (m)")
    ax.set_title("a  Carbon isotope", loc="left", fontweight="bold")
    ax.tick_params(axis="x", colors=COLORS["carbon"], length=2.2, width=0.6)
    ax.xaxis.set_major_locator(MaxNLocator(nbins=3))


def add_marwan_interval_tracks(ax: plt.Axes, intervals: pd.DataFrame) -> None:
    if intervals.empty:
        return
    x_min, x_max = ax.get_xlim()
    width = x_max - x_min
    slots = {
        "low": (
            x_min + 0.012 * width,
            x_min + 0.046 * width,
            x_min + 0.074 * width,
            "left",
            "significant\nlow DET",
        ),
        "high": (
            x_max - 0.046 * width,
            x_max - 0.012 * width,
            x_max - 0.074 * width,
            "right",
            "significant\nhigh DET",
        ),
    }
    for _, row in intervals.iterrows():
        sig_name = str(row["significance"])
        if sig_name not in slots:
            continue
        x0, x1, text_x, ha, label = slots[sig_name]
        y0 = float(row["top_depth_m"])
        y1 = float(row["base_depth_m"])
        ax.axhspan(
            min(y0, y1),
            max(y0, y1),
            color=SIG_COLORS[sig_name],
            alpha=0.17,
            lw=0,
            zorder=1.6,
        )
        ax.hlines(
            [y0, y1],
            x_min,
            x_max,
            color=SIG_COLORS[sig_name],
            lw=0.9,
            alpha=0.78,
            zorder=6,
        )
        ax.fill_betweenx(
            [y0, y1],
            x0,
            x1,
            color=SIG_COLORS[sig_name],
            alpha=0.95,
            lw=0,
            zorder=7,
        )
        ax.text(
            text_x,
            (y0 + y1) / 2.0,
            label,
            ha=ha,
            va="center",
            fontsize=6.3,
            color="#222222",
            linespacing=0.90,
            bbox={"boxstyle": "round,pad=0.16", "fc": "white", "ec": SIG_COLORS[sig_name], "lw": 0.45, "alpha": 0.88},
            zorder=8,
        )


def plot_det_tracks(ax: plt.Axes, det: pd.DataFrame, marwan_intervals: pd.DataFrame) -> None:
    add_stage_bands(ax, labels=False)
    summary = (
        det.pivot_table(index="center_depth_m", columns="series", values="DET", aggfunc="median")
        .reindex(columns=PRIMARY_SERIES)
        .assign(
            det_min=lambda d: d.min(axis=1),
            det_q25=lambda d: d.quantile(0.25, axis=1),
            det_median=lambda d: d.median(axis=1),
            det_q75=lambda d: d.quantile(0.75, axis=1),
            det_max=lambda d: d.max(axis=1),
        )
        .reset_index()
        .sort_values("center_depth_m")
    )
    ax.fill_betweenx(
        summary["center_depth_m"],
        summary["det_min"],
        summary["det_max"],
        color="#d9d9d9",
        alpha=0.42,
        lw=0,
        zorder=2,
    )
    ax.fill_betweenx(
        summary["center_depth_m"],
        summary["det_q25"],
        summary["det_q75"],
        color="#9f9f9f",
        alpha=0.42,
        lw=0,
        zorder=3,
    )
    ax.plot(summary["det_median"], summary["center_depth_m"], color="#111111", lw=1.9, zorder=5)
    ax.set_xlim(0.38, 0.94)
    ax.set_ylim(*DEPTH_LIM)
    add_marwan_interval_tracks(ax, marwan_intervals)
    ax.set_xlabel("DET")
    ax.set_ylabel("")
    ax.tick_params(axis="y", labelleft=False)
    ax.set_title("Five-proxy DET structure", loc="left", fontweight="bold")
    ax.xaxis.set_major_locator(MaxNLocator(nbins=4))
    legend_handles = [
        Line2D([0], [0], color="#111111", lw=1.9, label="median"),
        Line2D([0], [0], color="#9f9f9f", lw=5.0, alpha=0.42, label="25-75%"),
        Line2D([0], [0], color="#d9d9d9", lw=5.0, alpha=0.70, label="range"),
    ]
    ax.legend(handles=legend_handles, frameon=False, loc="lower left", handlelength=1.5)


def plot_stage_summary(ax: plt.Axes, stage_table: pd.DataFrame) -> None:
    x = np.arange(len(STAGE_ORDER))
    means = stage_table.mean(axis=1)
    mins = stage_table.min(axis=1)
    maxs = stage_table.max(axis=1)
    for i, stage in enumerate(STAGE_ORDER):
        values = stage_table.loc[stage].dropna()
        jitter = np.linspace(-0.13, 0.13, len(values))
        ax.scatter(
            np.full(len(values), i) + jitter,
            values,
            s=14,
            color="#bdbdbd",
            edgecolor="none",
            zorder=2,
        )
        ax.vlines(i, mins.loc[stage], maxs.loc[stage], color="#9a9a9a", lw=1.0, zorder=1)
    ax.plot(x, means, color="#111111", lw=1.4, marker="o", ms=4.2, zorder=4)
    ax.axvspan(1 - 0.45, 2 + 0.45, color="#dbe9f6", alpha=0.30, lw=0, zorder=0)
    ax.axvspan(4 - 0.45, 5 + 0.45, color="#d9ead3", alpha=0.32, lw=0, zorder=0)
    ax.text(
        1.5,
        0.425,
        "low-DET transition neighbourhood",
        ha="center",
        va="bottom",
        fontsize=6.0,
        color="#333333",
    )
    ax.text(
        4.5,
        0.885,
        "higher-DET PETM state",
        ha="center",
        va="bottom",
        fontsize=6.0,
        color="#333333",
    )
    ax.set_xticks(x, [s.replace("\n", " ") for s in STAGE_ORDER], rotation=35, ha="right")
    ax.set_ylabel("Stage DET")
    ax.set_ylim(0.40, 0.90)
    ax.set_title("b  Stage-scale recurrence determinism", loc="left", fontweight="bold")
    ax.yaxis.set_major_locator(MaxNLocator(nbins=4))


def plot_paired_shift(ax: plt.Axes, paired: pd.DataFrame) -> None:
    paired = paired.iloc[::-1].reset_index(drop=True)
    y = np.arange(len(paired))
    for i, row in paired.iterrows():
        color = SERIES_COLORS[row["series"]]
        low = row["low_det_transition_neighbourhood"]
        high = row["high_det_petm_state"]
        ax.annotate(
            "",
            xy=(high, i),
            xytext=(low, i),
            arrowprops={"arrowstyle": "->", "lw": 1.1, "color": color, "shrinkA": 4, "shrinkB": 4},
            zorder=2,
        )
        ax.scatter(low, i, s=31, facecolor="white", edgecolor=color, linewidth=1.0, zorder=3)
        ax.scatter(high, i, s=33, color=color, edgecolor="white", linewidth=0.4, zorder=4)
    mean_low = paired["low_det_transition_neighbourhood"].mean()
    mean_high = paired["high_det_petm_state"].mean()
    ax.annotate(
        "",
        xy=(mean_high, len(paired) + 0.08),
        xytext=(mean_low, len(paired) + 0.08),
        arrowprops={"arrowstyle": "->", "lw": 1.35, "color": "#111111", "shrinkA": 3, "shrinkB": 3},
        zorder=2,
    )
    ax.text(
        (mean_low + mean_high) / 2.0,
        len(paired) + 0.25,
        f"mean increase = {mean_high - mean_low:.2f}",
        ha="center",
        va="bottom",
        fontsize=6.4,
    )
    ax.set_yticks(y, paired["series_label"])
    ax.set_ylim(-0.6, len(paired) + 0.65)
    ax.set_xlim(0.48, 0.86)
    ax.set_xlabel("DET")
    ax.set_title("c  Paired shift into a high-DET state", loc="left", fontweight="bold")
    legend_y = -0.42
    legend_x = 0.505
    ax.scatter(legend_x, legend_y, s=31, facecolor="white", edgecolor="#555555", linewidth=1.0, zorder=5)
    ax.text(legend_x + 0.015, legend_y, "POE-onset", ha="left", va="center", fontsize=6.7)
    ax.scatter(legend_x, legend_y + 0.32, s=33, color="#555555", edgecolor="white", linewidth=0.4, zorder=5)
    ax.text(legend_x + 0.015, legend_y + 0.32, "core-recovery", ha="left", va="center", fontsize=6.7)


def save_figure_data(
    stage_table: pd.DataFrame,
    paired: pd.DataFrame,
    marwan_significance: pd.DataFrame,
    marwan_intervals: pd.DataFrame,
) -> None:
    out_dir = DATA_DIR
    stage_table.assign(stage=stage_table.index).to_csv(
        out_dir / f"{OUT_STEM}_stage_proxy_medians.csv",
        index=False,
    )
    paired.to_csv(out_dir / f"{OUT_STEM}_paired_low_high_det.csv", index=False)
    marwan_significance.to_csv(out_dir / f"{OUT_STEM}_marwan_det_significance.csv", index=False)
    marwan_intervals.to_csv(out_dir / f"{OUT_STEM}_marwan_det_consensus_intervals.csv", index=False)


def main() -> None:
    setup_style()
    det = load_det()
    isotope = load_isotope()
    proxy = load_proxy_inputs()
    stage_table = stage_proxy_table(det)
    paired = paired_state_table(stage_table)
    marwan_significance, marwan_intervals = marwan_det_significance(det, proxy)
    save_figure_data(stage_table, paired, marwan_significance, marwan_intervals)

    fig = plt.figure(figsize=mm_to_inches(TEXT_WIDTH_MM, 112))
    gs = fig.add_gridspec(2, 2, width_ratios=[1.22, 1.35], height_ratios=[1.0, 0.92], wspace=0.32, hspace=0.54)
    gs_a = gs[:, 0].subgridspec(1, 2, width_ratios=[0.70, 1.0], wspace=0.08)
    ax_iso = fig.add_subplot(gs_a[0, 0])
    ax_a = fig.add_subplot(gs_a[0, 1], sharey=ax_iso)
    ax_b = fig.add_subplot(gs[0, 1])
    ax_c = fig.add_subplot(gs[1, 1])

    plot_isotope_track(ax_iso, isotope)
    plot_det_tracks(ax_a, det, marwan_intervals)
    plot_stage_summary(ax_b, stage_table)
    plot_paired_shift(ax_c, paired)

    for ax in [ax_iso, ax_a, ax_b, ax_c]:
        ax.grid(False)
        for spine in ["top", "right"]:
            ax.spines[spine].set_visible(False)
        for spine in ["left", "bottom"]:
            ax.spines[spine].set_linewidth(0.75)

    FIG_DIR.mkdir(parents=True, exist_ok=True)
    fig.savefig(FIG_DIR / f"{OUT_STEM}.pdf")
    fig.savefig(FIG_DIR / f"{OUT_STEM}.png", dpi=600)
    plt.close(fig)


if __name__ == "__main__":
    main()
