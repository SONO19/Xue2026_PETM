from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from .io import write_csv, write_markdown
from .utils import nearest_value, rolling_linear_detrend, zscore


@dataclass
class PathAResult:
    per_core: pd.DataFrame
    offsets: pd.DataFrame
    stats: pd.DataFrame


@dataclass
class DtwResult:
    coarse: pd.DataFrame
    path: pd.DataFrame
    stats: pd.DataFrame
    robustness: pd.DataFrame
    delta_by_depth: pd.DataFrame


def compute_path_a_geometric_offsets(
    core_params: pd.DataFrame,
    sample_depths: pd.Series,
    columns: dict[str, str],
    settings: dict[str, Any],
    petm_interval: tuple[float, float],
    transition_depth: float,
) -> PathAResult:
    top_col = columns["footage_top"]
    bottom_col = columns["footage_bottom"]
    length_col = columns["length_mm"]
    core_col = columns["core_id"]
    spacing = float(settings.get("sample_spacing_m", 0.5))
    offset = float(settings.get("sample_start_offset_m", 0.04))
    g_min = float(settings.get("g_min", 0.95))
    g_max = float(settings.get("g_max", 1.05))

    cores = core_params.copy()
    for col in [top_col, bottom_col, length_col]:
        cores[col] = pd.to_numeric(cores[col], errors="coerce")
    cores["delta_z_m"] = cores[bottom_col] - cores[top_col]
    cores["G"] = cores[length_col] / (1000 * cores["delta_z_m"])
    cores["dev_pct"] = (1 - 1 / cores["G"]) * 100
    cores["g_warning"] = ~cores["G"].between(g_min, g_max)
    petm_cores = cores[(cores[top_col] < petm_interval[1]) & (cores[bottom_col] > petm_interval[0])].copy()

    sample_depths = pd.to_numeric(sample_depths, errors="coerce").dropna().sort_values()
    rows = []
    for _, core in petm_cores.iterrows():
        if bool(core["g_warning"]):
            continue
        mask = sample_depths.between(core[top_col], core[bottom_col])
        for z_samp in sample_depths[mask]:
            n = round((float(z_samp) - float(core[top_col]) - offset) / spacing)
            z_scan_rule1 = float(core[top_col]) + (n * spacing) / float(core["G"])
            z_samp_rule = float(core[top_col]) + n * spacing + offset
            delta_rule1 = z_scan_rule1 - z_samp_rule
            delta_rule2 = -offset
            rows.append(
                {
                    "core_id": core[core_col],
                    "sample_depth_m": float(z_samp),
                    "n": int(n),
                    "delta_rule1_m": delta_rule1,
                    "delta_rule2_m": delta_rule2,
                    "delta_rule1_cm": delta_rule1 * 100,
                    "delta_rule2_cm": delta_rule2 * 100,
                }
            )
    offsets = pd.DataFrame(rows)
    if offsets.empty:
        stats = pd.DataFrame()
    else:
        petm = offsets[offsets["sample_depth_m"].between(petm_interval[0], petm_interval[1])]
        stats = pd.DataFrame(
            [
                {
                    "metric": "median_abs_delta_cm",
                    "rule1_cm": petm["delta_rule1_cm"].abs().median(),
                    "rule2_cm": petm["delta_rule2_cm"].abs().median(),
                },
                {
                    "metric": "p95_abs_delta_cm",
                    "rule1_cm": petm["delta_rule1_cm"].abs().quantile(0.95),
                    "rule2_cm": petm["delta_rule2_cm"].abs().quantile(0.95),
                },
                {
                    "metric": "max_abs_delta_cm",
                    "rule1_cm": petm["delta_rule1_cm"].abs().max(),
                    "rule2_cm": petm["delta_rule2_cm"].abs().max(),
                },
                {
                    "metric": "delta_at_transition_cm",
                    "rule1_cm": nearest_value(
                        petm["sample_depth_m"].to_numpy(),
                        petm["delta_rule1_cm"].to_numpy(),
                        transition_depth,
                    ),
                    "rule2_cm": nearest_value(
                        petm["sample_depth_m"].to_numpy(),
                        petm["delta_rule2_cm"].to_numpy(),
                        transition_depth,
                    ),
                },
            ]
        )
    petm_cores["delta_max_rule1_cm"] = np.nan
    if not offsets.empty:
        max_by_core = offsets.groupby("core_id")["delta_rule1_cm"].apply(lambda s: s.abs().max())
        petm_cores["delta_max_rule1_cm"] = petm_cores[core_col].map(max_by_core)
    return PathAResult(per_core=petm_cores, offsets=offsets, stats=stats)


def _coarse_scan_to_discrete(
    scan_depth: np.ndarray,
    scan_values: np.ndarray,
    disc_depth: np.ndarray,
    half_window_m: float,
) -> np.ndarray:
    out = np.full_like(disc_depth, np.nan, dtype=float)
    for i, z in enumerate(disc_depth):
        mask = (scan_depth >= z - half_window_m) & (scan_depth <= z + half_window_m)
        if mask.any():
            out[i] = np.nanmedian(scan_values[mask])
    return out


def _constrained_dtw(x: np.ndarray, y: np.ndarray, window: int) -> list[tuple[int, int]]:
    n = len(x)
    m = len(y)
    inf = np.inf
    cost = np.full((n + 1, m + 1), inf)
    cost[0, 0] = 0.0
    back: dict[tuple[int, int], tuple[int, int]] = {}
    for i in range(1, n + 1):
        j0 = max(1, i - window)
        j1 = min(m, i + window)
        for j in range(j0, j1 + 1):
            d = (x[i - 1] - y[j - 1]) ** 2
            candidates = [
                (cost[i - 1, j - 1], (i - 1, j - 1)),
                (cost[i - 1, j], (i - 1, j)),
                (cost[i, j - 1], (i, j - 1)),
            ]
            prev_cost, prev_idx = min(candidates, key=lambda t: t[0])
            cost[i, j] = d + prev_cost
            back[(i, j)] = prev_idx
    if not np.isfinite(cost[n, m]):
        raise ValueError(f"No valid DTW path with Sakoe-Chiba window={window}")
    path: list[tuple[int, int]] = []
    i, j = n, m
    while i > 0 or j > 0:
        path.append((i - 1, j - 1))
        i, j = back[(i, j)]
    path.reverse()
    return path


def _run_single_dtw(
    z_disc: np.ndarray,
    scan_coarse_norm: np.ndarray,
    disc_norm: np.ndarray,
    window_size: int,
    petm_interval: tuple[float, float],
    transition_depth: float,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    ok = np.isfinite(scan_coarse_norm) & np.isfinite(disc_norm) & np.isfinite(z_disc)
    if ok.sum() < 20:
        raise ValueError("Too few valid paired magnetic susceptibility points for DTW.")
    z = z_disc[ok]
    x = scan_coarse_norm[ok]
    y = disc_norm[ok]
    path_idx = _constrained_dtw(x, y, window_size)
    spacing = float(np.nanmedian(np.diff(z)))
    rows = []
    for i, j in path_idx:
        rows.append(
            {
                "idx_scan_coarse": int(i),
                "idx_disc": int(j),
                "z_disc_m": float(z[j]),
                "z_scan_inferred_m": float(z[i]),
                "delta_m": float((j - i) * spacing),
                "delta_cm": float((j - i) * spacing * 100),
                "scan_norm": float(x[i]),
                "disc_norm": float(y[j]),
            }
        )
    path = pd.DataFrame(rows)
    petm = path[path["z_disc_m"].between(petm_interval[0], petm_interval[1])]
    stats = pd.DataFrame(
        [
            {
                "window_size": window_size,
                "median_abs_delta_cm": petm["delta_cm"].abs().median(),
                "p95_abs_delta_cm": petm["delta_cm"].abs().quantile(0.95),
                "max_abs_delta_cm": petm["delta_cm"].abs().max(),
                "mean_signed_delta_cm": petm["delta_cm"].mean(),
                "delta_at_transition_cm": nearest_value(
                    petm["z_disc_m"].to_numpy(),
                    petm["delta_cm"].to_numpy(),
                    transition_depth,
                ),
                "n_path_points": len(path),
                "n_petm_path_points": len(petm),
            }
        ]
    )
    return path, stats


def run_path_b_dtw_alignment(
    scan_ms: pd.DataFrame,
    disc_ms: pd.DataFrame,
    scan_cols: dict[str, str],
    disc_cols: dict[str, str],
    settings: dict[str, Any],
    petm_interval: tuple[float, float],
    transition_depth: float,
) -> DtwResult:
    scan_depth = pd.to_numeric(scan_ms[scan_cols["depth"]], errors="coerce").to_numpy()
    scan_values = pd.to_numeric(scan_ms[scan_cols["value"]], errors="coerce").to_numpy()
    disc_depth = pd.to_numeric(disc_ms[disc_cols["depth"]], errors="coerce").to_numpy()
    disc_values = pd.to_numeric(disc_ms[disc_cols["value"]], errors="coerce").to_numpy()

    order_scan = np.argsort(scan_depth)
    order_disc = np.argsort(disc_depth)
    scan_depth, scan_values = scan_depth[order_scan], scan_values[order_scan]
    disc_depth, disc_values = disc_depth[order_disc], disc_values[order_disc]

    half_window = float(settings.get("coarse_half_window_m", 0.25))
    detrend_window = float(settings.get("detrend_window_m", 2.0))
    scan_coarse = _coarse_scan_to_discrete(scan_depth, scan_values, disc_depth, half_window)
    scan_detrended = rolling_linear_detrend(disc_depth, scan_coarse, detrend_window)
    disc_detrended = rolling_linear_detrend(disc_depth, disc_values, detrend_window)
    scan_norm = zscore(scan_detrended)
    disc_norm = zscore(disc_detrended)
    coarse = pd.DataFrame(
        {
            "z_disc_m": disc_depth,
            "scan_coarse": scan_coarse,
            "disc_ms": disc_values,
            "scan_detrended": scan_detrended,
            "disc_detrended": disc_detrended,
            "scan_norm": scan_norm,
            "disc_norm": disc_norm,
        }
    )

    windows = [int(w) for w in settings.get("sakoe_chiba_windows", [2, 5, 10])]
    reference_window = int(settings.get("reference_window", 5))
    paths = {}
    stats_frames = []
    for window in windows:
        path, stats = _run_single_dtw(
            disc_depth,
            scan_norm,
            disc_norm,
            window,
            petm_interval,
            transition_depth,
        )
        paths[window] = path
        stats_frames.append(stats)
    if reference_window not in paths:
        reference_window = windows[len(windows) // 2]
    ref = paths[reference_window]
    robustness_rows = []
    ref_interp = ref.groupby("z_disc_m")["delta_cm"].median().sort_index()
    for window, path in paths.items():
        cur = path.groupby("z_disc_m")["delta_cm"].median().sort_index()
        common = ref_interp.index.intersection(cur.index)
        rmse = np.sqrt(np.mean((cur.loc[common] - ref_interp.loc[common]) ** 2)) if len(common) else np.nan
        petm = path[path["z_disc_m"].between(petm_interval[0], petm_interval[1])]
        robustness_rows.append(
            {
                "window_size": window,
                "median_abs_delta_cm": petm["delta_cm"].abs().median(),
                "max_abs_delta_cm": petm["delta_cm"].abs().max(),
                "path_rmse_vs_reference_cm": rmse,
            }
        )
    stats = pd.concat(stats_frames, ignore_index=True)
    robustness = pd.DataFrame(robustness_rows)
    path = paths[reference_window]
    delta_by_depth = path.groupby("z_disc_m", as_index=False)["delta_cm"].median()
    delta_by_depth["delta_m"] = delta_by_depth["delta_cm"] / 100
    return DtwResult(coarse=coarse, path=path, stats=stats, robustness=robustness, delta_by_depth=delta_by_depth)


def write_alignment_outputs(
    out_dir: Path,
    path_a: PathAResult | None,
    path_b: DtwResult | None,
) -> None:
    if path_a is not None:
        write_csv(path_a.per_core, out_dir / "path_A_table1_per_core_params.csv")
        write_csv(path_a.offsets, out_dir / "path_A_offsets_by_sample.csv")
        write_csv(path_a.stats, out_dir / "path_A_table2_petm_offset_stats.csv")
    if path_b is not None:
        write_csv(path_b.coarse, out_dir / "path_B_coarse_magnetic_susceptibility.csv")
        write_csv(path_b.path, out_dir / "path_B_warping_path.csv")
        write_csv(path_b.delta_by_depth, out_dir / "path_B_delta_by_depth.csv")
        write_csv(path_b.stats, out_dir / "path_B_table1_petm_delta_stats.csv")
        write_csv(path_b.robustness, out_dir / "path_B_table2_robustness.csv")

        ref = path_b.stats.iloc[path_b.stats["window_size"].sub(path_b.stats["window_size"].median()).abs().idxmin()]
        stable = bool(path_b.robustness["median_abs_delta_cm"].max() - path_b.robustness["median_abs_delta_cm"].min() <= 5)
        text = f"""
# Magnetic Susceptibility DTW Alignment

- PETM median absolute offset: {ref['median_abs_delta_cm']:.2f} cm
- PETM 95th-percentile absolute offset: {ref['p95_abs_delta_cm']:.2f} cm
- Offset at transition depth: {ref['delta_at_transition_cm']:.2f} cm
- Robustness status: {'stable' if stable else 'unstable'} across configured Sakoe-Chiba bands
"""
        write_markdown(text, out_dir / "path_B_conclusion.md")
