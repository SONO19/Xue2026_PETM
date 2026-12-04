from __future__ import annotations

from dataclasses import dataclass
from math import erfc, sqrt
from pathlib import Path

import numpy as np
import pandas as pd
from PIL import Image, ImageDraw, ImageFont


ROOT = Path(__file__).resolve().parents[1]
CORE_PATH = ROOT / "data/workflow/02_proxy/analysis_proxy_core_5cm.csv"
STAGE_PATH = ROOT / "data/workflow/02_proxy/petm_cie_stages_from_carbonate_d13c.csv"
OUT_DIR = ROOT / "outputs/paper1_workflow/05_ews"
FIG_DIR = ROOT / "outputs/paper1_workflow/07_figures"
OUT_DIR.mkdir(parents=True, exist_ok=True)
FIG_DIR.mkdir(parents=True, exist_ok=True)

ANALYSIS_LO = 6.45
ANALYSIS_HI = 125.0
STEP_M = 0.25
BIN_WIDTH_M = 0.05
SMOOTH_SPAN_M = 8.0
WINDOWS_M = [2.0, 3.0, 4.0, 5.0, 6.0, 8.0]
DETRENDING = ["loess", "gaussian"]
WINDOW_TYPES = ["centered", "trailing_old_side"]
SURROGATE_N = 99
IAAFT_ITER = 50
RNG = np.random.default_rng(20260511)


@dataclass(frozen=True)
class ProxyDef:
    series: str
    label: str
    column: str
    orientation: float


PROXIES = [
    ProxyDef("Ca_Fe", "Ca/Fe inverted", "z_Ca_Fe_smooth", -1.0),
    ProxyDef("Ti_Ca", "Ti/Ca", "z_Ti_Ca_smooth", 1.0),
    ProxyDef("K_Ca", "K/Ca", "z_K_Ca_smooth", 1.0),
    ProxyDef("Rb_Sr", "Rb/Sr", "z_Rb_Sr_smooth", 1.0),
    ProxyDef("Ca_Sr", "Ca/Sr inverted", "z_Ca_Sr_smooth", -1.0),
    ProxyDef("MS", "MS scan", "z_MS_smooth", 1.0),
    ProxyDef("PC1", "PC1", "z_PC1_smooth", 1.0),
]


def read_inputs() -> tuple[pd.DataFrame, float, float]:
    core = pd.read_csv(CORE_PATH)
    stages = pd.read_csv(STAGE_PATH)
    poe = stages[stages["stage_short"] == "POE"]
    onset = stages[stages["stage_short"] == "Onset"]
    approach_old = float(max(poe["base_depth_m"].max(), poe["top_depth_m"].max())) if not poe.empty else 77.0
    approach_young = float(min(onset["base_depth_m"].min(), onset["top_depth_m"].min())) if not onset.empty else 72.3
    return core, approach_old, approach_young


def make_series(core: pd.DataFrame) -> pd.DataFrame:
    base = core[(core["Depth"] >= ANALYSIS_LO) & (core["Depth"] <= ANALYSIS_HI)].copy()
    base = base.sort_values("Depth", ascending=False).reset_index(drop=True)
    base["time_index"] = np.arange(1, len(base) + 1)
    rows = []
    for proxy in PROXIES:
        value = pd.to_numeric(base[proxy.column], errors="coerce") * proxy.orientation
        sub = pd.DataFrame(
            {
                "Depth": base["Depth"].to_numpy(float),
                "time_index": base["time_index"].to_numpy(float),
                "series": proxy.series,
                "series_label": proxy.label,
                "value": value.to_numpy(float),
            }
        )
        rows.append(sub)
    return pd.concat(rows, ignore_index=True)


def gaussian_smooth(y: np.ndarray, sigma_points: float) -> np.ndarray:
    radius = max(3, int(np.ceil(4 * sigma_points)))
    x = np.arange(-radius, radius + 1)
    kernel = np.exp(-0.5 * (x / sigma_points) ** 2)
    kernel /= kernel.sum()
    padded = np.pad(y, radius, mode="edge")
    return np.convolve(padded, kernel, mode="valid")


def local_linear_loess(y: np.ndarray, smooth_span_m: float = SMOOTH_SPAN_M) -> np.ndarray:
    n = len(y)
    x = np.arange(n, dtype=float)
    span = min(0.75, max(0.08, smooth_span_m / n))
    k = max(8, int(np.ceil(span * n)))
    robust = np.ones(n)
    trend = np.empty(n, dtype=float)
    for _ in range(3):
        for i in range(n):
            lo = max(0, i - k // 2)
            hi = min(n, lo + k)
            lo = max(0, hi - k)
            xs = x[lo:hi]
            ys = y[lo:hi]
            dist = np.abs(xs - x[i])
            max_dist = dist.max() if dist.max() > 0 else 1.0
            w = (1 - (dist / max_dist) ** 3) ** 3
            w *= robust[lo:hi]
            if w.sum() <= 0:
                trend[i] = np.nanmean(ys)
                continue
            xx = xs - x[i]
            sw = w.sum()
            sx = (w * xx).sum()
            sy = (w * ys).sum()
            sxx = (w * xx * xx).sum()
            sxy = (w * xx * ys).sum()
            denom = sw * sxx - sx * sx
            if abs(denom) < 1e-12:
                trend[i] = sy / sw
            else:
                intercept = (sy * sxx - sx * sxy) / denom
                trend[i] = intercept
        resid = y - trend
        mad = np.median(np.abs(resid - np.median(resid)))
        if not np.isfinite(mad) or mad <= 0:
            break
        u = resid / (6 * mad)
        robust = np.where(np.abs(u) < 1, (1 - u * u) ** 2, 0.0)
    return trend


def detrend(y: np.ndarray, method: str) -> np.ndarray:
    y = y.astype(float)
    ok = np.isfinite(y)
    out = np.full_like(y, np.nan)
    yy = y[ok]
    if len(yy) < 40:
        return out
    if method == "gaussian":
        sigma_points = max(3, SMOOTH_SPAN_M / BIN_WIDTH_M / 4)
        trend = gaussian_smooth(yy, sigma_points)
    elif method == "loess":
        trend = local_linear_loess(yy)
    else:
        raise ValueError(method)
    out[ok] = yy - trend
    return out


def references(depth: np.ndarray, window_m: float, window_type: str) -> np.ndarray:
    max_d = np.nanmax(depth)
    min_d = np.nanmin(depth)
    if window_type == "centered":
        start = max_d - window_m / 2
        stop = min_d + window_m / 2
    elif window_type == "trailing_old_side":
        start = max_d - window_m
        stop = min_d
    else:
        raise ValueError(window_type)
    n = int(np.floor((start - stop) / STEP_M)) + 1
    return start - np.arange(n) * STEP_M


def rolling_metrics(
    depth: np.ndarray,
    time_index: np.ndarray,
    residual: np.ndarray,
    window_m: float,
    window_type: str,
    refs: np.ndarray | None = None,
) -> pd.DataFrame:
    ok = np.isfinite(depth) & np.isfinite(time_index) & np.isfinite(residual)
    depth = depth[ok]
    time_index = time_index[ok]
    residual = residual[ok]
    order = np.argsort(depth)[::-1]
    depth = depth[order]
    time_index = time_index[order]
    residual = residual[order]
    refs = references(depth, window_m, window_type) if refs is None else refs
    rows = []
    for ref in refs:
        if window_type == "centered":
            mask = (depth <= ref + window_m / 2) & (depth >= ref - window_m / 2)
        else:
            # Old-side trailing window for old-to-young EWS. At reference depth
            # d, it uses only older/deeper material [d, d + window_m].
            mask = (depth >= ref) & (depth <= ref + window_m)
        y = residual[mask]
        t = time_index[mask]
        y = y[np.isfinite(y)]
        if len(y) < 7:
            var = np.nan
            ar1 = np.nan
        else:
            var = float(np.var(y, ddof=1))
            if np.std(y) == 0:
                ar1 = np.nan
            else:
                ar1 = float(np.corrcoef(y[:-1], y[1:])[0, 1])
        rows.append(
            {
                "center_depth_m": float(ref),
                "time_mid": float(np.nanmean(t)) if len(t) else np.nan,
                "n_points": int(mask.sum()),
                "variance": var,
                "ar1": ar1,
            }
        )
    return pd.DataFrame(rows)


def kendall_tau_p(x: np.ndarray, y: np.ndarray) -> tuple[float, float]:
    mask = np.isfinite(x) & np.isfinite(y)
    x = x[mask]
    y = y[mask]
    n = len(x)
    if n < 5 or np.nanstd(y) == 0:
        return np.nan, np.nan
    concordant = 0
    discordant = 0
    ties_x = 0
    ties_y = 0
    for i in range(n - 1):
        dx = x[i + 1 :] - x[i]
        dy = y[i + 1 :] - y[i]
        prod = dx * dy
        concordant += int(np.sum(prod > 0))
        discordant += int(np.sum(prod < 0))
        ties_x += int(np.sum((dx == 0) & (dy != 0)))
        ties_y += int(np.sum((dy == 0) & (dx != 0)))
    denom = sqrt((concordant + discordant + ties_x) * (concordant + discordant + ties_y))
    tau = (concordant - discordant) / denom if denom else np.nan
    var_tau = 2 * (2 * n + 5) / (9 * n * (n - 1))
    z = tau / sqrt(var_tau) if var_tau > 0 and np.isfinite(tau) else np.nan
    p = erfc(abs(z) / sqrt(2)) if np.isfinite(z) else np.nan
    return float(tau), float(p)


def kendall_summary(curve: pd.DataFrame, metric: str, old_depth: float, young_depth: float) -> dict:
    sub = curve[
        (curve["center_depth_m"] <= old_depth)
        & (curve["center_depth_m"] >= young_depth)
        & np.isfinite(curve[metric])
    ].copy()
    tau, p = kendall_tau_p(sub["time_mid"].to_numpy(float), sub[metric].to_numpy(float))
    return {
        "metric": metric,
        "n_windows": int(len(sub)),
        "tau_old_to_young": tau,
        "p_value": p,
    }


def iaaft_surrogate(x: np.ndarray, n_iter: int = IAAFT_ITER) -> np.ndarray:
    x = np.asarray(x, dtype=float)
    sorted_x = np.sort(x)
    target_amp = np.abs(np.fft.fft(x))
    y = RNG.permutation(x)
    for _ in range(n_iter):
        fy = np.fft.fft(y)
        y = np.real(np.fft.ifft(target_amp * np.exp(1j * np.angle(fy))))
        ranks = np.argsort(np.argsort(y, kind="mergesort"), kind="mergesort")
        y = sorted_x[ranks]
    return y


def summarize_surrogates(observed: pd.DataFrame, null_rows: list[dict]) -> pd.DataFrame:
    null = pd.DataFrame(null_rows)
    rows = []
    for _, obs in observed.iterrows():
        metric = obs["metric"]
        sub = null[null["metric"] == metric]
        null_tau = sub["tau_old_to_young"].dropna().to_numpy(float)
        obs_tau = float(obs["tau_old_to_young"])
        if len(null_tau) == 0 or not np.isfinite(obs_tau):
            p = np.nan
            q025 = q975 = med = np.nan
        else:
            p = (np.sum(np.abs(null_tau) >= abs(obs_tau)) + 1) / (len(null_tau) + 1)
            med = float(np.median(null_tau))
            q025 = float(np.quantile(null_tau, 0.025))
            q975 = float(np.quantile(null_tau, 0.975))
        rows.append(
            {
                **obs.to_dict(),
                "surrogate_n": int(len(null_tau)),
                "surrogate_tau_median": med,
                "surrogate_tau_q025": q025,
                "surrogate_tau_q975": q975,
                "surrogate_p_two_sided": p,
            }
        )
    return pd.DataFrame(rows)


def draw_heatmap(summary: pd.DataFrame) -> Path:
    data = summary[(summary["detrending"] == "loess") & (summary["window_type"].isin(WINDOW_TYPES))].copy()
    proxies = [p.label for p in PROXIES]
    windows = WINDOWS_M
    metrics = ["variance", "ar1"]
    window_types = ["centered", "trailing_old_side"]
    titles = {
        "centered": "Centered window",
        "trailing_old_side": "Old-side trailing window",
        "variance": "Variance",
        "ar1": "AR1",
    }
    cell_w, cell_h = 86, 46
    left_margin, top_margin = 250, 170
    panel_gap_x, panel_gap_y = 90, 90
    row_label_w = 210
    panel_w = row_label_w + len(windows) * cell_w
    panel_h = 54 + len(proxies) * cell_h + 54
    W = left_margin + 2 * panel_w + panel_gap_x + 80
    H = top_margin + 2 * panel_h + panel_gap_y + 150
    img = Image.new("RGB", (W, H), "white")
    d = ImageDraw.Draw(img)
    try:
        font_title = ImageFont.truetype("/System/Library/Fonts/Supplemental/Arial Bold.ttf", 34)
        font_head = ImageFont.truetype("/System/Library/Fonts/Supplemental/Arial Bold.ttf", 24)
        font = ImageFont.truetype("/System/Library/Fonts/Supplemental/Arial.ttf", 20)
        font_small = ImageFont.truetype("/System/Library/Fonts/Supplemental/Arial.ttf", 17)
    except Exception:
        font_title = font_head = font = font_small = None

    def color_for_tau(tau: float) -> tuple[int, int, int]:
        if not np.isfinite(tau):
            return (238, 238, 238)
        tau = max(-1, min(1, tau))
        if tau >= 0:
            # white to green
            a = tau
            return tuple(int((1 - a) * 245 + a * c) for c in (30, 130, 76))
        a = -tau
        return tuple(int((1 - a) * 245 + a * c) for c in (178, 34, 43))

    d.text((55, 45), "EWS window-size sensitivity toward 72 m", fill=(22, 32, 25), font=font_title)
    d.text(
        (55, 88),
        "LOESS detrending; old-to-young Kendall tau for 77 to 72.3 m. Star = IAAFT surrogate p <= 0.05.",
        fill=(89, 100, 93),
        font=font,
    )

    for r, metric in enumerate(metrics):
        for c, wt in enumerate(window_types):
            x0 = left_margin + c * (panel_w + panel_gap_x)
            y0 = top_margin + r * (panel_h + panel_gap_y)
            d.text((x0, y0 - 50), f"{titles[metric]} · {titles[wt]}", fill=(22, 32, 25), font=font_head)
            for j, win in enumerate(windows):
                d.text((x0 + row_label_w + j * cell_w + 18, y0 - 10), f"{win:g}m", fill=(38, 53, 46), font=font_small)
            for i, proxy_label in enumerate(proxies):
                y = y0 + 24 + i * cell_h
                d.text((x0, y + 10), proxy_label, fill=(38, 53, 46), font=font_small)
                for j, win in enumerate(windows):
                    x = x0 + row_label_w + j * cell_w
                    hit = data[
                        (data["series_label"] == proxy_label)
                        & (data["metric"] == metric)
                        & (data["window_type"] == wt)
                        & (data["window_m"] == win)
                    ]
                    tau = float(hit["tau_old_to_young"].iloc[0]) if len(hit) else np.nan
                    sp = float(hit["surrogate_p_two_sided"].iloc[0]) if len(hit) else np.nan
                    fill = color_for_tau(tau)
                    d.rectangle((x, y, x + cell_w - 3, y + cell_h - 3), fill=fill, outline=(230, 225, 215))
                    txt = "" if not np.isfinite(tau) else f"{tau:.2f}"
                    d.text((x + 12, y + 12), txt, fill=(20, 27, 22), font=font_small)
                    if np.isfinite(sp) and sp <= 0.05:
                        d.text((x + cell_w - 24, y + 3), "*", fill=(0, 0, 0), font=font_head)

    # Legend
    lx, ly = 55, H - 105
    d.text((lx, ly), "Color: Kendall tau", fill=(38, 53, 46), font=font)
    for k, (lab, col) in enumerate([("-1", (178, 34, 43)), ("0", (245, 245, 245)), ("+1", (30, 130, 76))]):
        x = lx + 190 + k * 75
        d.rectangle((x, ly - 4, x + 34, ly + 30), fill=col, outline=(180, 180, 180))
        d.text((x + 40, ly), lab, fill=(38, 53, 46), font=font_small)
    d.text((lx + 480, ly), "Interpretation: robust B-tipping-style EWS would require both variance and AR1 to be positive and surrogate-significant across windows.", fill=(89, 100, 93), font=font_small)

    out = FIG_DIR / "figS_ews_window_sensitivity_77_72m_no_matrices.png"
    img.save(out)
    return out


def main() -> None:
    core, approach_old, approach_young = read_inputs()
    series_long = make_series(core)
    series_long.to_csv(OUT_DIR / "ews_window_sensitivity_input_series_no_matrices.csv", index=False)

    all_metrics = []
    all_kendall = []
    all_surrogate = []

    # Cache detrended residuals and surrogates per proxy/detrending.
    residual_cache = {}
    surrogate_cache = {}

    for proxy in PROXIES:
        s_df = series_long[series_long["series"] == proxy.series].dropna(subset=["value"]).copy()
        s_df = s_df.sort_values("Depth", ascending=False)
        depth = s_df["Depth"].to_numpy(float)
        time_index = s_df["time_index"].to_numpy(float)
        value = s_df["value"].to_numpy(float)
        for det in DETRENDING:
            residual = detrend(value, det)
            ok = np.isfinite(residual)
            r_depth = depth[ok]
            r_time = time_index[ok]
            r_resid = residual[ok]
            residual_cache[(proxy.series, det)] = (r_depth, r_time, r_resid)
            surrogate_cache[(proxy.series, det)] = [iaaft_surrogate(r_resid) for _ in range(SURROGATE_N)]

            for wt in WINDOW_TYPES:
                for win in WINDOWS_M:
                    curve = rolling_metrics(r_depth, r_time, r_resid, win, wt)
                    curve["series"] = proxy.series
                    curve["series_label"] = proxy.label
                    curve["detrending"] = det
                    curve["window_m"] = win
                    curve["window_type"] = wt
                    curve["step_m"] = STEP_M
                    all_metrics.append(curve)

                    observed_rows = []
                    for metric in ["variance", "ar1"]:
                        observed_rows.append(kendall_summary(curve, metric, approach_old, approach_young))
                    observed = pd.DataFrame(observed_rows)
                    observed["series"] = proxy.series
                    observed["series_label"] = proxy.label
                    observed["detrending"] = det
                    observed["window_m"] = win
                    observed["window_type"] = wt
                    observed["step_m"] = STEP_M
                    observed["approach_old_depth_m"] = approach_old
                    observed["approach_young_depth_m"] = approach_young
                    all_kendall.append(observed)

                    refs = curve[
                        (curve["center_depth_m"] <= approach_old)
                        & (curve["center_depth_m"] >= approach_young)
                    ]["center_depth_m"].to_numpy(float)
                    null_rows = []
                    for sid, sur in enumerate(surrogate_cache[(proxy.series, det)], start=1):
                        sur_curve = rolling_metrics(r_depth, r_time, sur, win, wt, refs=refs)
                        for metric in ["variance", "ar1"]:
                            row = kendall_summary(sur_curve, metric, approach_old, approach_young)
                            row["surrogate_id"] = sid
                            null_rows.append(row)
                    sur_summary = summarize_surrogates(observed, null_rows)
                    all_surrogate.append(sur_summary)

    metrics_df = pd.concat(all_metrics, ignore_index=True)
    kendall_df = pd.concat(all_kendall, ignore_index=True)
    surrogate_df = pd.concat(all_surrogate, ignore_index=True)

    metrics_df.to_csv(OUT_DIR / "ews_window_sensitivity_sliding_metrics_no_matrices.csv", index=False)
    kendall_df.to_csv(OUT_DIR / "ews_window_sensitivity_kendall_no_matrices.csv", index=False)
    surrogate_df.to_csv(OUT_DIR / "ews_window_sensitivity_iaaft_no_matrices.csv", index=False)

    fig_path = draw_heatmap(surrogate_df)

    loess = surrogate_df[surrogate_df["detrending"] == "loess"].copy()
    counts = (
        loess.assign(sig=loess["surrogate_p_two_sided"] <= 0.05, positive=loess["tau_old_to_young"] > 0)
        .groupby(["window_type", "metric", "window_m"])
        .agg(
            positive_n=("positive", "sum"),
            surrogate_sig_n=("sig", "sum"),
            n=("series", "count"),
            median_tau=("tau_old_to_young", "median"),
        )
        .reset_index()
    )
    counts.to_csv(OUT_DIR / "ews_window_sensitivity_counts_no_matrices.csv", index=False)

    # Compact Markdown report.
    centered_var = counts[(counts.window_type == "centered") & (counts.metric == "variance")]
    centered_ar1 = counts[(counts.window_type == "centered") & (counts.metric == "ar1")]
    trailing_var = counts[(counts.window_type == "trailing_old_side") & (counts.metric == "variance")]
    trailing_ar1 = counts[(counts.window_type == "trailing_old_side") & (counts.metric == "ar1")]

    def table_lines(df: pd.DataFrame) -> str:
        return "\n".join(
            f"- {r.window_m:g} m: positive {int(r.positive_n)}/{int(r.n)}, surrogate-significant {int(r.surrogate_sig_n)}/{int(r.n)}, median tau {r.median_tau:.2f}"
            for r in df.itertuples()
        )

    report = f"""# EWS Window Sensitivity Supplement

Approach interval: old-to-young {approach_old:.2f} -> {approach_young:.2f} m. Individual proxy records only; no matrix/composite rows.

## Main Interpretation

- Variance is robust across window sizes: most non-MS proxy records show positive, surrogate-significant old-to-young increases toward 72 m.
- AR1 strengthens with larger centered windows, but remains much less robust than variance. It is window-sensitive and does not provide uniform surrogate-significant evidence across the proxy set.
- Old-side trailing windows reduce the risk that the 72 m jump itself is inside the calculation window. Under this stricter setting, variance remains the stronger signal; AR1 support is weaker and less consistent.

## LOESS Centered Windows

Variance:
{table_lines(centered_var)}

AR1:
{table_lines(centered_ar1)}

## LOESS Old-Side Trailing Windows

Variance:
{table_lines(trailing_var)}

AR1:
{table_lines(trailing_ar1)}

## Outputs

- `outputs/paper1_workflow/05_ews/ews_window_sensitivity_sliding_metrics_no_matrices.csv`
- `outputs/paper1_workflow/05_ews/ews_window_sensitivity_kendall_no_matrices.csv`
- `outputs/paper1_workflow/05_ews/ews_window_sensitivity_iaaft_no_matrices.csv`
- `outputs/paper1_workflow/05_ews/ews_window_sensitivity_counts_no_matrices.csv`
- `outputs/paper1_workflow/07_figures/{fig_path.name}`
"""
    (OUT_DIR / "ews_window_sensitivity_report_no_matrices.md").write_text(report, encoding="utf-8")

    print(fig_path)
    print(OUT_DIR / "ews_window_sensitivity_report_no_matrices.md")


if __name__ == "__main__":
    main()
