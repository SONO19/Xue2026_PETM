#!/usr/bin/env python3
"""Extra diagnostics for deciding whether XRF QC needs additional steps."""

from __future__ import annotations

import argparse
import os
from pathlib import Path
import sys

PROJECT_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(PROJECT_ROOT))
mpl_cache = PROJECT_ROOT / ".cache" / "matplotlib"
xdg_cache = PROJECT_ROOT / ".cache" / "xdg"
mpl_cache.mkdir(parents=True, exist_ok=True)
xdg_cache.mkdir(parents=True, exist_ok=True)
os.environ.setdefault("MPLCONFIGDIR", str(mpl_cache))
os.environ.setdefault("XDG_CACHE_HOME", str(xdg_cache))

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from paper1_workflow.io import read_table


ELEMENTS = [
    "Al",
    "Si",
    "S",
    "Cl",
    "Ar",
    "K",
    "Ca",
    "Ti",
    "V",
    "Cr",
    "Mn",
    "Fe",
    "Ni",
    "Cu",
    "Zn",
    "Rb",
    "Sr",
    "Y",
    "Zr",
    "Ba",
]

PLANNED_RATIOS = {
    "Ti/Ca": ("Ti", "Ca"),
    "Fe/Ca": ("Fe", "Ca"),
    "K/Ca": ("K", "Ca"),
    "Rb/Sr": ("Rb", "Sr"),
    "Ca/Sr": ("Ca", "Sr"),
}


def _as_num(series: pd.Series) -> pd.Series:
    return pd.to_numeric(series, errors="coerce")


def _extract_core(filename: str) -> str:
    parts = str(filename).replace("\\", "/").split("/")
    for part in parts:
        if part.startswith("P1-"):
            return part
    return ""


def _summary_numeric(df: pd.DataFrame, column: str, label: str) -> dict[str, float | str | int]:
    x = _as_num(df[column]).dropna()
    if x.empty:
        return {"subset": label, "column": column, "n": 0}
    q1 = x.quantile(0.25)
    q3 = x.quantile(0.75)
    iqr = q3 - q1
    lo = q1 - 3 * iqr
    hi = q3 + 3 * iqr
    return {
        "subset": label,
        "column": column,
        "n": int(x.size),
        "min": float(x.min()),
        "p01": float(x.quantile(0.01)),
        "p05": float(x.quantile(0.05)),
        "median": float(x.median()),
        "mean": float(x.mean()),
        "sd": float(x.std()),
        "cv_pct": float(x.std() / x.mean() * 100) if x.mean() else np.nan,
        "p95": float(x.quantile(0.95)),
        "p99": float(x.quantile(0.99)),
        "max": float(x.max()),
        "iqr_outlier_low": float(lo),
        "iqr_outlier_high": float(hi),
        "n_iqr_outliers_3x": int(((x < lo) | (x > hi)).sum()),
    }


def _acf_at_lag(values: pd.Series, lag: int) -> float:
    x = _as_num(values).dropna().to_numpy(dtype=float)
    if len(x) <= lag + 2:
        return np.nan
    x = x - np.nanmean(x)
    denom = np.dot(x, x)
    if denom == 0:
        return np.nan
    return float(np.dot(x[:-lag], x[lag:]) / denom)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw", default="data/source_archive/tarim_xrf_raw_merged_P1-032R.csv")
    parser.add_argument("--flagged", default="data/qc/xrf_qc_flagged.csv")
    parser.add_argument("--filtered", default="data/source_standardized/xrf_qc_filtered.csv")
    parser.add_argument("--out-dir", default="outputs/xrf_cleaning_review_P1-032/extra_diagnostics")
    parser.add_argument("--analysis-min-depth", type=float, default=6.45)
    parser.add_argument("--analysis-max-depth", type=float, default=125.0)
    parser.add_argument("--petm-min-depth", type=float, default=65.0)
    parser.add_argument("--petm-max-depth", type=float, default=78.0)
    args = parser.parse_args()

    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    raw = read_table(args.raw)
    flagged = read_table(args.flagged)
    filtered = read_table(args.filtered)

    for df in [raw, flagged, filtered]:
        df["Depth"] = _as_num(df["Depth"])
        df["core_id"] = df["filename"].map(_extract_core)

    analysis = filtered[filtered["Depth"].between(args.analysis_min_depth, args.analysis_max_depth)].copy()
    petm = filtered[filtered["Depth"].between(args.petm_min_depth, args.petm_max_depth)].copy()

    # Dead-time: book suggests correction only when variation is large enough to matter.
    dt_rows = []
    if "Dt" in raw.columns:
        for label, df in [
            ("raw_all", raw),
            ("qc_filtered_all", filtered),
            ("qc_filtered_analysis_6.45_125m", analysis),
            ("qc_filtered_petm_65_78m", petm),
        ]:
            dt_rows.append(_summary_numeric(df, "Dt", label))
        dt_summary = pd.DataFrame(dt_rows)
        dt_summary.to_csv(out_dir / "dead_time_summary.csv", index=False)

        corr_rows = []
        for label, df in [
            ("raw_all", raw),
            ("qc_filtered_analysis_6.45_125m", analysis),
            ("qc_filtered_petm_65_78m", petm),
        ]:
            cols = [c for c in ["Dt", "cps", "Ca", "Fe", "Ti", "K", "Rb", "Sr", "Mo inc", "Mo coh"] if c in df]
            corr = df[cols].apply(pd.to_numeric, errors="coerce").corr(numeric_only=True)
            for col in cols:
                if col != "Dt":
                    corr_rows.append({"subset": label, "variable": col, "pearson_r_with_Dt": corr.loc["Dt", col]})
        pd.DataFrame(corr_rows).to_csv(out_dir / "dead_time_correlations.csv", index=False)

    # Harmonics/high cps: Fe ka sum is a direct diagnostic for high flux pile-up.
    harmonic_rows = []
    if "Fe ka sum" in raw.columns:
        for label, df in [
            ("raw_all", raw),
            ("qc_filtered_analysis_6.45_125m", analysis),
            ("qc_filtered_petm_65_78m", petm),
        ]:
            x = df[["cps", "Fe ka sum", "Fe"]].apply(pd.to_numeric, errors="coerce")
            harmonic_rows.append(
                {
                    "subset": label,
                    "n": int(len(x.dropna())),
                    "corr_cps_FeKaSum": float(x["cps"].corr(x["Fe ka sum"])),
                    "corr_Fe_FeKaSum": float(x["Fe"].corr(x["Fe ka sum"])),
                    "FeKaSum_p95": float(x["Fe ka sum"].quantile(0.95)),
                    "FeKaSum_p99": float(x["Fe ka sum"].quantile(0.99)),
                    "FeKaSum_max": float(x["Fe ka sum"].max()),
                }
            )
        pd.DataFrame(harmonic_rows).to_csv(out_dir / "harmonic_FeKaSum_diagnostics.csv", index=False)

    # Ratio safety: zeros/non-positive denominators would create Inf/NaN log ratios.
    ratio_rows = []
    for ratio, (num, den) in PLANNED_RATIOS.items():
        if num not in filtered.columns or den not in filtered.columns:
            continue
        for label, df in [
            ("qc_filtered_all", filtered),
            ("qc_filtered_analysis_6.45_125m", analysis),
            ("qc_filtered_petm_65_78m", petm),
        ]:
            n = _as_num(df[num])
            d = _as_num(df[den])
            raw_ratio = n / d
            log_ratio = np.log10(raw_ratio.where((n > 0) & (d > 0)))
            ratio_rows.append(
                {
                    "ratio": ratio,
                    "subset": label,
                    "n_rows": int(len(df)),
                    "n_num_nonpositive": int((n <= 0).sum()),
                    "n_den_nonpositive": int((d <= 0).sum()),
                    "n_nonfinite_raw_ratio": int((~np.isfinite(raw_ratio)).sum()),
                    "n_nonfinite_log10_ratio": int((~np.isfinite(log_ratio)).sum()),
                }
            )
    pd.DataFrame(ratio_rows).to_csv(out_dir / "planned_ratio_safety.csv", index=False)

    # Element-level diagnostics: low counts/zeros and autocorrelation as a noisy-element screen.
    element_rows = []
    for element in [c for c in ELEMENTS if c in filtered.columns]:
        for label, df in [
            ("qc_filtered_analysis_6.45_125m", analysis),
            ("qc_filtered_petm_65_78m", petm),
        ]:
            x = _as_num(df[element])
            element_rows.append(
                {
                    "element": element,
                    "subset": label,
                    "n": int(x.notna().sum()),
                    "median": float(x.median()),
                    "p05": float(x.quantile(0.05)),
                    "p95": float(x.quantile(0.95)),
                    "n_zero": int((x == 0).sum()),
                    "zero_pct": float((x == 0).mean() * 100),
                    "acf_lag5": _acf_at_lag(x, 5),
                    "acf_lag10": _acf_at_lag(x, 10),
                }
            )
    element_diag = pd.DataFrame(element_rows)
    element_diag["suggest_role"] = np.where(
        (element_diag["subset"] == "qc_filtered_analysis_6.45_125m")
        & (element_diag["acf_lag5"] >= 0.8)
        & (element_diag["zero_pct"] <= 1),
        "candidate_main_or_PCA",
        "diagnostic_or_SI_only",
    )
    element_diag.to_csv(out_dir / "element_noise_and_zero_diagnostics.csv", index=False)

    # Depth spacing after filtering.
    spacing = filtered[["Depth", "filename", "core_id"]].sort_values("Depth").copy()
    spacing["depth_step_m"] = spacing["Depth"].diff()
    spacing_rows = [
        _summary_numeric(spacing.dropna(subset=["depth_step_m"]), "depth_step_m", "qc_filtered_all"),
        _summary_numeric(
            spacing[spacing["Depth"].between(args.analysis_min_depth, args.analysis_max_depth)].dropna(
                subset=["depth_step_m"]
            ),
            "depth_step_m",
            "qc_filtered_analysis_6.45_125m",
        ),
        _summary_numeric(
            spacing[spacing["Depth"].between(args.petm_min_depth, args.petm_max_depth)].dropna(
                subset=["depth_step_m"]
            ),
            "depth_step_m",
            "qc_filtered_petm_65_78m",
        ),
    ]
    pd.DataFrame(spacing_rows).to_csv(out_dir / "filtered_depth_spacing_summary.csv", index=False)

    # Compact plots for visual review.
    fig, axes = plt.subplots(2, 2, figsize=(11, 7))
    axes = axes.ravel()
    if "Dt" in filtered.columns:
        axes[0].scatter(filtered["Depth"], filtered["Dt"], s=2, alpha=0.35)
        axes[0].set_title("Dead time after QC")
        axes[0].set_xlabel("Depth (m)")
        axes[0].set_ylabel("Dt")
    if "Fe ka sum" in raw.columns:
        axes[1].scatter(raw["cps"], raw["Fe ka sum"], s=2, alpha=0.25)
        axes[1].set_title("High-cps harmonic diagnostic")
        axes[1].set_xlabel("cps")
        axes[1].set_ylabel("Fe ka sum")
    if not element_diag.empty:
        ed = element_diag[element_diag["subset"] == "qc_filtered_analysis_6.45_125m"].sort_values("acf_lag5")
        axes[2].bar(ed["element"], ed["acf_lag5"])
        axes[2].axhline(0.8, color="tab:red", ls="--", lw=1)
        axes[2].set_title("Element ACF lag 5 after QC")
        axes[2].tick_params(axis="x", rotation=45)
    if "Mo inc" in filtered.columns and "Mo coh" in filtered.columns:
        ratio = _as_num(filtered["Mo coh"]) / _as_num(filtered["Mo inc"])
        axes[3].scatter(filtered["Depth"], ratio, s=2, alpha=0.35)
        axes[3].set_title("Mo coh / Mo inc diagnostic")
        axes[3].set_xlabel("Depth (m)")
        axes[3].set_ylabel("Mo coh / Mo inc")
    fig.tight_layout()
    fig.savefig(out_dir / "fig_extra_qc_diagnostics.png", dpi=300, bbox_inches="tight")
    plt.close(fig)

    # Markdown decision report.
    dt_decision = "not_evaluated"
    if "Dt" in raw.columns:
        dt_analysis = pd.read_csv(out_dir / "dead_time_summary.csv")
        row = dt_analysis[dt_analysis["subset"] == "qc_filtered_analysis_6.45_125m"].iloc[0]
        dt_decision = "diagnostic_only" if row["cv_pct"] < 10 and row["n_iqr_outliers_3x"] < 50 else "consider_correction"

    ratio_safety = pd.read_csv(out_dir / "planned_ratio_safety.csv")
    ratio_problem_rows = int(
        ratio_safety[
            (ratio_safety["subset"] == "qc_filtered_analysis_6.45_125m")
            & (
                (ratio_safety["n_den_nonpositive"] > 0)
                | (ratio_safety["n_nonfinite_log10_ratio"] > 0)
            )
        ].shape[0]
    )
    main_candidates = element_diag[
        (element_diag["subset"] == "qc_filtered_analysis_6.45_125m")
        & (element_diag["suggest_role"] == "candidate_main_or_PCA")
    ]["element"].tolist()
    si_only = element_diag[
        (element_diag["subset"] == "qc_filtered_analysis_6.45_125m")
        & (element_diag["suggest_role"] == "diagnostic_or_SI_only")
    ]["element"].tolist()

    report = f"""# Extra XRF Cleaning Diagnostics

- Input raw: `{args.raw}`
- Flagged QC table: `{args.flagged}`
- Filtered QC table: `{args.filtered}`

## Decisions

- Dead time (`Dt`): `{dt_decision}`.
- Planned log-ratio zero/Inf risk in 6.45-125 m: {ratio_problem_rows} problematic ratio definitions.
- Candidate elements for main/PCA by lag-5 ACF >= 0.8 and <=1% zeros: {', '.join(main_candidates)}
- Diagnostic/SI-only candidates by the same screen: {', '.join(si_only)}

## Outputs

- `dead_time_summary.csv`
- `dead_time_correlations.csv`
- `harmonic_FeKaSum_diagnostics.csv`
- `planned_ratio_safety.csv`
- `element_noise_and_zero_diagnostics.csv`
- `filtered_depth_spacing_summary.csv`
- `fig_extra_qc_diagnostics.png`
"""
    (out_dir / "extra_cleaning_diagnostics.md").write_text(report, encoding="utf-8")
    print(report)


if __name__ == "__main__":
    main()
