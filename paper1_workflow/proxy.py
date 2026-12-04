from __future__ import annotations

from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from .io import write_csv
from .utils import safe_log10_ratio


def build_proxy_table(
    xrf_filtered: pd.DataFrame,
    xrf_columns: dict[str, str],
    xrf_settings: dict[str, Any],
    scan_ms: pd.DataFrame | None,
    scan_ms_cols: dict[str, str] | None,
    carbon: pd.DataFrame | None,
    carbon_cols: dict[str, str] | None,
    delta_by_depth: pd.DataFrame | None,
) -> pd.DataFrame:
    depth_col = xrf_columns["depth"]
    proxy = pd.DataFrame({"Depth": pd.to_numeric(xrf_filtered[depth_col], errors="coerce")})

    elements = list(dict.fromkeys(xrf_settings.get("elements", [])))
    for elem in elements:
        if elem in xrf_filtered.columns:
            proxy[elem] = pd.to_numeric(xrf_filtered[elem], errors="coerce")

    for name, pair in xrf_settings.get("main_ratios", {}).items():
        numerator, denominator = pair
        if numerator not in xrf_filtered.columns or denominator not in xrf_filtered.columns:
            continue
        proxy[name] = safe_log10_ratio(xrf_filtered[numerator], xrf_filtered[denominator])

    if scan_ms is not None and scan_ms_cols is not None:
        z_scan = pd.to_numeric(scan_ms[scan_ms_cols["depth"]], errors="coerce").to_numpy()
        ms = pd.to_numeric(scan_ms[scan_ms_cols["value"]], errors="coerce").to_numpy()
        order = np.argsort(z_scan)
        z_scan, ms = z_scan[order], ms[order]
        proxy["MS_scan"] = np.interp(proxy["Depth"], z_scan, ms, left=np.nan, right=np.nan)

    if carbon is not None and carbon_cols is not None:
        z_sample = pd.to_numeric(carbon[carbon_cols["depth"]], errors="coerce").to_numpy()
        d13c = pd.to_numeric(carbon[carbon_cols["d13c"]], errors="coerce").to_numpy()
        if delta_by_depth is not None and not delta_by_depth.empty:
            delta_z = np.interp(
                z_sample,
                delta_by_depth["z_disc_m"].to_numpy(),
                delta_by_depth["delta_m"].to_numpy(),
                left=np.nan,
                right=np.nan,
            )
            z_aligned = z_sample + delta_z
        else:
            z_aligned = z_sample
        ok = np.isfinite(z_aligned) & np.isfinite(d13c)
        if ok.any():
            order = np.argsort(z_aligned[ok])
            proxy["d13C_aligned"] = np.interp(
                proxy["Depth"],
                z_aligned[ok][order],
                d13c[ok][order],
                left=np.nan,
                right=np.nan,
            )
        carbon_aligned = carbon.copy()
        carbon_aligned["Depth_scan_aligned"] = z_aligned
        if "sample_id" in carbon_cols and carbon_cols["sample_id"] in carbon_aligned.columns:
            carbon_aligned = carbon_aligned.rename(columns={carbon_cols["sample_id"]: "sample_id"})
        proxy.attrs["carbon_aligned"] = carbon_aligned

    proxy = proxy.sort_values("Depth").dropna(subset=["Depth"]).reset_index(drop=True)
    return proxy


def write_proxy_outputs(proxy: pd.DataFrame, out_dir: Path) -> None:
    carbon_aligned = proxy.attrs.get("carbon_aligned")
    write_csv(proxy, out_dir / "proxy_table_scan_depth.csv")
    if carbon_aligned is not None:
        write_csv(carbon_aligned, out_dir / "carbon_isotope_dtw_aligned.csv")
