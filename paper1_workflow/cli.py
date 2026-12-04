from __future__ import annotations

import argparse
import json
import os
from pathlib import Path

import numpy as np

_mpl_cache = Path.cwd() / ".cache" / "matplotlib"
_mpl_cache.mkdir(parents=True, exist_ok=True)
_xdg_cache = Path.cwd() / ".cache" / "xdg"
_xdg_cache.mkdir(parents=True, exist_ok=True)
os.environ.setdefault("MPLCONFIGDIR", str(_mpl_cache))
os.environ.setdefault("XDG_CACHE_HOME", str(_xdg_cache))

from .alignment import (
    compute_path_a_geometric_offsets,
    run_path_b_dtw_alignment,
    write_alignment_outputs,
)
from .changepoint_cluster import (
    correlation_matrix_persistence,
    ordered_segmentation,
    run_changepoints,
    write_changepoint_outputs,
)
from .config import ensure_output_dirs, load_config
from .ews import run_ews, write_ews_outputs
from .figures import fig2_money_proxy, fig3_pca_corr, fig4_nonlinear
from .io import load_input, write_csv
from .pca_analysis import run_pca, write_pca_outputs
from .proxy import build_proxy_table, write_proxy_outputs
from .qc import apply_xrf_qc, check_depth_monotonicity, write_qc_outputs
from .report import write_master_summary
from .rqa import run_rqa, summarize_rqa_near_transition, write_rqa_outputs


def _resolve_input_paths(config) -> None:
    base = config.path.parent
    for spec in config.raw.get("inputs", {}).values():
        path = spec.get("path")
        if path:
            p = Path(path).expanduser()
            if not p.is_absolute():
                spec["path"] = str((base / p).resolve())


def run(config_path: str | Path) -> None:
    config = load_config(config_path)
    _resolve_input_paths(config)
    dirs = ensure_output_dirs(config)
    rng = np.random.default_rng(config.random_seed)

    manifest = {"config": str(config.path), "outputs": {k: str(v) for k, v in dirs.items()}}
    (dirs["logs"] / "run_manifest.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")

    xrf_spec = config.input_spec("xrf_scan")
    xrf = load_input(xrf_spec)
    if xrf is None:
        raise ValueError("xrf_scan is required.")
    xrf_qc = apply_xrf_qc(
        xrf,
        xrf_spec["columns"],
        config.section("xrf")["qc"],
        config.petm_interval,
        config.section("intervals", {}).get("bad_zones", []),
    )
    write_qc_outputs(xrf_qc, dirs["qc"], xrf_spec["columns"], config.petm_interval)

    scan_ms_spec = config.input_spec("scan_ms")
    disc_ms_spec = config.input_spec("discrete_ms")
    carbon_spec = config.input_spec("carbon_isotope")
    scan_ms = load_input(scan_ms_spec)
    disc_ms = load_input(disc_ms_spec)
    carbon = load_input(carbon_spec)

    depth_checks = [
        xrf_qc.monotonic_summary,
        check_depth_monotonicity(scan_ms, scan_ms_spec["columns"]["depth"], "scan_ms"),
        check_depth_monotonicity(disc_ms, disc_ms_spec["columns"]["depth"], "discrete_ms"),
        check_depth_monotonicity(carbon, carbon_spec["columns"]["depth"], "carbon_isotope"),
    ]
    write_csv(__import__("pandas").concat(depth_checks, ignore_index=True), dirs["qc"] / "all_depth_monotonicity_summary.csv")

    path_a = None
    core_spec = config.input_spec("core_params")
    core_params = load_input(core_spec)
    if core_params is not None:
        path_a = compute_path_a_geometric_offsets(
            core_params,
            disc_ms[disc_ms_spec["columns"]["depth"]],
            core_spec["columns"],
            config.section("alignment")["path_a"],
            config.petm_interval,
            config.transition_depth,
        )

    path_b = run_path_b_dtw_alignment(
        scan_ms,
        disc_ms,
        scan_ms_spec["columns"],
        disc_ms_spec["columns"],
        config.section("alignment")["path_b"],
        config.petm_interval,
        config.transition_depth,
    )
    write_alignment_outputs(dirs["alignment"], path_a, path_b)

    proxy = build_proxy_table(
        xrf_qc.filtered,
        xrf_spec["columns"],
        config.section("xrf"),
        scan_ms,
        scan_ms_spec["columns"],
        carbon,
        carbon_spec["columns"],
        path_b.delta_by_depth,
    )
    write_proxy_outputs(proxy, dirs["proxy"])

    pca = run_pca(proxy, config.section("pca"), config.section("xrf"))
    write_pca_outputs(pca, dirs["pca"])
    proxy = pca.proxy_with_scores
    write_csv(proxy, dirs["proxy"] / "proxy_table_scan_depth_with_pca.csv")

    rqa = run_rqa(proxy, config.section("rqa"))
    rqa_summary = summarize_rqa_near_transition(rqa, config.transition_depth)
    write_rqa_outputs(rqa, rqa_summary, dirs["rqa"])

    pre_transition = tuple(config.raw["intervals"]["pre_transition"])
    ews_curves, ews_summary = run_ews(proxy, config.section("ews"), pre_transition, rng)
    write_ews_outputs(ews_curves, ews_summary, dirs["ews"])

    changepoints = run_changepoints(proxy, config.section("changepoint_cluster"))
    cluster_models, cluster_assignments = ordered_segmentation(proxy, config.section("changepoint_cluster"))
    segments = {
        "pre_petm": (60, 65),
        "petm_core": tuple(config.petm_interval),
        "post_recovery": (78, 90),
    }
    corr_matrices, mantel_tests = correlation_matrix_persistence(
        proxy,
        [p for p in config.section("changepoint_cluster").get("proxies", []) if p in proxy.columns],
        segments,
        permutations=999,
        rng=rng,
    )
    write_changepoint_outputs(
        changepoints,
        cluster_models,
        cluster_assignments,
        corr_matrices,
        mantel_tests,
        dirs["changepoint"],
    )

    fig2_money_proxy(proxy, config.petm_interval, config.transition_depth, dirs["figures"], config.section("figures"))
    fig3_pca_corr(proxy, pca.loadings, config.petm_interval, config.transition_depth, dirs["figures"], config.section("figures"))
    fig4_nonlinear(
        proxy,
        rqa,
        ews_curves,
        changepoints,
        cluster_assignments,
        config.petm_interval,
        config.transition_depth,
        dirs["figures"],
        config.section("figures"),
    )
    write_master_summary(dirs["root"], pca.robustness, path_b.stats, rqa_summary, ews_summary, changepoints)


def main() -> None:
    parser = argparse.ArgumentParser(description="Run the Paper 1 Qimugen PETM workflow.")
    parser.add_argument("--config", required=True, help="Path to workflow YAML config.")
    args = parser.parse_args()
    run(args.config)


if __name__ == "__main__":
    main()
