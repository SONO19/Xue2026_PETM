#!/usr/bin/env python3
from __future__ import annotations

import csv
import shutil
from collections import defaultdict
from datetime import datetime
from pathlib import Path


ROOT = Path.cwd()
MANIFEST = ROOT / "paper1_submission_data_manifest_2026-05-15.csv"
OUT_DIR = ROOT / "paper1_submission_data_2026-05-15"

EXTRA_REPORTS = [
    "paper1_data_inventory_2026-05-15.md",
    "data/workflow/02_proxy/proxy_master_and_fig2_report.md",
    "outputs/paper1_workflow/06_changepoint_cluster/core_proxy_changepoint_cluster_report.md",
    "outputs/paper1_workflow/04_rqa/rqa_ews_core_proxy_report.md",
    "outputs/paper1_workflow/05_ews/ews_window_sensitivity_report_no_matrices.md",
    "outputs/paper1_workflow/10_persistence_bootstrap_narrow/persistence_summary.md",
    "data/workflow/10_delta_z/delta_z_summary.md",
    "data/workflow/10_delta_z/README_delta_z_caveats.txt",
    "outputs/paper1_workflow/12_r_tipping_evidence_upgrade/r_tipping_evidence_upgrade_report.md",
    "outputs/xrf_cleaning_review_P1-032/xrf_qc_summary.md",
    "outputs/ms_scan_processing_review/ms_scan_processing_review.md",
    "outputs/carbon_isotope_intake/carbon_isotope_intake_report.md",
    "outputs/ams_organic_intake/ams_organic_intake_report.md",
]


def read_manifest() -> list[dict[str, str]]:
    if not MANIFEST.exists():
        raise FileNotFoundError(MANIFEST)
    with MANIFEST.open(newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def unique_destination(dest_dir: Path, source: Path, seen: dict[Path, int]) -> Path:
    candidate = dest_dir / source.name
    if candidate not in seen:
        seen[candidate] = 1
        return candidate
    seen[candidate] += 1
    stem = source.stem
    suffix = source.suffix
    return dest_dir / f"{stem}_{seen[candidate]}{suffix}"


def copy_file(source_rel: str, dest_group: str, seen: dict[Path, int]) -> dict[str, str]:
    source = ROOT / source_rel
    if not source.exists():
        raise FileNotFoundError(source_rel)
    dest_dir = OUT_DIR / dest_group
    dest_dir.mkdir(parents=True, exist_ok=True)
    dest = unique_destination(dest_dir, source, seen)
    shutil.copy2(source, dest)
    return {
        "source_path": source_rel,
        "package_path": str(dest.relative_to(OUT_DIR)),
        "bytes": str(dest.stat().st_size),
    }


def csv_shape_and_columns(path: Path) -> tuple[int | None, list[str]]:
    if path.suffix.lower() not in {".csv", ".txt", ".tab"}:
        return None, []
    try:
        with path.open(newline="", encoding="utf-8-sig", errors="replace") as f:
            sample = f.read(4096)
            f.seek(0)
            if "\t" in sample and sample.count("\t") > sample.count(","):
                dialect = csv.excel_tab
            else:
                dialect = csv.excel
            reader = csv.reader(f, dialect)
            header = next(reader, [])
            n = sum(1 for _ in reader)
        return n, header
    except Exception:
        return None, []


def write_csv(path: Path, rows: list[dict[str, str]], fieldnames: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def write_readme(copied_rows: list[dict[str, str]]) -> None:
    by_group: dict[str, int] = defaultdict(int)
    for row in copied_rows:
        by_group[row["package_path"].split("/", 1)[0]] += 1

    lines = [
        "# Paper1 submission data package",
        "",
        f"Generated: {datetime.now().isoformat(timespec='seconds')}",
        "",
        "This directory is a copied, non-destructive working data package for the Paper1 Nature Geoscience draft.",
        "The original analysis outputs remain in the project `outputs/` directory.",
        "",
        "## Folder summary",
        "",
    ]
    for group in sorted(by_group):
        lines.append(f"- `{group}/`: {by_group[group]} file(s)")
    lines.extend(
        [
            "",
            "## Recommended main analysis entry points",
            "",
            "- `derived_proxy_tables/analysis_proxy_core_5cm.csv`: central 5-cm proxy table used for PCA, changepoint, RQA/EWS and persistence analyses.",
            "- `derived_proxy_tables/petm_cie_stages_from_carbonate_d13c.csv`: PETM stage boundaries used in staged summaries.",
            "- `main_result_tables/forced_response_residual_summary.csv`: key forced-response residual result for rate-induced tipping-point behaviour.",
            "- `main_result_tables/forced_response_path_dependence.csv`: persistence of same-direction tracking residuals.",
            "- `main_result_tables/persistence_summary.csv`: conservative post-CIE persistence test.",
            "",
            "## Data dictionary",
            "",
            "- `data_dictionary/package_file_inventory.csv`: copied files, original paths and sizes.",
            "- `data_dictionary/csv_column_inventory.csv`: row counts and column lists for copied CSV/TXT/TAB files.",
            "",
            "## Scope",
            "",
            "This package intentionally excludes demo data, presentation build products, citation-review material and temporary manual-preview folders.",
            "Large raw/cleaned source data are retained under `archive_only/` or `source_standardized/`; concise analysis tables are under `derived_proxy_tables/`, `main_result_tables/` and `supplementary_result_tables/`.",
            "",
        ]
    )
    (OUT_DIR / "README.md").write_text("\n".join(lines), encoding="utf-8")


def main() -> None:
    rows = read_manifest()
    if OUT_DIR.exists():
        shutil.rmtree(OUT_DIR)
    OUT_DIR.mkdir(parents=True)

    copied: list[dict[str, str]] = []
    seen: dict[Path, int] = {}

    for row in rows:
        dest_group = row["package_destination"].strip()
        if dest_group == "exclude" or row["priority"] == "exclude":
            continue
        copied_row = copy_file(row["path"], dest_group, seen)
        copied_row.update(
            {
                "group": row["group"],
                "priority": row["priority"],
                "use_in_paper": row["use_in_paper"],
                "notes": row["notes"],
            }
        )
        copied.append(copied_row)

    for report in EXTRA_REPORTS:
        source = ROOT / report
        if source.exists():
            copied_row = copy_file(report, "reports", seen)
            copied_row.update(
                {
                    "group": "report",
                    "priority": "keep",
                    "use_in_paper": "audit report",
                    "notes": "supporting workflow report",
                }
            )
            copied.append(copied_row)

    write_csv(
        OUT_DIR / "data_dictionary" / "package_file_inventory.csv",
        copied,
        ["group", "priority", "source_path", "package_path", "bytes", "use_in_paper", "notes"],
    )

    column_rows: list[dict[str, str]] = []
    for row in copied:
        package_path = OUT_DIR / row["package_path"]
        n_rows, cols = csv_shape_and_columns(package_path)
        if n_rows is None and not cols:
            continue
        column_rows.append(
            {
                "package_path": row["package_path"],
                "source_path": row["source_path"],
                "n_data_rows": "" if n_rows is None else str(n_rows),
                "n_columns": str(len(cols)),
                "columns": "; ".join(cols),
            }
        )
    write_csv(
        OUT_DIR / "data_dictionary" / "csv_column_inventory.csv",
        column_rows,
        ["package_path", "source_path", "n_data_rows", "n_columns", "columns"],
    )

    shutil.copy2(MANIFEST, OUT_DIR / "manifest_source.csv")
    write_readme(copied)
    print(f"Wrote {len(copied)} files to {OUT_DIR}")


if __name__ == "__main__":
    main()
