#!/usr/bin/env python3
"""Standardize Qimugen carbonate isotope and sample-depth workbooks.

The supplied xlsx files are small but slow to load through the normal Excel
engines on this machine, so this script reads their XML contents directly.
"""

from __future__ import annotations

import argparse
import csv
import math
import re
import subprocess
from pathlib import Path
from typing import Any
from xml.etree import ElementTree as ET
from zipfile import ZipFile


NS = {
    "a": "http://schemas.openxmlformats.org/spreadsheetml/2006/main",
    "r": "http://schemas.openxmlformats.org/officeDocument/2006/relationships",
    "rel": "http://schemas.openxmlformats.org/package/2006/relationships",
}


def _cell_ref_to_col_row(ref: str) -> tuple[int | None, int | None]:
    match = re.match(r"([A-Z]+)(\d+)", ref)
    if not match:
        return None, None
    col = 0
    for char in match.group(1):
        col = col * 26 + ord(char) - 64
    return col, int(match.group(2))


def _read_shared_strings(zf: ZipFile) -> list[str]:
    if "xl/sharedStrings.xml" not in zf.namelist():
        return []
    root = ET.fromstring(zf.read("xl/sharedStrings.xml"))
    values: list[str] = []
    for si in root.findall("a:si", NS):
        values.append("".join(t.text or "" for t in si.findall(".//a:t", NS)))
    return values


def _sheet_paths(zf: ZipFile) -> dict[str, str]:
    workbook = ET.fromstring(zf.read("xl/workbook.xml"))
    rels = ET.fromstring(zf.read("xl/_rels/workbook.xml.rels"))
    rid_to_target = {rel.attrib["Id"]: rel.attrib["Target"] for rel in rels.findall("rel:Relationship", NS)}
    sheets: dict[str, str] = {}
    for sheet in workbook.findall(".//a:sheet", NS):
        rid = sheet.attrib["{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id"]
        target = rid_to_target[rid]
        sheets[sheet.attrib["name"]] = "xl/" + target if not target.startswith("xl/") else target
    return sheets


def _cell_value(cell: ET.Element, shared_strings: list[str]) -> Any:
    cell_type = cell.attrib.get("t")
    if cell_type == "s":
        v = cell.find("a:v", NS)
        if v is None or v.text is None:
            return None
        return shared_strings[int(v.text)]
    if cell_type == "inlineStr":
        return "".join(t.text or "" for t in cell.findall(".//a:t", NS))
    v = cell.find("a:v", NS)
    if v is None or v.text is None:
        return None
    text = v.text
    try:
        number = float(text)
        return int(number) if number.is_integer() else number
    except ValueError:
        return text


def read_xlsx_sheet(path: Path, sheet_name: str) -> list[list[Any]]:
    with ZipFile(path) as zf:
        shared_strings = _read_shared_strings(zf)
        sheets = _sheet_paths(zf)
        if sheet_name not in sheets:
            raise KeyError(f"{sheet_name!r} not found in {path}")
        root = ET.fromstring(zf.read(sheets[sheet_name]))
        rows: list[list[Any]] = []
        max_col = 0
        sparse_rows: list[dict[int, Any]] = []
        for row in root.findall(".//a:sheetData/a:row", NS):
            values: dict[int, Any] = {}
            for cell in row.findall("a:c", NS):
                col, _ = _cell_ref_to_col_row(cell.attrib.get("r", ""))
                if col is None:
                    continue
                max_col = max(max_col, col)
                values[col] = _cell_value(cell, shared_strings)
            sparse_rows.append(values)
        for values in sparse_rows:
            rows.append([values.get(col) for col in range(1, max_col + 1)])
        return rows


def _to_float(value: Any) -> float | None:
    if value is None or value == "":
        return None
    if isinstance(value, (int, float)):
        if math.isfinite(float(value)):
            return float(value)
        return None
    text = str(value).strip().replace("m", "")
    if not text:
        return None
    try:
        return float(text)
    except ValueError:
        return None


def _sample_number(sample_id: Any) -> int | None:
    match = re.search(r"P1-0*(\d+)$", str(sample_id).strip())
    return int(match.group(1)) if match else None


def _write_csv(path: Path, rows: list[dict[str, Any]], fieldnames: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def standardize(
    isotope_path: Path,
    sample_depth_path: Path,
    qmg_isotope_path: Path | None,
    out_dir: Path,
) -> None:
    out_dir.mkdir(parents=True, exist_ok=True)

    iso_rows = read_xlsx_sheet(isotope_path, "Sheet1")
    iso_header = [str(x).strip() if x is not None else "" for x in iso_rows[0]]
    iso_records: list[dict[str, Any]] = []
    for row in iso_rows[1:]:
        rec = dict(zip(iso_header, row, strict=False))
        if rec.get("sample_ID") is None:
            continue
        iso_records.append(
            {
                "sample_ID": rec.get("sample_ID"),
                "sample_number": _sample_number(rec.get("sample_ID")),
                "Depth_sample": _to_float(rec.get("depth_m")),
                "d13C": _to_float(rec.get("delt C")),
                "d18O": _to_float(rec.get("delt O")),
                "source_file": isotope_path.name,
            }
        )

    _write_csv(
        out_dir / "carbon_isotope_standardized.csv",
        iso_records,
        ["sample_ID", "sample_number", "Depth_sample", "d13C", "d18O", "source_file"],
    )

    depth_rows = read_xlsx_sheet(sample_depth_path, "Sheet1")
    depth_header = [str(x).strip() if x is not None else "" for x in depth_rows[0]]
    sample_records: list[dict[str, Any]] = []
    for row in depth_rows[1:]:
        rec = dict(zip(depth_header, row, strict=False))
        sample_id = rec.get("Sample No.")
        if sample_id is None:
            continue
        sample_records.append(
            {
                "sample_ID": sample_id,
                "sample_number": _sample_number(sample_id),
                "round_trip": _to_float(rec.get("Round trips")),
                "footage_depth_m": _to_float(rec.get("Footage Depth")),
                "Depth_sample": _to_float(rec.get("Sample Depth")),
                "paleomag_batch": rec.get("古地磁实验批次"),
                "rockmag_note": rec.get("岩石磁学"),
                "source_file": sample_depth_path.name,
            }
        )
    _write_csv(
        out_dir / "sample_depth_standardized.csv",
        sample_records,
        [
            "sample_ID",
            "sample_number",
            "round_trip",
            "footage_depth_m",
            "Depth_sample",
            "paleomag_batch",
            "rockmag_note",
            "source_file",
        ],
    )

    core_rows = read_xlsx_sheet(sample_depth_path, "Sheet2")
    core_records: list[dict[str, Any]] = []
    for row in core_rows[1:]:
        if len(row) < 5 or row[1] is None:
            continue
        round_trip = int(row[1])
        bottom = _to_float(row[2])
        footage = _to_float(row[3])
        core_len = _to_float(row[4])
        top = bottom - footage if bottom is not None and footage is not None else None
        core_records.append(
            {
                "core_id": f"P1-{round_trip:03d}",
                "round_trip": round_trip,
                "footage_top_m": top,
                "footage_bottom_m": bottom,
                "footage_length_m": footage,
                "core_length_m": core_len,
                "L_mm": core_len * 1000 if core_len is not None else None,
                "source_file": sample_depth_path.name,
            }
        )
    _write_csv(
        out_dir / "core_run_parameters_standardized.csv",
        core_records,
        [
            "core_id",
            "round_trip",
            "footage_top_m",
            "footage_bottom_m",
            "footage_length_m",
            "core_length_m",
            "L_mm",
            "source_file",
        ],
    )

    weight_rows = read_xlsx_sheet(sample_depth_path, "Sheet3")
    weight_header = [str(x).strip() if x is not None else "" for x in weight_rows[0]]
    weight_records: list[dict[str, Any]] = []
    for row in weight_rows[1:]:
        rec = dict(zip(weight_header, row, strict=False))
        sample_id = rec.get("Sample No.")
        if sample_id is None:
            continue
        weight_records.append(
            {
                "sample_ID": sample_id,
                "sample_number": _sample_number(sample_id),
                "Depth_sample": _to_float(rec.get("Sample Depth (m)")),
                "weight_g": _to_float(rec.get("Weight(g)")),
                "source_file": sample_depth_path.name,
            }
        )
    _write_csv(
        out_dir / "sample_weight_standardized.csv",
        weight_records,
        ["sample_ID", "sample_number", "Depth_sample", "weight_g", "source_file"],
    )

    depth_by_num = {row["sample_number"]: row["Depth_sample"] for row in sample_records}
    depth_check: list[dict[str, Any]] = []
    for row in iso_records:
        number = row["sample_number"]
        sample_depth = depth_by_num.get(number)
        diff = row["Depth_sample"] - sample_depth if sample_depth is not None and row["Depth_sample"] is not None else None
        depth_check.append(
            {
                "isotope_sample_ID": row["sample_ID"],
                "sample_number": number,
                "isotope_depth_m": row["Depth_sample"],
                "sample_depth_table_m": sample_depth,
                "depth_difference_m": diff,
            }
        )
    _write_csv(
        out_dir / "isotope_vs_sample_depth_check.csv",
        depth_check,
        [
            "isotope_sample_ID",
            "sample_number",
            "isotope_depth_m",
            "sample_depth_table_m",
            "depth_difference_m",
        ],
    )

    analysis_rows = [row for row in iso_records if row["Depth_sample"] is not None and 6.45 <= row["Depth_sample"] <= 125]
    petm_rows = [row for row in iso_records if row["Depth_sample"] is not None and 65 <= row["Depth_sample"] <= 78]
    transition_rows = [row for row in iso_records if row["Depth_sample"] is not None and 71 <= row["Depth_sample"] <= 73]
    d13_values = [row["d13C"] for row in iso_records if row["d13C"] is not None]
    petm_d13 = [row["d13C"] for row in petm_rows if row["d13C"] is not None]
    min_petm = min(petm_rows, key=lambda row: row["d13C"]) if petm_rows and petm_d13 else None

    qmg_status = "not provided"
    if qmg_isotope_path is not None:
        qmg_status = "downloaded/readable" if not _is_dataless(qmg_isotope_path) else "dataless cloud placeholder"

    max_depth_diff = max(
        (abs(row["depth_difference_m"]) for row in depth_check if row["depth_difference_m"] is not None),
        default=0,
    )
    report = f"""# Carbon Isotope Intake

## Files

- Carbon isotope: `{isotope_path}`
- Sample depth/core parameters: `{sample_depth_path}`
- Additional QMG isotope workbook status: `{qmg_status}`{f' ({qmg_isotope_path})' if qmg_isotope_path else ''}

## Standardized Outputs

- `carbon_isotope_standardized.csv`
- `sample_depth_standardized.csv`
- `core_run_parameters_standardized.csv`
- `sample_weight_standardized.csv`
- `isotope_vs_sample_depth_check.csv`

## Counts

- Carbon isotope rows: {len(iso_records)}
- Sample depth rows: {len(sample_records)}
- Core parameter rows: {len(core_records)}
- Analysis interval isotope rows, 6.45-125 m: {len(analysis_rows)}
- PETM interval isotope rows, 65-78 m: {len(petm_rows)}
- 71-73 m isotope rows: {len(transition_rows)}

## Checks

- Maximum absolute depth difference between isotope table and sample-depth table: {max_depth_diff:g} m
- d13C whole-table range: {min(d13_values):.3f} to {max(d13_values):.3f}
"""
    if min_petm is not None:
        report += (
            f"- Most negative d13C in PETM interval: {min_petm['d13C']:.3f} "
            f"at {min_petm['Depth_sample']:.3f} m ({min_petm['sample_ID']})\n"
        )
    (out_dir / "carbon_isotope_intake_report.md").write_text(report, encoding="utf-8")
    print(report)


def _is_dataless(path: Path) -> bool:
    if not path.exists():
        return False
    result = subprocess.run(["/bin/ls", "-lO", str(path)], capture_output=True, text=True, check=False)
    return "dataless" in result.stdout


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--isotope",
        type=Path,
        default=Path("data/raw/Carbonate carbon isotope.xlsx"),
    )
    parser.add_argument(
        "--sample-depth",
        type=Path,
        default=Path("data/raw/PETM_P1_SampleDepth.xlsx"),
    )
    parser.add_argument(
        "--qmg-isotope",
        type=Path,
        default=Path("data/raw/QMG碳同位素.xlsx"),
    )
    parser.add_argument(
        "--out-dir",
        type=Path,
        default=Path("outputs/carbon_isotope_intake"),
    )
    args = parser.parse_args()
    standardize(args.isotope, args.sample_depth, args.qmg_isotope, args.out_dir)


if __name__ == "__main__":
    main()
