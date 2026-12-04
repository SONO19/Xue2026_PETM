#!/usr/bin/env python3
"""将塔里木各岩心的 XRF Excel 工作簿合并为一张统一的 RAW 表。

各岩心文件的 A 列已包含深度换算。P1-032R 仅作为备选复核模式使用，
默认合并流程使用 P1-032.xlsx 并忽略 P1-032R.xlsx。
"""

from __future__ import annotations

import argparse
import json
import math
import re
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import openpyxl
import numpy as np
import pandas as pd


# ============================================================
# 合并后输出表的规范列顺序
# ============================================================
CANONICAL_COLUMNS = [
    "Depth",              # 深度 (m)
    "filename",           # 原始 XRF 数据文件名 (.spe)
    "position (mm)",      # 扫描位置 (mm)
    "sample surface",     # 样品表面编号
    "validity",           # 数据有效性标记
    "E-gain",             # 能量增益校准参数
    "E-offset",           # 能量偏移校准参数
    "F-slope",            # F 峰斜率校准参数
    "F-offset",           # F 峰偏移校准参数
    "cps",                # 计数率 (counts per second)
    "MSE",                # 均方误差 (Mean Squared Error)
    "Al",                 # 铝 (Aluminum)
    "Si",                 # 硅 (Silicon)
    "S",                  # 硫 (Sulfur)
    "Cl",                 # 氯 (Chlorine)
    "Ar",                 # 氩 (Argon) — 空气校正峰
    "K",                  # 钾 (Potassium)
    "Ca",                 # 钙 (Calcium)
    "Ti",                 # 钛 (Titanium)
    "V",                  # 钒 (Vanadium)
    "Cr",                 # 铬 (Chromium)
    "Mn",                 # 锰 (Manganese)
    "Fe",                 # 铁 (Iron)
    "Ni",                 # 镍 (Nickel)
    "Cu",                 # 铜 (Copper)
    "Zn",                 # 锌 (Zinc)
    "Rb",                 # 铷 (Rubidium)
    "Sr",                 # 锶 (Strontium)
    "Y",                  # 钇 (Yttrium)
    "Zr",                 # 锆 (Zirconium)
    "Ba",                 # 钡 (Barium)
    "Fe ka sum",          # Fe Kα 峰面积汇总
    "W La",               # 钨 Lα 峰
    "W Lb1",              # 钨 Lβ1 峰
    "W Lb2",              # 钨 Lβ2 峰
    "W La inel",          # 钨 Lα 非弹性散射
    "W Lb1 inel",         # 钨 Lβ1 非弹性散射
    "W Lb2 inel",         # 钨 Lβ2 非弹性散射
    "Mo inc",             # 钼 相干散射峰
    "Mo coh",             # 钼 非相干散射峰
    "Dt",                 # 死时间校正 (Dead time)
]


@dataclass(frozen=True)
class Layout:
    """描述单个工作表中数据的布局。

    Attributes:
        header_row:      表头所在行号（1-indexed），无表头时为 None
        data_start_row:  数据起始行号
        depth_col:       深度列号（1-indexed），某些文件无深度列时为 None
        filename_col:    filename 列号
        first_value_col: 第一个数据列号（对应 CANONICAL_COLUMNS 首列）
    """
    header_row: int | None
    data_start_row: int
    depth_col: int | None
    filename_col: int
    first_value_col: int


def is_xrf_filename(value: Any) -> bool:
    """判断单元格值是否为 XRF 数据文件名。

    匹配规则：字符串以 .spe 结尾（不区分大小写），或路径中包含 "\\xrf data\\"。
    """
    return isinstance(value, str) and (
        value.lower().endswith(".spe") or "\\xrf data\\" in value.lower()
    )


def core_number(path: Path) -> int:
    """从文件名 P1-XXX.xlsx 中提取岩心编号 XXX 用于排序。"""
    match = re.match(r"P1-(\d+)", path.stem)
    if not match:
        raise ValueError(f"Cannot parse core number from {path.name}")
    return int(match.group(1))


def segment_from_filename(filename: str) -> str | None:
    """从 XRF 文件名（含路径）中提取岩心分段标识。

    例如：
      - "P1-032A_3MM_15S_001.SPE" → "P1-032A_3MM_15S"
      - "...\\P1-032A\\xrf data\\..." → "P1-032A"

    Returns:
        分段标识字符串，无法识别时返回 None。
    """
    parts = re.split(r"[\\/]+", filename)
    # 优先匹配 "3MM … 15S" 格式的目录名
    for part in parts:
        if "3MM" in part.upper() and part.upper().endswith("15S"):
            return part
    # 其次取 "xrf data" 目录的上一级作为分段标识
    for index, part in enumerate(parts):
        if part.lower() == "xrf data" and index > 0:
            return parts[index - 1]
    return None


def detect_layout(ws: openpyxl.worksheet.worksheet.Worksheet) -> Layout:
    """自动检测工作表的数据布局。

    检测策略（按优先级）：
      1. 在前 10 行中查找包含 "filename" 的行 → 有表头的标准布局
      2. 在前 10 行中，检查第 1 列或第 2 列是否为 XRF 文件名 → 无表头布局

    Raises:
        ValueError: 无法识别数据布局
    """
    max_row = ws.max_row or 0
    max_col = ws.max_column or 0

    # --- 策略 1：查找含 "filename" 表头的行 ---
    for row_index in range(1, min(max_row, 10) + 1):
        values = [ws.cell(row_index, col_index).value for col_index in range(1, max_col + 1)]
        lowered = [str(value).strip().lower() if value is not None else "" for value in values]
        if "filename" in lowered:
            filename_col = lowered.index("filename") + 1
            return Layout(
                header_row=row_index,
                data_start_row=row_index + 1,
                depth_col=1,
                filename_col=filename_col,
                first_value_col=1,
            )

    # --- 策略 2：直接在数据行中检测 XRF 文件名 ---
    for row_index in range(1, min(max_row, 10) + 1):
        first = ws.cell(row_index, 1).value
        second = ws.cell(row_index, 2).value
        # 第 1 列就是文件名 → 无深度列，P1-032R 特殊格式
        if is_xrf_filename(first):
            return Layout(
                header_row=None,
                data_start_row=row_index,
                depth_col=None,
                filename_col=1,
                first_value_col=1,
            )
        # 第 2 列是文件名 → 第 1 列为深度
        if is_xrf_filename(second):
            return Layout(
                header_row=None,
                data_start_row=row_index,
                depth_col=1,
                filename_col=2,
                first_value_col=1,
            )

    raise ValueError(f"Could not detect data layout in worksheet {ws.title}")


def parse_depth_top_from_formula(formula: str) -> float:
    """从 P1-032.xlsx A2 单元格公式中解析起始深度。

    公式格式：=DEPTH_TOP + 0.001 * (...)
    返回 DEPTH_TOP（单位：m）。
    """
    match = re.match(r"=([0-9]+(?:\.[0-9]+)?)\+0\.001\*\(", formula)
    if not match:
        raise ValueError(f"Cannot parse depth top from formula: {formula}")
    return float(match.group(1))


def p1032r_depth_parameters(reference_p1032: Path) -> dict[str, Any]:
    """从 P1-032.xlsx 中提取 P1-032R 所需的深度换算参数。

    P1-032R 文件本身没有深度公式，需要借用 P1-032.xlsx 的参数：
      - A1 单元格：position 锚点
      - A2 单元格：深度公式（含起始深度）
      - G1 单元格：拉伸因子 (stretch)
      - 各分段 (A/B/C) 的 position 起止值（B1:F1）

    Returns:
        包含所有换算参数的字典。
    """
    # 同时加载公式模式和数值模式的工作簿
    formula_wb = openpyxl.load_workbook(reference_p1032, data_only=False, read_only=False)
    value_wb = openpyxl.load_workbook(reference_p1032, data_only=True, read_only=False)
    try:
        formula_ws = formula_wb.worksheets[0]
        value_ws = value_wb.worksheets[0]

        # 从 A2 公式提取起始深度
        formula = formula_ws.cell(2, 1).value
        if not isinstance(formula, str):
            raise ValueError("P1-032.xlsx does not have a depth formula in A2")
        depth_top = parse_depth_top_from_formula(formula)

        # 从 A1 提取 position 锚点，从 G1 提取拉伸因子
        position_anchor = float(value_ws.cell(1, 1).value)
        stretch = float(value_ws.cell(1, 7).value)
        if not math.isfinite(stretch) or stretch <= 0:
            raise ValueError(f"Invalid P1-032 stretch factor: {stretch}")

        return {
            "depth_top_from_first_formula": depth_top,
            "a_start": position_anchor,
            "a_end": float(value_ws.cell(1, 2).value),
            "b_start": float(value_ws.cell(1, 3).value),
            "b_end": float(value_ws.cell(1, 4).value),
            "c_start": float(value_ws.cell(1, 5).value),
            "c_end": float(value_ws.cell(1, 6).value),
            "stretch_from_G1": stretch,
        }
    finally:
        formula_wb.close()
        value_wb.close()


def p1032r_depth_from_position(filename: str, position: float, params: dict[str, Any]) -> float:
    """根据 P1-032R 的 position 值和文件名计算深度。

    分段规则：
      - P1-032A：无偏移，直接使用 position
      - P1-032B：加上 A 段尾 - B 段首之间的重叠偏移
      - P1-032C：加上 A→B 和 B→C 两段的偏移之和

    深度公式：depth_top + 0.001 * (position - a_start + offset) / stretch
    """
    segment = segment_from_filename(filename) or ""
    offset = 0.0
    if segment.startswith("P1-032B"):
        # B 段：补偿 A 段尾与 B 段首的 gap
        offset = params["a_end"] - params["b_start"]
    elif segment.startswith("P1-032C"):
        # C 段：补偿 A→B + B→C 两段 gap
        offset = (params["a_end"] - params["b_start"]) + (params["b_end"] - params["c_start"])
    elif not segment.startswith("P1-032A"):
        raise ValueError(f"Cannot assign P1-032R depth for segment: {segment}")
    return params["depth_top_from_first_formula"] + 0.001 * (
        position - params["a_start"] + offset
    ) / params["stretch_from_G1"]


def values_for_row(
    ws: openpyxl.worksheet.worksheet.Worksheet,
    row_index: int,
    layout: Layout,
    *,
    p1032r_params: dict[str, Any] | None = None,
) -> dict[str, Any] | None:
    """从工作表的指定行提取一列数据，返回按 CANONICAL_COLUMNS 组织的字典。

    如果该行不是 XRF 数据行（文件名不匹配），返回 None。
    特殊处理：
      - 无深度列时，使用 p1032r_params 从 position 计算深度
      - 深度值为 "d" 或 "depth" 时，视为表头行跳过
    """
    filename = ws.cell(row_index, layout.filename_col).value
    if not is_xrf_filename(filename):
        return None

    row: dict[str, Any] = {}
    if layout.depth_col is None:
        # P1-032R 特殊模式：无深度列，从 position 推算深度
        if p1032r_params is None:
            raise ValueError("A depth-less layout requires P1-032R depth parameters")
        position = ws.cell(row_index, layout.filename_col + 1).value
        row["Depth"] = p1032r_depth_from_position(str(filename), float(position), p1032r_params)
        # 从 filename 列开始取除 Depth 外的所有列
        source_values = [
            ws.cell(row_index, col_index).value
            for col_index in range(layout.filename_col, layout.filename_col + len(CANONICAL_COLUMNS) - 1)
        ]
        for column, value in zip(CANONICAL_COLUMNS[1:], source_values, strict=True):
            row[column] = value
    else:
        # 标准模式：从 first_value_col 开始取全部列
        source_values = [
            ws.cell(row_index, col_index).value
            for col_index in range(layout.first_value_col, layout.first_value_col + len(CANONICAL_COLUMNS))
        ]
        for column, value in zip(CANONICAL_COLUMNS, source_values, strict=True):
            row[column] = value
        # 如果深度值是 "d" 或 "depth"，说明是残留表头行，跳过
        if str(row.get("Depth", "")).strip().lower() in {"d", "depth"}:
            return None

    return row


def read_workbook(
    path: Path,
    *,
    p1032r_params: dict[str, Any] | None = None,
) -> tuple[pd.DataFrame, dict[str, Any], pd.DataFrame]:
    """读取单个岩心的 XRF Excel 文件，返回三元组：

    Args:
        path:          Excel 文件路径
        p1032r_params: P1-032R 深度换算参数（仅 P1-032R 模式使用）

    Returns:
        (data_df, summary_dict, audit_df)
        - data_df:   提取的数据表，列顺序为 CANONICAL_COLUMNS
        - summary_dict: 文件元数据摘要（行数、深度范围、分段数等）
        - audit_df:  每行的来源审计信息（源文件名、源行号、分段标识）
    """
    workbook = openpyxl.load_workbook(path, data_only=True, read_only=False)
    try:
        ws = workbook.worksheets[0]
        layout = detect_layout(ws)
        rows: list[dict[str, Any]] = []
        audit_rows: list[dict[str, Any]] = []

        # 逐行提取数据
        for row_index in range(layout.data_start_row, (ws.max_row or 0) + 1):
            row = values_for_row(ws, row_index, layout, p1032r_params=p1032r_params)
            if row is None:
                continue
            rows.append(row)
            # 记录审计信息
            audit_rows.append({
                "source_workbook": path.name,
                "source_row": row_index,
                "Depth": row["Depth"],
                "filename": row["filename"],
                "segment": segment_from_filename(str(row["filename"])),
            })

        df = pd.DataFrame(rows, columns=CANONICAL_COLUMNS)
        # 确保 Depth 和 position 为数值类型
        if not df.empty:
            df["Depth"] = pd.to_numeric(df["Depth"], errors="coerce")
            df["position (mm)"] = pd.to_numeric(df["position (mm)"], errors="coerce")

        # 构建文件摘要
        summary = {
            "source_workbook": path.name,
            "sheet_rows": ws.max_row,
            "sheet_cols": ws.max_column,
            "header_row": layout.header_row,
            "data_start_row": layout.data_start_row,
            "has_depth_column": layout.depth_col is not None,
            "data_rows": int(len(df)),
            "depth_min": float(df["Depth"].min()) if not df.empty and df["Depth"].notna().any() else None,
            "depth_max": float(df["Depth"].max()) if not df.empty and df["Depth"].notna().any() else None,
            "position_min": float(df["position (mm)"].min())
            if not df.empty and df["position (mm)"].notna().any()
            else None,
            "position_max": float(df["position (mm)"].max())
            if not df.empty and df["position (mm)"].notna().any()
            else None,
            "n_segments": int(pd.Series([r["segment"] for r in audit_rows]).nunique()) if audit_rows else 0,
            # 深度非单调步数：后一行深度 <= 前一行深度的次数
            "depth_nonmonotonic_steps": int((df["Depth"].diff().dropna() <= 0).sum()) if len(df) > 1 else 0,
        }
        return df, summary, pd.DataFrame(audit_rows)
    finally:
        workbook.close()


def aggregate(
    input_dir: Path,
    output_dir: Path,
    previous_raw: Path | None = None,
    *,
    p1032_mode: str = "p1032",
) -> None:
    """主聚合函数：合并所有岩心 XRF 文件，生成统一的 RAW 表及辅助报告。

    Args:
        input_dir:     包含各岩心 P1-*.xlsx 的输入目录
        output_dir:    输出目录（自动创建）
        previous_raw:  上一版 RAW 文件路径，用于对比差异
        p1032_mode:    P1-032 处理模式
                       - "p1032"（默认）：使用 P1-032.xlsx，忽略 P1-032R.xlsx
                       - "p1032r"：使用 P1-032R.xlsx 替代 P1-032.xlsx
    """
    # 收集所有 P1-*.xlsx 文件，按岩心编号排序（R 后缀排在后面）
    files = sorted(
        [path for path in input_dir.glob("P1-*.xlsx") if not path.name.startswith("~$")],
        key=lambda path: (core_number(path), path.stem.endswith("R")),
    )
    if not files:
        raise FileNotFoundError(f"No P1-*.xlsx files found in {input_dir}")

    # 确认必需文件存在
    p1032 = input_dir / "P1-032.xlsx"
    p1032r = input_dir / "P1-032R.xlsx"
    if not p1032.exists():
        raise FileNotFoundError("P1-032.xlsx is required")
    if p1032_mode == "p1032r" and not p1032r.exists():
        raise FileNotFoundError("P1-032R.xlsx is required when --p1032-mode=p1032r")

    # 如果使用 P1-032R 模式，从 P1-032.xlsx 提取深度换算参数
    p1032r_params = p1032r_depth_parameters(p1032) if p1032_mode == "p1032r" else None

    # 根据模式选择要处理的文件集
    if p1032_mode == "p1032r":
        selected_files = [path for path in files if path.name != "P1-032.xlsx"]
        output_stem = "tarim_xrf_raw_merged_P1-032R"
    else:
        selected_files = [path for path in files if path.name != "P1-032R.xlsx"]
        output_stem = "tarim_xrf_raw_merged_P1-032"

    summaries: list[dict[str, Any]] = []
    audit_frames: list[pd.DataFrame] = []
    data_frames: list[pd.DataFrame] = []

    # 逐文件读取数据
    for path in selected_files:
        params = p1032r_params if path.name == "P1-032R.xlsx" else None
        df, summary, audit = read_workbook(path, p1032r_params=params)
        if path.name == "P1-032R.xlsx":
            summary["role"] = "optional P1-032R replacement"
        elif path.name == "P1-032.xlsx":
            summary["role"] = "selected P1-032 source"
        else:
            summary["role"] = "standard core file"
        data_frames.append(df)
        summaries.append(summary)
        audit_frames.append(audit)

    # 合并所有数据帧并按深度排序
    merged = pd.concat(data_frames, ignore_index=True)
    audit = pd.concat(audit_frames, ignore_index=True)
    merged = merged.sort_values("Depth", kind="mergesort").reset_index(drop=True)
    audit = audit.sort_values("Depth", kind="mergesort").reset_index(drop=True)

    # ---- 输出文件路径 ----
    output_dir.mkdir(parents=True, exist_ok=True)
    csv_path = output_dir / f"{output_stem}.csv"
    xlsx_path = output_dir / f"{output_stem}.xlsx"
    summary_path = output_dir / "tarim_xrf_merge_file_summary.csv"
    audit_path = output_dir / "tarim_xrf_merge_row_audit.csv"
    report_path = output_dir / "tarim_xrf_merge_report.md"

    # ---- 写出合并结果 ----
    merged.to_csv(csv_path, index=False)
    with pd.ExcelWriter(xlsx_path, engine="openpyxl") as writer:
        merged.to_excel(writer, sheet_name="RAW", index=False)
        pd.DataFrame(summaries).to_excel(writer, sheet_name="file_summary", index=False)
    pd.DataFrame(summaries).to_csv(summary_path, index=False)
    audit.to_csv(audit_path, index=False)

    # ---- 计算岩心间深度连续性 ----
    depth_diffs = merged["Depth"].diff().dropna()
    continuity = pd.DataFrame(summaries).sort_values("depth_min").reset_index(drop=True)
    continuity["prev_source_workbook"] = continuity["source_workbook"].shift(1)
    continuity["prev_depth_max"] = continuity["depth_max"].shift(1)
    continuity["gap_from_prev_m"] = continuity["depth_min"] - continuity["prev_depth_max"]
    continuity.to_csv(output_dir / "tarim_xrf_merge_depth_continuity.csv", index=False)

    # ---- 与上一版 RAW 对比（可选） ----
    comparison: dict[str, Any] | None = None
    value_diffs: list[dict[str, Any]] = []
    if previous_raw is not None and previous_raw.exists():
        old = pd.read_excel(previous_raw)
        common_cols = [col for col in CANONICAL_COLUMNS if col in old.columns]
        old_depth = pd.to_numeric(old["Depth"], errors="coerce")
        new_depth = pd.to_numeric(merged["Depth"], errors="coerce")

        comparison = {
            "previous_raw": str(previous_raw),
            "previous_rows": int(len(old)),
            "merged_rows": int(len(merged)),
            "same_columns": list(old.columns[: len(CANONICAL_COLUMNS)]) == CANONICAL_COLUMNS,
            "same_row_count": int(len(old)) == int(len(merged)),
            "same_depth_sequence": bool(
                len(old) == len(merged)
                and np.allclose(old_depth.to_numpy(), new_depth.to_numpy(), rtol=0, atol=1e-9, equal_nan=True)
            ),
            "same_filename_sequence": bool(
                len(old) == len(merged)
                and pd.Series(old["filename"]).astype(str).equals(merged["filename"].astype(str))
            ),
        }
        # 逐列计算值差异
        if len(old) == len(merged):
            for col in common_cols:
                left = old[col]
                right = merged[col]
                if pd.api.types.is_numeric_dtype(left) or pd.api.types.is_numeric_dtype(right):
                    diff = pd.to_numeric(left, errors="coerce") - pd.to_numeric(right, errors="coerce")
                    value_diffs.append({
                        "column": col,
                        "nonzero_diff_rows": int((diff.abs() > 1e-9).sum()),
                        "max_abs_diff": float(diff.abs().max(skipna=True)) if diff.notna().any() else None,
                    })
                else:
                    value_diffs.append({
                        "column": col,
                        "nonzero_diff_rows": int((left.astype(str) != right.astype(str)).sum()),
                        "max_abs_diff": None,
                    })
        pd.DataFrame(value_diffs).to_csv(output_dir / "tarim_xrf_merge_previous_raw_comparison.csv", index=False)
        comparison["columns_with_differences"] = [
            row["column"] for row in value_diffs if row["nonzero_diff_rows"] != 0
        ]
        (output_dir / "tarim_xrf_merge_previous_raw_comparison.json").write_text(
            json.dumps(comparison, ensure_ascii=False, indent=2),
            encoding="utf-8",
        )

    # ---- 生成 Markdown 合并报告 ----
    report_lines = [
        "# Tarim XRF RAW Merge Report",
        "",
        f"- Input folder: `{input_dir}`",
        f"- P1-032 mode: `{p1032_mode}`",
    ]
    if p1032_mode == "p1032r":
        report_lines.extend([
            "- Replacement rule: `P1-032R.xlsx` is used instead of `P1-032.xlsx`.",
            "- P1-032R depth rule: A/B/C piecewise depth formula from `P1-032.xlsx`, applied to values from `P1-032R.xlsx`.",
            f"- P1-032 formula metadata: {json.dumps(p1032r_params, ensure_ascii=False)}",
        ])
    else:
        report_lines.append("- Replacement rule: `P1-032.xlsx` is used; `P1-032R.xlsx` is ignored.")

    report_lines.extend([
        f"- Output rows: {len(merged)}",
        f"- Depth range: {merged['Depth'].min():.6f} to {merged['Depth'].max():.6f} m",
        f"- Depth nonmonotonic steps after merge: {int((depth_diffs <= 0).sum())}",
        "",
        "## Largest Inter-Core Gaps",
        "",
    ])

    # 列出岩心间最大的 10 个深度间隙
    gap_table = continuity.loc[
        continuity["gap_from_prev_m"].notna(),
        ["source_workbook", "depth_min", "depth_max", "prev_source_workbook", "prev_depth_max", "gap_from_prev_m"],
    ].sort_values("gap_from_prev_m", ascending=False).head(10)
    report_lines.append(gap_table.to_string(index=False))

    # 如有对比结果，追加对比信息
    if comparison is not None:
        report_lines.extend([
            "",
            "## Previous RAW Comparison",
            "",
            f"- Previous rows: {comparison['previous_rows']}",
            f"- Merged rows: {comparison['merged_rows']}",
            f"- Same row count: {comparison['same_row_count']}",
            f"- Same depth sequence: {comparison['same_depth_sequence']}",
            f"- Same filename sequence: {comparison['same_filename_sequence']}",
            f"- Columns with value differences: {comparison['columns_with_differences']}",
        ])
        nonzero = pd.DataFrame(value_diffs)
        nonzero = nonzero[nonzero["nonzero_diff_rows"] != 0]
        if not nonzero.empty:
            report_lines.extend(["", nonzero.to_string(index=False)])

    report_path.write_text("\n".join(report_lines) + "\n", encoding="utf-8")

    print(f"Wrote {csv_path}")
    print(f"Wrote {xlsx_path}")
    print(f"Wrote {report_path}")


def main() -> None:
    """命令行入口：解析参数并调用 aggregate。"""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--input-dir",
        type=Path,
        default=Path("data/raw/Tarim_XRF_DATA"),
        help="包含各岩心 P1-*.xlsx 文件的输入目录",
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=Path("outputs/tarim_xrf_merged"),
        help="输出目录",
    )
    parser.add_argument(
        "--previous-raw",
        type=Path,
        default=Path("data/raw/PTEM_2_xrf_results_RAW.xlsx"),
        help="上一版 RAW 文件，用于差异对比（可选）",
    )
    parser.add_argument(
        "--p1032-mode",
        choices=["p1032", "p1032r"],
        default="p1032",
        help="P1-032 处理模式：p1032（默认）使用 P1-032.xlsx；p1032r 使用 P1-032R.xlsx 替代",
    )
    args = parser.parse_args()
    aggregate(args.input_dir, args.output_dir, args.previous_raw, p1032_mode=args.p1032_mode)


if __name__ == "__main__":
    main()
