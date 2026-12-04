from __future__ import annotations

from pathlib import Path
from typing import Any

import pandas as pd


def read_table(path: str | Path, sheet: str | int | None = None) -> pd.DataFrame:
    table_path = Path(path).expanduser()
    if not table_path.exists():
        raise FileNotFoundError(f"Input table not found: {table_path}")
    suffix = table_path.suffix.lower()
    if suffix in {".xlsx", ".xlsm", ".xls"}:
        return pd.read_excel(table_path, sheet_name=sheet or 0)
    if suffix in {".csv", ".txt"}:
        return pd.read_csv(table_path)
    if suffix == ".tsv":
        return pd.read_csv(table_path, sep="\t")
    raise ValueError(f"Unsupported table format: {table_path}")


def load_input(spec: dict[str, Any]) -> pd.DataFrame | None:
    required = bool(spec.get("required", True))
    path = spec.get("path")
    if path is None:
        if required:
            raise ValueError("Required input is missing a path.")
        return None
    table_path = Path(path).expanduser()
    if not table_path.exists():
        if required:
            raise FileNotFoundError(f"Required input not found: {table_path}")
        return None
    return read_table(table_path, spec.get("sheet"))


def require_columns(df: pd.DataFrame, columns: list[str], label: str) -> None:
    missing = [col for col in columns if col not in df.columns]
    if missing:
        raise ValueError(f"{label} is missing required columns: {missing}")


def numeric_series(df: pd.DataFrame, column: str, label: str) -> pd.Series:
    if column not in df.columns:
        raise ValueError(f"{label} column not found: {column}")
    values = pd.to_numeric(df[column], errors="coerce")
    if values.isna().all():
        raise ValueError(f"{label} column has no numeric values: {column}")
    return values


def write_csv(df: pd.DataFrame, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(path, index=False)


def write_markdown(text: str, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text.strip() + "\n", encoding="utf-8")
