from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Any

import yaml


@dataclass(frozen=True)
class WorkflowConfig:
    raw: dict[str, Any]
    path: Path

    @property
    def output_dir(self) -> Path:
        return Path(self.raw["project"]["output_dir"]).expanduser().resolve()

    @property
    def random_seed(self) -> int:
        return int(self.raw.get("project", {}).get("random_seed", 20260509))

    @property
    def petm_interval(self) -> tuple[float, float]:
        a, b = self.raw["intervals"]["petm"]
        return float(a), float(b)

    @property
    def transition_depth(self) -> float:
        return float(self.raw["intervals"]["transition_depth"])

    def input_spec(self, name: str) -> dict[str, Any]:
        return self.raw["inputs"][name]

    def section(self, name: str, default: Any | None = None) -> Any:
        return self.raw.get(name, default if default is not None else {})


def load_config(path: str | Path) -> WorkflowConfig:
    config_path = Path(path).expanduser().resolve()
    with config_path.open("r", encoding="utf-8") as handle:
        raw = yaml.safe_load(handle)
    if not isinstance(raw, dict):
        raise ValueError(f"Config file is empty or invalid: {config_path}")
    return WorkflowConfig(raw=raw, path=config_path)


def ensure_output_dirs(config: WorkflowConfig) -> dict[str, Path]:
    root = config.output_dir
    dirs = {
        "root": root,
        "qc": root / "00_qc",
        "alignment": root / "01_alignment",
        "proxy": root / "02_proxy",
        "pca": root / "03_pca",
        "rqa": root / "04_rqa",
        "ews": root / "05_ews",
        "changepoint": root / "06_changepoint_cluster",
        "figures": root / "07_figures",
        "si": root / "08_si_tables",
        "logs": root / "logs",
    }
    for path in dirs.values():
        path.mkdir(parents=True, exist_ok=True)
    return dirs
