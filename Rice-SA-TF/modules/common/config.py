"""配置解析与路径管理。"""
from __future__ import annotations

from pathlib import Path

import yaml

RESULT_DIRS = {
    "init": "00_init",
    "gene": "01_gene_information",
    "promoter": "02_promoter",
    "motif": "03_motif",
    "expression": "04_expression",
    "integration": "05_integration",
    "report": "06_report",
    "crispr": "09_crispr",
}


def load_config(config_path: str | Path) -> dict:
    config_path = Path(config_path).resolve()
    if not config_path.exists():
        raise FileNotFoundError(f"配置文件不存在: {config_path}")
    with open(config_path, encoding="utf-8") as fh:
        cfg = yaml.safe_load(fh)
    cfg["_root"] = str(config_path.parent.parent)
    cfg["_config_path"] = str(config_path)
    return cfg


def root(cfg: dict) -> Path:
    return Path(cfg["_root"])


def db_dir(cfg: dict, *parts: str) -> Path:
    base = root(cfg) / cfg["databases"]["root"]
    for part in parts:
        base = base / part
    return base


def result_dir(cfg: dict, key: str, create: bool = True) -> Path:
    path = root(cfg) / "results" / RESULT_DIRS[key]
    if create:
        path.mkdir(parents=True, exist_ok=True)
    return path


def log_dir(cfg: dict) -> Path:
    path = root(cfg) / "logs"
    path.mkdir(parents=True, exist_ok=True)
    return path


def input_file(cfg: dict, key: str) -> Path:
    return root(cfg) / cfg["input"][key]
