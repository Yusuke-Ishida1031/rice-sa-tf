"""运行溯源：文件校验、软件版本、步骤记录。"""
from __future__ import annotations

import hashlib
import platform
import sys
from datetime import datetime
from pathlib import Path

import pandas as pd


def file_md5(path: str | Path, chunk: int = 1 << 20) -> str:
    path = Path(path)
    if not path.exists():
        return "NA"
    digest = hashlib.md5()
    with open(path, "rb") as fh:
        while True:
            block = fh.read(chunk)
            if not block:
                break
            digest.update(block)
    return digest.hexdigest()


def file_sha256(path: str | Path, chunk: int = 1 << 20) -> str:
    path = Path(path)
    if not path.exists():
        return "NA"
    digest = hashlib.sha256()
    with open(path, "rb") as fh:
        while True:
            block = fh.read(chunk)
            if not block:
                break
            digest.update(block)
    return digest.hexdigest()


def software_versions() -> dict:
    versions = {
        "python": sys.version.split()[0],
        "platform": platform.platform(),
    }
    for name in ("numpy", "pandas", "Bio", "matplotlib", "networkx", "requests"):
        try:
            module = __import__(name)
            versions[name] = getattr(module, "__version__", "unknown")
        except Exception:  # noqa: BLE001
            versions[name] = "not_installed"
    return versions


class RunLog:
    """按步骤记录运行状态，用于可复现性与失败定位。"""

    def __init__(self) -> None:
        self.rows: list[dict] = []

    def add(self, module: str, step: str, status: str, detail: str = "") -> None:
        self.rows.append(
            {
                "timestamp": datetime.now().isoformat(timespec="seconds"),
                "module": module,
                "step": step,
                "status": status,
                "detail": detail,
            }
        )

    def to_frame(self) -> pd.DataFrame:
        return pd.DataFrame(self.rows)

    def save(self, path: str | Path) -> None:
        self.to_frame().to_csv(path, sep="\t", index=False, encoding="utf-8")


def provenance_table(entries: list[dict]) -> pd.DataFrame:
    columns = ["category", "name", "version", "source", "md5", "path", "retrieved_at", "note"]
    df = pd.DataFrame(entries)
    for col in columns:
        if col not in df.columns:
            df[col] = ""
    return df[columns]
