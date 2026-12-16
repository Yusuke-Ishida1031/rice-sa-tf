"""公开转录组数据集检索与下载（EBI Expression Atlas 批量下载目录）。

设计
- 检索：读取 Atlas 实验清单，按物种与关键词打分，产出可审计的候选表；
- 下载：固定到具体 accession，落盘后记录文件大小与 MD5，保证可复现；
- 离线可重跑：目标文件已存在且非空时不重复下载。
"""
from __future__ import annotations

import hashlib
from datetime import datetime
from pathlib import Path

import pandas as pd
import requests

from modules.common.provenance import file_md5

ATLAS_JSON = "https://www.ebi.ac.uk/gxa/json/experiments"
ATLAS_FTP = "https://ftp.ebi.ac.uk/pub/databases/microarray/data/atlas/experiments"
ATLAS_PAGE = "https://www.ebi.ac.uk/gxa/experiments"
HEADERS = {"User-Agent": "Rice-SA-TF/0.1 (academic pipeline)"}

# 与 SA / 生物胁迫相关的检索词；命中越多越靠前
DEFAULT_KEYWORDS = [
    "salicyl", "pathogen", "defen", "biotic", "xanthomonas", "magnaporthe",
    "blast", "bacteria", "fungal", "fungus", "elicitor", "chitin", "flagellin",
    "pseudomonas", "rhizoctonia", "jasmon",
]


def _get(url: str, timeout: int = 60, **kwargs):
    response = requests.get(url, headers=HEADERS, timeout=timeout, **kwargs)
    if response.status_code == 403:  # NCBI 对部分 UA 返回 403，降级重试一次
        response.close()
        response = requests.get(url, headers={"User-Agent": "Mozilla/5.0"},
                                timeout=timeout, **kwargs)
    return response


def search(cfg: dict, logger) -> pd.DataFrame:
    """检索水稻差异表达实验并按关键词打分；返回候选表。"""
    expr = cfg.get("expression", {})
    keywords = [k.lower() for k in expr.get("search_keywords", DEFAULT_KEYWORDS)]
    species_filter = str(expr.get("species", "Oryza sativa")).lower()

    payload = _get(ATLAS_JSON, timeout=120).json()
    experiments = payload.get("experiments", []) if isinstance(payload, dict) else payload

    rows = []
    for exp in experiments:
        if species_filter not in str(exp.get("species", "")).lower():
            continue
        if exp.get("experimentType") != "Differential":
            continue
        desc = str(exp.get("experimentDescription", ""))
        factors = " ".join(exp.get("experimentalFactors") or [])
        text = f"{desc} {factors}".lower()
        hits = [k for k in keywords if k in text]
        rows.append({
            "accession": exp.get("experimentAccession"),
            "description": desc,
            "species": exp.get("species"),
            "technology": ";".join(exp.get("technologyType") or []),
            "n_assays": exp.get("numberOfAssays"),
            "factors": factors,
            "keyword_hits": ";".join(hits),
            "n_keyword_hits": len(hits),
            "url": f"{ATLAS_PAGE}/{exp.get('experimentAccession')}",
        })

    table = pd.DataFrame(rows)
    if table.empty:
        return table
    table = table.sort_values(["n_keyword_hits", "n_assays"], ascending=[False, False])
    table["selected"] = ""
    logger.info("Expression Atlas 检索：水稻差异表达实验 %d 个，命中关键词 %d 个",
                len(table), int((table["n_keyword_hits"] > 0).sum()))
    return table.reset_index(drop=True)


def _download(url: str, dest: Path, logger, chunk: int = 1 << 20) -> dict:
    if dest.exists() and dest.stat().st_size > 0:
        logger.info("  已存在，跳过下载：%s", dest.name)
        return {"path": str(dest), "size_mb": round(dest.stat().st_size / 1e6, 2),
                "md5": file_md5(dest), "downloaded": "N"}
    dest.parent.mkdir(parents=True, exist_ok=True)
    tmp = dest.with_suffix(dest.suffix + ".part")
    digest = hashlib.md5()
    total = 0
    with _get(url, timeout=300, stream=True) as resp:
        resp.raise_for_status()
        with open(tmp, "wb") as fh:
            for block in resp.iter_content(chunk):
                if not block:
                    continue
                fh.write(block)
                digest.update(block)
                total += len(block)
    tmp.replace(dest)
    logger.info("  下载完成：%s (%.1f MB)", dest.name, total / 1e6)
    return {"path": str(dest), "size_mb": round(total / 1e6, 2),
            "md5": digest.hexdigest(), "downloaded": "Y"}


def ensure_dataset(accession: str, dest_dir: Path, logger,
                   root: Path | None = None) -> pd.DataFrame:
    """下载指定实验的原始计数与样本设计文件，返回清单表。

    root 提供时，path 列记录相对项目根的路径（v2.5：不泄漏本机绝对路径）。
    """
    files = {
        "raw_counts": f"{accession}-raw-counts.tsv",
        "sample_design": f"{accession}.condensed-sdrf.tsv",
    }
    rows = []
    for role, name in files.items():
        info = _download(f"{ATLAS_FTP}/{accession}/{name}", dest_dir / name, logger)
        record_path = info["path"]
        if root is not None:
            try:
                record_path = str(Path(info["path"]).resolve().relative_to(
                    Path(root).resolve())).replace("\\", "/")
            except ValueError:
                record_path = name
        rows.append({
            "dataset": accession,
            "role": role,
            "file": name,
            "path": record_path,
            "size_mb": info["size_mb"],
            "md5": info["md5"],
            "downloaded_this_run": info["downloaded"],
            "source": f"{ATLAS_FTP}/{accession}/{name}",
            "retrieved_at": datetime.now().isoformat(timespec="seconds"),
        })
    return pd.DataFrame(rows)


def read_raw_counts(path: str | Path) -> pd.DataFrame:
    """读取 Atlas raw-counts.tsv，返回 gene × sample 数值矩阵。"""
    df = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    df = df.rename(columns={df.columns[0]: "gene_id"})
    if "Gene Name" in df.columns:
        df = df.drop(columns=["Gene Name"])
    df["gene_id"] = df["gene_id"].astype(str).str.strip()
    values = df.drop(columns=["gene_id"]).apply(pd.to_numeric, errors="coerce").fillna(0)
    values.index = df["gene_id"].values
    return values


def read_sample_design(path: str | Path) -> pd.DataFrame:
    """解析 Atlas condensed SDRF（长表），返回 sample × 特征 的宽表。"""
    raw = pd.read_csv(path, sep="\t", header=None, dtype=str, keep_default_na=False)
    records: dict[str, dict[str, str]] = {}
    for _, row in raw.iterrows():
        cells = [str(v).strip() for v in row.tolist()]
        if len(cells) < 6:
            continue
        kind = cells[3].lower()
        if kind not in ("factor", "characteristic"):
            continue
        sample, key, value = cells[2], cells[4], cells[5]
        if not sample:
            continue
        records.setdefault(sample, {})[key] = value
    design = pd.DataFrame.from_dict(records, orient="index")
    design.index.name = "sample"
    return design.reset_index()
