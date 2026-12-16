"""用 RAP-DB 策展描述补齐 InterPro 难以区分的家族成员（TGA、Trihelix）。

背景
- TGA 属于 bZIP 亚家族，InterPro 只报到 bZIP 层级，导致"TGA"家族没有成员，
  表达维度无法评估；
- Trihelix（GT 因子）在 MSU 的 InterPro/Pfam 注释中缺少可用条目；
- PlantTFDB 当前不可访问，因此改用 RAP-DB 的人工策展描述作为成员来源，
  并明确记录 membership_source，便于复核。
"""
from __future__ import annotations

import gzip
import re
from pathlib import Path

import pandas as pd

SUPPLEMENT_PATTERNS = {
    "TGA": [r"\bTGA transcription factor\b", r"\bTGA[- ]type\b"],
    "Trihelix": [r"trihelix", r"\bGT-\d[ab]?\b", r"gt-2-related"],
}

# 补充来源的排除规则：RAP-DB 描述里虽含关键词、但整体不是 TF 的嵌合/酶类蛋白。
SUPPLEMENT_EXCLUDE = {
    # 例：GRY79 "Putative metallo-beta-lactamase-trihelix chimera"
    "Trihelix": [r"metallo-?beta-?lactamase", r"chimera"],
}

COMPILED = {family: [re.compile(p, re.IGNORECASE) for p in patterns]
            for family, patterns in SUPPLEMENT_PATTERNS.items()}
COMPILED_EXCLUDE = {family: [re.compile(p, re.IGNORECASE) for p in patterns]
                    for family, patterns in SUPPLEMENT_EXCLUDE.items()}


def _open(path: str | Path):
    path = Path(path)
    if path.suffix == ".gz":
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return open(path, encoding="utf-8", errors="replace")


def _os_to_loc(rap_msu_path: str | Path) -> dict[str, str]:
    from modules.gene_annotation import rapdb

    mapping = rapdb.load_rap_msu(rap_msu_path)
    return {os_id: loc for loc, os_id in mapping.items()}


def supplement_from_rapdb(annotation_path: str | Path, rap_msu_path: str | Path) -> pd.DataFrame:
    """从 RAP-DB 代表注释中提取 TGA / Trihelix 成员。"""
    os2loc = _os_to_loc(rap_msu_path)
    rows: dict[tuple[str, str], dict] = {}

    with _open(annotation_path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        idx = {name: i for i, name in enumerate(header)}
        for line in fh:
            fields = line.rstrip("\n").split("\t")
            if len(fields) < len(header):
                continue
            locus = fields[idx.get("Locus_ID", 1)]
            symbol = fields[idx.get("CGSNL Gene Symbol", 4)]
            name = fields[idx.get("CGSNL Gene Name", 5)]
            desc = fields[idx.get("Description", 2)]
            text = f"{symbol} {name} {desc}"
            for family, patterns in COMPILED.items():
                if not any(p.search(text) for p in patterns):
                    continue
                if any(p.search(text) for p in COMPILED_EXCLUDE.get(family, [])):
                    continue
                gene_id = os2loc.get(locus)
                if not gene_id:
                    continue
                rows[(gene_id, family)] = {
                    "gene_id": gene_id,
                    "tf_family": family,
                    "annotation": f"RAP-DB {locus} | {symbol or '-'} | {desc[:80]}",
                    "membership_source": "RAP-DB curated description",
                    "manual_review_required": "Y",
                }
    return pd.DataFrame(list(rows.values()),
                        columns=["gene_id", "tf_family", "annotation",
                                 "membership_source", "manual_review_required"])


def ensure(cfg: dict, members: pd.DataFrame, members_path: str | Path, logger) -> pd.DataFrame:
    """若成员表缺少补充家族，则追加并写回；已补充过则直接返回。"""
    families = set(members["tf_family"].astype(str))
    subfamilies = set(members.get("subfamily", pd.Series(dtype=str)).fillna("").astype(str))
    needed = set()
    if "TGA" not in families and "TGA" not in subfamilies:
        needed.add("TGA")
    if "Trihelix" not in families:
        needed.add("Trihelix")
    if not needed:
        return members

    rap = cfg["databases"]["rapdb"]
    annotation = Path(cfg["_root"]) / cfg["databases"]["root"] / "annotation" / rap["annotation"]
    rap_msu = Path(cfg["_root"]) / cfg["databases"]["root"] / "annotation" / rap["rap_msu"]
    extra = supplement_from_rapdb(annotation, rap_msu)
    if extra.empty:
        logger.warning("RAP-DB 未找到 %s 成员", ", ".join(sorted(needed)))
        return members

    extra = extra[extra["tf_family"].isin(needed)]
    known = set(zip(members["gene_id"].astype(str), members["tf_family"].astype(str)))
    extra = extra[[(g, f) not in known for g, f in zip(extra["gene_id"], extra["tf_family"])]]
    if extra.empty:
        return members

    combined = pd.concat([members, extra], ignore_index=True)
    combined = combined.drop_duplicates(subset=["gene_id", "tf_family"], keep="first")
    combined.to_csv(members_path, sep="\t", index=False, encoding="utf-8-sig")
    counts = extra.groupby("tf_family").size().to_dict()
    logger.info("TF 成员表补充：%s（来源 RAP-DB 策展描述）",
                "，".join(f"{k} +{v}" for k, v in counts.items()))
    return combined
