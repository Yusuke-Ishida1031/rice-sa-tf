"""TF 家族三级分类：一级家族（L1）、二级亚家族（L2），保证成员唯一计数。

规则
- TGA 属于 bZIP 亚家族：若该基因已在 bZIP 中，只补 subfamily=TGA，不再单独计数；
- HD-ZIP 归入 Homeobox，并在 subfamily 标注；
- 输出两张表：完整层级表与唯一成员表，并断言 gene_id 唯一。
"""
from __future__ import annotations

from pathlib import Path

import pandas as pd

# 二级亚家族：family -> 判定关键词（作用于 annotation 文本）
SUBFAMILY_RULES = {
    "TGA": [r"tga transcription factor", r"\btga[- ]type\b"],
}
SUBFAMILY_ALIAS = {"HD-ZIP": "Homeobox", "hd-zip": "Homeobox"}

OUTPUT_COLUMNS = ["gene_id", "tf_family", "subfamily", "annotation",
                  "membership_source", "manual_review_required"]


def normalize(members: pd.DataFrame) -> pd.DataFrame:
    """统一到 L1 家族 + L2 亚家族，并去重（同一基因只出现一次）。"""
    df = members.copy()
    # 防止多次读写累积 BOM 到列名
    df.columns = [str(c).replace("\ufeff", "").strip() for c in df.columns]
    for column in OUTPUT_COLUMNS:
        if column not in df.columns:
            df[column] = ""
    df["tf_family"] = df["tf_family"].astype(str).str.replace("\ufeff", "", regex=False).str.strip()
    df["subfamily"] = df["subfamily"].astype(str).fillna("")
    df["tf_family"] = df["tf_family"].replace(SUBFAMILY_ALIAS)
    df["gene_id"] = df["gene_id"].astype(str).str.replace("\ufeff", "", regex=False).str.strip()

    # TGA 行：改为 bZIP 并标记亚家族
    is_tga = df["tf_family"].str.upper() == "TGA"
    df.loc[is_tga, "subfamily"] = "TGA"
    df.loc[is_tga, "tf_family"] = "bZIP"

    # 其余成员若注释命中亚家族关键词，补 L2
    for subfamily, patterns in SUBFAMILY_RULES.items():
        hit = df["annotation"].astype(str).str.contains("|".join(patterns), case=False, regex=True)
        df.loc[hit & (df["subfamily"] == ""), "subfamily"] = subfamily

    df["subfamily"] = df["subfamily"].replace("nan", "")

    # 同一基因可能同时来自 InterPro 与 Pfam：优先保留有亚家族注释、来源更具体的一行
    df["_priority"] = df["subfamily"].str.len()
    df = (df.sort_values(["gene_id", "_priority"], ascending=[True, False])
            .drop_duplicates(subset=["gene_id"], keep="first")
            .drop(columns=["_priority"]))
    return df[OUTPUT_COLUMNS].reset_index(drop=True)


def write_tables(members: pd.DataFrame, out_dir: str | Path, logger=None) -> pd.DataFrame:
    """写出层级表与唯一成员表，返回规范化后的成员表。"""
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    normalized = normalize(members)

    hierarchy = normalized.rename(columns={"tf_family": "family_l1", "subfamily": "family_l2"})
    unique = (hierarchy[["gene_id", "family_l1", "family_l2"]]
              .drop_duplicates(subset=["gene_id"]).reset_index(drop=True))
    assert unique["gene_id"].is_unique, "TF 成员表存在重复 gene_id"

    hierarchy.to_csv(out_dir / "TF_family_hierarchy.tsv", sep="\t", index=False, encoding="utf-8-sig")
    unique.to_csv(out_dir / "TF_member_unique_list.tsv", sep="\t", index=False, encoding="utf-8-sig")
    normalized.to_csv(out_dir / "rice_TF_families.tsv", sep="\t", index=False, encoding="utf-8-sig")
    if logger:
        counts = normalized.groupby("tf_family").size()
        logger.info("TF 层级表：%d 个唯一成员，%d 个一级家族，TGA 亚家族 %d 个",
                    len(unique), len(counts), int((normalized["subfamily"] == "TGA").sum()))
    return normalized
