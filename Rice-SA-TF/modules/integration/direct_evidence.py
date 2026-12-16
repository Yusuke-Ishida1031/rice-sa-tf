"""TF × target 直接结合证据层。

目的
- 把"家族排名"落到"哪个成员、对哪个目标基因、有哪些独立证据"；
- 证据按类型分级，不允许把预测或家族级 motif 当作直接结合证据；
- 数据以人工策展表维护（database/regulation/direct_evidence.tsv），
  评分只读取已录入记录，缺失即"未评估"，不补 0 分。

证据分级（confidence）
5  ChIP_seq / DAP_seq / CUT&RUN / CUT&Tag
4  ChIP（非测序）/ 酵母单杂交文库筛选
3  EMSA / Y1H（单基因）/ SELEX
2  文献报道的间接调控（表达+遗传学）
1  计算预测（PlantRegMap 等），仅作线索，不计入直接证据
"""
from __future__ import annotations

from pathlib import Path

import pandas as pd

COLUMNS = ["tf_id", "target_gene", "evidence_type", "source", "pmid",
           "assay_detail", "confidence", "notes"]

EVIDENCE_LEVEL = {
    "ChIP_seq": 5, "DAP_seq": 5, "CUT_RUN": 5, "CUT_Tag": 5,
    "ChIP": 4, "Y1H_library": 4,
    "EMSA": 3, "Y1H": 3, "SELEX": 3,
    "literature": 2,
    "predicted": 1,
}
DIRECT_TYPES = {k for k, v in EVIDENCE_LEVEL.items() if v >= 3}


def load(path: str | Path) -> pd.DataFrame:
    """读取策展表；文件不存在返回空表（不是错误）。"""
    path = Path(path)
    if not path.exists():
        return pd.DataFrame(columns=COLUMNS)
    table = pd.read_csv(path, sep="\t", dtype=str, encoding="utf-8-sig").fillna("")
    for column in COLUMNS:
        if column not in table.columns:
            table[column] = ""
    table = table[COLUMNS].copy()
    table["confidence"] = table["evidence_type"].map(EVIDENCE_LEVEL).fillna(0).astype(int)
    return table


def validate(table: pd.DataFrame, tf_ids: set[str], target_ids: set[str]) -> pd.DataFrame:
    """标注无法识别的 TF / 靶基因，避免错误进入矩阵。"""
    if table.empty:
        return table.assign(valid=pd.Series(dtype=bool), issue=pd.Series(dtype=str))
    out = table.copy()
    issues = []
    for _, row in out.iterrows():
        problems = []
        if row["tf_id"] not in tf_ids:
            problems.append("tf_not_in_member_table")
        if row["target_gene"] not in target_ids:
            problems.append("target_not_in_input")
        if int(row["confidence"]) == 0:
            problems.append("unknown_evidence_type")
        issues.append(";".join(problems))
    out["issue"] = issues
    out["valid"] = out["issue"] == ""
    return out


def matrix(table: pd.DataFrame, tf_ids: list[str], target_ids: list[str]) -> pd.DataFrame:
    """生成 TF × target 的证据矩阵（仅统计直接证据）。"""
    records = table[table.get("valid", False) == True] if not table.empty else table  # noqa: E712
    direct = records[records["evidence_type"].isin(DIRECT_TYPES)] if not records.empty else records
    rows = []
    for tf in tf_ids:
        for target in target_ids:
            hit = direct[(direct["tf_id"] == tf) & (direct["target_gene"] == target)] \
                if not direct.empty else direct
            types = sorted(set(hit["evidence_type"])) if not hit.empty else []
            rows.append({
                "tf_id": tf,
                "target_gene": target,
                "n_records": len(hit),
                "evidence_types": ";".join(types),
                "max_confidence": int(hit["confidence"].max()) if not hit.empty else 0,
                "pmids": ";".join(sorted({p for p in hit["pmid"] if p})) if not hit.empty else "",
                "has_direct_evidence": bool(types),
            })
    return pd.DataFrame(rows)


def summarise(records: pd.DataFrame, tf_ids: list[str], target_ids: list[str]) -> tuple[pd.DataFrame, pd.DataFrame]:
    """TF 维度与靶基因维度的证据汇总。"""
    direct = records[(records.get("valid", False) == True)
                     & (records["evidence_type"].isin(DIRECT_TYPES))] if not records.empty else records
    tf_rows, target_rows = [], []
    for tf in tf_ids:
        hit = direct[direct["tf_id"] == tf] if not direct.empty else direct
        tf_rows.append({
            "tf_id": tf,
            "n_targets_supported": hit["target_gene"].nunique() if not hit.empty else 0,
            "evidence_types": ";".join(sorted(set(hit["evidence_type"]))) if not hit.empty else "",
            "max_confidence": int(hit["confidence"].max()) if not hit.empty else 0,
        })
    for target in target_ids:
        hit = direct[direct["target_gene"] == target] if not direct.empty else direct
        target_rows.append({
            "target_gene": target,
            "n_tfs_supported": hit["tf_id"].nunique() if not hit.empty else 0,
            "evidence_types": ";".join(sorted(set(hit["evidence_type"]))) if not hit.empty else "",
            "max_confidence": int(hit["confidence"].max()) if not hit.empty else 0,
        })
    return pd.DataFrame(tf_rows), pd.DataFrame(target_rows)
