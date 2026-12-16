"""成员级（具体 LOC_Os）暂定候选评分。

设计原则
- 家族级 motif 证据不能原样复制给所有成员：W-box 只说明"可能存在 WRKY 结合"，
  不足以让 103 个 WRKY 成员都获得相同的成员级结合分；
- 因此引入结合证据分级，并按分级对家族分打折：
    A 成员特异性 PWM + 可靠位点 —— 当前 JASPAR 矩阵不区分水稻成员，暂不可得；
    B 家族特异性 PWM，无法区分成员 —— 按 0.6 折减；
    C 仅通用顺式元件（AAAG / W-box 等）—— 按 0.2 折减；
    D 无 motif 证据 —— 0 分，记为未支持；
- 四维暂定权重按 0.30/0.20/0.15/0.15 归一化到 0.80，SA 维度暂不计分。
"""
from __future__ import annotations

import numpy as np
import pandas as pd

# 原五维权重（SA 维度暂缺）
WEIGHTS_FULL = {"binding": 0.30, "coexpression": 0.20, "pathogen": 0.15,
                "sa_response": 0.20, "annotation": 0.15}
WEIGHTS_PROVISIONAL = {k: v for k, v in WEIGHTS_FULL.items() if k != "sa_response"}
PROVISIONAL_TOTAL = sum(WEIGHTS_PROVISIONAL.values())

# 成员级主分：结合证据是家族级、无法区分成员，只作为门控/注释，不进入成员分。
# 否则 0.30 权重对所有成员恒为 0，会把分数整体稀释，造成“四维”假象。
WEIGHTS_MEMBER = {"coexpression": 0.20, "pathogen": 0.15, "annotation": 0.15}
MEMBER_TOTAL = sum(WEIGHTS_MEMBER.values())

TIER_FACTOR = {"A": 1.0, "B": 0.6, "C": 0.2, "D": 0.0}
TIER_LABEL = {
    "A": "成员特异性 PWM + 位点支持",
    "B": "家族特异性 PWM，不能区分成员",
    "C": "仅通用顺式元件",
    "D": "无 motif 证据",
}


def binding_tier(family_row: dict) -> str:
    if float(family_row.get("pwm_n_targets") or 0) > 0:
        return "B"
    if float(family_row.get("cis_n_targets") or 0) > 0:
        return "C"
    return "D"


def _pathogen_score(log2fc, fdr) -> tuple[float, str]:
    if pd.isna(log2fc) or pd.isna(fdr):
        return np.nan, "no_expression_data"
    strength = min(1.0, abs(float(log2fc)) / 2.0)
    confidence = 1.0 - float(fdr)
    return round(100 * strength * max(0.0, confidence), 2), ""


def rank_members(members: pd.DataFrame, family_table: pd.DataFrame,
                 coexpr_summary: pd.DataFrame, de_table: pd.DataFrame,
                 priors: pd.DataFrame, target_ids: list[str]) -> pd.DataFrame:
    """生成成员级暂定排序表。"""
    df = members.copy()
    if "subfamily" not in df.columns:
        df["subfamily"] = ""
    df["subfamily"] = df["subfamily"].fillna("")

    fam = family_table.set_index("tf_family")
    prior = priors.set_index("family")["prior_score"].to_dict() if not priors.empty else {}

    coexpr = {}
    if coexpr_summary is not None and not coexpr_summary.empty:
        for _, row in coexpr_summary.iterrows():
            coexpr[row["tf_member_id"]] = row

    de = {}
    if de_table is not None and not de_table.empty:
        for _, row in de_table.iterrows():
            de[row["tf_member_id"]] = row

    n_targets = max(len(target_ids), 1)
    rows = []
    for _, member in df.iterrows():
        gid = member["gene_id"]
        family = member["tf_family"]
        if family not in fam.index:
            continue
        frow = fam.loc[family]
        if isinstance(frow, pd.DataFrame):
            frow = frow.iloc[0]

        tier = binding_tier(frow.to_dict())
        family_motif = float(pd.to_numeric(frow.get("motif_score"), errors="coerce") or 0)
        binding_score = round(family_motif * TIER_FACTOR[tier], 2)

        c = coexpr.get(gid)
        if c is not None:
            coverage = min(1.0, float(c.get("n_targets", 0)) / n_targets)
            coexpr_score = round((0.6 * coverage + 0.4 * min(1.0, float(c.get("best_abs_r", 0)))) * 100, 2)
            coexpr_genes = str(c.get("target_genes", ""))
        else:
            coexpr_score = np.nan
            coexpr_genes = ""

        d = de.get(gid)
        if d is not None:
            pathogen_score, note = _pathogen_score(d.get("log2fc"), d.get("fdr"))
            pathogen_fc = d.get("log2fc")
            pathogen_fdr = d.get("fdr")
            significant = bool(d.get("significant", False))
        else:
            pathogen_score, note = np.nan, "no_expression_data"
            pathogen_fc = pathogen_fdr = np.nan
            significant = False

        prior_family = "TGA" if (str(member.get("subfamily", "")) == "TGA" and "TGA" in prior) else family
        annotation_score = float(prior.get(prior_family, np.nan))

        numerator = 0.0
        denominator = 0.0
        for key, value, weight in (
            ("coexpression", coexpr_score, WEIGHTS_MEMBER["coexpression"]),
            ("pathogen", pathogen_score, WEIGHTS_MEMBER["pathogen"]),
            ("annotation", annotation_score, WEIGHTS_MEMBER["annotation"]),
        ):
            if pd.notna(value):
                numerator += float(value) * weight
                denominator += weight
        composite = round(numerator / denominator, 2) if denominator > 0 else np.nan

        # 旧四维分数（含 binding）仅作敏感性对照，不再作为主分
        num4, den4 = 0.0, 0.0
        for value, weight in ((binding_score, WEIGHTS_PROVISIONAL["binding"]),
                              (coexpr_score, WEIGHTS_PROVISIONAL["coexpression"]),
                              (pathogen_score, WEIGHTS_PROVISIONAL["pathogen"]),
                              (annotation_score, WEIGHTS_PROVISIONAL["annotation"])):
            if pd.notna(value):
                num4 += float(value) * weight
                den4 += weight
        composite_with_binding = round(num4 / den4, 2) if den4 > 0 else np.nan

        missing = [k for k, v in (("coexpression", coexpr_score), ("pathogen", pathogen_score),
                                  ("annotation", annotation_score)) if pd.isna(v)]
        if tier == "D":
            binding_status = "no_motif_evidence"
        elif binding_score <= 0:
            binding_status = "family_motif_zeroed_by_background"
        else:
            binding_status = "available"

        rows.append({
            "gene_id": gid,
            "tf_family": family,
            "subfamily": member.get("subfamily", ""),
            "binding_tier": tier,
            "binding_tier_label": TIER_LABEL[tier],
            "binding_status": binding_status,
            "binding_score": binding_score,
            "family_motif_score": round(family_motif, 2),
            "coexpression_score": coexpr_score,
            "coexpression_targets": coexpr_genes,
            "pathogen_score": pathogen_score,
            "pathogen_log2fc": pathogen_fc,
            "pathogen_fdr": pathogen_fdr,
            "pathogen_significant": significant,
            "annotation_score": annotation_score,
            "provisional_score": composite,
            "provisional_score_with_binding": composite_with_binding,
            "evidence_coverage": round(denominator / MEMBER_TOTAL, 2),
            "n_dimensions_used": 3 - len(missing),
            "missing_evidence": ";".join(missing),
            "membership_source": member.get("membership_source", ""),
            "annotation": member.get("annotation", ""),
        })

    table = pd.DataFrame(rows)
    if table.empty:
        return table
    # 先按“有 motif 支持”分层，再按证据覆盖度、分数排序：
    # 无 motif 家族（NAC 等）的成员不应因为注释分高而排到有结合证据的成员之前。
    table["motif_supported"] = table["binding_tier"].isin(["B", "C"])
    table = table.sort_values(["motif_supported", "n_dimensions_used", "provisional_score",
                               "coexpression_score"],
                              ascending=[False, False, False, False])
    # provisional_rank 是“筛选名次”（先按是否有 motif 支持、再按维度数），
    # 与暂定总分并非单调；score_rank 才是按分数本身的名次。两者都保留，报告里分开标注。
    table["provisional_rank"] = np.arange(1, len(table) + 1)
    score_rank = table["provisional_score"].rank(ascending=False, method="first")
    table["score_rank"] = score_rank.fillna(len(table) + 1).astype(int)
    full = table["n_dimensions_used"] >= 3
    top = table.loc[full & table["motif_supported"], "provisional_score"].quantile(0.9) \
        if (full & table["motif_supported"]).any() else np.nan
    table["provisional_tier"] = np.where(
        full & table["motif_supported"] & (table["provisional_score"] >= top),
        "Tier1-provisional",
        np.where(full, "Tier2-provisional", "Tier3-provisional"),
    )
    return table.reset_index(drop=True)


def provenance(table: pd.DataFrame, dataset: str, coexpr_dataset: str = "") -> pd.DataFrame:
    """证据来源表：改评分公式时可复用，无需重跑分析。"""
    columns = ["gene_id", "tf_family", "subfamily", "membership_source", "annotation",
               "binding_tier", "binding_status", "binding_score", "pwm_dataset",
               "coexpression_dataset", "coexpression_targets", "pathogen_dataset",
               "pathogen_log2fc", "pathogen_fdr", "sa_response", "n_dimensions_used",
               "missing_evidence", "provisional_score", "provisional_score_with_binding",
               "provisional_rank", "score_rank", "final_rank"]
    out = table.copy()
    out["pwm_dataset"] = "JASPAR 2024 CORE plants (family-level motif)"
    out["coexpression_dataset"] = coexpr_dataset
    out["pathogen_dataset"] = dataset
    out["sa_response"] = "NA"
    out["final_rank"] = "pending_SA_data"
    for column in columns:
        if column not in out.columns:
            out[column] = ""
    return out[columns]
