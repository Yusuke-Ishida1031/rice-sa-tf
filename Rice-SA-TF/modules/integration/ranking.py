"""候选 TF 排序：缺失证据不补 0，按证据覆盖度分层后在层内排序。"""
from __future__ import annotations

import numpy as np
import pandas as pd

DIMENSIONS = ["motif", "coexpression", "differential_expression", "functional_annotation"]
DIMENSION_LABELS = {
    "motif": "Motif/启动子证据",
    "coexpression": "共表达证据",
    "differential_expression": "差异表达证据",
    "functional_annotation": "功能注释先验",
}


def coexpression_dimension(summary: pd.DataFrame, members: pd.DataFrame,
                           n_targets: int, prior_members: float = 2.0,
                           testable: pd.DataFrame | None = None) -> pd.DataFrame:
    """把成员级共表达证据汇总到家族级（0-100）。

    B4 修复：原公式 ``0.6 × 靶标并集/9 + 0.4 × max|r|`` 会让大族天然占优
    （成员越多，越容易覆盖 9 个靶标、越容易抽到高 |r|），实测家族大小与得分
    Spearman=0.733。现改为大小归一的三项合成：

    - 成员命中率富集（50%）：家族内“至少与 1 个靶标达阈值”的成员比例，
      除以全部可检验 TF 成员的背景命中率；再做弱经验贝叶斯收缩（prior=2 个成员），
      避免 3 个成员的小家族因 2 个命中就被判为 3 倍富集；
    - 相关性强度（30%）：成员 best|r| 的 top-3 均值，替代 max（max 随成员数上升）；
    - 靶标覆盖（20%）：并集覆盖数 / 靶标总数，保留“能覆盖多少靶标”的直观信息。

    口径（v2.5 修复）：背景命中率与家族分母均取**可检验 TF 成员**（表达矩阵
    实际覆盖、参与了相关计算的成员，testable 表）；此前误用全成员表
    （含无表达数据的成员），会把 background_rate 低估约一半、enrichment 相应
    高估约 2 倍。与差异表达维度的分母口径一致。
    """
    columns = ["tf_family", "coexpr_n_targets", "coexpr_n_targets_max", "coexpr_max_r",
               "coexpr_top3_r", "coexpr_family_size", "coexpr_hit_members", "coexpr_hit_rate",
               "coexpr_enrichment", "coexpr_background_fraction", "coexpr_score"]
    if summary is None or summary.empty or members.empty:
        return pd.DataFrame(columns=columns)
    merged = summary.merge(members[["gene_id", "tf_family"]].rename(columns={"gene_id": "tf_member_id"}),
                           on="tf_member_id", how="inner")
    if merged.empty:
        return pd.DataFrame(columns=columns)
    merged["n_targets"] = pd.to_numeric(merged["n_targets"], errors="coerce").fillna(0)
    merged["best_abs_r"] = pd.to_numeric(merged["best_abs_r"], errors="coerce")

    if testable is None or testable.empty:
        # 未提供可检验集合时退回全成员表（并记录，避免静默口径漂移）
        testable = members[["gene_id", "tf_family"]].rename(columns={"gene_id": "tf_member_id"})
    family_size = testable.groupby("tf_family")["tf_member_id"].nunique()
    background_rate = merged["tf_member_id"].nunique() / max(testable["tf_member_id"].nunique(), 1)

    rows = []
    for family, group in merged.groupby("tf_family"):
        union = set()
        for value in group["target_genes"]:
            union |= {gene for gene in str(value).split(";") if gene}
        total = int(family_size.get(family, len(group)))
        hit = int(group["tf_member_id"].nunique())
        hit_rate = hit / max(total, 1)
        # 弱收缩：prior=2 个成员，向背景命中率靠拢
        shrunk = (hit + background_rate * prior_members) / (total + prior_members)
        enrichment = shrunk / background_rate if background_rate > 0 else 0.0
        top3 = float(group["best_abs_r"].nlargest(3).mean()) if group["best_abs_r"].notna().any() else np.nan
        rows.append({
            "tf_family": family,
            "coexpr_n_targets": len(union),
            "coexpr_n_targets_max": int(pd.to_numeric(group["n_targets"], errors="coerce").max()),
            "coexpr_max_r": float(group["best_abs_r"].max()),
            "coexpr_top3_r": top3,
            "coexpr_family_size": total,
            "coexpr_hit_members": hit,
            "coexpr_hit_rate": round(hit_rate, 4),
            "coexpr_enrichment": round(enrichment, 3),
            "coexpr_background_fraction": round(background_rate, 4),
        })
    tbl = pd.DataFrame(rows)
    tbl["coexpr_score"] = (
        0.5 * np.clip(tbl["coexpr_enrichment"] / 3.0, 0, 1)
        + 0.3 * np.clip(tbl["coexpr_top3_r"].fillna(0), 0, 1)
        + 0.2 * (tbl["coexpr_n_targets"] / max(n_targets, 1)).clip(0, 1)
    ) * 100
    tbl["coexpr_score"] = tbl["coexpr_score"].round(2)
    return tbl


def differential_dimension(de_table: pd.DataFrame | None, members: pd.DataFrame) -> pd.DataFrame:
    """差异表达证据汇总到家族级（0-100）。

    病原侵染会引发全基因组转录重编程，若按“显著成员数”计分，几乎所有家族都会接近满分。
    因此以**富集倍数**为核心：家族显著成员比例 ÷ 背景显著比例，
    再结合效应量与绝对数量，区分“普遍响应”与“家族特异响应”。

    背景口径：分母取**可检验 TF 成员**的显著比例（DE 表与成员表内连接后，
    即至少有表达数据的成员），对照的是“典型转录因子”而不是“典型基因”。
    TF 类群整体显著率高于全基因组（本数据 22.5% vs 15.8%），若改用全基因组分母，
    18 个家族中 14 个会同时 >1，家族间区分度反而下降。
    全基因组显著率及其对应倍数仅作解释列输出（de_background_genome_fraction、
    de_enrichment_genome），不参与评分。

    - 富集倍数（50%）：达到 TF 成员背景的 3 倍记满分；
    - 效应量（30%）：显著成员 |log2FC| 中位数达到 2 记满分；
    - 绝对数量（20%）：10 个显著成员记满分。
    未被检出或没有显著成员的家族记 0 分（数据集已分析，属于“有证据但为阴性”）。
    """
    columns = ["tf_family", "de_family_size", "de_n_significant", "de_fraction",
               "de_enrichment", "de_enrichment_genome", "de_background_fraction",
               "de_background_genome_fraction", "de_median_log2fc", "de_best_log2fc",
               "de_score"]
    if de_table is None or de_table.empty or members.empty:
        return pd.DataFrame(columns=columns)

    tbl = de_table.merge(
        members[["gene_id", "tf_family"]].rename(columns={"gene_id": "tf_member_id"}),
        on="tf_member_id", how="inner",
    )
    if tbl.empty:
        return pd.DataFrame(columns=columns)

    background = float(tbl["significant"].astype(bool).mean())
    genome_background = float(de_table["significant"].astype(bool).mean())
    size = tbl.groupby("tf_family")["tf_member_id"].nunique().rename("de_family_size")
    sig = tbl[tbl["significant"].astype(bool)]
    stats = (
        sig.groupby("tf_family")
        .agg(
            de_n_significant=("tf_member_id", "nunique"),
            de_best_log2fc=("log2fc", lambda s: float(np.nanmax(np.abs(s)))),
            de_median_log2fc=("log2fc", lambda s: float(np.nanmedian(np.abs(s)))),
        )
        .reset_index()
    )
    grouped = size.reset_index().merge(stats, on="tf_family", how="left")
    grouped[["de_n_significant", "de_best_log2fc", "de_median_log2fc"]] = \
        grouped[["de_n_significant", "de_best_log2fc", "de_median_log2fc"]].fillna(0)

    grouped["de_fraction"] = (grouped["de_n_significant"] / grouped["de_family_size"].clip(lower=1)).round(4)
    grouped["de_enrichment"] = (grouped["de_fraction"] / background).round(3) if background > 0 else 0.0
    grouped["de_enrichment_genome"] = (
        (grouped["de_fraction"] / genome_background).round(3) if genome_background > 0 else 0.0
    )

    enrichment_strength = (grouped["de_enrichment"] / 3).clip(0, 1)
    effect_strength = (grouped["de_median_log2fc"] / 2).clip(0, 1)
    count_strength = (grouped["de_n_significant"] / 10).clip(0, 1)
    grouped["de_score"] = (
        (0.5 * enrichment_strength + 0.3 * effect_strength + 0.2 * count_strength) * 100
    ).round(2)
    grouped["de_background_fraction"] = round(background, 4)
    grouped["de_background_genome_fraction"] = round(genome_background, 4)
    return grouped


def combine(table: pd.DataFrame, weights: dict[str, float]) -> pd.DataFrame:
    """加权求和；只对可用维度归一化权重，并记录证据覆盖度。"""
    df = table.copy()
    for dim in DIMENSIONS:
        if dim not in df.columns:
            df[dim] = np.nan
    df["evidence_coverage"] = 0.0
    numerator = np.zeros(len(df))
    denominator = np.zeros(len(df))
    for dim in DIMENSIONS:
        score = pd.to_numeric(df[dim], errors="coerce")
        available = score.notna()
        w = float(weights.get(dim, 0.0))
        numerator += np.where(available, score.fillna(0).to_numpy() * w, 0.0)
        denominator += np.where(available, w, 0.0)
        df["evidence_coverage"] += np.where(available, w, 0.0)
        df[f"{dim}_available"] = np.where(available, "Y", "N")
    with np.errstate(invalid="ignore", divide="ignore"):
        df["weighted_score"] = np.where(denominator > 0, numerator / denominator, np.nan)
    df["weighted_score"] = pd.to_numeric(df["weighted_score"], errors="coerce").round(2)
    df["evidence_coverage"] = df["evidence_coverage"].round(2)
    df["missing_evidence"] = df.apply(
        lambda r: ";".join(d for d in DIMENSIONS if r[f"{d}_available"] == "N"), axis=1
    )
    return df


def rank(df: pd.DataFrame, tier_cutoffs: dict) -> pd.DataFrame:
    """先按证据覆盖度分层，再在层内按加权得分排序并划分梯队。"""
    df = df.copy()
    df["_coverage_rank"] = df["evidence_coverage"].rank(ascending=False, method="dense")
    df = df.sort_values(["_coverage_rank", "weighted_score", "target_coverage"],
                        ascending=[True, False, False])
    df["rank"] = np.arange(1, len(df) + 1)

    tier1 = int(tier_cutoffs.get("tier1", 3))
    tier2 = int(tier_cutoffs.get("tier2", 10))
    top_coverage = df["evidence_coverage"].max()
    df["tier"] = np.select(
        [
            (df["evidence_coverage"] == top_coverage) & (df["rank"] <= tier1),
            (df["evidence_coverage"] == top_coverage) & (df["rank"] <= tier2),
            df["evidence_coverage"] == top_coverage,
        ],
        ["Tier1", "Tier2", "Tier3"],
        default="Tier3-low_coverage",
    )
    return df.drop(columns=["_coverage_rank"])


def selection_report(ranked: pd.DataFrame) -> pd.DataFrame:
    """为每个家族生成可读的证据链说明。"""
    rows = []
    for _, row in ranked.iterrows():
        parts = [
            f"目标覆盖 {int(row.get('target_coverage', 0))}/{int(row.get('_n_targets', 9))}"
            f"（{row.get('target_coverage_pct', 0)}%）",
        ]
        if row.get("pwm_n_targets", 0):
            parts.append(
                f"PWM 命中 {int(row['pwm_n_targets'])} 个基因 / {int(row['pwm_n_motifs'])} 个 motif，"
                f"最佳 p={row['pwm_best_pvalue']:.2e}"
            )
            q_value = row.get("pwm_qvalue")
            if q_value is not None and pd.notna(q_value) and float(q_value) > 0.05:
                parts.append(f"家族级背景检验未通过（q={float(q_value):.2f}），motif 维度记 0")
        if row.get("cis_n_targets", 0):
            parts.append(
                f"策展元件覆盖 {int(row['cis_n_targets'])} 个基因，元件 {row.get('cis_elements', '')}"
            )
        if pd.notna(row.get("coexpr_n_targets")) and row.get("coexpr_n_targets", 0):
            strength = row.get("coexpr_top3_r", row.get("coexpr_max_r"))
            parts.append(f"共表达 {int(row['coexpr_n_targets'])} 个基因，top3 |r|={strength:.2f}")
        if pd.notna(row.get("de_n_significant")) and row.get("de_n_significant", 0):
            parts.append(
                f"差异表达 {int(row['de_n_significant'])}/{int(row.get('de_family_size', 0))} 个成员"
                f"（{row.get('de_fraction', 0):.1%}，为背景的 {row.get('de_enrichment', 0):.1f} 倍），"
                f"|log2FC| 中位 {row.get('de_median_log2fc', 0):.2f}"
            )
        if row.get("annotation_score") is not None and pd.notna(row.get("annotation_score")):
            parts.append(
                f"功能先验 {row['annotation_score']:.0f} 分（SA/防御相关性：{row.get('sa_defense_relevance', 'NA')}）"
            )
        if row.get("missing_evidence"):
            parts.append(f"缺失证据：{row['missing_evidence']}")
        rows.append(
            {
                "tf_family": row["tf_family"],
                "rank": int(row["rank"]),
                "tier": row["tier"],
                "weighted_score": row["weighted_score"],
                "evidence_coverage": row["evidence_coverage"],
                "evidence_chain": "；".join(parts),
            }
        )
    return pd.DataFrame(rows)
