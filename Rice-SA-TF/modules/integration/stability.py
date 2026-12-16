"""排名稳定性分析：区分"数据支持"与"评分参数塑造"。

三个层次
1. 家族排名稳定性：多情景下的 Top5/Top10 频率、平均排名、标准差、最差排名；
2. 成员排名稳定性：具体 TF 在情景矩阵中的排名波动；
3. 证据结构：覆盖度与集中度（是否只依赖单一维度）。

情景维度
- 启动子窗口/掩蔽：2000、500、3000、2000_masked（来自 Module 3 场景证据）；
- 背景模型：raw（未校正）、genomic、promoter（两种校正系数）；
- 权重：baseline、balanced、expression_heavy + Dirichlet 随机扰动。

重要说明：这些是敏感性情景，不是统计重复；窗口与背景来自同一批基因组区域，彼此不独立。
"""
from __future__ import annotations

import numpy as np
import pandas as pd

DIMENSIONS = ["motif", "coexpression", "differential_expression", "functional_annotation"]

WEIGHT_LABELS = {
    "baseline": "基准权重",
    "balanced": "平衡权重",
    "expression_heavy": "表达偏重",
}


def weight_schemes(baseline: dict[str, float], n_dirichlet: int = 200,
                   alpha_scale: float = 15.0, seed: int = 20260101) -> dict[str, dict]:
    """生成权重情景；Dirichlet 以基准权重为均值，保证非负且和为 1。"""
    base = {k: float(baseline.get(k, 0.0)) for k in DIMENSIONS}
    total = sum(base.values()) or 1.0
    base = {k: v / total for k, v in base.items()}

    schemes = {
        "baseline": base,
        "balanced": {k: 0.25 for k in DIMENSIONS},
        "expression_heavy": {"motif": 0.15, "coexpression": 0.35,
                             "differential_expression": 0.35,
                             "functional_annotation": 0.15},
    }
    rng = np.random.default_rng(seed)
    alpha = np.array([max(base[k], 1e-3) * alpha_scale for k in DIMENSIONS])
    for i in range(n_dirichlet):
        draw = rng.dirichlet(alpha)
        schemes[f"dirichlet_{i:03d}"] = {k: float(draw[j]) for j, k in enumerate(DIMENSIONS)}
    return schemes


def motif_scores(evidence: pd.DataFrame, correction: dict | None, n_targets: int,
                 cis_weight: float = 0.25, cis_only_factor: float = 0.6,
                 pwm_only_factor: float = 1.0) -> pd.DataFrame:
    """由家族级聚合证据计算 motif 维度分数。"""
    if evidence is None or evidence.empty:
        return pd.DataFrame(columns=["tf_family", "motif_score", "pwm_score", "cis_score",
                                     "pwm_n_targets", "cis_n_targets", "motif_sources"])
    df = evidence.copy()
    for column in ("pwm_n_targets", "cis_n_targets", "cis_total_hits", "pwm_n_motifs"):
        if column not in df.columns:
            df[column] = 0
        df[column] = pd.to_numeric(df[column], errors="coerce").fillna(0)
    df["pwm_best_pvalue"] = pd.to_numeric(df.get("pwm_best_pvalue"), errors="coerce")

    coverage_pwm = df["pwm_n_targets"] / max(n_targets, 1)
    significance = np.clip(-np.log10(df["pwm_best_pvalue"].fillna(1.0)) / 8.0, 0, 1)
    df["pwm_score"] = np.where(df["pwm_n_targets"] > 0,
                               (0.6 * coverage_pwm + 0.4 * significance) * 100, np.nan)

    coverage_cis = df["cis_n_targets"] / max(n_targets, 1)
    density = np.clip(df["cis_total_hits"] / max(n_targets, 1) / 5.0, 0, 1)
    df["cis_score"] = np.where(df["cis_n_targets"] > 0,
                               (0.6 * coverage_cis + 0.4 * density) * 100, np.nan)

    if correction:
        pwm_map = correction.get("pwm", {})
        cis_map = correction.get("cis", {})
        pwm_default = float(np.median(list(pwm_map.values()))) if pwm_map else 1.0
        cis_default = float(np.median(list(cis_map.values()))) if cis_map else 1.0
        pwm_corr = df["tf_family"].map(pwm_map).fillna(pwm_default)
        cis_corr = df["tf_family"].map(cis_map).fillna(cis_default)
        df.loc[df["pwm_score"].isna(), "pwm_score"] = np.nan
        df["pwm_score"] = df["pwm_score"] * pwm_corr
        df["cis_score"] = df["cis_score"] * cis_corr

    both = df["pwm_score"].notna() & df["cis_score"].notna()
    only_pwm = df["pwm_score"].notna() & df["cis_score"].isna()
    only_cis = df["pwm_score"].isna() & df["cis_score"].notna()
    df["motif_score"] = np.nan
    df.loc[both, "motif_score"] = ((1 - cis_weight) * df.loc[both, "pwm_score"]
                                   + cis_weight * df.loc[both, "cis_score"])
    df.loc[only_pwm, "motif_score"] = pwm_only_factor * df.loc[only_pwm, "pwm_score"]
    df.loc[only_cis, "motif_score"] = cis_only_factor * df.loc[only_cis, "cis_score"]
    df["motif_sources"] = np.select([both, only_pwm, only_cis],
                                    ["PWM+cis_element", "PWM_only", "cis_element_only"],
                                    default="none")
    return df[["tf_family", "motif_score", "pwm_score", "cis_score",
               "pwm_n_targets", "cis_n_targets", "motif_sources"]]


def combine_and_rank(families: pd.DataFrame, dims: pd.DataFrame, weights: dict) -> pd.DataFrame:
    """在给定权重下计算综合分与排名。"""
    df = families.merge(dims, on="tf_family", how="left")
    numerator = np.zeros(len(df))
    denominator = np.zeros(len(df))
    for dim in DIMENSIONS:
        values = pd.to_numeric(df[dim], errors="coerce")
        available = values.notna()
        weight = float(weights.get(dim, 0.0))
        numerator += np.where(available, values.fillna(0) * weight, 0.0)
        denominator += np.where(available, weight, 0.0)
    with np.errstate(invalid="ignore", divide="ignore"):
        df["weighted_score"] = np.where(denominator > 0, numerator / denominator, np.nan)
    df["evidence_coverage"] = denominator
    # 与主流程一致：先按证据覆盖度分层，再在层内按分数排序
    df = df.sort_values(["evidence_coverage", "weighted_score"],
                        ascending=[False, False]).reset_index(drop=True)
    df["rank"] = np.arange(1, len(df) + 1)
    return df[["tf_family", "weighted_score", "evidence_coverage", "rank"]]


def summarise(rank_long: pd.DataFrame, baseline_map: dict[str, int],
              top_n: int = 5, top_m: int = 10) -> pd.DataFrame:
    """把情景级排名汇总为稳定性指标。"""
    grouped = rank_long.groupby("tf_family")["rank"]
    table = pd.DataFrame({
        "n_scenarios": grouped.size(),
        "mean_rank": grouped.mean().round(2),
        "rank_sd": grouped.std(ddof=0).round(2),
        "worst_rank": grouped.max(),
        "best_rank": grouped.min(),
        "top5_frequency": rank_long.assign(hit=rank_long["rank"] <= top_n)
                                 .groupby("tf_family")["hit"].mean().round(3),
        "top10_frequency": rank_long.assign(hit=rank_long["rank"] <= top_m)
                                   .groupby("tf_family")["hit"].mean().round(3),
    }).reset_index()
    table["baseline_rank"] = table["tf_family"].map(baseline_map)
    table = table.sort_values(["top5_frequency", "mean_rank"], ascending=[False, True])
    return table.reset_index(drop=True)


def evidence_robustness(families: pd.DataFrame, dims: pd.DataFrame,
                        weights: dict) -> pd.DataFrame:
    """证据覆盖度与集中度：集中度高表示总分主要来自单一维度。"""
    df = families.merge(dims, on="tf_family", how="left")
    rows = []
    for _, row in df.iterrows():
        contributions = {}
        for dim in DIMENSIONS:
            value = row.get(dim)
            if pd.notna(value):
                contributions[dim] = float(value) * float(weights.get(dim, 0.0))
        total = sum(contributions.values())
        if total <= 0:
            concentration = np.nan
        else:
            concentration = round(max(contributions.values()) / total, 3)
        top_dim = max(contributions, key=contributions.get) if contributions else ""
        rows.append({
            "tf_family": row["tf_family"],
            "evidence_dimensions": len(contributions),
            "evidence_coverage_weight": round(
                sum(weights.get(d, 0.0) for d in contributions), 3),
            "concentration": concentration,
            "dominant_dimension": top_dim,
            "dimension_scores": ";".join(
                f"{d}={float(row[d]):.1f}" for d in DIMENSIONS if pd.notna(row.get(d))),
        })
    return pd.DataFrame(rows).sort_values(["evidence_dimensions", "concentration"],
                                          ascending=[False, True]).reset_index(drop=True)
