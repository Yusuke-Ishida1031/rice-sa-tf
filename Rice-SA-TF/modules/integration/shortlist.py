"""实验候选短名单。

规则（全部来自当前排名/配置，不再硬编码家族）
- 只从综合排名 Tier1/Tier2 家族的成员中选；
- 必须有共表达支持（|r| >= 阈值，FDR <= 阈值）；先过滤显著性、再去重
  （每个 TF×target 保留 |r| 最大的显著行，避免不显著行覆盖显著行）；
- 结合证据只接受 B/C 级（A 级当前不可得，D 级不入选）；
- 每个目标基因最多 max_per_target 个、同一家族最多 max_per_family 个；
- 目标内排序键（三级，逐级比较）：① 靶标级 PWM 命中（target > family），
  ② 正相关（激活方向），③ 综合分。负相关候选保留但标注方向，不静默混排。
"""
from __future__ import annotations

import numpy as np
import pandas as pd


def _binding_text(tier: str, level: str) -> str:
    if level == "target":
        return "B 级（该靶标启动子有 PWM 命中）"
    if level == "family":
        return "B 级（仅家族级 PWM，该靶标未命中）"
    if level == "element":
        return "C 级（仅通用顺式元件）"
    return "无 motif 证据"


def build(member_ranking: pd.DataFrame, correlations: pd.DataFrame,
          target_ids: list[str], target_names: dict[str, str],
          family_tiers: dict[str, int] | None = None,
          max_per_target: int = 3, max_per_family: int = 1,
          min_abs_r: float = 0.6, max_fdr: float = 0.05,
          prefer_positive: bool = True,
          target_pwm_pairs: set[tuple[str, str]] | None = None) -> pd.DataFrame:
    """生成实验候选短名单。

    target_pwm_pairs: {(target_gene, tf_family)}，来自 family_target_evidence.tsv，
    表示该家族在该靶标启动子上确有达到阈值的 PWM 命中。
    B 级只是“家族有 PWM”，并不保证命中这个靶标；因此新增
    binding_evidence_level（target / family / element / none），
    只有 target 级才能在表里写成“结合证据”。
    """
    family_tiers = family_tiers or {}
    target_pwm_pairs = target_pwm_pairs or set()
    if member_ranking.empty or correlations.empty:
        return pd.DataFrame()

    table = correlations.copy()
    if "abs_r" not in table.columns:
        table["abs_r"] = table["r"].abs()
    # v2.5 修复：先按阈值过滤、再去重。此前先按 |r| 去重再过滤，
    # 当 Pearson 行 |r| 更大但 FDR 超阈值、Spearman 行显著时，显著行会被
    # 不显著行在去重时覆盖、随后整对被静默丢弃。
    table = table[(table["abs_r"] >= min_abs_r) & (table["fdr"] <= max_fdr)]
    if "method" in table.columns:
        table = table.sort_values("abs_r", ascending=False)
        table = table.drop_duplicates(subset=["tf_member_id", "target_gene"], keep="first")

    members = member_ranking.set_index("gene_id")
    rows = []
    for target in target_ids:
        pairs = table[table["target_gene"] == target]
        if pairs.empty:
            continue
        candidates = []
        for _, pair in pairs.iterrows():
            tf_id = pair["tf_member_id"]
            if tf_id not in members.index:
                continue
            member = members.loc[tf_id]
            if isinstance(member, pd.DataFrame):
                member = member.iloc[0]
            family = str(member["tf_family"])
            tier = int(family_tiers.get(family, 3))
            if tier > 2:
                continue
            binding = str(member.get("binding_tier", "D"))
            if binding not in {"B", "C"}:
                continue
            r = float(pair.get("r", np.nan))
            target_level = (target, family) in target_pwm_pairs
            if target_level:
                evidence_level = "target"
            elif binding == "B":
                evidence_level = "family"
            elif binding == "C":
                evidence_level = "element"
            else:
                evidence_level = "none"
            # 病原响应三档：responsive（FDR≤0.05 且 |log2FC|≥阈值）、
            # weak（FDR 达标但效应量不足）、none（无统计学响应证据）
            pathogen_fdr = pd.to_numeric(member.get("pathogen_fdr"), errors="coerce")
            if bool(member.get("pathogen_significant")):
                pathogen_label = "responsive"
            elif pd.notna(pathogen_fdr) and float(pathogen_fdr) <= 0.05:
                pathogen_label = "weak"
            else:
                pathogen_label = "none"
            score = (0.45 * float(pair["abs_r"])
                     + 0.25 * (float(member.get("provisional_score") or 0) / 100.0)
                     - 0.15 * (tier - 1)
                     + (0.15 if r > 0 else 0.0)
                     + (0.10 if target_level else 0.0))
            candidates.append({
                "target_gene": target,
                "target_name": target_names.get(target, ""),
                "tf_id": tf_id,
                "tf_family": family,
                "subfamily": member.get("subfamily", "") or "",
                "family_tier": tier,
                "binding_tier": binding,
                "binding_evidence_level": evidence_level,
                "binding_target_hit": bool(target_level),
                "coexpression_r": round(r, 3),
                "coexpression_direction": "positive" if r > 0 else "negative",
                "coexpression_fdr": float(pair.get("fdr", np.nan)),
                "pathogen_log2fc": member.get("pathogen_log2fc"),
                "pathogen_fdr": member.get("pathogen_fdr"),
                "pathogen_evidence": pathogen_label,
                "provisional_score": member.get("provisional_score"),
                "_rank": score,
            })
        if not candidates:
            continue
        candidates.sort(key=lambda row: row["_rank"], reverse=True)
        # 每个目标内：靶标级 PWM 命中优先，其次正相关，再按综合分
        if prefer_positive:
            candidates.sort(
                key=lambda row: (row["binding_target_hit"], row["coexpression_r"] > 0,
                                 row["_rank"]),
                reverse=True,
            )
        picked, per_family = [], {}
        for item in candidates:
            if per_family.get(item["tf_family"], 0) >= max_per_family:
                continue
            picked.append(item)
            per_family[item["tf_family"]] = per_family.get(item["tf_family"], 0) + 1
            if len(picked) >= max_per_target:
                break
        for item in picked:
            item.pop("_rank", None)
            item["evidence_summary"] = (
                f"共表达 r={item['coexpression_r']:.2f}（{item['coexpression_direction']}，"
                f"FDR={item['coexpression_fdr']:.1e}）；"
                f"{_binding_text(item['binding_tier'], item['binding_evidence_level'])}；"
                f"Tier{item['family_tier']}；病原响应={item['pathogen_evidence']}"
                f"（log2FC={item['pathogen_log2fc']}）"
            )
            item["suggested_validation"] = "Y1H → EMSA → Dual-LUC（按间接证据优先）"
            rows.append(item)

    if not rows:
        return pd.DataFrame()
    out = pd.DataFrame(rows)
    # 排序键：每个靶标内按暂定综合分降序，保证 shortlist_rank 与候选强弱单调一致
    out = out.sort_values(["target_gene", "provisional_score"],
                          ascending=[True, False]).reset_index(drop=True)
    out.insert(0, "shortlist_rank", np.arange(1, len(out) + 1))
    return out
