"""从各模块结果文件中收集证据，构造候选 TF 家族级证据表。"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

CORE_ELEMENT_TYPES = {"core"}


def load_pwm_evidence(path: str | Path) -> pd.DataFrame:
    """Module 3 的 PWM（FIMO/内置扫描）家族×目标基因证据。"""
    path = Path(path)
    if not path.exists() or path.stat().st_size == 0:
        return pd.DataFrame(
            columns=["tf_family", "gene_id", "n_motifs", "motif_ids", "best_pvalue",
                     "best_qvalue", "best_score", "best_distance_to_tss"]
        )
    df = pd.read_csv(path, sep="\t", encoding="utf-8-sig")
    return df if not df.empty else pd.DataFrame(
        columns=["tf_family", "gene_id", "n_motifs", "motif_ids", "best_pvalue",
                 "best_qvalue", "best_score", "best_distance_to_tss"]
    )


def _split_families(value: str, known: set[str] | None = None) -> list[str]:
    """把 'bZIP/TGA'、'bZIP/ WRKY' 这类复合注释拆成单一家族。

    若整个字符串本身就是已知家族（如 'AP2/ERF'），则保持完整不拆分。
    """
    text = str(value).strip()
    if not text:
        return []
    if known and text.lower() in {k.lower() for k in known}:
        return [text]
    parts = []
    for chunk in text.replace("/", ";").split(";"):
        chunk = chunk.strip()
        if chunk:
            parts.append(chunk)
    return parts


def load_cis_evidence(path: str | Path, target_ids: list[str],
                      exclude_core: bool = True,
                      known_families: set[str] | None = None) -> tuple[pd.DataFrame, pd.DataFrame]:
    """策展顺式元件证据，返回 (家族×基因覆盖表, 元件×基因计数表)。"""
    path = Path(path)
    empty = pd.DataFrame(columns=["tf_family", "gene_id", "cis_hits", "cis_elements"])
    if not path.exists():
        return empty, pd.DataFrame()
    counts = pd.read_excel(path, sheet_name="count_matrix")
    if exclude_core and "element_type" in counts.columns:
        counts = counts[~counts["element_type"].isin(CORE_ELEMENT_TYPES)]

    rows: list[dict] = []
    for _, element in counts.iterrows():
        families = _split_families(element.get("tf_family", ""), known_families)
        if not families:
            continue
        for gene_id in target_ids:
            if gene_id not in counts.columns:
                continue
            n = element.get(gene_id, 0)
            n = 0 if pd.isna(n) else int(n)
            if n <= 0:
                continue
            for family in families:
                rows.append(
                    {
                        "tf_family": family,
                        "gene_id": gene_id,
                        "element_id": element["element_id"],
                        "n_hits": n,
                    }
                )
    detail = pd.DataFrame(rows)
    if detail.empty:
        return empty, counts
    aggregated = (
        detail.groupby(["tf_family", "gene_id"])
        .agg(cis_hits=("n_hits", "sum"), cis_elements=("element_id", lambda s: ";".join(sorted(set(s)))))
        .reset_index()
    )
    return aggregated, counts


def load_priors(path: str | Path) -> pd.DataFrame:
    path = Path(path)
    if not path.exists():
        return pd.DataFrame(columns=["family", "prior_score", "sa_defense_relevance",
                                     "rationale", "source"])
    return pd.read_csv(path, sep="\t", encoding="utf-8-sig", dtype={"family": str}).fillna("")


def motif_dimension(pwm: pd.DataFrame, cis: pd.DataFrame, n_targets: int,
                    cis_weight: float = 0.25,
                    cis_only_factor: float = 0.6,
                    pwm_only_factor: float = 1.0,
                    pwm_correction: dict | None = None,
                    cis_correction: dict | None = None,
                    family_motif_counts: dict[str, int] | None = None,
                    pwm_qvalue: dict | None = None,
                    cis_qvalue: dict | None = None) -> pd.DataFrame:
    """计算每个家族的 motif 维度评分。

    PWM 层（权重 1-cis_weight）：0.6×目标覆盖度 + 0.4×显著性（-log10 p 归一到 8）
    cis 层（权重 cis_weight）：0.6×目标覆盖度 + 0.4×平均每启动子命中数（归一到 5）
    两层都可用时按权重合成；只有一层时使用该层并记录实际使用来源。
    仅策展元件支持（无 PWM 支持）时按 cis_only_factor 折减，避免 4-6 bp 简并元件
    在缺少序列层面显著性时被高估。

    覆盖度统一为「被覆盖的目标基因数 / 目标基因总数」（PWM 与 cis 两层同口径），
    不再以家族 motif 条数作分母：家族 motif 数量差异极大（WRKY 15 条、Dof 6 条），
    用总数归一化会把大族直接压到 0。motif 使用广度另列 pwm_motif_breadth
    （pwm_n_motifs / family_motif_counts），仅作诊断输出，不进入主分。
    """
    pwm_tbl = pd.DataFrame(columns=["tf_family", "pwm_n_targets", "pwm_n_motifs",
                                    "pwm_best_pvalue", "pwm_targets", "pwm_total_hits"])
    if not pwm.empty:
        pwm_tbl = (
            pwm.groupby("tf_family")
            .agg(
                pwm_n_targets=("gene_id", "nunique"),
                # motif_ids 是分号拼接串，必须拆开计数；nunique 会把整串当成一个 ID
                pwm_n_motifs=("motif_ids", lambda s: len({
                    m for value in s for m in str(value).split(";") if m.strip()
                })),
                pwm_best_pvalue=("best_pvalue", "min"),
                pwm_targets=("gene_id", lambda s: ";".join(sorted(set(s)))),
                pwm_total_hits=("n_motifs", "sum"),
            )
            .reset_index()
        )

    cis_tbl = pd.DataFrame(columns=["tf_family", "cis_n_targets", "cis_total_hits",
                                    "cis_targets", "cis_elements"])
    if not cis.empty:
        cis_tbl = (
            cis.groupby("tf_family")
            .agg(
                cis_n_targets=("gene_id", "nunique"),
                cis_total_hits=("cis_hits", "sum"),
                cis_targets=("gene_id", lambda s: ";".join(sorted(set(s)))),
                cis_elements=("cis_elements", "first"),
            )
            .reset_index()
        )

    merged = pwm_tbl.merge(cis_tbl, on="tf_family", how="outer")
    if merged.empty:
        return merged
    for col in ("pwm_n_targets", "cis_n_targets", "cis_total_hits", "pwm_n_motifs"):
        if col in merged.columns:
            merged[col] = merged[col].fillna(0).astype(int)
    merged["pwm_best_pvalue"] = pd.to_numeric(merged.get("pwm_best_pvalue"), errors="coerce")

    # 覆盖度统一用“被覆盖的目标基因比例”，不再用 motif 总数做分母。
    # 家族 motif 条数差异极大（WRKY 15 条、Dof 6 条），用总数归一化会把大族直接压到 0；
    # motif 使用广度另列 pwm_motif_breadth，作为诊断而不进入主分。
    coverage_pwm = merged["pwm_n_targets"] / max(n_targets, 1)
    if family_motif_counts:
        n_motifs_family = merged["tf_family"].map(family_motif_counts).fillna(1).astype(float)
        # 诊断列：家族 motif 使用率，不参与 pwm_score
        merged["pwm_motif_breadth"] = (merged["pwm_n_motifs"] / n_motifs_family).clip(0, 1)
    else:
        merged["pwm_motif_breadth"] = np.nan
    coverage_pwm = coverage_pwm.clip(0, 1)
    significance = np.clip(-np.log10(merged["pwm_best_pvalue"].fillna(1.0)) / 8.0, 0, 1)
    merged["pwm_score"] = np.where(
        merged["pwm_n_targets"] > 0,
        (0.6 * coverage_pwm + 0.4 * significance) * 100,
        np.nan,
    )

    coverage_cis = merged["cis_n_targets"] / max(n_targets, 1)
    density = np.clip(merged["cis_total_hits"] / max(n_targets, 1) / 5.0, 0, 1)
    merged["cis_score"] = np.where(
        merged["cis_n_targets"] > 0,
        (0.6 * coverage_cis + 0.4 * density) * 100,
        np.nan,
    )

    def _target_union(row) -> int:
        genes = set()
        for column in ("pwm_targets", "cis_targets"):
            value = row.get(column)
            if isinstance(value, str) and value:
                genes |= {g for g in value.split(";") if g}
        return len(genes)

    # 并集，而不是 max：MYB 的 PWM 3 个 + 元件 8 个实际覆盖 9 个
    merged["target_coverage"] = merged.apply(_target_union, axis=1)
    merged["target_coverage_pct"] = (merged["target_coverage"] / max(n_targets, 1) * 100).round(1)

    # 背景校正：C = max(0, min(1, log2 FE)) * (1 - q)
    # B2 修复：未进背景表的家族不再默认免罚（fillna(1.0)），
    # 改为取全表中位数校正作为默认惩罚；表为空时退化为免罚。
    merged["pwm_score_raw"] = merged["pwm_score"]
    merged["cis_score_raw"] = merged["cis_score"]
    merged["pwm_qvalue"] = merged["tf_family"].map(pwm_qvalue) if pwm_qvalue else np.nan
    merged["cis_qvalue"] = merged["tf_family"].map(cis_qvalue) if cis_qvalue else np.nan
    if pwm_correction:
        pwm_default = float(np.median(list(pwm_correction.values())))
        merged["pwm_correction"] = merged["tf_family"].map(pwm_correction).fillna(pwm_default)
    else:
        merged["pwm_correction"] = 1.0
    if cis_correction:
        cis_default = float(np.median(list(cis_correction.values())))
        merged["cis_correction"] = merged["tf_family"].map(cis_correction).fillna(cis_default)
    else:
        merged["cis_correction"] = 1.0
    merged.loc[merged["pwm_score_raw"].isna(), "pwm_correction"] = np.nan
    merged.loc[merged["cis_score_raw"].isna(), "cis_correction"] = np.nan
    merged["pwm_score"] = merged["pwm_score_raw"] * merged["pwm_correction"]
    merged["cis_score"] = merged["cis_score_raw"] * merged["cis_correction"]

    def _blend(pwm_values: pd.Series, cis_values: pd.Series) -> np.ndarray:
        both_mask = pwm_values.notna() & cis_values.notna()
        only_pwm_mask = pwm_values.notna() & cis_values.isna()
        only_cis_mask = pwm_values.isna() & cis_values.notna()
        scores = np.full(len(merged), np.nan)
        scores[both_mask] = (
            (1 - cis_weight) * pwm_values[both_mask] + cis_weight * cis_values[both_mask]
        )
        scores[only_pwm_mask] = pwm_only_factor * pwm_values[only_pwm_mask]
        scores[only_cis_mask] = cis_only_factor * cis_values[only_cis_mask]
        return scores

    merged["motif_score_raw"] = _blend(merged["pwm_score_raw"], merged["cis_score_raw"])
    merged["motif_score"] = _blend(merged["pwm_score"], merged["cis_score"])

    both = merged["pwm_score"].notna() & merged["cis_score"].notna()
    only_pwm = merged["pwm_score"].notna() & merged["cis_score"].isna()
    only_cis = merged["pwm_score"].isna() & merged["cis_score"].notna()
    merged["motif_sources"] = np.select(
        [both, only_pwm, only_cis],
        ["PWM+cis_element", "PWM_only", "cis_element_only"],
        default="none",
    )
    return merged.sort_values("motif_score", ascending=False)


def annotation_dimension(families: list[str], priors: pd.DataFrame) -> pd.DataFrame:
    tbl = pd.DataFrame({"tf_family": families})
    lookup = priors.set_index("family")[["prior_score", "sa_defense_relevance", "rationale"]]
    tbl = tbl.join(lookup, on="tf_family")
    tbl["annotation_score"] = pd.to_numeric(tbl["prior_score"], errors="coerce")
    tbl["sa_defense_relevance"] = tbl["sa_defense_relevance"].fillna("unassessed")
    tbl["annotation_rationale"] = tbl["rationale"].fillna("")
    return tbl.drop(columns=["prior_score", "rationale"])
