"""motif 背景校正：把"是否真的比背景更富集"折算成 0-1 的收缩系数。

公式（探索性收缩，不是结合概率）
    C = max(0, min(1, log2(FE))) * (1 - q)
- FE <= 1：没有正向富集，C = 0；
- FE = 2：log2 项达到 1；
- FE > 2：封顶；
- FE = +inf（背景命中率为 0）：按最大强度 1.0 处理（B2 修复）；
- q 为该条目的背景检验 FDR，用于惩罚统计不确定性。

B2 修复
- 同家族不再取单一最佳条目（一好遮百丑），改用家族级收缩系数；
- FE=+inf（背景无命中）按最大强度处理，不再置 0；
- 未进背景表的家族默认取全表中位数校正，不再免罚（在 evidence.py 中处理）。

v3 修复（家族级检验口径）
- 不再对同家族条目级 p 做 Fisher 合并：同家族 PWM 扫的是同一批目标启动子，
  条目间高度相关，Fisher 的独立性假定会给出严重反保守的 p。
- 主路径改为直接使用 Module 3 的家族层置换 p（background_enrichment_family.tsv），
  零模型在共享抽样索引下保留条目间相关结构。
- 无家族表时用 Simes 合并兜底（正相关下仍有效），不再回退到 Fisher。
"""
from __future__ import annotations

import numpy as np
import pandas as pd

FAMILY_ALIASES = {"TGA": "bZIP", "HD-ZIP": "Homeobox", "hd-zip": "Homeobox"}


def _split(value: str, known: set[str]) -> list[str]:
    text = str(value).strip()
    if not text or text.lower() == "nan":
        return []
    if text.lower() in {k.lower() for k in known}:
        return [FAMILY_ALIASES.get(text, text)]
    parts = [p.strip() for p in text.replace("/", ";").split(";") if p.strip()]
    return [FAMILY_ALIASES.get(p, p) for p in parts]


def contraction(fe: float, q: float, q_threshold: float = 0.05) -> float:
    """单个条目的收缩系数。

    B3 修复：q 从“连续折扣因子”改为“硬门控”。
    旧公式 C = min(1, log2(FE)) × (1 - q) 会让 q=0.59 的条目仍保留约 41% 权重，
    bZIP 因此靠一个不显著的家族级富集留在 Tier1。现在 q > q_threshold 直接记 0
    （motif 证据不成立），只有通过背景检验的条目才按 (1-q) 继续收缩。

    B2 修复：FE=+inf（背景中无命中）视为最强富集，强度取 1.0；
    FE 为 NaN 或 <= 0 才置 0。
    """
    if fe is None or (isinstance(fe, float) and np.isnan(fe)):
        return 0.0
    q_value = float(q) if np.isfinite(q) else 1.0
    if q_value > float(q_threshold):
        return 0.0
    fe = float(fe)
    if not np.isfinite(fe):
        # FE = +inf：背景命中率为 0，目标有命中，最强富集
        strength = 1.0
    elif fe <= 0:
        return 0.0
    else:
        strength = min(1.0, max(0.0, float(np.log2(fe))))
    return round(strength * (1.0 - q_value), 4)


def build(table: pd.DataFrame, layer: str, known_families: set[str],
          prefer: str = "promoter", q_threshold: float = 0.05) -> pd.DataFrame:
    """按家族汇总背景校正系数。

    主路径（family 表）：直接使用 Module 3 的家族层置换 p 与 q。
    家族层置换在同一组共享抽样索引下对同家族条目取密度平均，
    保留同家族 PWM 扫同一批启动子造成的相关性，不再做 Fisher 合并。

    兜底路径（item 表，无 family 表时）：对条目级 p 做 Simes 合并。
    Simes 在正相关下仍然有效，不会像 Fisher 那样给出反保守的 p。

    校正系数：先以 q <= q_threshold 硬门控（未通过则 C=0），再计算
    C = max(0, min(1, log2(FE))) × (1 − q_family)。
    """
    from modules.expression.coexpression import _bh

    columns = ["tf_family", "correction", "fe", "q", "item", "background_type",
               "source_note", "n_items", "p_combined", "method"]
    if table is None or table.empty:
        return pd.DataFrame(columns=columns)

    df = table[table["evidence_type"] == layer].copy()
    if df.empty:
        return pd.DataFrame(columns=columns)
    if "background_type" not in df.columns:
        df["background_type"] = "genomic"
    if prefer in set(df["background_type"]):
        df = df[df["background_type"] == prefer]
    note = f"{prefer} background" if prefer in set(table.get("background_type", pd.Series(dtype=str))) \
        else "genomic background"
    df["tf_family"] = df["tf_family"].astype(str)
    df = df[df["tf_family"].str.lower() != "nan"]
    df["pvalue"] = pd.to_numeric(df["pvalue"], errors="coerce").clip(lower=1e-300).fillna(1.0)
    df["fold_enrichment"] = pd.to_numeric(df["fold_enrichment"], errors="coerce")

    family_mode = {"n_items", "best_item", "fdr"}.issubset(df.columns)
    if family_mode:
        out = df.rename(columns={"best_item": "item", "fold_enrichment": "fe"}).copy()
        out["tf_family"] = out["tf_family"].map(
            lambda f: FAMILY_ALIASES.get(str(f).strip(), str(f).strip()))
        out["q"] = pd.to_numeric(out["fdr"], errors="coerce").fillna(1.0)
        out["p_combined"] = out["pvalue"]
        out["correction"] = [
            contraction(row["fe"], row["q"], q_threshold=q_threshold)
            for _, row in out.iterrows()
        ]
        # 别名归并（如 bZIP/TGA → bZIP）后可能出现同名家族多行，保留校正最强的一行
        out = out.sort_values("correction", ascending=False).drop_duplicates("tf_family", keep="first")
        out["source_note"] = note
        out["method"] = f"family-level permutation ({layer}); q<={q_threshold:g} gate"
        return out[columns].sort_values("correction", ascending=False).reset_index(drop=True)

    # --- 兜底：条目级表 + Simes 合并 ---
    rows = []
    for _, row in df.iterrows():
        for family in _split(row["tf_family"], known_families):
            rows.append({
                "tf_family": family,
                "pvalue": float(row["pvalue"]),
                "fe": row["fold_enrichment"],
                "item": row["item"],
                "background_type": row["background_type"],
            })
    if not rows:
        return pd.DataFrame(columns=columns)
    items = pd.DataFrame(rows)

    family_rows = []
    for family, group in items.groupby("tf_family"):
        ordered = np.sort(group["pvalue"].clip(lower=1e-300).to_numpy())
        k = len(ordered)
        simes = float(np.min(ordered * k / np.arange(1, k + 1)))
        best = group.sort_values("pvalue").iloc[0]
        family_rows.append({
            "tf_family": family,
            "p_combined": min(simes, 1.0),
            "fe": best["fe"],
            "item": best["item"],
            "background_type": best["background_type"],
            "n_items": k,
        })
    out = pd.DataFrame(family_rows)
    out["q"] = _bh(out["p_combined"].to_numpy())
    out["correction"] = [
        contraction(row["fe"], row["q"], q_threshold=q_threshold) for _, row in out.iterrows()
    ]
    out["source_note"] = note
    out["method"] = f"Simes family-level fallback ({layer}); q<={q_threshold:g} gate"
    return out[columns].sort_values("correction", ascending=False).reset_index(drop=True)
