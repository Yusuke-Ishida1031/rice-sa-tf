"""权重敏感性分析：不同权重方案下 Top 候选是否稳定。"""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy import stats

from modules.integration import ranking

SCENARIOS = {
    "base": None,
    "equal_available": "equal",
    "motif_heavy": {"motif": 0.60, "coexpression": 0.20, "differential_expression": 0.10,
                    "functional_annotation": 0.10},
    "annotation_heavy": {"motif": 0.20, "coexpression": 0.20, "differential_expression": 0.20,
                         "functional_annotation": 0.40},
    "expression_heavy": {"motif": 0.20, "coexpression": 0.50, "differential_expression": 0.20,
                         "functional_annotation": 0.10},
}


def _scenario_weights(base_weights: dict, table: pd.DataFrame, mode) -> dict:
    if mode is None:
        return base_weights
    if mode == "equal":
        available = [d for d in ranking.DIMENSIONS if d in table.columns
                     and pd.to_numeric(table[d], errors="coerce").notna().any()]
        if not available:
            return base_weights
        share = 1.0 / len(available)
        return {d: (share if d in available else 0.0) for d in ranking.DIMENSIONS}
    return mode


def run(table: pd.DataFrame, base_weights: dict, top_n: int = 5) -> tuple[pd.DataFrame, pd.DataFrame]:
    """返回 (敏感性汇总表, 各方案排序对照表)。"""
    base = ranking.combine(table, base_weights)
    base = ranking.rank(base, {})
    # 基准顺序必须与主表一致：先按证据覆盖度分层、再按得分，而不是单纯按分数排序
    base_order = base.sort_values("rank")["tf_family"].tolist()
    rows, comparisons = [], {"tf_family": base_order}
    comparisons["base_score"] = base.set_index("tf_family").loc[base_order, "weighted_score"].values

    for name, mode in SCENARIOS.items():
        weights = _scenario_weights(base_weights, table, mode)
        scored = ranking.rank(ranking.combine(table, weights), {})
        scored = scored.sort_values("rank")
        order = scored["tf_family"].tolist()
        rho = stats.spearmanr(
            [base_order.index(x) for x in order], list(range(len(order)))
        ).statistic if len(order) > 2 else np.nan
        top_base = set(base_order[:top_n])
        top_scen = set(order[:top_n])
        rows.append(
            {
                "scenario": name,
                "weights": ";".join(f"{k}={v:.2f}" for k, v in weights.items()),
                "spearman_rho_vs_base": round(float(rho), 3) if pd.notna(rho) else None,
                "top_n": top_n,
                "top_overlap": len(top_base & top_scen),
                "top_stable": top_base == top_scen,
                "top_order": " > ".join(order[:top_n]),
            }
        )
        score_map = scored.set_index("tf_family")["weighted_score"]
        comparisons[f"{name}_score"] = score_map.reindex(base_order).values
        comparisons[f"{name}_rank"] = [order.index(g) + 1 for g in base_order]
    return pd.DataFrame(rows), pd.DataFrame(comparisons)
