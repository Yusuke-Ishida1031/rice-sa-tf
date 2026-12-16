"""三病原 meta-共表达：Xoc（E-GEOD-67588）+ Xoo（PRJDB13649）+ 稻瘟（PRJNA523846）。

方法（2026-11-16 升级，替代单数据集口径）：
1. 各数据集内部独立预处理：LOC 基因级 counts → CPM → log2(CPM+0.5) →
   平均 CPM>=1 过滤 → 按处理组去均值（扣除处理主效应，保留组内变异）；
2. 每个数据集内对可检验 TF × 9 个 SA 靶标基因计算 Pearson/Spearman，
   p 值按去组均值后的有效自由度 n_eff = n_samples - n_groups 计算；
3. 跨数据集合并：Fisher z = atanh(r)，逆方差加权合并，
   权重 w_i = q_i × (n_eff_i - 3)，q 为数据集质量因子
   （PRJNA523846 为 1 次生物学实验 × 3 技术重复，q=0.5）；
   z_comb ~ N(0, 1/Σw)，r_meta = tanh(z_comb)；
4. 要求三个数据集效应方向一致（sign_consistent），不一致的对仅保留记录、
   不进入达标集合；
5. BH FDR 分母为 meta 口径全部检验数（TF×靶标×2 方法）；
6. 病原特异性标注：按单数据集是否达到 |r|>=0.6 且与合并效应同号，分
   all3 / two_of3 / single_<dataset> / none。

旧口径（仅 Xoc、FDR 分母 15498）的结果文件保留作稳定性对照。
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy import stats

from modules.common import config as cfgmod
from modules.common import tables
from modules.expression import coexpression, de, fetch

# 数据集定义：病原标签与质量因子（列顺序即输出列序）
_DS_ORDER = ["E-GEOD-67588", "PRJDB13649", "PRJNA523846"]
DATASETS = {
    "E-GEOD-67588": {"pathogen": "Xoc", "quality": 1.0},
    "PRJDB13649": {"pathogen": "Xoo", "quality": 1.0},
    "PRJNA523846": {"pathogen": "P_oryzae", "quality": 0.5},
}


def load_dataset_counts(cfg: dict, accession: str) -> tuple[pd.DataFrame, pd.Series]:
    """读取单个数据集的 LOC 基因级 counts 与组标签。"""
    db_dir = cfgmod.db_dir(cfg, "expression")
    if accession == "E-GEOD-67588":
        counts_raw = fetch.read_raw_counts(
            db_dir / "E-GEOD-67588" / "E-GEOD-67588-raw-counts.tsv")
        design = fetch.read_sample_design(
            db_dir / "E-GEOD-67588" / "E-GEOD-67588.condensed-sdrf.tsv")
        rap_cfg = cfg["databases"]["rapdb"]
        os2loc = de.os_to_loc(cfgmod.db_dir(cfg, "annotation") / rap_cfg["rap_msu"])
        counts, _ = de.to_locus_matrix(counts_raw, os2loc)
        counts = counts[design["sample"].tolist()]
        groups = design.set_index("sample")["infect"]
    else:
        d = db_dir / accession
        counts = pd.read_csv(d / "gene_counts.tsv", sep="\t", index_col=0)
        design = pd.read_csv(d / "design.tsv", sep="\t", encoding="utf-8-sig")
        counts = counts[design["sample"].tolist()]
        groups = design.set_index("sample")["group"]
    return counts, groups


def _strong_same_sign(rs: np.ndarray, r_meta: float, n_min: int = 2) -> set[str]:
    """单数据集层面达到 |r|>=阈值且与合并效应同号的集合。"""
    strong = {ds for ds, r in zip(_DS_ORDER, rs) if abs(r) >= n_min}
    return {ds for ds in strong if (rs[_DS_ORDER.index(ds)] > 0) == (r_meta > 0)}


def _specificity_label(same: set[str]) -> str:
    if len(same) == 3:
        return "all3"
    if len(same) == 2:
        return "two_of3"
    if len(same) == 1:
        return "single_" + next(iter(same))
    return "none"


def dataset_correlations(counts: pd.DataFrame, groups: pd.Series,
                         tf_ids: list[str], target_ids: list[str],
                         methods: tuple[str, ...] = ("pearson", "spearman"),
                         min_cpm: float = 1.0) -> tuple[pd.DataFrame, int, int]:
    """单数据集内 TF×靶标相关性（去组均值，n_eff 口径）。"""
    expressed = counts.index[de.cpm(counts).mean(axis=1) >= min_cpm]
    matrix = de.log_cpm(counts).loc[expressed]
    n_groups = int(groups.nunique())
    n_eff = max(counts.shape[1] - n_groups, 3)
    corr = coexpression.correlate(matrix, tf_ids, target_ids, methods=methods,
                                  min_samples=8, groups=groups, n_workers=0)
    return corr, n_eff, n_groups


def meta_combine(per_dataset: pd.DataFrame, r_strong: float = 0.6) -> pd.DataFrame:
    """由 per-dataset 长表计算跨数据集 Fisher z 逆方差加权 meta 合并。"""
    rows = []
    for (tf, target, method), grp in per_dataset.groupby(
            ["tf_member_id", "target_gene", "method"], sort=True):
        grp = grp.set_index("dataset").reindex(_DS_ORDER)
        if grp["r"].isna().any():
            continue
        rs = grp["r"].to_numpy(dtype=float)
        ws = grp["weight"].to_numpy(dtype=float)
        zs = np.arctanh(np.clip(rs, -0.999999, 0.999999))
        ws_sum = ws.sum()
        z_comb = float(np.dot(ws, zs) / ws_sum)
        se = float(np.sqrt(1.0 / ws_sum))
        p = float(2.0 * stats.norm.sf(abs(z_comb / se)))
        r_meta = float(np.tanh(z_comb))
        sign_consistent = bool((rs > 0).all() or (rs < 0).all())
        same = _strong_same_sign(rs, r_meta, r_strong)
        rows.append({
            "tf_member_id": tf, "target_gene": target, "method": method,
            "r_meta": round(r_meta, 4), "z_meta": round(z_comb, 4),
            "se_meta": round(se, 4), "p_meta": p,
            "r_xoc": round(rs[0], 4), "r_xoo": round(rs[1], 4), "r_blast": round(rs[2], 4),
            "sign_consistent": sign_consistent,
            "pathogen_specificity": _specificity_label(same),
            "n_datasets_strong_same_sign": len(same),
        })
    meta = pd.DataFrame(rows)
    if meta.empty:
        return meta
    p_arr = meta["p_meta"].to_numpy()
    order = np.argsort(p_arr)
    ranked = p_arr[order] * len(p_arr) / (np.arange(len(p_arr)) + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    fdr = np.empty_like(ranked)
    fdr[order] = np.clip(ranked, 0, 1)
    meta["fdr_meta"] = fdr
    meta["direction"] = np.where(meta["r_meta"] > 0, "positive", "negative")
    return meta.sort_values(["fdr_meta", "r_meta"], ascending=[True, False]).reset_index(drop=True)


def summarize_meta(meta: pd.DataFrame, r_threshold: float = 0.6,
                   fdr_threshold: float = 0.05) -> pd.DataFrame:
    """meta 达标汇总：|r_meta|>=阈值 且 FDR<=阈值 且三数据集方向一致。"""
    if meta.empty:
        return meta
    passed = meta[(meta["r_meta"].abs() >= r_threshold)
                  & (meta["fdr_meta"] <= fdr_threshold)
                  & (meta["sign_consistent"])].copy()
    if passed.empty:
        return passed
    passed["abs_r"] = passed["r_meta"].abs()
    agg = (
        passed.groupby("tf_member_id")
        .agg(target_genes=("target_gene", lambda s: ";".join(sorted(set(s)))),
             method=("method", lambda s: ";".join(sorted(set(s)))),
             r_meta=("r_meta", "max"),
             best_abs_r_meta=("abs_r", "max"),
             p_meta=("p_meta", "min"),
             fdr_meta=("fdr_meta", "min"),
             n_targets=("target_gene", "nunique"),
             pathogen_specificity=("pathogen_specificity",
                                   lambda s: ";".join(sorted(set(s)))))
        .reset_index()
        .sort_values(["fdr_meta", "r_meta"], ascending=[True, False])
    )
    return agg


def schema_compatible(meta: pd.DataFrame, summary: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    """把 meta 表转为与旧口径 xlsx 相同的列名 schema（r/pvalue/fdr/best_abs_r），
    便于 Module 5 与短名单零改动复用；三病原分项 r 与方向一致性列保留为附加列。"""
    corr = meta.rename(columns={"r_meta": "r", "p_meta": "pvalue", "fdr_meta": "fdr",
                                "z_meta": "z"})
    summ = summary.rename(columns={"r_meta": "r", "p_meta": "pvalue", "fdr_meta": "fdr",
                                   "best_abs_r_meta": "best_abs_r"})
    return corr, summ


def run_standalone(cfg: dict, logger=None) -> dict:
    """独立运行入口：不依赖全 pipeline，直接产出 meta 共表达结果。"""
    out = cfgmod.result_dir(cfg, "expression")
    gene_out = cfgmod.result_dir(cfg, "gene", create=False)
    target_ids = pd.read_csv(gene_out / "promoter_inputs.tsv", sep="\t",
                             encoding="utf-8-sig")["gene_id"].tolist()
    members = pd.read_csv(cfgmod.db_dir(cfg, "TF") / "rice_TF_families.tsv",
                          sep="\t", dtype=str, encoding="utf-8-sig").fillna("")
    tf_ids = sorted(set(members["gene_id"]))
    expr_cfg = cfg.get("expression", {})
    methods = tuple(expr_cfg.get("correlation_methods", ["pearson", "spearman"]))
    r_threshold = float(expr_cfg.get("correlation_threshold", 0.6))
    fdr_threshold = float(expr_cfg.get("fdr_threshold", 0.05))
    min_cpm = float(expr_cfg.get("de", {}).get("min_cpm", 1.0))

    per_ds_frames = []
    for ds in _DS_ORDER:
        counts, groups = load_dataset_counts(cfg, ds)
        corr, n_eff, n_groups = dataset_correlations(
            counts, groups, tf_ids, target_ids, methods=methods, min_cpm=min_cpm)
        corr.insert(0, "dataset", ds)
        corr["pathogen"] = DATASETS[ds]["pathogen"]
        corr["weight"] = DATASETS[ds]["quality"] * max(n_eff - 3, 1)
        per_ds_frames.append(corr)
        if logger:
            logger.info("  %s：%d 对相关（n=%d，组=%d，n_eff=%d，权重=%.1f）",
                        ds, len(corr), counts.shape[1], n_groups, n_eff,
                        DATASETS[ds]["quality"] * max(n_eff - 3, 1))
    per_dataset = pd.concat(per_ds_frames, ignore_index=True)

    meta = meta_combine(per_dataset, r_strong=r_threshold)
    summary = summarize_meta(meta, r_threshold, fdr_threshold)

    tables.write_tsv(per_dataset, out / "TF_target_correlation_per_dataset.tsv")
    tables.write_tsv(meta, out / "TF_target_correlation_meta.tsv")
    tables.write_tsv(summary, out / "TF_target_correlation_meta_summary.tsv")

    # 旧 schema 兼容的 xlsx（Module 5 / 短名单可直接消费）
    corr_compat, summ_compat = schema_compatible(meta, summary)
    tables.write_xlsx(
        {"correlation": corr_compat, "summary": summ_compat},
        out / "TF_target_correlation_meta.xlsx",
        notes={
            "口径": "三病原 meta-共表达（Xoc E-GEOD-67588 + Xoo PRJDB13649 + 稻瘟 PRJNA523846）",
            "合并方法": "各数据集组内去均值相关 → Fisher z 逆方差加权合并，"
                        "权重 w=q×(n_eff-3)；稻瘟数据集 q=0.5（1 次生物学实验×3 技术重复）",
            "达标条件": f"|r_meta|>={r_threshold} 且 FDR<={fdr_threshold} 且三数据集方向一致",
            "FDR 口径": f"BH 分母为 meta 全部 {len(meta)} 次检验（TF×靶标×2 方法）",
            "附加列": "r_xoc/r_xoo/r_blast 为各数据集分项 r；pathogen_specificity 标注 "
                      "all3/two_of3/single_<dataset>/none",
            "对照": "旧口径（仅 Xoc）保留于 TF_target_correlation.tsv/.xlsx",
        },
    )

    # 与旧口径（仅 Xoc）对照：旧口径达标对在 meta 口径下的状态
    old_path = out / "TF_target_correlation.tsv"
    if old_path.exists():
        old = pd.read_csv(old_path, sep="\t", encoding="utf-8-sig")
        old_pass = old[(old["r"].abs() >= r_threshold) & (old["fdr"] <= fdr_threshold)]
        key_new = set(zip(meta["tf_member_id"], meta["target_gene"], meta["method"]))
        cmp_rows = []
        for _, row in old_pass.iterrows():
            key = (row["tf_member_id"], row["target_gene"], row["method"])
            if key not in key_new:
                status = "not_testable_meta"
            else:
                m = meta[(meta["tf_member_id"] == key[0])
                         & (meta["target_gene"] == key[1])
                         & (meta["method"] == key[2])].iloc[0]
                if (abs(float(m["r_meta"])) >= r_threshold) and (float(m["fdr_meta"]) <= fdr_threshold) \
                        and bool(m["sign_consistent"]):
                    status = "retained"
                elif bool(m["sign_consistent"]):
                    status = "weakened"
                else:
                    status = "sign_inconsistent"
            cmp_rows.append({"tf_member_id": key[0], "target_gene": key[1],
                             "method": key[2], "r_xoc_only": row["r"],
                             "meta_status": status})
        comparison = pd.DataFrame(cmp_rows)
        tables.write_tsv(comparison, out / "coexpression_meta_vs_xoc.tsv")
        if logger:
            counts = comparison["meta_status"].value_counts().to_dict()
            logger.info("旧口径达标对 %d 个在 meta 口径下的状态：%s", len(comparison), counts)

    if logger:
        logger.info("meta 共表达完成：%d 检验（可检验 TF %d 个），达标 TF %d 个",
                    len(meta), meta["tf_member_id"].nunique(), len(summary))
    return {"per_dataset": per_dataset, "meta": meta, "summary": summary}
