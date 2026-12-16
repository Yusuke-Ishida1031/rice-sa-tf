"""Module 5：多维证据整合与候选 TF 自动排序。"""
from __future__ import annotations

from datetime import datetime

import numpy as np
import pandas as pd

from modules.common import config as cfgmod
from modules.common import tables
from modules.integration import (correction, direct_evidence as direct_mod, evidence,
                                 members as members_mod, ranking, sensitivity, stability)

ORDER_COLUMNS = [
    "rank", "tier", "tf_family",
    "weighted_score", "evidence_coverage",
    "motif_agnostic_score", "motif_agnostic_rank",
    "motif_score", "motif_score_raw", "pwm_score", "pwm_score_raw",
    "cis_score", "cis_score_raw", "pwm_correction", "cis_correction",
    "pwm_qvalue", "cis_qvalue",
    "pwm_motif_breadth",
    "coexpression_score", "de_score",
    "annotation_score", "target_coverage", "target_coverage_pct",
    "n_target_genes", "target_genes",
    "pwm_n_targets", "pwm_n_motifs", "pwm_best_pvalue", "cis_n_targets",
    "cis_elements", "coexpr_n_targets", "coexpr_n_targets_max", "coexpr_max_r",
    "coexpr_top3_r", "coexpr_family_size", "coexpr_hit_members", "coexpr_hit_rate",
    "coexpr_enrichment", "coexpr_background_fraction",
    "de_family_size", "de_n_significant", "de_fraction", "de_enrichment",
    "de_enrichment_genome", "de_background_fraction", "de_background_genome_fraction",
    "de_median_log2fc", "de_best_log2fc", "missing_evidence",
    "motif_sources", "sa_defense_relevance", "annotation_rationale",
]


def _correlation_source(cfg: dict) -> Path:
    """共表达结果来源：启用 meta 口径且文件存在时用三病原 meta 表，
    否则回退旧口径（仅 Xoc）文件。"""
    out = cfgmod.result_dir(cfg, "expression", create=False)
    if bool(cfg.get("expression", {}).get("meta_coexpression", False)):
        meta_path = out / "TF_target_correlation_meta.xlsx"
        if meta_path.exists():
            return meta_path
    return out / "TF_target_correlation.xlsx"


def _load_expression_summary(cfg: dict, logger=None) -> pd.DataFrame:
    path = _correlation_source(cfg)
    if not path.exists():
        return pd.DataFrame()
    try:
        return pd.read_excel(path, sheet_name="summary")
    except Exception as exc:  # noqa: BLE001
        if logger:
            logger.warning("读取共表达汇总表失败（该维度按缺失处理）：%s", exc)
        return pd.DataFrame()


def _load_correlations(cfg: dict, logger=None) -> pd.DataFrame:
    path = _correlation_source(cfg)
    if not path.exists():
        return pd.DataFrame()
    try:
        workbook = pd.ExcelFile(path)
        sheet = "correlation" if "correlation" in workbook.sheet_names else "correlations"
        return pd.read_excel(path, sheet_name=sheet)
    except Exception as exc:  # noqa: BLE001
        if logger:
            logger.warning("读取共表达明细表失败（短名单/可检验口径不可用）：%s", exc)
        return pd.DataFrame()


def _testable_members(correlations: pd.DataFrame, members: pd.DataFrame) -> pd.DataFrame:
    """可检验 TF 成员表：表达矩阵实际覆盖、参与了相关计算的成员及其家族。

    v2.5 修复：共表达富集的背景分母此前误用全成员表，实际应按参与相关
    计算的可检验成员口径（随成员表版本变化），否则 enrichment 系统性高估约 2 倍。
    """
    if correlations is None or correlations.empty:
        return pd.DataFrame()
    frame = correlations[["tf_member_id"]].drop_duplicates()
    return frame.merge(members[["gene_id", "tf_family"]],
                       left_on="tf_member_id", right_on="gene_id",
                       how="inner")[["tf_member_id", "tf_family"]]


def _write_top20_per_target(cfg: dict, out, members: pd.DataFrame, logger, top_n: int = 20) -> None:
    """每个 SA 靶基因的共表达 Top20 TF（按 |r_meta| 降序，仅限成员表内）。

    modules/phylogeny/build_trees.py 直接读取该表来选树成员并画热图，
    因此必须在成员表更新后由 pipeline 一起刷新，否则系统发育分析会沿用
    已从成员表剔除的基因。
    """
    path = cfgmod.result_dir(cfg, "expression", create=False) / "TF_target_correlation_meta.tsv"
    if not path.exists() or members.empty:
        return
    corr = pd.read_csv(path, sep="\t", encoding="utf-8-sig", dtype=str).fillna("")
    corr = corr[corr["method"] == "pearson"].copy()
    corr["r_meta"] = pd.to_numeric(corr["r_meta"], errors="coerce")
    corr = corr.dropna(subset=["r_meta"])
    info = members.drop_duplicates("gene_id")[["gene_id", "tf_family", "annotation"]]
    corr = corr.merge(info, left_on="tf_member_id", right_on="gene_id", how="inner")
    names = _target_names(cfg)
    rows = []
    for target, grp in corr.groupby("target_gene"):
        grp = grp.assign(abs_r=grp["r_meta"].abs()).sort_values("abs_r", ascending=False).head(top_n)
        for rank, (_, r) in enumerate(grp.iterrows(), 1):
            try:
                significant = str(float(r["fdr_meta"]) < 0.05)
            except ValueError:
                significant = ""
            rows.append({
                "target_gene": target,
                "target_name": names.get(target, target),
                "rank_in_target": rank,
                "tf_id": r["tf_member_id"],
                "tf_family": r["tf_family"],
                "annotation": r["annotation"],
                "coexpr_r_meta": r["r_meta"],
                "direction": r["direction"],
                "coexpr_fdr_meta": r["fdr_meta"],
                "sign_consistent": r["sign_consistent"],
                "pathogen_specificity": r["pathogen_specificity"],
                "r_Xoc": r["r_xoc"],
                "r_Xoo": r["r_xoo"],
                "r_blast": r["r_blast"],
                "significant_fdr0.05": significant,
            })
    if rows:
        table = pd.DataFrame(rows)
        tables.write_tsv(table, out / "top20_TF_per_SA_gene.tsv")
        # 与 TSV 同步刷新 xlsx，避免 results 下残留旧版工作簿
        tables.write_xlsx({"top20_per_target": table}, out / "top20_TF_per_SA_gene.xlsx")
        logger.info("每靶标共表达 Top20 TF：%d 行（供系统发育分析取成员）", len(rows))


def _target_names(cfg: dict) -> dict[str, str]:
    path = cfgmod.result_dir(cfg, "gene", create=False) / "promoter_inputs.tsv"
    if not path.exists():
        return {}
    table = pd.read_csv(path, sep="\t", encoding="utf-8-sig")
    return dict(zip(table["gene_id"], table.get("gene_name", "")))


def _load_differential(cfg: dict) -> pd.DataFrame:
    """Module 4 的基因级差异表达表，列名转换为成员级以复用评分函数。"""
    path = cfgmod.result_dir(cfg, "expression", create=False) / "differential_expression.tsv"
    if not path.exists():
        return pd.DataFrame()
    try:
        table = pd.read_csv(path, sep="\t", encoding="utf-8-sig")
    except Exception:  # noqa: BLE001
        return pd.DataFrame()
    if table.empty:
        return table
    return table.rename(columns={"gene_id": "tf_member_id"})


def _target_level(pwm: pd.DataFrame, cis: pd.DataFrame, target_ids: list[str]) -> pd.DataFrame:
    """家族×目标基因的合并证据表（PWM 与策展元件取并集，保留各自来源）。"""
    cols = ["tf_family", "gene_id", "pwm_n_motifs", "pwm_best_pvalue",
            "cis_hits", "cis_elements", "evidence_source"]
    frames = []
    if not pwm.empty:
        frames.append(pwm[["tf_family", "gene_id", "n_motifs", "best_pvalue", "motif_ids"]].rename(
            columns={"n_motifs": "pwm_n_motifs", "best_pvalue": "pwm_best_pvalue"}
        ))
    if not cis.empty:
        frames.append(cis[["tf_family", "gene_id", "cis_hits", "cis_elements"]])
    if not frames:
        return pd.DataFrame(columns=cols)

    merged = frames[0]
    for frame in frames[1:]:
        merged = merged.merge(frame, on=["tf_family", "gene_id"], how="outer")
    for col in ("pwm_n_motifs", "cis_hits"):
        if col not in merged.columns:
            merged[col] = 0
        merged[col] = merged[col].fillna(0).astype(int)
    if "cis_elements" not in merged.columns:
        merged["cis_elements"] = ""
    merged["cis_elements"] = merged["cis_elements"].fillna("")
    if "motif_ids" not in merged.columns:
        merged["motif_ids"] = ""
    merged["motif_ids"] = merged["motif_ids"].fillna("")
    merged["evidence_source"] = np.select(
        [(merged["pwm_n_motifs"] > 0) & (merged["cis_hits"] > 0),
         merged["pwm_n_motifs"] > 0,
         merged["cis_hits"] > 0],
        ["PWM+cis_element", "PWM_only", "cis_element_only"],
        default="none",
    )
    merged["relation_binary"] = (merged["pwm_n_motifs"] + merged["cis_hits"] > 0).astype(int)
    merged = merged[merged["gene_id"].isin(target_ids)]
    return merged.sort_values(["tf_family", "gene_id"]).reset_index(drop=True)


def _genes_per_family(table: pd.DataFrame, target_ids: list[str]) -> pd.DataFrame:
    rows = []
    for _, row in table.iterrows():
        genes = set()
        for col in ("pwm_targets", "cis_targets"):
            value = row.get(col)
            if isinstance(value, str) and value:
                genes |= set(value.split(";"))
        rows.append({"tf_family": row["tf_family"],
                     "n_target_genes": len(genes),
                     "target_genes": ";".join(sorted(genes))})
    return pd.DataFrame(rows)


def _candidate_shortlist(cfg: dict, logger, member_ranking: pd.DataFrame,
                         target_ids: list[str], ranked: pd.DataFrame,
                         correlations: pd.DataFrame | None = None) -> pd.DataFrame:
    """生成实验候选短名单（每目标 2-3 个，跨家族）。"""
    from modules.integration import shortlist as shortlist_mod

    if member_ranking is None or member_ranking.empty:
        return pd.DataFrame()
    config = cfg.get("integration", {}).get("shortlist", {})
    if correlations is None:
        correlations = _load_correlations(cfg, logger)
    if correlations.empty:
        logger.warning("未找到共表达明细，跳过实验候选短名单")
        return pd.DataFrame()

    # 靶标级 PWM 命中：用于区分 B-target 与 B-family，避免把家族级证据写成结合证据
    target_pwm_pairs: set[tuple[str, str]] = set()
    pwm_path = cfgmod.result_dir(cfg, "motif", create=False) / "family_target_evidence.tsv"
    if pwm_path.exists():
        pwm_ev = pd.read_csv(pwm_path, sep="\t", encoding="utf-8-sig")
        pwm_ev["tf_family"] = pwm_ev["tf_family"].map(
            lambda f: correction.FAMILY_ALIASES.get(str(f).strip(), str(f).strip()))
        target_pwm_pairs = set(zip(pwm_ev["gene_id"].astype(str), pwm_ev["tf_family"].astype(str)))

    tier_map = {}
    if ranked is not None and not ranked.empty:
        for _, row in ranked.iterrows():
            text = str(row.get("tier", "Tier3"))
            digits = "".join(ch for ch in text if ch.isdigit())
            tier_map[str(row["tf_family"])] = int(digits[0]) if digits else 3

    table = shortlist_mod.build(
        member_ranking, correlations, target_ids, _target_names(cfg),
        family_tiers=tier_map,
        max_per_target=int(config.get("max_per_target", 3)),
        max_per_family=int(config.get("max_per_family", 1)),
        min_abs_r=float(config.get("min_abs_r", 0.6)),
        max_fdr=float(config.get("max_fdr", 0.05)),
        prefer_positive=bool(config.get("prefer_positive", True)),
        target_pwm_pairs=target_pwm_pairs,
    )
    if table.empty:
        logger.warning("没有满足条件的候选，短名单为空")
        return table

    out = cfgmod.result_dir(cfg, "integration")
    tables.write_tsv(table, out / "candidate_shortlist.tsv")
    by_target = (table.groupby(["target_gene", "target_name"])
                 .agg(n_candidates=("tf_id", "nunique"),
                      families=("tf_family", lambda s: ";".join(sorted(set(s)))),
                      best_r=("coexpression_r", "max"))
                 .reset_index())
    tables.write_xlsx(
        {"shortlist": table, "by_target": by_target},
        out / "candidate_shortlist.xlsx",
        notes={
            "性质": "实验候选短名单（待验证），不是直接结合证据",
            "规则": "Tier1/Tier2 家族成员 + 共表达 |r|≥0.6/FDR≤0.05 + 结合等级 B/C；"
                    "每个目标最多 3 个、同一家族最多 1 个；"
                    "目标内排序：①靶标级 PWM 命中优先 ②正相关优先 ③综合分",
            "结合证据": "binding_evidence_level=target 表示该靶标启动子确有该家族 PWM 命中；"
                      "family 表示仅家族级 PWM（该靶标未命中），不能当作结合证据",
            "病原响应": "pathogen_evidence 三档：responsive=FDR≤0.05 且 |log2FC|≥1；"
                     "weak=FDR 达标但效应量不足；none=无统计学响应证据（实验排序建议降权）",
            "下一步": "对名单内 TF 做 Y1H → EMSA → Dual-LUC；结果录入 direct_evidence.tsv",
        },
    )
    logger.info("实验候选短名单：%d 个 TF×target 组合，覆盖 %d 个目标基因",
                len(table), table["target_gene"].nunique())
    return table


def _direct_evidence(cfg: dict, logger, members: pd.DataFrame,
                     target_ids: list[str]) -> dict:
    """TF × target 直接结合证据层：只读取已策展记录，缺失不补 0。"""
    de_cfg = cfg.get("integration", {}).get("direct_evidence", {})
    if not bool(de_cfg.get("enabled", True)):
        return {}
    path = cfgmod.root(cfg) / str(de_cfg.get("path", "database/regulation/direct_evidence.tsv"))
    records = direct_mod.load(path)
    tf_ids = sorted(set(members["gene_id"].astype(str)))
    validated = direct_mod.validate(records, set(tf_ids), set(target_ids))
    matrix = direct_mod.matrix(validated, tf_ids, target_ids)
    tf_summary, target_summary = direct_mod.summarise(validated, tf_ids, target_ids)

    out = cfgmod.result_dir(cfg, "integration")
    tables.write_tsv(validated, out / "TF_target_direct_evidence.tsv")
    tables.write_xlsx(
        {"evidence_records": validated,
         "tf_summary": tf_summary[tf_summary["n_targets_supported"] > 0],
         "target_summary": target_summary,
         "matrix": matrix[matrix["has_direct_evidence"]]},
        out / "direct_evidence_matrix.xlsx",
        notes={
            "性质": "人工策展的直接结合证据；家族级 motif 与计算预测不计入",
            "分级": "5=ChIP-seq/DAP-seq/CUT&RUN/CUT&Tag；4=ChIP/Y1H文库；3=EMSA/Y1H/SELEX；2=文献间接；1=预测",
            "缺失": "未录入即未评估，不补 0 分，也不改变家族级排序",
            "策展表": str(path.resolve().relative_to(cfgmod.root(cfg).resolve())).replace("\\", "/"),
        },
    )
    logger.info("直接证据层：%d 条记录，覆盖 %d 个 TF×target 组合",
                len(validated), int(matrix["has_direct_evidence"].sum()))
    return {"records": validated, "matrix": matrix,
            "tf_summary": tf_summary, "target_summary": target_summary}


def _run_stability(cfg: dict, logger, table: pd.DataFrame, members: pd.DataFrame,
                   expr_summary: pd.DataFrame, de_table: pd.DataFrame, priors: pd.DataFrame,
                   target_ids: list[str], weights: dict, motif_out,
                   bg_table: pd.DataFrame, known_families: set[str]) -> dict:
    """情景敏感性分析：窗口 × 掩蔽 × 背景模型 × 权重扰动。"""
    st_cfg = cfg.get("integration", {}).get("stability", {})
    if not bool(st_cfg.get("enabled", True)):
        return {}
    path = motif_out / "scenario_family_evidence.tsv"
    if not path.exists():
        logger.warning("未找到场景证据 scenario_family_evidence.tsv，跳过稳定性分析")
        return {}

    scen = pd.read_csv(path, sep="\t", encoding="utf-8-sig")
    scen["tf_family"] = scen["tf_family"].map(
        lambda f: correction.FAMILY_ALIASES.get(str(f).strip(), str(f).strip()))
    # 别名归并（如 TGA→bZIP）后会出现同一场景同一家族的多行，取覆盖/命中的最大值
    numeric_cols = [c for c in ("pwm_n_targets", "pwm_n_motifs", "cis_n_targets",
                                "cis_total_hits") if c in scen.columns]
    agg_map = {c: "max" for c in numeric_cols}
    if "pwm_best_pvalue" in scen.columns:
        agg_map["pwm_best_pvalue"] = "min"
    scen = scen.groupby(["scenario", "tf_family"], as_index=False).agg(agg_map)

    dims = table[["tf_family"]].copy()
    for column, name in (("coexpression_score", "coexpression"),
                         ("de_score", "differential_expression"),
                         ("annotation_score", "functional_annotation")):
        dims[name] = pd.to_numeric(table[column], errors="coerce") if column in table.columns else np.nan
    # 证据结构统计额外纳入 motif 维度（基准分数）
    robust_dims = dims.copy()
    robust_dims["motif"] = pd.to_numeric(table["motif_score"], errors="coerce") \
        if "motif_score" in table.columns else np.nan
    families = table[["tf_family"]].copy()
    n_targets = len(target_ids)

    def _corr(prefer: str) -> dict:
        pwm = correction.build(bg_table, "PWM", known_families, prefer=prefer)
        cis = correction.build(bg_table, "cis_element", known_families, prefer=prefer)
        return {"pwm": dict(zip(pwm["tf_family"], pwm["correction"])) if not pwm.empty else {},
                "cis": dict(zip(cis["tf_family"], cis["correction"])) if not cis.empty else {}}

    corr_sets = {"raw": None, "genomic": _corr("genomic"), "promoter": _corr("promoter")}
    windows = [str(w) for w in st_cfg.get("windows", ["2000", "500", "3000", "2000_masked"])]

    motif_tables: dict[tuple[str, str], pd.DataFrame] = {}
    for window in windows:
        subset = scen[scen["scenario"] == window]
        if subset.empty:
            continue
        for label, corr in corr_sets.items():
            motif_tables[(window, label)] = stability.motif_scores(
                subset, corr, n_targets,
                cis_weight=float(cfg["integration"].get("motif_layers", {})
                                 .get("cis_element_weight", 0.25)),
                cis_only_factor=float(cfg["integration"].get("motif_layers", {})
                                      .get("cis_only_factor", 0.6)),
            )
    if not motif_tables:
        logger.warning("场景证据为空，跳过稳定性分析")
        return {}

    schemes = stability.weight_schemes(
        weights, n_dirichlet=int(st_cfg.get("n_dirichlet", 200)),
        alpha_scale=float(st_cfg.get("dirichlet_alpha", 15.0)),
    )
    scenario_rows, rank_rows = [], []
    for (window, label), motif_tbl in motif_tables.items():
        fam_motif = families.merge(motif_tbl, on="tf_family", how="left")
        fam_motif["motif"] = fam_motif["motif_score"]
        for name, scheme in schemes.items():
            scenario_id = f"{window}|{label}|{name}"
            ranked = stability.combine_and_rank(fam_motif[["tf_family", "motif"]], dims, scheme)
            ranked["scenario_id"] = scenario_id
            rank_rows.append(ranked)
            scenario_rows.append({
                "scenario_id": scenario_id, "window": window,
                "background_correction": label, "weight_scheme": name,
                "weights": ";".join(f"{k}={scheme[k]:.3f}" for k in stability.DIMENSIONS),
            })

    rank_long = pd.concat(rank_rows, ignore_index=True)
    scenario_df = pd.DataFrame(scenario_rows)

    baseline_id = "2000|promoter|baseline"
    baseline_rank = {}
    if baseline_id in set(rank_long["scenario_id"]):
        baseline_rank = dict(zip(
            rank_long.loc[rank_long["scenario_id"] == baseline_id, "tf_family"],
            rank_long.loc[rank_long["scenario_id"] == baseline_id, "rank"].astype(int)))
    family_stability = stability.summarise(rank_long, baseline_rank,
                                           top_n=int(st_cfg.get("top_n", 5)))
    robustness = stability.evidence_robustness(families, robust_dims, weights)

    # 成员级：权重不影响成员暂定分，只随窗口/校正变化
    member_rows = []
    for (window, label), motif_tbl in motif_tables.items():
        fam_tbl = families.merge(motif_tbl, on="tf_family", how="left")
        mr = members_mod.rank_members(members, fam_tbl, expr_summary, de_table, priors, target_ids)
        if mr.empty:
            continue
        mr = mr[["gene_id", "tf_family", "provisional_rank", "score_rank",
                 "provisional_score", "binding_tier"]].copy()
        mr["scenario_id"] = f"{window}|{label}"
        member_rows.append(mr)
    if member_rows:
        member_long = pd.concat(member_rows, ignore_index=True)
        # 成员稳定性跟随报告主排序（筛选名次），分数名次仅作诊断列
        grouped = member_long.groupby(["gene_id", "tf_family"])["provisional_rank"]
        member_stability = pd.DataFrame({
            "n_scenarios": grouped.size(),
            "mean_rank": grouped.mean().round(2),
            "rank_sd": grouped.std(ddof=0).round(2),
            "worst_rank": grouped.max(),
            "best_rank": grouped.min(),
            "top5_frequency": member_long.assign(hit=member_long["provisional_rank"] <= 5)
                                        .groupby(["gene_id", "tf_family"])["hit"].mean().round(3),
            "top10_frequency": member_long.assign(hit=member_long["provisional_rank"] <= 10)
                                         .groupby(["gene_id", "tf_family"])["hit"].mean().round(3),
            "binding_tier": member_long.groupby(["gene_id", "tf_family"])["binding_tier"]
                                      .agg(lambda s: s.mode().iloc[0] if not s.mode().empty else ""),
        }).reset_index()
        member_stability = member_stability.sort_values(
            ["top5_frequency", "mean_rank"], ascending=[False, True]).reset_index(drop=True)
    else:
        member_long = pd.DataFrame()
        member_stability = pd.DataFrame()

    out = cfgmod.result_dir(cfg, "integration")
    tables.write_tsv(family_stability, out / "family_stability.tsv")
    tables.write_tsv(member_stability, out / "member_stability.tsv")
    tables.write_tsv(scenario_df, out / "scenario_definitions.tsv")
    tables.write_tsv(rank_long, out / "ranking_transition.tsv")
    tables.write_tsv(robustness, out / "evidence_robustness.tsv")
    if not member_long.empty:
        tables.write_tsv(member_long, out / "member_ranking_transition.tsv")
    tables.write_xlsx(
        {"family_stability": family_stability, "member_stability": member_stability.head(300),
         "evidence_robustness": robustness, "scenario_definitions": scenario_df,
         "ranking_transition": rank_long},
        out / "stability_analysis.xlsx",
        notes={
            "性质": "参数敏感性/情景分析，不是统计重复；窗口与背景来自同一批基因组区域",
            "情景": f"{len(motif_tables)} 个 motif 情景 × {len(schemes)} 套权重 = {len(scenario_df)} 个情景",
            "权重": "baseline + balanced + expression_heavy + Dirichlet 随机扰动（非负、和为 1）",
            "Top 频率": "进入前 5/前 10 的情景比例",
        },
    )
    logger.info("稳定性分析：%d 个情景；Top5 频率最高：%s", len(scenario_df),
                ", ".join(family_stability.head(3)["tf_family"].tolist()))
    return {"family_stability": family_stability, "member_stability": member_stability,
            "scenarios": scenario_df, "ranking_transition": rank_long,
            "robustness": robustness}


def run(cfg: dict, logger, runlog) -> dict:
    out = cfgmod.result_dir(cfg, "integration")
    motif_out = cfgmod.result_dir(cfg, "motif", create=False)
    gene_out = cfgmod.result_dir(cfg, "gene", create=False)
    weights = {k: float(v) for k, v in cfg["integration"]["weights"].items()}

    target_ids = pd.read_csv(gene_out / "promoter_inputs.tsv", sep="\t",
                             encoding="utf-8-sig")["gene_id"].tolist()
    n_targets = len(target_ids)

    pwm = evidence.load_pwm_evidence(motif_out / "family_target_evidence.tsv")
    if not pwm.empty and "tf_family" in pwm.columns:
        # TGA 作为 bZIP 亚家族并入一级家族，避免与 bZIP 重复计数
        pwm["tf_family"] = pwm["tf_family"].map(
            lambda f: correction.FAMILY_ALIASES.get(str(f).strip(), str(f).strip()))
    priors = evidence.load_priors(cfgmod.db_dir(cfg, "motif") / "tf_family_priors.tsv")
    members = pd.read_csv(cfgmod.db_dir(cfg, "TF") / "rice_TF_families.tsv",
                          sep="\t", dtype=str, encoding="utf-8-sig").fillna("")
    known_families = set(priors["family"]) | set(members["tf_family"])
    if not pwm.empty:
        known_families |= set(pwm["tf_family"])
    # B1: 读取 motif→家族映射，统计每个家族的 JASPAR motif 总数，用于诊断 motif 使用广度
    family_motif_counts: dict[str, int] = {}
    mapping_path = motif_out / "motif_TF_mapping.xlsx"
    if mapping_path.exists():
        try:
            mtf = pd.read_excel(mapping_path, sheet_name="motif_to_family")
            if "tf_family" in mtf.columns:
                mtf["tf_family"] = mtf["tf_family"].map(
                    lambda f: correction.FAMILY_ALIASES.get(str(f).strip(), str(f).strip()))
                family_motif_counts = mtf.groupby("tf_family").size().to_dict()
        except Exception as exc:  # noqa: BLE001
            logger.warning("读取 motif_TF_mapping 失败，覆盖度不做 motif 数归一化：%s", exc)
    cis_raw, cis_counts = evidence.load_cis_evidence(
        motif_out / "cis_element_results.xlsx", target_ids,
        exclude_core=bool(cfg["motif"].get("exclude_core_elements_from_evidence", True)),
        known_families=known_families,
    )
    # TGA/HD-ZIP 归入一级家族，避免与 bZIP/Homeobox 重复计数
    cis = cis_raw.assign(
        tf_family=cis_raw["tf_family"].map(lambda f: correction.FAMILY_ALIASES.get(str(f).strip(),
                                                                                  str(f).strip()))
    ) if not cis_raw.empty else cis_raw

    layers = cfg["integration"].get("motif_layers", {})
    # 优先用家族层置换结果；缺失时才回退到条目级表（correction 内部用 Simes 兜底）
    family_path = motif_out / "background_enrichment_family.tsv"
    if family_path.exists():
        bg_table = pd.read_csv(family_path, sep="\t", encoding="utf-8-sig")
        if bg_table.empty:
            family_path = None
    else:
        bg_table = pd.DataFrame()
    if bg_table.empty:
        bg_path = motif_out / "background_enrichment.tsv"
        bg_table = pd.read_csv(bg_path, sep="\t", encoding="utf-8-sig") \
            if bg_path.exists() else pd.DataFrame()
        if not bg_table.empty:
            logger.warning("未找到家族层背景检验结果，改用条目级 Simes 合并兜底")
    pwm_corr_tbl = correction.build(bg_table, "PWM", known_families)
    cis_corr_tbl = correction.build(bg_table, "cis_element", known_families)
    pwm_corr = dict(zip(pwm_corr_tbl["tf_family"], pwm_corr_tbl["correction"])) if not pwm_corr_tbl.empty else {}
    cis_corr = dict(zip(cis_corr_tbl["tf_family"], cis_corr_tbl["correction"])) if not cis_corr_tbl.empty else {}
    pwm_q = dict(zip(pwm_corr_tbl["tf_family"], pwm_corr_tbl["q"])) if not pwm_corr_tbl.empty else {}
    cis_q = dict(zip(cis_corr_tbl["tf_family"], cis_corr_tbl["q"])) if not cis_corr_tbl.empty else {}
    if pwm_corr or cis_corr:
        logger.info("motif 背景校正已启用：PWM %d 个家族，元件 %d 个家族", len(pwm_corr), len(cis_corr))
    else:
        logger.warning("未找到背景富集结果，motif 维度不做背景校正")

    motif_tbl = evidence.motif_dimension(
        pwm, cis, n_targets,
        cis_weight=float(layers.get("cis_element_weight", 0.25)),
        cis_only_factor=float(layers.get("cis_only_factor", 0.6)),
        pwm_correction=pwm_corr or None,
        cis_correction=cis_corr or None,
        family_motif_counts=family_motif_counts or None,
        pwm_qvalue=pwm_q or None,
        cis_qvalue=cis_q or None,
    )
    if motif_tbl.empty:
        logger.warning("未收集到任何 motif 证据，候选表为空")
        empty = pd.DataFrame(columns=["tf_family", "weighted_score"])
        tables.write_xlsx({"family_evidence": empty}, out / "integrated_evidence_matrix.xlsx")
        runlog.add("Module5", "integration", "FAILED", "无 motif 证据")
        return {"ranking": empty, "table": empty}

    # 候选家族不再只由 motif 阳性决定：18 个目标家族全部进入排序，
    # 无 motif 证据的家族 motif 维度记为缺失（不补 0），并在覆盖度分层中单列。
    all_families = sorted(set(members["tf_family"]) | (set(priors["family"]) - {"TGA"}))
    family_frame = pd.DataFrame({"tf_family": all_families})
    table = family_frame.merge(motif_tbl, on="tf_family", how="left")
    for column in ("pwm_n_targets", "pwm_n_motifs", "cis_n_targets",
                   "cis_total_hits", "target_coverage", "target_coverage_pct",
                   "pwm_motif_breadth"):
        if column in table.columns:
            table[column] = pd.to_numeric(table[column], errors="coerce").fillna(0)
    if "pwm_best_pvalue" in table.columns:
        table["pwm_best_pvalue"] = pd.to_numeric(table["pwm_best_pvalue"], errors="coerce")
    table["motif_sources"] = table["motif_sources"].fillna("none")
    table = table.merge(evidence.annotation_dimension(all_families, priors),
                        on="tf_family", how="left")

    expr_summary = _load_expression_summary(cfg, logger)
    correlations_detail = _load_correlations(cfg, logger)
    testable = _testable_members(correlations_detail, members)
    if testable.empty:
        logger.warning("无法确定可检验 TF 集合，共表达富集回退到全成员表口径")
    coexpr = ranking.coexpression_dimension(expr_summary, members, n_targets, testable=testable)
    if not coexpr.empty:
        table = table.merge(coexpr, on="tf_family", how="left")
        # 数据集已分析：没有达阈值成员记为 0 分，而不是“缺失”
        for column in ("coexpr_n_targets", "coexpr_n_targets_max", "coexpr_max_r",
                       "coexpr_top3_r", "coexpr_family_size", "coexpr_hit_members",
                       "coexpr_hit_rate", "coexpr_enrichment", "coexpr_background_fraction",
                       "coexpr_score"):
            table[column] = table[column].fillna(0)
    de_tbl = ranking.differential_dimension(_load_differential(cfg), members)
    if not de_tbl.empty:
        table = table.merge(de_tbl, on="tf_family", how="left")
        for column in ("de_family_size", "de_n_significant", "de_fraction", "de_enrichment",
                       "de_median_log2fc", "de_best_log2fc", "de_score"):
            table[column] = table[column].fillna(0)

    # motif 层能给出 TGA/Trihelix 等家族，但成员表若没有对应基因，
    # 表达维度是无法评估（而不是阴性），按缺失处理并降低证据覆盖度。
    member_families = set(members["tf_family"].astype(str))
    no_members = ~table["tf_family"].isin(member_families)
    if no_members.any():
        expr_cols = [c for c in table.columns if c.startswith(("coexpr_", "de_"))]
        table.loc[no_members, expr_cols] = np.nan
        logger.warning("以下家族缺少成员注释，表达维度按缺失处理：%s",
                       ", ".join(table.loc[no_members, "tf_family"]))

    table = table.rename(columns={"coexpr_score": "coexpression_score"})
    input_table = table.assign(
        motif=table["motif_score"],
        functional_annotation=table["annotation_score"],
    )
    if "coexpression_score" in table.columns:
        input_table["coexpression"] = table["coexpression_score"]
    if "de_score" in table.columns:
        input_table["differential_expression"] = table["de_score"]
    scored = ranking.combine(input_table, weights)
    scored["_n_targets"] = n_targets
    ranked = ranking.rank(scored, cfg["integration"].get("tier_cutoffs", {}))
    ranked["_n_targets"] = n_targets

    # 第二视图：完全不计 motif 维度，回答“如果 motif 不可用，家族怎么排”。
    # 无 motif 家族（NAC/MADS/GRAS/NF-Y/Homeobox）在这里是可比的，不再被候选池隐藏。
    agnostic_input = input_table.copy()
    agnostic_input["motif"] = np.nan
    agnostic = ranking.combine(agnostic_input, weights)
    agnostic_ranked = ranking.rank(agnostic, cfg["integration"].get("tier_cutoffs", {}))
    agnostic_score = dict(zip(agnostic_ranked["tf_family"], agnostic_ranked["weighted_score"]))
    agnostic_rank = dict(zip(agnostic_ranked["tf_family"], agnostic_ranked["rank"]))
    ranked["motif_agnostic_score"] = ranked["tf_family"].map(agnostic_score)
    ranked["motif_agnostic_rank"] = ranked["tf_family"].map(agnostic_rank)

    genes_tbl = _genes_per_family(ranked, target_ids)
    ranked = ranked.merge(genes_tbl, on="tf_family", how="left")

    order = [c for c in ORDER_COLUMNS if c in ranked.columns]
    ranking_df = ranked[order].copy()
    score_cols = ["motif_score", "pwm_score", "cis_score", "coexpression_score", "de_score",
                  "annotation_score", "pwm_best_pvalue", "coexpr_max_r"]
    for column in score_cols:
        if column in ranking_df.columns:
            if column.endswith("pvalue"):
                ranking_df[column] = pd.to_numeric(ranking_df[column], errors="coerce").apply(
                    lambda v: f"{v:.3e}" if pd.notna(v) else ""
                )
            else:
                ranking_df[column] = pd.to_numeric(ranking_df[column], errors="coerce").round(2)
    report_df = ranking.selection_report(ranked)
    target_level = _target_level(pwm, cis, target_ids)

    # --- 成员级暂定排序（四维，SA 维度缺失）---
    member_ranking = members_mod.rank_members(
        members, table, expr_summary, _load_differential(cfg), priors, target_ids,
    )
    if not member_ranking.empty:
        logger.info("成员级暂定排序：%d 个成员，Tier1-provisional %d 个",
                    len(member_ranking),
                    int((member_ranking["provisional_tier"] == "Tier1-provisional").sum()))

    direct_result = _direct_evidence(cfg, logger, members, target_ids)

    shortlist = _candidate_shortlist(cfg, logger, member_ranking, target_ids, ranked,
                                     correlations=correlations_detail)

    sens_summary, sens_compare = sensitivity.run(input_table, weights, top_n=5)

    stability_result = _run_stability(
        cfg, logger, table, members, expr_summary, _load_differential(cfg), priors,
        target_ids, weights, motif_out, bg_table, known_families,
    )

    top_ids = ranked[ranked["tier"] == "Tier1"]["tf_family"].tolist()
    top_members = pd.DataFrame()
    if top_ids and not members.empty:
        top_members = members[members["tf_family"].isin(top_ids)].copy()
        top_members = top_members.merge(
            ranking_df[["tf_family", "rank", "tier", "weighted_score"]], on="tf_family", how="left"
        ).sort_values(["rank", "tf_member_id" if "tf_member_id" in top_members.columns else "gene_id"])

    weights_df = pd.DataFrame(
        [{"dimension": k, "weight": v, "label": ranking.DIMENSION_LABELS.get(k, k)}
         for k, v in weights.items()]
    )
    weights_df["available_this_run"] = weights_df["dimension"].apply(
        lambda d: "Y" if (f"{d}_available" in ranked.columns
                          and (ranked[f"{d}_available"] == "Y").any()) else "N"
    )

    agnostic_df = ranking_df[["motif_agnostic_rank", "tf_family", "motif_agnostic_score",
                              "coexpression_score", "de_score", "annotation_score"]].copy()
    agnostic_df = agnostic_df.sort_values("motif_agnostic_rank")
    tables.write_xlsx(
        {"family_evidence": ranking_df, "target_level_evidence": target_level,
         "motif_agnostic_ranking": agnostic_df,
         "weights": weights_df,
         "pwm_background_correction": pwm_corr_tbl,
         "cis_background_correction": cis_corr_tbl},
        out / "integrated_evidence_matrix.xlsx",
        notes={
            "评分策略": cfg["integration"]["strategy"],
            "候选家族": "18 个目标家族全部进入排序；无 motif 证据的家族 motif 维度记为缺失",
            "缺失处理": "缺失维度不记为 0 分，而是从分母中剔除并记录 evidence_coverage",
            "Motif 合成": "PWM 层 0.75 + 策展顺式元件层 0.25（两层都可用时）",
            "背景校正": "家族层置换 p（保留同家族条目相关性）+ 家族内最大 FE；"
                        "C = max(0, min(1, log2(FE))) × (1 - q)",
            "第二视图": "motif_agnostic_ranking 完全不计 motif，用于判断无 motif 家族的位置",
            "原始与校正分": "motif_score_raw / pwm_score_raw / cis_score_raw 保留未校正值",
            "生成时间": datetime.now().isoformat(timespec="seconds"),
        },
    )
    tables.write_xlsx({"candidate_ranking": ranking_df, "weights": weights_df},
                      out / "candidate_TF_ranking.xlsx")
    tables.write_xlsx(
        {"top_candidates": ranking_df[ranking_df["tier"].isin(["Tier1", "Tier2"])],
         "top_family_members": top_members},
        out / "top_candidate_TFs.xlsx",
        notes={"说明": "Tier1/Tier2 为家族级候选；成员级需结合表达数据与实验收缩"},
    )
    tables.write_xlsx({"selection_report": report_df}, out / "candidate_selection_report.xlsx")
    _write_top20_per_target(cfg, out, members, logger)

    if not member_ranking.empty:
        tables.write_xlsx(
            {
                "provisional_ranking": member_ranking,
                "tier1_provisional": member_ranking[
                    member_ranking["provisional_tier"] == "Tier1-provisional"],
                "family_supported": member_ranking[
                    member_ranking["binding_tier"].isin(["B", "C"])],
                "member_specific": member_ranking[member_ranking["binding_tier"] == "A"],
            },
            out / "member_level_candidates.xlsx",
            notes={
                "性质": "Provisional ranking（暂定），不是最终实验候选",
                "主分维度": f"coexpression 0.20 / pathogen 0.15 / annotation 0.15（合计 "
                            f"{members_mod.MEMBER_TOTAL:.2f} 归一化）；结合等级只作为门控与注释",
                "结合分级": "A 成员特异性 PWM（当前不可得）/ B 家族 PWM / C 仅元件 / D 无；"
                            "B/C 的家族 motif 分若被背景校正为 0，binding_status 会标注",
                "敏感性": "provisional_score_with_binding 保留旧四维口径，仅用于对照",
                "完整度": "n_dimensions_used 为 3 表示共表达/病原/注释齐全；缺失不补 0",
            },
        )
        tables.write_tsv(
            members_mod.provenance(member_ranking, dataset=str(cfg["expression"].get("dataset", ""))),
            out / "candidate_TF_evidence_provenance.tsv",
        )
    tables.write_xlsx(
        {"sensitivity_summary": sens_summary, "ranking_comparison": sens_compare},
        out / "ranking_sensitivity_analysis.xlsx",
        notes={"说明": "spearman_rho_vs_base 接近 1 表示排序对权重不敏感"},
    )

    runlog.add("Module5", "integration", "OK",
               f"候选家族={len(ranking_df)}, Tier1={len(top_ids)}, 证据覆盖度={ranked['evidence_coverage'].max():.2f}")
    logger.info("Module 5 完成：%d 个候选家族，Top: %s", len(ranking_df),
                ", ".join(ranking_df.head(5)["tf_family"].tolist()))
    return {"ranking": ranking_df, "table": ranked, "report": report_df,
            "sensitivity": sens_summary, "target_level": target_level,
            "top_members": top_members, "weights": weights_df,
            "stability": stability_result, "direct_evidence": direct_result,
            "shortlist": shortlist}
