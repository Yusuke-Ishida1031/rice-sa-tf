"""Module 4：公开转录组检索、差异表达与 TF-target 共表达。"""
from __future__ import annotations

from datetime import datetime
from pathlib import Path

import numpy as np
import pandas as pd

from modules.common import config as cfgmod
from modules.common import tables
from modules.expression import coexpression, de, fetch

STATUS_HEADER = ["module", "feature", "status", "reason", "evidence_available", "checked_at"]


def _status(feature: str, status: str, reason: str, available: bool) -> dict:
    return {"module": "Module4", "feature": feature, "status": status, "reason": reason,
            "evidence_available": "Y" if available else "N",
            "checked_at": datetime.now().isoformat(timespec="seconds")}


def _skip(cfg, out, logger, runlog, reason: str) -> dict:
    now = datetime.now().isoformat(timespec="seconds")
    status = pd.DataFrame([
        {"module": "Module4", "feature": feature, "status": "SKIPPED", "reason": reason,
         "evidence_available": "N", "checked_at": now}
        for feature in ("dataset_search", "differential_expression", "coexpression")
    ])
    tables.write_tsv(status, out / "expression_status.tsv")
    tables.write_xlsx({"status": status}, out / "dataset_quality_control.xlsx",
                      notes={"说明": "设置 expression.enabled=true 并保证可访问 EBI Expression Atlas 后启用"})
    logger.info("Module 4 跳过：%s", reason)
    runlog.add("Module4", "expression", "SKIPPED", reason)
    return {"enabled": False, "correlations": pd.DataFrame(), "summary": pd.DataFrame(),
            "de": pd.DataFrame(), "status": status}


def run(cfg: dict, logger, runlog) -> dict:
    out = cfgmod.result_dir(cfg, "expression")
    expr = cfg["expression"]
    if not bool(expr.get("enabled", False)):
        return _skip(cfg, out, logger, runlog,
                     "expression.enabled=false；共表达与差异表达证据标记为缺失，不参与打分")

    gene_out = cfgmod.result_dir(cfg, "gene", create=False)
    target_ids = pd.read_csv(gene_out / "promoter_inputs.tsv", sep="\t",
                             encoding="utf-8-sig")["gene_id"].tolist()
    members = pd.read_csv(cfgmod.db_dir(cfg, "TF") / "rice_TF_families.tsv",
                          sep="\t", dtype=str, encoding="utf-8-sig").fillna("")
    tf_ids = sorted(set(members["gene_id"]))

    status_rows: list[dict] = []

    # --- 1. 数据集检索 ---
    candidates = pd.DataFrame()
    if bool(expr.get("auto_search", True)):
        try:
            candidates = fetch.search(cfg, logger)
            if not candidates.empty:
                selected = str(expr.get("dataset", "") or "")
                candidates["selected"] = np.where(candidates["accession"] == selected, "Y", "")
                tables.write_tsv(candidates, out / "dataset_candidates.tsv")
                status_rows.append(_status(
                    "dataset_search", "OK",
                    f"水稻差异表达实验 {len(candidates)} 个，关键词命中 "
                    f"{int((candidates['n_keyword_hits'] > 0).sum())} 个", True))
            else:
                status_rows.append(_status("dataset_search", "WARN", "未检索到候选实验", False))
        except Exception as exc:  # noqa: BLE001
            logger.warning("数据集检索失败（将尝试直接使用指定数据集）：%s", exc)
            status_rows.append(_status("dataset_search", "WARN", f"检索失败：{exc}", False))

    # --- 2. 数据集获取 ---
    accession = str(expr.get("dataset", "") or "")
    if not accession:
        if candidates.empty:
            return _skip(cfg, out, logger, runlog, "未指定 expression.dataset 且检索无结果")
        accession = str(candidates.iloc[0]["accession"])
    db_dir = cfgmod.db_dir(cfg, "expression") / accession
    manifest = pd.DataFrame()
    try:
        # path 记录相对项目根的路径（v2.5：避免泄漏本机绝对路径）
        manifest = fetch.ensure_dataset(accession, db_dir, logger, root=cfgmod.root(cfg))
        tables.write_tsv(manifest, out / "dataset_manifest.tsv")
        status_rows.append(_status("dataset_manifest", "OK",
                                   f"{accession}：{len(manifest)} 个文件，"
                                   f"{manifest['size_mb'].sum():.1f} MB", True))
    except Exception as exc:  # noqa: BLE001
        logger.error("数据集下载失败：%s", exc)
        return _skip(cfg, out, logger, runlog, f"数据集 {accession} 获取失败：{exc}")

    # --- 3. 读取与基因 ID 统一 ---
    counts_raw = fetch.read_raw_counts(db_dir / f"{accession}-raw-counts.tsv")
    design = fetch.read_sample_design(db_dir / f"{accession}.condensed-sdrf.tsv")
    logger.info("表达矩阵 %d 基因 × %d 样本；设计表 %d 行",
                counts_raw.shape[0], counts_raw.shape[1], len(design))

    rap_cfg = cfg["databases"]["rapdb"]
    os2loc = de.os_to_loc(cfgmod.db_dir(cfg, "annotation") / rap_cfg["rap_msu"])
    counts, dropped = de.to_locus_matrix(counts_raw, os2loc, logger)
    logcpm = de.log_cpm(counts)

    # --- 4. 差异表达 ---
    factor = str(expr.get("contrast", {}).get("factor", "infect"))
    control_value = str(expr.get("contrast", {}).get("control", "mock"))
    de_cfg = expr.get("de", {})
    try:
        # 主模型：逐菌株 3v3 + 共同对照随机效应（DL τ²）meta 合并，
        # 避免 30 个处理样本被当成 30 个独立重复
        de_table = de.differential_meta(
            counts, logcpm, design, factor, control_value,
            min_cpm=float(de_cfg.get("min_cpm", 1.0)),
            min_fc=float(de_cfg.get("min_fc", 1.0)),
            fdr_threshold=float(de_cfg.get("fdr", 0.05)),
        )
        # 敏感性分析：合并 30 vs 3 的 Welch（旧口径），保留但不作为主结论
        de_pooled = de.differential(
            counts, logcpm, design, factor, control_value,
            min_cpm=float(de_cfg.get("min_cpm", 1.0)),
            min_fc=float(de_cfg.get("min_fc", 1.0)),
            fdr_threshold=float(de_cfg.get("fdr", 0.05)),
        )
        de_summary = de.summarise(de_table, target_ids)
        target_de = de_table[de_table["gene_id"].isin(target_ids)].copy()
        target_de = target_de.merge(
            pd.read_csv(gene_out / "promoter_inputs.tsv", sep="\t", encoding="utf-8-sig")
            [["gene_id", "gene_name"]], on="gene_id", how="left")

        # 逐处理组效应量与 95% CI（保留实验结构，不把 10 个菌株合并成单一因子）
        per_strain = de.per_strain_effects(logcpm.loc[de_table["gene_id"]], design,
                                           factor, control_value)
        keep = set(target_ids) | set(de_table.loc[de_table["significant"], "gene_id"])
        per_strain = per_strain[per_strain["gene_id"].isin(keep)]

        tables.write_tsv(de_table, out / "differential_expression.tsv")
        tables.write_tsv(de_pooled, out / "differential_expression_pooled.tsv")
        tables.write_tsv(per_strain, out / "differential_expression_by_strain.tsv")
        tables.write_xlsx(
            {"gene_level": de_table, "gene_level_pooled": de_pooled,
             "target_genes": target_de, "summary": de_summary,
             "per_group_effects": per_strain},
            out / "differential_expression.xlsx",
            notes={
                "数据集": f"EBI Expression Atlas {accession}",
                "对比": f"{factor} != {control_value}",
                "归一化": "CPM；组间比较在 log2(CPM+0.5) 上",
                "主模型": "逐处理组（菌株）3 vs 3 + 共同对照随机效应 meta"
                          "（DerSimonian-Laird τ²，方差含共享 mock 协方差）；分析单位为菌株",
                "敏感性": "gene_level_pooled 为 30 处理 vs 3 mock 的合并 Welch，仅用于对照",
                "显著性": f"FDR<={de_cfg.get('fdr', 0.05)} 且 |log2FC|>={de_cfg.get('min_fc', 1.0)}",
                "稳健性": "n_strains_up/down 表示 10 个菌株中同向变化的个数；"
                          "strain_log2fc_sd 与 i2_percent 表示菌株间异质性",
            },
        )
        n_sig = int(de_table["significant"].sum())
        status_rows.append(_status(
            "differential_expression", "OK",
            f"{accession}：主模型逐菌株共同对照随机效应 meta，检验 {len(de_table)} 基因，显著 {n_sig} 个；"
            f"9 个目标中 {int(target_de['significant'].sum())} 个显著", True))
        logger.info("差异表达完成：%d 个基因（逐菌株共同对照 meta），显著 %d 个", len(de_table), n_sig)
    except Exception as exc:  # noqa: BLE001
        logger.error("差异表达失败：%s", exc)
        de_table = pd.DataFrame()
        de_pooled = pd.DataFrame()
        de_summary = pd.DataFrame()
        target_de = pd.DataFrame()
        status_rows.append(_status("differential_expression", "FAILED", str(exc), False))

    # --- 5. 共表达 ---
    correlations = pd.DataFrame()
    summary = pd.DataFrame()
    try:
        expressed = counts.index[de.cpm(counts).mean(axis=1) >= float(de_cfg.get("min_cpm", 1.0))]
        matrix = logcpm.loc[expressed]
        # B4: 按处理组（infect 因子）去均值，扣除菌株处理主效应
        groups = None
        if factor in design.columns:
            groups = design.set_index(design.columns[0])[factor]
        correlations = coexpression.correlate(
            matrix, tf_ids, target_ids,
            methods=tuple(expr.get("correlation_methods", ["pearson", "spearman"])),
            min_samples=int(expr.get("min_samples", 8)),
            groups=groups,
            n_workers=int(expr.get("n_workers", 0)) or None,
        )
        summary = coexpression.summarize(
            correlations,
            float(expr.get("correlation_threshold", 0.6)),
            float(expr.get("fdr_threshold", 0.05)),
        )
        tables.write_tsv(correlations, out / "TF_target_correlation.tsv")
        tables.write_xlsx(
            {"correlation": correlations, "summary": summary},
            out / "TF_target_correlation.xlsx",
            notes={
                "样本数": matrix.shape[1],
                "有效自由度": f"去 {int(groups.nunique()) if groups is not None else 0} 个处理组均值后，"
                              f"n_eff={max(matrix.shape[1] - (int(groups.nunique()) if groups is not None else 0), 3)}",
                "阈值": f"|r|>={expr.get('correlation_threshold')} 且 FDR<={expr.get('fdr_threshold')}",
                "表达过滤": f"平均 CPM>={de_cfg.get('min_cpm', 1.0)}",
                "FDR 口径": f"BH 分母为全部 {len(correlations)} 次检验"
                            "（TF×靶标×Pearson/Spearman 两法合并），不是单一方法的检验数",
                "说明": "相关不等于因果；p 值按去组均值后的有效自由度计算",
            },
        )
        status_rows.append(_status(
            "coexpression", "OK",
            f"{matrix.shape[1]} 样本；可检验 TF {correlations['tf_member_id'].nunique()} 个"
            f"（成员表 {len(tf_ids)} 个，表达矩阵覆盖后参与计算），"
            f"目标 {len(target_ids)} 个，达阈值 TF {summary.shape[0]} 个", True))
        logger.info("共表达完成：%d 对相关，达阈值 TF %d 个", len(correlations), len(summary))
    except Exception as exc:  # noqa: BLE001
        logger.error("共表达失败：%s", exc)
        status_rows.append(_status("coexpression", "FAILED", str(exc), False))

    # --- 5b. 三病原 meta-共表达（Xoc + Xoo + 稻瘟，2026-11-16） ---
    meta_summary = pd.DataFrame()
    if bool(expr.get("meta_coexpression", False)):
        try:
            from modules.expression import coexpression_meta

            meta_res = coexpression_meta.run_standalone(cfg, logger)
            meta_summary = meta_res["summary"]
            status_rows.append(_status(
                "meta_coexpression", "OK",
                f"三病原 meta：{len(meta_res['meta'])} 检验、可检验 TF "
                f"{meta_res['meta']['tf_member_id'].nunique()} 个、达标 TF {len(meta_summary)} 个"
                "（Xoc 权重 1.0 / Xoo 1.0 / 稻瘟 0.5，方向一致性要求）", True))
            runlog.add("Module4", "meta_coexpression", "OK",
                       f"tests={len(meta_res['meta'])}, passing_tfs={len(meta_summary)}")
        except Exception as exc:  # noqa: BLE001
            logger.error("meta 共表达失败（Module 5 将回退旧口径）：%s", exc)
            status_rows.append(_status("meta_coexpression", "FAILED", str(exc), False))

    # --- 5c. 病原响应验证层（Xoo + 稻瘟三档 + OsERF101 扰动检验） ---
    try:
        from modules.expression import pathogen_response

        pr_res = pathogen_response.run_standalone(cfg, logger)
        tier_counts = pr_res["targets"]["pathogen_response_tier"].value_counts().to_dict()
        status_rows.append(_status(
            "pathogen_response", "OK",
            f"9 靶标三档：responsive {tier_counts.get('responsive', 0)} / "
            f"weak {tier_counts.get('weak', 0)} / none {tier_counts.get('none', 0)}"
            "；Xoo PRJDB13649（WT 主口径）+ 稻瘟 PRJNA523846（三品种多数票）", True))
        runlog.add("Module4", "pathogen_response", "OK",
                   f"tiers={tier_counts}")
    except Exception as exc:  # noqa: BLE001
        logger.error("病原响应验证层失败：%s", exc)
        status_rows.append(_status("pathogen_response", "FAILED", str(exc), False))

    # --- 6. 状态与 QC ---
    sa_rna, _ = _sa_rnaseq(cfg, out, target_ids, logger, status_rows)
    sa_table, sa_summary = _combine_sa(sa_rna, target_ids, out, status_rows, logger)
    status = pd.DataFrame(status_rows)
    tables.write_tsv(status, out / "expression_status.tsv")
    is_control = design[factor].astype(str).str.lower().str.contains(control_value.lower(), regex=False)
    qc_rows = [
        {"item": "dataset", "value": accession},
        {"item": "samples", "value": counts.shape[1]},
        {"item": "genes_mapped_to_LOC", "value": counts.shape[0]},
        {"item": "genes_dropped", "value": dropped},
        {"item": "contrast", "value": f"{factor} != {control_value}"},
        {"item": "n_case_samples", "value": int((~is_control).sum())},
        {"item": "n_control_samples", "value": int(is_control.sum())},
        {"item": "significant_genes", "value": int(de_table["significant"].sum()) if not de_table.empty else 0},
        {"item": "testable_tfs", "value": int(correlations["tf_member_id"].nunique()) if not correlations.empty else 0},
        {"item": "correlation_tests", "value": len(correlations)},
        {"item": "correlated_tfs", "value": len(summary)},
    ]
    tables.write_xlsx(
        {"quality_control": pd.DataFrame(qc_rows), "status": status,
         "design": design},
        out / "dataset_quality_control.xlsx",
        notes={"说明": "样本设计来自 Atlas condensed SDRF；计数表为原始 counts"},
    )

    if not de_table.empty:
        runlog.add("Module4", "differential", "OK",
                   f"{accession}: tested={len(de_table)}, significant={int(de_table['significant'].sum())}")
    if not correlations.empty:
        runlog.add("Module4", "coexpression", "OK", f"pairs={len(correlations)}")
    logger.info("Module 4 完成，输出 %s", out)
    return {"enabled": True, "dataset": accession, "manifest": manifest,
            "correlations": correlations, "summary": summary,
            "de": de_table, "de_pooled": de_pooled, "de_summary": de_summary,
            "target_de": target_de, "sa_response": sa_table, "sa_summary": sa_summary,
            "status": status}


def _register_sa_manifest(cfg, out, sa_cfg: dict, accession: str) -> None:
    """把 SA RNA-seq 数据文件补登记进 dataset_manifest.tsv（v2.5：来源可追溯）。

    此前 manifest 只登记 Atlas 主数据集（E-GEOD-67588），PRJNA882606 的
    计数矩阵/设计表无 MD5 与来源记录；path 一律写相对项目根的路径。
    """
    from modules.common.provenance import file_md5

    root = cfgmod.root(cfg)
    manifest_path = out / "dataset_manifest.tsv"
    existing = pd.read_csv(manifest_path, sep="\t", encoding="utf-8-sig") \
        if manifest_path.exists() else pd.DataFrame()
    if not existing.empty and (existing["dataset"] == accession).any():
        return  # 已登记，避免重跑时重复追加

    files = [
        ("gene_counts", Path(str(sa_cfg.get("counts", "")))),
        ("sample_design", Path(str(sa_cfg.get("design", "")))),
    ]
    rows = []
    for role, path in files:
        if not path.is_absolute():
            path = root / path
        if not path.exists():
            continue
        rows.append({
            "dataset": accession,
            "role": role,
            "file": path.name,
            "path": str(path.resolve().relative_to(root.resolve())).replace("\\", "/"),
            "size_mb": round(path.stat().st_size / 1e6, 2),
            "md5": file_md5(path),
            "downloaded_this_run": "N",
            "source": "https://www.ebi.ac.uk/ena/browser/view/" + accession
                      + "（reads 清单见 database/expression/PRJNA882606/urls.txt）",
            "retrieved_at": datetime.now().isoformat(timespec="seconds"),
        })
    if not rows:
        return
    combined = pd.concat([existing, pd.DataFrame(rows)], ignore_index=True)
    tables.write_tsv(combined, manifest_path)


def _sa_rnaseq(cfg: dict, out, target_ids: list[str], logger,
               status_rows: list) -> tuple[pd.DataFrame, pd.DataFrame]:
    """SA 直接处理 RNA-seq（PRJNA882606）：根尖，500 μM SA vs mock，WT 3v3。"""
    sa_cfg = cfg.get("expression", {}).get("sa_rnaseq", {})
    if not bool(sa_cfg.get("enabled", False)):
        status_rows.append(_status("sa_rnaseq", "SKIPPED", "配置未启用（sa_rnaseq）", False))
        return pd.DataFrame(), pd.DataFrame()

    root = cfgmod.root(cfg)
    counts_path = root / str(sa_cfg.get("counts", ""))
    design_path = root / str(sa_cfg.get("design", ""))
    if not counts_path.exists() or not design_path.exists():
        status_rows.append(_status(
            "sa_rnaseq", "UNAVAILABLE",
            f"计数矩阵或设计表不存在：{counts_path.name} / {design_path.name}", False))
        return pd.DataFrame(), pd.DataFrame()

    counts = pd.read_csv(counts_path, sep="\t", comment="#", index_col=0)
    counts = counts.drop(columns=[c for c in ("Chr", "Start", "End", "Strand", "Length")
                                  if c in counts.columns])
    design = pd.read_csv(design_path, sep="\t", encoding="utf-8-sig")
    samples = [str(s) for s in design["sample"] if str(s) in counts.columns]
    if len(samples) < 4:
        status_rows.append(_status(
            "sa_rnaseq", "FAILED",
            f"设计表样本与计数矩阵不匹配（匹配 {len(samples)} 个）", False))
        return pd.DataFrame(), pd.DataFrame()
    counts = counts[samples]
    counts.index = counts.index.astype(str).str.split(".").str[0]
    counts = counts.groupby(level=0).sum()
    logcpm = de.log_cpm(counts)

    accession = str(sa_cfg.get("accession", "PRJNA882606"))
    table = de.differential(
        counts, logcpm, design, "treatment", str(sa_cfg.get("control", "mock")),
        min_cpm=float(sa_cfg.get("min_cpm", 1.0)),
        min_fc=float(sa_cfg.get("min_fc", 1.0)),
        fdr_threshold=float(sa_cfg.get("fdr", 0.05)),
    )
    table["dataset"] = accession
    table["n_probes"] = np.nan
    table = table.rename(columns={"n_case_samples": "n_case", "n_control_samples": "n_control"})
    targets = table[table["gene_id"].isin(target_ids)].copy()

    tables.write_tsv(table, out / "sa_rnaseq.tsv")
    _register_sa_manifest(cfg, out, sa_cfg, accession)
    tables.write_xlsx(
        {"gene_level": table, "target_genes": targets, "design": design},
        out / "sa_rnaseq.xlsx",
        notes={
            "数据集": f"ENA {accession}（水稻根尖，500 μM SA vs mock，WT 3 重复）",
            "处理": "CPM → log2(CPM+0.5) → Welch t 检验 → BH FDR",
            "显著性": f"FDR<={sa_cfg.get('fdr', 0.05)} 且 |log2FC|>={sa_cfg.get('min_fc', 1.0)}",
            "限制": "根尖组织、单一 SA 浓度；不能外推到叶片免疫反应",
        },
    )
    n_sig = int(table["significant"].sum())
    n_target_sig = int(targets["significant"].sum())
    n_target_measured = int(targets["gene_id"].nunique())
    status_rows.append(_status(
        "sa_rnaseq", "OK",
        f"{accession}：{len(table)} 个基因检验，{n_sig} 个显著；"
        f"{n_target_measured}/9 个靶标可测，{n_target_sig} 个显著", True))
    logger.info("SA RNA-seq %s：%d 个基因，显著 %d 个；目标基因显著 %d 个",
                accession, len(table), n_sig, n_target_sig)
    return table, targets


def _combine_sa(rna: pd.DataFrame, target_ids: list[str], out,
                status_rows: list, logger) -> tuple[pd.DataFrame, pd.DataFrame]:
    """写出 SA 直接处理 RNA-seq 的响应表。"""
    if rna is None or rna.empty:
        status_rows.append(_status("sa_response", "UNAVAILABLE", "无可用 SA 数据集", False))
        return pd.DataFrame(), pd.DataFrame()

    combined = rna.copy()
    combined["source"] = "RNA-seq"
    combined["n_probes"] = np.nan
    combined = combined.rename(columns={"n_case_samples": "n_case",
                                        "n_control_samples": "n_control"})
    columns = ["gene_id", "log2fc", "pvalue", "fdr", "significant", "dataset",
               "n_case", "n_control", "source", "n_probes"]
    combined = combined.reindex(columns=columns)
    summary = (combined.groupby(["dataset", "source"])
               .agg(genes=("gene_id", "nunique"),
                    significant=("significant", "sum"),
                    n_case=("n_case", "max"),
                    n_control=("n_control", "max"),
                    min_p=("pvalue", "min"))
               .reset_index())
    targets = combined[combined["gene_id"].isin(target_ids)].copy()
    tables.write_tsv(combined, out / "sa_response.tsv")
    tables.write_xlsx(
        {"sa_response": combined, "dataset_summary": summary, "target_genes": targets},
        out / "sa_response.xlsx",
        notes={
            "数据": "RNA-seq（PRJNA882606，根尖 3v3）",
            "说明": "RNA-seq 为根尖 500 μM SA 3v3；靶标覆盖见 target_genes 表",
            "显著性": "FDR<=0.05 且 |log2FC|>=1",
        },
    )
    status_rows.append(_status(
        "sa_response", "OK",
        f"PRJNA882606 根尖 500 μM SA 3v3：{combined['gene_id'].nunique()} 个基因检验，"
        f"{int(combined['significant'].sum())} 个显著", True))
    logger.info("SA 响应合并：%d 行，%d 个数据集", len(combined),
                combined["dataset"].nunique())
    return combined, summary
