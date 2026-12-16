"""Module 6：质量控制汇总、图表、报告与可复现性记录。"""
from __future__ import annotations

from datetime import datetime
from pathlib import Path

import pandas as pd

from modules.common import config as cfgmod
from modules.common import tables
from modules.common.provenance import software_versions
from modules.report import figures, qc, report


def _sheet(path, sheet: str) -> pd.DataFrame:
    if not path.exists():
        return pd.DataFrame()
    try:
        return pd.read_excel(path, sheet_name=sheet)
    except Exception:  # noqa: BLE001
        return pd.DataFrame()


def _names(cfg: dict) -> dict[str, str]:
    df = pd.read_csv(cfgmod.input_file(cfg, "gene_list"), dtype=str, encoding="utf-8-sig").fillna("")
    return dict(zip(df["gene_id"], df.get("gene_name", "")))


def run(cfg: dict, logger, runlog) -> dict:
    out = cfgmod.result_dir(cfg, "report")
    paths = {key: cfgmod.result_dir(cfg, key, create=False)
             for key in ("gene", "promoter", "motif", "expression", "integration")}
    fig_dir = out / "figures"
    fig_dir.mkdir(parents=True, exist_ok=True)
    dpi = int(cfg.get("output", {}).get("dpi", 300))

    names = _names(cfg)
    target_ids = list(names.keys())
    genes = pd.read_csv(paths["gene"] / "gene_coordinates.tsv", sep="\t", encoding="utf-8-sig")
    promoter_qc = _sheet(paths["promoter"] / "promoter_quality_control.xlsx", "quality_control")
    cis_summary = _sheet(paths["motif"] / "cis_element_results.xlsx", "summary")
    cis_counts = _sheet(paths["motif"] / "cis_element_results.xlsx", "count_matrix")
    pwm_matrix = _sheet(paths["motif"] / "TF_target_matrix.xlsx", "motif_hit_counts")
    family_stats = _sheet(paths["motif"] / "TF_family_statistics.xlsx", "family_statistics")
    ranking = _sheet(paths["integration"] / "candidate_TF_ranking.xlsx", "candidate_ranking")
    report_df = _sheet(paths["integration"] / "candidate_selection_report.xlsx", "selection_report")
    sensitivity = _sheet(paths["integration"] / "ranking_sensitivity_analysis.xlsx",
                         "sensitivity_summary")
    sens_compare = _sheet(paths["integration"] / "ranking_sensitivity_analysis.xlsx",
                          "ranking_comparison")
    target_level = _sheet(paths["integration"] / "integrated_evidence_matrix.xlsx",
                          "target_level_evidence")
    motif_agnostic = _sheet(paths["integration"] / "integrated_evidence_matrix.xlsx",
                            "motif_agnostic_ranking")
    promoter_info = _sheet(paths["promoter"] / "promoter_information.xlsx", "promoter_information")
    rap_path = paths["gene"] / "rapdb_cross_validation.tsv"
    rapdb_df = pd.read_csv(rap_path, sep="\t", encoding="utf-8-sig") if rap_path.exists() else pd.DataFrame()
    target_de = _sheet(paths["expression"] / "differential_expression.xlsx", "target_genes")
    sa_table = pd.read_csv(paths["expression"] / "sa_response.tsv", sep="\t", encoding="utf-8-sig") \
        if (paths["expression"] / "sa_response.tsv").exists() else pd.DataFrame()
    de_summary = _sheet(paths["expression"] / "differential_expression.xlsx", "summary")
    coexpr_summary = _sheet(paths["expression"] / "TF_target_correlation.xlsx", "summary")
    expr_qc = _sheet(paths["expression"] / "dataset_quality_control.xlsx", "quality_control")
    expr_status = pd.read_csv(paths["expression"] / "expression_status.tsv", sep="\t",
                              encoding="utf-8-sig") if (paths["expression"] / "expression_status.tsv").exists() \
        else pd.DataFrame()
    bg_path = paths["motif"] / "background_enrichment.tsv"
    background_enrichment = pd.read_csv(bg_path, sep="\t", encoding="utf-8-sig") \
        if bg_path.exists() else pd.DataFrame()
    bf_path = paths["motif"] / "background_enrichment_family.tsv"
    background_family = pd.read_csv(bf_path, sep="\t", encoding="utf-8-sig") \
        if bf_path.exists() else pd.DataFrame()
    overlap_regions = _sheet(paths["promoter"] / "promoter_information.xlsx", "overlap_regions")
    masked_comparison = _sheet(paths["motif"] / "motif_annotation.xlsx", "masked_region_comparison")
    member_ranking = _sheet(paths["integration"] / "member_level_candidates.xlsx", "provisional_ranking")
    integ = paths["integration"]
    family_stability = pd.read_csv(integ / "family_stability.tsv", sep="\t", encoding="utf-8-sig") \
        if (integ / "family_stability.tsv").exists() else pd.DataFrame()
    member_stability = pd.read_csv(integ / "member_stability.tsv", sep="\t", encoding="utf-8-sig") \
        if (integ / "member_stability.tsv").exists() else pd.DataFrame()
    robustness = pd.read_csv(integ / "evidence_robustness.tsv", sep="\t", encoding="utf-8-sig") \
        if (integ / "evidence_robustness.tsv").exists() else pd.DataFrame()
    rank_long = pd.read_csv(integ / "ranking_transition.tsv", sep="\t", encoding="utf-8-sig") \
        if (integ / "ranking_transition.tsv").exists() else pd.DataFrame()
    member_long = pd.read_csv(integ / "member_ranking_transition.tsv", sep="\t", encoding="utf-8-sig") \
        if (integ / "member_ranking_transition.tsv").exists() else pd.DataFrame()
    scenario_defs = pd.read_csv(integ / "scenario_definitions.tsv", sep="\t", encoding="utf-8-sig") \
        if (integ / "scenario_definitions.tsv").exists() else pd.DataFrame()
    direct_records = pd.read_csv(integ / "TF_target_direct_evidence.tsv", sep="\t",
                                 encoding="utf-8-sig") \
        if (integ / "TF_target_direct_evidence.tsv").exists() else pd.DataFrame()
    direct_target = _sheet(integ / "direct_evidence_matrix.xlsx", "target_summary")
    shortlist = pd.read_csv(integ / "candidate_shortlist.tsv", sep="\t", encoding="utf-8-sig") \
        if (integ / "candidate_shortlist.tsv").exists() else pd.DataFrame()

    # --- 三病原 meta-共表达与病原响应验证层（2026-11-16） ---
    expr_dir = paths["expression"]
    meta_summary_tbl = pd.read_csv(expr_dir / "TF_target_correlation_meta_summary.tsv",
                                   sep="\t", encoding="utf-8-sig") \
        if (expr_dir / "TF_target_correlation_meta_summary.tsv").exists() else pd.DataFrame()
    meta_vs_xoc = pd.read_csv(expr_dir / "coexpression_meta_vs_xoc.tsv",
                              sep="\t", encoding="utf-8-sig") \
        if (expr_dir / "coexpression_meta_vs_xoc.tsv").exists() else pd.DataFrame()
    meta_tbl = pd.read_csv(expr_dir / "TF_target_correlation_meta.tsv",
                           sep="\t", encoding="utf-8-sig") \
        if (expr_dir / "TF_target_correlation_meta.tsv").exists() else pd.DataFrame()
    pathogen_targets = pd.read_csv(expr_dir / "pathogen_response_targets.tsv",
                                   sep="\t", encoding="utf-8-sig") \
        if (expr_dir / "pathogen_response_targets.tsv").exists() else pd.DataFrame()
    oserf101_pert = pd.read_csv(expr_dir / "oserf101_perturbation.tsv",
                                sep="\t", encoding="utf-8-sig") \
        if (expr_dir / "oserf101_perturbation.tsv").exists() else pd.DataFrame()

    # --- 图表 ---
    fig_files = {}
    try:
        fig_files["motif"] = figures.motif_distribution(
            cis_counts, pwm_matrix, target_ids, names, out / "motif_distribution.pdf", dpi)
        fig_files["evidence"] = figures.evidence_heatmap(
            ranking, out / "candidate_evidence_heatmap.pdf", dpi)
        fig_files["network"] = figures.motif_target_network(
            target_level, ranking, names, out / "motif_target_network.pdf", dpi)
        fig_files["sensitivity"] = figures.ranking_sensitivity(
            sens_compare, out / "ranking_sensitivity_analysis.pdf", dpi)
        main_prom = promoter_info[promoter_info["upstream_bp"] == int(cfg["promoter"]["primary_length"])] \
            if not promoter_info.empty else promoter_info
        fig_files["promoter"] = figures.promoter_architecture(
            main_prom, names, out / "promoter_lengths.pdf", dpi)
        if not target_de.empty:
            fig_files["expression"] = figures.target_expression_response(
                target_de, names, out / "target_expression_response.pdf", dpi)
        if not family_stability.empty:
            fig_files["stability_bars"] = figures.family_stability_bars(
                family_stability, out / "family_stability_top5.pdf", dpi)
            fig_files["stability_box"] = figures.family_rank_distribution(
                rank_long, out / "family_rank_distribution.pdf", dpi)
        if not member_long.empty:
            fig_files["member_heat"] = figures.member_stability_heatmap(
                member_long, out / "member_stability_heatmap.pdf", top_n=40, dpi=dpi)
        logger.info("图表生成完成：%d 张", len(fig_files))
    except Exception as exc:  # noqa: BLE001
        logger.error("图表生成失败：%s", exc)
        runlog.add("Module6", "figures", "FAILED", str(exc))

    # --- 质量控制 ---
    qc_table = qc.collect(cfg, paths, len(target_ids))
    severity = {"FAIL": 3, "WARN": 2, "PARTIAL": 2, "SKIPPED": 1, "OK": 0}
    worst = max((severity.get(s, 0) for s in qc_table["status"]), default=0)
    overall = {3: "FAIL", 2: "WARN", 1: "OK", 0: "OK"}[worst]
    status_counts = qc_table["status"].value_counts().to_dict()
    tables.write_xlsx(
        {"qc_summary": qc_table,
         "overall": pd.DataFrame([{"overall_status": overall,
                                   "total_checks": len(qc_table),
                                   "fail": int(status_counts.get("FAIL", 0)),
                                   "warn": int(status_counts.get("WARN", 0)),
                                   "partial": int(status_counts.get("PARTIAL", 0)),
                                   "skipped": int(status_counts.get("SKIPPED", 0)),
                                   "ok": int(status_counts.get("OK", 0))}])},
        out / "qc_summary.xlsx",
        notes={"判定": "FAIL 表示该模块结果不可用于最终结论；"
                     "PARTIAL 表示部分可用但未进入评分；SKIPPED 表示本轮未启用"},
    )

    # --- 报告 ---
    versions = software_versions()
    ctx = {
        "cfg": cfg, "genes": genes, "promoter_qc": promoter_qc, "cis_summary": cis_summary,
        "family_stats": family_stats, "ranking": ranking, "report": report_df,
        "motif_agnostic": motif_agnostic,
        "qc_table": qc_table, "versions": versions, "sensitivity": sensitivity,
        "rapdb": rapdb_df, "target_de": target_de, "de_summary": de_summary,
        "coexpr_summary": coexpr_summary, "expr_qc": expr_qc, "expr_status": expr_status,
        "background_enrichment": background_enrichment,
        "background_family": background_family,
        "background_n": cfg.get("motif", {}).get("background_test", {}).get("n_promoters", 300),
        "overlap_regions": overlap_regions, "masked_comparison": masked_comparison,
        "member_ranking": member_ranking, "sa_response": sa_table,
        "target_genes": genes,
        "family_stability": family_stability, "member_stability": member_stability,
        "robustness": robustness, "rank_long": rank_long, "scenario_defs": scenario_defs,
        "direct_records": direct_records, "direct_target": direct_target,
        "shortlist": shortlist,
        "meta_summary_tbl": meta_summary_tbl, "meta_vs_xoc": meta_vs_xoc,
        "meta_tbl": meta_tbl, "pathogen_targets": pathogen_targets,
        "oserf101_pert": oserf101_pert,
        "figures": {k: v.with_suffix(".png") for k, v in fig_files.items()},
    }
    pdf_path = out / "Rice_SA_TF_Final_Report.pdf"
    if cfg.get("output", {}).get("pdf_report", True):
        record: list[dict] = []
        try:
            report.build_pdf(pdf_path, ctx, record)
            logger.info("PDF 报告生成：%s", pdf_path)
        except Exception as exc:  # noqa: BLE001
            logger.error("PDF 报告生成失败：%s", exc)
            runlog.add("Module6", "pdf_report", "FAILED", str(exc))
        if record:
            docx_path = out / "Rice_SA_TF_Final_Report.docx"
            try:
                report.write_docx(record, docx_path)
                logger.info("Word 报告生成：%s", docx_path)
            except Exception as exc:  # noqa: BLE001
                logger.error("Word 报告生成失败：%s", exc)
                runlog.add("Module6", "docx_report", "FAILED", str(exc))
    if cfg.get("output", {}).get("excel", True):
        report.build_excel(out / "Rice_SA_TF_Results.xlsx", ctx)

    # --- 可复现性 ---
    runlog.add("Module6", "report", "OK", f"overall={overall}, figures={len(fig_files)}")
    # 注意：必须先 add 再 save，否则交付的 run_log 会缺当前这次记录
    runlog.save(out / "run_log.tsv")
    tables.write_tsv(pd.DataFrame([{"item": k, "value": v} for k, v in versions.items()]),
                     out / "software_versions.tsv")
    try:
        config_ref = str(Path(cfg["_config_path"]).resolve().relative_to(
            cfgmod.root(cfg).resolve())).replace("\\", "/")
    except ValueError:
        config_ref = "config/config.yaml"
    warn_items = "; ".join(
        f"{row['module']}/{row['check']}"
        for _, row in qc_table.iterrows() if str(row.get("status")) in {"WARN", "FAIL", "PARTIAL"}
    ) if not qc_table.empty else ""
    tables.write_tsv(
        pd.DataFrame([{"item": "finished_at", "value": datetime.now().isoformat(timespec="seconds")},
                      {"item": "config", "value": config_ref},
                      {"item": "overall_status", "value": overall},
                      {"item": "warn_items", "value": warn_items or "无"},
                      {"item": "n_targets", "value": len(target_ids)},
                      {"item": "n_candidate_families", "value": len(ranking)}]),
        out / "run_summary.tsv",
    )

    logger.info("Module 6 完成：整体状态 %s，输出目录 %s", overall, out)
    return {"qc": qc_table, "overall": overall, "pdf": pdf_path, "figures": fig_files}
