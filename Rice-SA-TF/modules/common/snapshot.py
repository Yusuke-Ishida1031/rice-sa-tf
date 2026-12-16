"""结果快照：固定一次分析作为后续比较的 baseline。

记录内容
- 当时的 config.yaml 副本；
- 输入数据（基因组/注释/表达）与关键输出的 MD5；
- 软件版本与时间戳。

用途：稳定性分析、参数调整之后可以明确回答"相对谁发生了变化"。
"""
from __future__ import annotations

import shutil
from datetime import datetime
from pathlib import Path

import pandas as pd

from modules.common import config as cfgmod
from modules.common import tables

KEY_OUTPUTS = [
    "01_gene_information/gene_coordinates.tsv",
    "01_gene_information/rapdb_cross_validation.tsv",
    "02_promoter/promoter_coordinates.tsv",
    "02_promoter/promoter_overlap_regions.tsv",
    "03_motif/FIMO_results.tsv",
    "03_motif/family_target_evidence.tsv",
    "03_motif/background_enrichment.tsv",
    "03_motif/background_enrichment_family.tsv",
    "03_motif/motif_mapping_summary.tsv",
    "03_motif/motif_mapping_unassigned.tsv",
    # v2.5：补齐交付包内此前未被 manifest 追踪的关键结果文件
    "03_motif/motif_TF_mapping.xlsx",
    "03_motif/scenario_family_evidence.tsv",
    "04_expression/differential_expression.tsv",
    "04_expression/differential_expression_pooled.tsv",
    "04_expression/differential_expression_by_strain.tsv",
    "04_expression/TF_target_correlation.xlsx",
    "04_expression/TF_target_correlation.tsv",
    "04_expression/TF_target_correlation_meta.xlsx",
    "04_expression/TF_target_correlation_meta.tsv",
    "04_expression/TF_target_correlation_meta_summary.tsv",
    "04_expression/TF_target_correlation_per_dataset.tsv",
    "04_expression/coexpression_meta_vs_xoc.tsv",
    "04_expression/pathogen_response_xoo.tsv",
    "04_expression/pathogen_response_blast.tsv",
    "04_expression/pathogen_response_targets.tsv",
    "04_expression/oserf101_perturbation.tsv",
    "04_expression/expression_status.tsv",
    "04_expression/dataset_manifest.tsv",
    "04_expression/sa_response.tsv",
    "04_expression/sa_rnaseq.tsv",
    "05_integration/candidate_TF_ranking.xlsx",
    "05_integration/member_level_candidates.xlsx",
    "05_integration/candidate_shortlist.xlsx",
    "05_integration/candidate_shortlist.tsv",
    "05_integration/candidate_TF_evidence_provenance.tsv",
    "05_integration/integrated_evidence_matrix.xlsx",
    "05_integration/family_stability.tsv",
    "05_integration/member_stability.tsv",
    "05_integration/member_ranking_transition.tsv",
    "05_integration/stability_analysis.xlsx",
    "05_integration/ranking_transition.tsv",
    "05_integration/scenario_definitions.tsv",
    "05_integration/top_candidate_TFs.xlsx",
    "05_integration/evidence_robustness.tsv",
    "05_integration/TF_target_direct_evidence.tsv",
    # v2.7：系统发育分析（Module 7）的输入表，由 Module 5 维护
    "05_integration/top20_TF_per_SA_gene.tsv",
    "05_integration/top20_TF_per_SA_gene.xlsx",
    "06_report/qc_summary.xlsx",
    "06_report/run_log.tsv",
    "06_report/run_summary.tsv",
    "06_report/software_versions.tsv",
    "06_report/Rice_SA_TF_Final_Report.pdf",
    "06_report/Rice_SA_TF_Final_Report.docx",
    "06_report/Rice_SA_TF_Results.xlsx",
    # v2.6b：Module 7 系统发育（含 JTT / IQ-TREE ML 交叉验证与冗余对清单）
    "07_phylogeny/top3_family_trees.pdf",
    "07_phylogeny/top3_family_members.tsv",
    "07_phylogeny/tree_comparison.tsv",
    "07_phylogeny/redundant_pairs.tsv",
    "07_phylogeny/WRKY/members.tsv",
    "07_phylogeny/WRKY/tree.nwk",
    "07_phylogeny/WRKY/tree_jtt.nwk",
    "07_phylogeny/WRKY/tree_ml.nwk",
    "07_phylogeny/WRKY/tree_fulllen.nwk",
    "07_phylogeny/WRKY/tree_clades.tsv",
    "07_phylogeny/WRKY/tree_clades_jtt.tsv",
    "07_phylogeny/WRKY/tree_clades_ml.tsv",
    "07_phylogeny/AP2ERF/members.tsv",
    "07_phylogeny/AP2ERF/tree.nwk",
    "07_phylogeny/AP2ERF/tree_jtt.nwk",
    "07_phylogeny/AP2ERF/tree_ml.nwk",
    "07_phylogeny/AP2ERF/tree_fulllen.nwk",
    "07_phylogeny/AP2ERF/tree_clades.tsv",
    "07_phylogeny/AP2ERF/tree_clades_jtt.tsv",
    "07_phylogeny/AP2ERF/tree_clades_ml.tsv",
    "07_phylogeny/bZIP/members.tsv",
    "07_phylogeny/bZIP/tree.nwk",
    "07_phylogeny/bZIP/tree_jtt.nwk",
    "07_phylogeny/bZIP/tree_ml.nwk",
    "07_phylogeny/bZIP/tree_fulllen.nwk",
    "07_phylogeny/bZIP/tree_clades.tsv",
    "07_phylogeny/bZIP/tree_clades_jtt.tsv",
    "07_phylogeny/bZIP/tree_clades_ml.tsv",
    # v3.0：同源分析（Module 8）输出，为 Phase A 候选载体设计的直接输入
    "08_homology/candidate_homology_summary.tsv",
    "08_homology/homologs_per_TF.tsv",
    "08_homology/candidate_pairwise.tsv",
    "09_crispr/candidate_summary.tsv",
    "09_crispr/guides_selected.tsv",
    "09_crispr/guides_all_scored.tsv.gz",
    "09_crispr/off_targets_selected.tsv.gz",
    "09_crispr/primers_order.tsv",
    "09_crispr/build_plan.tsv",
    "09_crispr/amplicon_primers.tsv",
]


def _md5(path: Path) -> str:
    from modules.common.provenance import file_md5

    return file_md5(path) if path.exists() else "MISSING"


def snapshot(cfg: dict, tag: str, logger=None) -> Path:
    root = cfgmod.root(cfg)
    out = root / "results" / "baseline" / tag
    out.mkdir(parents=True, exist_ok=True)

    config_path = Path(cfg["_config_path"])
    shutil.copy2(config_path, out / "config.yaml")

    rows = []
    for key, value in cfg.get("databases", {}).items():
        if not isinstance(value, dict):
            continue
        for field, filename in value.items():
            if not isinstance(filename, str) or field in {"base_url", "release", "version"}:
                continue
            folder = {"msu": "annotation", "ensembl": "annotation",
                      "rapdb": "annotation", "jaspar": "motif"}.get(key, "annotation")
            if field == "genome":
                folder = "genome"
            path = cfgmod.db_dir(cfg, folder) / filename
            rows.append({"type": "database", "group": key, "file": filename,
                         "path": str(path.relative_to(root)).replace("\\", "/"),
                         "md5": _md5(path), "exists": path.exists()})
    for relative in KEY_OUTPUTS:
        path = root / "results" / relative
        rows.append({"type": "output", "group": relative.split("/")[0],
                     "file": relative, "path": f"results/{relative}",
                     "md5": _md5(path), "exists": path.exists()})

    manifest = pd.DataFrame(rows)
    tables.write_tsv(manifest, out / "manifest.tsv")

    # 快照写入后立即回读校验：只证明“写入完整”，交付时点是否一致要用 verify()
    verification = manifest.copy()
    verification["actual_md5"] = [
        _md5(root / row["path"]) if (root / row["path"]).exists() else "MISSING"
        for _, row in verification.iterrows()
    ]
    verification["match_at_snapshot"] = (
        (verification["md5"] != "MISSING")
        & (verification["md5"] == verification["actual_md5"])
    )
    tables.write_tsv(verification, out / "verification.tsv" )
    from modules.common.provenance import software_versions

    tables.write_tsv(
        pd.DataFrame([{"item": k, "value": v} for k, v in software_versions().items()]),
        out / "software_versions.tsv",
    )
    summary_path = root / "results" / "06_report" / "run_summary.tsv"
    finished = ""
    if summary_path.exists():
        summary = pd.read_csv(summary_path, sep="\t", encoding="utf-8-sig", dtype=str)
        hit = summary[summary["item"] == "finished_at"]
        finished = str(hit.iloc[0]["value"]) if not hit.empty else ""
    config_ref = str(config_path.resolve().relative_to(root.resolve())).replace("\\", "/") \
        if config_path.resolve().is_relative_to(root.resolve()) else "config/config.yaml"
    tables.write_tsv(
        pd.DataFrame([{"item": "tag", "value": tag},
                      {"item": "created_at", "value": datetime.now().isoformat(timespec="seconds")},
                      {"item": "pipeline_finished_at", "value": finished},
                      {"item": "config", "value": config_ref}]),
        out / "snapshot_info.tsv",
    )
    if logger:
        logger.info("baseline 快照已保存：%s（%d 个文件）", out, len(rows))
    return out


def verify(cfg: dict, tag: str, logger=None) -> pd.DataFrame:
    """按 manifest 复核“当前文件”的 MD5，用于交付时点校验。

    与 snapshot() 内的即时回读不同：这里读取的是落盘 manifest，
    重新哈希当前文件，因此能发现“快照之后又被重跑覆盖”的文件。
    """
    root = cfgmod.root(cfg)
    out = root / "results" / "baseline" / tag
    manifest_path = out / "manifest.tsv"
    if not manifest_path.exists():
        raise FileNotFoundError(f"未找到快照 manifest：{manifest_path}")
    manifest = pd.read_csv(manifest_path, sep="\t", encoding="utf-8-sig")
    rows = []
    for _, row in manifest.iterrows():
        path = root / row["path"]
        actual = _md5(path)
        rows.append({
            "type": row["type"], "group": row["group"], "file": row["file"],
            "path": row["path"], "recorded_md5": row["md5"], "current_md5": actual,
            "match": (row["md5"] != "MISSING") and (actual == row["md5"]),
            "checked_at": datetime.now().isoformat(timespec="seconds"),
        })
    table = pd.DataFrame(rows)
    tables.write_tsv(table, out / "verification_current.tsv")
    matched = int(table["match"].sum())
    if logger:
        logger.info("baseline 校验 %s：%d/%d 一致", tag, matched, len(table))
        if matched != len(table):
            logger.warning("以下文件与快照不一致：%s",
                           ", ".join(table.loc[~table["match"], "file"].tolist()))
    return table
