"""模块级质量控制汇总。"""
from __future__ import annotations

from pathlib import Path

import pandas as pd


def _row(module: str, item: str, expected: str, actual, status: str, note: str = "") -> dict:
    return {"module": module, "check": item, "expected": expected,
            "actual": actual, "status": status, "note": note}


def collect(cfg: dict, paths: dict[str, Path], targets_n: int) -> pd.DataFrame:
    rows: list[dict] = []

    # --- Module 1 基因信息 ---
    gene_path = paths["gene"] / "gene_evidence_report.xlsx"
    if gene_path.exists():
        ev = pd.read_excel(gene_path, sheet_name="evidence_report")
        ok = int((ev["status"] == "OK").sum())
        rows.append(_row("Module1", "目标基因注释匹配", f"{targets_n}/{targets_n}",
                         f"{ok}/{targets_n}", "OK" if ok == targets_n else "FAIL",
                         "未匹配基因需人工核查"))
        if "coordinate_consistent" in ev.columns:
            flags = ev["coordinate_consistent"].astype(str).str.lower()
            high = int((flags == "high").sum())
            partial = int((flags == "partial").sum())
            rows.append(_row("Module1", "Ensembl 坐标交叉验证", "全部一致",
                             f"{high} 高度一致，{partial} 部分一致",
                             "OK" if high == ok else "WARN",
                             "部分一致多源于 RAP-DB/MSU 注释版本差异，需人工核查边界"))
    else:
        rows.append(_row("Module1", "基因信息输出", "存在", "缺失", "FAIL"))

    rap_path = paths["gene"] / "rapdb_cross_validation.tsv"
    if rap_path.exists():
        rap = pd.read_csv(rap_path, sep="\t", encoding="utf-8-sig")
        mapped = int((rap["rapdb_locus_id"].fillna("").astype(str).str.len() > 0).sum())
        rows.append(_row("Module1", "RAP-DB 位点映射", f"{targets_n}/{targets_n}",
                         f"{mapped}/{targets_n}", "OK" if mapped == targets_n else "FAIL",
                         "LOC_Os 与 Os 位点映射来自 RAP-MSU"))
        state = rap["tss_consistent"].astype(str)
        counts = {k: int((state == k).sum()) for k in
                  ("identical", "small_shift", "moderate_shift", "discordant", "missing")}
        detail = "，".join(f"{k} {v}" for k, v in counts.items() if v)
        flagged = rap[state.isin(["discordant", "moderate_shift", "missing"])]
        rows.append(_row("Module1", "RAP-DB TSS 交叉验证", "无显著冲突",
                         f"{detail}" + (f"；已核实: {','.join(flagged['gene_id'])}" if len(flagged) else ""),
                         "OK" if flagged.empty else "WARN",
                         "RAP 代表转录本与 MSU 5' 端比对；差异已在报告 2.3 节逐条核实"))

    # --- Module 2 参考基因组与启动子 ---
    prom_info = paths["promoter"] / "promoter_information.xlsx"
    if prom_info.exists():
        bounds = pd.read_excel(prom_info, sheet_name="gene_bound_check")
        failed = int((bounds["status"] == "FAIL").sum()) if "status" in bounds else -1
        rows.append(_row("Module2", "基因坐标未越界", "0 个越界", f"{failed} 个越界",
                         "OK" if failed == 0 else "FAIL"))
        contigs = pd.read_excel(prom_info, sheet_name="genome_contigs")
        rows.append(_row("Module2", "参考基因组 contig", ">=12 条染色体",
                         f"{len(contigs)} 条", "OK" if len(contigs) >= 12 else "WARN",
                         "FASTA 与 GFF3 均来自 MSU7/IRGSP-1.0"))
    else:
        rows.append(_row("Module2", "启动子信息输出", "存在", "缺失", "FAIL"))

    qc_path = paths["promoter"] / "promoter_quality_control.xlsx"
    if qc_path.exists():
        qc = pd.read_excel(qc_path, sheet_name="quality_control")
        n_fail = int((qc["status"] == "FAIL").sum())
        n_warn = int((qc["status"] == "WARN").sum())
        rows.append(_row("Module2", "启动子提取完整性", "全部成功",
                         f"{len(qc)} 条，FAIL {n_fail}，WARN {n_warn}",
                         "OK" if n_fail == 0 else "FAIL"))
        if "obtained_length" in qc.columns:
            main = qc[qc["upstream_bp"] == int(cfg["promoter"]["primary_length"])]
            rows.append(_row("Module2", f"主窗口 {cfg['promoter']['primary_length']} bp 长度",
                             ">= 95% 目标长度",
                             f"最短 {int(main['obtained_length'].min())} bp",
                             "OK" if main["obtained_length"].min() >= 0.95 * int(cfg["promoter"]["primary_length"])
                             else "WARN"))
        if "n_fraction" in qc.columns:
            rows.append(_row("Module2", "N 碱基比例", "< 20%",
                             f"最大 {qc['n_fraction'].max():.3f}",
                             "OK" if qc["n_fraction"].max() < 0.2 else "WARN"))
        if "overlapping_gene" in qc.columns:
            main = qc[qc["upstream_bp"] == int(cfg["promoter"]["primary_length"])]
            names = main["overlapping_gene"].dropna().astype(str)
            overlapped = sorted(set(names[names.str.len() > 0]))
            rows.append(_row("Module2", "启动子与邻近基因重叠", "0 个",
                             f"{len(overlapped)} 个（主窗口：{';'.join(overlapped) or '无'}）",
                             "WARN" if overlapped else "OK",
                             "重叠会引入其它基因的调控元件，解释时需注意"))
    else:
        rows.append(_row("Module2", "启动子 QC 输出", "存在", "缺失", "FAIL"))

    # --- Module 3 motif ---
    fimo = paths["motif"] / "FIMO_results.tsv"
    if fimo.exists():
        hits = pd.read_csv(fimo, sep="\t", encoding="utf-8-sig")
        passing = int(hits["pass_threshold"].sum()) if "pass_threshold" in hits else 0
        rows.append(_row("Module3", "PWM 位点级命中", "> 0",
                         f"{passing} 个位点达阈值（非家族条目数）",
                         "OK" if passing > 0 else "FAIL"))
        covered = int(hits.loc[hits.get("pass_threshold", False) == True, "gene_id"].nunique()) \
            if "pass_threshold" in hits else 0
        rows.append(_row("Module3", "PWM 覆盖目标基因", ">= 1", f"{covered}/{targets_n}",
                         "OK" if covered > 0 else "WARN"))
    else:
        rows.append(_row("Module3", "FIMO 结果", "存在", "缺失", "FAIL"))

    map_path = paths["motif"] / "motif_mapping_summary.tsv"
    if map_path.exists():
        summary = pd.read_csv(map_path, sep="\t", encoding="utf-8-sig")
        mapped = int(summary.loc[summary["mapping_status"].isin(
            ["jaspar_family", "jaspar_class"]), "n_motifs"].sum())
        total = int(summary["n_motifs"].sum())
        outside = int(summary.loc[summary["mapping_status"] == "outside_scope", "n_motifs"].sum())
        rows.append(_row("Module3", "motif 家族映射覆盖率", ">= 85%",
                         f"{mapped}/{total}（{mapped / max(total, 1):.1%}）；"
                         f"目标家族外 {outside} 条",
                         "OK" if mapped / max(total, 1) >= 0.85 else "WARN",
                         "JASPAR 中不属于本项目目标家族的条目单列为 outside_scope；"
                         "元数据缺失与无法判定条目逐条记录在 motif_mapping_unassigned.tsv"))

    ev_path = paths["motif"] / "family_target_evidence.tsv"
    if ev_path.exists() and ev_path.stat().st_size > 0:
        ev = pd.read_csv(ev_path, sep="\t", encoding="utf-8-sig")
        rows.append(_row("Module3", "motif 阳性 TF 家族", "> 0", f"{ev['tf_family'].nunique()} 个家族",
                         "OK" if not ev.empty else "FAIL",
                         "仅统计有 motif 证据的家族；候选池另含无 motif 证据家族"))
    else:
        rows.append(_row("Module3", "家族级证据", "存在", "缺失", "FAIL"))

    bg_path = paths["motif"] / "background_enrichment.tsv"
    if bg_path.exists():
        bg = pd.read_csv(bg_path, sep="\t", encoding="utf-8-sig")
        if not bg.empty:
            n_sig = int((pd.to_numeric(bg["fdr"], errors="coerce") <= 0.05).sum())
            dof = bg[bg["item"].astype(str).str.upper() == "DOFCORE"]
            dof_note = ""
            if not dof.empty:
                dof_row = dof.iloc[0]
                if "background_rate" in dof_row.index and pd.notna(dof_row.get("background_rate")):
                    dof_note = f"；DOFCORE 背景出现率 {dof_row['background_rate']:.0%}"
                elif "background_mean_density" in dof_row.index:
                    dof_note = f"；DOFCORE 背景密度 {dof_row['background_mean_density']:.2f}/kb"
            rows.append(_row("Module3", "motif 背景富集检验", ">= 1 项显著",
                             f"{n_sig}/{len(bg)} 项通过 FDR{dof_note}",
                             "OK" if n_sig > 0 else "WARN",
                             "与 GC 匹配的随机启动子比较；全阴性说明 motif 证据特异性不足，需实验验证"))
    else:
        rows.append(_row("Module3", "motif 背景富集检验", "存在", "缺失", "WARN"))

    fam_bg_path = paths["motif"] / "background_enrichment_family.tsv"
    if fam_bg_path.exists():
        fam_bg = pd.read_csv(fam_bg_path, sep="\t", encoding="utf-8-sig")
        if not fam_bg.empty:
            n_fam_sig = int((pd.to_numeric(fam_bg["fdr"], errors="coerce") <= 0.05).sum())
            rows.append(_row("Module3", "家族层背景检验", "存在且口径可追溯",
                             f"{len(fam_bg)} 个家族×背景层；{n_fam_sig} 个通过 FDR",
                             "OK",
                             "家族层置换：同一组共享抽样索引下对家族内密度取平均，保留条目相关性；"
                             "与条目级结论的差异见报告 4.4/4.5"))
        else:
            rows.append(_row("Module3", "家族层背景检验", "非空", "空表", "WARN"))
    else:
        rows.append(_row("Module3", "家族层背景检验", "存在", "缺失", "WARN",
                         "未找到 background_enrichment_family.tsv，Module5 将回退到条目级 Simes 合并"))

    # --- Module 4 表达 ---
    expr_status = paths["expression"] / "expression_status.tsv"
    if expr_status.exists():
        status = pd.read_csv(expr_status, sep="\t", encoding="utf-8-sig")
        for _, row in status.iterrows():
            state = "SKIPPED" if row["status"] == "SKIPPED" else row["status"]
            rows.append(_row("Module4", row["feature"], "可用", row["status"], state, str(row["reason"])))
    else:
        rows.append(_row("Module4", "表达模块", "存在状态记录", "缺失", "FAIL"))

    de_path = paths["expression"] / "differential_expression.tsv"
    if de_path.exists():
        de_tbl = pd.read_csv(de_path, sep="\t", encoding="utf-8-sig")
        model = str(de_tbl["model"].iloc[0]) if "model" in de_tbl.columns and not de_tbl.empty else "unknown"
        units = int(de_tbl["n_analysis_units"].max()) if "n_analysis_units" in de_tbl.columns else 0
        rows.append(_row("Module4", "DE 主模型", "逐菌株随机效应 meta",
                         f"{model}；分析单位 {units} 个菌株",
                         "OK" if "strain" in model.lower() else "WARN",
                         "30 个处理样本共享 3 个 mock，不能按 30 个独立重复做检验"))

    corr_path = paths["expression"] / "TF_target_correlation.tsv"
    if corr_path.exists():
        corr = pd.read_csv(corr_path, sep="\t", encoding="utf-8-sig")
        n_eff = int(corr["n_eff"].max()) if "n_eff" in corr.columns and not corr.empty else 0
        n_samples = int(corr["n_samples"].max()) if "n_samples" in corr.columns and not corr.empty else 0
        rows.append(_row("Module4", "共表达有效自由度", "p 值按 n_eff 计算",
                         f"n_samples={n_samples}，n_eff={n_eff}",
                         "OK" if n_eff and n_eff < n_samples else "WARN",
                         "去处理组均值后样本不独立，p 值不能用原始样本数"))

    # --- Module 5 整合 ---
    rank_path = paths["integration"] / "candidate_TF_ranking.xlsx"
    if rank_path.exists():
        ranking = pd.read_excel(rank_path, sheet_name="candidate_ranking")
        weights = pd.read_excel(rank_path, sheet_name="weights")
        total = float(weights["weight"].sum())
        rows.append(_row("Module5", "权重合计", "1.00", f"{total:.2f}",
                         "OK" if abs(total - 1) < 1e-6 else "FAIL"))
        available = int((weights["available_this_run"] == "Y").sum())
        rows.append(_row("Module5", "可用证据维度", "4", f"{available}/4",
                         "WARN" if available < 4 else "OK",
                         "缺失维度不补 0，按覆盖度分层排序"))
        rows.append(_row("Module5", "候选家族排序", "> 0", f"{len(ranking)} 个",
                         "OK" if len(ranking) else "FAIL"))
        rows.append(_row("Module5", "Top1 证据覆盖度", "记录",
                         f"{ranking.iloc[0]['evidence_coverage']:.2f}",
                         "OK" if ranking.iloc[0]["evidence_coverage"] < 1 else "OK"))
        if "motif_score_raw" in ranking.columns:
            changed = int((pd.to_numeric(ranking["motif_score"], errors="coerce")
                           < pd.to_numeric(ranking["motif_score_raw"], errors="coerce")).sum())
            rows.append(_row("Module5", "motif 背景校正", "已应用",
                             f"{changed}/{len(ranking)} 个家族的 motif 分被下调",
                             "OK" if changed > 0 else "WARN",
                             "家族层置换 p（保留同家族条目相关性）+ 家族内最大 FE；"
                             "C = max(0, min(1, log2(FE))) × (1 - q)；原始分保留在 motif_score_raw"))
        member_path = paths["integration"] / "member_level_candidates.xlsx"
        if member_path.exists():
            try:
                mem = pd.read_excel(member_path, sheet_name="provisional_ranking")
                n_t1 = int((mem["provisional_tier"] == "Tier1-provisional").sum())
                full = int((pd.to_numeric(mem.get("n_dimensions_used", 0), errors="coerce") >= 3).sum()) \
                    if "n_dimensions_used" in mem.columns else len(mem)
                rows.append(_row("Module5", "成员级暂定候选", "> 0",
                                 f"{len(mem)} 个成员，Tier1-provisional {n_t1} 个；"
                                 f"三维齐全 {full} 个",
                                 "OK" if len(mem) else "WARN",
                                 "主分为共表达/病原/注释三维；结合等级仅作门控，不计入成员分"))
            except Exception:  # noqa: BLE001
                rows.append(_row("Module5", "成员级暂定候选", "可读", "读取失败", "WARN"))
        stab_path = paths["integration"] / "family_stability.tsv"
        if stab_path.exists():
            st = pd.read_csv(stab_path, sep="\t", encoding="utf-8-sig")
            if not st.empty:
                top = st.iloc[0]
                dof = st[st["tf_family"] == "Dof"]
                dof_text = (f"；Dof Top5 {dof.iloc[0]['top5_frequency']:.0%}"
                            if not dof.empty else "")
                rows.append(_row("Module5", "家族排名稳定性", "记录",
                                 f"{top['tf_family']} Top5 {top['top5_frequency']:.0%}，"
                                 f"均名 {top['mean_rank']:.1f}{dof_text}",
                                 "OK",
                                 f"{int(st['n_scenarios'].max())} 个情景；敏感性分析，非统计重复"))
    else:
        rows.append(_row("Module5", "证据整合输出", "存在", "缺失", "FAIL"))

    return pd.DataFrame(rows)
