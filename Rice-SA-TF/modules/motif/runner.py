"""Module 3：顺式元件注释、motif 扫描、TF 映射与 TF-target 矩阵。"""
from __future__ import annotations

from datetime import datetime

import pandas as pd

from modules.common import config as cfgmod
from modules.common import tables
from modules.motif import (cis_elements, databases, family_supplement, pwm, scan,
                           tf_hierarchy, tf_mapping)


def _load_promoters(path, upstream: int) -> dict[str, str]:
    sequences = tables.read_fasta(path)
    return {
        key.replace(f"_up{upstream}", ""): seq
        for key, seq in sequences.items()
    }


def run(cfg: dict, logger, runlog) -> dict:
    out = cfgmod.result_dir(cfg, "motif")
    prom_dir = cfgmod.result_dir(cfg, "promoter")
    db = cfgmod.db_dir(cfg, "motif")
    motif_cfg = cfg["motif"]
    macro = cfg["databases"]["jaspar"]

    target_ids = pd.read_csv(cfgmod.result_dir(cfg, "gene") / "promoter_inputs.tsv",
                             sep="\t", encoding="utf-8-sig")["gene_id"].tolist()

    # --- 3.1 顺式元件 ---
    elements = cis_elements.load_elements(db / "cis_elements.tsv")
    primary_len = int(cfg["promoter"]["primary_length"])
    primary = _load_promoters(prom_dir / f"promoter_{primary_len}bp.fa", primary_len)
    cis_hits, cis_counts, cis_summary = cis_elements.scan(elements, primary)
    tables.write_xlsx(
        {"hits": cis_hits, "count_matrix": cis_counts, "summary": cis_summary},
        out / "cis_element_results.xlsx",
        notes={"元件表": "database/motif/cis_elements.tsv",
               "距离定义": "distance_to_tss 为负表示 TSS 上游",
               "生成时间": datetime.now().isoformat(timespec="seconds")},
    )
    logger.info("顺式元件扫描完成：%d 个元件，%d 个命中位点", len(elements), len(cis_hits))

    # --- 3.2 PWM 扫描 ---
    motifs = pwm.parse_meme(db / macro["meme"])
    meta = databases.load_jaspar_meta(db / macro["meme"], db / macro["meta"], logger)
    mapping_summary = meta["mapping_status"].value_counts().rename_axis("mapping_status").reset_index(name="n_motifs")
    mapping_summary["pct"] = (mapping_summary["n_motifs"] / max(len(meta), 1) * 100).round(2)
    tables.write_tsv(mapping_summary, out / "motif_mapping_summary.tsv")
    unassigned = meta[meta["tf_family"].fillna("") == ""].copy()
    tables.write_tsv(
        unassigned[["motif_id", "motif_name", "jaspar_family", "jaspar_class",
                    "mapping_status", "mapping_source", "species"]],
        out / "motif_mapping_unassigned.tsv",
    )
    logger.info("JASPAR 家族映射：%d/%d 个 motif 进入目标家族；未映射 %d 条（见 motif_mapping_unassigned.tsv）",
                int((meta["tf_family"].fillna("") != "").sum()), len(meta), len(unassigned))
    background = pwm.sequence_background(list(primary.values()), cfg["motif"].get("pseudocount", 1.0))
    logger.info("背景碱基频率 A=%.3f C=%.3f G=%.3f T=%.3f",
                background[0], background[1], background[2], background[3])

    hits, best = scan.scan(
        primary, motifs, background,
        pvalue_threshold=float(motif_cfg["pvalue_threshold"]),
        fdr_threshold=float(motif_cfg["fdr_threshold"]),
        both_strands=bool(motif_cfg["scan_both_strands"]),
        hit_pvalue=1e-3,
        logger=logger,
        n_workers=int(motif_cfg.get("n_workers", 0)) or None,
    )
    if hits.empty:
        logger.warning("PWM 扫描未获得任何命中，后续候选为空")
        hits = pd.DataFrame(columns=["motif_id", "gene_id", "pvalue", "qvalue", "pass_threshold"])

    passing = hits[hits["pass_threshold"]] if not hits.empty else hits
    used_motifs = set(passing["motif_id"].unique())
    signal = tf_mapping.motif_signal_table(best, meta, used_motifs)

    # --- 3.4 候选与矩阵 ---
    evidence = tf_mapping.family_target_evidence(
        signal, float(motif_cfg["pvalue_threshold"]), float(motif_cfg["fdr_threshold"])
    )

    # --- 3.5 重叠掩蔽版本的对照 ---
    members_path = cfgmod.db_dir(cfg, "TF") / "rice_TF_families.tsv"
    if not members_path.exists():
        members = databases.build_family_members_from_domains(
            cfgmod.db_dir(cfg, "annotation") / cfg["databases"]["msu"]["interpro"],
            cfgmod.db_dir(cfg, "annotation") / cfg["databases"]["msu"]["pfam"],
            members_path,
        )
        logger.info("构建水稻 TF 家族成员表：%d 条", len(members))
    else:
        members = pd.read_csv(members_path, sep="\t", dtype=str,
                              encoding="utf-8-sig").fillna("")
    members = family_supplement.ensure(cfg, members, members_path, logger)
    members = tf_hierarchy.write_tables(members, cfgmod.db_dir(cfg, "TF"), logger)
    known_families = set(members["tf_family"].astype(str)) | set(evidence["tf_family"].astype(str))

    region_comparison = _region_comparison(
        cfg, prom_dir, primary_len, primary, motifs, background, elements,
        evidence, cis_counts, motif_cfg, known_families, logger,
    )
    scenario_evidence = _scenario_evidence(
        cfg, prom_dir, motifs, background, elements, meta, motif_cfg,
        known_families, target_ids, logger,
    )
    background_table, background_family = _background_test(
        cfg, primary, motifs, meta, background, elements,
        cfgmod.result_dir(cfg, "gene", create=False) / "promoter_inputs.tsv",
        motif_cfg, logger, known_families,
    )

    families = sorted(evidence["tf_family"].unique()) if not evidence.empty else []
    counts_matrix, binary_matrix = tf_mapping.build_matrices(evidence, families, target_ids)
    member_table = tf_mapping.expand_members(evidence, members)
    stats = tf_mapping.family_statistics(evidence, members, target_ids)

    tables.write_tsv(hits, out / "FIMO_results.tsv")
    tables.write_tsv(evidence, out / "family_target_evidence.tsv")
    tables.write_tsv(background_table, out / "background_enrichment.tsv")
    tables.write_tsv(background_family, out / "background_enrichment_family.tsv")
    tables.write_tsv(scenario_evidence, out / "scenario_family_evidence.tsv")
    tables.write_xlsx(
        {
            "motif_annotation": meta.merge(
                best.groupby("motif_id").agg(
                    n_targets=("gene_id", "nunique"), best_pvalue=("best_pvalue", "min")
                ).reset_index(), on="motif_id", how="left"
            ),
            "motif_signal": signal,
            "window_sensitivity": _window_sensitivity(
                cfg, prom_dir, motifs, background, signal, motif_cfg, logger
            ),
            "masked_region_comparison": region_comparison,
            "background_enrichment": background_table,
            "background_enrichment_family": background_family,
        },
        out / "motif_annotation.xlsx",
    )
    tables.write_xlsx(
        {
            "motif_to_family": meta[["motif_id", "motif_name", "jaspar_family", "tf_family",
                                     "mapping_status", "mapping_source",
                                     "jaspar_class", "species", "tax_group"]],
            "family_to_members": members,
        },
        out / "motif_TF_mapping.xlsx",
    )
    tables.write_xlsx(
        {"family_candidates": evidence, "member_candidates": member_table},
        out / "candidate_TF_list.xlsx",
        notes={"说明": "候选为家族级证据，成员级需结合表达数据收缩；不代表已验证结合"},
    )
    tables.write_xlsx(
        {"motif_hit_counts": counts_matrix, "relation_binary": binary_matrix},
        out / "TF_target_matrix.xlsx",
    )
    tables.write_xlsx({"family_statistics": stats}, out / "TF_family_statistics.xlsx")

    runlog.add("Module3", "motif_scan", "OK",
               f"motifs={len(motifs)}, 命中位点={len(hits)}, 达阈值={len(passing)}, 家族={len(families)}")
    logger.info("Module 3 完成：%d 个 motif 扫描，%d 个命中，%d 个达阈值，%d 个家族",
                len(motifs), len(hits), len(passing), len(families))
    return {"evidence": evidence, "members": member_table, "stats": stats,
            "matrix": counts_matrix, "hits": hits}


def _family_coverage(evidence: pd.DataFrame) -> pd.DataFrame:
    if evidence is None or evidence.empty:
        return pd.DataFrame(columns=["tf_family", "n_targets"])
    return (
        evidence.groupby("tf_family")
        .agg(n_targets=("gene_id", "nunique"))
        .reset_index()
    )


def _split_families(value: str, known: set[str]) -> list[str]:
    """与 Module 5 一致：整串是已知家族（如 AP2/ERF）时不拆分。"""
    text = str(value).strip()
    if not text:
        return []
    if text.lower() in {k.lower() for k in known}:
        return [text]
    return [part.strip() for part in text.replace("/", ";").split(";") if part.strip()]


def _family_cis_agg(cis_counts: pd.DataFrame, target_ids: list[str],
                    known_families: set[str], exclude_core: bool = True) -> pd.DataFrame:
    """把元件×基因计数矩阵聚合成家族级覆盖与命中总数。

    与 Module 5（evidence.load_cis_evidence）保持同一口径：
    - exclude_core=True 时排除 element_type == "core"（TATA/CAAT 等），
      否则 CAAT 会被当作 NF-Y 的靶标证据，导致情景排名与主排名不可比；
    - 覆盖度取家族全部元件命中基因的并集，命中数取家族内求和，
      不再对每个元件取 max（旧实现会丢掉同家族其他元件的贡献）。
    """
    columns = ["tf_family", "cis_n_targets", "cis_total_hits"]
    if cis_counts is None or cis_counts.empty:
        return pd.DataFrame(columns=columns)
    sample_cols = [c for c in cis_counts.columns if c in set(target_ids)]
    if not sample_cols:
        return pd.DataFrame(columns=columns)
    table = cis_counts
    if exclude_core and "element_type" in table.columns:
        table = table[table["element_type"].astype(str).str.lower() != "core"]
    if table.empty:
        return pd.DataFrame(columns=columns)

    acc: dict[str, dict] = {}
    for _, row in table.iterrows():
        families = set(_split_families(row.get("tf_family", ""), known_families))
        if not families:
            continue
        values = pd.to_numeric(row[sample_cols], errors="coerce").fillna(0)
        hit_genes = set(values.index[values > 0])
        hits = int(values.sum())
        for family in families:
            entry = acc.setdefault(family, {"genes": set(), "hits": 0})
            entry["genes"] |= hit_genes
            entry["hits"] += hits
    if not acc:
        return pd.DataFrame(columns=columns)
    return pd.DataFrame(
        [{"tf_family": family, "cis_n_targets": len(value["genes"]),
          "cis_total_hits": int(value["hits"])} for family, value in acc.items()]
    ).sort_values("tf_family").reset_index(drop=True)


def _scenario_evidence(cfg: dict, prom_dir, motifs, background_model, elements,
                       meta: pd.DataFrame, motif_cfg: dict, known_families: set[str],
                       target_ids: list[str], logger) -> pd.DataFrame:
    """导出不同启动子窗口/掩蔽版本下的家族级证据，供稳定性分析使用。"""
    specs = [("2000", 2000, ""), ("500", 500, ""), ("3000", 3000, ""),
             ("2000_masked", 2000, "_masked")]
    exclude_core = bool(motif_cfg.get("exclude_core_elements_from_evidence", True))
    frames = []
    for name, length, suffix in specs:
        path = prom_dir / f"promoter_{length}bp{suffix}.fa"
        if not path.exists():
            continue
        promoters = _load_promoters(path, length)
        hits, best = scan.scan(
            promoters, motifs, background_model,
            pvalue_threshold=float(motif_cfg["pvalue_threshold"]),
            fdr_threshold=float(motif_cfg["fdr_threshold"]),
            both_strands=bool(motif_cfg["scan_both_strands"]),
            hit_pvalue=1e-3, logger=None,
            n_workers=int(motif_cfg.get("n_workers", 0)) or None,
        )
        if hits.empty:
            pwm = pd.DataFrame(columns=["tf_family", "pwm_n_targets", "pwm_n_motifs",
                                        "pwm_best_pvalue"])
        else:
            passing = hits[hits["pass_threshold"]]
            signal = tf_mapping.motif_signal_table(best, meta, set(passing["motif_id"].unique()))
            ev = tf_mapping.family_target_evidence(
                signal, float(motif_cfg["pvalue_threshold"]), float(motif_cfg["fdr_threshold"]))
            pwm = (
                ev.groupby("tf_family")
                .agg(pwm_n_targets=("gene_id", "nunique"),
                     # motif_ids 是分号拼接串，必须拆开计数（与 Module 5 一致）
                     pwm_n_motifs=("motif_ids", lambda s: len({
                         m for value in s for m in str(value).split(";") if m.strip()
                     })),
                     pwm_best_pvalue=("best_pvalue", "min"))
                .reset_index()
            ) if not ev.empty else pd.DataFrame(
                columns=["tf_family", "pwm_n_targets", "pwm_n_motifs", "pwm_best_pvalue"])
        _, counts, _ = cis_elements.scan(elements, promoters)
        cis = _family_cis_agg(counts, target_ids, known_families, exclude_core=exclude_core)
        merged = pwm.merge(cis, on="tf_family", how="outer") if not cis.empty else pwm
        merged["scenario"] = name
        frames.append(merged)
    if not frames:
        return pd.DataFrame()
    out = pd.concat(frames, ignore_index=True)
    for column in ("pwm_n_targets", "pwm_n_motifs", "cis_n_targets", "cis_total_hits"):
        if column not in out.columns:
            out[column] = 0
        out[column] = out[column].fillna(0).astype(int)
    logger.info("场景证据导出：%d 个场景 × %d 个家族", out["scenario"].nunique(),
                out["tf_family"].nunique())
    return out.sort_values(["scenario", "tf_family"]).reset_index(drop=True)


def _background_test(cfg: dict, primary: dict[str, str], motifs,
                     meta: pd.DataFrame, background_model, elements,
                     promoter_inputs_path, motif_cfg: dict, logger,
                     known_families: set[str] | None = None):
    """两层背景富集检验：GC 匹配随机基因组窗口 + GC 匹配非目标基因启动子。

    统计设计（v2）：对全部 motif 做密度置换检验，不再先按目标过筛 motif，
    消除选择偏倚；多重检验由 BH 在校正阶段处理。
    返回 (条目级表, 家族级表)。家族级 p 由家族层置换得到，
    不用条目级 p 的 Fisher 合并（同家族 motif 高度相关，Fisher 会反保守）。
    """
    from modules.motif import background as bg
    from modules.promoter import genome

    test_cfg = cfg.get("motif", {}).get("background_test", {})
    if not bool(test_cfg.get("enabled", True)):
        return pd.DataFrame(), pd.DataFrame()

    genes = pd.read_csv(promoter_inputs_path, sep="\t", encoding="utf-8-sig")
    chroms = sorted({str(c) for c in genes["chrom"]})
    reader = genome.load_genome(cfgmod.db_dir(cfg, "genome") / cfg["databases"]["msu"]["genome"])
    length = int(cfg["promoter"]["primary_length"])
    target_gc = bg._gc(primary)
    # A3 修复：不再只测 used_motifs，纳入全部 motif
    motif_subset = motifs
    p_thr = float(motif_cfg["pvalue_threshold"])
    q_thr = float(motif_cfg["fdr_threshold"])
    both = bool(motif_cfg["scan_both_strands"])
    n_workers = int(motif_cfg.get("n_workers", 0)) or None
    n_perm = int(test_cfg.get("n_permutations", 10000))

    items, families = [], []

    def _collect(layer: str, background: dict[str, str], seed: int) -> None:
        if len(background) < 100:
            return
        logger.info("背景层（%s）：%d 条，GC=%.3f", layer, len(background), bg._gc(background))
        cis_item, cis_family = bg.cis_enrichment(
            elements, primary, background, layer, n_perm=n_perm, seed=seed,
            known_families=known_families)
        pwm_item, pwm_family = bg.pwm_enrichment(
            motif_subset, meta, primary, background, background_model,
            p_thr, q_thr, both, logger, layer,
            n_perm=n_perm, n_workers=n_workers, known_families=known_families)
        items.extend([t for t in (cis_item, pwm_item) if t is not None and not t.empty])
        families.extend([t for t in (cis_family, pwm_family) if t is not None and not t.empty])

    n_random = int(test_cfg.get("n_promoters", 10000))
    random_bg = bg.sample_background(reader, chroms, length, n_random, target_gc,
                                     tolerance=float(test_cfg.get("gc_tolerance", 0.03)),
                                     seed=int(test_cfg.get("seed", 20260101)))
    _collect("genomic", random_bg, int(test_cfg.get("seed", 20260101)))

    n_prom = int(test_cfg.get("n_promoter_genes", 2000))
    loci = genome.load_all_loci(cfgmod.db_dir(cfg, "annotation") / cfg["databases"]["msu"]["locus_info"])
    promoter_bg = bg.sample_promoter_background(
        reader, loci, set(genes["gene_id"]), length, n_prom, target_gc,
        tolerance=float(test_cfg.get("gc_tolerance", 0.03)),
        seed=int(test_cfg.get("seed", 20260102)),
    )
    _collect("promoter", promoter_bg, int(test_cfg.get("seed", 20260102)))

    if not items:
        logger.warning("背景抽样不足，跳过富集检验")
        return pd.DataFrame(), pd.DataFrame()
    item_table = bg.add_fdr(pd.concat(items, ignore_index=True), q_thr)
    family_table = bg.add_fdr(pd.concat(families, ignore_index=True), q_thr)
    return item_table, family_table


def _region_comparison(cfg: dict, prom_dir, primary_len: int, primary: dict, motifs,
                       background, elements, evidence: pd.DataFrame, cis_counts: pd.DataFrame,
                       motif_cfg: dict, known_families: set[str], logger) -> pd.DataFrame:
    """原始窗口 vs 掩蔽邻近基因体后的窗口：家族级证据覆盖对照。"""
    masked_path = prom_dir / f"promoter_{primary_len}bp_masked.fa"
    if not masked_path.exists():
        logger.warning("未找到掩蔽版本启动子，跳过重叠区对照")
        return pd.DataFrame()
    masked = _load_promoters(masked_path, primary_len)

    hits_m, best_m = scan.scan(
        masked, motifs, background,
        pvalue_threshold=float(motif_cfg["pvalue_threshold"]),
        fdr_threshold=float(motif_cfg["fdr_threshold"]),
        both_strands=bool(motif_cfg["scan_both_strands"]),
        hit_pvalue=1e-3,
        logger=None,
        n_workers=int(motif_cfg.get("n_workers", 0)) or None,
    )
    if hits_m.empty:
        evidence_m = pd.DataFrame(columns=["tf_family", "gene_id"])
    else:
        meta = databases.load_jaspar_meta(
            cfgmod.db_dir(cfg, "motif") / cfg["databases"]["jaspar"]["meme"],
            cfgmod.db_dir(cfg, "motif") / cfg["databases"]["jaspar"]["meta"],
            logger,
        )
        used = set(hits_m[hits_m["pass_threshold"]]["motif_id"].unique())
        signal_m = tf_mapping.motif_signal_table(best_m, meta, used)
        evidence_m = tf_mapping.family_target_evidence(
            signal_m, float(motif_cfg["pvalue_threshold"]), float(motif_cfg["fdr_threshold"])
        )

    _, cis_counts_m, _ = cis_elements.scan(elements, masked)
    pwm_base = _family_coverage(evidence).rename(columns={"n_targets": "pwm_targets_base"})
    pwm_mask = _family_coverage(evidence_m).rename(columns={"n_targets": "pwm_targets_masked"})

    def _cis_cov(counts: pd.DataFrame, label: str) -> pd.DataFrame:
        if counts is None or counts.empty or "tf_family" not in counts.columns:
            return pd.DataFrame(columns=["tf_family", label])
        sample_cols = [c for c in counts.columns if c.startswith("LOC_Os")]
        rows = []
        for _, row in counts.iterrows():
            families = set(_split_families(row.get("tf_family", ""), known_families))
            values = pd.to_numeric(row[sample_cols], errors="coerce").fillna(0) if sample_cols else []
            n = int((values > 0).sum()) if sample_cols else 0
            for family in families:
                rows.append({"tf_family": family, label: n})
        if not rows:
            return pd.DataFrame(columns=["tf_family", label])
        return pd.DataFrame(rows).groupby("tf_family", as_index=False)[label].max()

    cis_base = _cis_cov(cis_counts, "cis_targets_base")
    cis_mask = _cis_cov(cis_counts_m, "cis_targets_masked")

    merged = pwm_base.merge(pwm_mask, on="tf_family", how="outer") \
        .merge(cis_base, on="tf_family", how="outer") \
        .merge(cis_mask, on="tf_family", how="outer")
    for col in ("pwm_targets_base", "pwm_targets_masked",
                "cis_targets_base", "cis_targets_masked"):
        merged[col] = merged[col].fillna(0).astype(int)
    merged["pwm_delta"] = merged["pwm_targets_masked"] - merged["pwm_targets_base"]
    merged["cis_delta"] = merged["cis_targets_masked"] - merged["cis_targets_base"]
    merged["changed"] = (merged["pwm_delta"] != 0) | (merged["cis_delta"] != 0)
    return merged.sort_values(["changed", "tf_family"], ascending=[False, True])


def _window_sensitivity(cfg: dict, prom_dir, motifs, background, signal: pd.DataFrame,
                        motif_cfg: dict, logger) -> pd.DataFrame:
    """同一 motif 在 500/2000/3000 bp 窗口下的最佳 p 值，用于判断窗口敏感性。"""
    if signal.empty:
        return pd.DataFrame()
    rows = []
    lengths = [int(x) for x in cfg["promoter"]["upstream_lengths"]]
    best_by_window: dict[int, pd.DataFrame] = {}
    for length in lengths:
        promoters = _load_promoters(prom_dir / f"promoter_{length}bp.fa", length)
        _, best = scan.scan(
            promoters, motifs, background,
            pvalue_threshold=float(motif_cfg["pvalue_threshold"]),
            fdr_threshold=float(motif_cfg["fdr_threshold"]),
            both_strands=bool(motif_cfg["scan_both_strands"]),
            hit_pvalue=None,
            logger=None,
            n_workers=int(motif_cfg.get("n_workers", 0)) or None,
        )
        best_by_window[length] = best
        logger.info("  窗口敏感性扫描完成: %d bp", length)

    key_pairs = signal[["motif_id", "gene_id", "tf_family"]].drop_duplicates()
    for _, pair in key_pairs.iterrows():
        row = {"motif_id": pair["motif_id"], "gene_id": pair["gene_id"], "tf_family": pair["tf_family"]}
        for length in lengths:
            subset = best_by_window[length]
            matched = subset[(subset["motif_id"] == pair["motif_id"]) & (subset["gene_id"] == pair["gene_id"])]
            row[f"p_{length}"] = float(matched["best_pvalue"].iloc[0]) if not matched.empty else None
        threshold = float(motif_cfg["pvalue_threshold"])
        hits = [row.get(f"p_{length}") is not None and row[f"p_{length}"] <= threshold for length in lengths]
        row["window_sensitive"] = len(set(hits)) > 1
        rows.append(row)
    return pd.DataFrame(rows)
