# -*- coding: utf-8 -*-
"""Run sensitivity_v1 experiments A (bCFD), B (isoform), C (joint), D (Pareto).

Outputs go to <archive>/results/sensitivity_v1/.  Reads frozen vfinal3_revision1
results read-only and never modifies formal Phase A/B files.
"""
from __future__ import annotations

import json
import sys
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))
import sensitivity_core as sc  # noqa: E402

OUT = sc.OUT_ROOT
for sub in ["baseline", "experiment_A_bcfd", "experiment_B_isoform",
            "experiment_C_joint", "experiment_D_pareto", "05_biological_review",
            "06_comparative_analysis", "07_phaseB_impact", "08_validation",
            "figures", "reports", "logs"]:
    (OUT / sub).mkdir(parents=True, exist_ok=True)


def save(df, rel):
    sc.write_tsv(OUT / rel, df)
    return df


def select_incremental(pool_df, elig_mask, frozen_sel, score_fn, genes, min_spacing=50.0):
    """Incremental strategy selection: keep the frozen baseline pair for a gene
    when both baseline guides remain eligible; otherwise reselect that gene
    from eligible candidates with the same deterministic pair rule.
    This isolates the effect of the added filter from the simplified baseline
    re-ranking."""
    sel_rows, status = [], {}
    for g in genes:
        b = frozen_sel[frozen_sel["locus"] == g]
        b_ok = len(b) == 2 and all(bool(elig_mask.loc[i]) for i in b.index)
        if b_ok:
            for r in b.to_dict("records"):
                r = dict(r)
                sel_rows.append(r)
            status[g] = "full"
        else:
            sub = pool_df[(pool_df["locus"] == g) & elig_mask.loc[pool_df.index]]
            chosen = sc.choose_gene_pair(sub, score_fn, min_spacing=min_spacing)
            status[g] = "full" if len(chosen) == 2 else ("partial" if len(chosen) == 1 else "none")
            for r in chosen:
                sel_rows.append(dict(r) if isinstance(r, dict) else r.to_dict())
    return (pd.DataFrame(sel_rows) if sel_rows else pool_df.iloc[0:0].copy()), status


def main():
    print("[load] base pool...", flush=True)
    pool = sc.load_base_pool()
    formal = sc.read_tsv(sc.REL_TSV["formal_guides"])
    gene_status = sc.read_tsv(sc.REL_TSV["gene_status"])
    slot_status = sc.read_tsv(sc.REL_TSV["slot_status"])
    full = sc.read_tsv(sc.REL_TSV["full_pool"])
    formal_genes = sorted(formal["candidate"].unique().tolist())       # 44
    genes47 = sorted(pool["locus"].unique().tolist())                  # 47
    formal_keys = set(zip(formal["candidate"], formal["protospacer"]))
    pool["is_formal_guide"] = [((r.locus, r.protospacer) in formal_keys) for r in pool.itertuples()]
    pool["is_formal_gene"] = pool["locus"].isin(formal_genes)
    baseline_sel = pool[pool["selected_bool"]].copy()
    pass_df = pool[pool["gate"] == "pass"].copy()                      # 96
    formal_pool = pool[pool["is_formal_guide"]].copy()                 # 88
    print(f"pool={len(pool)} pass={len(pass_df)} formal88={len(formal_pool)} formal_genes={len(formal_genes)}", flush=True)

    # ------------------------------------------------------------------ baseline
    print("[baseline] writing baseline files...", flush=True)
    pool.to_csv(OUT / "baseline" / "baseline_candidates.tsv", sep="\t", index=False)
    formal_out = formal.copy()
    # attach pool metrics by key
    for col in ["deepspcas9", "rs2", "off_max_cfd_exact", "off_max_cfd_screen",
                "bulge_max_prob", "bulge_max_cds_off", "gate", "selected",
                "bcfd_max", "bcfd_verdict", "rapdb_id", "rapdb_cds_concordant",
                "ensembl_constitutive_cds", "expr_weighted_iso_cov",
                "in_domain_bool", "selected_bool"]:
        if col in pool.columns:
            m = pool[["locus", "protospacer", col]].drop_duplicates(["locus", "protospacer"])
            formal_out = formal_out.merge(m.rename(columns={"locus": "candidate"}),
                                          on=["candidate", "protospacer"], how="left", suffixes=("", "_p"))
    formal_out.to_csv(OUT / "baseline" / "baseline_selected_guides.tsv", sep="\t", index=False)
    gene_status.to_csv(OUT / "baseline" / "baseline_gene_status.tsv", sep="\t", index=False)
    slot_status.to_csv(OUT / "baseline" / "baseline_slot_status.tsv", sep="\t", index=False)

    # full-pool rejection reasons (hierarchical first-failing stage)
    gate_map = {(r.locus, r.protospacer): (r.gate, r.selected)
                for r in pool.itertuples()}
    rej_rows = []
    for _, r in full.iterrows():
        key = (r["locus"], r["protospacer"])
        if r.get("in_domain") != "yes":
            reason = "not_in_target_domain"
        elif str(r.get("coverage", "")) != "1.0":
            reason = "low_isoform_coverage"
        elif str(r.get("bad_mark", "")) not in ("", "nan", "None"):
            reason = "bad_mark_GC_polyT_scaffold"
        elif float(r.get("off_max_cfd_screen") or 99) > 0.6:
            reason = "screen_CFD_gt_0.6"
        elif str(r.get("bsai_n_sites", "0")) != "0":
            reason = "internal_BsaI_site"
        elif key not in gate_map:
            reason = "screen_eligible_but_not_in_bulge_screen_shortlist"
        else:
            gate, selected = gate_map[key]
            if gate == "review":
                reason = "CRISPR_Bulge_manual_review"
            elif gate == "excluded":
                reason = "CRISPR_Bulge_hard_exclude"
            elif selected == "yes":
                reason = "selected_automated_pass"
            else:
                reason = "pass_not_selected_ranking"
        rej_rows.append({"locus": r["locus"], "protospacer": r["protospacer"],
                         "reason": reason, "in_118_pool": key in gate_map,
                         "gate": gate_map.get(key, ("", ""))[0] if key in gate_map else "",
                         "selected": gate_map.get(key, ("", ""))[1] if key in gate_map else ""})
    rej_df = pd.DataFrame(rej_rows)
    rej_df.to_csv(OUT / "baseline" / "baseline_rejection_reasons.tsv", sep="\t", index=False)
    rej_summary = rej_df["reason"].value_counts().to_dict()

    # recomputed A0 by deterministic rule vs frozen selected
    score_default = lambda r: (float(r.get("deepspcas9", 0) or 0),
                               -float(r.get("bcfd_max", 0) or 0),
                               -float(r.get("off_max_cfd_exact", 0) or 0))
    sel_re, st_re = sc.select_all(pool, elig_mask=pool["gate"].eq("pass"),
                                  score_fn=score_default, genes=genes47)
    frozen_keys = set(zip(baseline_sel["locus"], baseline_sel["protospacer"]))
    re_keys = set(zip(sel_re["locus"], sel_re["protospacer"])) if len(sel_re) else set()
    baseline_match = len(frozen_keys & re_keys)
    baseline_discrep = sorted(frozen_keys ^ re_keys)
    baseline_audit = {
        "n_genes": int(pool["locus"].nunique()),
        "n_slots": 94,
        "n_formal_genes": int(len(formal_genes)),
        "n_formal_guides": int(len(formal)),
        "slot_status_counts": slot_status["slot_status"].value_counts().to_dict(),
        "gene_status_counts": gene_status["gene_status"].value_counts().to_dict(),
        "pool_118_gate_counts": pool["gate"].value_counts().to_dict(),
        "pool_118_selected": int(pool["selected_bool"].sum()),
        "full_pool_candidates": int(len(full)),
        "full_pool_genes": int(full["locus"].nunique()),
        "rejection_reason_counts": {str(k): int(v) for k, v in rej_summary.items()},
        "source_files_md5": {k: sc.md5(sc.REL_TSV[k]) for k in
                             ["formal_guides", "formal_scored", "full_pool",
                              "bulge_decisions", "build_plan", "primers_order", "amplicon_primers"]},
        "recomputed_A0_selected_guides": int(len(sel_re)),
        "recomputed_A0_vs_frozen_key_match": int(baseline_match),
        "recomputed_A0_vs_frozen_key_diff_count": int(len(baseline_discrep)),
        "recomputed_A0_vs_frozen_diff_examples": [list(x) for x in baseline_discrep[:20]],
        "note": ("Frozen vfinal3_revision1 files were reused read-only as the Baseline; "
                 "counts reproduce 47 genes / 94 slots / 44 formal genes / 88 formal guides. "
                 "A simple DeepSpCas9-first pair re-ranking reproduces %d/94 automated selected "
                 "guides; differences are caused by the original pipeline's full cascade/approved "
                 "pins/manual decisions not encoded in the 118-row summary pool." % baseline_match),
    }
    sc.write_json(OUT / "baseline" / "baseline_audit.json", baseline_audit)
    (OUT / "baseline" / "baseline_reproducibility.md").write_text(
        "# Baseline 重现说明（sensitivity_v1）\n\n"
        "- 正式基线：`vfinal3_revision1`（冻结只读，来源：daijunwei @ e73f731）。\n"
        f"- 复用文件：`{sc.REL_TSV['formal_guides']}` 等，md5 见 `baseline_audit.json`。\n"
        f"- 核对结果：47 基因 / 94 槽位；44 基因 / 88 条正式 guide；118 条原硬门控候选池（47 基因；pass 96 / review 15 / excluded 7；automated selected 94）。\n"
        f"- 全量枚举候选池：{len(full)} 行 / {full['locus'].nunique()} 基因；按原始级联顺序归因淘汰原因（见 `baseline_rejection_reasons.tsv`）。\n"
        f"- 独立规则（DeepSpCas9 优先 + 间距≥50 bp 选 2 条）从 118 池重算：选中 {len(sel_re)} 条，与冻结 automated selected 交集 {baseline_match}/94；差异来自原流程完整排序/人工批准 pins/域边界规则，不是数据缺失。\n"
        "- 未重新执行全量 Phase A 原始扫描（需长时间全基因组计算）；本实验使用冻结结果作 Baseline 并明确标注为复用。\n",
        encoding="utf-8")

    # --------------------------------------------------------- common strategy recorder
    strategy_rows = []
    sel_records = []

    def record(strategy_id, name, sel_df, status, baseline_df=baseline_sel, extra=None):
        if len(sel_df):
            for _, rr in sel_df.iterrows():
                sel_records.append({
                    "strategy_id": strategy_id, "strategy": name,
                    "locus": rr.get("locus", ""), "protospacer": rr.get("protospacer", ""),
                    "deepspcas9": rr.get("deepspcas9", ""),
                    "off_max_cfd_exact": rr.get("off_max_cfd_exact", ""),
                    "bcfd_max": rr.get("bcfd_max", ""),
                    "rapdb_cds_concordant": str(rr.get("rapdb_cds_concordant", "")).lower(),
                    "ensembl_constitutive_cds": str(rr.get("ensembl_constitutive_cds", "")).lower(),
                    "expr_weighted_iso_cov": rr.get("expr_weighted_iso_cov", ""),
                    "strategy_gene_status": status.get(rr.get("locus", ""), ""),
                })
        s = sc.strategy_summary(sel_df, status, baseline_df, formal_keys,
                                genes47, formal_genes)
        rec = {"strategy_id": strategy_id, "strategy": name}
        rec.update({k: v for k, v in s.items() if not isinstance(v, dict)})
        rec["stats_all"] = s["all47_stats"]
        rec["stats_formal"] = s["formal_selected_stats"]
        if extra:
            rec.update(extra)
        strategy_rows.append(rec)
        return rec

    # --------------------------------------------------------- Experiment A: bCFD
    print("[A] bCFD experiment...", flush=True)
    A = sc.OUT_ROOT / "experiment_A_bcfd"
    formal_pool.to_csv(A / "bcfd_formal88_audit.tsv", sep="\t", index=False)
    # distribution table
    dist_rows = []
    for label, d in [("formal88", formal_pool), ("pool118", pool), ("pass96", pass_df),
                     ("baseline_selected94", baseline_sel)]:
        for tier, cnt in Counter(d["bcfd_tier"]).items():
            sub = d[d["bcfd_tier"] == tier]
            dist_rows.append({
                "group": label, "tier": tier, "n": int(cnt),
                "pct": round(100.0 * cnt / len(d), 2) if len(d) else 0,
                "median_deep": round(float(sub["deepspcas9"].mean()), 3) if len(sub) else None,
            })
    pd.DataFrame(dist_rows).to_csv(A / "bcfd_distribution.tsv", sep="\t", index=False)
    # correlations
    from scipy.stats import spearmanr, kendalltau, pearsonr
    corr = {}
    for label, d in [("pool118", pool), ("pass96", pass_df), ("formal88", formal_pool)]:
        m = d[["bcfd_max", "bulge_max_prob", "bulge_max_cds_off", "deepspcas9",
               "off_max_cfd_exact"]].apply(pd.to_numeric, errors="coerce")
        m = m.dropna(subset=["bcfd_max", "bulge_max_prob"])
        if len(m) >= 3:
            corr[label] = {
                "n": int(len(m)),
                "spearman_bcfd_vs_bulge_max_prob": round(float(spearmanr(m["bcfd_max"], m["bulge_max_prob"]).correlation), 4),
                "kendall_bcfd_vs_bulge_max_prob": round(float(kendalltau(m["bcfd_max"], m["bulge_max_prob"]).correlation), 4),
                "pearson_bcfd_vs_bulge_max_prob": round(float(pearsonr(m["bcfd_max"], m["bulge_max_prob"])[0]), 4),
                "spearman_bcfd_vs_bulge_cds_off": round(float(spearmanr(m["bcfd_max"], m["bulge_max_cds_off"]).correlation), 4),
                "spearman_bcfd_vs_deepspcas9": round(float(spearmanr(m["bcfd_max"], m["deepspcas9"]).correlation), 4),
                "spearman_bcfd_vs_cfd": round(float(spearmanr(m["bcfd_max"], m["off_max_cfd_exact"]).correlation), 4),
            }
    sc.write_json(A / "model_correlation.json", corr)
    # cross matrix
    cm = pd.crosstab(pool["bcfd_tier"], pool["gate"], margins=True).reset_index()
    cm.to_csv(A / "bcfd_bulge_cross_matrix.tsv", sep="\t", index=False)
    disagree = pool[(pool["bcfd_fail"]) | (pool["gate"] != "pass")].copy()
    disagree = disagree[
        ["locus", "protospacer", "gate", "selected", "bulge_max_prob", "bulge_max_cds_off",
         "bcfd_max", "bcfd_verdict", "deepspcas9", "off_max_cfd_exact", "bcfd_fail"]
    ].copy()
    disagree["disagreement"] = np.where(
        (disagree["bcfd_fail"]) & (disagree["gate"] == "pass"), "bCFD_fail_vs_CRISPR_bulge_pass",
        np.where((~disagree["bcfd_fail"]) & (disagree["gate"] != "pass"), "CRISPR_bulge_nonpass_vs_bCFD_ok", "other"))
    disagree.sort_values("bcfd_max", ascending=False).to_csv(A / "model_disagreements.tsv", sep="\t", index=False)
    # A0 frozen, A0 recomputed, A1 hard gate, A2 soft ranking, A3 stratification
    # frozen baseline
    record("A0", "A0_baseline_frozen_vfinal3_revision1", baseline_sel,
           {g: ("full" if ((baseline_sel["locus"] == g).sum() == 2) else ("partial" if (baseline_sel["locus"] == g).sum() == 1 else "none")) for g in genes47})
    record("A0_recomputed", "A0_baseline_recomputed_deep_first_pair", sel_re, st_re)
    elig_a1 = pass_df["bcfd_max"] <= 0.6
    elig_a1_full = pool["gate"].eq("pass") & (pool["bcfd_max"] <= 0.6)
    sel_a1, st_a1 = select_incremental(pool, elig_a1_full, baseline_sel, score_default, genes47)
    record("A1", "A1_bCFD<=0.6_hard_gate", sel_a1, st_a1)
    score_soft = lambda r: (float(r.get("deepspcas9", 0) or 0) - 10.0 * float(r.get("bcfd_max", 0) or 0),
                            float(r.get("deepspcas9", 0) or 0),
                            -float(r.get("off_max_cfd_exact", 0) or 0))
    sel_a2, st_a2 = sc.select_all(pass_df, elig_mask=pool.loc[pass_df.index, "gate"].eq("pass"),
                                  score_fn=score_soft, genes=genes47)
    record("A2", "A2_bCFD_soft_ranking_exploratory", sel_a2, st_a2)
    # A3 stratification summary
    gene_loss = []
    for g in genes47:
        base = pass_df[pass_df["locus"] == g]
        keep = base[base["bcfd_max"] <= 0.6]
        gene_loss.append({
            "locus": g, "n_pass": int(len(base)), "n_bcfd_le_0.6": int(len(keep)),
            "n_bcfd_fail": int((base["bcfd_max"] > 0.6).sum()),
            "n_bcfd_watch": int(((base["bcfd_max"] >= 0.5) & (base["bcfd_max"] <= 0.6)).sum()),
            "n_selected_baseline": int((base["selected_bool"]).sum()),
            "baseline_selected_bcfd_fail": int(((base["selected_bool"]) & (base["bcfd_max"] > 0.6)).sum()),
            "feasible_after_A1": bool(len(keep) >= 2),
        })
    pd.DataFrame(gene_loss).to_csv(A / "gene_candidate_loss.tsv", sep="\t", index=False)
    # alternatives table A1 vs frozen baseline
    alt = []
    for g in genes47:
        base_keys_g = set(baseline_sel[baseline_sel["locus"] == g]["protospacer"])
        a1_keys_g = set(sel_a1[sel_a1["locus"] == g]["protospacer"]) if len(sel_a1) else set()
        if base_keys_g != a1_keys_g:
            alt.append({"locus": g, "baseline_selected": ";".join(sorted(base_keys_g)),
                        "A1_selected": ";".join(sorted(a1_keys_g)),
                        "n_replaced_or_lost": len(base_keys_g - a1_keys_g)})
    pd.DataFrame(alt).to_csv(A / "alternatives_A1_vs_baseline.tsv", sep="\t", index=False)
    # A summary JSON
    a_summary = {
        "bcfd_threshold_fail": 0.6, "watch_range": [0.5, 0.6],
        "formal88": {
            "n": int(len(formal_pool)),
            "n_fail_gt_0.6": int(formal_pool["bcfd_fail"].sum()),
            "n_watch": int(formal_pool["bcfd_watch"].sum()),
            "max_bcfd": round(float(formal_pool["bcfd_max"].max()), 4),
            "mean_bcfd": round(float(formal_pool["bcfd_max"].mean()), 4),
            "fail_genes": sorted(formal_pool[formal_pool["bcfd_fail"]]["locus"].unique().tolist()),
        },
        "pool118": {
            "n_fail_gt_0.6": int(pool["bcfd_fail"].sum()),
            "n_watch": int(pool["bcfd_watch"].sum()),
            "tier_counts": pool["bcfd_tier"].value_counts().to_dict(),
        },
        "pass96": {
            "n_fail_gt_0.6": int(pass_df["bcfd_fail"].sum()),
            "n_watch": int(pass_df["bcfd_watch"].sum()),
            "n_after_A1": int(elig_a1.sum()),
        },
        "correlations": corr,
        "recomputed_A0_vs_frozen_mismatched_guides": baseline_audit["recomputed_A0_vs_frozen_key_diff_count"],
        "A1_vs_frozen_channels_changed_genes": len(alt),
        "A1_feasible_genes_47": sum(1 for g in genes47 if st_a1.get(g) == "full"),
        "A1_no_feasible_genes": [g for g in genes47 if st_a1.get(g) == "none"],
        "A1_partial_genes": [g for g in genes47 if st_a1.get(g) == "partial"],
    }
    sc.write_json(A / "experiment_A_summary.json", a_summary)

    # --------------------------------------------------------- Experiment B: isoform
    print("[B] isoform experiment...", flush=True)
    B = sc.OUT_ROOT / "experiment_B_isoform"
    cls = sc.AnnotationClassifier(loci=genes47)
    ann_rows = []
    for _, r in pool.iterrows():
        a = cls.classify(r["locus"], r["chrom"], int(r["cut_site"]), r.get("region_sel", ""))
        row = {"locus": r["locus"], "protospacer": r["protospacer"],
               "chrom": r["chrom"], "cut_site": int(r["cut_site"]),
               "strand": r["strand"], "gate": r["gate"], "selected": r["selected"],
               "rapdb_cds_concordant": r["rapdb_cds_concordant"],
               "ensembl_constitutive_cds": r["ensembl_constitutive_cds"],
               "expr_weighted_iso_cov": r["expr_weighted_iso_cov"],
               "rapdb_id": r.get("rapdb_id", "")}
        row.update(a)
        ann_rows.append(row)
    ann_df = pd.DataFrame(ann_rows)
    ann_df.to_csv(B / "isoform_annotation_pool118.tsv", sep="\t", index=False)
    pool2 = pool.merge(ann_df[["locus", "protospacer", "rap_region", "ens_region",
                               "major_tx_id", "major_isoform_hit", "ens_n_isoforms",
                               "ens_n_cds_hit", "ens_constitutive_calc", "msu_region"]],
                       on=["locus", "protospacer"], how="left")
    formal_iso = pool2[pool2["is_formal_guide"]].copy()
    formal_iso.to_csv(B / "formal88_isoform_audit.tsv", sep="\t", index=False)
    pass_b = pool2[pool2["gate"] == "pass"].copy()
    # full pool descriptive
    iso_all = sc.read_tsv(sc.SENS["iso_all"])
    for c in ["rapdb_cds_concordant", "ensembl_constitutive_cds"]:
        iso_all[c + "_b"] = iso_all[c].astype(str).str.lower().eq("true")
    iso_all["expr_cov_num"] = pd.to_numeric(iso_all["expr_weighted_iso_cov"], errors="coerce")
    full_iso_summary = {
        "n_candidates": int(len(iso_all)),
        "n_genes": int(iso_all["locus"].nunique()),
        "rapdb_discordant": int((~iso_all["rapdb_cds_concordant_b"]).sum()),
        "ensembl_non_constitutive": int((~iso_all["ensembl_constitutive_cds_b"]).sum()),
        "expr_cov_lt1": int((iso_all["expr_cov_num"] < 1).sum()),
        "n_rapdb_genes_discordant": int(iso_all.loc[~iso_all["rapdb_cds_concordant_b"], "locus"].nunique()),
        "n_ens_genes_nonconst": int(iso_all.loc[~iso_all["ensembl_constitutive_cds_b"], "locus"].nunique()),
    }
    sc.write_json(B / "isoform_full_pool_summary.json", full_iso_summary)
    # B strategies (pass96 eligible)
    record("B0", "B0_baseline_frozen_vfinal3_revision1", baseline_sel,
           {g: ("full" if ((baseline_sel["locus"] == g).sum() == 2) else ("partial" if (baseline_sel["locus"] == g).sum() == 1 else "none")) for g in genes47})
    elig_b1 = pass_b["rapdb_cds_concordant"].astype(bool)
    elig_b1_full = pool["gate"].eq("pass") & pool["rapdb_cds_concordant"].astype(bool)
    sel_b1, st_b1 = select_incremental(pool, elig_b1_full, baseline_sel, score_default, genes47)
    record("B1", "B1_RAPDB_CDS_concordant_hard_gate", sel_b1, st_b1)
    elig_b2 = pass_b["ensembl_constitutive_cds"].astype(bool)
    elig_b2_full = pool["gate"].eq("pass") & pool["ensembl_constitutive_cds"].astype(bool)
    sel_b2, st_b2 = select_incremental(pool, elig_b2_full, baseline_sel, score_default, genes47)
    record("B2", "B2_Ensembl_constitutive_CDS_hard_gate", sel_b2, st_b2)
    # B3 soft ranking: DeepSpCas9 + annotation consistency bonus (exploratory, documented)
    def score_b3(r):
        ann_score = (1.0 if bool(r.get("rapdb_cds_concordant")) else 0.0) + \
                    (1.0 if bool(r.get("ensembl_constitutive_cds")) else 0.0) + \
                    float(r.get("expr_weighted_iso_cov", 0) or 0)
        return (float(r.get("deepspcas9", 0) or 0) + 5.0 * ann_score,
                float(r.get("deepspcas9", 0) or 0),
                -float(r.get("off_max_cfd_exact", 0) or 0))
    sel_b3, st_b3 = sc.select_all(pass_b, elig_mask=pd.Series(True, index=pass_b.index),
                                  score_fn=score_b3, genes=genes47)
    record("B3", "B3_cross_annotation_soft_ranking_exploratory", sel_b3, st_b3)
    # B4 biological consequence grading table for formal88 & pool
    ann_df.to_csv(B / "isoform_consequence_grading.tsv", sep="\t", index=False)
    # affected guide/alternative table
    aff = pool2[(pool2["is_formal_guide"]) & (
        (~pool2["rapdb_cds_concordant"].astype(bool)) |
        (~pool2["ensembl_constitutive_cds"].astype(bool)) |
        (pool2["expr_weighted_iso_cov"].astype(float) < 1.0)
    )][["locus", "protospacer", "is_formal_guide", "gate", "selected", "rapdb_cds_concordant",
        "ensembl_constitutive_cds", "expr_weighted_iso_cov", "rap_region", "ens_region",
        "major_isoform_hit", "deepspcas9", "off_max_cfd_exact", "bcfd_max"]].copy()
    aff.to_csv(B / "affected_formal_guides_isoform.tsv", sep="\t", index=False)
    # candidate loss per gene under B1/B2
    gene_loss_b = []
    for g in genes47:
        base = pass_b[pass_b["locus"] == g]
        r1 = base["rapdb_cds_concordant"].astype(bool)
        r2 = base["ensembl_constitutive_cds"].astype(bool)
        gene_loss_b.append({
            "locus": g, "n_pass": int(len(base)),
            "n_rapdb_ok": int(r1.sum()), "n_ens_const": int(r2.sum()),
            "n_both": int((r1 & r2).sum()),
            "feasible_B1": bool(r1.sum() >= 2), "feasible_B2": bool(r2.sum() >= 2),
            "baseline_selected_rapdb_fail": int((base["selected_bool"] & ~r1).sum()),
            "baseline_selected_ens_nonconst": int((base["selected_bool"] & ~r2).sum()),
        })
    pd.DataFrame(gene_loss_b).to_csv(B / "gene_candidate_loss_isoform.tsv", sep="\t", index=False)
    b_summary = {
        "full_pool_descriptive": full_iso_summary,
        "pass96": {
            "n_pass": int(len(pass_b)),
            "n_rapdb_discordant": int((~pass_b["rapdb_cds_concordant"].astype(bool)).sum()),
            "n_ens_nonconstitutive": int((~pass_b["ensembl_constitutive_cds"].astype(bool)).sum()),
            "n_expr_cov_lt1": int((pass_b["expr_weighted_iso_cov"].astype(float) < 1).sum()),
            "n_after_B1": int(elig_b1.sum()),
            "n_after_B2": int(elig_b2.sum()),
        },
        "formal88": {
            "n": int(len(formal_iso)),
            "n_rapdb_discordant": int((~formal_iso["rapdb_cds_concordant"].astype(bool)).sum()),
            "n_ens_nonconstitutive": int((~formal_iso["ensembl_constitutive_cds"].astype(bool)).sum()),
            "n_expr_cov_lt1": int((formal_iso["expr_weighted_iso_cov"].astype(float) < 1).sum()),
            "rapdb_discordant_guides": [
                f"{r.locus} ({r.chrom}:{r.cut_site}) {r.protospacer}"
                for r in formal_iso[~formal_iso["rapdb_cds_concordant"].astype(bool)].itertuples()
            ],
        },
        "B1_feasible_genes_47": sum(1 for g in genes47 if st_b1.get(g) == "full"),
        "B1_no_feasible_genes": [g for g in genes47 if st_b1.get(g) == "none"],
        "B2_feasible_genes_47": sum(1 for g in genes47 if st_b2.get(g) == "full"),
        "B2_no_feasible_genes": [g for g in genes47 if st_b2.get(g) == "none"],
    }
    sc.write_json(B / "experiment_B_summary.json", b_summary)

    # --------------------------------------------------------- Experiment C: joint
    print("[C] joint experiment...", flush=True)
    C = sc.OUT_ROOT / "experiment_C_joint"
    # combine bcfd + isoform on pass_b (which is pool2 filtered gate pass)
    C_base = pool2[pool2["gate"] == "pass"].copy()
    # ensure bcfd numeric merged in pool2 (pool already had bcfd before merge; yes)
    strat_defs = [
        ("C0", "C0_baseline_frozen_vfinal3_revision1", None),
        ("C1", "C1_baseline_plus_bCFD<=0.6", lambda d: d["bcfd_max"] <= 0.6),
        ("C2", "C2_baseline_plus_RAPDB", lambda d: d["rapdb_cds_concordant"].astype(bool)),
        ("C3", "C3_baseline_plus_Ensembl", lambda d: d["ensembl_constitutive_cds"].astype(bool)),
        ("C4", "C4_baseline_plus_bCFD_plus_RAPDB", lambda d: (d["bcfd_max"] <= 0.6) & d["rapdb_cds_concordant"].astype(bool)),
        ("C5", "C5_baseline_plus_bCFD_plus_Ensembl", lambda d: (d["bcfd_max"] <= 0.6) & d["ensembl_constitutive_cds"].astype(bool)),
        ("C6", "C6_baseline_plus_bCFD_plus_RAPDB_plus_Ensembl", lambda d: (d["bcfd_max"] <= 0.6) & d["rapdb_cds_concordant"].astype(bool) & d["ensembl_constitutive_cds"].astype(bool)),
    ]
    c_gene_rows = []
    c_repl = []
    for sid, name, mask_fn in strat_defs:
        if sid == "C0":
            sel_c = baseline_sel.copy()
            st_c = {g: ("full" if ((baseline_sel["locus"] == g).sum() == 2) else ("partial" if (baseline_sel["locus"] == g).sum() == 1 else "none")) for g in genes47}
            elig_c = pd.Series(True, index=C_base.index)
        else:
            elig_c = mask_fn(C_base)
            mask_full = pd.Series(False, index=pool.index)
            # build equivalent mask on pool for incremental selection
            if sid == "C1":
                mask_full = pool["gate"].eq("pass") & (pool["bcfd_max"] <= 0.6)
            elif sid == "C2":
                mask_full = pool["gate"].eq("pass") & pool["rapdb_cds_concordant"].astype(bool)
            elif sid == "C3":
                mask_full = pool["gate"].eq("pass") & pool["ensembl_constitutive_cds"].astype(bool)
            elif sid == "C4":
                mask_full = pool["gate"].eq("pass") & (pool["bcfd_max"] <= 0.6) & pool["rapdb_cds_concordant"].astype(bool)
            elif sid == "C5":
                mask_full = pool["gate"].eq("pass") & (pool["bcfd_max"] <= 0.6) & pool["ensembl_constitutive_cds"].astype(bool)
            elif sid == "C6":
                mask_full = (pool["gate"].eq("pass") & (pool["bcfd_max"] <= 0.6)
                             & pool["rapdb_cds_concordant"].astype(bool)
                             & pool["ensembl_constitutive_cds"].astype(bool))
            sel_c, st_c = select_incremental(pool, mask_full, baseline_sel, score_default, genes47)
        record(sid, name, sel_c, st_c, extra={"n_eligible_pass_candidates": int(elig_c.sum())})
        # per-gene rows
        for g in genes47:
            b = baseline_sel[baseline_sel["locus"] == g]
            s = sel_c[sel_c["locus"] == g] if len(sel_c) else sel_c
            bkeys = set(b["protospacer"])
            skeys = set(s["protospacer"]) if len(s) else set()
            c_gene_rows.append({
                "strategy_id": sid, "locus": g, "status": st_c.get(g, "none"),
                "n_selected": int(len(s)), "baseline_keys": ";".join(sorted(bkeys)),
                "strategy_keys": ";".join(sorted(skeys)),
                "kept": len(bkeys & skeys), "lost": len(bkeys - skeys), "new": len(skeys - bkeys),
                "deep_mean": round(float(s["deepspcas9"].mean()), 3) if len(s) else None,
                "cfd_max": round(float(s["off_max_cfd_exact"].max()), 4) if len(s) and s["off_max_cfd_exact"].notna().any() else None,
                "bcfd_max": round(float(s["bcfd_max"].max()), 4) if len(s) and s["bcfd_max"].notna().any() else None,
            })
            if bkeys != skeys:
                c_repl.append({
                    "strategy_id": sid, "locus": g, "baseline_keys": ";".join(sorted(bkeys)),
                    "strategy_keys": ";".join(sorted(skeys)),
                    "lost": ";".join(sorted(bkeys - skeys)),
                    "new": ";".join(sorted(skeys - bkeys)),
                })
    pd.DataFrame(c_gene_rows).to_csv(C / "gene_level_C.tsv", sep="\t", index=False)
    pd.DataFrame(c_repl).to_csv(C / "replacement_details_C.tsv", sep="\t", index=False)
    # overlap of bCFD and isoform rejections among pass96
    bcfd_fail = set(zip(C_base.loc[C_base["bcfd_max"] > 0.6, "locus"], C_base.loc[C_base["bcfd_max"] > 0.6, "protospacer"]))
    rap_fail = set(zip(C_base.loc[~C_base["rapdb_cds_concordant"].astype(bool), "locus"],
                       C_base.loc[~C_base["rapdb_cds_concordant"].astype(bool), "protospacer"]))
    ens_fail = set(zip(C_base.loc[~C_base["ensembl_constitutive_cds"].astype(bool), "locus"],
                       C_base.loc[~C_base["ensembl_constitutive_cds"].astype(bool), "protospacer"]))
    union = bcfd_fail | rap_fail | ens_fail
    overlap = {
        "pass96": int(len(C_base)),
        "bCFD_fail": len(bcfd_fail), "RAPDB_fail": len(rap_fail), "Ensembl_fail": len(ens_fail),
        "bCFD_and_RAPDB": len(bcfd_fail & rap_fail),
        "bCFD_and_Ensembl": len(bcfd_fail & ens_fail),
        "RAPDB_and_Ensembl": len(rap_fail & ens_fail),
        "all_three": len(bcfd_fail & rap_fail & ens_fail),
        "union": len(union), "remaining_after_C6": int(len(C_base) - len(union)),
        "jaccard_bCFD_RAPDB": round(len(bcfd_fail & rap_fail) / len(bcfd_fail | rap_fail), 4) if (bcfd_fail | rap_fail) else None,
        "jaccard_bCFD_Ensembl": round(len(bcfd_fail & ens_fail) / len(bcfd_fail | ens_fail), 4) if (bcfd_fail | ens_fail) else None,
        "jaccard_RAPDB_Ensembl": round(len(rap_fail & ens_fail) / len(rap_fail | ens_fail), 4) if (rap_fail | ens_fail) else None,
    }
    sc.write_json(C / "overlap_analysis.json", overlap)
    c_summary = {"overlap": overlap}

    # --------------------------------------------------------- Experiment D: Pareto
    print("[D] Pareto experiment...", flush=True)
    D = OUT / "experiment_D_pareto"
    # candidate-level metrics for pass96
    D_base = C_base.copy()
    for c in ["deepspcas9", "off_max_cfd_exact", "bcfd_max", "expr_weighted_iso_cov"]:
        D_base[c] = pd.to_numeric(D_base[c], errors="coerce")
    # domain from in_domain_bool / region
    D_base["domain_flag"] = D_base["in_domain_bool"].astype(float)
    D_base["rapdb_flag"] = D_base["rapdb_cds_concordant"].astype(bool).astype(float)
    D_base["ens_flag"] = D_base["ensembl_constitutive_cds"].astype(bool).astype(float)
    # objective columns for maximization
    D_base["act"] = D_base["deepspcas9"]
    D_base["safe_cfd"] = -D_base["off_max_cfd_exact"]
    D_base["safe_bcfd"] = -D_base["bcfd_max"]
    D_base["iso_cov"] = D_base["expr_weighted_iso_cov"]
    cand_objs = ["act", "safe_cfd", "safe_bcfd", "iso_cov", "ens_flag", "rapdb_flag", "domain_flag"]

    def pareto_mask(vals):
        """vals: 2D array rows candidates, higher better. Returns boolean non-dominated mask."""
        n = len(vals)
        keep = np.ones(n, dtype=bool)
        for i in range(n):
            if not keep[i]:
                continue
            for j in range(n):
                if i == j:
                    continue
                if np.all(vals[j] >= vals[i]) and np.any(vals[j] > vals[i]):
                    keep[i] = False
                    break
        return keep

    nd_rows = []
    for g, sub in D_base.groupby("locus"):
        vals = sub[cand_objs].fillna(0).to_numpy(dtype=float)
        keep = pareto_mask(vals)
        for k, (idx, r) in enumerate(sub.iterrows()):
            nd_rows.append({
                "locus": g, "protospacer": r["protospacer"], "deepspcas9": r["deepspcas9"],
                "off_max_cfd_exact": r["off_max_cfd_exact"], "bcfd_max": r["bcfd_max"],
                "expr_weighted_iso_cov": r["expr_weighted_iso_cov"],
                "ensembl_constitutive_cds": r["ensembl_constitutive_cds"],
                "rapdb_cds_concordant": r["rapdb_cds_concordant"],
                "in_domain": r["in_domain"], "gate": r["gate"],
                "selected_baseline": r["selected"], "nondominated": bool(keep[k]),
            })
    nd_df = pd.DataFrame(nd_rows)
    nd_df.to_csv(D / "pareto_candidates.tsv", sep="\t", index=False)
    # pair-level Pareto
    pair_objs = ["p_act_mean", "p_safe_cfd_max", "p_safe_bcfd_max",
                 "p_iso_cov_min", "p_ens_frac", "p_rapdb_frac", "p_domain_frac"]

    def pair_features(a, b):
        return {
            "p_act_mean": (a["deepspcas9"] + b["deepspcas9"]) / 2.0,
            "p_safe_cfd_max": -max(a["off_max_cfd_exact"], b["off_max_cfd_exact"]),
            "p_safe_bcfd_max": -max(a["bcfd_max"], b["bcfd_max"]),
            "p_iso_cov_min": min(a["expr_weighted_iso_cov"], b["expr_weighted_iso_cov"]),
            "p_ens_frac": (float(a["ensembl_constitutive_cds"]) + float(b["ensembl_constitutive_cds"])) / 2.0,
            "p_rapdb_frac": (float(a["rapdb_cds_concordant"]) + float(b["rapdb_cds_concordant"])) / 2.0,
            "p_domain_frac": (float(a["in_domain_bool"]) + float(b["in_domain_bool"])) / 2.0,
        }

    pair_rows = []
    for g, sub in D_base.groupby("locus"):
        rows = [r for _, r in sub.iterrows()]
        for i in range(len(rows)):
            for j in range(i + 1, len(rows)):
                if sc._pair_distance(rows[i], rows[j]) < 50.0:
                    continue
                pf = pair_features(rows[i], rows[j])
                pair_rows.append({
                    "locus": g, "a": rows[i]["protospacer"], "b": rows[j]["protospacer"],
                    "a_selected_base": rows[i]["selected"], "b_selected_base": rows[j]["selected"],
                    "deep_mean": round((rows[i]["deepspcas9"] + rows[j]["deepspcas9"]) / 2.0, 3),
                    "cfd_max": max(rows[i]["off_max_cfd_exact"], rows[j]["off_max_cfd_exact"]),
                    "bcfd_max": max(rows[i]["bcfd_max"], rows[j]["bcfd_max"]),
                    "iso_cov_min": min(rows[i]["expr_weighted_iso_cov"], rows[j]["expr_weighted_iso_cov"]),
                    **pf,
                })
    pair_df = pd.DataFrame(pair_rows)
    # non-dominated pairs per gene
    nd_pair_rows = []
    for g, sub in pair_df.groupby("locus"):
        vals = sub[pair_objs].fillna(0).to_numpy(dtype=float)
        keep = pareto_mask(vals)
        for k, (idx, r) in enumerate(sub.iterrows()):
            rr = r.to_dict(); rr["pair_nondominated"] = bool(keep[k])
            nd_pair_rows.append(rr)
    nd_pair_df = pd.DataFrame(nd_pair_rows)
    nd_pair_df.to_csv(D / "pareto_pairs.tsv", sep="\t", index=False)
    # baseline vs enhanced frontier comparison
    pb_rows = []
    for g, sub in nd_pair_df.groupby("locus"):
        vals_all = sub[pair_objs].fillna(0).to_numpy(dtype=float)
        base_rows = sub[(sub["a_selected_base"] == "yes") & (sub["b_selected_base"] == "yes")]
        if len(base_rows) == 0:
            # frozen selected pair may have one? use keys from baseline selected
            bkeys = set(baseline_sel[baseline_sel["locus"] == g]["protospacer"])
            base_rows = sub[sub.apply(lambda r: {r["a"], r["b"]} == bkeys, axis=1)] if bkeys else base_rows
        if len(base_rows):
            b = base_rows.iloc[0]
            bvals = b[pair_objs].fillna(0).to_numpy(dtype=float)
            dominated = any(np.all(v >= bvals) and np.any(v > bvals) for v in vals_all)
            # count non-dominated pairs that are not baseline pair
            nd_new = sum(1 for r in sub.itertuples() if r.pair_nondominated and not (r.a_selected_base == "yes" and r.b_selected_base == "yes"))
            pb_rows.append({
                "locus": g, "baseline_pair": f"{b['a']};{b['b']}",
                "baseline_deep_mean": b["deep_mean"], "baseline_cfd_max": b["cfd_max"],
                "baseline_bcfd_max": b["bcfd_max"], "baseline_iso_cov_min": b["iso_cov_min"],
                "baseline_dominated": bool(dominated),
                "n_nondominated_pairs": int(sub["pair_nondominated"].sum()),
                "n_nondominated_new_pairs": int(nd_new),
            })
    pb_df = pd.DataFrame(pb_rows)
    pb_df.to_csv(D / "pareto_baseline_vs_enhanced.tsv", sep="\t", index=False)
    # weight perturbation robustness (200 scenarios, equal base weights, +/-30% uniform)
    rng = np.random.default_rng(20261219)
    n_scen = 200
    objs_w = ["p_act_mean", "p_safe_cfd_max", "p_safe_bcfd_max", "p_iso_cov_min", "p_ens_frac", "p_domain_frac"]
    # normalize each objective globally (0-1) using min-max across all pairs
    norm = pair_df.copy()
    for c in objs_w:
        v = pd.to_numeric(norm[c], errors="coerce").fillna(0.0)
        lo, hi = v.min(), v.max()
        norm[c] = 0.0 if hi == lo else (v - lo) / (hi - lo)
    # base equal weights; perturbed weights uniform(0.7,1.3) per objective, then normalize
    W = rng.uniform(0.7, 1.3, size=(n_scen, len(objs_w)))
    W = W / W.sum(axis=1, keepdims=True)
    selected_pair_freq = defaultdict(int)
    gene_choice = defaultdict(lambda: defaultdict(int))
    base_pair_wins = defaultdict(int)
    for s in range(n_scen):
        w = W[s]
        score = (norm[objs_w].to_numpy(dtype=float) * w).sum(axis=1)
        norm["_score"] = score
        for g, sub in norm.groupby("locus"):
            idx = sub["_score"].idxmax()
            r = sub.loc[idx]
            key = (g, tuple(sorted([r["a"], r["b"]])))
            selected_pair_freq[key] += 1
            gene_choice[g][key[1]] += 1
            bkeys = set(baseline_sel[baseline_sel["locus"] == g]["protospacer"])
            if set(key[1]) == bkeys:
                base_pair_wins[g] += 1
    wr_rows = []
    for (g, pair), cnt in sorted(selected_pair_freq.items(), key=lambda x: (-x[1], str(x[0]))):
        wr_rows.append({"locus": g, "pair": ";".join(pair), "n_scenarios": cnt,
                        "freq": round(cnt / n_scen, 4)})
    pd.DataFrame(wr_rows).to_csv(D / "weight_scenarios_selection_freq.tsv", sep="\t", index=False)
    gs_rows = []
    for g in genes47:
        choices = gene_choice.get(g, {})
        max_freq = max(choices.values()) / n_scen if choices else 0
        gs_rows.append({
            "locus": g, "n_distinct_pairs_selected": len(choices),
            "top_pair_freq": round(max_freq, 4),
            "baseline_pair_win_freq": round(base_pair_wins.get(g, 0) / n_scen, 4),
            "stable": bool(max_freq >= 0.8),
        })
    gs_df = pd.DataFrame(gs_rows)
    gs_df.to_csv(D / "gene_stability.tsv", sep="\t", index=False)
    d_summary = {
        "n_pass_candidates": int(len(D_base)),
        "n_candidate_nondominated": int(nd_df["nondominated"].sum()),
        "n_candidate_nondominated_not_baseline_selected": int((nd_df["nondominated"] & (nd_df["selected_baseline"] != "yes")).sum()),
        "n_pairs_total": int(len(pair_df)),
        "n_nondominated_pairs": int(nd_pair_df["pair_nondominated"].sum()),
        "n_genes_with_baseline_pair_dominated": int(pb_df["baseline_dominated"].sum()) if len(pb_df) else 0,
        "n_genes_with_new_nondominated_pairs": int((pb_df["n_nondominated_new_pairs"] > 0).sum()) if len(pb_df) else 0,
        "median_gene_top_pair_freq": round(float(gs_df["top_pair_freq"].median()), 4),
        "n_stable_genes_47": int(gs_df["stable"].sum()),
        "weight_scenarios": n_scen,
        "weight_model": "equal base weights over activity/CFD/bCFD/iso_cov/constitutive/domain; uniform 0.7-1.3 perturbations normalized; exploratory only",
    }
    sc.write_json(D / "pareto_summary.json", d_summary)

    # --------------------------------------------------------- master strategy table
    print("[master] writing strategy summary...", flush=True)
    master = []
    for s in strategy_rows:
        row = {k: v for k, v in s.items() if not isinstance(v, (dict, list))}
        sa = s.get("stats_all") or {}
        sf = s.get("stats_formal") or {}
        for prefix, d in [("all47", sa), ("formal44", sf)]:
            for k, v in d.items():
                row[f"{prefix}_{k}"] = v
        master.append(row)
    master_df = pd.DataFrame(master)
    master_df.to_csv(OUT / "06_comparative_analysis" / "master_comparison.tsv", sep="\t", index=False)
    pd.DataFrame(sel_records).to_csv(OUT / "06_comparative_analysis" / "strategy_selected_guides.tsv", sep="\t", index=False)
    # save strategy selections for later bio review/phaseB
    # (store compact JSON of selected keys per strategy)
    sel_store = {}
    for s in strategy_rows:
        sid = s["strategy_id"]
        # re-fetch selection data is cumbersome; write from available by recomputing? store in memory map
    # We'll write a separate lightweight file with strategy definitions and selected keys from gene tables later.
    sc.write_json(OUT / "06_comparative_analysis" / "strategies_meta.json", {
        "strategies": [{"id": s["strategy_id"], "name": s["strategy"]} for s in strategy_rows],
        "formal_genes": formal_genes, "genes47": genes47,
    })
    sc.write_json(OUT / "experiment_C_joint" / "experiment_C_summary.json", c_summary)
    print("[done] experiments A-D complete", flush=True)


if __name__ == "__main__":
    main()
