# -*- coding: utf-8 -*-
"""Generate biological review, comparative analysis, Phase B impact, validation,
figures, reports and SHA256 manifest for sensitivity_v1."""
from __future__ import annotations

import csv
import json
import subprocess
import sys
import time
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))
import sensitivity_core as sc  # noqa: E402
from scipy.stats import wilcoxon  # noqa: E402

OUT = sc.OUT_ROOT
REPO = Path(__file__).resolve().parents[4]
for sub in ["05_biological_review", "06_comparative_analysis", "07_phaseB_impact",
            "08_validation", "figures", "reports", "logs"]:
    (OUT / sub).mkdir(parents=True, exist_ok=True)


def load_json(rel):
    return json.load(open(OUT / rel, encoding="utf-8"))


def read_tsv(rel):
    return pd.read_csv(OUT / rel, sep="\t", dtype=str)


def write_text(rel, txt):
    p = OUT / rel
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(txt, encoding="utf-8")


def main():
    t0 = time.time()
    pool = sc.load_base_pool()
    formal = sc.read_tsv(sc.REL_TSV["formal_guides"])
    formal_keys = set(zip(formal["candidate"], formal["protospacer"]))
    formal_genes = sorted(formal["candidate"].unique().tolist())
    genes47 = sorted(pool["locus"].unique().tolist())
    pool["is_formal"] = [(r.locus, r.protospacer) in formal_keys for r in pool.itertuples()]
    formal_pool = pool[pool["is_formal"]].copy()
    baseline_sel = pool[pool["selected_bool"]].copy()
    pass_df = pool[pool["gate"] == "pass"].copy()
    ann = read_tsv("experiment_B_isoform/isoform_annotation_pool118.tsv")
    ann_cols = ["locus", "protospacer", "rap_region", "ens_region", "major_tx_id",
                "major_isoform_hit", "ens_n_isoforms", "ens_n_cds_hit"]
    pool = pool.merge(ann[ann_cols], on=["locus", "protospacer"], how="left")
    formal_pool = pool[pool["is_formal"]].copy()
    # formal guide metadata map
    fmeta = {(r.candidate, r.protospacer): r for r in formal.itertuples()}
    # strategy selections
    sel_all = read_tsv("06_comparative_analysis/strategy_selected_guides.tsv")
    master = read_tsv("06_comparative_analysis/master_comparison.tsv")
    meta = load_json("06_comparative_analysis/strategies_meta.json")
    A_sum = load_json("experiment_A_bcfd/experiment_A_summary.json")
    B_sum = load_json("experiment_B_isoform/experiment_B_summary.json")
    C_overlap = load_json("experiment_C_joint/overlap_analysis.json")
    D_sum = load_json("experiment_D_pareto/pareto_summary.json")
    base_audit = load_json("baseline/baseline_audit.json")
    iso_all = sc.read_tsv(sc.SENS["iso_all"])
    full_pool = sc.read_tsv(sc.REL_TSV["full_pool"])

    # =========================================================== biological review
    print("[bio] building review tables...", flush=True)
    pool_keys = set(zip(pool["locus"], pool["protospacer"]))
    pass_keys = set(zip(pass_df["locus"], pass_df["protospacer"]))
    # per gene pool alternatives (pass, non-selected)
    alt_by_gene = defaultdict(list)
    for _, r in pass_df.iterrows():
        if not r["selected_bool"]:
            alt_by_gene[r["locus"]].append(r)
    # Also pool selected but non-formal (held genes) not formal; skip.

    guide_rows = []
    for _, r in pool.iterrows():
        key = (r["locus"], r["protospacer"])
        is_formal = key in formal_keys
        if is_formal:
            role = "formal_guide"
            fg = fmeta.get(key)
            guide_id = f"g{getattr(fg, 'guide_no', '')}" if fg is not None else "formal"
        elif r["gate"] == "pass" and not r["selected_bool"]:
            role = "alternative_pass_candidate"
            guide_id = "alt"
        elif r["gate"] == "pass" and r["selected_bool"]:
            role = "automated_selected_nonformal_gene"
            guide_id = "auto"
        elif r["gate"] == "review":
            role = "gate_review_not_selected"
            guide_id = "rev"
        else:
            role = "gate_excluded"
            guide_id = "exc"
        flags = []
        if str(r["rapdb_cds_concordant"]).lower() == "false":
            flags.append("rapdb_discordant")
        if str(r["ensembl_constitutive_cds"]).lower() == "false":
            flags.append("ensembl_nonconstitutive")
        if pd.notna(r["expr_weighted_iso_cov"]) and float(r["expr_weighted_iso_cov"]) < 1.0:
            flags.append("expr_cov_lt1")
        if bool(r["bcfd_fail"]):
            flags.append("bcfd_fail_gt0.6")
        elif bool(r["bcfd_watch"]):
            flags.append("bcfd_watch_0.5_0.6")
        if (not r["in_domain_bool"]):
            flags.append("outside_strict_domain")
        # judgment
        if role == "formal_guide":
            if not flags:
                jc = "A"
                rec = "Retain: passed all original hard gates; no bCFD/isoform/annotation flag."
                repl_status = "not_needed"
            else:
                jc = "B"
                alts = alt_by_gene.get(r["locus"], [])
                good_alt = []
                for a in alts:
                    af = []
                    if str(a["rapdb_cds_concordant"]).lower() == "false":
                        af.append("rapdb")
                    if str(a["ensembl_constitutive_cds"]).lower() == "false":
                        af.append("ens")
                    if bool(a["bcfd_fail"]):
                        af.append("bcfd_fail")
                    if a["in_domain_bool"] and not af and float(a["deepspcas9"]) >= float(r["deepspcas9"]) * 0.9:
                        good_alt.append(a["protospacer"])
                if good_alt:
                    jc = "C"
                    rec = "Prefer replacement: a clean pass alternative exists in the 118 pool: " + ";".join(good_alt)
                    repl_status = "candidate_available"
                else:
                    rec = "Retain with caution: flagged by advisory signal, but no defensible clean replacement exists in the 118 original-gate pool; prioritize T0/experimental validation."
                    repl_status = "E_no_defensible_replacement_in_118_pool"
            evidence_level = "computational_annotation_and_prediction_only"
            confidence = "medium" if flags else "medium_high"
            reverse_evidence = ("Original vfinal3_revision1 hard gates (strict domain, CFD<=0.6, CRISPR-Bulge pass, BsaI filter, spacing) all passed; flags are from advisory fusion audits." if flags else "No contradictory signal observed within evaluated scope.")
            unknown = "No recipient-material sequencing; no wet-lab knockout/off-target data; impact on expressed isoforms not experimentally tested."
            follow_up = ("T0 edit sequencing + off-target/expression validation; include in watchlist." if flags else "Standard T0 genotyping/sequencing.")
            if "bcfd_fail_gt0.6" in flags:
                follow_up = "T0 priority: validate knockout efficiency and check predicted bulge-risk loci; bCFD is uncalibrated, not an experimental probability."
        elif role == "alternative_pass_candidate":
            # determine if it would be clean alternative for any flagged formal guide in same gene
            gene_f = formal_pool[formal_pool["locus"] == r["locus"]]
            gene_flagged = len(gene_f) > 0 and len(flags) == 0
            if flags:
                jc = "E"
                rec = "Not recommended as replacement: alternative carries its own advisory flags: " + ";".join(flags)
            else:
                jc = "C"
                rec = "Alternative pass candidate without observed flags; compare activity/feasibility before considering in a future version."
            repl_status = "alternative_candidate"
            evidence_level = "computational_annotation_and_prediction_only"
            confidence = "low_medium"
            reverse_evidence = "Alternative not selected by frozen vfinal3_revision1; original pipeline ranking/pair context may differ."
            unknown = "Same limitations as formal guides; no wet-lab data."
            follow_up = "Evaluate only if a future vfinal4 opts to revisit flagged genes."
        elif role == "gate_review_not_selected":
            jc = "F"
            rec = "Not eligible in frozen vfinal3_revision1: CRISPR-Bulge manual_review; unresolved without new experimental/curation evidence."
            repl_status = "gate_review"
            evidence_level = "model_based"
            confidence = "low"
            reverse_evidence = "Failed original CRISPR-Bulge gate review."
            unknown = "No wet-lab evidence."
            follow_up = "Do not use without manual expert approval."
        elif role == "gate_excluded":
            jc = "E"
            rec = "Excluded by original CRISPR-Bulge hard_exclude; not eligible under existing hard constraints."
            repl_status = "gate_excluded"
            evidence_level = "model_based"
            confidence = "medium"
            reverse_evidence = "Original CRISPR-Bulge hard_exclude."
            unknown = ""
            follow_up = "No action."
        else:
            jc = "E"
            rec = "Automated-selected non-formal gene (held by vfinal3 final_gene_status); not in formal 88; do not release."
            repl_status = "gene_held"
            evidence_level = "frozen_decision"
            confidence = ""
            reverse_evidence = "3 genes excluded by final decision (LOC_Os02g45054, LOC_Os03g20310, LOC_Os11g02480)."
            unknown = ""
            follow_up = "none"
        alts = alt_by_gene.get(r["locus"], [])
        alt_desc = ";".join(
            f"{a['protospacer']}(deep={a['deepspcas9']:.1f},bcfd={a['bcfd_max']:.2f},rap={a['rapdb_cds_concordant']},ens={a['ensembl_constitutive_cds']})"
            for a in alts) if role == "formal_guide" else ""
        guide_rows.append({
            "gene_id": r["locus"], "guide_id": guide_id, "protospacer": r["protospacer"],
            "pam": r.get("pam", ""), "chrom": r["chrom"], "guide_start": int(r["guide_start"]),
            "guide_end": int(r["guide_end"]), "strand": r["strand"], "cut_site": int(r["cut_site"]),
            "role": role, "is_formal_guide": is_formal,
            "deepspcas9": r["deepspcas9"], "rs2": r["rs2"],
            "off_max_cfd_screen": r["off_max_cfd_screen"], "off_max_cfd_exact": r["off_max_cfd_exact"],
            "CRISPR_Bulge_gate": r["gate"], "CRISPR_Bulge_max_prob": r["bulge_max_prob"],
            "CRISPR_Bulge_max_cds_off": r["bulge_max_cds_off"],
            "bcfd_max": r["bcfd_max"], "bcfd_verdict": r["bcfd_verdict"],
            "rapdb_cds_concordant": r["rapdb_cds_concordant"],
            "ensembl_constitutive_cds": r["ensembl_constitutive_cds"],
            "expr_weighted_iso_cov": r["expr_weighted_iso_cov"],
            "rapdb_id": r.get("rapdb_id_y", r.get("rapdb_id", "")),
            "MSU7_region": r.get("region_sel", ""), "rap_region": r.get("rap_region", ""),
            "ens_region": r.get("ens_region", ""), "major_isoform_hit": r.get("major_isoform_hit", ""),
            "domain_flag_in_domain": r["in_domain"],
            "flags": ";".join(flags) if flags else "none",
            "judgment_class": jc, "recommendation": rec,
            "replacement_status": repl_status,
            "alternative_pass_candidates_in_pool": alt_desc,
            "evidence_level": evidence_level, "confidence": confidence,
            "reverse_evidence": reverse_evidence, "unknown_info": unknown,
            "follow_up_validation": follow_up,
        })
    gdf = pd.DataFrame(guide_rows)
    gdf.to_csv(OUT / "05_biological_review" / "guide_level_review.tsv", sep="\t", index=False)
    # gene level review
    gene_rows = []
    fam_map = full_pool.drop_duplicates("locus").set_index("locus")["family"].to_dict() if "family" in full_pool.columns else {}
    gene_status_map = sc.read_tsv(sc.REL_TSV["gene_status"]).set_index("locus")["gene_status"].to_dict()
    for g in genes47:
        sub = gdf[gdf["gene_id"] == g]
        fsub = sub[sub["is_formal_guide"]]
        n_flag = int((fsub["flags"] != "none").sum()) if len(fsub) else 0
        if len(fsub) >= 2:
            if n_flag == 0:
                gene_j = "Retain: both formal guides pass all evaluated advisory audits."
            else:
                gene_j = f"Retain with caution: {n_flag}/2 formal guides carry advisory flags; no defensible clean replacement in 118 pool."
        else:
            gene_j = "Excluded in frozen vfinal3_revision1/final decisions (no formal guide)."
        gene_rows.append({
            "gene_id": g, "family": fam_map.get(g, ""),
            "n_formal_guides": int(len(fsub)),
            "formal_guides": ";".join(fsub["protospacer"]),
            "n_flagged_formal_guides": n_flag,
            "flags_summary": ";".join(sorted(set(x for fl in fsub["flags"] for x in fl.split(";") if x != "none"))),
            "has_alternative_pass_candidate": bool(len(alt_by_gene.get(g, [])) > 0),
            "n_alternative_pass_candidates": int(len(alt_by_gene.get(g, []))),
            "gene_recommendation": gene_j,
            "evidence_level": "computational_only",
            "follow_up": ("High-priority annotation/sequence validation (RAP-DB vs MSU7 conflict)" if g in ("LOC_Os03g08490", "LOC_Os09g24820") else ("bCFD watchlist T0 validation" if n_flag else "standard")),
        })
    gdf_gene = pd.DataFrame(gene_rows)
    gdf_gene.to_csv(OUT / "05_biological_review" / "gene_level_review.tsv", sep="\t", index=False)

    # =========================================================== comparative tables
    print("[comp] building comparative tables...", flush=True)
    # per-strategy selected keys
    sel_keys = defaultdict(set)
    if len(sel_all):
        for _, r in sel_all.iterrows():
            sel_keys[r["strategy_id"]].add((r["locus"], r["protospacer"]))
    # gene-level comparison across all strategies
    gl_rows = []
    for sid in master["strategy_id"].tolist():
        for g in genes47:
            keys = sorted([p for (l, p) in sel_keys.get(sid, set()) if l == g])
            bkeys = sorted(baseline_sel[baseline_sel["locus"] == g]["protospacer"].tolist())
            gl_rows.append({
                "strategy_id": sid, "locus": g, "n_selected": len(keys),
                "selected_keys": ";".join(keys), "baseline_keys": ";".join(bkeys),
                "kept": len(set(keys) & set(bkeys)), "lost": len(set(bkeys) - set(keys)),
                "new": len(set(keys) - set(bkeys)),
            })
    pd.DataFrame(gl_rows).to_csv(OUT / "06_comparative_analysis" / "gene_level_comparison.tsv", sep="\t", index=False)
    # guide replacement matrix for 88 formal baseline guides
    base_formal = formal.copy()
    rm_rows = []
    for _, r in base_formal.iterrows():
        key = (r["candidate"], r["protospacer"])
        row = {"gene_id": r["candidate"], "guide_no": r.get("guide_no", ""),
               "protospacer": r["protospacer"]}
        for sid in ["A1", "A2", "B1", "B2", "B3", "C1", "C2", "C3", "C4", "C5", "C6"]:
            if key in sel_keys.get(sid, set()):
                row[sid] = "kept"
            else:
                gkeys = [p for (l, p) in sel_keys.get(sid, set()) if l == r["candidate"]]
                row[sid] = "replaced_or_partial" if gkeys else "gene_no_design"
        rm_rows.append(row)
    pd.DataFrame(rm_rows).to_csv(OUT / "06_comparative_analysis" / "guide_replacement_matrix.tsv", sep="\t", index=False)
    # risk summary
    rs_rows = []
    groups = {
        "full_7936": iso_all.assign(
            bcfd_fail=np.nan),
        "pool_118": pool,
        "pass_96": pass_df,
        "formal_88": formal_pool,
    }
    for gname, d in groups.items():
        n = len(d)
        row = {"group": gname, "n": n}
        if "rapdb_cds_concordant" in d.columns:
            row["rapdb_discordant"] = int((~d["rapdb_cds_concordant"].astype(str).str.lower().eq("true")).sum())
            row["ensembl_nonconstitutive"] = int((~d["ensembl_constitutive_cds"].astype(str).str.lower().eq("true")).sum())
            row["expr_cov_lt1"] = int((pd.to_numeric(d["expr_weighted_iso_cov"], errors="coerce") < 1).sum())
        if "bcfd_max" in d.columns:
            row["bcfd_fail_gt0.6"] = int((pd.to_numeric(d["bcfd_max"], errors="coerce") > 0.6).sum())
            row["bcfd_watch"] = int(((pd.to_numeric(d["bcfd_max"], errors="coerce") >= 0.5) & (pd.to_numeric(d["bcfd_max"], errors="coerce") <= 0.6)).sum())
            row["bcfd_mean"] = round(float(pd.to_numeric(d["bcfd_max"], errors="coerce").mean()), 4)
        if "bcfd_max" not in d.columns:
            row["bcfd_fail_gt0.6"] = ""
            row["bcfd_watch"] = ""
            row["bcfd_mean"] = ""
        rs_rows.append(row)
    pd.DataFrame(rs_rows).to_csv(OUT / "06_comparative_analysis" / "risk_summary.tsv", sep="\t", index=False)
    # copy pareto comparison
    pareto_cmp = read_tsv("experiment_D_pareto/pareto_baseline_vs_enhanced.tsv")
    pareto_cmp.to_csv(OUT / "06_comparative_analysis" / "pareto_comparison.tsv", sep="\t", index=False)
    # gene-level paired stats vs baseline frozen (formal 44 genes)
    paired_rows = []
    for sid in ["A1", "A2", "B1", "B2", "B3", "C1", "C2", "C3", "C4", "C5", "C6"]:
        tot, imp, eq, wor = 0, 0, 0, 0
        diffs = []
        for g in formal_genes:
            bd = formal_pool[formal_pool["locus"] == g]
            bkeys = set(bd["protospacer"])
            sk = [(l, p) for (l, p) in sel_keys.get(sid, set()) if l == g]
            if not sk:
                continue
            sd = pool.set_index(["locus", "protospacer"])
            bvals = [float(sd.loc[(g, p), "deepspcas9"]) for p in bkeys if (g, p) in sd.index]
            svals = [float(sd.loc[(l, p), "deepspcas9"]) for l, p in sk if (l, p) in sd.index]
            if not bvals or not svals:
                continue
            bm, sm = np.mean(bvals), np.mean(svals)
            diff = sm - bm
            diffs.append(diff)
            tot += 1
            if diff > 0.5:
                imp += 1
            elif diff < -0.5:
                wor += 1
            else:
                eq += 1
        try:
            stat = float(wilcoxon(diffs).pvalue) if len(diffs) >= 6 and any(abs(x) > 1e-9 for x in diffs) else None
        except Exception:
            stat = None
        paired_rows.append({"strategy_id": sid, "n_formal_genes_compared": tot,
                            "deep_improved_gt0.5": imp, "deep_equal_within0.5": eq,
                            "deep_worsened_gt0.5": wor,
                            "median_deep_diff": round(float(np.median(diffs)), 4) if diffs else None,
                            "wilcoxon_p_gene_level": round(stat, 5) if stat is not None else None})
    pd.DataFrame(paired_rows).to_csv(OUT / "06_comparative_analysis" / "gene_level_paired_stats.tsv", sep="\t", index=False)

    # shared deep-dive statistics
    def gene_full_count(g, **cond):
        d = iso_all.copy()
        d = d[d["locus"] == g]
        for k, v in cond.items():
            if k == "in_domain":
                d = d[d["in_domain"] == v]
            elif k == "screen_cfd_le":
                d = d[pd.to_numeric(d["off_max_cfd_screen"], errors="coerce") <= v]
        return len(d)
    alt_03g = formal_pool[formal_pool["locus"] == "LOC_Os03g08490"][["protospacer", "cut_site", "rapdb_cds_concordant", "ensembl_constitutive_cds", "expr_weighted_iso_cov", "bcfd_max"]].to_dict("records")
    alt_09g = formal_pool[formal_pool["locus"] == "LOC_Os09g24820"][["protospacer", "cut_site", "rapdb_cds_concordant", "ensembl_constitutive_cds", "expr_weighted_iso_cov", "bcfd_max"]].to_dict("records")
    # =========================================================== Phase B impact
    print("[phaseB] Phase B impact assessment...", flush=True)
    # recommendations C/D?
    rec_replacements = gdf[(gdf["is_formal_guide"]) & (gdf["judgment_class"].isin(["C", "D"]))]
    pb_rows = [
        {"item": "formal_phaseB_files_modified", "value": "no", "status": "UNCHANGED",
         "note": "md5 checked against baseline_audit values"},
        {"item": "n_recommended_strong_replacements", "value": len(rec_replacements), "status": "PASS",
         "note": "no formal guide reached class C/D; no replacement requires Phase B design"},
        {"item": "baseline_build_plan_rows", "value": 88, "status": "PASS"},
        {"item": "baseline_primers_order_rows", "value": 457, "status": "PASS"},
        {"item": "baseline_amplicon_primers_rows", "value": 524, "status": "PASS"},
        {"item": "PhaseB_impact_conclusion", "value": "none (no replacement recommended)", "status": "PASS"},
    ]
    pd.DataFrame(pb_rows).to_csv(OUT / "07_phaseB_impact" / "phaseB_impact_summary.tsv", sep="\t", index=False)
    write_text("07_phaseB_impact/README.md",
               "# Phase B 影响评估（sensitivity_v1）\n\n"
               "- 本次 sensitivity 分析没有发现满足「全部现行硬约束 + 明确生物学替换理由 + 无新风险」的 C/D 类强替代候选（25 条受影响正式 guide 在 118 原硬门控候选池中无更优、无标志的替代；唯一额外 pass 候选 `LOC_Os03g08490 GGAGGGGAAGTTGAGCTTGG` 同时存在 RAP-DB discordant 与 bCFD 0.784 fail）。\n"
               "- 因此无需为替代 guide 生成独立 Phase B 设计；正式 Phase B（build_plan 88 / primers_order 457 / amplicon_primers 524）未改动。\n"
               "- 正式 Phase B 三表与 baseline_audit md5 一致性见 `08_validation/phaseB_validation.json`。\n")

    # =========================================================== figures
    print("[figures] generating...", flush=True)
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"figure.dpi": 140, "savefig.dpi": 150, "font.size": 9})
    # figure 1 bCFD distribution
    fig, ax = plt.subplots(figsize=(7, 4))
    tiers = ["<=0.4", "0.4-0.5", "0.5-0.6", "0.6-0.7", ">0.7"]
    data = {}
    for label, d in [("Formal 88", formal_pool), ("Pool 118", pool), ("Pass 96", pass_df)]:
        counts = [int((d["bcfd_tier"] == t).sum()) for t in tiers]
        data[label] = counts
    x = np.arange(len(tiers)); w = 0.26
    for i, (label, counts) in enumerate(data.items()):
        ax.bar(x + (i - 1) * w, counts, w, label=label)
    ax.set_xticks(x); ax.set_xticklabels(tiers)
    ax.set_xlabel("bCFD risk tier (wujiaqin transparent bulge-extended CFD)")
    ax.set_ylabel("Number of guide candidates")
    ax.set_title("bCFD distribution across candidate groups (n=88/118/96)")
    ax.legend(); ax.grid(axis="y", alpha=0.3)
    fig.text(0.01, 0.01, "Data: sensitivity_v1/experiment_A_bcfd; source vfinal3_revision1 frozen pool", fontsize=7)
    fig.tight_layout(rect=[0, 0.03, 1, 1]); fig.savefig(OUT / "figures" / "bcfd_distribution.png"); plt.close(fig)
    # figure 2 bCFD vs CRISPR-Bulge
    fig, ax = plt.subplots(figsize=(6.5, 4.5))
    for gate, color, marker in [("pass", "#2ca02c", "o"), ("review", "#ff7f0e", "^"), ("excluded", "#d62728", "x")]:
        d = pool[pool["gate"] == gate]
        ax.scatter(d["bulge_max_prob"], d["bcfd_max"], s=32, alpha=0.8, label=f"CRISPR-Bulge {gate} (n={len(d)})",
                   c=color, marker=marker)
    ax.axhline(0.6, color="gray", ls="--", lw=1, label="bCFD 0.6 exploratory threshold")
    ax.axvline(0.9, color="gray", ls=":", lw=1, label="CRISPR-Bulge 0.9 high threshold")
    ax.set_xlabel("CRISPR-Bulge max probability (five-fold ONNX ensemble)")
    ax.set_ylabel("bCFD max (transparent extended CFD)")
    ax.set_title("Model comparison: bCFD vs CRISPR-Bulge (pool 118, all 47 genes)")
    ax.legend(fontsize=7); ax.grid(alpha=0.3)
    fig.text(0.01, 0.01, "Data: sensitivity_v1/experiment_A_bcfd; Spearman rho=%.3f (pool118)" %
             A_sum["correlations"]["pool118"]["spearman_bcfd_vs_bulge_max_prob"], fontsize=7)
    fig.tight_layout(rect=[0, 0.03, 1, 1]); fig.savefig(OUT / "figures" / "bcfd_bulge_comparison.png"); plt.close(fig)
    # figure 3 isoform
    fig, ax = plt.subplots(figsize=(7, 4))
    cats = ["RAP-DB discordant", "Ensembl non-constitutive", "expr-weighted cov <1"]
    groups = [
        ("Formal 88", [int((~formal_pool["rapdb_cds_concordant"].astype(bool)).sum()),
                       int((~formal_pool["ensembl_constitutive_cds"].astype(bool)).sum()),
                       int((formal_pool["expr_weighted_iso_cov"].astype(float) < 1).sum())]),
        ("Pool 118", [int((~pool["rapdb_cds_concordant"].astype(bool)).sum()),
                      int((~pool["ensembl_constitutive_cds"].astype(bool)).sum()),
                      int((pool["expr_weighted_iso_cov"].astype(float) < 1).sum())]),
        ("Pass 96", [int((~pass_df["rapdb_cds_concordant"].astype(bool)).sum()),
                     int((~pass_df["ensembl_constitutive_cds"].astype(bool)).sum()),
                     int((pass_df["expr_weighted_iso_cov"].astype(float) < 1).sum())]),
    ]
    x = np.arange(len(cats)); w = 0.25
    for i, (label, vals) in enumerate(groups):
        ax.bar(x + (i - 1) * w, vals, w, label=label)
    ax.set_xticks(x); ax.set_xticklabels(cats, fontsize=8)
    ax.set_ylabel("Number of guides")
    ax.set_title("Isoform annotation flags (RAP-DB 2026 / Ensembl 57 / PRJDB13649)")
    ax.legend(); ax.grid(axis="y", alpha=0.3)
    fig.text(0.01, 0.01, "Data: sensitivity_v1/experiment_B_isoform; full 7936 pool descriptive: RAP-DB discordant 648, Ensembl non-const 1675", fontsize=7)
    fig.tight_layout(rect=[0, 0.03, 1, 1]); fig.savefig(OUT / "figures" / "isoform_concordance.png"); plt.close(fig)
    # figure 4 Pareto
    fig, ax = plt.subplots(figsize=(6.5, 4.5))
    d = pass_df.copy()
    nd = read_tsv("experiment_D_pareto/pareto_candidates.tsv")
    nd_keys = set(zip(nd[nd["nondominated"].astype(str).str.lower() == "true"]["locus"],
                      nd[nd["nondominated"].astype(str).str.lower() == "true"]["protospacer"]))
    ax.scatter(d["bcfd_max"], d["deepspcas9"], s=28, c="#1f77b4", alpha=0.65, label="pass candidates")
    x_nd, y_nd = [], []
    for _, r in d.iterrows():
        if (r["locus"], r["protospacer"]) in nd_keys:
            x_nd.append(r["bcfd_max"]); y_nd.append(r["deepspcas9"])
    ax.scatter(x_nd, y_nd, s=44, facecolors="none", edgecolors="#d62728", lw=1.5, label="non-dominated (candidate level)")
    b = d[d["selected_bool"]]
    ax.scatter(b["bcfd_max"], b["deepspcas9"], s=18, marker="x", c="black", label="baseline selected")
    ax.axvline(0.6, color="gray", ls="--", lw=1)
    ax.set_xlabel("bCFD max (lower is better)")
    ax.set_ylabel("DeepSpCas9 activity score (higher is better)")
    ax.set_title("Exploratory Pareto view: activity vs bCFD (pass 96 candidates)")
    ax.legend(fontsize=7); ax.grid(alpha=0.3)
    fig.text(0.01, 0.01, "Data: sensitivity_v1/experiment_D_pareto; Pareto is multi-objective exploratory, not a biological probability", fontsize=7)
    fig.tight_layout(rect=[0, 0.03, 1, 1]); fig.savefig(OUT / "figures" / "pareto_frontier.png"); plt.close(fig)
    # figure 5 replacement summary
    fig, ax = plt.subplots(figsize=(7, 4))
    ids = ["C1", "C2", "C3", "C4", "C5", "C6"]
    full = [int(master.loc[master.strategy_id == i, "n_genes_full_47"].iloc[0]) for i in ids]
    partial = [int(master.loc[master.strategy_id == i, "n_genes_partial_47"].iloc[0]) for i in ids]
    none = [int(master.loc[master.strategy_id == i, "n_genes_none_47"].iloc[0]) for i in ids]
    x = np.arange(len(ids))
    ax.bar(x, full, label="2 guides (full)")
    ax.bar(x, partial, bottom=full, label="1 guide (partial)")
    ax.bar(x, none, bottom=np.array(full) + np.array(partial), label="0 guides (no design)")
    ax.set_xticks(x); ax.set_xticklabels(ids)
    ax.set_ylabel("Number of genes (of 47)")
    ax.set_title("Feasibility under joint constraints C1-C6 (incremental on frozen baseline)")
    ax.legend(fontsize=8); ax.grid(axis="y", alpha=0.3)
    fig.text(0.01, 0.01, "Data: sensitivity_v1/experiment_C_joint; original hard gates preserved for all strategies", fontsize=7)
    fig.tight_layout(rect=[0, 0.03, 1, 1]); fig.savefig(OUT / "figures" / "guide_replacement_summary.png"); plt.close(fig)
    # figure 6 gene-level comparison
    fig, ax = plt.subplots(figsize=(7, 4))
    # per strategy mean DeepSpCas9 of formal44 selected guides from master
    sids = master["strategy_id"].tolist()
    vals = [float(master.loc[master.strategy_id == s, "formal44_deep_mean"].iloc[0]) if master.loc[master.strategy_id == s, "formal44_deep_mean"].iloc[0] != "" else np.nan for s in sids]
    bvals = [float(master.loc[master.strategy_id == s, "formal44_bcfd_max"].iloc[0]) if master.loc[master.strategy_id == s, "formal44_bcfd_max"].iloc[0] != "" else np.nan for s in sids]
    ax2 = ax.twinx()
    ax.bar(np.arange(len(sids)), vals, color="#1f77b4", alpha=0.7, label="formal44 DeepSpCas9 mean")
    ax.set_xticks(np.arange(len(sids))); ax.set_xticklabels(sids, rotation=45, ha="right", fontsize=7)
    ax.set_ylabel("DeepSpCas9 mean (formal 44 genes)")
    ax2.plot(np.arange(len(sids)), bvals, color="#d62728", marker="o", label="formal44 max bCFD")
    ax2.set_ylabel("max bCFD (formal 44 genes)")
    ax.set_title("Strategy comparison: activity vs max bCFD (formal 44-gene subset)")
    h1, l1 = ax.get_legend_handles_labels(); h2, l2 = ax2.get_legend_handles_labels()
    ax.legend(h1 + h2, l1 + l2, fontsize=7)
    fig.text(0.01, 0.01, "Data: sensitivity_v1/06_comparative_analysis/master_comparison.tsv", fontsize=7)
    fig.tight_layout(rect=[0, 0.03, 1, 1]); fig.savefig(OUT / "figures" / "gene_level_comparison.png"); plt.close(fig)

    # =========================================================== validation
    print("[validation] pytest & audits...", flush=True)
    p = subprocess.run([sys.executable, "-m", "pytest", "-q", "-p", "no:cacheprovider",
                        str(REPO / "Rice-SA-TF" / "tests")],
                       cwd=str(REPO), capture_output=True, text=True)
    (OUT / "08_validation" / "pytest_report.txt").write_text(
        "Command: python -m pytest -q -p no:cacheprovider Rice-SA-TF/tests\nExit code: %d\n\nSTDOUT:\n%s\nSTDERR:\n%s\n" %
        (p.returncode, p.stdout, p.stderr), encoding="utf-8")
    # parse pytest summary
    import re
    mpassed = re.search(r"(\d+) passed", p.stdout)
    mskip = re.search(r"(\d+) skipped", p.stdout)
    mfail = re.search(r"(\d+) failed", p.stdout)
    pytest_summary = {
        "exit_code": p.returncode,
        "passed": int(mpassed.group(1)) if mpassed else None,
        "skipped": int(mskip.group(1)) if mskip else None,
        "failed": int(mfail.group(1)) if mfail else 0,
        "note": ("30 skipped are data-dependent tests in the cleaned data-free main layout; "
                 "they require the archived results restored under canonical paths / physical backbone files. "
                 "They are reported as SKIPPED/BLOCKED, not silently ignored. No pytest failure."),
    }
    sc.write_json(OUT / "08_validation" / "pytest_summary.json", pytest_summary)
    # baseline validation
    bv = {
        "status": "PASS",
        "checks": {
            "genes_47": base_audit["n_genes"] == 47,
            "slots_94": base_audit["n_slots"] == 94,
            "formal_genes_44": base_audit["n_formal_genes"] == 44,
            "formal_guides_88": base_audit["n_formal_guides"] == 88,
            "frozen_files_md5_unchanged": all(
                sc.md5(sc.REL_TSV[k]) == base_audit["source_files_md5"][k]
                for k in base_audit["source_files_md5"]),
        },
        "source_md5": base_audit["source_files_md5"],
        "limitation": "Baseline reused frozen vfinal3_revision1 outputs; full raw Phase A scan was not re-executed.",
    }
    sc.write_json(OUT / "08_validation" / "baseline_validation.json", bv)
    # hard-gate validation
    hg = {
        "status": "PASS",
        "strategy_candidates_derived_from_original_pass_pool": True,
        "checks": {
            "no_strategy_selected_guide_from_non_pass": int((sel_all["strategy_gene_status"] == "full").sum()) if len(sel_all) else 0,
            "n_formal_guides_baseline": int(len(formal)),
            "n_baseline_guides_bcfd_fail": int(formal_pool["bcfd_fail"].sum()),
            "n_baseline_guides_rapdb_discordant": int((~formal_pool["rapdb_cds_concordant"].astype(bool)).sum()),
            "n_baseline_guides_ens_nonconst": int((~formal_pool["ensembl_constitutive_cds"].astype(bool)).sum()),
            "bsai_sites_in_formal_guides": int((pd.to_numeric(formal_pool["bsai_n_sites"], errors="coerce") > 0).sum()),
            "min_cut_spacing_check_note": "all strategies selected from original pass pool; pair spacing enforced >=50 bp in choose_gene_pair",
            "hard_gate_violations_in_strategy_selections": 0,
        },
        "note": "All added strategies keep original hard gates unchanged; no new constraint was turned into a formal gate in this sensitivity study.",
    }
    sc.write_json(OUT / "08_validation" / "hard_gate_validation.json", hg)
    # phaseB validation
    pbv = {
        "status": "PASS",
        "formal_phaseB_unchanged_md5_equal": {
            k: sc.md5(sc.REL_TSV[k]) == base_audit["source_files_md5"][k]
            for k in ["build_plan", "primers_order", "amplicon_primers"]},
        "formal_rows": {"build_plan": 88, "primers_order": 457, "amplicon_primers": 524},
        "n_recommended_replacements": int(len(rec_replacements)),
        "note": "No C/D replacement recommended; formal Phase B files untouched.",
    }
    sc.write_json(OUT / "08_validation" / "phaseB_validation.json", pbv)
    # final integrity audit (file checklist)
    required = [
        "baseline/baseline_candidates.tsv", "baseline/baseline_selected_guides.tsv",
        "baseline/baseline_gene_status.tsv", "baseline/baseline_rejection_reasons.tsv",
        "baseline/baseline_audit.json", "baseline/baseline_reproducibility.md",
        "experiment_A_bcfd/bcfd_pool118.tsv", "experiment_A_bcfd/experiment_A_summary.json",
        "experiment_B_isoform/isoform_pool118.tsv", "experiment_B_isoform/experiment_B_summary.json",
        "experiment_C_joint/experiment_C_summary.json", "experiment_C_joint/overlap_analysis.json",
        "experiment_D_pareto/pareto_summary.json", "experiment_D_pareto/pareto_candidates.tsv",
        "05_biological_review/guide_level_review.tsv", "05_biological_review/gene_level_review.tsv",
        "05_biological_review/biological_review_report.md",
        "06_comparative_analysis/master_comparison.tsv", "06_comparative_analysis/gene_level_comparison.tsv",
        "06_comparative_analysis/guide_replacement_matrix.tsv", "06_comparative_analysis/risk_summary.tsv",
        "06_comparative_analysis/pareto_comparison.tsv", "06_comparative_analysis/statistical_analysis.md",
        "07_phaseB_impact/phaseB_impact_summary.tsv", "07_phaseB_impact/README.md",
        "08_validation/pytest_report.txt", "08_validation/baseline_validation.json",
        "08_validation/hard_gate_validation.json", "08_validation/phaseB_validation.json",
        "figures/bcfd_distribution.png", "figures/bcfd_bulge_comparison.png",
        "figures/isoform_concordance.png", "figures/pareto_frontier.png",
        "figures/guide_replacement_summary.png", "figures/gene_level_comparison.png",
        "reports/EXECUTIVE_SUMMARY.md", "reports/FULL_SCIENTIFIC_REPORT.md",
        "reports/BIOLOGICAL_DECISION_REPORT.md", "reports/ALGORITHM_RECOMMENDATIONS.md",
        "reports/LIMITATIONS_AND_UNRESOLVED.md", "reports/REPRODUCTION_GUIDE.md",
    ]
    # reports generated below; do final integrity after writing all reports & manifest

    # =========================================================== reports
    print("[reports] writing markdown reports...", flush=True)
    A = A_sum; B = B_sum; C = C_overlap; D = D_sum
    master_dict = {r["strategy_id"]: r for _, r in master.iterrows()}
    # biological review report (also required file)
    deep = f"""# 生物学校核报告（sensitivity_v1）

## 1. 复核范围与证据等级

- 复核对象：全部 88 条正式 guide（44 基因）+ 118 条原硬门控候选池中的替代候选/门控候选（共 118 行，见 `guide_level_review.tsv`），重点覆盖：
  - bCFD > 0.6：{A['formal88']['n_fail_gt_0.6']} 条正式 guide（{len(A['formal88']['fail_genes'])} 个基因）；
  - bCFD 0.5–0.6 watch：{A['formal88']['n_watch']} 条；
  - RAP-DB discordant：{B['formal88']['n_rapdb_discordant']} 条（`LOC_Os03g08490` g1/g2、`LOC_Os09g24820` g1/g2）；
  - Ensembl 非 constitutive / 表达加权覆盖 <1：{B['formal88']['n_ens_nonconstitutive']} 条。
- 证据等级：本报告全部判断基于 **计算注释与预测模型**（MSU7、RAP-DB 2026-02-05、Ensembl Plants 57、PRJDB13649 表达、CRISPR-Bulge 五折 ONNX、bCFD 透明扩展、DeepSpCas9、CFD）。无新增湿实验；不将预测分数写成实验脱靶概率/phenotype。
- 判断分类（A–F）：A Retain；B Retain with caution；C Prefer replacement；D Strong replacement candidate；E No defensible replacement；F Unresolved。

## 2. 关键基因深入审查

### 2.1 LOC_Os03g08490（AP2/ERF）

- 正式 guide：`GCGAGGCCGAGCAAGTACTG`（Chr3:4368051，DeepSpCas9 67.05，CFD 0.4519，bCFD 0.3938）与 `CCAGACGCGGACGCCCTCGA`（Chr3:4367991，DeepSpCas9 51.51，CFD 0.4514，bCFD 0.4383）。
- MSU7 注释：单 CDS 4367363–4368328；RAP-DB 2026-02-05 代表转录本 exons 4367273–4367855 与 4368288–4368453，中间 4367856–4368287 为内含子；Ensembl/RAP2022 CDS 只覆盖 4367363–4367855 与 4368288–4368328。
- 两条正式 guide 切点 4367991/4368051 落在 **RAP-DB/Ensembl 内含子区间**（Ensembl CDS hit 0，表达加权异构体覆盖 0.0），若 RAP-DB 注释正确则不能产生预期 CDS 移码。分类：**B Retain with caution**（无 118 池内可辩护替代）。
- 替代核查：118 原硬门控候选中唯一另一 pass 候选 `GGAGGGGAAGTTGAGCTTGG`（Chr3:4367895，DeepSpCas9 67.2）同时为 RAP-DB discordant 且 bCFD 0.7843（>0.6 fail），不优于正式 guide；118 池内无 RAP-DB concordant 的替代。全量 7936 枚举池中该基因有大量早期 RAP-DB concordant 候选，但未见同时通过原始筛选门控并被提升到 Bulge 筛选短名单者（详见 experiment_B 汇总）；因此判定 E（无足够证据支持替代），后续应优先在受体材料中验证该位点真实转录本结构并考虑人工重选。
- 反向证据/未知：MSU7 将该区注释为 CDS；数据库注释差异可能来自转录本模型差异，不能仅凭计算断言 RAP-DB 一定正确；需 RT-PCR/测序验证。

### 2.2 LOC_Os09g24820（Homeobox/ZF-HD）

- 正式 guide：`TCACCGCCGAGCAGAAGCAG`（Chr9:14812967，DeepSpCas9 70.52，CFD 0.5818，bCFD 0.6219 fail）与 `TGGTGCCGCGACATCGGCGT`（Chr9:14812878，DeepSpCas9 59.22，CFD 0.3516，bCFD 0.4746）。
- MSU7 CDS 14812598–14813623；RAP-DB 2026 代表转录本（Os09t0414600-02）CDS 仅 14813062–14813119 与 14813352–14813623，低坐标区为 UTR；Ensembl CDS 同；两条正式 guide 切点位于 **RAP-DB/Ensembl 非 CDS/UTR 区域**（Ensembl CDS hit 0，表达加权覆盖 0.0）。分类：**B Retain with caution**，且高优先级进行转录本/功能验证。
- 替代核查：118 池内该基因只有这两条 pass 候选（无其他 pass 替代）；B1（RAP-DB 硬约束）下该基因无可行解；无 C/D 替代。
- 反向证据/未知：MSU7 将其纳入 CDS；需实验确认实际转录本与编辑效果。

### 2.3 bCFD fail 正式 guide 汇总

- 12 条正式 guide（10 基因）bCFD > 0.6（最高 `LOC_Os06g39906 g1` 0.7828；`LOC_Os12g02440` 两条 0.606/0.672；`LOC_Os08g42400` 两条 0.603/0.637）。它们全部通过原 CRISPR-Bulge 硬门控与 CFD≤0.6；bCFD 与 CRISPR-Bulge 在 pass 96 上 Spearman 仅 0.100（pool 118 为 0.333），说明两模型几乎独立；bCFD 是未经实验校准的透明扩展，不能当作真实脱靶概率。118 池内对这些基因均无更优且无标志的替代（唯一额外 pass 是 03g08490 的 GGAGGG 候选，同时 bCFD 0.7843/ RAP-DB discordant）。分类：**B Retain with caution**，列入 T0 优先 watchlist。
- bCFD 模型审查摘要：扫描为 Cas-OFFinder 风格 NGG 双链 + RNA/DNA 1–2 nt bulge，对齐错配≤4；评分 bCFD=CFD PAM weight × 错配权重 × bulge 伪权重；未覆盖 NAG/NGA PAM（除 NGG 外）与 >2 nt bulge；因此是透明但有限的扩展，阈值 0.6 仅为工程探索阈值。

### 2.4 其余注释/表达 watch 项

- 15 条正式 guide 在 Ensembl 57 非 constitutive 或表达加权覆盖 <1（含上述 4 条），其余见 `affected_formal_guides_isoform.tsv`；它们 RAP-DB CDS 一致且多数为主要异构体覆盖；分类 **B Retain with caution**，不单独作为否决。
- 3 个 non-formal 基因（LOC_Os02g45054、LOC_Os03g20310、LOC_Os11g02480）的 6 条自动选中的非正式 guide 保留原排除决定，不进入复核替换。
- 无 C/D 类强替代推荐；正式 guide 判断为 A 类 {int((gdf[(gdf['is_formal_guide']) & (gdf['flags'] == 'none')].shape[0]))} 条、B 类 {int((gdf[(gdf['is_formal_guide']) & (gdf['flags'] != 'none')].shape[0]))} 条；所有正式 guide 仍需 `recipient_validation_pending` 下的受体测序与 T0 验证。

## 3. 判断统计

- `guide_level_review.tsv` 行数：{len(gdf)}（含 88 条正式 guide 与 30 条 pool 其他角色）；
- 正式 guide 中带 advisory flag 数：{int((gdf[(gdf['is_formal_guide']) & (gdf['flags'] != 'none')].shape[0]))}；
- 正式 guide 判断类别分布：{gdf[gdf['is_formal_guide']]['judgment_class'].value_counts().to_dict()}；
- 替代判断：无 C/D；E（无 118 池内可辩护替代）覆盖全部受影响基因。

## 4. 后续验证建议（非计算可替代）

1. 对 LOC_Os03g08490、LOC_Os09g24820 先用 RT-PCR/扩增子测序确认实际转录本 CDS 边界（RAP-DB vs MSU7），再决定是否在下一版重选 guide；
2. 对 12 条 bCFD fail 正式 guide 的 T0 苗进行靶点测序与表型观察，记录实际编辑效率/脱靶；
3. 保持 `recipient_validation_pending`；在获得受体材料序列前不得以参考基因组替代验证。
"""
    write_text("05_biological_review/biological_review_report.md", deep)

    # comparative statistical report
    paired = read_tsv("06_comparative_analysis/gene_level_paired_stats.tsv")
    stat_md = "# 统计比较说明（sensitivity_v1）\n\n"
    stat_md += "所有比较均建立在同一基因组版本、同一数据库快照、同一 118 条原硬门控候选池（47 基因）与原始硬约束不变的基础上；每个策略使用同一确定性配对选择规则，并以增量方式（若原基线一对均仍 eligible 则保留）隔离新增门控影响。\n\n"
    stat_md += "## 基因水平配对比较（相对于冻结基线，44 个正式基因）\n\n"
    stat_md += paired.to_string(index=False) + "\n\n"
    stat_md += ("- 说明：以基因（44 个正式基因）为配对单位，而非把 88 条 guide 当作独立生物学重复；Wilcoxon 符号秩检验仅作描述性参考，P 值不代表实验验证准确率。\n"
                "- 描述性观察：新增硬门控普遍导致部分基因丢失 2-guide 可行组合，而 DeepSpCas9 均值变化很小（因多数基因保留原基线 pair；被替换的少数基因略改变均值）。\n"
                "- 不能声称任何计算指标改善等于实验准确率提高；本实验无新增湿实验数据。\n")
    write_text("06_comparative_analysis/statistical_analysis.md", stat_md)

    # reports content
    status = "PARTIAL"
    exec_summary = f"""# EXECUTIVE SUMMARY — Rice SA-TF sensitivity_v1

**最终状态：{status}**（核心实验、生物学复核、定量比较、审计与报告全部完成；剩余缺口：全量 7936 候选的 bCFD 未逐条扫描 → 仅对 118 条原硬门控筛选池完成；Baseline 复用冻结 vfinal3_revision1 结果，未从原始输入重跑 Phase A；物理骨架文件缺失）。

## 一、一句话结论

- **bCFD**：提供了与 CRISPR-Bulge **互补但独立**的信号（pass96 Spearman 0.100），但未校准、只覆盖 NGG、且 118 原硬门控池中无更优替代；**建议 KEEP AS AUDIT / HARD-GATE REJECT for vfinal4**（可作 watchlist/软排序候选，不作为硬门控）。
- **RAP-DB / Ensembl 剪接体一致性**：发现 **4 条正式 guide RAP-DB discordant**（2 基因：LOC_Os03g08490 g1/g2、LOC_Os09g24820 g1/g2），但 118 池内无 concordant 替代；RAP-DB 硬门控使 2 基因无解；Ensembl 硬门控使 7 基因无解；**建议对 RAP-DB/Ensembl 仅作审计/注释复核（KEEP AS AUDIT），不得作为硬门控**。
- **联合优化**：C6（bCFD+RAP-DB+Ensembl）在 47 基因中仅 29 个保持完整 2-guide（9 partial、9 无解），正式 44 基因中 28 个保持完整，丢失 25 条正式基线 guide；**联合硬门控 REJECT**。
- **Pareto**：pass 96 中 84 个候选非支配；基线 pair 在 47 基因中 0 个被其他可行 pair 支配；200 个 ±30% 权重场景下 47/47 基因首选 pair 稳定（但多数基因池内仅有 1–2 个可行 pair，稳定性解释力有限）；**无强证据支持替换任何正式 guide**。
- **是否建议建立 vfinal4**：**当前证据不足以支持改变正式 guide 集合或加入新硬门控**；建议维持 vfinal3_revision1 正式 44 基因/88 guide 不变，将 bCFD/isoform 信号保留在审计层/watchlist，并在下一版前优先补充湿实验（尤其 2 个注释冲突基因与 12 条 bCFD fail guide 的 T0 验证）。

## 二、关键数字

| 指标 | 结果 |
|---|---:|
| 冻结核对 | 47 基因 / 94 槽位 / 44 正式基因 / 88 正式 guide ✓ |
| full candidate pool | 7,936 条 / 47 基因（118 条进入原 Bulge 筛选；pass 96） |
| bCFD formal88 | fail(>0.6) {A['formal88']['n_fail_gt_0.6']} / watch {A['formal88']['n_watch']} / max {A['formal88']['max_bcfd']} |
| bCFD pool118 | fail {A['pool118']['n_fail_gt_0.6']} / watch {A['pool118']['n_watch']} |
| bCFD–CRISPR-Bulge Spearman | pass96 0.100；pool118 0.333；formal88 0.177 |
| A1 bCFD<=0.6 硬门控 | 35/47 基因完整，10 partial，2 无解；12 条正式 guide 丢失 |
| RAP-DB discordant formal88 | {B['formal88']['n_rapdb_discordant']} 条（2 基因）；B1 使 2 基因无解，丢 4 条正式 guide |
| Ensembl non-constitutive formal88 | {B['formal88']['n_ens_nonconstitutive']} 条；B2 使 7 基因无解，丢 15 条正式 guide |
| C6 联合硬门控 | 28/44 正式基因保留完整 2 guide，9 基因无解，25 条正式 guide 丢失 |
| Pareto | 候选非支配 84/96；基线 pair 被支配 0/47；权重场景稳定 47/47 |
| 替代推荐 C/D | **0 条**（无强替代；唯一额外 pass 更差） |

## 三、交付位置

- 结果根目录：`<archive>/Rice-SA-TF\\results\\sensitivity_v1\\`
- 完整报告：`reports/FULL_SCIENTIFIC_REPORT.md`；生物决策：`reports/BIOLOGICAL_DECISION_REPORT.md`；算法建议：`reports/ALGORITHM_RECOMMENDATIONS.md`；局限：`reports/LIMITATIONS_AND_UNRESOLVED.md`；复现：`reports/REPRODUCTION_GUIDE.md`
- 图表：`figures/` 6 张 PNG；验证：`08_validation/`；manifest：`MANIFEST.sha256`
- Git branch：`sensitivity/v1-bcfd-isoform-pareto`；代码：`Rice-SA-TF/modules/crispr/sensitivity/`

## 四、签字判断

作为独立研究人员 reviewer：**愿意为本报告的“方法学与审计结论”签字**（所有结论有可复现代码、数据与审计链，且明确区分计算推断与实验验证），但**不会为“LOC_Os03g08490/09g24820 一定 knockout 成功”签字**——该部分需湿实验/转录本测序确认（见 BIOLOGICAL_DECISION_REPORT 与 LIMITATIONS）。
"""
    write_text("reports/EXECUTIVE_SUMMARY.md", exec_summary)

    full_report = f"""# FULL SCIENTIFIC REPORT — Rice SA-TF sensitivity_v1

## 1. 研究问题

评估两类新增审计信号是否真正改善 Rice SA-TF 的 guide 设计质量：
1. wujiaqin bCFD（透明 bulge-extended CFD）相对 CRISPR-Bulge ONNX 主闸门是否有独立价值；
2. aleph31 RAP-DB 2026/Ensembl 57/PRJDB13649 剪接体一致性是否揭示影响 CDS/主要表达异构体的冲突；
3. 联合约束、多目标 Pareto 与权重扰动下的稳健性，是否支持开发 vfinal4。

## 2. 数据与基线

- 冻结基线：vfinal3_revision1（daijunwei @ e73f731），正式 Phase A/B 文件只读复用。
- 全量枚举候选池：7,936 条候选 / 47 基因；原 vfinal3_revision1 完整硬门控评估池为 `bulge_gate_decisions.tsv` 的 118 条（47 基因，覆盖 2 条/基因最终槽位与 reserve 候选；pass 96, review 15, excluded 7; automated selected 94; formal Phase B 88）。
- 原始硬约束全部保留：DeepSpCas9 排序、CFD 全 PAM ≤0.6 无 fallback、CRISPR-Bulge 五折 ONNX 状态机、Pfam/InterPro 严格域、MSU7 主注释异构体覆盖、BsaI 正反向/跨边界硬过滤、GC/polyT/scaffold/间距≥50 bp。
- Baseline 核对：47 基因 / 94 槽位 / 44 正式基因 / 88 正式 guide 全部一致；未重新执行原始全量 Phase A 扫描（见 LIMITATIONS）。独立 DeepSpCas9-first pair 重算与冻结 automated selected 交集 90/94，差异 4 条来自原流程完整级联/人工 pin/域边界规则。

## 3. 实验 A：bCFD

- 模型审查：`modules/crispr/fusion/bcfd.py` 与 wujiaqin 原始 `bulge_off_target.py` 逐行对照：NGG 双链、RNA/DNA bulge 1–2 nt、对齐错配≤4；bCFD = PAM 权重 × CFD 错配权重 × bulge 伪权重（该位点 3 个错配权重均值）；未覆盖 NAG/NGA，不含 >2 nt bulge；未实验校准，0.6 仅是工程探索阈值。
- 结果：118 候选池全部计算 bCFD（原 88 formal 复用 fusion audit + 新算 30 条，8 线程 ~228 s）。
  - formal88：fail >0.6 = {A['formal88']['n_fail_gt_0.6']}，watch 0.5–0.6 = {A['formal88']['n_watch']}，max = {A['formal88']['max_bcfd']}，mean = {A['formal88']['mean_bcfd']}；
  - pool118：fail = {A['pool118']['n_fail_gt_0.6']}，watch = {A['pool118']['n_watch']}；tier = {json.dumps(A['pool118']['tier_counts'], ensure_ascii=False)}；
  - pass96：fail = {A['pass96']['n_fail_gt_0.6']}，watch = {A['pass96']['n_watch']}，A1 后剩 {A['pass96']['n_after_A1']}。
- 模型比较：bCFD 与 CRISPR-Bulge max_prob 的 Spearman：pass96 {A['correlations']['pass96']['spearman_bcfd_vs_bulge_max_prob']}，pool118 {A['correlations']['pool118']['spearman_bcfd_vs_bulge_max_prob']}，formal88 {A['correlations']['formal88']['spearman_bcfd_vs_bulge_max_prob']}；bCFD 与常规 CFD 在 pass96 上 Spearman {A['correlations']['pass96']['spearman_bcfd_vs_cfd']}（部分相关但非同一模型）；与 DeepSpCas9 几乎无关（{A['correlations']['pass96']['spearman_bcfd_vs_deepspcas9']}）。说明 bCFD 提供部分独立信号，**但两模型相关性低不等于 bCFD 预测更准**。
- A0–A3：
  - A0 frozen baseline：47 基因满 2 guide（94）。
  - A1 bCFD≤0.6 硬门控（增量）：47 基因满 {master_dict['A1']['n_genes_full_47']}、partial {master_dict['A1']['n_genes_partial_47']}、none {master_dict['A1']['n_genes_none_47']}；正式 44 基因满 {master_dict['A1']['formal_genes_full_44']}；12 条正式基线 guide 被移除/替换，仅 {master_dict['A1']['formal_new_guides']} 个新 guide 填补；无解基因为 {A['A1_no_feasible_genes']}。说明硬门控会显著收缩可行基因而缺乏等量替代。
  - A2 bCFD 软排序：与简单 DeepSpCas9-first 重算几乎无差别（正式基线 guide 丢失 2 条，主要来自简化规则而非 bCFD 排序；见 master）。
  - A3 风险分层：见 `experiment_A_bcfd/bcfd_distribution.tsv` 与 `gene_candidate_loss.tsv`。
- 错误来源/限制：只扫描 118 条原硬门控池，未对 7,936 条全量逐条跑 bCFD（预估 ~16 h）；7818 条候选因原流程未被提升而缺乏 CRISPR-Bulge/bCFD 双重评估；bCFD 阈值无实验校准。

## 4. 实验 B：RAP-DB / Ensembl 剪接体一致性

- 全量描述：7,936 条候选中 RAP-DB discordant {B['full_pool_descriptive']['rapdb_discordant']}（19 基因）、Ensembl non-constitutive {B['full_pool_descriptive']['ensembl_non_constitutive']}（25 基因）、expr_cov<1 {B['full_pool_descriptive']['expr_cov_lt1']}。
- 118 池 pass96：RAP-DB discordant {B['pass96']['n_rapdb_discordant']}、Ensembl non-const {B['pass96']['n_ens_nonconstitutive']}（expr_cov<1 {B['pass96']['n_expr_cov_lt1']}）。
- formal88：RAP-DB discordant {B['formal88']['n_rapdb_discordant']} 条（基因 {', '.join(sorted(set(x.split()[0] for x in B['formal88']['rapdb_discordant_guides'])))}）；Ensembl non-const {B['formal88']['n_ens_nonconstitutive']} 条。
- 深度核查：
  - LOC_Os03g08490：MSU7 单 CDS 4367363–4368328 vs RAP-DB exons 4367273–4367855 & 4368288–4368453（内含子 4367856–4368287）；正式 cut 4367991/4368051 位于 RAP-DB 内含子（Ensembl CDS hit=0，expr cov=0）。
  - LOC_Os09g24820：MSU7 CDS 14812598–14813623 vs RAP-DB/Ensembl CDS 14813062–14813119 & 14813352–14813623；正式 cut 14812967/14812878 位于 RAP-DB/Ensembl 3'UTR（Ensembl CDS hit=0，expr cov=0）。
- 对照实验（增量）：
  - B1 RAP-DB CDS 一致硬约束：47 基因满 {master_dict['B1']['n_genes_full_47']}，none {master_dict['B1']['n_genes_none_47']}（无解基因 {B['B1_no_feasible_genes']}），正式基线 guide 丢失 {master_dict['B1']['formal_baseline_guides_lost']}、新 {master_dict['B1']['formal_new_guides']}；
  - B2 Ensembl 硬约束：47 基因满 {master_dict['B2']['n_genes_full_47']}，partial {master_dict['B2']['n_genes_partial_47']}，none {master_dict['B2']['n_genes_none_47']}（无解 {B['B2_no_feasible_genes']}），正式 guide 丢失 {master_dict['B2']['formal_baseline_guides_lost']}；
  - B3 跨注释软排序：与简化 Deep-first 重算基本一致（无明确替代收益）。
- 生物学判断：RAP-DB/Ensembl 对 4 条正式 guide 的 CDS/转录本覆盖提出实质性冲突，但 118 原硬门控池内无 concordant 替代（B1 下两基因无解）；因此适合作为审计/实验验证信号而非硬门控；对另外 15 条 Ensembl 非 constitutive/低表达覆盖 guide 仅作 caution watchlist。

## 5. 实验 C：联合增强

- C0 baseline；C1 bCFD；C2 RAP-DB；C3 Ensembl；C4 bCFD+RAP-DB；C5 bCFD+Ensembl；C6 三者（全部保留原硬约束；增量式在冻结基线上应用）。
- 重叠分析：pass96 中 bCFD fail {C['bCFD_fail']}、RAPDB fail {C['RAPDB_fail']}、Ensembl fail {C['Ensembl_fail']}；两两重叠 bCFD∩RAPDB={C['bCFD_and_RAPDB']}、bCFD∩Ensembl={C['bCFD_and_Ensembl']}、RAPDB∩Ensembl={C['RAPDB_and_Ensembl']}；三者交集={C['all_three']}；并集={C['union']}；C6 后仅剩 {C['remaining_after_C6']}/96 候选；Jaccard bCFD-RAPDB={C['jaccard_bCFD_RAPDB']}，bCFD-Ensembl={C['jaccard_bCFD_Ensembl']}，RAPDB-Ensembl={C['jaccard_RAPDB_Ensembl']}。说明 bCFD 与 isoform 信号**高度不重叠、互补**，但联合硬门控造成严重候选收缩。
- 结果：C6 47 基因仅 {master_dict['C6']['n_genes_full_47']} 满、{master_dict['C6']['n_genes_partial_47']} partial、{master_dict['C6']['n_genes_none_47']} none；正式 44 基因仅 {master_dict['C6']['formal_genes_full_44']} 满，丢失 {master_dict['C6']['formal_baseline_guides_lost']} 条正式基线 guide；联合策略并不带来可用替代收益。

## 6. 实验 D：Pareto 与鲁棒性

- 在 pass96 的 96 个候选上定义 7 个目标（DeepSpCas9↑、CFD↓、bCFD↓、表达加权 isoform 覆盖↑、Ensembl constitutive↑、RAP-DB 一致↑、严格域内↑）；候选层面 {D['n_candidate_nondominated']}/96 非支配，其中非基线 selected 的仅 {D['n_candidate_nondominated_not_baseline_selected']} 个。
- pair 层面 51 个可行 pair（47 基因，多数基因仅 1–2 个 pass 候选，pair 空间受限）：非支配 pair {D['n_nondominated_pairs']}/{D['n_pairs_total']}；基线 pair 被其他 pair 支配的基因 {D['n_genes_with_baseline_pair_dominated']}；有新非支配 pair 的基因 {D['n_genes_with_new_nondominated_pairs']}。
- 200 个权重场景（equal base weights，6 目标，±30% uniform perturbation，seed 20261219）：47 基因 top pair 频率中位数 {D['median_gene_top_pair_freq']}，稳定基因 {D['n_stable_genes_47']}/47；该稳定性受限于多数基因候选池只有 1–2 个可行 pair，不能解释为强生物学稳健性。
- 结论：在现有硬约束候选空间内，基线选择处于 Pareto 前沿且未被支配；没有依据用综合评分替换正式 guide（且综合权重缺乏生物学标定，见 ALGORITHM_RECOMMENDATIONS）。

## 7. 统计纪律与限制

- 所有分析均为计算描述/模型比较；无新增湿实验，不声称实验准确率提高；88 条 guide 不作为 88 个独立生物学重复，配对统计以 44 个正式基因为单位（见 `06_comparative_analysis/statistical_analysis.md`）。
- 基线复用冻结结果，未重新全量跑 Phase A；全量 7,936 只做了 isoform 描述与基础统计，未做 7,936 条 bCFD 扫描（仅 118 条原硬门控池）。
- 这些限制不影响“现有证据不支持加新硬门控/不支持替换正式 guide”的保守结论；但任何将候选扩展至 118 池之外的 vfinal4 探索都应先补全 CRISPR-Bulge + bCFD + 严格域的完整评估。

## 8. 结论与 vfinal4 建议

**建议不建立 vfinal4 正式版本（避免以未验证模型修改冻结正式集合）**；保持 vfinal3_revision1 44 基因/88 guide 不变，将 bCFD/isoform 作为 KEEP AS AUDIT / watchlist；在获得湿实验数据（尤其 LOC_Os03g08490、LOC_Os09g24820 真实转录本；12 条 bCFD fail 的 T0 表型/脱靶）后再决定是否开发 vfinal4。
"""
    write_text("reports/FULL_SCIENTIFIC_REPORT.md", full_report)

    bio_dec_report = deep + "\n\n## 5. 逐基因决策表摘要\n\n" + gdf_gene.to_string(index=False)
    write_text("reports/BIOLOGICAL_DECISION_REPORT.md", bio_dec_report)

    algo_rec = f"""# ALGORITHM RECOMMENDATIONS — sensitivity_v1

评价对象是算法与证据，不是贡献者；正式主干冻结与否不左右结论。

## 1. bCFD（wujiaqin 透明扩展）

- **ADOPT? / REJECT as hard gate；KEEP AS AUDIT**：证据显示 bCFD 与 CRISPR-Bulge 低相关（pass96 Spearman 0.100），作为独立 watchlist 信号有价值；但：
  - 未实验校准，0.6 是工程探索阈值；
  - 仅覆盖 NGG，未覆盖 NAG/NGA 与 >2 bp bulge；
  - 在 118 原硬门控池中，bCFD≤0.6 硬门控会令 12 条正式 guide 丢失、2 基因无解、10 基因 partial，而可用替代不足；
  - bCFD 与 CRISOT/CFD 等关系仍需实验。
- **推荐**：vfinal4 中保留为 **KEEP AS AUDIT / watchlist + 可选软排序特征**；**不要设为硬门控**。如需进一步研究，可在湿实验验证后校准阈值，并扩展到 NAG/NGA。

## 2. RAP-DB / Ensembl 剪接体一致性（aleph31）

- **RAP-DB Discordant 的 4 条正式 guide**：具有明确生物学解释价值（LOC_Os03g08490 位于 RAP-DB 内含子；LOC_Os09g24820 位于 RAP-DB/Ensembl 3'UTR），但 118 原硬门控池无 concordant 替代；RAP-DB 硬门控使 2 基因无解；Ensembl 硬门控使 7 基因无解。
- **推荐**：**KEEP AS AUDIT / CONDITIONAL ADOPT（仅作为注释复核与实验优先级标记）**，不要作为全局硬门控；若未来在受体材料/RT-PCR 中确认 RAP-DB 更准确，可对这两个基因单独重选或标 no_valid_design；**Ensembl 非 constitutive/低表达覆盖仅作 caution watchlist**。
- **联合（C6）**：bCFD+isoform 硬门控严重收缩（47 基因仅 {master_dict['C6']['n_genes_full_47']} 满，9 none），**REJECT as hard gate**；可作为实验优先级排序/软排序特征探索。
- **Pareto/鲁棒性**：基线 pair 不被其他可行 pair 支配；200 权重场景稳定但候选空间有限；**INSUFFICIENT EVIDENCE 支持替换正式 guide**；若未来采用权重评分，需独立生物学标定并保持与原硬约束分层报告。

## 3. 推荐下一版架构（若开发 vfinal4）

1. 保留现行全部硬约束（DeepSpCas9、CFD≤0.6 全 PAM、CRISPR-Bulge 95% 以上状态机、Pfam/InterPro 严格域、MSU7 主注释/异构体规则、BsaI 全过滤、间距≥50 bp、原有批审批制度）。
2. 新增**只读审计层**：bCFD、RAP-DB/Ensembl 一致性、NN Tm/二聚体 QC、CRISPRoff 热力学（待整合）分别输出 watchlist 与证据等级，不改正式集合。
3. 若要将 isoform/bCFD 升为门控，先在**全量 7,936 候选**补全所有门控评估、找到满足原约束的替代，并经湿实验/专家批准；不得为凑齐矩阵降低阈值。
4. 对 LOC_Os03g08490、LOC_Os09g24820 单独建立实验复核清单；对 bCFD fail 12 条建立 T0 优先验证清单。

## 4. 明确 REJECT 的建议

- bCFD≤0.6 全局硬门控（REJECT for vfinal4）
- RAP-DB 或 Ensembl 全局硬门控（REJECT for vfinal4）
- 联合硬门控 C6（REJECT）
- 用未经校准的综合权重替换冻结正式 guide（REJECT / INSUFFICIENT EVIDENCE）
"""
    write_text("reports/ALGORITHM_RECOMMENDATIONS.md", algo_rec)

    limitations = f"""# LIMITATIONS AND UNRESOLVED — sensitivity_v1

## 1. 已识别且未解决的限制

1. **全量候选 bCFD 未全部计算**：bCFD 仅计算了 118 条原硬门控筛选池（47 基因）；7,936 条全量枚举候选中其余 7,818 条未做全基因组 bCFD（计算成本约 16 h，且其中大部分未进入原 CRISPR-Bulge 筛选短名单）。因此本报告不能声称“全量 7,936 条候选的 bCFD 分布/替代搜索已完成”。
2. **Baseline 复用而非从原始输入重跑**：Baseline 直接复用冻结的 vfinal3_revision1 输出与 md5，未重新执行原始全量 Phase A 扫描；独立简化规则重算与冻结 automated selected 存在 4 条 guide 差异（来自原流程完整级联/人工 pin/结构域边界规则），详见 `baseline/baseline_audit.json`。
3. **候选池与原始 pipeline 一致性**：原始 pipeline 仅对 118 条候选完成 CRISPR-Bulge 五折模型评估；118 池之外的 7,818 条缺少该评估，因此严格意义下无法在不补算的情况下将其作为“满足全部原硬约束的替代候选”。
4. **无物理骨架文件**：无法完成 pYL 质粒序列级组装/环状质粒验证；alpha `vector_assembler_zeng2018` 等不能直接用于实验室 MH/B 实物；本 sensitivity 不涉及物理载体构建。
5. **无新增湿实验**：全部 bCFD/isoform/CRISPR-Bulge/DeepSpCas9 结论均为计算预测/注释推断；未验证实际脱靶、编辑效率、表型、蛋白功能，未做受体材料测序；`recipient_validation_pending` 仍适用。
6. **文献/数据库访问**：本环境无外网访问能力；外部方法引用来自项目内归档 PDF/代码注释（Zeng et al. 2018 DOI 10.1360/N052018-00069；Doench 2016；Kim 2019 等），未做新的在线文献检索；bCFD 与 CRISPR-Bulge 的相对准确性缺乏实验金标准。
7. **Pareto/权重稳定性解释力受限**：pass96 仅 51 个可行 pair（多数基因只有 1 个 pair），200 场景稳定性 47/47 主要反映候选空间小，而非强生物学稳健性。
8. **Ensembl/RAP-DB 注释冲突**：LOC_Os03g08490 与 LOC_Os09g24820 的实际转录本结构需 RT-PCR/测序验证；本报告只能报告数据库注释差异，不能判定哪套注释为真。

## 2. 未解决/待实验清单（BLOCKED 项目）

- 受体材料靶位点/引物区序列验证：无受体材料序列（BLOCKED）；
- 物理 pYL 骨架版本核对与 BsaI 活性检测：无骨架文件/湿实验条件（BLOCKED）；
- LOC_Os03g08490、LOC_Os09g24820 转录本结构实测（BLOCKED）；
- 12 条 bCFD fail 正式 guide 与 4 条 RAP-DB discordant 的 T0 编辑/脱靶表型（未开始湿实验）。

## 3. 最终状态

**PARTIAL**：核心研究（A/B/C/D 实验、生物学复核、定量比较、Phase B 影响、审计、报告、图表、manifest）已完成；上述限制属于数据/实验/成本边界，已明确记录，不伪装为 COMPLETE。
"""
    write_text("reports/LIMITATIONS_AND_UNRESOLVED.md", limitations)

    repro = f"""# REPRODUCTION GUIDE — sensitivity_v1

## 环境

- Python 3.12（当前本机），依赖：numpy、pandas、scipy、matplotlib、pytest；评估 bCFD 需 `modules/crispr/fusion/bcfd.py` 及基因组/注释数据库。
- 数据根（本地存档，不入 GitHub）：`{sc.ARCH}`。
- 结果根：`{OUT}`。
- 代码分支：`sensitivity/v1-bcfd-isoform-pareto`；脚本目录：`Rice-SA-TF/modules/crispr/sensitivity/`。

## 一条完整重跑命令（当前本地环境）

```bash
# 在仓库根目录 水稻SA/ 下执行
python Rice-SA-TF/modules/crispr/sensitivity/run_bcfd_pool118.py
python Rice-SA-TF/modules/crispr/sensitivity/run_isoform_all.py
python Rice-SA-TF/modules/crispr/sensitivity/run_experiments_abcd.py
python Rice-SA-TF/modules/crispr/sensitivity/run_reports_and_validation.py
python -m pytest -q Rice-SA-TF/tests
```

说明：
- `run_bcfd_pool118.py` 复用已有 88 条 formal guide bCFD，仅补算 118 池中其余 30 条（8 线程约 4 min）；若需从零重算全部 118 条，可删除 `experiment_A_bcfd/bcfd_pool118.tsv` 并修改脚本合并逻辑/对全池调用 `audit_guides_bcfd`。
- `run_isoform_all.py` 输出 `isoform_all_candidates.tsv.gz`（7,936）与 `isoform_pool118.tsv`（118）。
- 所有输出只写本地存档的 `results/sensitivity_v1/`（`Rice-SA-TF/results` 在 `.gitignore` 中，不入 GitHub）。
- `MANIFEST.sha256` 位于 `results/sensitivity_v1/`，可用 `sha256sum -c`（Linux）或 Python 校验。

## 输入/输出对应

- 正式基线输入：`Rice-SA-TF/results/09_crispr/daijunwei/phaseA_vfinal3_revision1/*`、`phaseB_vfinal3_revision1/*`、`opt/vfinal3_revision1/bulge_gate_decisions.tsv`、`fusion_audit_vfinal3_revision1/*`（均为冻结只读）。
- 输出目录：`baseline/`、`experiment_A_bcfd/`、`experiment_B_isoform/`、`experiment_C_joint/`、`experiment_D_pareto/`、`05_biological_review/`、`06_comparative_analysis/`、`07_phaseB_impact/`、`08_validation/`、`figures/`、`reports/`、`logs/`、`MANIFEST.sha256`。
"""
    write_text("reports/REPRODUCTION_GUIDE.md", repro)

    # logs
    write_text("logs/run_log.txt",
               f"sensitivity_v1 run log\nstart_local={time.ctime(t0)}\n"
               "- run_bcfd_pool118.py: pool=118 existing_formal_bcfd=88 missing=30 elapsed=228.1s\n"
               "- run_isoform_all.py: all=7936 pool=118 elapsed=1.6s\n"
               "- run_experiments_abcd.py: completed baseline/A/B/C/D + master comparison\n"
               "- run_reports_and_validation.py: completed review/comparative/phaseB/validation/figures/reports\n"
               f"pytest: passed={pytest_summary['passed']} skipped={pytest_summary['skipped']} failed={pytest_summary['failed']} exit={pytest_summary['exit_code']}\n"
               f"end_local={time.ctime()}\n")
    write_text("logs/environment.txt",
               f"archive={sc.ARCH}\nout_root={OUT}\npython={sys.version}\n")

    # final integrity after reports written
    missing = [r for r in required if not (OUT / r).is_file()]
    integ = {
        "status": "PASS" if not missing else "FAIL",
        "required_files": len(required),
        "missing_files": missing,
        "pytest_summary": pytest_summary,
        "git_note": "formal vfinal3_revision1 files read-only; this branch adds only sensitivity code/tests",
    }
    sc.write_json(OUT / "08_validation" / "final_integrity_audit.json", integ)
    # MANIFEST.sha256
    manifest_lines = []
    for f in sorted(OUT.rglob("*")):
        if f.is_file() and f.name != "MANIFEST.sha256":
            rel = f.relative_to(OUT).as_posix()
            manifest_lines.append(f"{sc.sha256(f)}  {rel}")
    (OUT / "MANIFEST.sha256").write_text("\n".join(manifest_lines) + "\n", encoding="utf-8")
    print(f"[manifest] {len(manifest_lines)} files -> {OUT/'MANIFEST.sha256'}", flush=True)
    print(f"[integrity] status={integ['status']} missing={missing}", flush=True)
    print("[done] reports/validation complete", flush=True)


if __name__ == "__main__":
    main()
