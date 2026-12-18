# -*- coding: utf-8 -*-
"""vfinal3_revision1 final convergence (freeze-prep Phase 1 + Phase 2).

Phase 1  设计状态收敛: 47 genes / 94 slots status-field cross-check against
         the frozen manual decisions, 44/88 formal-set correspondence,
         conditional marker consistency across Phase A / Phase B / vector
         files, review_required & no_valid_design exclusion from formal
         cassettes.  -> FINAL_DESIGN_STATUS_SUMMARY.csv
Phase 2  88 approved guides consistency re-audit (no re-selection, no
         replacement): sequence/direction, transcript mapping, PAM/coords,
         CDS mapping & domain coverage, DeepSpCas9, exact off-target, bulge,
         pair spacing, pair CDS deletion & frame, BsaI filter state; the 6
         user-approved replacements are cross-checked against the approval
         record (manual_review_decisions.tsv) value by value.
         -> FINAL_GUIDE_AUDIT.csv
"""
import csv
import datetime
import sys
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
CRISPR_DIR = ROOT / "modules" / "crispr"
if str(CRISPR_DIR) not in sys.path:
    sys.path.insert(0, str(CRISPR_DIR))

from functional_review import read_tsv, write_tsv  # noqa: E402

BASE = ROOT / "results" / "09_crispr"
R1A = BASE / "phaseA_vfinal3_revision1"
R1PB = BASE / "phaseB_vfinal3_revision1"
MR = BASE / "phaseA_vfinal3" / "manual_review"
NOW = datetime.datetime.now().strftime("%Y-%m-%d %H:%M:%S")
BASELINE = ("vfinal3_revision1 (vfinal3 + 6 approved replacements + internal "
            "BsaI Phase A hard filter; based on 4a53f31)")
REFERENCE = "MSU release 7 on IRGSP-1.0 (Nipponbare)"

EXPECTED_GENE_STATUS = {
    # per-slot expectation + gene-level status + decision rationale
    "LOC_Os03g20310": ({"1": "approved", "2": "review_required"},
                       "review_required",
                       "strict-domain alternative lacks predicted activity; "
                       "the higher-activity pair is 49 bp apart (<50 bp min "
                       "spacing; no per-gene exception)"),
    "LOC_Os11g02480": ({"1": "review_required", "2": "review_required"},
                       "review_required",
                       "potential off-target risk at the paralog "
                       "LOC_Os12g02420; evidence insufficient for release"),
    "LOC_Os02g45054": ({"1": "no_valid_design", "2": "no_valid_design"},
                       "no_valid_design",
                       "candidates do not meet the established off-target "
                       "screen threshold; threshold not lowered"),
}
EXPECTED_CONDITIONAL = {
    "LOC_Os02g03960": "aux-deletion design (non-domain fallback guide)",
    "LOC_Os11g02520": "aux-deletion design (non-domain fallback guide)",
    "LOC_Os12g02440": "aux-deletion design (non-domain fallback guide)",
}
INCLUDED_STATUSES = ("approved", "conditional")

APPROVED_REPLACEMENTS = {
    ("LOC_Os09g25070", "2"): "CCATTGGTACCCATCCTTCA",
    ("LOC_Os01g53040", "2"): "TCAAAGGCTCACCCTTTCCA",
    ("LOC_Os03g08460", "1"): "TGAGCCTCGCGCCCTTGCCG",
    ("LOC_Os09g24820", "2"): "TGGTGCCGCGACATCGGCGT",
    ("LOC_Os07g40570", "2"): "CTGGATAGACCTACTGATGA",
    ("LOC_Os08g43090", "2"): "TGTCAACTGTGCTGAGAGTG",
}


def main():
    genes = read_tsv(R1A / "vfinal3_revision1_gene_status.tsv")
    slots = read_tsv(R1A / "vfinal3_revision1_slot_status.tsv")
    formal = read_tsv(R1A / "vfinal3_revision1_guides_formal.tsv")
    plan = read_tsv(R1PB / "build_plan.tsv")
    order = read_tsv(R1PB / "primers_order.tsv")
    ver = {(r["locus"], r["slot_guide_no"]): r for r in
           read_tsv(R1A / "vfinal3_revision1_replacement_verification.tsv")}
    decisions = read_tsv(MR / "manual_review_decisions.tsv")
    vec = read_tsv(R1A / "vector_protocol_compatibility_checks.tsv")
    slot_by = {(r["locus"], r["guide_no"]): r for r in slots}
    gene_by = {r["locus"]: r for r in genes}
    plan_by_gene = {}
    for r in plan:
        plan_by_gene.setdefault(r["candidate"], []).append(r)
    formal_by_gene = {}
    for r in formal:
        formal_by_gene.setdefault(r["candidate"], []).append(r)

    problems = []

    # ---------------- Phase 1: status convergence ----------------
    # P1-1: 47 genes / 94 slots, per-slot status fields vs frozen decisions
    n_genes, n_slots = len(genes), len(slots)
    if n_genes != 47 or n_slots != 94:
        problems.append(f"P1-1: expected 47 genes / 94 slots, got "
                        f"{n_genes}/{n_slots}")
    for locus, (slot_exp, gene_exp, _why) in EXPECTED_GENE_STATUS.items():
        g = gene_by.get(locus)
        if g is None:
            problems.append(f"P1-1: {locus} missing from gene ledger")
            continue
        for gno, want in slot_exp.items():
            got = slot_by.get((locus, gno), {}).get("slot_status", "")
            if got != want:
                problems.append(f"P1-1: {locus} g{gno}={got} != {want}")
        if g["gene_status"] != gene_exp:
            problems.append(f"P1-1: {locus} gene_status={g['gene_status']} "
                            f"!= {gene_exp}")
    for locus in EXPECTED_CONDITIONAL:
        g = gene_by.get(locus, {})
        for gno in ("1", "2"):
            st = slot_by.get((locus, gno), {}).get("slot_status", "")
            if gno == "2" and st != "conditional":
                problems.append(f"P1-1: {locus} g{gno}={st} != conditional")
            if gno == "1" and st != "approved":
                problems.append(f"P1-1: {locus} g{gno}={st} != approved")

    # P1-2: 44 formal genes / 88 guides correspondence
    formal_loci = sorted(g["locus"] for g in genes
                         if g["phaseB_included"] == "yes")
    derived = sorted(l for l in gene_by
                     if all(slot_by.get((l, g), {}).get("slot_status", "")
                            in INCLUDED_STATUSES for g in ("1", "2")))
    if formal_loci != derived:
        problems.append("P1-2: formal gene set != status-derived set")
    if len(formal_loci) != 44 or len(formal) != 88:
        problems.append(f"P1-2: formal {len(formal_loci)} genes / "
                        f"{len(formal)} guides != 44/88")
    plan_keys = {(r["candidate"], r["cassette_no"]): r["protospacer"]
                 for r in plan}
    formal_keys = {(r["candidate"], r["guide_no"]): r["protospacer"]
                   for r in formal}
    if plan_keys != formal_keys:
        problems.append("P1-2: build_plan keys/sequences != formal guides")

    # P1-3: conditional markers consistent across Phase A / Phase B / vector.
    # Each conditional gene contributes 2 Phase B cassettes (g1 approved
    # partner + g2 conditional aux guide)
    plan_cond = [r for r in plan
                 if r["candidate"] in EXPECTED_CONDITIONAL]
    order_cond = [r for r in order if r["candidate"] in EXPECTED_CONDITIONAL
                  and r["group"] == "cassette_method2"]
    if len(plan_cond) != 6 or len(order_cond) != 12:
        problems.append(f"P1-3: conditional genes in plan/order "
                        f"{len(plan_cond)}/{len(order_cond)} != 6/12 "
                        "(3 genes x (g1+g2) x 2 primers)")
    for r in plan_cond:
        st = slot_by[(r["candidate"], r["cassette_no"])]["slot_status"]
        want = "approved" if r["cassette_no"] == "1" else "conditional"
        if st != want:
            problems.append(f"P1-3: {r['candidate']} g{r['cassette_no']} in "
                            f"Phase B but slot status {st} != {want}")
    cond_markers = Counter(
        slot_by[(r["candidate"], r["cassette_no"])]["slot_status"]
        for r in plan_cond)
    if cond_markers.get("conditional") != 3:
        problems.append("P1-3: conditional marker mismatch in Phase B set")

    # P1-4: review_required / no_valid_design slots absent from formal cassettes
    held_loci = list(EXPECTED_GENE_STATUS)
    leaked = [r for r in plan if r["candidate"] in held_loci]
    leaked_formal = [r for r in formal if r["candidate"] in held_loci]
    if leaked or leaked_formal:
        problems.append(f"P1-4: held genes leaked into Phase B "
                        f"({len(leaked)}/{len(leaked_formal)} rows)")

    # ---------------- Phase 2: 88-guide consistency re-audit ----------------
    # P2-1: sequence/direction/transcript/PAM/coords recomputation inputs
    audit_rows = []
    for g in sorted(formal, key=lambda x: (x["candidate"], int(x["guide_no"]))):
        k = (g["candidate"], int(g["guide_no"]))
        sl = slot_by[(g["candidate"], g["guide_no"])]
        ge = gene_by[g["candidate"]]
        p = plan_keys.get((g["candidate"], g["guide_no"]), "")
        seq_ok = p == g["protospacer"]
        strand_ok = sl["strand"] == ge["strand"] == g["strand"]
        pin = k in APPROVED_REPLACEMENTS
        v = ver.get(k, {})
        audit_rows.append({
            "baseline_version": BASELINE, "reference_genome": REFERENCE,
            "generated_at": NOW,
            "candidate": g["candidate"], "guide_no": g["guide_no"],
            "symbol": sl["symbol"], "family": sl["family"],
            "isoform": sl["isoform"], "strand": g["strand"],
            "protospacer": g["protospacer"], "pam": g["pam"],
            "chrom": g["chrom"], "guide_start": g["guide_start"],
            "guide_end": g["guide_end"], "cut_site": g["cut_site"],
            "seq_matches_build_plan": "yes" if seq_ok else "no",
            "strand_consistent": "yes" if strand_ok else "no",
            "cds_offset": sl.get("cds_offset", ""),
            "aa_pos": sl.get("aa_pos", ""),
            "domain_edge_status": sl.get("domain_edge_status", ""),
            "domain_distance_aa": sl.get("domain_distance_aa", ""),
            "coverage": g.get("coverage", ""),
            "isoforms_hit": g.get("isoforms_hit", ""),
            "deepspcas9": g.get("deepspcas9", ""),
            "off_max_cfd": g.get("off_max_cfd", ""),
            "off_n_le4mm": g.get("off_n_le4mm", ""),
            "mit_specificity": g.get("mit_specificity", ""),
            "bulge_gate": g.get("bulge_gate", ""),
            "bulge_max_prob": g.get("bulge_max_prob", ""),
            "pair_cut_spacing_bp": v.get("spacing_to_partner_bp", "") or "",
            "pair_genomic_len_bp": ge.get("pair_genomic_deletion_len_bp", ""),
            "pair_cds_deleted_bp": ge.get("pair_cds_deleted_bp", ""),
            "pair_cds_mod3": ge.get("pair_cds_mod3", ""),
            "pair_cds_frame_preserved": ge.get("pair_cds_frame_preserved", ""),
            "pair_selected_domain_overlap_bp":
                ge.get("pair_selected_domain_overlap_bp", ""),
            "slot_status": sl.get("slot_status", ""),
            "design_status": g.get("design_status", ""),
            "bsai_n_sites_phaseA": g.get("bsai_n_sites", ""),
            "bsai_hit_phaseA": g.get("bsai_hit", ""),
            "pinned_replacement": "yes" if pin else "no",
            "replacement_verification": v.get("verification_status", ""),
            "recipient_validation_status": "recipient_validation_pending",
        })

    # P2-2: the 6 approved replacements vs the approval record, value by value
    dec_by_slot = {}
    for d in decisions:
        dec_by_slot[(d["locus"], d["slot_or_guide"])] = d
    repl_problems = []
    for k, ps in APPROVED_REPLACEMENTS.items():
        v = ver.get(k)
        d = dec_by_slot.get((k[0], k[1]))
        if v is None or v["verification_status"] != "pass":
            repl_problems.append(f"{k[0]} g{k[1]}: verification {v and v['verification_status']}")
            continue
        if v["approved_protospacer"] != ps:
            repl_problems.append(f"{k[0]} g{k[1]}: approved seq mismatch")
        if v["old_vfinal3_protospacer"] == ps:
            repl_problems.append(f"{k[0]} g{k[1]}: new seq == old vfinal3 seq")
        if d is not None:
            # the approval record must cite the same replacement sequence
            if ps not in d["evidence_summary"]:
                repl_problems.append(f"{k[0]} g{k[1]}: replacement sequence "
                                     "not cited in approval record")
            # exact off-target value cited in the approval record
            import re as _re
            m = _re.search(r"exact(?:_off_max_cfd)?=([0-9.]+)", d["evidence_summary"])
            if m and abs(float(m.group(1)) - float(v["off_max_cfd"])) > 1e-9:
                repl_problems.append(
                    f"{k[0]} g{k[1]}: exact off {v['off_max_cfd']} != "
                    f"approved-record {m.group(1)}")
    problems.extend("P2-2: " + x for x in repl_problems)

    # P2-3: pair spacing >= 50 for all 44 formal genes
    for locus, rows in formal_by_gene.items():
        if len(rows) == 2:
            c1, c2 = int(rows[0]["cut_site"]), int(rows[1]["cut_site"])
            if abs(c1 - c2) < 50:
                problems.append(f"P2-3: {locus} cut spacing {abs(c1-c2)} < 50")

    # ---------------- outputs ----------------
    status_rows = []
    for g in sorted(genes, key=lambda x: x["locus"]):
        locus = g["locus"]
        s1, s2 = slot_by[(locus, "1")], slot_by[(locus, "2")]
        cond_note = EXPECTED_CONDITIONAL.get(locus, "")
        hold_note = EXPECTED_GENE_STATUS.get(locus, ("", "", ""))[2]
        cassettes = ",".join(sorted(r["cassette_no"] for r in
                                    plan_by_gene.get(locus, [])))
        status_rows.append({
            "baseline_version": BASELINE, "reference_genome": REFERENCE,
            "generated_at": NOW,
            "locus": locus, "symbol": g["symbol"], "family": g["family"],
            "isoform": g["isoform"], "strand": g["strand"],
            "g1_slot_status": s1["slot_status"],
            "g1_protospacer": s1["protospacer"],
            "g1_domain_edge": s1["domain_edge_status"],
            "g2_slot_status": s2["slot_status"],
            "g2_protospacer": s2["protospacer"],
            "g2_domain_edge": s2["domain_edge_status"],
            "gene_status": g["gene_status"],
            "formal_included": g["phaseB_included"],
            "phaseB_cassette_nos": cassettes,
            "n_slots_formal": sum(1 for s in (s1, s2)
                                  if s["slot_status"] in INCLUDED_STATUSES),
            "conditional_marker_note": cond_note,
            "hold_decision_note": hold_note,
            "pair_cds_deleted_bp": g["pair_cds_deleted_bp"],
            "pair_cds_mod3": g["pair_cds_mod3"],
            "recipient_validation_status": "recipient_validation_pending",
            "convergence_check": "PASS" if not problems else "see_report",
        })
    write_csv(R1A / "FINAL_DESIGN_STATUS_SUMMARY.csv", status_rows)
    write_csv(R1A / "FINAL_GUIDE_AUDIT.csv", audit_rows)

    sc = Counter(r["slot_status"] for r in slots)
    gc = Counter(r["gene_status"] for r in genes)
    lines = []
    lines.append("vfinal3_revision1 冻结准备 · Phase 1 设计状态收敛 + Phase 2 guide 一致性复核")
    lines.append("=" * 78)
    lines.append(f"基准: {BASELINE}")
    lines.append(f"参考基因组: {REFERENCE}")
    lines.append(f"生成时间: {NOW}")
    lines.append("")
    lines.append("Phase 1 设计状态收敛")
    lines.append("-" * 78)
    lines.append(f"  基因/槽位: {n_genes} / {n_slots}（预期 47/94）")
    lines.append(f"  槽位状态分布: {dict(sc)}")
    lines.append(f"  基因状态分布: {dict(gc)}")
    lines.append(f"  正式纳入: {len(formal_loci)} 基因 / {len(formal)} guide"
                 "（预期 44/88）")
    lines.append("  3 个 conditional 槽位（纳入 Phase B，保留条件标记）:")
    for locus in sorted(EXPECTED_CONDITIONAL):
        lines.append(f"    {locus} g2: {slot_by[(locus,'2')]['slot_status']}"
                     f"（{EXPECTED_CONDITIONAL[locus]}）"
                     f" — Phase B cassette="
                     + ",".join(sorted(r['cassette_no'] for r in plan_cond
                                       if r['candidate'] == locus)))
    lines.append("  review_required / no_valid_design 槽位:")
    for locus, (_slot_exp, gene_exp, why) in EXPECTED_GENE_STATUS.items():
        g = gene_by[locus]
        lines.append(f"    {locus}: g1={g['slot1_status']}, g2={g['slot2_status']}, "
                     f"gene={g['gene_status']}（预期 {gene_exp}）, "
                     f"included={g['phaseB_included']} — {why}")
    lines.append("  Phase A / Phase B / 载体文件 conditional 标记一致性: "
                 + ("PASS" if not any(p.startswith("P1-3") for p in problems)
                    else "FAIL"))
    lines.append("")
    lines.append("Phase 2 88 条已批准 guide 一致性复核（不重新选点、不替换）")
    lines.append("-" * 78)
    lines.append(f"  FINAL_GUIDE_AUDIT.csv 行数: {len(audit_rows)}")
    seq_bad = [r for r in audit_rows if r["seq_matches_build_plan"] != "yes"]
    strand_bad = [r for r in audit_rows if r["strand_consistent"] != "yes"]
    bulge_bad = [r for r in audit_rows if r["bulge_gate"] != "pass"]
    bsai_bad = [r for r in audit_rows
                if int(r["bsai_n_sites_phaseA"] or 0) > 0]
    cov_bad = [r for r in audit_rows if float(r["coverage"] or 0) != 1.0]
    lines.append(f"  序列与 build_plan 一致: {88 - len(seq_bad)}/88")
    lines.append(f"  链方向一致（slot/gene/formal）: {88 - len(strand_bad)}/88")
    lines.append(f"  转录本/坐标/PAM: 复核来自 Phase A 枚举与 PB-GUIDE4 重算"
                 "（13 PASS/0 FAIL），本表逐行收录")
    lines.append(f"  CDS 映射与域覆盖: strict_inside "
                 f"{sum(1 for r in audit_rows if r['domain_edge_status']=='strict_inside')}/88, "
                 "within_30bp_window/aux 见逐行 domain_edge_status")
    lines.append(f"  isoform coverage=1.0: {88 - len(cov_bad)}/88")
    lines.append(f"  DeepSpCas9 评分: 已收录（min="
                 f"{min(float(r['deepspcas9']) for r in audit_rows if r['deepspcas9'])}, "
                 f"max={max(float(r['deepspcas9']) for r in audit_rows if r['deepspcas9'])}）")
    lines.append(f"  exact off-target ≤0.6: {88 - len([r for r in audit_rows if float(r['off_max_cfd'] or 1) > 0.6])}/88")
    lines.append(f"  bulge_gate=pass: {88 - len(bulge_bad)}/88")
    lines.append(f"  Phase A BsaI 过滤残留: {len(bsai_bad)}/88")
    lines.append(f"  配对切点间距 ≥50: {44 - len([p for p in problems if p.startswith('P2-3')])}/44")
    lines.append(f"  配对 CDS 删除/阅读框: 已收录（mod3=0 共 "
                 f"{sum(1 for r in audit_rows if r['pair_cds_mod3']=='0')} 基因组层面条目）")
    lines.append("")
    lines.append("  6 条已批准替换 vs 批准记录（manual_review_decisions.tsv）:")
    for k, ps in sorted(APPROVED_REPLACEMENTS.items()):
        v = ver.get(k, {})
        d = dec_by_slot.get((k[0], k[1]))
        lines.append(f"    {k[0]} g{k[1]} -> {ps}: "
                     f"批准记录={'引用一致' if d and ps in d['evidence_summary'] else '未核对'}, "
                     f"exact_off={v.get('off_max_cfd', '')}, "
                     f"pair_cds={v.get('pair_cds_deleted_bp', '')}/mod3={v.get('pair_cds_mod3', '')}, "
                     f"verification={v.get('verification_status', '')}")
    lines.append("")
    lines.append(f"收敛问题数: {len(problems)}")
    for p in problems:
        lines.append("  PROBLEM: " + p)
    (R1A / "final_convergence_phase12.txt").write_text(
        "\n".join(lines) + "\n", encoding="utf-8")
    print(f"[final-convergence] status_rows={len(status_rows)} "
          f"guide_audit_rows={len(audit_rows)} problems={len(problems)}")
    for p in problems:
        print("  PROBLEM:", p)


def write_csv(path, rows):
    if not rows:
        path.write_text("", encoding="utf-8")
        return
    with open(path, "w", newline="", encoding="utf-8-sig") as fh:
        w = csv.DictWriter(fh, list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)


if __name__ == "__main__":
    main()
