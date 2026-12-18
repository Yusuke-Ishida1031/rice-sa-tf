# -*- coding: utf-8 -*-
"""P0 audit: reconcile vfinal3 formal inclusion statuses with Phase B outputs.

Produces results/09_crispr/phaseA_vfinal3/:
  vfinal3_formal_inclusion_reconciliation.tsv   one row per gene (47)
  vfinal3_inclusion_reconciliation_checks.tsv   machine-readable checks
  vfinal3_inclusion_reconciliation_summary.txt  human-readable summary

Required fields: gene_id, g1_status, g2_status, gene_status, formal_included,
exclusion_reason, phaseB_guide_count.
"""
import csv
import datetime
import sys
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
CRISPR_DIR = ROOT / "modules" / "crispr"
if str(CRISPR_DIR) not in sys.path:
    sys.path.insert(0, str(CRISPR_DIR))

from functional_review import read_tsv, write_tsv  # noqa: E402

BASE = ROOT / "results" / "09_crispr"
PA = BASE / "phaseA_vfinal3"
PB = BASE / "phaseB_vfinal3"
OUT = PA
NOW = datetime.datetime.now().strftime("%Y-%m-%d %H:%M:%S")
BASELINE = "vfinal3 (independent, fixed coordinates; based on f773c35)"
REFERENCE = "MSU release 7 on IRGSP-1.0 (Nipponbare)"

BOUNDARY_GENES = ("LOC_Os01g53040", "LOC_Os03g08460",
                  "LOC_Os03g20310", "LOC_Os09g24820")
INCLUDED_STATUSES = ("approved", "conditional")


def main():
    genes = read_tsv(PA / "vfinal3_gene_status.tsv")
    slots = read_tsv(PA / "vfinal3_slot_status.tsv")
    formal = read_tsv(PA / "formal_guides" / "guides_selected.tsv")
    plan = read_tsv(PB / "build_plan.tsv")
    amp = read_tsv(PB / "amplicon_primers.tsv")
    order = read_tsv(PB / "primers_order.tsv")

    slot_by = {(r["locus"], r["guide_no"]): r for r in slots}
    plan_by_gene = defaultdict(list)
    for r in plan:
        plan_by_gene[r["candidate"]].append(r)
    amp_by_gene = defaultdict(list)
    for r in amp:
        amp_by_gene[r["candidate"]].append(r)
    order_by_gene = defaultdict(list)
    for r in order:
        if r["candidate"]:
            order_by_gene[r["candidate"]].append(r)
    formal_by_gene = defaultdict(list)
    for r in formal:
        formal_by_gene[r["candidate"]].append(r)

    # construct-compatibility notes (internal BsaI site blocks pYL Golden Gate)
    construct_notes = defaultdict(list)
    for r in plan:
        ps = r["protospacer"]
        spacer = ps[1:] if r["start_base_rule"] == "ok" else ps
        if any(s in ps or s in spacer for s in ("GGTCTC", "GAGACC")):
            construct_notes[r["candidate"]].append(
                f"g{r['cassette_no']} contains internal BsaI site (GGTCTC/GAGACC)")

    rows = []
    checks = []
    for g in sorted(genes, key=lambda x: x["locus"]):
        locus = g["locus"]
        g1 = slot_by.get((locus, "1"), {})
        g2 = slot_by.get((locus, "2"), {})
        s1, s2 = g1.get("slot_status", ""), g2.get("slot_status", "")
        gstatus = g["gene_status"]
        p_rows = sorted(plan_by_gene.get(locus, []),
                        key=lambda r: int(r["cassette_no"]))
        p_count = len(p_rows)
        f_rows = sorted(formal_by_gene.get(locus, []),
                        key=lambda r: int(r["guide_no"]))
        f_count = len(f_rows)
        status_derived = "yes" if (s1 in INCLUDED_STATUSES
                                   and s2 in INCLUDED_STATUSES) else "no"
        actual_included = "yes" if p_count > 0 else "no"
        formal_included = actual_included
        if formal_included == "yes":
            reason = ""
        else:
            reasons = []
            for gno, st, sl in (("1", s1, g1), ("2", s2, g2)):
                if st not in INCLUDED_STATUSES:
                    reasons.append(f"g{gno}={st}: {sl.get('status_reason', '')}")
            if locus in BOUNDARY_GENES:
                other = s2 if s1 == "review_required" else s1
                if other in INCLUDED_STATUSES:
                    reasons.append("boundary-window gene held as a whole: the other "
                                   f"slot is {other} but is excluded because both slots "
                                   "must pass; whole gene not in Phase B")
            if gstatus == "no_valid_design":
                reasons.append("gene_status=no_valid_design; exploratory N-terminal "
                               "non-domain guides only, not a domain-targeting design")
            reason = " | ".join(reasons)
        rows.append({
            "baseline_version": BASELINE,
            "reference_genome": REFERENCE,
            "generated_at": NOW,
            "gene_id": locus,
            "symbol": g.get("symbol", ""),
            "family": g.get("family", ""),
            "g1_status": s1,
            "g2_status": s2,
            "gene_status": gstatus,
            "formal_included": formal_included,
            "exclusion_reason": reason,
            "phaseB_guide_count": p_count,
            "phaseB_expected_guides": 2 if formal_included == "yes" else 0,
            "g1_protospacer": g1.get("protospacer", ""),
            "g2_protospacer": g2.get("protospacer", ""),
            "phaseB_guide_nos": ",".join(r["cassette_no"] for r in p_rows),
            "phaseB_protospacers": ";".join(r["protospacer"] for r in p_rows),
            "formal_guides_rows": f_count,
            "phaseB_amplicon_pairs": len(amp_by_gene.get(locus, [])),
            "phaseB_primers_order_rows": len(order_by_gene.get(locus, [])),
            "status_derived_formal_included": status_derived,
            "gene_status_file_phaseB_included": g.get("phaseB_included", ""),
            "construct_compatibility_note": "; ".join(construct_notes.get(locus, [])),
        })

    # ---------------- checks ----------------
    def add_check(cid, desc, expected, observed, ok, detail=""):
        checks.append({
            "check_id": cid, "description": desc,
            "expected": str(expected), "observed": str(observed),
            "status": "PASS" if ok else "FAIL", "detail": detail,
        })

    n_genes = len(rows)
    n_formal = sum(1 for r in rows if r["formal_included"] == "yes")
    n_excl = n_genes - n_formal
    n_plan = len(plan)
    formal_loci = sorted(r["gene_id"] for r in rows
                         if r["formal_included"] == "yes")
    excl_loci = sorted(r["gene_id"] for r in rows
                       if r["formal_included"] == "no")
    add_check("RECON-01", "47 genes with required reconciliation fields",
              47, n_genes, n_genes == 47 and all(
                  r["gene_id"] and r["g1_status"] and r["g2_status"]
                  and r["gene_status"] for r in rows))

    # RECON-02: 41 formal genes == 82 guides; formal guides == build_plan
    fkeys = {(r["candidate"], r["guide_no"]) for r in formal}
    pkeys = {(r["candidate"], r["cassette_no"]) for r in plan}
    seq_match = all(
        next(r for r in formal if (r["candidate"], r["guide_no"]) == k)["protospacer"]
        == next(r for r in plan if (r["candidate"], r["cassette_no"]) == k)["protospacer"]
        for k in fkeys if k in pkeys)
    ok2 = (n_formal == 41 and n_plan == 82 and len(fkeys) == 82
           and fkeys == pkeys and seq_match
           and sum(r["phaseB_guide_count"] for r in rows) == 82)
    add_check("RECON-02", "41 formal genes exactly correspond to 82 Phase B guides "
              "and match formal_guides/build_plan keys+sequences",
              "41 genes / 82 guides", f"{n_formal} genes / {n_plan} guides", ok2,
              f"formal_guide_keys={len(fkeys)} build_plan_keys={len(pkeys)}")

    # RECON-03: 6 excluded genes == 12 slots (8 non-included-status slots +
    # 4 approved partner slots held with their boundary-review gene)
    excl_locus_set = set(excl_loci)
    excl_slot_rows = [s for s in slots if s["locus"] in excl_locus_set]
    noninc_status_slots = [s for s in excl_slot_rows
                           if s["slot_status"] not in INCLUDED_STATUSES]
    approved_held_slots = [s for s in excl_slot_rows
                           if s["slot_status"] in INCLUDED_STATUSES]
    ok3 = (n_excl == 6 and len(excl_loci) == 6 and len(excl_slot_rows) == 12
           and len(noninc_status_slots) == 8 and len(approved_held_slots) == 4
           and 47 * 2 - n_plan == 12
           and all(r["phaseB_guide_count"] == 0 for r in rows
                   if r["formal_included"] == "no"))
    add_check("RECON-03", "6 excluded genes exactly correspond to 12 slots "
              "(8 review_required/no_valid_design slots + 4 approved partner slots "
              "held out with their boundary-review gene; 94 slots - 82 Phase B guides)",
              "6 genes / 12 slots",
              f"{n_excl} genes / {len(excl_slot_rows)} slots", ok3,
              "excluded=" + ";".join(excl_loci)
              + f"; non_included_status_slots={len(noninc_status_slots)}"
              + f"; approved_but_held_slots={len(approved_held_slots)}")

    # RECON-04: 4 boundary genes: one approved + one review_required, partner excluded
    b_details = []
    ok4 = True
    for loc in BOUNDARY_GENES:
        g = next((r for r in rows if r["gene_id"] == loc), None)
        if g is None:
            ok4 = False
            b_details.append(f"{loc}: missing")
            continue
        sts = sorted([g["g1_status"], g["g2_status"]])
        cond = (sts == ["approved", "review_required"]
                and g["formal_included"] == "no"
                and g["phaseB_guide_count"] == 0
                and len(plan_by_gene.get(loc, [])) == 0
                and len(amp_by_gene.get(loc, [])) == 0
                and len(order_by_gene.get(loc, [])) == 0
                and len(formal_by_gene.get(loc, [])) == 0)
        if not cond:
            ok4 = False
        b_details.append(f"{loc}: g1={g['g1_status']},g2={g['g2_status']},"
                         f"included={g['formal_included']},"
                         f"phaseB_guide_count={g['phaseB_guide_count']}")
    add_check("RECON-04", "4 boundary review genes: other approved guide also correctly "
              "excluded from Phase B (0 guides/amplicons/primers/formal rows)",
              4, len(b_details), ok4, "; ".join(b_details))

    # RECON-05: no Phase B guide has review_required/no_valid_design status
    slot_status_by_ps = {}
    for s in slots:
        slot_status_by_ps.setdefault(s["protospacer"], set()).add(s["slot_status"])
    bad_plan = []
    for r in plan:
        st = slot_by.get((r["candidate"], r["cassette_no"]), {}).get("slot_status", "")
        if st not in INCLUDED_STATUSES:
            bad_plan.append(f"{r['candidate']} g{r['cassette_no']}:{st}")
    bad_formal = [f"{r['candidate']} g{r['guide_no']}:{r.get('design_status', '')}"
                  for r in formal if r.get("design_status") not in INCLUDED_STATUSES]
    bad_amp = []
    for r in amp:
        k = (r["candidate"], r["guide_no"])
        if k not in pkeys:
            bad_amp.append(f"{r['candidate']} g{r['guide_no']}:not_in_build_plan")
    ok5 = not bad_plan and not bad_formal and not bad_amp
    add_check("RECON-05", "no Phase B guide (build_plan/formal/amplicon) is "
              "review_required or no_valid_design",
              0, len(bad_plan) + len(bad_formal) + len(bad_amp), ok5,
              ";".join((bad_plan + bad_formal + bad_amp)[:10]))

    # RECON-06: formal inclusion consistency (status-derived == file == actual)
    mism = []
    for r in rows:
        if r["formal_included"] != r["status_derived_formal_included"]:
            mism.append(f"{r['gene_id']}:actual={r['formal_included']},derived={r['status_derived_formal_included']}")
        if r["formal_included"] != r["gene_status_file_phaseB_included"]:
            mism.append(f"{r['gene_id']}:actual={r['formal_included']},gene_status_file={r['gene_status_file_phaseB_included']}")
        if r["formal_included"] == "yes" and r["phaseB_guide_count"] != 2:
            mism.append(f"{r['gene_id']}:phaseB_guide_count={r['phaseB_guide_count']}!=2")
        if r["formal_included"] == "no" and r["phaseB_guide_count"] != 0:
            mism.append(f"{r['gene_id']}:excluded_but_phaseB_guide_count={r['phaseB_guide_count']}")
    add_check("RECON-06", "formal_included consistency: both slots approved/conditional "
              "<=> gene_status file phaseB_included <=> actual Phase B presence",
              0, len(mism), not mism, ";".join(mism[:10]))

    # RECON-07: Phase B internal correspondence and group counts
    amp_keys = {(r["candidate"], r["guide_no"]) for r in amp}
    per_guide_amp = Counter((r["candidate"], r["guide_no"]) for r in amp)
    grp = Counter(r["group"] for r in order)
    univ = sum(v for k, v in grp.items()
               if k in ("universal_1stPCR", "golden_gate", "vector_seq", "genotyping"))
    nonuniv = len(order) - univ
    ok7 = (amp_keys <= pkeys and all(k in per_guide_amp for k in pkeys)
           and len(amp) == 484
           and grp.get("cassette_method2", 0) == 164
           and grp.get("amplicon_t0", 0) == 164
           and grp.get("amplicon_seq", 0) == 82
           and univ == 17 and nonuniv == 410 and len(order) == 427
           and all(len(formal_by_gene[l]) == 2 for l in formal_loci))
    add_check("RECON-07", "Phase B internal correspondence: build_plan 82, "
              "amplicon pairs 484, primers_order 427 (universal 17 + 410)",
              "82/484/427",
              f"{len(plan)}/{len(amp)}/{len(order)}", ok7,
              f"groups={dict(grp)}; universal={univ}")

    # RECON-08: genome/PAM/strand/coords consistency + recipient pending
    bad8 = []
    fmap = {(r["candidate"], r["guide_no"]): r for r in formal}
    for r in plan:
        k = (r["candidate"], r["cassette_no"])
        f = fmap.get(k)
        if f is None:
            bad8.append(f"{k}:missing_formal")
            continue
        for col in ("protospacer", "pam"):
            if r[col] != f[col]:
                bad8.append(f"{k}:{col}_mismatch")
    for r in amp:
        k = (r["candidate"], r["guide_no"])
        f = fmap.get(k)
        if f and (r["guide_start"] != f["guide_start"]
                  or r["guide_end"] != f["guide_end"]
                  or r["strand"] != f["strand"]):
            bad8.append(f"{k}:amplicon_coords_mismatch")
    for r in formal:
        if r.get("recipient_validation_status") != "recipient_validation_pending":
            bad8.append(f"{r['candidate']} g{r['guide_no']}:recipient_status")
    for r in slots:
        if r.get("recipient_validation_status") != "recipient_validation_pending":
            bad8.append(f"{r['locus']} g{r['guide_no']}:slot_recipient_status")
    add_check("RECON-08", "formal/build_plan/amplicon protospacer+PAM+coords/strand "
              "consistent; all recipient_validation_status pending",
              0, len(bad8), not bad8, ";".join(bad8[:10]))

    write_tsv(OUT / "vfinal3_formal_inclusion_reconciliation.tsv",
              list(rows[0].keys()), rows)
    write_tsv(OUT / "vfinal3_inclusion_reconciliation_checks.tsv",
              ["check_id", "description", "expected", "observed", "status", "detail"],
              checks)

    n_pass = sum(1 for c in checks if c["status"] == "PASS")
    n_fail = sum(1 for c in checks if c["status"] == "FAIL")
    lines = []
    lines.append("vfinal3 正式纳入一致性对账（formal inclusion reconciliation）")
    lines.append("=" * 72)
    lines.append(f"基准: {BASELINE}")
    lines.append(f"参考基因组: {REFERENCE}")
    lines.append(f"生成时间: {NOW}")
    lines.append("")
    lines.append(f"基因总数: {n_genes}")
    lines.append(f"正式纳入 Phase B 基因: {n_formal}（应为 41）；Phase B build_plan 行数: {n_plan}（应为 82）")
    lines.append(f"未纳入基因: {n_excl}（应为 6）；未纳入基因对应槽位: {len(excl_slot_rows)}（应为 12；其中非通过状态槽位 {len(noninc_status_slots)} + 边界基因内被一并暂缓的 approved 配对槽位 {len(approved_held_slots)}）")
    lines.append("未纳入基因: " + "; ".join(excl_loci))
    lines.append("")
    lines.append("特别核实:")
    lines.append("  1) 41 个正式基因是否恰好对应 82 条 guide: "
                 + ("PASS" if checks[1]["status"] == "PASS" else "FAIL"))
    lines.append("  2) 6 个未纳入基因是否恰好对应 12 个槽位: "
                 + ("PASS" if checks[2]["status"] == "PASS" else "FAIL"))
    lines.append("  3) 4 个边界待审基因的另一条 approved guide 是否也被正确排除: "
                 + ("PASS" if checks[3]["status"] == "PASS" else "FAIL"))
    lines.append("  4) 不存在 Phase B 意外包含 review_required/no_valid_design guide: "
                 + ("PASS" if checks[4]["status"] == "PASS" else "FAIL"))
    lines.append("")
    lines.append("未纳入基因明细:")
    for r in rows:
        if r["formal_included"] == "no":
            lines.append(f"  {r['gene_id']} {r['symbol']}: g1={r['g1_status']}, "
                         f"g2={r['g2_status']}, gene={r['gene_status']}, "
                         f"phaseB_guide_count={r['phaseB_guide_count']}")
            lines.append(f"    原因: {r['exclusion_reason']}")
    lines.append("")
    cnotes = [(r["gene_id"], r["construct_compatibility_note"]) for r in rows
              if r.get("construct_compatibility_note")]
    if cnotes:
        lines.append("载体构建兼容性注意（不影响纳入计数，但冻结前必须处理）:")
        for loc, note in cnotes:
            lines.append(f"  {loc}: {note} -> 见 construct_compat_summary.txt 与 "
                         "LOC_Os09g25070_g2_replacement_proposal.tsv（待人工批准替换）")
        lines.append("")
    lines.append(f"机器可读检查: {n_pass} PASS / {n_fail} FAIL")
    for c in checks:
        lines.append(f"  [{c['status']}] {c['check_id']}: {c['description']} "
                     f"(expected={c['expected']}, observed={c['observed']})")
    (OUT / "vfinal3_inclusion_reconciliation_summary.txt").write_text(
        "\n".join(lines) + "\n", encoding="utf-8")
    print(f"[reconciliation] genes={n_genes} formal={n_formal} "
          f"excluded={n_excl} excluded_slots={len(excl_slot_rows)} "
          f"checks={n_pass} PASS/{n_fail} FAIL")


if __name__ == "__main__":
    main()
