# -*- coding: utf-8 -*-
"""P0 audit: reconcile vfinal3_revision1 formal inclusion statuses with Phase B.

Produces results/09_crispr/phaseA_vfinal3_revision1/:
  vfinal3_revision1_formal_inclusion_reconciliation.tsv   one row per gene (47)
  vfinal3_revision1_inclusion_reconciliation_checks.tsv   machine-readable checks
  vfinal3_revision1_inclusion_reconciliation_summary.txt  human-readable summary

47x2=94 is NOT treated as a formal-inclusion quota; inclusion is derived from
the slot status machine (approved/conditional only) and cross-checked against
the freshly generated Phase B files.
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

from bsai_filter import check_candidate, spacer_of  # noqa: E402
from constants import METHOD2_PREFIX17, PROMOTER_START_BASE  # noqa: E402
from functional_review import read_tsv, write_tsv  # noqa: E402

BASE = ROOT / "results" / "09_crispr"
PA = BASE / "phaseA_vfinal3_revision1"
PB = BASE / "phaseB_vfinal3_revision1"
OUT = PA
NOW = datetime.datetime.now().strftime("%Y-%m-%d %H:%M:%S")
BASELINE = ("vfinal3_revision1 (vfinal3 + 6 approved replacements + internal "
            "BsaI Phase A hard filter; based on 4a53f31)")
REFERENCE = "MSU release 7 on IRGSP-1.0 (Nipponbare)"

HELD_WHOLE_GENES = ("LOC_Os03g20310",)  # boundary-review gene (manual hold)
INCLUDED_STATUSES = ("approved", "conditional")

APPROVED_REPLACEMENTS = {
    ("LOC_Os09g25070", "2"): "CCATTGGTACCCATCCTTCA",
    ("LOC_Os01g53040", "2"): "TCAAAGGCTCACCCTTTCCA",
    ("LOC_Os03g08460", "1"): "TGAGCCTCGCGCCCTTGCCG",
    ("LOC_Os09g24820", "2"): "TGGTGCCGCGACATCGGCGT",
    ("LOC_Os07g40570", "2"): "CTGGATAGACCTACTGATGA",
    ("LOC_Os08g43090", "2"): "TGTCAACTGTGCTGAGAGTG",
}
OLD_BSAI_GUIDE = "AGGCGGAGACCGTGAAGGAT"


def main():
    genes = read_tsv(PA / "vfinal3_revision1_gene_status.tsv")
    slots = read_tsv(PA / "vfinal3_revision1_slot_status.tsv")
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
        status_derived = "yes" if (s1 in INCLUDED_STATUSES and s1 != ""
                                   and s2 in INCLUDED_STATUSES and s2 != "") \
            else "no"
        actual_included = "yes" if p_count > 0 else "no"
        formal_included = actual_included
        if formal_included == "yes":
            reason = ""
        else:
            reasons = []
            for gno, st, sl in (("1", s1, g1), ("2", s2, g2)):
                if st not in INCLUDED_STATUSES or st == "":
                    reasons.append(f"g{gno}={st or '(no guide)'}: "
                                   f"{sl.get('status_reason', '')}")
            if locus in HELD_WHOLE_GENES:
                other = s2 if s1 == "review_required" else s1
                if other in INCLUDED_STATUSES and other:
                    reasons.append("boundary-review gene held as a whole: the "
                                   f"other slot is {other} but is excluded "
                                   "because both slots must pass; whole gene "
                                   "not in Phase B (manual hold inherited)")
            if gstatus == "no_valid_design":
                reasons.append("gene_status=no_valid_design; exploratory "
                               "N-terminal non-domain guides only")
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
            "pinned_replacement_included": ";".join(
                f"g{r['guide_no']}={r['protospacer']}" for r in f_rows
                if (locus, r["guide_no"]) in APPROVED_REPLACEMENTS),
            "internal_bsai_note": "; ".join(
                f"g{r['cassette_no']}:{check_candidate(r['protospacer'])['hit']}"
                for r in p_rows
                if check_candidate(r["protospacer"])["excluded"]) or "",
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
    add_check("RECON-01", "47 genes, each exactly once, with required "
              "reconciliation fields (g1/g2/gene status non-empty)",
              47, n_genes, n_genes == 47 and all(
                  r["gene_id"] and r["g1_status"] and r["g2_status"]
                  and r["gene_status"] for r in rows))

    fkeys = {(r["candidate"], r["guide_no"]) for r in formal}
    pkeys = {(r["candidate"], r["cassette_no"]) for r in plan}
    fkey_seq = {k: next(r["protospacer"] for r in formal
                        if (r["candidate"], r["guide_no"]) == k) for k in fkeys}
    pkey_seq = {k: next(r["protospacer"] for r in plan
                        if (r["candidate"], r["cassette_no"]) == k) for k in pkeys}
    seq_match = fkeys == pkeys and fkey_seq == pkey_seq
    ok2 = (n_formal == len(formal_loci) and n_plan == 2 * n_formal
           and len(fkeys) == 2 * n_formal and seq_match
           and sum(r["phaseB_guide_count"] for r in rows) == n_plan)
    add_check("RECON-02", f"formal genes exactly correspond to Phase B guides "
              f"(build_plan rows == 2 x formal genes) and match "
              f"formal_guides/build_plan keys+sequences",
              f"{n_formal} genes / {2 * n_formal} guides",
              f"{n_formal} genes / {n_plan} guides", ok2,
              f"formal_guide_keys={len(fkeys)} build_plan_keys={len(pkeys)}")

    excl_locus_set = set(excl_loci)
    excl_slot_rows = [s for s in slots if s["locus"] in excl_locus_set]
    noninc_status_slots = [s for s in excl_slot_rows
                           if s["slot_status"] not in INCLUDED_STATUSES
                           or s["slot_status"] == ""]
    approved_held_slots = [s for s in excl_slot_rows
                           if s["slot_status"] in INCLUDED_STATUSES
                           and s["slot_status"] != ""]
    ok3 = (n_excl == len(excl_loci)
           and len(excl_slot_rows) == 2 * n_excl
           and 47 * 2 - n_plan == 2 * n_excl
           and all(r["phaseB_guide_count"] == 0 for r in rows
                   if r["formal_included"] == "no"))
    add_check("RECON-03", "excluded genes correspond to their slot pairs; "
              "94 slots - Phase B guides == excluded slots; excluded genes "
              "have zero Phase B rows",
              f"{n_excl} genes / {2 * n_excl} slots",
              f"{n_excl} genes / {len(excl_slot_rows)} slots", ok3,
              "excluded=" + ";".join(excl_loci)
              + f"; non_included_status_slots={len(noninc_status_slots)}"
              + f"; approved_but_held_slots={len(approved_held_slots)}")

    # RECON-04: every excluded gene that still has an approved/conditional slot
    # must have that partner guide fully absent from Phase B
    b_details = []
    ok4 = True
    for loc in excl_loci:
        g = next((r for r in rows if r["gene_id"] == loc), None)
        partner_held = (g is not None
                        and (g["g1_status"] in INCLUDED_STATUSES
                             or g["g2_status"] in INCLUDED_STATUSES))
        if not partner_held:
            continue
        cond = (g["formal_included"] == "no"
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
    add_check("RECON-04", "for excluded genes with an approved/conditional "
              "partner slot, the partner guide is also correctly excluded "
              "from Phase B (0 guides/amplicons/primers/formal rows)",
              len(b_details), len(b_details), ok4 and bool(b_details),
              "; ".join(b_details))

    # RECON-05: no Phase B guide has review_required/no_valid_design status
    bad_plan = []
    for r in plan:
        st = slot_by.get((r["candidate"], r["cassette_no"]), {}).get(
            "slot_status", "")
        if st not in INCLUDED_STATUSES or st == "":
            bad_plan.append(f"{r['candidate']} g{r['cassette_no']}:{st or 'missing'}")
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
            mism.append(f"{r['gene_id']}:actual={r['formal_included']},"
                        f"derived={r['status_derived_formal_included']}")
        if r["formal_included"] != r["gene_status_file_phaseB_included"]:
            mism.append(f"{r['gene_id']}:actual={r['formal_included']},"
                        f"gene_status_file={r['gene_status_file_phaseB_included']}")
        if r["formal_included"] == "yes" and r["phaseB_guide_count"] != 2:
            mism.append(f"{r['gene_id']}:phaseB_guide_count={r['phaseB_guide_count']}!=2")
        if r["formal_included"] == "no" and r["phaseB_guide_count"] != 0:
            mism.append(f"{r['gene_id']}:excluded_but_phaseB_guide_count={r['phaseB_guide_count']}")
    add_check("RECON-06", "formal_included consistency: both slots "
              "approved/conditional <=> gene_status file phaseB_included <=> "
              "actual Phase B presence", 0, len(mism), not mism,
              ";".join(mism[:10]))

    # RECON-07: Phase B internal correspondence
    amp_keys = {(r["candidate"], r["guide_no"]) for r in amp}
    per_guide_amp = Counter((r["candidate"], r["guide_no"]) for r in amp)
    grp = Counter(r["group"] for r in order)
    univ = sum(v for k, v in grp.items()
               if k in ("universal_1stPCR", "golden_gate", "vector_seq",
                        "genotyping"))
    nonuniv = len(order) - univ
    ok7 = (amp_keys == pkeys
           and grp.get("cassette_method2", 0) == 2 * n_plan
           and grp.get("amplicon_t0", 0) == 2 * n_plan
           and grp.get("amplicon_seq", 0) == n_plan
           and univ == 17 and nonuniv == 5 * n_plan
           and len(order) == 17 + 5 * n_plan
           and all(len(formal_by_gene[l]) == 2 for l in formal_loci)
           and all(per_guide_amp.get(k, 0) >= 1 for k in pkeys))
    add_check("RECON-07", "Phase B internal correspondence: build_plan "
              f"{n_plan}; every formal guide has >=1 amplicon pair; "
              f"primers_order {17 + 5 * n_plan} (universal 17 + 5 rows per "
              "guide: 2 cassette + 2 amplicon_t0 pair-1 + 1 seq)",
              f"{n_plan}/{17 + 5 * n_plan}",
              f"{len(plan)}/{len(order)}; amplicon_rows={len(amp)}", ok7,
              f"groups={dict(grp)}; universal={univ}")

    # RECON-08: sequence/coords consistency + recipient pending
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
    add_check("RECON-08", "formal/build_plan/amplicon protospacer+PAM+coords/"
              "strand consistent; all recipient_validation_status pending",
              0, len(bad8), not bad8, ";".join(bad8[:10]))

    # RECON-09: no internal BsaI site in any Phase B expression cassette
    # (protospacer + rule-specific expressed spacer + promoter junction +
    # final cassette, both recognition directions)
    bad9 = []
    for r in plan:
        ps = r["protospacer"]
        rule_ok = ps[:1] == PROMOTER_START_BASE.get(r["promoter"], "")
        spacer = ps[1:] if rule_ok else ps
        junction = METHOD2_PREFIX17[r["promoter"]][-5:] + spacer
        res = check_candidate(ps)
        for label, seq in (("protospacer20", ps),
                           ("expressed_spacer", spacer),
                           ("promoter_junction", junction)):
            if "GGTCTC" in seq or "GAGACC" in seq:
                bad9.append(f"{r['candidate']} g{r['cassette_no']} {label}")
        if res["excluded"]:
            bad9.append(f"{r['candidate']} g{r['cassette_no']} regions:"
                        f"{res['regions_hit']}")
    add_check("RECON-09", "no internal BsaI site (GGTCTC/GAGACC, both "
              "directions) in any protospacer/expressed spacer/promoter "
              "junction of the Phase B build_plan cassettes",
              0, len(bad9), not bad9, ";".join(bad9[:10]))

    # RECON-10: 6 approved replacements formally included with exact
    # sequences; the old BsaI-carrying guide absent from every Phase B file
    bad10 = []
    fkey_seq2 = fmap
    for k, ps in APPROVED_REPLACEMENTS.items():
        f = fkey_seq2.get(k)
        if f is None:
            bad10.append(f"{k[0]} g{k[1]}: approved replacement not included")
        elif f["protospacer"] != ps:
            bad10.append(f"{k[0]} g{k[1]}: sequence mismatch")
    for p in (PB / "build_plan.tsv", PB / "primers_order.tsv",
              PB / "amplicon_primers.tsv"):
        if OLD_BSAI_GUIDE in p.read_text(encoding="utf-8"):
            bad10.append(f"{p.name}: old internal-BsaI guide present")
    add_check("RECON-10", "all 6 user-approved replacements formally included "
              "with exact sequences; old internal-BsaI guide absent from all "
              "Phase B design files",
              0, len(bad10), not bad10, ";".join(bad10[:10]))

    write_tsv(OUT / "vfinal3_revision1_formal_inclusion_reconciliation.tsv",
              list(rows[0].keys()), rows)
    write_tsv(OUT / "vfinal3_revision1_inclusion_reconciliation_checks.tsv",
              ["check_id", "description", "expected", "observed", "status",
               "detail"], checks)

    n_pass = sum(1 for c in checks if c["status"] == "PASS")
    n_fail = sum(1 for c in checks if c["status"] == "FAIL")
    lines = []
    lines.append("vfinal3_revision1 正式纳入一致性对账（formal inclusion reconciliation）")
    lines.append("=" * 72)
    lines.append(f"基准: {BASELINE}")
    lines.append(f"参考基因组: {REFERENCE}")
    lines.append(f"生成时间: {NOW}")
    lines.append("")
    lines.append(f"基因总数: {n_genes}")
    lines.append(f"正式纳入 Phase B 基因: {n_formal}；Phase B build_plan 行数: {n_plan}")
    lines.append(f"未纳入基因: {n_excl}；未纳入基因对应槽位: {len(excl_slot_rows)}"
                 f"（非通过状态槽位 {len(noninc_status_slots)} + 同基因被一并暂缓的 "
                 f"approved/conditional 配对槽位 {len(approved_held_slots)}）")
    lines.append("未纳入基因: " + "; ".join(excl_loci))
    lines.append("")
    lines.append("特别核实:")
    lines.append("  1) 正式基因 ↔ Phase B guide 键与序列一一对应: "
                 + ("PASS" if checks[1]["status"] == "PASS" else "FAIL"))
    lines.append("  2) 未纳入基因槽位守恒（94 - build_plan = 未纳入槽位）: "
                 + ("PASS" if checks[2]["status"] == "PASS" else "FAIL"))
    lines.append("  3) 暂缓基因内 approved/conditional 配对 guide 一并排除: "
                 + ("PASS" if checks[3]["status"] == "PASS" else "FAIL"))
    lines.append("  4) Phase B 无 review_required/no_valid_design guide: "
                 + ("PASS" if checks[4]["status"] == "PASS" else "FAIL"))
    lines.append("  5) Phase B 全部表达盒无内部 BsaI 位点: "
                 + ("PASS" if checks[8]["status"] == "PASS" else "FAIL"))
    lines.append("  6) 6 条已批准替换全部正式纳入且序列一致: "
                 + ("PASS" if checks[9]["status"] == "PASS" else "FAIL"))
    lines.append("")
    lines.append("未纳入基因明细:")
    for r in rows:
        if r["formal_included"] == "no":
            lines.append(f"  {r['gene_id']} {r['symbol']}: g1={r['g1_status']}, "
                         f"g2={r['g2_status']}, gene={r['gene_status']}, "
                         f"phaseB_guide_count={r['phaseB_guide_count']}")
            lines.append(f"    原因: {r['exclusion_reason']}")
    lines.append("")
    lines.append(f"机器可读检查: {n_pass} PASS / {n_fail} FAIL")
    for c in checks:
        lines.append(f"  [{c['status']}] {c['check_id']}: {c['description']} "
                     f"(expected={c['expected']}, observed={c['observed']})")
    (OUT / "vfinal3_revision1_inclusion_reconciliation_summary.txt").write_text(
        "\n".join(lines) + "\n", encoding="utf-8")
    print(f"[reconciliation-r1] genes={n_genes} formal={n_formal} "
          f"excluded={n_excl} excluded_slots={len(excl_slot_rows)} "
          f"checks={n_pass} PASS/{n_fail} FAIL")


if __name__ == "__main__":
    main()
