# -*- coding: utf-8 -*-
"""Build vfinal3_revision1 design-status ledger, formal guide set, replacement
verification records, and Phase A audit.

Inputs (read-only): results/09_crispr/opt/vfinal3_revision1/* (full Phase A
rerun with BsaI hard filter + 6 pinned replacements), frozen vfinal3 results
for comparison, frozen vfinal2 for reference.
Outputs: results/09_crispr/phaseA_vfinal3_revision1/

All manual holds are inherited unchanged: a rerun never promotes
review_required / conditional / no_valid_design to approved automatically;
only the 6 user-approved pinned replacements can change their slots, and only
if every hard gate passes.
"""
import csv
import datetime
import gzip
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
CRISPR_DIR = ROOT / "modules" / "crispr"
if str(CRISPR_DIR) not in sys.path:
    sys.path.insert(0, str(CRISPR_DIR))

from design_iterations import load_all_candidates  # noqa: E402
from design_targets import FAMILY_DOMAIN  # noqa: E402
from bsai_filter import check_candidate  # noqa: E402
from functional_review import (  # noqa: E402
    analyze_deletion, clean, load_annotations, read_tsv, write_tsv,
)
from on_target_deep import _IDX, _get_session  # noqa: E402
from phaseA_domain_fix_audit import batch_deepspcas9, ctx30  # noqa: E402
from reference import (  # noqa: E402
    domain_genomic_interval, load_genome, load_locus_transcripts,
    load_transcripts, revcomp,
)

BASE = ROOT / "results" / "09_crispr"
VF2 = BASE / "opt" / "vfinal2"
VF3 = BASE / "opt" / "vfinal3"
R1 = BASE / "opt" / "vfinal3_revision1"
OUT = BASE / "phaseA_vfinal3_revision1"
NOW = datetime.datetime.now().strftime("%Y-%m-%d %H:%M:%S")
BASELINE_VERSION = ("vfinal3_revision1 (vfinal3 + 6 user-approved guide "
                    "replacements + internal BsaI Phase A hard filter; based "
                    "on 4a53f31)")
REFERENCE = "MSU release 7 on IRGSP-1.0 (Nipponbare)"

# the only slot that stays under boundary review after the approved
# replacements (LOC_Os03g20310 g2, manual hold 2026-12)
BOUNDARY_REVIEW = {
    ("LOC_Os03g20310", "2"),
}
AUX_CONDITIONAL = {
    ("LOC_Os02g03960", "2"), ("LOC_Os11g02520", "2"), ("LOC_Os12g02440", "2"),
}
# guard rail: a user-approved replacement whose intent was aux-deletion
# (outside the selected domain) must stay conditional, never labeled
# strict-domain.  In the actual revision1 run, LOC_Os07g40570 g2 (aa170)
# recomputes as strict_inside the first WRKY domain of OsWRKY88
# (selected_domain_ranges merges both PF03106 ranges), so this branch is
# not triggered; it protects the status machine if construct/domain
# annotations change in a future revision.
AUX_PIN_SLOTS = {
    ("LOC_Os07g40570", "2"),
}
NO_VALID_GENE = "LOC_Os02g45054"
HOLD_GENE = "LOC_Os11g02480"
REVIEW_CANDIDATE = "AACAGCAGCTCAAAGATCGT"

APPROVED_REPLACEMENTS = {
    ("LOC_Os09g25070", "2"): "CCATTGGTACCCATCCTTCA",
    ("LOC_Os01g53040", "2"): "TCAAAGGCTCACCCTTTCCA",
    ("LOC_Os03g08460", "1"): "TGAGCCTCGCGCCCTTGCCG",
    ("LOC_Os09g24820", "2"): "TGGTGCCGCGACATCGGCGT",
    ("LOC_Os07g40570", "2"): "CTGGATAGACCTACTGATGA",
    ("LOC_Os08g43090", "2"): "TGTCAACTGTGCTGAGAGTG",
}
# expected pair-deletion outcomes stated in the task book (must be
# recomputed and confirmed, never copied into results)
EXPECTED_PAIRS = {
    ("LOC_Os07g40570", "2"): (562, 1),
    ("LOC_Os08g43090", "2"): (62, 2),
    ("LOC_Os09g25070", "2"): (119, 2),
}
OLD_BSAI_GUIDE = "AGGCGGAGACCGTGAAGGAT"


def read_gz_tsv(p):
    with gzip.open(p, "rt", encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def selected_domain_ranges(iso, acc, ds, de, pfam, interpro):
    ranges = []
    if not acc:
        return [(ds, de)] if ds and de else []
    base = acc.split(".")[0]
    for a, _n, ps, pe, _e in pfam.get(iso, []):
        if a.split(".")[0] == base:
            ranges.append((ps, pe))
    for macc, _d, ms, me, _ia, _id in interpro.get(iso, []):
        if macc == acc or macc.split(".")[0] == base:
            ranges.append((ms, me))
    if not ranges and ds and de:
        ranges.append((ds, de))
    return sorted(set(ranges))


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "formal_guides").mkdir(exist_ok=True)
    tx = load_transcripts()
    by_locus = load_locus_transcripts(tx)
    brief, rapmap, rapann, pfam, interpro, go = load_annotations()
    cands, members, paralogs = load_all_candidates()
    r1_guides = read_tsv(R1 / "guides_selected.tsv")
    r1_all = read_gz_tsv(R1 / "guides_all_scored.tsv.gz")
    r1_summary = {r["candidate"]: r for r in read_tsv(R1 / "candidate_summary.tsv")}
    r1_dec = {}
    for r in read_tsv(R1 / "bulge_gate_decisions.tsv"):
        r1_dec[r["protospacer"]] = r
    pin_rows = {}
    pin_path = R1 / "pin_validation.tsv"
    if pin_path.exists():
        for r in read_tsv(pin_path):
            pin_rows[(r["locus"], r["slot_guide_no"])] = r
    vf3_guides = read_tsv(VF3 / "guides_selected.tsv")
    vf3_summary = {r["candidate"]: r for r in
                   read_tsv(VF3 / "candidate_summary.tsv")}
    genome = load_genome(sorted({t.chrom for t in tx.values()}))

    # deepspcas9 for all revision1 candidates (needed for boundary alternatives)
    scores = batch_deepspcas9(genome, r1_all)
    for r, sc in zip(r1_all, scores):
        r["_deep"] = sc

    by_gene = defaultdict(list)
    for g in r1_guides:
        by_gene[g["candidate"]].append(g)
    for k in by_gene:
        by_gene[k].sort(key=lambda r: int(r["guide_no"]))

    meta = {}
    for locus, fam, sym in cands:
        m = members.get(locus, {})
        iso = m.get("isoform_used") or r1_summary.get(locus, {}).get("isoform", "")
        t = tx.get(iso)
        if t is None:
            continue
        acc = m.get("pfam_domain") or FAMILY_DOMAIN.get(fam)
        ds = int(m.get("domain_start", 0) or 0)
        de = int(m.get("domain_end", 0) or 0)
        span = None
        if acc and ds and de:
            lo, hi = domain_genomic_interval(t, acc, ds, de)
            span = (min(lo, hi), max(lo, hi))
        rapids = sorted(rapmap.get(locus, []))
        rapdesc = clean(rapann[rapids[0]].get("Description", ""), 220) \
            if rapids and rapids[0] in rapann else ""
        meta[locus] = {
            "isoform": iso, "strand": t.strand, "tx": t, "family": fam,
            "symbol": sym, "acc": acc or "", "ds": ds, "de": de,
            "ranges": selected_domain_ranges(iso, acc, ds, de, pfam, interpro),
            "span": span, "rap_id": rapids[0] if rapids else "NA",
            "rap_description": rapdesc or "NA",
            "protein_length_aa": t.spliced_len // 3,
            "brief": clean(brief.get(locus, {}).get("annotation", ""), 160),
        }

    def guide_domain(locus, g):
        mt = meta[locus]
        t = mt["tx"]
        cut = int(g["cut_site"])
        cds_off = t.cds_offset_of_genomic(cut)
        aa = (cds_off - 1) // 3 + 1 if cds_off else None
        in_sel = any(ps <= aa <= pe for ps, pe in mt["ranges"]) if aa else False
        dist_aa = None
        if aa and mt["ranges"]:
            dist_aa = min(0 if ps <= aa <= pe else min(abs(aa - ps), abs(aa - pe))
                          for ps, pe in mt["ranges"])
        gdist = None
        if mt["span"]:
            lo, hi = mt["span"]
            gdist = max(lo - cut, cut - hi, 0)
        in_dom = g.get("in_domain") == "yes"
        edge = "strict_inside" if in_sel else ("within_30bp_window" if in_dom else "outside")
        return {
            "cut": cut, "cds_off": cds_off, "aa": aa,
            "in_sel": in_sel, "edge": edge, "dist_aa": dist_aa,
            "gdist": gdist,
        }

    # pair deletion analysis for all 47 genes from the revision1 selection
    pair = {}
    for locus, gs in by_gene.items():
        mt = meta[locus]
        iso = mt["isoform"]
        d = analyze_deletion(gs, mt["tx"], pfam.get(iso, []), interpro.get(iso, []))
        offs = set(d["cds_offsets"])
        ov_bp = 0
        for ps, pe in mt["ranges"]:
            for o in range((ps - 1) * 3 + 1, pe * 3 + 1):
                if o in offs:
                    ov_bp += 1
        d["selected_domain_overlap_bp"] = ov_bp
        pair[locus] = d

    # slot statuses
    slot_rows = []
    gene_slot_status = defaultdict(dict)
    for locus in sorted(meta):
        gs = by_gene.get(locus, [])
        for g in gs:
            gno = g["guide_no"]
            mt = meta[locus]
            gd = guide_domain(locus, g)
            d = pair[locus]
            key = (locus, gno)
            reason = ""
            pin = pin_rows.get(key)
            if locus == NO_VALID_GENE:
                status = "no_valid_design"
                reason = ("人工暂缓继承：16 个域内候选 off_max_cfd_screen 全部 >0.7"
                          "（0.7 硬阈值不降低）；当前 N 端 guide 不在所选域 "
                          "PS50157(aa95-117) 内，不构成正式结构域靶向设计；"
                          "仅保留为探索性非域内候选")
            elif locus == HOLD_GENE:
                status = "review_required"
                reason = ("人工暂缓继承：两条 fallback guide 均不在 WRKY 域 "
                          "PF03106(aa44-105) 内；候选 " + REVIEW_CANDIDATE +
                          " 存在 LOC_Os12g02420 旁系 1-mismatch 命中与高风险 "
                          "bulge，不得纳入正式 Phase B；如未来考虑该方案须先独立"
                          "完成双基因编辑后果/旁系功能冗余/预期表型/T0 双位点判型评估")
            elif key in BOUNDARY_REVIEW:
                status = "review_required"
                reason = ("人工暂缓继承（不批准替换）：唯一满足间距与验证要求的严格"
                          "域内替代 GGAGATAAATTAACACCTTT DeepSpCas9 仅约 6.1 且所"
                          "选域覆盖仅约 6 bp；活性更高的候选 AAAAAGTCGGCTGAGAAAAA "
                          "与 g1 仅 49 bp，违反 50 bp 最小间距硬约束（不四舍五入、"
                          "不降低阈值、不自动接受极低活性替代）；当前边界候选虽不满"
                          "足严格域内要求，但配对删除覆盖所选域约 82 bp；"
                          "替代候选统计见 boundary_window_review.tsv（revision1 重算）")
            elif pin is not None and pin["pin_status"] != "ok":
                status = "review_required"
                reason = ("已批准替换 guide 重新验证失败，槽位不自动填充: "
                          + pin["failure_reason"])
            elif key in AUX_CONDITIONAL:
                status = "conditional"
                reason = (f"辅助删除设计（非域内 fallback）：aa{gd['aa']}，"
                          f"edge={gd['edge']}；不得标记为结构域靶向 guide")
            elif (key in AUX_PIN_SLOTS and gd["edge"] == "outside"
                  and g.get("bulge_gate") == "pass"
                  and float(g.get("off_max_cfd", 0) or 0) <= 0.6
                  and d["selected_domain_overlap_bp"] > 0):
                status = "conditional"
                reason = (f"人工批准替换的辅助删除设计（非域内，aa{gd['aa']}，"
                          f"DeepSpCas9={g.get('deepspcas9')}）：与配对 guide 的删除区间"
                          f"覆盖所选域 {d['selected_domain_overlap_bp']} bp；"
                          "不得标记为严格域内/边界窗口设计；预期配对 CDS 删除"
                          " 562 bp / mod3=1（重算确认见 replacement_verification）")
            elif gd["edge"] == "within_30bp_window":
                if d["selected_domain_overlap_bp"] > 0:
                    status = "conditional"
                    reason = (f"边界窗口辅助设计：所选域 {mt['acc']}(aa{mt['ds']}-{mt['de']}) "
                              f"外 {gd['dist_aa']} aa / {gd['gdist']} bp；与配对 guide 的删除"
                              f"区间覆盖所选域 {d['selected_domain_overlap_bp']} bp；"
                              "不得标记为严格域内")
                else:
                    status = "review_required"
                    reason = "边界窗口且双 guide 删除区间未覆盖所选域，需人工复核"
            elif gd["edge"] == "strict_inside" and g.get("bulge_gate") == "pass" \
                    and float(g.get("off_max_cfd", 0) or 0) <= 0.6:
                status = "approved"
                reason = "严格落入所选结构域；自动化检查通过（含内部 BsaI 硬过滤）"
            elif gd["edge"] == "strict_inside":
                status = "review_required"
                reason = ("严格域内但自动化检查未全部通过："
                          f"bulge_gate={g.get('bulge_gate')}, "
                          f"off_max_cfd={g.get('off_max_cfd')}")
            else:
                status = "review_required"
                reason = "未明确批准的域外/非严格域内 guide，需人工复核"
            gene_slot_status[locus][gno] = status
            slot_rows.append({
                "baseline_version": BASELINE_VERSION,
                "reference_genome": REFERENCE,
                "generated_at": NOW,
                "locus": locus, "symbol": mt["symbol"], "family": mt["family"],
                "strand": mt["strand"], "isoform": mt["isoform"],
                "protein_length_aa": mt["protein_length_aa"],
                "selected_domain": f"{mt['acc']}(aa{mt['ds']}-{mt['de']})",
                "domain_genomic_span": f"{mt['span'][0]}-{mt['span'][1]}" if mt["span"] else "",
                "guide_no": gno, "protospacer": g["protospacer"], "pam": g["pam"],
                "chrom": g["chrom"], "guide_start": g["guide_start"],
                "guide_end": g["guide_end"], "cut_site": gd["cut"],
                "cds_offset": gd["cds_off"] if gd["cds_off"] is not None else "",
                "aa_pos": gd["aa"] if gd["aa"] is not None else "",
                "in_domain": g.get("in_domain", ""),
                "place_rank": g.get("place_rank", ""),
                "domain_edge_status": gd["edge"],
                "domain_distance_aa": gd["dist_aa"] if gd["dist_aa"] is not None else "",
                "domain_genomic_distance_bp": gd["gdist"] if gd["gdist"] is not None else "",
                "deepspcas9": g.get("deepspcas9", ""),
                "off_max_cfd": g.get("off_max_cfd", ""),
                "coverage": g.get("coverage", ""),
                "isoforms_hit": g.get("isoforms_hit", ""),
                "bulge_gate": g.get("bulge_gate", ""),
                "bulge_max_prob": g.get("bulge_max_prob", ""),
                "bsai_n_sites": g.get("bsai_n_sites", ""),
                "bsai_hit": g.get("bsai_hit", ""),
                "pinned_replacement": "yes" if pin is not None else "no",
                "slot_status": status, "status_reason": reason,
                "recipient_validation_status": "recipient_validation_pending",
                "rap_id": mt["rap_id"], "rap_description": mt["rap_description"],
                "msu_annotation": mt["brief"],
            })

    # gene-level status
    gene_rows = []
    formal_guides = []
    for locus in sorted(meta):
        sts = [gene_slot_status[locus].get("1", ""), gene_slot_status[locus].get("2", "")]
        if all(s == "no_valid_design" for s in sts):
            gstatus = "no_valid_design"
        elif "review_required" in sts or "" in sts:
            gstatus = "review_required"
        elif "conditional" in sts:
            gstatus = "conditional"
        elif all(s == "approved" for s in sts):
            gstatus = "approved"
        else:
            gstatus = "review_required"
        included = "yes" if (all(s in ("approved", "conditional") for s in sts)
                             and all(s != "" for s in sts)) else "no"
        mt = meta[locus]
        d = pair[locus]
        gene_rows.append({
            "baseline_version": BASELINE_VERSION,
            "reference_genome": REFERENCE,
            "generated_at": NOW,
            "locus": locus, "symbol": mt["symbol"], "family": mt["family"],
            "strand": mt["strand"], "isoform": mt["isoform"],
            "slot1_status": sts[0], "slot2_status": sts[1],
            "gene_status": gstatus,
            "phaseB_included": included,
            "recipient_validation_status": "recipient_validation_pending",
            "pair_genomic_deletion_len_bp": d["genomic_len"],
            "pair_cds_deleted_bp": d["cds_deleted_bp"],
            "pair_cds_mod3": d["cds_mod3"],
            "pair_cds_frame_preserved": d["cds_frame_preserved"],
            "pair_selected_domain_overlap_bp": d["selected_domain_overlap_bp"],
            "rap_id": mt["rap_id"], "rap_description": mt["rap_description"],
        })
        if included == "yes":
            for g in by_gene[locus]:
                row = dict(g)
                row["design_status"] = gene_slot_status[locus][g["guide_no"]]
                row["gene_status"] = gstatus
                row["recipient_validation_status"] = "recipient_validation_pending"
                formal_guides.append(row)
    write_tsv(OUT / "vfinal3_revision1_slot_status.tsv",
              list(slot_rows[0].keys()), slot_rows)
    write_tsv(OUT / "vfinal3_revision1_gene_status.tsv",
              list(gene_rows[0].keys()), gene_rows)

    # formal guide files for Phase B
    fcols = list(formal_guides[0].keys()) if formal_guides else []
    write_tsv(OUT / "vfinal3_revision1_guides_formal.tsv", fcols, formal_guides)
    write_tsv(OUT / "formal_guides" / "guides_selected.tsv", fcols, formal_guides)
    formal_loci = {r["candidate"] for r in formal_guides}
    fsum = [r1_summary[l] for l in sorted(formal_loci) if l in r1_summary]
    write_tsv(OUT / "formal_guides" / "candidate_summary.tsv",
              list(fsum[0].keys()) if fsum else [], fsum)
    formal_ps = {(r["candidate"], r["protospacer"]) for r in formal_guides}
    fall = []
    for r in r1_all:
        if r["locus"] in formal_loci:
            rr = dict(r)
            rr["selected"] = "yes" if (rr["locus"], rr["protospacer"]) in formal_ps else "no"
            fall.append(rr)
    if fall:
        with gzip.open(OUT / "formal_guides" / "guides_all_scored.tsv.gz", "wt",
                       encoding="utf-8", newline="") as fh:
            w = csv.DictWriter(fh, list(fall[0].keys()), delimiter="\t")
            w.writeheader()
            w.writerows(fall)

    # ---- replacement verification (13-item revalidation, task book sec. 3.1)
    ver_rows = []
    vf3_slot_map = {(r["candidate"], r["guide_no"]): r for r in vf3_guides}
    for (locus, gno), ps in sorted(APPROVED_REPLACEMENTS.items()):
        key = (locus, gno)
        sl = next((r for r in slot_rows if (r["locus"], r["guide_no"]) == key), None)
        pin = pin_rows.get(key)
        g = next((x for x in by_gene.get(locus, []) if x["guide_no"] == gno), None)
        mt = meta.get(locus, {})
        d = pair.get(locus, {})
        exp = EXPECTED_PAIRS.get(key)
        checks_ok = True
        notes = []
        if g is None:
            checks_ok = False
            notes.append("guide not in revision1 selection")
        else:
            seq = genome[g["chrom"]]
            gs, ge = int(g["guide_start"]), int(g["guide_end"])
            ok_ps = (seq[gs - 1:gs - 1 + 20] == ps if g["strand"] == "+"
                     else seq[gs - 1:gs - 1 + 20] == revcomp(ps))
            ok_pam = (seq[ge:ge + 3] == g["pam"] if g["strand"] == "+"
                      else seq[gs - 4:gs - 1] == revcomp(g["pam"]))
            if not ok_ps:
                checks_ok = False
                notes.append("protospacer != genome")
            if not ok_pam:
                checks_ok = False
                notes.append("PAM != genome")
            bsai = check_candidate(ps)
            if bsai["excluded"]:
                checks_ok = False
                notes.append("internal BsaI site: " + bsai["desc"])
            if float(g.get("off_max_cfd", 9) or 9) > 0.6:
                checks_ok = False
                notes.append("off_max_cfd > 0.6")
            if g.get("bulge_gate") != "pass":
                checks_ok = False
                notes.append("bulge gate not pass")
            if pin is not None and float(pin.get("spacing_to_other_selected_bp", 0) or 0) < 50:
                checks_ok = False
                notes.append("cut spacing < 50")
        if exp is not None and d:
            exp_len, exp_mod3 = exp
            matches = (d["cds_deleted_bp"] == exp_len and d["cds_mod3"] == exp_mod3)
            if not matches:
                checks_ok = False
                notes.append(f"pair deletion {d['cds_deleted_bp']}/mod3={d['cds_mod3']} "
                             f"!= expected {exp_len}/mod3={exp_mod3}")
        old = vf3_slot_map.get(key, {})
        ver_rows.append({
            "baseline_version": BASELINE_VERSION, "reference_genome": REFERENCE,
            "generated_at": NOW,
            "locus": locus, "slot_guide_no": gno,
            "approved_protospacer": ps,
            "old_vfinal3_protospacer": old.get("protospacer", ""),
            "old_vfinal3_slot_status": "",  # filled below from vf3 statuses
            "genome_protospacer_match":
                "yes" if (g and "protospacer != genome" not in notes) else "no",
            "genome_pam_match":
                "yes" if (g and "PAM != genome" not in notes) else "no",
            "chrom": g["chrom"] if g else "",
            "guide_start": g["guide_start"] if g else "",
            "guide_end": g["guide_end"] if g else "",
            "strand": g["strand"] if g else "",
            "cut_site": g["cut_site"] if g else "",
            "cds_offset": sl.get("cds_offset", "") if sl else "",
            "aa_pos": sl.get("aa_pos", "") if sl else "",
            "domain_edge_status": sl.get("domain_edge_status", "") if sl else "",
            "domain_distance_aa": sl.get("domain_distance_aa", "") if sl else "",
            "domain_genomic_distance_bp": sl.get("domain_genomic_distance_bp", "") if sl else "",
            "coverage": g.get("coverage", "") if g else "",
            "isoforms_hit": g.get("isoforms_hit", "") if g else "",
            "deepspcas9": g.get("deepspcas9", "") if g else "",
            "off_max_cfd": g.get("off_max_cfd", "") if g else "",
            "off_n_le4mm": g.get("off_n_le4mm", "") if g else "",
            "mit_specificity": g.get("mit_specificity", "") if g else "",
            "bulge_gate": g.get("bulge_gate", "") if g else "",
            "bulge_max_prob": g.get("bulge_max_prob", "") if g else "",
            "spacing_to_partner_bp": pin.get("spacing_to_other_selected_bp", "")
                if pin else "",
            "pair_genomic_len_bp": d.get("genomic_len", ""),
            "pair_cds_deleted_bp": d.get("cds_deleted_bp", ""),
            "pair_cds_mod3": d.get("cds_mod3", ""),
            "pair_cds_frame_preserved": d.get("cds_frame_preserved", ""),
            "pair_selected_domain_overlap_bp": d.get("selected_domain_overlap_bp", ""),
            "expected_pair_cds_deleted_bp": exp[0] if exp else "",
            "expected_pair_cds_mod3": exp[1] if exp else "",
            "expected_pair_confirmed":
                ("yes" if (exp and d and d["cds_deleted_bp"] == exp[0]
                           and d["cds_mod3"] == exp[1])
                 else "no" if exp else "na"),
            "internal_bsai_sites": check_candidate(ps)["ps_n_sites"],
            "internal_bsai_hit": check_candidate(ps)["hit"],
            "slot_status": sl.get("slot_status", "") if sl else "",
            "verification_status": "pass" if checks_ok else "FAIL",
            "verification_notes": "; ".join(notes),
        })
    # vfinal3 slot status for the old guides (from the frozen ledger)
    vf3_slot_ledger = {(r["locus"], r["guide_no"]): r["slot_status"]
                       for r in read_tsv(BASE / "phaseA_vfinal3" /
                                         "vfinal3_slot_status.tsv")}
    for r in ver_rows:
        r["old_vfinal3_slot_status"] = vf3_slot_ledger.get(
            (r["locus"], r["slot_guide_no"]), "")
    write_tsv(OUT / "vfinal3_revision1_replacement_verification.tsv",
              list(ver_rows[0].keys()), ver_rows)

    # ---- vs vfinal3 slot-level changes ----
    vf3_by = {(r["candidate"], r["guide_no"]): r for r in vf3_guides}
    r1_by = {(r["candidate"], r["guide_no"]): r for r in r1_guides}
    r1_status_map = {(r["locus"], r["guide_no"]): r for r in slot_rows}
    vf3_formal_keys = {(fr["candidate"], fr["guide_no"])
                       for fr in read_tsv(BASE / "phaseA_vfinal3" /
                                          "formal_guides" /
                                          "guides_selected.tsv")}
    r1_formal_keys = {(fr["candidate"], fr["guide_no"])
                      for fr in formal_guides}
    ch_rows = []
    for k in sorted(set(vf3_by) | set(r1_by)):
        old, new = vf3_by.get(k, {}), r1_by.get(k, {})
        changed = old.get("protospacer", "") != new.get("protospacer", "")
        if k in APPROVED_REPLACEMENTS:
            reason = "approved_replacement"
        elif changed:
            reason = "unexpected_change_investigate"
        elif k not in r1_by:
            reason = "slot_empty_in_revision1"
        else:
            reason = "unchanged"
        sts = r1_status_map.get(k, {})
        ch_rows.append({
            "baseline_version": BASELINE_VERSION, "reference_genome": REFERENCE,
            "generated_at": NOW,
            "locus": k[0], "guide_no": k[1],
            "vfinal3_protospacer": old.get("protospacer", ""),
            "new_protospacer": new.get("protospacer", ""),
            "changed": "yes" if changed else "no",
            "change_reason": reason,
            "vfinal3_slot_status": vf3_slot_ledger.get(k, ""),
            "revision1_slot_status": sts.get("slot_status", ""),
            "vfinal3_phaseB_included": "yes" if k in vf3_formal_keys else "no",
            "revision1_phaseB_included": "yes" if k in r1_formal_keys else "no",
            "vfinal3_deepspcas9": old.get("deepspcas9", ""),
            "revision1_deepspcas9": new.get("deepspcas9", ""),
            "vfinal3_off_max_cfd": old.get("off_max_cfd", ""),
            "revision1_off_max_cfd": new.get("off_max_cfd", ""),
            "revision1_domain_edge": sts.get("domain_edge_status", ""),
            "revision1_bsai_n_sites": new.get("bsai_n_sites", ""),
            "status_reason": sts.get("status_reason", ""),
        })
    write_tsv(OUT / "vfinal3_revision1_vs_vfinal3_changes.tsv",
              list(ch_rows[0].keys()), ch_rows)

    # ---- boundary-window review (regenerated for remaining window slots) ----
    b_rows = []
    for r in slot_rows:
        if r["domain_edge_status"] != "within_30bp_window":
            continue
        locus, gno = r["locus"], r["guide_no"]
        mt = meta[locus]
        partner_no = "2" if gno == "1" else "1"
        partner = [x for x in by_gene[locus] if x["guide_no"] == partner_no]
        partner = partner[0] if partner else None
        p_gd = guide_domain(locus, partner) if partner else {}
        d = pair[locus]
        exclude_ps = {r["protospacer"]}
        if partner:
            exclude_ps.add(partner["protospacer"])
        alt = []
        for x in r1_all:
            if x["locus"] != locus or x["protospacer"] in exclude_ps:
                continue
            t = mt["tx"]
            cut = int(x["cut_site"])
            off = t.cds_offset_of_genomic(cut)
            aa = (off - 1) // 3 + 1 if off else None
            in_sel = any(ps <= aa <= pe for ps, pe in mt["ranges"]) if aa else False
            if not in_sel:
                continue
            dec = r1_dec.get(x["protospacer"]) or {}
            alt.append({
                "ps": x["protospacer"], "cut": cut, "aa": aa,
                "deep": x.get("_deep", ""),
                "screen": float(x["off_max_cfd_screen"] or 0),
                "spacing": abs(cut - int(partner["cut_site"])) if partner else 99999,
                "gate": dec.get("gate", "not_evaluated"),
            })
        alt.sort(key=lambda a: -(float(a["deep"]) if a["deep"] != "" else -1))
        n_strict = len(alt)
        n06 = sum(1 for a in alt if a["screen"] <= 0.6)
        n07 = sum(1 for a in alt if a["screen"] <= 0.7)
        n06sp = sum(1 for a in alt if a["screen"] <= 0.6 and a["spacing"] >= 50)
        pool07 = [a for a in alt if a["screen"] <= 0.7 and a["spacing"] >= 50]
        n07sp = len(pool07)

        def gstat(a):
            return a["gate"] if a["gate"] in ("pass", "review", "excluded") \
                else "not_evaluated"
        n_gp = sum(1 for a in pool07 if gstat(a) == "pass")
        n_gr = sum(1 for a in pool07 if gstat(a) == "review")
        n_ge = sum(1 for a in pool07 if gstat(a) == "excluded")
        n_gn = sum(1 for a in pool07 if gstat(a) == "not_evaluated")
        valid_alt = [a for a in pool07 if a["gate"] == "pass"]
        pool07_sorted = sorted(
            pool07, key=lambda a: -(float(a["deep"]) if a["deep"] != "" else -1))
        if valid_alt:
            top_alt = valid_alt[0]
            top_meets = "yes"
        elif pool07_sorted:
            top_alt = pool07_sorted[0]
            top_meets = "no"
        else:
            top_alt = alt[0] if alt else None
            top_meets = "no"
        b_rows.append({
            "baseline_version": BASELINE_VERSION,
            "reference_genome": REFERENCE,
            "generated_at": NOW,
            "locus": locus, "symbol": r["symbol"], "family": r["family"],
            "strand": r["strand"], "guide_no": gno,
            "protospacer": r["protospacer"], "cut_site": r["cut_site"],
            "aa_pos": r["aa_pos"],
            "selected_domain": r["selected_domain"],
            "domain_edge_status": r["domain_edge_status"],
            "domain_distance_aa": r["domain_distance_aa"],
            "domain_genomic_distance_bp": r["domain_genomic_distance_bp"],
            "deepspcas9": r["deepspcas9"], "off_max_cfd": r["off_max_cfd"],
            "coverage": r["coverage"], "bulge_gate": r["bulge_gate"],
            "partner_guide_no": partner_no,
            "partner_protospacer": partner["protospacer"] if partner else "",
            "partner_aa_pos": p_gd.get("aa", ""),
            "partner_domain_edge": p_gd.get("edge", ""),
            "pair_deletion_start": d["lo"], "pair_deletion_end": d["hi"],
            "pair_deletion_len_bp": d["genomic_len"],
            "pair_cds_deleted_bp": d["cds_deleted_bp"],
            "pair_cds_mod3": d["cds_mod3"],
            "pair_cds_frame_preserved": d["cds_frame_preserved"],
            "pair_selected_domain_overlap_bp": d["selected_domain_overlap_bp"],
            "pair_selected_domain_disrupted": "yes" if d["selected_domain_overlap_bp"] > 0 else "no",
            "n_strict_domain_candidates": n_strict,
            "n_strict_screen_le_0.6": n06,
            "n_strict_screen_le_0.7": n07,
            "n_strict_le0.6_spacing_ge50": n06sp,
            "n_strict_le0.7_spacing_ge50": n07sp,
            "n_strict_le0.7_spacing50_gate_pass": n_gp,
            "n_strict_le0.7_spacing50_gate_review": n_gr,
            "n_strict_le0.7_spacing50_gate_excluded": n_ge,
            "n_strict_le0.7_spacing50_gate_not_evaluated": n_gn,
            "n_strict_valid_bulge_pass": len(valid_alt),
            "top_alternative_candidate": top_alt["ps"] if top_alt else "none",
            "top_alternative_aa": top_alt["aa"] if top_alt else "",
            "top_alternative_deepspcas9": top_alt["deep"] if top_alt else "",
            "top_alternative_off_max_cfd_screen": round(top_alt["screen"], 4) if top_alt else "",
            "top_alternative_spacing_to_partner_bp": top_alt["spacing"] if top_alt else "",
            "top_alternative_gate": gstat(top_alt) if top_alt else "",
            "top_alternative_meets_all_constraints": top_meets,
            "review_status": "review_required" if (locus, gno) in BOUNDARY_REVIEW
            else r["slot_status"],
            "review_note": (
                "人工暂缓槽位：不批准替换；不得自动批准（替代候选统计为 revision1 重算）"
                if (locus, gno) in BOUNDARY_REVIEW else
                "额外发现的边界窗口辅助槽位：不得标记为严格域内；"
                + ("双 guide 删除区间覆盖所选域，按 conditional 辅助设计"
                   if d["selected_domain_overlap_bp"] > 0 else
                   "双 guide 删除区间未覆盖所选域，需人工复核")),
            "alternative_scope": "excludes the two selected guides of this gene",
        })
    if b_rows:
        write_tsv(OUT / "boundary_window_review.tsv", list(b_rows[0].keys()), b_rows)

    # ---- LOC_Os11g02480 review candidate record ----
    cand_rows = [r for r in r1_all if r["protospacer"] == REVIEW_CANDIDATE]
    cand_out = []
    if cand_rows:
        x = cand_rows[0]
        mt = meta["LOC_Os11g02480"]
        t = mt["tx"]
        cut = int(x["cut_site"])
        off = t.cds_offset_of_genomic(cut)
        aa = (off - 1) // 3 + 1 if off else None
        in_sel = any(ps <= aa <= pe for ps, pe in mt["ranges"]) if aa else False
        gdist = max(mt["span"][0] - cut, cut - mt["span"][1], 0) if mt["span"] else ""
        dist_aa = min(0 if ps <= aa <= pe else min(abs(aa - ps), abs(aa - pe))
                      for ps, pe in mt["ranges"]) if aa else ""
        gs = int(x["guide_start"])
        seq = genome[x["chrom"]]
        ok_ps = seq[gs - 1:gs - 1 + 20] == x["protospacer"] if x["strand"] == "+" \
            else seq[gs - 1:gs - 1 + 20] == revcomp(x["protospacer"])
        ok_pam = (seq[gs + 19:gs + 22] == x["pam"]) if x["strand"] == "+" \
            else (seq[gs - 4:gs - 1] == revcomp(x["pam"]))
        dec = r1_dec.get(REVIEW_CANDIDATE, {})
        cand_out.append({
            "baseline_version": BASELINE_VERSION,
            "reference_genome": REFERENCE,
            "generated_at": NOW,
            "locus": "LOC_Os11g02480", "symbol": mt["symbol"],
            "protospacer": x["protospacer"], "pam": x["pam"],
            "chrom": x["chrom"], "guide_start": x["guide_start"],
            "guide_end": x["guide_end"], "strand": x["strand"],
            "cut_site": cut, "genome_protospacer_match": "yes" if ok_ps else "no",
            "genome_pam_match": "yes" if ok_pam else "no",
            "aa_pos": aa, "selected_domain": f"{mt['acc']}(aa{mt['ds']}-{mt['de']})",
            "strict_inside_selected_domain": "yes" if in_sel else "no",
            "domain_edge_status": "strict_inside" if in_sel
            else ("within_30bp_window" if x.get("in_domain") == "yes" else "outside"),
            "domain_distance_aa": dist_aa,
            "domain_genomic_distance_bp": gdist,
            "deepspcas9": x.get("_deep", ""),
            "off_max_cfd_screen": x.get("off_max_cfd_screen", ""),
            "off_n_le4mm_screen": x.get("off_n_le4mm_screen", ""),
            "off_host_cds_screen": x.get("off_host_cds_screen", ""),
            "coverage": x.get("coverage", ""),
            "bulge_gate": dec.get("gate", x.get("bulge_gate", "")),
            "bulge_reason": dec.get("reason", ""),
            "risk_assessment": (
                f"bulge_gate={dec.get('gate', 'review')} (hold)：未通过 Bulge 安全闸门"
                f"（{dec.get('reason', '')}），不得绕过；即使解除，该候选位于所选 "
                f"{mt['acc']} 域边界外 {dist_aa} aa / {gdist} bp"
                + ("（±30bp 窗口内，并非严格域内）" if x.get("in_domain") == "yes"
                   else "（超出 ±30bp 窗口，域外）")
                + "；人工决策维持暂缓，不纳入正式 Phase B"),
            "recommendation": "review_required（不得自动纳入正式候选/Phase B）",
        })
    if cand_out:
        write_tsv(OUT / "LOC_Os11g02480_candidate_review.tsv",
                  list(cand_out[0].keys()), cand_out)

    # ---- Phase A audit summary ----
    n_slots = len(slot_rows)
    from collections import Counter
    sc = Counter(r["slot_status"] for r in slot_rows)
    gc = Counter(r["gene_status"] for r in gene_rows)
    n_formal = len(formal_guides)
    n_formal_genes = len(formal_loci)
    fail = []
    if n_slots != 94 or len(gene_rows) != 47:
        fail.append(f"expected 94 slots / 47 genes, got {n_slots}/{len(gene_rows)}")
    if any(r["design_status"] in ("review_required", "no_valid_design")
           for r in formal_guides):
        fail.append("formal guides contain review_required/no_valid_design")
    if any(r["bulge_gate"] != "pass" for r in formal_guides):
        fail.append("formal guides with bulge_gate != pass")
    if any(float(r["off_max_cfd"] or 0) > 0.6 for r in formal_guides):
        fail.append("formal guides with off_max_cfd > 0.6")
    if any(int(r.get("bsai_n_sites", 0) or 0) > 0 for r in formal_guides):
        fail.append("formal guide carries internal BsaI site")
    for locus, gs in by_gene.items():
        if len(gs) == 2 and abs(int(gs[0]["cut_site"]) - int(gs[1]["cut_site"])) < 50:
            fail.append(f"{locus}: cut spacing < 50")
    slot_by_key = {(r["locus"], r["guide_no"]): r for r in slot_rows}
    aux_outside_ok = AUX_CONDITIONAL | AUX_PIN_SLOTS
    for r in formal_guides:
        sk = (r["candidate"], r["guide_no"])
        edge = slot_by_key.get(sk, {}).get("domain_edge_status", "")
        if edge == "outside" and sk not in aux_outside_ok:
            fail.append(f"{sk[0]} g{sk[1]}: formal guide outside selected domain")
        if edge == "within_30bp_window" and sk in BOUNDARY_REVIEW:
            fail.append(f"{sk[0]} g{sk[1]}: boundary review slot in formal set")
    # pinned replacements: approved sequences must be formally selected
    formal_keys = {(r["candidate"], r["guide_no"]): r["protospacer"]
                   for r in formal_guides}
    for k, ps in APPROVED_REPLACEMENTS.items():
        if k not in formal_keys:
            fail.append(f"approved replacement {k[0]} g{k[1]} not formally included")
        elif formal_keys[k] != ps:
            fail.append(f"approved replacement {k[0]} g{k[1]} sequence mismatch")
    # old BsaI-carrying guide must not survive anywhere in the selection
    if any(r["protospacer"] == OLD_BSAI_GUIDE for r in r1_guides):
        fail.append("old internal-BsaI guide still selected in revision1")
    # no unexpected slot changes vs vfinal3
    unexpected = [c for c in ch_rows
                  if c["changed"] == "yes"
                  and c["change_reason"] != "approved_replacement"]
    if unexpected:
        fail.append("unexpected slot changes vs vfinal3: "
                    + "; ".join(f"{c['locus']} g{c['guide_no']}"
                                for c in unexpected[:12]))
    if any(r["verification_status"] == "FAIL" for r in ver_rows):
        fail.append("approved replacement verification FAIL: "
                    + "; ".join(f"{r['locus']} g{r['slot_guide_no']}"
                                for r in ver_rows
                                if r["verification_status"] == "FAIL"))
    audit_lines = []
    audit_lines.append("vfinal3_revision1 Phase A 状态与审计摘要")
    audit_lines.append("=" * 72)
    audit_lines.append(f"基准: {BASELINE_VERSION}")
    audit_lines.append(f"参考基因组: {REFERENCE}")
    audit_lines.append(f"生成时间: {NOW}")
    audit_lines.append(f"Phase A 全量选点: {len(gene_rows)} 基因 / {n_slots} 槽位")
    audit_lines.append(f"槽位状态: {dict(sc)}")
    audit_lines.append(f"基因状态: {dict(gc)}")
    audit_lines.append(f"正式 Phase B 基因: {n_formal_genes}; 正式 guide: {n_formal}")
    audit_lines.append(f"recipient_validation_status: 全部 recipient_validation_pending")
    audit_lines.append(f"已批准替换验证: "
                       f"{sum(1 for r in ver_rows if r['verification_status'] == 'pass')}/6 pass")
    audit_lines.append(f"与 vfinal3 槽位差异: "
                       f"{sum(1 for c in ch_rows if c['changed'] == 'yes')} 个槽位变化"
                       f"（其中已批准替换 {sum(1 for c in ch_rows if c['change_reason'] == 'approved_replacement')} 个）")
    audit_lines.append(f"自动审计失败项: {len(fail)}")
    for x in fail:
        audit_lines.append("  FAIL: " + x)
    audit_lines.append("")
    audit_lines.append("人工暂缓状态全部继承：LOC_Os03g20310 g2 review_required（不批准替换）；")
    audit_lines.append("LOC_Os11g02480 review_required（AACAGCAGCTCAAAGATCGT 不接受）；")
    audit_lines.append("LOC_Os02g45054 no_valid_design（0.7 阈值不降低）；")
    audit_lines.append("02g03960 g2 / 11g02520 g2 / 12g02440 g2 conditional 辅助设计。")
    (OUT / "phaseA_vfinal3_revision1_audit.txt").write_text(
        "\n".join(audit_lines) + "\n", encoding="utf-8")
    audit_rows = [{"check": "slots", "value": n_slots, "expected": 94},
                  {"check": "genes", "value": len(gene_rows), "expected": 47},
                  {"check": "formal_guides", "value": n_formal, "expected": ""},
                  {"check": "formal_genes", "value": n_formal_genes, "expected": ""},
                  {"check": "bsai_filter_hits_in_candidates",
                   "value": sum(1 for r in r1_all
                                if int(r.get("bsai_n_sites", 0) or 0) > 0),
                   "expected": ""},
                  {"check": "replacements_verified",
                   "value": sum(1 for r in ver_rows
                                if r["verification_status"] == "pass"),
                   "expected": 6},
                  {"check": "unexpected_slot_changes",
                   "value": len(unexpected), "expected": 0},
                  {"check": "failures", "value": len(fail), "expected": 0}]
    write_tsv(OUT / "phaseA_vfinal3_revision1_audit_summary.tsv",
              ["check", "value", "expected"], audit_rows)
    print(f"[vfinal3r1_status] slots={n_slots} genes={len(gene_rows)} "
          f"formal_genes={n_formal_genes} formal_guides={n_formal} "
          f"status={dict(sc)} replaced_verified="
          f"{sum(1 for r in ver_rows if r['verification_status'] == 'pass')}/6 "
          f"fail={len(fail)}")


if __name__ == "__main__":
    main()
