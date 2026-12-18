# -*- coding: utf-8 -*-
"""Build vfinal3 design-status ledger, formal guide set, boundary-window and
LOC_Os11g02480 candidate review records, and Phase A audit.

Inputs (read-only): results/09_crispr/opt/vfinal3/* (full fixed Phase A run),
frozen vfinal2 results for comparison.
Outputs: results/09_crispr/phaseA_vfinal3/ (and formal_guides/ for Phase B).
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
OUT = BASE / "phaseA_vfinal3"
NOW = datetime.datetime.now().strftime("%Y-%m-%d %H:%M:%S")
BASELINE_VERSION = "vfinal3 (independent, fixed coordinates; based on f773c35)"
REFERENCE = "MSU release 7 on IRGSP-1.0 (Nipponbare)"

BOUNDARY_REVIEW = {
    ("LOC_Os01g53040", "2"), ("LOC_Os03g08460", "1"),
    ("LOC_Os03g20310", "2"), ("LOC_Os09g24820", "2"),
}
AUX_CONDITIONAL = {
    ("LOC_Os02g03960", "2"), ("LOC_Os11g02520", "2"), ("LOC_Os12g02440", "2"),
}
NO_VALID_GENE = "LOC_Os02g45054"
HOLD_GENE = "LOC_Os11g02480"
REVIEW_CANDIDATE = "AACAGCAGCTCAAAGATCGT"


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
    vf3_guides = read_tsv(VF3 / "guides_selected.tsv")
    vf3_all = read_gz_tsv(VF3 / "guides_all_scored.tsv.gz")
    vf3_summary = {r["candidate"]: r for r in
                   read_tsv(VF3 / "candidate_summary.tsv")}
    vf3_dec = {}
    dec_path = VF3 / "bulge_gate_decisions.tsv"
    if dec_path.exists():
        for r in read_tsv(dec_path):
            vf3_dec[r["protospacer"]] = r
    # optional follow-up gate evaluations (boundary alternatives / 11g02480 pool)
    gate_over = {}
    for fname, key in (
            ("boundary_window_alternatives.tsv", "candidate_protospacer"),
            ("LOC_Os11g02480_in_domain_gate_followup.tsv", "protospacer")):
        p = OUT / fname
        if p.exists():
            for r in read_tsv(p):
                if r.get("bulge_gate") in ("pass", "review", "excluded"):
                    gate_over[r[key]] = {
                        "gate": r["bulge_gate"],
                        "reason": r.get("bulge_gate_reason", ""),
                    }
    vf2_guides = read_tsv(VF2 / "guides_selected.tsv")
    genome = load_genome(sorted({t.chrom for t in tx.values()}))

    # deepspcas9 for all vfinal3 candidates (needed for boundary alternatives)
    scores = batch_deepspcas9(genome, vf3_all)
    for r, sc in zip(vf3_all, scores):
        r["_deep"] = sc

    by_gene = defaultdict(list)
    for g in vf3_guides:
        by_gene[g["candidate"]].append(g)
    for k in by_gene:
        by_gene[k].sort(key=lambda r: int(r["guide_no"]))

    meta = {}
    for locus, fam, sym in cands:
        m = members.get(locus, {})
        iso = m.get("isoform_used") or vf3_summary.get(locus, {}).get("isoform", "")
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

    # pair deletion analysis for all 47 genes from vf3 selection
    pair = {}
    for locus, gs in by_gene.items():
        mt = meta[locus]
        iso = mt["isoform"]
        d = analyze_deletion(gs, mt["tx"], pfam.get(iso, []), interpro.get(iso, []))
        # selected-domain CDS overlap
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
            if locus == NO_VALID_GENE:
                status = "no_valid_design"
                reason = ("16 个域内候选 off_max_cfd_screen 全部 >0.7；当前 N 端 guide "
                          "不在所选域 PS50157(aa95-117) 内，不构成正式结构域靶向设计；"
                          "仅保留为探索性非域内候选")
            elif locus == HOLD_GENE:
                status = "review_required"
                reason = ("暂缓批准：两条 fallback guide 均不在 WRKY 域 PF03106(aa44-105) 内；"
                          "候选 AACAGCAGCTCAAAGATCGT bulge_gate=review (hold)，"
                          "需独立审核后再决定")
            elif key in BOUNDARY_REVIEW:
                status = "review_required"
                reason = (f"边界窗口：所选域 {mt['acc']}(aa{mt['ds']}-{mt['de']}) 外 "
                          f"{gd['dist_aa']} aa / {gd['gdist']} bp（±30bp 窗口内），"
                          "需人工确认边界切割是否破坏结构域")
            elif key in AUX_CONDITIONAL:
                status = "conditional"
                reason = (f"辅助删除设计（非域内 fallback）：aa{gd['aa']}，"
                          f"edge={gd['edge']}；不得标记为结构域靶向 guide")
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
                reason = "严格落入所选结构域；自动化检查通过"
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
        elif "review_required" in sts:
            gstatus = "review_required"
        elif "conditional" in sts:
            gstatus = "conditional"
        elif all(s == "approved" for s in sts):
            gstatus = "approved"
        else:
            gstatus = "review_required"
        included = "yes" if all(s in ("approved", "conditional") for s in sts) else "no"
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
    write_tsv(OUT / "vfinal3_slot_status.tsv",
              list(slot_rows[0].keys()), slot_rows)
    write_tsv(OUT / "vfinal3_gene_status.tsv",
              list(gene_rows[0].keys()), gene_rows)

    # formal guide files for Phase B
    fcols = list(formal_guides[0].keys()) if formal_guides else []
    write_tsv(OUT / "vfinal3_guides_formal.tsv", fcols, formal_guides)
    write_tsv(OUT / "formal_guides" / "guides_selected.tsv", fcols, formal_guides)
    formal_loci = {r["candidate"] for r in formal_guides}
    fsum = [vf3_summary[l] for l in sorted(formal_loci) if l in vf3_summary]
    write_tsv(OUT / "formal_guides" / "candidate_summary.tsv",
              list(fsum[0].keys()) if fsum else [], fsum)
    formal_ps = {(r["candidate"], r["protospacer"]) for r in formal_guides}
    fall = []
    for r in vf3_all:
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

    # ---- boundary-window review (4 explicit + any additional window slots) ----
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
        # strict-domain alternatives (exclude the two guides already selected
        # for this gene, i.e. the boundary slot itself and its partner)
        exclude_ps = {r["protospacer"]}
        if partner:
            exclude_ps.add(partner["protospacer"])
        alt = []
        for x in vf3_all:
            if x["locus"] != locus or x["protospacer"] in exclude_ps:
                continue
            t = mt["tx"]
            cut = int(x["cut_site"])
            off = t.cds_offset_of_genomic(cut)
            aa = (off - 1) // 3 + 1 if off else None
            in_sel = any(ps <= aa <= pe for ps, pe in mt["ranges"]) if aa else False
            if not in_sel:
                continue
            dec = vf3_dec.get(x["protospacer"]) or gate_over.get(x["protospacer"]) or {}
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
                "显式边界窗口待审核槽位：不得自动批准；需确认边界切割是否破坏结构域"
                if (locus, gno) in BOUNDARY_REVIEW else
                "额外发现的边界窗口辅助槽位：不得标记为严格域内；"
                + ("双 guide 删除区间覆盖所选域，按 conditional 辅助设计"
                   if d["selected_domain_overlap_bp"] > 0 else
                   "双 guide 删除区间未覆盖所选域，需人工复核")),
            # 注: 替代候选统计已排除本基因已选中的两条 guide
            "alternative_scope": "excludes the two selected guides of this gene",
        })
    if b_rows:
        write_tsv(OUT / "boundary_window_review.tsv", list(b_rows[0].keys()), b_rows)

    # ---- LOC_Os11g02480 review candidate record ----
    cand_rows = [r for r in vf3_all if r["protospacer"] == REVIEW_CANDIDATE]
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
        dec = vf3_dec.get(REVIEW_CANDIDATE, {})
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
                + "；需人工审核其 bulge 宿主位点及脱靶背景后再决定"),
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
    for locus, gs in by_gene.items():
        if len(gs) == 2 and abs(int(gs[0]["cut_site"]) - int(gs[1]["cut_site"])) < 50:
            fail.append(f"{locus}: cut spacing < 50")
    slot_by_key = {(r["locus"], r["guide_no"]): r for r in slot_rows}
    for r in formal_guides:
        sk = (r["candidate"], r["guide_no"])
        edge = slot_by_key.get(sk, {}).get("domain_edge_status", "")
        if edge == "outside" and sk not in AUX_CONDITIONAL:
            fail.append(f"{sk[0]} g{sk[1]}: formal guide outside selected domain")
        if edge == "within_30bp_window" and sk in BOUNDARY_REVIEW:
            fail.append(f"{sk[0]} g{sk[1]}: boundary review slot in formal set")
    # independent full-rerun equivalence with the corrected baseline
    check_dir = BASE / "opt" / "vfinal2_domainfix_check"
    eq_mismatch = []
    if (check_dir / "guides_selected.tsv").exists():
        chk = {(r["candidate"], r["guide_no"]): r["protospacer"]
               for r in read_tsv(check_dir / "guides_selected.tsv")}
        rec = read_tsv(BASE / "phaseA_domain_fix_audit" /
                       "phaseA_domain_recalculation.tsv")
        affected = {r["locus"] for r in rec
                    if r["in_domain_changed"] == "yes"
                    or r["place_rank_changed"] == "yes"}
        vf2g = {(r["candidate"], r["guide_no"]): r["protospacer"]
                for r in vf2_guides}
        vf3g = {(r["candidate"], r["guide_no"]): r["protospacer"]
                for r in vf3_guides}
        for locus in sorted(meta):
            for gno in ("1", "2"):
                exp = chk.get((locus, gno)) if locus in affected \
                    else vf2g.get((locus, gno))
                got = vf3g.get((locus, gno))
                if exp is not None and got != exp:
                    eq_mismatch.append((locus, gno, exp, got,
                                        "affected" if locus in affected else "unaffected"))
    if eq_mismatch:
        fail.append("vfinal3 full rerun differs from corrected baseline in "
                    f"{len(eq_mismatch)} slots: "
                    + "; ".join(f"{l} g{g}" for l, g, *_ in eq_mismatch[:12]))
    audit_lines = []
    audit_lines.append("vfinal3 Phase A 状态与审计摘要")
    audit_lines.append("=" * 72)
    audit_lines.append(f"基准: {BASELINE_VERSION}")
    audit_lines.append(f"参考基因组: {REFERENCE}")
    audit_lines.append(f"生成时间: {NOW}")
    audit_lines.append(f"Phase A 全量选点: {len(gene_rows)} 基因 / {n_slots} 槽位")
    audit_lines.append(f"槽位状态: {dict(sc)}")
    audit_lines.append(f"基因状态: {dict(gc)}")
    audit_lines.append(f"正式 Phase B 基因: {n_formal_genes}; 正式 guide: {n_formal}")
    audit_lines.append(f"recipient_validation_status: 全部 recipient_validation_pending")
    audit_lines.append(f"独立全量重跑与校正基线一致性: "
                       f"{'一致' if not eq_mismatch else f'{len(eq_mismatch)} 个槽位不一致'}")
    for m in eq_mismatch:
        audit_lines.append(f"  MISMATCH {m[0]} g{m[1]} expected={m[2]} got={m[3]} ({m[4]})")
    audit_lines.append(f"自动审计失败项: {len(fail)}")
    for x in fail:
        audit_lines.append("  FAIL: " + x)
    audit_lines.append("")
    audit_lines.append("已批准/条件接受/待审核/无合格设计状态均已写入 vfinal3_slot_status.tsv 与 vfinal3_gene_status.tsv。")
    (OUT / "phaseA_vfinal3_audit.txt").write_text(
        "\n".join(audit_lines) + "\n", encoding="utf-8")
    audit_rows = [{"check": "slots", "value": n_slots, "expected": 94},
                  {"check": "genes", "value": len(gene_rows), "expected": 47},
                  {"check": "formal_guides", "value": n_formal, "expected": ""},
                  {"check": "formal_genes", "value": n_formal_genes, "expected": ""},
                  {"check": "equivalence_mismatches", "value": len(eq_mismatch), "expected": 0},
                  {"check": "failures", "value": len(fail), "expected": 0}]
    write_tsv(OUT / "phaseA_vfinal3_audit_summary.tsv",
              ["check", "value", "expected"], audit_rows)
    print(f"[vfinal3_status] slots={n_slots} genes={len(gene_rows)} "
          f"formal_genes={n_formal_genes} formal_guides={n_formal} "
          f"status={dict(sc)} fail={len(fail)}")


if __name__ == "__main__":
    main()
