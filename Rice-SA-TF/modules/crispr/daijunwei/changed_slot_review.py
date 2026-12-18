# -*- coding: utf-8 -*-
"""Biological review of Phase A changed slots and remaining non-domain picks.

Reads (does not modify):
  results/09_crispr/phaseA_domain_fix_audit/phaseA_selection_diff.tsv
  results/09_crispr/phaseA_domain_fix_audit/phaseA_domain_recalculation.tsv
  results/09_crispr/opt/vfinal2/guides_selected.tsv
  results/09_crispr/opt/vfinal2_domainfix_check/guides_selected.tsv
Writes:
  results/09_crispr/phaseA_changed_slot_review/
    changed_slots_biological_review.tsv  (28 changed slots)
    non_domain_selection_review.tsv      (7 remaining non-domain slots)
    changed_slot_review_summary.txt
    README.txt
"""
import csv
import datetime
import sys
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
CRISPR_DIR = ROOT / "modules" / "crispr"
if str(CRISPR_DIR) not in sys.path:
    sys.path.insert(0, str(CRISPR_DIR))

from design_iterations import load_all_candidates  # noqa: E402
from design_targets import FAMILY_DOMAIN  # noqa: E402
from functional_review import clean, load_annotations, read_tsv, write_tsv  # noqa: E402
from reference import domain_genomic_interval, load_transcripts  # noqa: E402

BASE = ROOT / "results" / "09_crispr"
VF2 = BASE / "opt" / "vfinal2"
CHECK = BASE / "opt" / "vfinal2_domainfix_check"
AUDIT = BASE / "phaseA_domain_fix_audit"
OUT = BASE / "phaseA_changed_slot_review"
NOW = datetime.datetime.now().strftime("%Y-%m-%d %H:%M:%S")
BASELINE_VERSION = "vfinal2 (commit 971479f)"
REFERENCE = "MSU release 7 on IRGSP-1.0 (Nipponbare)"


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    tx = load_transcripts()
    brief, rapmap, rapann, pfam, interpro, go = load_annotations()
    cands, members, paralogs = load_all_candidates()
    summ = {r["candidate"]: r for r in read_tsv(VF2 / "candidate_summary.tsv")}
    diff = read_tsv(AUDIT / "phaseA_selection_diff.tsv")
    rec_rows = read_tsv(AUDIT / "phaseA_domain_recalculation.tsv")
    rec = {(r["locus"], r["protospacer"]): r for r in rec_rows}
    oldsel = {(r["candidate"], r["protospacer"]): r
              for r in read_tsv(VF2 / "guides_selected.tsv")}
    newsel_rows = []
    if (CHECK / "guides_selected.tsv").exists():
        newsel_rows = read_tsv(CHECK / "guides_selected.tsv")
    newsel = {(r["candidate"], r["protospacer"]): r for r in newsel_rows}
    newsel_all = dict(oldsel)
    newsel_all.update(newsel)
    # corrected selection for affected genes = check dir; unaffected = vf2
    affected = sorted({r["locus"] for r in rec_rows
                       if r["in_domain_changed"] == "yes"
                       or r["place_rank_changed"] == "yes"})
    affected_set = set(affected)
    corr_sel = defaultdict(list)
    for r in read_tsv(VF2 / "guides_selected.tsv"):
        if r["candidate"] not in affected_set:
            corr_sel[r["candidate"]].append(r)
    for r in newsel_rows:
        corr_sel[r["candidate"]].append(r)
    for k in corr_sel:
        corr_sel[k].sort(key=lambda x: int(x["guide_no"]))
    old_by_gene = defaultdict(list)
    for r in read_tsv(VF2 / "guides_selected.tsv"):
        old_by_gene[r["candidate"]].append(r)
    for k in old_by_gene:
        old_by_gene[k].sort(key=lambda x: int(x["guide_no"]))
    dec = {}
    for p in (VF2 / "bulge_gate_decisions.tsv",
              CHECK / "bulge_gate_decisions.tsv"):
        if p.exists():
            for row in read_tsv(p):
                dec[row["protospacer"]] = row

    def selected_domain_ranges(iso, acc, ds, de):
        """Protein aa ranges for the selected domain acc (Pfam or InterPro)."""
        ranges = []
        if not acc:
            return [(ds, de)] if ds and de else []
        base = acc.split(".")[0]
        for a, _name, ps, pe, _ev in pfam.get(iso, []):
            if a.split(".")[0] == base:
                ranges.append((ps, pe))
        for macc, _desc, ms, me, _ipracc, _iprdesc in interpro.get(iso, []):
            if macc == acc or macc.split(".")[0] == base:
                ranges.append((ms, me))
        if not ranges and ds and de:
            ranges.append((ds, de))
        return sorted(set(ranges))

    def gene_meta(locus):
        m = members.get(locus, {})
        fam = summ.get(locus, {}).get("family", "")
        iso = m.get("isoform_used") or summ.get(locus, {}).get("isoform", "")
        t = tx[iso]
        acc = m.get("pfam_domain") or FAMILY_DOMAIN.get(fam)
        ds = int(m.get("domain_start", 0) or 0)
        de = int(m.get("domain_end", 0) or 0)
        span = None
        if acc and ds and de:
            lo, hi = domain_genomic_interval(t, acc, ds, de)
            span = (min(lo, hi), max(lo, hi))
        rapids = sorted(rapmap.get(locus, []))
        rapdesc = ""
        if rapids and rapids[0] in rapann:
            rapdesc = clean(rapann[rapids[0]].get("Description", ""), 220)
        b = brief.get(locus, {})
        return {
            "isoform": iso, "strand": t.strand, "tx": t,
            "family": fam, "acc": acc or "", "ds": ds, "de": de,
            "domain_ranges": selected_domain_ranges(iso, acc, ds, de),
            "span": span, "rap_id": rapids[0] if rapids else "NA",
            "rap_description": rapdesc or "NA",
            "msu_annotation": clean(b.get("annotation", ""), 160),
            "protein_length_aa": t.spliced_len // 3,
        }

    def guide_metrics(locus, protospacer, meta, sel_map):
        r = rec.get((locus, protospacer), {})
        s = sel_map.get((locus, protospacer), {})
        cut = int(r.get("cut_site", 0)) if r.get("cut_site") else 0
        t = meta["tx"]
        cds_off = t.cds_offset_of_genomic(cut) if cut else None
        aa = (cds_off - 1) // 3 + 1 if cds_off else None
        iso = meta["isoform"]
        pf_hit = []
        if aa:
            for acc, name, ps, pe, _ev in pfam.get(iso, []):
                if ps <= aa <= pe:
                    pf_hit.append(f"{acc}:{name}(aa{ps}-{pe})")
        ip_hit = []
        if aa:
            seen = set()
            for macc, desc, ms, me, ipracc, iprdesc in interpro.get(iso, []):
                if ipracc == "N/A":
                    continue
                if ms <= aa <= me and (ipracc, iprdesc) not in seen:
                    seen.add((ipracc, iprdesc))
                    ip_hit.append(f"{ipracc}:{iprdesc}")
        in_sel = any(ps <= aa <= pe for ps, pe in meta["domain_ranges"]) if aa else False
        dist_aa = None
        if aa and meta["domain_ranges"]:
            dist_aa = min(0 if ps <= aa <= pe else
                          min(abs(aa - ps), abs(aa - pe))
                          for ps, pe in meta["domain_ranges"])
        gdist = None
        if cut and meta["span"]:
            lo, hi = meta["span"]
            gdist = max(lo - cut, cut - hi, 0)
        in_dom = r.get("corrected_in_domain", "") == "yes"
        if in_sel:
            edge = "strict_inside"
        elif in_dom:
            edge = "within_30bp_window"
        else:
            edge = "outside"
        return {
            "protospacer": protospacer,
            "cut_site": cut,
            "cds_offset": "" if cds_off is None else cds_off,
            "aa_pos": "" if aa is None else aa,
            "in_domain_corrected": r.get("corrected_in_domain", ""),
            "in_domain_buggy": r.get("old_in_domain", ""),
            "place_rank_corrected": r.get("corrected_place_rank", ""),
            "place_rank_buggy": r.get("old_place_rank", ""),
            "sort_rank_corrected": r.get("corrected_sort_rank", ""),
            "deepspcas9": s.get("deepspcas9", r.get("deepspcas9", "")),
            "off_max_cfd": s.get("off_max_cfd", ""),
            "coverage": s.get("coverage", r.get("coverage", "")),
            "bulge_gate": s.get("bulge_gate", ""),
            "bulge_max_prob": s.get("bulge_max_prob", ""),
            "inside_pfam": "; ".join(pf_hit) or "none",
            "inside_interpro": "; ".join(ip_hit[:4]) or "none",
            "inside_selected_domain": "yes" if in_sel else "no",
            "domain_edge_status": edge,
            "domain_distance_aa": "" if dist_aa is None else dist_aa,
            "domain_genomic_distance_bp": "" if gdist is None else gdist,
        }

    # ---- 28 changed slots ----
    changed_rows = [r for r in diff if r["slot_changed"] == "yes"]
    changed_out = []
    for r in changed_rows:
        locus = r["locus"]
        meta = gene_meta(locus)
        old = guide_metrics(locus, r["old_protospacer"], meta, oldsel)
        new = guide_metrics(locus, r["corrected_protospacer"], meta, newsel)
        old_slots = [f"g{x['guide_no']}" for x in old_by_gene.get(locus, [])
                     if x["protospacer"] == r["corrected_protospacer"]]
        # biological rationale template (data-driven; selected domain may be Pfam or InterPro)
        oedge, nedge = old["domain_edge_status"], new["domain_edge_status"]
        if nedge == "strict_inside" and oedge != "strict_inside":
            rationale = ("旧 guide 因负链坐标 bug 被误判为域内，但实际位于所选保守域"
                         f"外/边界窗口（{oedge}）；新 guide 严格落在所选保守域内，"
                         "修复后域内优先排序使其入选。")
            plaus = "合理（纠正域外/边界误选，新 guide 严格域内）"
        elif oedge == "strict_inside" and nedge == "strict_inside":
            rationale = ("新旧 guide 均严格落在所选保守域内；替换由校正后排序/活性/"
                         "覆盖等指标变化引起，需结合活性与脱靶指标确认。")
            plaus = "合理（域内替换，需结合指标）"
        elif nedge == "within_30bp_window":
            rationale = (f"新 guide 位于所选保守域边界外但在 ±30 bp 窗口内"
                         f"（aa 距离 {new['domain_distance_aa']} aa，基因组距离 "
                         f"{new['domain_genomic_distance_bp']} bp）；in_domain=yes 但"
                         "严格结构域边界外，需确认边界切割是否仍破坏结构域/功能。")
            plaus = "边界窗口（需确认）"
        elif oedge == "strict_inside" and nedge == "outside":
            rationale = ("旧 guide 严格位于所选保守域内，而新 guide 不在域内且超出"
                         "±30 bp 窗口，需人工复核（可能为排序/覆盖/脱靶约束导致）。")
            plaus = "需人工复核（旧域内→新域外）"
        else:
            rationale = ("新旧 guide 均不在所选保守域内（非域内 fallback 或该基因"
                         "无合格域内候选），需结合基因功能与域外位点评估。")
            plaus = "需人工复核（非域内）"
        concerns = []
        if nedge == "within_30bp_window":
            concerns.append(f"新 guide 仅位于域边界 ±30bp 窗口内 (aa距离 "
                            f"{new['domain_distance_aa']}, 基因组距离 "
                            f"{new['domain_genomic_distance_bp']}bp)")
        if nedge == "outside":
            concerns.append("新 guide 不在所选结构域内")
        try:
            if new["deepspcas9"] != "" and float(new["deepspcas9"]) < 50:
                concerns.append(f"新 guide DeepSpCas9 偏低 ({new['deepspcas9']})")
        except Exception:
            pass
        try:
            if new["off_max_cfd"] != "" and float(new["off_max_cfd"]) > 0.55:
                concerns.append(f"新 guide off_max_cfd 接近上限 ({new['off_max_cfd']})")
        except Exception:
            pass
        if new["coverage"] != "" and abs(float(new["coverage"]) - 1.0) > 1e-9:
            concerns.append(f"新 guide coverage={new['coverage']} (非全覆盖)")
        if new["bulge_gate"] and new["bulge_gate"] != "pass":
            concerns.append(f"new bulge_gate={new['bulge_gate']}")
        changed_out.append({
            "baseline_version": BASELINE_VERSION,
            "reference_genome": REFERENCE,
            "generated_at": NOW,
            "locus": locus, "symbol": r["symbol"], "family": meta["family"],
            "strand": meta["strand"], "isoform": meta["isoform"],
            "protein_length_aa": meta["protein_length_aa"],
            "selected_domain": f"{meta['acc']}(aa{meta['ds']}-{meta['de']})",
            "domain_genomic_span_corrected":
                f"{meta['span'][0]}-{meta['span'][1]}" if meta["span"] else "",
            "guide_no": r["guide_no"],
            "old_protospacer": old["protospacer"],
            "old_cut_site": old["cut_site"],
            "old_cds_offset": old["cds_offset"],
            "old_aa_pos": old["aa_pos"],
            "old_in_domain_buggy": old["in_domain_buggy"],
            "old_in_domain_corrected": old["in_domain_corrected"],
            "old_place_rank_corrected": old["place_rank_corrected"],
            "old_inside_selected_domain": old["inside_selected_domain"],
            "old_domain_edge_status": old["domain_edge_status"],
            "old_domain_distance_aa": old["domain_distance_aa"],
            "old_domain_genomic_distance_bp": old["domain_genomic_distance_bp"],
            "old_inside_pfam": old["inside_pfam"],
            "old_inside_interpro": old["inside_interpro"],
            "old_deepspcas9": old["deepspcas9"],
            "old_off_max_cfd": old["off_max_cfd"],
            "old_coverage": old["coverage"],
            "old_bulge_gate": old["bulge_gate"],
            "new_protospacer": new["protospacer"],
            "new_cut_site": new["cut_site"],
            "new_cds_offset": new["cds_offset"],
            "new_aa_pos": new["aa_pos"],
            "new_in_domain_corrected": new["in_domain_corrected"],
            "new_place_rank_corrected": new["place_rank_corrected"],
            "new_inside_selected_domain": new["inside_selected_domain"],
            "new_domain_edge_status": new["domain_edge_status"],
            "new_domain_distance_aa": new["domain_distance_aa"],
            "new_domain_genomic_distance_bp": new["domain_genomic_distance_bp"],
            "new_inside_pfam": new["inside_pfam"],
            "new_inside_interpro": new["inside_interpro"],
            "new_deepspcas9": new["deepspcas9"],
            "new_off_max_cfd": new["off_max_cfd"],
            "new_coverage": new["coverage"],
            "new_bulge_gate": new["bulge_gate"],
            "new_bulge_max_prob": new["bulge_max_prob"],
            "new_was_old_slot": ",".join(old_slots) or "none",
            "rap_id": meta["rap_id"], "rap_description": meta["rap_description"],
            "msu_annotation": meta["msu_annotation"],
            "biological_rationale": rationale,
            "biological_plausibility": plaus,
            "concerns": "; ".join(concerns),
        })
    write_tsv(OUT / "changed_slots_biological_review.tsv",
              list(changed_out[0].keys()), changed_out)

    # ---- 7 remaining non-domain selected slots ----
    non_dom = []
    for r in diff:
        if r["corrected_protospacer"] and r["corrected_in_domain"] == "no":
            locus = r["locus"]
            meta = gene_meta(locus)
            g = guide_metrics(locus, r["corrected_protospacer"], meta, newsel_all)
            # all corrected in-domain candidates in pool
            in_pool = [x for x in rec_rows
                       if x["locus"] == locus
                       and x["corrected_in_domain"] == "yes"]
            in_pool.sort(key=lambda x: int(x["corrected_sort_rank"]))
            top = in_pool[0] if in_pool else None
            sel_cuts = [int(x["cut_site"]) for x in corr_sel.get(locus, [])]
            def _sc(x):
                return float(x["off_max_cfd_screen"] or 0)
            n06 = sum(1 for x in in_pool if _sc(x) <= 0.6)
            n07 = sum(1 for x in in_pool if _sc(x) <= 0.7)
            n06sp = sum(1 for x in in_pool if _sc(x) <= 0.6
                        and all(abs(int(x["cut_site"]) - c) >= 50
                                for c in sel_cuts))
            n07sp = sum(1 for x in in_pool if _sc(x) <= 0.7
                        and all(abs(int(x["cut_site"]) - c) >= 50
                                for c in sel_cuts))
            gate_review = [x for x in in_pool
                           if dec.get(x["protospacer"], {}).get("gate") == "review"]
            if not in_pool:
                why = "该基因候选池中无校正后域内候选"
            elif n07 == 0:
                why = (f"全部 {len(in_pool)} 个域内候选 off_max_cfd_screen > 0.7"
                       f"（脱靶上限），无域内候选可用；回退域外 guide "
                       f"(place_rank {g['place_rank_corrected']}, aa {g['aa_pos']})")
            elif n06 == 0:
                why = (f"域内候选 {len(in_pool)} 个，仅 {n07} 个 screen<=0.7、"
                       f"0 个 screen<=0.6；0.6 上限下无可用域内候选"
                       + (f"；其中 {len(gate_review)} 个 bulge_gate=review (hold)"
                          if gate_review else "")
                       + f"；回退域外 guide (place_rank {g['place_rank_corrected']}, "
                         f"aa {g['aa_pos']})")
            else:
                why = (f"域内候选 {len(in_pool)} 个：screen<=0.6 {n06} / <=0.7 {n07}；"
                       f"与已选 guide 间距>=50bp 后 <=0.6 {n06sp} / <=0.7 {n07sp}"
                       + (f"；其中 {len(gate_review)} 个 bulge_gate=review (hold)，"
                          f"唯一 screen<=0.6 候选被 hold，其余域内候选 screen>0.6"
                          if (gate_review and n06 == len(gate_review)) else
                          (f"；其中 {len(gate_review)} 个 bulge_gate=review (hold)"
                           if gate_review else ""))
                       + f"；回退域外 guide (place_rank {g['place_rank_corrected']}, "
                         f"aa {g['aa_pos']})")
            non_dom.append({
                "baseline_version": BASELINE_VERSION,
                "reference_genome": REFERENCE,
                "generated_at": NOW,
                "locus": locus, "symbol": r["symbol"],
                "family": meta["family"], "strand": meta["strand"],
                "isoform": meta["isoform"],
                "protein_length_aa": meta["protein_length_aa"],
                "selected_domain": f"{meta['acc']}(aa{meta['ds']}-{meta['de']})",
                "domain_genomic_span_corrected":
                    f"{meta['span'][0]}-{meta['span'][1]}" if meta["span"] else "",
                "guide_no": r["guide_no"],
                "protospacer": g["protospacer"],
                "cut_site": g["cut_site"],
                "cds_offset": g["cds_offset"],
                "aa_pos": g["aa_pos"],
                "place_rank_corrected": g["place_rank_corrected"],
                "deepspcas9": g["deepspcas9"],
                "off_max_cfd": g["off_max_cfd"],
                "coverage": g["coverage"],
                "bulge_gate": g["bulge_gate"],
                "bulge_max_prob": g["bulge_max_prob"],
                "inside_selected_domain": g["inside_selected_domain"],
                "inside_pfam": g["inside_pfam"],
                "inside_interpro": g["inside_interpro"],
                "n_true_in_domain_candidates": len(in_pool),
                "n_in_domain_screen_le_0.6": n06,
                "n_in_domain_screen_le_0.7": n07,
                "n_in_domain_le0.6_spacing_ge50": n06sp,
                "n_in_domain_le0.7_spacing_ge50": n07sp,
                "n_in_domain_bulge_review": len(gate_review),
                "top_true_in_domain_candidate":
                    top["protospacer"] if top else "none",
                "top_true_in_domain_deepspcas9":
                    top["deepspcas9"] if top else "",
                "top_true_in_domain_off_max_cfd":
                    top["off_max_cfd_screen"] if top else "",
                "top_true_in_domain_sort_rank":
                    top["corrected_sort_rank"] if top else "",
                "rap_id": meta["rap_id"],
                "rap_description": meta["rap_description"],
                "msu_annotation": meta["msu_annotation"],
                "why_non_domain": why,
            })
    write_tsv(OUT / "non_domain_selection_review.tsv",
              list(non_dom[0].keys()), non_dom)

    # summary
    n_changed_genes = len({r["locus"] for r in changed_out})
    old_out_new_in = [r for r in changed_out
                      if r["old_domain_edge_status"] != "strict_inside"
                      and r["new_domain_edge_status"] == "strict_inside"]
    both_in = [r for r in changed_out
               if r["old_domain_edge_status"] == "strict_inside"
               and r["new_domain_edge_status"] == "strict_inside"]
    new_window = [r for r in changed_out
                  if r["new_domain_edge_status"] == "within_30bp_window"]
    other = [r for r in changed_out if r not in old_out_new_in
             and r not in both_in and r not in new_window]
    lines = []
    lines.append("Phase A 变化槽位生物学合理性审阅")
    lines.append("=" * 72)
    lines.append(f"基准版本: {BASELINE_VERSION}")
    lines.append(f"参考基因组: {REFERENCE}")
    lines.append(f"生成时间: {NOW}")
    lines.append(f"变化槽位数: {len(changed_out)}（{n_changed_genes} 个基因）")
    lines.append("")
    lines.append("一、总体结论")
    lines.append("-" * 72)
    lines.append(f"  旧 guide 域外/边界窗口 -> 新 guide 严格域内（纠正域外/边界误选）: {len(old_out_new_in)} 槽位")
    lines.append(f"  新旧均严格域内（排序/活性变化导致替换）: {len(both_in)} 槽位")
    lines.append(f"  新 guide 位于域边界 ±30 bp 窗口内（in_domain=yes 但严格域外）: {len(new_window)} 槽位")
    lines.append(f"  其他（需人工复核）: {len(other)} 槽位"
                 + (": " + "; ".join(
                     f"{r['locus']} g{r['guide_no']}({r['old_domain_edge_status']}"
                     f"->{r['new_domain_edge_status']})" for r in other)
                    if other else ""))
    lines.append("  说明: 域内判定使用修复后的 domain_genomic_interval / CDS offset；"
                 "Pfam/InterPro 结构域注释来自 all.pfam / all.interpro；所选保守域"
                 "可能是 Pfam 或 InterPro 签名（如 G3DSA/TIGR/TIGR01565/PS50157）；"
                 "“生物学合理性”为注释/结构域层面的推断，不是实验验证。")
    lines.append("")
    lines.append("二、逐槽位审阅")
    lines.append("-" * 72)
    for r in changed_out:
        lines.append(
            f"  {r['locus']} {r['symbol']} g{r['guide_no']} ({r['strand']}): "
            f"旧 {r['old_protospacer']} (aa{r['old_aa_pos']}, 严格域内={r['old_inside_selected_domain']}, "
            f"边界={r['old_domain_edge_status']}, Pfam={r['old_inside_pfam']}) -> "
            f"新 {r['new_protospacer']} (aa{r['new_aa_pos']}, 严格域内="
            f"{r['new_inside_selected_domain']}, 边界={r['new_domain_edge_status']}, "
            f"Pfam={r['new_inside_pfam']}, InterPro={r['new_inside_interpro']}); "
            f"DeepSpCas9 {r['old_deepspcas9']}->{r['new_deepspcas9']}; "
            f"off_max {r['old_off_max_cfd']}->{r['new_off_max_cfd']}; "
            f"coverage {r['old_coverage']}->{r['new_coverage']}; "
            f"bulge_gate={r['new_bulge_gate']}; "
            f"new_was_old_slot={r['new_was_old_slot']}; "
            f"合理性={r['biological_plausibility']}"
            + (f"; 关注={r['concerns']}" if r['concerns'] else ""))
        lines.append(f"    理由: {r['biological_rationale']}")
        if r["rap_description"] != "NA":
            lines.append(f"    RAP: {r['rap_description']}")
    lines.append("")
    lines.append("三、校正后仍为非域内的 7 个选中槽位")
    lines.append("-" * 72)
    for r in non_dom:
        lines.append(
            f"  {r['locus']} {r['symbol']} g{r['guide_no']} ({r['strand']}): "
            f"{r['protospacer']} cut={r['cut_site']} aa={r['aa_pos']} "
            f"place_rank={r['place_rank_corrected']} DeepSpCas9={r['deepspcas9']} "
            f"off_max={r['off_max_cfd']} coverage={r['coverage']} "
            f"Pfam={r['inside_pfam']} InterPro={r['inside_interpro']}; "
            f"true_in_domain={r['n_true_in_domain_candidates']} "
            f"(screen<=0.6={r['n_in_domain_screen_le_0.6']}, <=0.7={r['n_in_domain_screen_le_0.7']}, "
            f"<=0.6&spacing>=50={r['n_in_domain_le0.6_spacing_ge50']}, "
            f"<=0.7&spacing>=50={r['n_in_domain_le0.7_spacing_ge50']}, "
            f"bulge_review={r['n_in_domain_bulge_review']}); "
            f"why={r['why_non_domain']}")
    lines.append("")
    lines.append("四、需人工决策/复核事项")
    lines.append("-" * 72)
    lines.append("  1) 28 个变化槽位建议按上表逐项确认；域外->域内的替换在结构域层面"
                 "合理，但新 guide 的活性/脱靶/Bulge 指标与覆盖仍需最终确认。")
    win_desc = "; ".join(
        f"{r['locus']} g{r['guide_no']}(aa距离{r['new_domain_distance_aa']}, "
        f"基因组距离{r['new_domain_genomic_distance_bp']}bp)"
        for r in new_window)
    lines.append(f"  2) 新 guide 位于所选域边界 ±30 bp 窗口内 {len(new_window)} 个: "
                 f"{win_desc or 'none'}；其中 03g20310 g2 DeepSpCas9 偏低(36.7)，"
                 "需确认边界切割是否仍破坏结构域。")
    lines.append("  3) 7 个仍为非域内的选中槽位：02g45054 因全部域内候选脱靶 screen>0.7、"
                 "11g02480 因唯一 screen<=0.6 域内候选 bulge_gate=review、"
                 "02g03960/11g02520/12g02440 因第二域内候选与已选 guide 间距<50bp 或"
                 "screen>0.6 而回退；需确认是否接受 fallback 或调整设计（本轮未自动改）。")
    lines.append("  4) 所有结论为注释/序列推断；T0 测序与表型验证仍是最终判据。")
    (OUT / "changed_slot_review_summary.txt").write_text(
        "\n".join(lines) + "\n", encoding="utf-8")

    readme = f"""Phase A 变化槽位生物学审阅目录
==================================
基准版本: {BASELINE_VERSION}
参考基因组: {REFERENCE}
生成时间: {NOW}
生成脚本: modules/crispr/changed_slot_review.py

文件清单:
- changed_slots_biological_review.tsv  28 个变化槽位的旧/新 guide、结构域、
  活性/脱靶/Bulge/覆盖及生物学合理性审阅
- non_domain_selection_review.tsv      7 个校正后仍为非域内的选中槽位复核
- changed_slot_review_summary.txt      汇总（总体结论、逐槽位、人工复核项）
- README.txt                           本文件

说明: 仅审阅，不修改任何 guide、引物、载体或已冻结结果；域内/结构域判断
使用修复后的坐标逻辑；所有功能判断为注释/序列推断，不是实验验证。
"""
    (OUT / "README.txt").write_text(readme, encoding="utf-8")
    print(f"[changed_slot_review] outputs -> {OUT}")
    print(f"[changed_slot_review] changed={len(changed_out)} "
          f"non_domain={len(non_dom)}")


if __name__ == "__main__":
    main()
