# -*- coding: utf-8 -*-
"""Manual-review decision package for vfinal3 open items.

Covers:
  - 4 boundary-window slots (full verification of strict-domain alternatives:
    exact <=4mm off-target, bulge gate, spacing, isoform coverage, genome/PAM,
    pair deletion interval / CDS consequence / selected-domain overlap)
  - 2 extra conditional boundary guides (LOC_Os07g40570 g2, LOC_Os08g43090 g2)
  - LOC_Os11g02480 paralog co-cut assessment (LOC_Os12g02420, identity 0.969)
  - LOC_Os02g45054 strategy note (no_valid_design)
  - decision ledger and summary

Does not modify formal vfinal3 status/Phase B outputs.  All outputs go to
results/09_crispr/phaseA_vfinal3/manual_review/.
"""
import csv
import datetime
import gzip
import sys
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
CRISPR_DIR = ROOT / "modules" / "crispr"
if str(CRISPR_DIR) not in sys.path:
    sys.path.insert(0, str(CRISPR_DIR))

from constants import PROMOTER_CYCLE, PROMOTER_START_BASE  # noqa: E402
from design_iterations import load_all_candidates  # noqa: E402
from design_targets import (  # noqa: E402
    FAMILY_DOMAIN, GeneIndex, host_cds_count, host_region,
)
from functional_review import (  # noqa: E402
    analyze_deletion, clean, load_annotations, read_tsv, write_tsv,
)
from off_target import OffTargetIndex  # noqa: E402
from reference import (  # noqa: E402
    domain_genomic_interval, load_genome, load_locus_transcripts,
    load_paralog_map, load_transcripts, revcomp,
)

BASE = ROOT / "results" / "09_crispr"
VF3 = BASE / "opt" / "vfinal3"
PA = BASE / "phaseA_vfinal3"
OUT = PA / "manual_review"
NOW = datetime.datetime.now().strftime("%Y-%m-%d %H:%M:%S")
BASELINE = "vfinal3 (independent, fixed coordinates; based on f773c35)"
REFERENCE = "MSU release 7 on IRGSP-1.0 (Nipponbare)"
MAX_MM = 4
CAP = 0.7

BOUNDARY_SLOTS = [
    ("LOC_Os01g53040", "2"),
    ("LOC_Os03g08460", "1"),
    ("LOC_Os03g20310", "2"),
    ("LOC_Os09g24820", "2"),
]
CONDITIONAL_WINDOW_SLOTS = [
    ("LOC_Os07g40570", "2"),
    ("LOC_Os08g43090", "2"),
]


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
    tx = load_transcripts()
    by_locus = load_locus_transcripts(tx)
    genome = load_genome(sorted({t.chrom for t in tx.values()}))
    gene_ix = GeneIndex(tx)
    brief, rapmap, rapann, pfam5, interpro, go = load_annotations()
    cands, members, _ = load_all_candidates()
    paralogs = load_paralog_map()
    vf3_sel = read_tsv(VF3 / "guides_selected.tsv")
    vf3_all = read_gz_tsv(VF3 / "guides_all_scored.tsv.gz")
    vf3_sum = {r["candidate"]: r for r in read_tsv(VF3 / "candidate_summary.tsv")}
    alt_rows = read_tsv(PA / "boundary_window_alternatives.tsv")
    slot_status = {(r["locus"], r["guide_no"]): r
                   for r in read_tsv(PA / "vfinal3_slot_status.tsv")}
    gene_status = {r["locus"]: r for r in read_tsv(PA / "vfinal3_gene_status.tsv")}
    vf3_all_by_ps = {r["protospacer"]: r for r in vf3_all}
    sel_by_locus = defaultdict(dict)
    for g in vf3_sel:
        sel_by_locus[g["candidate"]][g["guide_no"]] = g

    meta_cache = {}

    def meta(locus):
        if locus in meta_cache:
            return meta_cache[locus]
        m = members.get(locus, {})
        iso = m.get("isoform_used") or vf3_sum.get(locus, {}).get("isoform", "")
        t = tx[iso]
        fam = vf3_sum.get(locus, {}).get("family", "")
        acc = m.get("pfam_domain") or FAMILY_DOMAIN.get(fam)
        ds = int(m.get("domain_start", 0) or 0)
        de = int(m.get("domain_end", 0) or 0)
        lo, hi = domain_genomic_interval(t, acc, ds, de)
        out = {
            "iso": iso, "tx": t, "fam": fam, "acc": acc, "ds": ds, "de": de,
            "ranges": selected_domain_ranges(iso, acc, ds, de, pfam5, interpro),
            "span": (min(lo, hi), max(lo, hi)),
            "symbol": vf3_sum.get(locus, {}).get("symbol", ""),
        }
        meta_cache[locus] = out
        return out

    def pair_metrics(locus, g_a, g_b):
        mt = meta(locus)
        iso = mt["iso"]
        d = analyze_deletion([g_a, g_b], mt["tx"], pfam5.get(iso, []),
                             interpro.get(iso, []))
        dom_offsets = set()
        for ps, pe in mt["ranges"]:
            dom_offsets.update(range((ps - 1) * 3 + 1, pe * 3 + 1))
        ov = sorted(set(d["cds_offsets"]) & dom_offsets)
        d["selected_domain_overlap_bp"] = len(ov)
        d["selected_domain_total_bp"] = len(dom_offsets)
        d["selected_domain_overlap_fraction"] = (
            round(len(ov) / len(dom_offsets), 3) if dom_offsets else 0)
        return d

    def genome_match(row):
        ps, pam = row["protospacer"], row["pam"]
        chrom, st = row["chrom"], row["strand"]
        gs, ge = int(row["guide_start"]), int(row["guide_end"])
        seq = genome[chrom]
        if st == "+":
            return (seq[gs - 1:gs - 1 + 20] == ps
                    and seq[ge:ge + 3] == pam)
        return (seq[gs - 1:gs - 1 + 20] == revcomp(ps)
                and seq[gs - 4:gs - 1] == revcomp(pam))

    def start_base_rule(locus, guide_no, ps):
        prom = PROMOTER_CYCLE[(int(guide_no) - 1) % len(PROMOTER_CYCLE)]
        return prom, ("ok" if ps[0] == PROMOTER_START_BASE.get(prom, "")
                      else "mismatch")

    # ---------------- shortlist candidates for verification ----------------
    valid = [r for r in alt_rows if r.get("valid_approved_candidate") == "yes"]
    by_slot = defaultdict(list)
    for r in valid:
        by_slot[(r["slot_locus"], r["slot_guide_no"])].append(r)

    shortlist = {}
    for key in BOUNDARY_SLOTS + CONDITIONAL_WINDOW_SLOTS:
        locus, gno = key
        partner_no = "2" if gno == "1" else "1"
        partner = sel_by_locus[locus][partner_no]
        cur = sel_by_locus[locus][gno]
        cur_d = pair_metrics(locus, cur, partner)
        cand_list = []
        for r in by_slot.get(key, []):
            ps = r["candidate_protospacer"]
            alt = vf3_all_by_ps.get(ps)
            if alt is None:
                continue
            d = pair_metrics(locus, alt, partner)
            rec = {
                "slot_locus": locus,
                "slot_symbol": r.get("slot_symbol", ""),
                "slot_guide_no": gno,
                "slot_protospacer": cur["protospacer"],
                "partner_guide_no": partner_no,
                "partner_protospacer": partner["protospacer"],
                "candidate_protospacer": ps,
                "pam": alt["pam"],
                "chrom": alt["chrom"],
                "guide_start": alt["guide_start"],
                "guide_end": alt["guide_end"],
                "strand": alt["strand"],
                "cut_site": alt["cut_site"],
                "aa_pos": r.get("aa_pos", ""),
                "selected_domain": r.get("selected_domain", ""),
                "deepspcas9": float(r.get("deepspcas9") or 0),
                "off_max_cfd_screen": float(r.get("off_max_cfd_screen") or 0),
                "coverage": float(alt.get("coverage") or 0),
                "isoforms_hit": alt.get("isoforms_hit", ""),
                "in_domain_flag": alt.get("in_domain", ""),
                "place_rank": alt.get("place_rank", ""),
                "cut_spacing_to_partner_bp": int(r.get("cut_spacing_to_partner_bp") or 0),
                "bulge_gate": r.get("bulge_gate", ""),
                "bulge_gate_reason": r.get("bulge_gate_reason", ""),
                "bulge_max_prob": r.get("bulge_max_prob", ""),
                "bulge_max_cds_off": r.get("bulge_max_cds_off", ""),
                "gate_source": r.get("gate_source", ""),
                "pair_genomic_deletion_len_bp": d["genomic_len"],
                "pair_genomic_mod3": d["genomic_mod3"],
                "pair_cds_deleted_bp": d["cds_deleted_bp"],
                "pair_cds_mod3": d["cds_mod3"],
                "pair_cds_frame_preserved": d["cds_frame_preserved"],
                "pair_affected_protein_aa_range": f"{d['aa_min']}-{d['aa_max']}",
                "pair_exons_affected": ",".join(str(x) for x in d["exons"]),
                "pair_exons_fully_removed": ",".join(str(x) for x in d["exons_fully_removed"]) or "none",
                "pair_spans_intron": d["spans_intron"],
                "pair_selected_domain_overlap_bp": d["selected_domain_overlap_bp"],
                "pair_selected_domain_total_bp": d["selected_domain_total_bp"],
                "pair_selected_domain_overlap_fraction": d["selected_domain_overlap_fraction"],
                "pair_pfam_overlap_bp": sum(x["bp"] for x in d["pfam_ov"]),
                "pair_pfam_overlap_detail": "; ".join(
                    f"{x['acc']}:{x['name']}(aa{x['ps']}-{x['pe']},{x['bp']}bp)"
                    for x in d["pfam_ov"]) or "none",
                "pair_interpro_overlap_detail": "; ".join(
                    f"{x['ipr']}:{x['desc']}(aa{x['ms']}-{x['me']},{x['bp']}bp)"
                    for x in d["ip_ov"]) or "none",
                "current_pair_genomic_len_bp": cur_d["genomic_len"],
                "current_pair_cds_deleted_bp": cur_d["cds_deleted_bp"],
                "current_pair_cds_mod3": cur_d["cds_mod3"],
                "current_pair_cds_frame_preserved": cur_d["cds_frame_preserved"],
                "current_pair_selected_domain_overlap_bp": cur_d["selected_domain_overlap_bp"],
                "current_pair_pfam_overlap_bp": sum(x["bp"] for x in cur_d["pfam_ov"]),
                "genome_match": "yes" if genome_match(alt) else "no",
                "cassette_promoter": start_base_rule(locus, gno, ps)[0],
                "start_base_rule": start_base_rule(locus, gno, ps)[1],
            }
            cand_list.append(rec)
        # shortlist: top 6 by activity + top 2 by selected-domain overlap
        by_deep = sorted(cand_list, key=lambda r: -r["deepspcas9"])[:6]
        by_dom = sorted(cand_list,
                        key=lambda r: (-r["pair_selected_domain_overlap_bp"],
                                       -r["deepspcas9"]))[:2]
        seen, keep = set(), []
        for r in by_deep + by_dom:
            ps = r["candidate_protospacer"]
            if ps in seen:
                continue
            seen.add(ps)
            keep.append(r)
        shortlist[key] = keep

    # ---------------- exact <=4mm off-target (cached) ----------------
    ver_path = OUT / "alternatives_exact_verification.tsv"
    cache = {}
    if ver_path.exists():
        for r in read_tsv(ver_path):
            if r.get("exact_checked") == "yes":
                cache[r["candidate_protospacer"]] = {
                    k: r.get(k, "") for k in (
                        "exceeded_cap07", "off_max_cfd_exact", "off_n_exact",
                        "off_host_cds_exact", "exact_top_hit")
                }
    index = None

    def exact_for(ps, chrom, gs):
        nonlocal index
        if ps in cache:
            return cache[ps]
        if index is None:
            index = OffTargetIndex(genome)
        exceeded, _ = index.scan_exact_until(ps, MAX_MM, cap=CAP,
                                             exclude=(chrom, gs))
        if exceeded:
            rec = {"exceeded_cap07": "yes", "off_max_cfd_exact": "",
                   "off_n_exact": "", "off_host_cds_exact": "",
                   "exact_top_hit": ""}
        else:
            hits = [h for h in index.scan_exact(ps, MAX_MM)
                    if not (h["mismatches"] == 0 and h["chrom"] == chrom
                            and abs(h["guide_start"] - gs) < 20)]
            top = hits[0] if hits else None
            host = gene_ix.host(top["chrom"], top["guide_start"]) if top else ""
            rec = {
                "exceeded_cap07": "no",
                "off_max_cfd_exact": top["cfd"] if top else 0.0,
                "off_n_exact": len(hits),
                "off_host_cds_exact": host_cds_count(hits, gene_ix, by_locus),
                "exact_top_hit": (
                    f"{top['chrom']}:{top['guide_start']}{top['strand']} "
                    f"mm{top['mismatches']} cfd{top['cfd']} "
                    f"{host or 'intergenic'} "
                    f"{host_region(by_locus, host, top['guide_start']) if host else 'intergenic'}"
                    if top else ""),
            }
        cache[ps] = rec
        print(f"[manual_review] exact {ps} -> {rec['exceeded_cap07']} "
              f"max={rec['off_max_cfd_exact']} n={rec['off_n_exact']}",
              flush=True)
        return rec

    ver_rows = []
    for key in BOUNDARY_SLOTS + CONDITIONAL_WINDOW_SLOTS:
        for rec in shortlist[key]:
            ex = exact_for(rec["candidate_protospacer"], rec["chrom"],
                           int(rec["guide_start"]))
            rec.update(ex)
            rec["exact_checked"] = "yes"
            try:
                ex_val = float(rec["off_max_cfd_exact"]) if rec["off_max_cfd_exact"] != "" else None
            except ValueError:
                ex_val = None
            passes = (
                rec["genome_match"] == "yes"
                and rec["exceeded_cap07"] == "no"
                and ex_val is not None and ex_val <= 0.6
                and rec["bulge_gate"] == "pass"
                and rec["cut_spacing_to_partner_bp"] >= 50
                and abs(rec["coverage"] - 1.0) < 1e-9
                and rec["pam"].endswith("GG")
                and len(rec["candidate_protospacer"]) == 20
            )
            rec["passes_all_checks"] = "yes" if passes else "no"
            ver_rows.append(rec)
    ver_rows.sort(key=lambda r: (
        BOUNDARY_SLOTS.index((r["slot_locus"], r["slot_guide_no"]))
        if (r["slot_locus"], r["slot_guide_no"]) in BOUNDARY_SLOTS
        else 10 + CONDITIONAL_WINDOW_SLOTS.index((r["slot_locus"], r["slot_guide_no"])),
        r["passes_all_checks"] != "yes",
        -r["pair_selected_domain_overlap_bp"],
        -r["deepspcas9"]))
    write_tsv(ver_path, list(ver_rows[0].keys()), ver_rows)

    def best_candidate(key):
        rows = [r for r in ver_rows
                if (r["slot_locus"], r["slot_guide_no"]) == key
                and r["passes_all_checks"] == "yes"]
        if not rows:
            return None
        # balanced rule: among candidates passing all checks, prefer predicted
        # activity DeepSpCas9 >= 45 (avoid very low-activity alternatives);
        # then maximize selected-domain overlap, tie-break by activity and
        # lower exact off-target.
        active = [r for r in rows if r["deepspcas9"] >= 45]
        pool = active if active else rows
        pool.sort(key=lambda r: (-r["pair_selected_domain_overlap_bp"],
                                 -r["deepspcas9"],
                                 float(r["off_max_cfd_exact"] or 9)))
        return pool[0]

    # ---------------- boundary decision package ----------------
    decision_rows = []
    boundary_rows = []
    for key in BOUNDARY_SLOTS:
        locus, gno = key
        mt = meta(locus)
        cur_slot = slot_status.get((locus, gno), {})
        cur = sel_by_locus[locus][gno]
        partner_no = "2" if gno == "1" else "1"
        partner = sel_by_locus[locus][partner_no]
        cur_d = pair_metrics(locus, cur, partner)
        best = best_candidate(key)
        n_valid_total = len(by_slot.get(key, []))
        rb = best if key != ("LOC_Os03g20310", "2") else None
        if key == ("LOC_Os03g20310", "2"):
            decision = "decided_keep_review_required"
            rationale = (
                "按用户/审阅意见保留 review_required，不强行替换。当前边界 guide aa84 "
                "(PF00170 aa48-78 外 6 aa / 16 bp) DeepSpCas9=36.669, off_max_cfd=0.5143, "
                "bulge_gate=pass; 配对删除覆盖所选域 82 bp。严格域内候选中: 与 g1 间距>=50 bp "
                "且满足 screen<=0.6+bulge pass 的唯一替代 GGAGATAAATTAACACCTTT (aa49, "
                "screen=0.3108) DeepSpCas9 仅 6.104（预测活性极低，不构成可行替代）；"
                "另有 AAAAAGTCGGCTGAGAAAAA (aa68, screen=0.5404, DeepSpCas9=25.577) "
                "与 g1 间距 49 bp（差 1 bp 不满足 50 bp 硬约束）；CCTCACGATTTTGAGCAAGC "
                "(aa54, screen=0.681, DeepSpCas9=19.525) 间距 9 bp。当前硬约束下缺乏高活性"
                "严格域内第二 guide；不自动替换，后续可独立研究单 guide 方案或其他策略。")
        else:
            if best is not None:
                decision = "recommend_replace_pending_user_approval"
                rationale = (
                    f"存在满足全部验证条件的严格域内替代候选 {best['candidate_protospacer']} "
                    f"(aa{best['aa_pos']}, DeepSpCas9={best['deepspcas9']}, "
                    f"exact off_max_cfd={best['off_max_cfd_exact']}, "
                    f"bulge_gate={best['bulge_gate']}, spacing={best['cut_spacing_to_partner_bp']} bp, "
                    f"coverage={best['coverage']}, 删除覆盖所选域 "
                    f"{best['pair_selected_domain_overlap_bp']} bp vs 当前 "
                    f"{cur_d['selected_domain_overlap_bp']} bp)；建议替换并待人工确认。"
                    "选择规则: 通过全部验证(exact<=0.6+bulge pass+spacing>=50+coverage=1.0+严格域内)"
                    "后，优先 DeepSpCas9>=45，再取所选域删除覆盖最大者，再按活性/脱靶排序。")
            else:
                decision = "keep_review_required_no_verified_alternative"
                rationale = ("短名单中未找到通过全部验证条件（exact<=0.6 + bulge pass + "
                             "spacing>=50 + coverage=1.0 + 严格域内）的替代候选；保留 review_required。")
        boundary_rows.append({
            "baseline_version": BASELINE, "reference_genome": REFERENCE,
            "generated_at": NOW,
            "locus": locus, "symbol": mt["symbol"], "slot_guide_no": gno,
            "current_protospacer": cur["protospacer"],
            "current_slot_status": cur_slot.get("slot_status", ""),
            "current_aa_pos": cur_slot.get("aa_pos", ""),
            "current_domain_edge_status": cur_slot.get("domain_edge_status", ""),
            "current_domain_distance_aa": cur_slot.get("domain_distance_aa", ""),
            "current_domain_genomic_distance_bp": cur_slot.get("domain_genomic_distance_bp", ""),
            "current_deepspcas9": cur_slot.get("deepspcas9", ""),
            "current_off_max_cfd": cur_slot.get("off_max_cfd", ""),
            "current_bulge_gate": cur_slot.get("bulge_gate", ""),
            "current_pair_selected_domain_overlap_bp": cur_d["selected_domain_overlap_bp"],
            "n_strict_valid_candidates_total": n_valid_total,
            "n_verified_in_shortlist": len([r for r in ver_rows
                                            if (r["slot_locus"], r["slot_guide_no"]) == key]),
            "n_passing_all_checks": len([r for r in ver_rows
                                         if (r["slot_locus"], r["slot_guide_no"]) == key
                                         and r["passes_all_checks"] == "yes"]),
            "recommended_candidate": rb["candidate_protospacer"] if rb else "",
            "recommended_aa_pos": rb["aa_pos"] if rb else "",
            "recommended_deepspcas9": rb["deepspcas9"] if rb else "",
            "recommended_off_max_cfd_exact": rb["off_max_cfd_exact"] if rb else "",
            "recommended_off_max_cfd_screen": rb["off_max_cfd_screen"] if rb else "",
            "recommended_bulge_gate": rb["bulge_gate"] if rb else "",
            "recommended_spacing_bp": rb["cut_spacing_to_partner_bp"] if rb else "",
            "recommended_coverage": rb["coverage"] if rb else "",
            "recommended_pair_genomic_len_bp": rb["pair_genomic_deletion_len_bp"] if rb else "",
            "recommended_pair_cds_deleted_bp": rb["pair_cds_deleted_bp"] if rb else "",
            "recommended_pair_cds_mod3": rb["pair_cds_mod3"] if rb else "",
            "recommended_pair_cds_frame_preserved": rb["pair_cds_frame_preserved"] if rb else "",
            "recommended_pair_selected_domain_overlap_bp": rb["pair_selected_domain_overlap_bp"] if rb else "",
            "recommended_pair_pfam_overlap_detail": rb["pair_pfam_overlap_detail"] if rb else "",
            "decision": decision,
            "decision_status": ("decided" if decision == "decided_keep_review_required"
                                else "recommended_pending_user_approval"),
            "rationale": rationale,
        })
    write_tsv(OUT / "boundary_slot_decision_package.tsv",
              list(boundary_rows[0].keys()), boundary_rows)

    # ---------------- conditional window replacement proposal ----------------
    prop_rows = []
    for key in CONDITIONAL_WINDOW_SLOTS:
        locus, gno = key
        mt = meta(locus)
        cur_slot = slot_status.get((locus, gno), {})
        cur = sel_by_locus[locus][gno]
        partner_no = "2" if gno == "1" else "1"
        partner = sel_by_locus[locus][partner_no]
        cur_d = pair_metrics(locus, cur, partner)
        best = best_candidate(key)
        prop_rows.append({
            "baseline_version": BASELINE, "reference_genome": REFERENCE,
            "generated_at": NOW,
            "locus": locus, "symbol": mt["symbol"], "slot_guide_no": gno,
            "current_status": cur_slot.get("slot_status", ""),
            "current_protospacer": cur["protospacer"],
            "current_aa_pos": cur_slot.get("aa_pos", ""),
            "current_domain_edge_status": cur_slot.get("domain_edge_status", ""),
            "current_domain_distance_aa": cur_slot.get("domain_distance_aa", ""),
            "current_deepspcas9": cur_slot.get("deepspcas9", ""),
            "current_off_max_cfd": cur_slot.get("off_max_cfd", ""),
            "current_bulge_gate": cur_slot.get("bulge_gate", ""),
            "current_pair_genomic_len_bp": cur_d["genomic_len"],
            "current_pair_cds_deleted_bp": cur_d["cds_deleted_bp"],
            "current_pair_cds_mod3": cur_d["cds_mod3"],
            "current_pair_cds_frame_preserved": cur_d["cds_frame_preserved"],
            "current_pair_selected_domain_overlap_bp": cur_d["selected_domain_overlap_bp"],
            "current_pair_pfam_overlap_bp": sum(x["bp"] for x in cur_d["pfam_ov"]),
            "proposed_protospacer": best["candidate_protospacer"] if best else "",
            "proposed_pam": best["pam"] if best else "",
            "proposed_aa_pos": best["aa_pos"] if best else "",
            "proposed_domain_edge_status": "strict_inside" if best else "",
            "proposed_deepspcas9": best["deepspcas9"] if best else "",
            "proposed_off_max_cfd_screen": best["off_max_cfd_screen"] if best else "",
            "proposed_off_max_cfd_exact": best["off_max_cfd_exact"] if best else "",
            "proposed_off_n_exact": best["off_n_exact"] if best else "",
            "proposed_off_host_cds_exact": best["off_host_cds_exact"] if best else "",
            "proposed_exact_top_hit": best["exact_top_hit"] if best else "",
            "proposed_bulge_gate": best["bulge_gate"] if best else "",
            "proposed_bulge_max_prob": best["bulge_max_prob"] if best else "",
            "proposed_spacing_bp": best["cut_spacing_to_partner_bp"] if best else "",
            "proposed_coverage": best["coverage"] if best else "",
            "proposed_isoforms_hit": best["isoforms_hit"] if best else "",
            "proposed_genome_match": best["genome_match"] if best else "",
            "proposed_pair_genomic_len_bp": best["pair_genomic_deletion_len_bp"] if best else "",
            "proposed_pair_genomic_mod3": best["pair_genomic_mod3"] if best else "",
            "proposed_pair_cds_deleted_bp": best["pair_cds_deleted_bp"] if best else "",
            "proposed_pair_cds_mod3": best["pair_cds_mod3"] if best else "",
            "proposed_pair_cds_frame_preserved": best["pair_cds_frame_preserved"] if best else "",
            "proposed_pair_affected_protein_aa_range": best["pair_affected_protein_aa_range"] if best else "",
            "proposed_pair_exons_affected": best["pair_exons_affected"] if best else "",
            "proposed_pair_spans_intron": best["pair_spans_intron"] if best else "",
            "proposed_pair_selected_domain_overlap_bp": best["pair_selected_domain_overlap_bp"] if best else "",
            "proposed_pair_pfam_overlap_detail": best["pair_pfam_overlap_detail"] if best else "",
            "proposed_pair_interpro_overlap_detail": best["pair_interpro_overlap_detail"] if best else "",
            "proposed_start_base_rule": best["start_base_rule"] if best else "",
            "passes_all_checks": best["passes_all_checks"] if best else "no",
            "decision": ("recommend_replace_pending_user_approval"
                         if best is not None else "keep_conditional_review"),
            "rationale": (
                "严格域内替代候选已通过 exact <=4mm 脱靶、bulge gate、间距、异构体覆盖、"
                "基因组匹配与配对删除区间复核；建议在人工确认后替换当前边界窗口 guide，"
                "并在替换后重新生成 Phase B 与审计。" if best is not None else
                "未找到通过全部验证的严格域内替代候选；保留 conditional 并人工复核。"),
        })
    write_tsv(OUT / "conditional_window_replacement_proposal.tsv",
              list(prop_rows[0].keys()), prop_rows)

    # proposed guide table for primer-feasibility preview (all 82 formal guides,
    # with the 2 conditional-window g2 replaced by verified strict alternatives)
    formal = read_tsv(PA / "formal_guides" / "guides_selected.tsv")
    proposed = []
    repl = {}
    for r in prop_rows:
        if r["proposed_protospacer"]:
            alt = vf3_all_by_ps[r["proposed_protospacer"]]
            repl[(r["locus"], r["slot_guide_no"])] = alt
    for r in formal:
        rr = dict(r)
        k = (r["candidate"], r["guide_no"])
        if k in repl:
            alt = repl[k]
            for col in ("protospacer", "pam", "chrom", "guide_start", "guide_end",
                        "strand", "cut_site", "coverage"):
                rr[col] = alt[col]
            rr["design_status"] = "approved"
            rr["gene_status"] = "approved"
        proposed.append(rr)
    cols = ["candidate", "family", "symbol", "guide_no", "protospacer", "pam",
            "chrom", "guide_start", "guide_end", "strand", "cut_site",
            "coverage", "design_status", "gene_status"]
    write_tsv(OUT / "proposed_conditional_window_guides_for_preview.tsv",
              cols, [{c: r.get(c, "") for c in cols} for r in proposed])

    # ---------------- LOC_Os11g02480 paralog co-cut assessment ----------------
    cand_review = read_tsv(PA / "LOC_Os11g02480_candidate_review.tsv")[0]
    risk_rows = read_tsv(PA / "LOC_Os11g02480_candidate_risk_review.tsv")
    top_risk = risk_rows[0] if risk_rows else {}
    ex_full = read_tsv(PA / "review_candidates" / "LOC_Os11g02480_AACAG" /
                       "exact_offtargets_full.tsv")
    top_ex = ex_full[0] if ex_full else {}
    host_locus = top_ex.get("host_locus", "") or top_risk.get("host_locus", "")
    hcut = int(top_ex["off_guide_start"]) + 16 \
        if top_ex.get("off_strand") == "+" else int(top_ex["off_guide_end"]) - 16
    host_iso_info = []
    host_pfam_domains = []
    host_ann = host_annotation = ""
    for t in by_locus.get(host_locus, []):
        reg = t.region_of_genomic(hcut)
        off = t.cds_offset_of_genomic(hcut)
        aa = (off - 1) // 3 + 1 if off else None
        doms = pfam5.get(t.isoform, [])
        dom_at = [f"{a}:{n}(aa{ps}-{pe})" for a, n, ps, pe, _e in doms
                  if aa and ps <= aa <= pe]
        if doms:
            host_pfam_domains = [f"{a}:{n}(aa{ps}-{pe})" for a, n, ps, pe, _e in doms]
        host_iso_info.append(
            f"{t.isoform}: region={reg}, cds_offset={off}, aa={aa}, "
            f"protein_len={t.spliced_len // 3}, cut_in_pfam={';'.join(dom_at) or 'none'}")
    host_annot = ""
    b = brief.get(host_locus, {})
    rapids = sorted(rapmap.get(host_locus, []))
    rapdesc = clean(rapann[rapids[0]].get("Description", ""), 160) \
        if rapids and rapids[0] in rapann else ""
    host_annot = clean(b.get("annotation", ""), 160)
    hom = next((f"{cls}(identity={ident})"
                for h, cls, ident in paralogs.get("LOC_Os11g02480", [])
                if h == host_locus), "")
    ident = next((ident for h, _cls, ident in paralogs.get("LOC_Os11g02480", [])
                  if h == host_locus), "")
    cocut_partners = {h for h, _cls, ident0 in paralogs.get("LOC_Os11g02480", [])
                      if ident0 >= 0.90 and h in {c[0] for c in cands}}
    paralog_rec = {
        "baseline_version": BASELINE, "reference_genome": REFERENCE,
        "generated_at": NOW,
        "locus": "LOC_Os11g02480", "symbol": "OsWRKY46",
        "guide": cand_review["protospacer"], "pam": cand_review["pam"],
        "guide_chrom": cand_review["chrom"],
        "guide_start": cand_review["guide_start"],
        "guide_end": cand_review["guide_end"],
        "guide_strand": cand_review["strand"],
        "guide_cut_site": cand_review["cut_site"],
        "guide_aa_pos": cand_review["aa_pos"],
        "guide_domain_edge_status": cand_review["domain_edge_status"],
        "guide_bulge_gate": cand_review["bulge_gate"],
        "paralog_locus": host_locus,
        "paralog_annotation": host_annot,
        "paralog_rap_id": rapids[0] if rapids else "",
        "paralog_rap_description": rapdesc,
        "paralog_relationship": hom,
        "paralog_identity": ident,
        "paralog_in_47_candidate_set": "yes" if host_locus in {c[0] for c in cands} else "no",
        "cocut_partner_definition": "host must be another candidate member with identity>=0.90",
        "is_cocut_partner": "yes" if host_locus in cocut_partners else "no",
        "exact_top_hit": f"{top_ex.get('off_chrom', '')}:{top_ex.get('off_guide_start', '')}"
                         f"{top_ex.get('off_strand', '')}",
        "exact_top_hit_pam": top_ex.get("off_pam", ""),
        "exact_top_hit_mismatches": top_ex.get("mismatches", ""),
        "exact_top_hit_mismatch_desc": top_ex.get("mismatch_desc", ""),
        "exact_top_hit_cfd": top_ex.get("cfd", ""),
        "exact_top_hit_host_region": top_ex.get("host_region", ""),
        "exact_total_le4mm_hits": len(ex_full),
        "bulge_top_type": top_risk.get("bulge_type", ""),
        "bulge_top_pos": top_risk.get("bulge_pos", ""),
        "bulge_top_mismatches": top_risk.get("mismatches", ""),
        "bulge_top_prob": top_risk.get("bulge_prob", ""),
        "bulge_top_fold_min": top_risk.get("fold_min", ""),
        "bulge_top_host_locus": top_risk.get("host_locus", ""),
        "paralog_cut_site": hcut,
        "paralog_isoform_details": " | ".join(host_iso_info),
        "paralog_pfam_domains": "; ".join(host_pfam_domains) or "none",
        "consequence_summary": (
            f"该 guide 对 LOC_Os11g02480 自身为边界窗口/非严格域内 (aa110, PF03106 aa44-105 外 5 aa); "
            f"同时以 1-mismatch (cfd={top_ex.get('cfd', '')}) 与 RNA bulge b1 mm1 "
            f"(prob={top_risk.get('bulge_prob', '')}, fold_min={top_risk.get('fold_min', '')}) "
            f"命中近同源旁系 {host_locus} ({hom}) 的 CDS (cut={hcut}); 该旁系不在 47 候选集合内，"
            "按项目共切定义不属 cocut 伙伴，使用该 guide 可能导致 OsWRKY46 与该旁系同时被编辑。"),
        "required_followup": (
            "保持 review_required，不接受 AACAGCAGCTCAAAGATCGT 作为正式设计；若未来人工审核"
            "仍考虑该候选，必须先完成并记录旁系共切后果评估（是否接受 OsWRKY46+LOC_Os12g02420 "
            "双敲、表型/功能冗余证据、T0 两个位点同时判型方案），并重新执行必要验证后再决定。"),
        "decision": "keep_review_required_do_not_accept_AACAG",
    }
    write_tsv(OUT / "LOC_Os11g02480_paralog_cocut_assessment.tsv",
              list(paralog_rec.keys()), [paralog_rec])

    # ---------------- LOC_Os02g45054 strategy note ----------------
    alt02 = read_tsv(PA / "LOC_Os02g45054_alternatives_review.tsv")
    flag02 = [r for r in alt02 if r["in_domain_flag"] == "yes"]
    sel02 = [r for r in alt02 if r["selected_in_vfinal3"] == "yes"]
    min_sc = min(float(r["off_max_cfd_screen"]) for r in flag02) if flag02 else None
    note02 = []
    note02.append("LOC_Os02g45054 设计状态说明（no_valid_design）")
    note02.append("=" * 72)
    note02.append(f"基准: {BASELINE}; 参考: {REFERENCE}; 生成: {NOW}")
    note02.append("所选结构域: PS50157 aa95-117 (C2H2 zinc finger; 基因组 27318441-27318509)")
    note02.append(f"in_domain=yes 候选数: {len(flag02)}（严格域内 {sum(1 for r in flag02 if r['strict_inside_selected_domain'] == 'yes')} + "
                  f"±30bp 窗口 {sum(1 for r in flag02 if r['strict_inside_selected_domain'] == 'no')}）")
    note02.append(f"off_max_cfd_screen 全部 >0.7; 最小 screen={min_sc}; "
                  f"screen<=0.7 候选数={sum(1 for r in flag02 if r['meets_screen_le_0.7'] == 'yes')}")
    note02.append("当前 vfinal3 选中两条 N 端 guide 仅作为探索性非域内候选，不得宣称为结构域靶向设计:")
    for r in sel02:
        note02.append(f"  g{r['selected_guide_no']} {r['protospacer']} aa{r['aa_pos']} "
                      f"edge={r['domain_edge_status']} DeepSpCas9={r['deepspcas9']} "
                      f"screen={r['off_max_cfd_screen']} gate={r['bulge_gate']}")
    note02.append("处理: 保持 no_valid_design；不降低 0.7 脱靶硬上限；不强行补齐双 guide 矩阵。")
    note02.append("后续可选策略（本轮不强求、不自动实施）:")
    note02.append("  1) 保持待解决目标，等待新的域内候选评估方法/其他策略；")
    note02.append("  2) 评估其他设计策略（如单 guide 域内方案、其他 Cas/碱基编辑、或明确接受 N 端"
                  "非域内探索性设计）需另行立项与人工审批，不得修改现有阈值掩盖失败；")
    note02.append("  3) 若实验验证 N 端 guide 可产生可检测表型，应明确标注为非结构域靶向探索实验。")
    (OUT / "LOC_Os02g45054_strategy_note.txt").write_text(
        "\n".join(note02) + "\n", encoding="utf-8")

    # ---------------- decision ledger ----------------
    dec_rows = []
    for r in boundary_rows:
        dec_rows.append({
            "item_id": f"boundary_{r['locus']}_g{r['slot_guide_no']}",
            "locus": r["locus"], "symbol": r["symbol"],
            "slot_or_guide": f"g{r['slot_guide_no']}",
            "current_status": r["current_slot_status"],
            "evidence_summary": r["rationale"],
            "recommended_decision": r["decision"],
            "decision_status": r["decision_status"],
            "followup": ("待用户批准后可替换并重跑 Phase A/B/审计" if
                         r["decision_status"] == "recommended_pending_user_approval"
                         else "无需替换；保留 review_required"),
        })
    dec_rows.append({
        "item_id": "LOC_Os11g02480_g1_g2_AACAG",
        "locus": "LOC_Os11g02480", "symbol": "OsWRKY46",
        "slot_or_guide": "g1/g2 + candidate AACAGCAGCTCAAAGATCGT",
        "current_status": "review_required",
        "evidence_summary": paralog_rec["consequence_summary"],
        "recommended_decision": "keep_review_required_do_not_accept_AACAG",
        "decision_status": "decided",
        "followup": paralog_rec["required_followup"],
    })
    dec_rows.append({
        "item_id": "LOC_Os02g45054",
        "locus": "LOC_Os02g45054", "symbol": "OsIDD4, SID1",
        "slot_or_guide": "g1/g2 (exploratory N-terminal)",
        "current_status": "no_valid_design",
        "evidence_summary": f"16 个 in_domain=yes 候选 off_max_cfd_screen 全部 >0.7 (min={min_sc})；"
                            "两条 N 端 guide 非域内，仅探索性保留。",
        "recommended_decision": "keep_no_valid_design",
        "decision_status": "decided",
        "followup": "保持待解决目标；不降低阈值；后续替代策略另行立项。",
    })
    for r in prop_rows:
        dec_rows.append({
            "item_id": f"conditional_window_{r['locus']}_g{r['slot_guide_no']}",
            "locus": r["locus"], "symbol": r["symbol"],
            "slot_or_guide": f"g{r['slot_guide_no']}",
            "current_status": r["current_status"],
            "evidence_summary": (
                f"当前 {r['current_protospacer']} aa{r['current_aa_pos']} "
                f"edge={r['current_domain_edge_status']} DeepSpCas9={r['current_deepspcas9']} "
                f"off={r['current_off_max_cfd']}; 建议替代 {r['proposed_protospacer']} "
                f"aa{r['proposed_aa_pos']} DeepSpCas9={r['proposed_deepspcas9']} "
                f"exact={r['proposed_off_max_cfd_exact']} bulge={r['proposed_bulge_gate']} "
                f"spacing={r['proposed_spacing_bp']}bp coverage={r['proposed_coverage']} "
                f"删除覆盖域={r['proposed_pair_selected_domain_overlap_bp']}bp "
                f"(当前 {r['current_pair_selected_domain_overlap_bp']}bp)。"),
            "recommended_decision": r["decision"],
            "decision_status": ("recommended_pending_user_approval"
                                if r["decision"] == "recommend_replace_pending_user_approval"
                                else "recommended_pending_user_approval"),
            "followup": ("待用户批准后可替换并重新生成 Phase B/审计；"
                         "已生成 primer preview 供复核。" if r["proposed_protospacer"]
                         else "保留 conditional 并人工复核。"),
        })
    dec_rows.append({
        "item_id": "vfinal3_freeze_decision",
        "locus": "", "symbol": "",
        "slot_or_guide": "version-level",
        "current_status": "unfrozen_uncommitted",
        "evidence_summary": "P0 reconciliation 已完成 8/8 PASS；P1/P2 人工决策包与替代候选验证已生成；"
                            "vfinal3 尚未正式冻结/提交。",
        "recommended_decision": "await_manual_review_then_decide_freeze",
        "decision_status": "pending_user_approval",
        "followup": "完成人工审查与决策后再决定是否冻结/提交/推送 vfinal3。",
    })
    write_tsv(OUT / "manual_review_decisions.tsv",
              list(dec_rows[0].keys()), dec_rows)

    # ---------------- summary text ----------------
    lines = []
    lines.append("vfinal3 人工审查决策包摘要")
    lines.append("=" * 72)
    lines.append(f"基准: {BASELINE}")
    lines.append(f"参考基因组: {REFERENCE}")
    lines.append(f"生成时间: {NOW}")
    lines.append("")
    lines.append("一、4 个边界窗口槽位（当前保持 review_required，未自动改动正式 vfinal3）")
    lines.append("-" * 72)
    for r in boundary_rows:
        lines.append(f"  {r['locus']} g{r['slot_guide_no']} [{r['current_slot_status']}] -> {r['decision']} ({r['decision_status']})")
        lines.append(f"    当前: {r['current_protospacer']} aa{r['current_aa_pos']} edge={r['current_domain_edge_status']} "
                     f"dist={r['current_domain_distance_aa']}aa/{r['current_domain_genomic_distance_bp']}bp "
                     f"deep={r['current_deepspcas9']} off={r['current_off_max_cfd']} gate={r['current_bulge_gate']} "
                     f"域覆盖={r['current_pair_selected_domain_overlap_bp']}bp")
        lines.append(f"    替代候选: 总计 {r['n_strict_valid_candidates_total']} 个通过初筛; "
                     f"短名单验证 {r['n_verified_in_shortlist']} 个; 全部通过 {r['n_passing_all_checks']} 个; "
                     f"推荐={r['recommended_candidate'] or 'none'} "
                     f"(aa{r['recommended_aa_pos']}, deep={r['recommended_deepspcas9']}, "
                     f"exact={r['recommended_off_max_cfd_exact']}, gate={r['recommended_bulge_gate']}, "
                     f"spacing={r['recommended_spacing_bp']}bp, 域覆盖={r['recommended_pair_selected_domain_overlap_bp']}bp)")
        lines.append(f"    说明: {r['rationale']}")
    lines.append("")
    lines.append("二、2 个额外 conditional 边界窗口槽位（替代候选已验证，待批准）")
    lines.append("-" * 72)
    for r in prop_rows:
        lines.append(f"  {r['locus']} g{r['slot_guide_no']} [{r['current_status']}] -> {r['decision']}")
        lines.append(f"    当前: {r['current_protospacer']} aa{r['current_aa_pos']} edge={r['current_domain_edge_status']} "
                     f"deep={r['current_deepspcas9']} off={r['current_off_max_cfd']} "
                     f"域覆盖={r['current_pair_selected_domain_overlap_bp']}bp")
        lines.append(f"    建议: {r['proposed_protospacer']} aa{r['proposed_aa_pos']} "
                     f"deep={r['proposed_deepspcas9']} screen={r['proposed_off_max_cfd_screen']} "
                     f"exact={r['proposed_off_max_cfd_exact']} gate={r['proposed_bulge_gate']} "
                     f"spacing={r['proposed_spacing_bp']}bp coverage={r['proposed_coverage']} "
                     f"CDS删除={r['proposed_pair_cds_deleted_bp']}bp mod3={r['proposed_pair_cds_mod3']} "
                     f"域覆盖={r['proposed_pair_selected_domain_overlap_bp']}bp")
    lines.append("")
    lines.append("三、LOC_Os11g02480 旁系共切风险评估")
    lines.append("-" * 72)
    lines.append(f"  候选 {paralog_rec['guide']} 对 {paralog_rec['paralog_locus']} "
                 f"({paralog_rec['paralog_annotation']}; {paralog_rec['paralog_rap_description']})")
    lines.append(f"  关系: {paralog_rec['paralog_relationship']}; 在 47 候选集合内: "
                 f"{paralog_rec['paralog_in_47_candidate_set']}; 是否 cocut 伙伴: {paralog_rec['is_cocut_partner']}")
    lines.append(f"  旁系命中: {paralog_rec['exact_top_hit']} PAM={paralog_rec['exact_top_hit_pam']} "
                 f"mm={paralog_rec['exact_top_hit_mismatches']} cfd={paralog_rec['exact_top_hit_cfd']} "
                 f"region={paralog_rec['exact_top_hit_host_region']}")
    lines.append(f"  旁系位点: cut={paralog_rec['paralog_cut_site']}; {paralog_rec['paralog_isoform_details']}")
    lines.append(f"  Bulge 最高命中: {paralog_rec['bulge_top_type']} b{paralog_rec['bulge_top_pos']} "
                 f"mm{paralog_rec['bulge_top_mismatches']} prob={paralog_rec['bulge_top_prob']} "
                 f"fold_min={paralog_rec['bulge_top_fold_min']}")
    lines.append(f"  结论/处理: {paralog_rec['required_followup']}")
    lines.append("")
    lines.append("四、LOC_Os02g45054")
    lines.append("-" * 72)
    lines.append(f"  no_valid_design 保持；in_domain=yes 候选 {len(flag02)} 个，"
                 f"off_max_cfd_screen 全部 >0.7 (min={min_sc})；不降低阈值；"
                 "N 端两条 guide 仅探索性非域内候选。")
    lines.append("")
    lines.append("五、重要声明")
    lines.append("-" * 72)
    lines.append("  - 上述替代候选仅通过计算筛选/审计（exact <=4mm 脱靶、bulge gate、间距、"
                 "异构体覆盖、配对删除区间），不等于实验有效性证明。")
    lines.append("  - Bulge 阈值 0.9/0.5/0.8 仍是当前工程筛选配置，不是经实验验证的生物学安全标准。")
    lines.append("  - 所有候选/基因的 recipient_validation_status 仍为 recipient_validation_pending；"
                 "未提供真实受体材料基因组序列（用户提供的载体使用方法文档不是受体序列）。")
    lines.append("  - 本轮未改动正式 vfinal3 选点、Phase B 与审计结果；未冻结/提交/推送。")
    lines.append("  - 用户提供的 pYLCRISPR/Cas9-MH/B 使用说明（未公开资料）仅本地只读审阅，"
                 "未复制进仓库、未上传网络；载体兼容性结论见 vector_protocol_compatibility_review.txt。")
    (OUT / "manual_review_summary.txt").write_text("\n".join(lines) + "\n",
                                                    encoding="utf-8")
    print(f"[manual_review] verified={len(ver_rows)} rows; "
          f"boundary decisions={[r['decision'] for r in boundary_rows]}; "
          f"proposal decisions={[r['decision'] for r in prop_rows]}")


if __name__ == "__main__":
    main()
