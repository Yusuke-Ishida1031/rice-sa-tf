# -*- coding: utf-8 -*-
"""Definitive bulge-gate follow-up for boundary-window alternatives and the
LOC_Os11g02480 in-domain candidate pool.

The full Phase A run only evaluates the bulge gate for candidates reached
before two guides are selected; many strict-domain alternatives therefore show
gate=not_evaluated.  This script evaluates the same gate (same provisional
0.9/0.5/0.8 thresholds, same co-cut partner map, same corrected coordinates)
for:
  A) every strict-domain alternative of the 6 boundary-window slots that meets
     off_max_cfd_screen <= 0.7 and cut spacing >= 50 bp to the partner guide;
  B) every in_domain=yes candidate of LOC_Os11g02480 with
     off_max_cfd_screen <= 0.7 (including the held AACAGCAGCTCAAAGATCGT).

Outputs under results/09_crispr/phaseA_vfinal3/:
  boundary_window_alternatives.tsv
  boundary_window_alternatives_summary.tsv
  LOC_Os11g02480_in_domain_gate_followup.tsv
  LOC_Os11g02480_in_domain_pair_check.txt
"""
import csv
import datetime
import gzip
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
CRISPR_DIR = ROOT / "modules" / "crispr"
if str(CRISPR_DIR) not in sys.path:
    sys.path.insert(0, str(CRISPR_DIR))

from design_iterations import load_all_candidates  # noqa: E402
from design_targets import FAMILY_DOMAIN, GeneIndex  # noqa: E402
from functional_review import load_annotations, read_tsv, write_tsv  # noqa: E402
from off_target import OffTargetIndex  # noqa: E402
from phaseA_domain_fix_audit import batch_deepspcas9  # noqa: E402
from reference import (  # noqa: E402
    domain_genomic_interval, load_genome, load_locus_transcripts,
    load_paralog_map, load_pfam, load_transcripts,
)
from safety_gate import evaluate_bulge_gate, gate_reason  # noqa: E402

BASE = ROOT / "results" / "09_crispr"
VF3 = BASE / "opt" / "vfinal3"
OUT = BASE / "phaseA_vfinal3"
NOW = datetime.datetime.now().strftime("%Y-%m-%d %H:%M:%S")
BASELINE = "vfinal3 (independent, fixed coordinates; based on f773c35)"
REFERENCE = "MSU release 7 on IRGSP-1.0 (Nipponbare)"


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
    tx = load_transcripts()
    by_locus = load_locus_transcripts(tx)
    genome = load_genome(sorted({t.chrom for t in tx.values()}))
    index = OffTargetIndex(genome)
    gene_ix = GeneIndex(tx)
    pfam3 = load_pfam()
    brief, rapmap, rapann, pfam5, interpro, go = load_annotations()
    cands, members, _ = load_all_candidates()
    cand_set = {c[0] for c in cands}
    paralogs = load_paralog_map()
    cocut = {}
    for locus in cand_set:
        ps = {h for h, cls, ident in paralogs.get(locus, [])
              if ident >= 0.90 and h in cand_set and h != locus}
        if ps:
            cocut[locus] = ps
    for a, ps in list(cocut.items()):
        for b in ps:
            cocut.setdefault(b, set()).add(a)

    vf3_guides = read_tsv(VF3 / "guides_selected.tsv")
    vf3_all = read_gz_tsv(VF3 / "guides_all_scored.tsv.gz")
    vf3_sum = {r["candidate"]: r for r in read_tsv(VF3 / "candidate_summary.tsv")}
    vf3_dec = {}
    for r in read_tsv(VF3 / "bulge_gate_decisions.tsv"):
        vf3_dec[r["protospacer"]] = r
    bwr = read_tsv(OUT / "boundary_window_review.tsv")

    # reuse gates already computed in a previous follow-up run
    cache = {}
    for fname, key in (
            ("boundary_window_alternatives.tsv", "candidate_protospacer"),
            ("LOC_Os11g02480_in_domain_gate_followup.tsv", "protospacer")):
        p = OUT / fname
        if p.exists():
            for r in read_tsv(p):
                if r.get("gate_source") == "followup_evaluation" and \
                        r.get("bulge_gate") in ("pass", "review", "excluded"):
                    cache[r[key]] = {
                        "gate": r["bulge_gate"],
                        "reason": r.get("bulge_gate_reason", ""),
                        "max_prob": r.get("bulge_max_prob", ""),
                        "max_cds_off": r.get("bulge_max_cds_off", ""),
                        "source": "followup_evaluation",
                    }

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

    def eval_gate(locus, x):
        ps = x["protospacer"]
        dec = vf3_dec.get(ps)
        if dec and dec.get("gate") in ("pass", "review", "excluded"):
            return {
                "gate": dec["gate"], "reason": dec.get("reason", ""),
                "max_prob": dec.get("bulge_max_prob", ""),
                "max_cds_off": dec.get("bulge_max_cds_off", ""),
                "source": "vfinal3_full_run",
            }
        if ps in cache:
            return cache[ps]
        res = evaluate_bulge_gate(
            index, locus, ps, x["chrom"], int(x["guide_start"]), x["strand"],
            gene_ix, by_locus, pfam3, cocut.get(locus, frozenset()),
            hard_prob=0.9, med_prob=0.5, fold_min=0.8)
        return {
            "gate": res["gate"], "reason": gate_reason(res),
            "max_prob": res["max_prob"], "max_cds_off": res["max_cds_off"],
            "source": "followup_evaluation",
        }

    # ---------------- A) boundary-window alternatives ----------------
    alt_rows = []
    sum_rows = []
    for row in bwr:
        locus, gno = row["locus"], row["guide_no"]
        partner_ps = row["partner_protospacer"]
        partner = next(g for g in vf3_guides
                       if g["candidate"] == locus and g["protospacer"] == partner_ps)
        partner_cut = int(partner["cut_site"])
        sel_ps = {g["protospacer"] for g in vf3_guides if g["candidate"] == locus}
        mt = meta(locus)
        cand_list = []
        for x in vf3_all:
            if x["locus"] != locus or x["protospacer"] in sel_ps:
                continue
            cut = int(x["cut_site"])
            off = mt["tx"].cds_offset_of_genomic(cut)
            aa = (off - 1) // 3 + 1 if off else None
            in_sel = any(ps <= aa <= pe for ps, pe in mt["ranges"]) if aa else False
            if not in_sel:
                continue
            screen = float(x["off_max_cfd_screen"] or 0)
            sp = abs(cut - partner_cut)
            if screen > 0.7:
                continue
            cand_list.append((x, aa, screen, sp))
        deep = batch_deepspcas9(genome, [c[0] for c in cand_list]) \
            if cand_list else []
        slot_rows = []
        for (x, aa, screen, sp), dsc in zip(cand_list, deep):
            g = eval_gate(locus, x)
            print(f"[gate_followup] {locus} g{gno} alt {x['protospacer']} "
                  f"screen={screen} deep={dsc} gate={g['gate']}", flush=True)
            rec = {
                "baseline_version": BASELINE, "reference_genome": REFERENCE,
                "generated_at": NOW,
                "slot_locus": locus, "slot_symbol": row["symbol"],
                "slot_guide_no": gno, "slot_protospacer": row["protospacer"],
                "partner_protospacer": partner_ps,
                "candidate_protospacer": x["protospacer"],
                "chrom": x["chrom"], "guide_start": x["guide_start"],
                "guide_end": x["guide_end"], "strand": x["strand"],
                "cut_site": x["cut_site"], "aa_pos": aa,
                "selected_domain": f"{mt['acc']}(aa{mt['ds']}-{mt['de']})",
                "deepspcas9": dsc,
                "off_max_cfd_screen": round(screen, 4),
                "coverage": x.get("coverage", ""),
                "cut_spacing_to_partner_bp": sp,
                "meets_spacing_ge50_to_partner": "yes" if sp >= 50 else "no",
                "bulge_gate": g["gate"], "bulge_gate_reason": g["reason"],
                "bulge_max_prob": g["max_prob"],
                "bulge_max_cds_off": g["max_cds_off"],
                "gate_source": g["source"],
                "meets_screen_le_0.6": "yes" if screen <= 0.6 else "no",
                "meets_screen_le_0.7": "yes" if screen <= 0.7 else "no",
                "valid_approved_candidate": "yes" if (screen <= 0.6 and sp >= 50 and g["gate"] == "pass") else "no",
                "valid_fallback_candidate": "yes" if (screen <= 0.7 and sp >= 50 and g["gate"] == "pass") else "no",
            }
            slot_rows.append(rec)
        slot_rows.sort(key=lambda r: (
            0 if r["bulge_gate"] == "pass" else
            1 if r["bulge_gate"] == "review" else 2,
            0 if r["cut_spacing_to_partner_bp"] >= 50 else 1,
            -float(r["deepspcas9"] or 0)))
        alt_rows.extend(slot_rows)
        pass_rows = [r for r in slot_rows if r["bulge_gate"] == "pass"
                     and r["cut_spacing_to_partner_bp"] >= 50]
        if not pass_rows:
            pass_rows = [r for r in slot_rows if r["bulge_gate"] == "pass"]
        best = pass_rows[0] if pass_rows else (slot_rows[0] if slot_rows else None)
        n_app = sum(1 for r in slot_rows if r["valid_approved_candidate"] == "yes")
        n_fb = sum(1 for r in slot_rows if r["valid_fallback_candidate"] == "yes")
        sum_rows.append({
            "baseline_version": BASELINE, "reference_genome": REFERENCE,
            "generated_at": NOW,
            "locus": locus, "symbol": row["symbol"], "guide_no": gno,
            "slot_protospacer": row["protospacer"],
            "n_candidates_evaluated": len(slot_rows),
            "n_spacing_ge50": sum(1 for r in slot_rows
                                  if r["cut_spacing_to_partner_bp"] >= 50),
            "n_gate_pass": sum(1 for r in slot_rows if r["bulge_gate"] == "pass"),
            "n_gate_review": sum(1 for r in slot_rows if r["bulge_gate"] == "review"),
            "n_gate_excluded": sum(1 for r in slot_rows if r["bulge_gate"] == "excluded"),
            "n_valid_approved": n_app,
            "n_valid_fallback": n_fb,
            "best_candidate_protospacer": best["candidate_protospacer"] if best else "none",
            "best_candidate_aa": best["aa_pos"] if best else "",
            "best_candidate_deepspcas9": best["deepspcas9"] if best else "",
            "best_candidate_off_max_cfd_screen": best["off_max_cfd_screen"] if best else "",
            "best_candidate_spacing_bp": best["cut_spacing_to_partner_bp"] if best else "",
            "best_candidate_gate": best["bulge_gate"] if best else "",
            "best_candidate_valid_approved": best["valid_approved_candidate"] if best else "",
            "conclusion": (
                (f"存在 {n_app} 个满足脱靶(screen<=0.6)+间距>=50bp+bulge pass 的严格域内替代候选；"
                 f"最佳替代 {best['candidate_protospacer']} (aa{best['aa_pos']}) "
                 f"DeepSpCas9={best['deepspcas9']}，"
                 + ("预测活性偏低(<40)，需人工评估是否值得替换"
                    if float(best["deepspcas9"] or 0) < 40
                    else "预测活性可用，仍需人工确认"))
                if n_app else
                ("仅存在 screen 0.6-0.7 的 fallback 级域内替代候选，需人工审核"
                 if n_fb else
                 "不存在同时满足脱靶(screen<=0.7)、间距(>=50bp)与 bulge gate 的严格域内替代候选")),
        })
    if alt_rows:
        write_tsv(OUT / "boundary_window_alternatives.tsv",
                  list(alt_rows[0].keys()), alt_rows)
    if sum_rows:
        write_tsv(OUT / "boundary_window_alternatives_summary.tsv",
                  list(sum_rows[0].keys()), sum_rows)

    # ---------------- B) LOC_Os11g02480 in-domain gate follow-up ----------
    locus = "LOC_Os11g02480"
    mt = meta(locus)
    sel_cuts = [int(g["cut_site"]) for g in vf3_guides if g["candidate"] == locus]
    rows11 = []
    cand_list = []
    for x in vf3_all:
        if x["locus"] != locus or x.get("in_domain") != "yes":
            continue
        screen = float(x["off_max_cfd_screen"] or 0)
        if screen > 0.7:
            continue
        cut = int(x["cut_site"])
        off = mt["tx"].cds_offset_of_genomic(cut)
        aa = (off - 1) // 3 + 1 if off else None
        in_sel = any(ps <= aa <= pe for ps, pe in mt["ranges"]) if aa else False
        cand_list.append((x, aa, screen, cut, in_sel))
    deep = batch_deepspcas9(genome, [c[0] for c in cand_list]) \
        if cand_list else []
    for (x, aa, screen, cut, in_sel), dsc in zip(cand_list, deep):
        g = eval_gate(locus, x)
        print(f"[gate_followup] {locus} in-domain {x['protospacer']} "
              f"aa={aa} strict={in_sel} screen={screen} gate={g['gate']}",
              flush=True)
        rows11.append({
            "baseline_version": BASELINE, "reference_genome": REFERENCE,
            "generated_at": NOW,
            "locus": locus, "symbol": mt["symbol"],
            "protospacer": x["protospacer"], "pam": x["pam"],
            "chrom": x["chrom"], "guide_start": x["guide_start"],
            "guide_end": x["guide_end"], "strand": x["strand"],
            "cut_site": cut, "aa_pos": aa,
            "strict_inside_selected_domain": "yes" if in_sel else "no",
            "domain_edge_status": "strict_inside" if in_sel else "within_30bp_window",
            "deepspcas9": dsc,
            "off_max_cfd_screen": round(screen, 4),
            "min_cut_distance_to_selected": min((abs(cut - c) for c in sel_cuts),
                                                default=99999),
            "bulge_gate": g["gate"], "bulge_gate_reason": g["reason"],
            "bulge_max_prob": g["max_prob"],
            "bulge_max_cds_off": g["max_cds_off"],
            "gate_source": g["source"],
            "valid_approved_candidate": "yes" if (in_sel and screen <= 0.6 and g["gate"] == "pass") else "no",
            "valid_fallback_candidate": "yes" if (in_sel and screen <= 0.7 and g["gate"] == "pass") else "no",
        })
    rows11.sort(key=lambda r: (r["off_max_cfd_screen"],
                               -float(r["deepspcas9"] or 0)))
    if rows11:
        write_tsv(OUT / "LOC_Os11g02480_in_domain_gate_followup.tsv",
                  list(rows11[0].keys()), rows11)
    lines = []
    lines.append("LOC_Os11g02480 域内候选与双 guide 组合可行性复核")
    lines.append("=" * 72)
    lines.append(f"基准: {BASELINE}; 参考: {REFERENCE}; 生成: {NOW}")
    lines.append(f"所选域: {mt['acc']} aa{mt['ds']}-{mt['de']} "
                 f"(基因组 {mt['span'][0]}-{mt['span'][1]})")
    lines.append("")
    lines.append("in_domain=yes 且 off_max_cfd_screen<=0.7 的候选（含 ±30bp 窗口）:")
    for r in rows11:
        lines.append(f"  {r['protospacer']} aa{r['aa_pos']} "
                     f"strict={r['strict_inside_selected_domain']} "
                     f"cut={r['cut_site']} deep={r['deepspcas9']} "
                     f"screen={r['off_max_cfd_screen']} "
                     f"gate={r['bulge_gate']} ({r['gate_source']}) "
                     f"spacing_to_selected={r['min_cut_distance_to_selected']} "
                     f"valid_approved={r['valid_approved_candidate']} "
                     f"valid_fallback={r['valid_fallback_candidate']}")
    n_strict = sum(1 for r in rows11 if r["strict_inside_selected_domain"] == "yes")
    n_strict06 = sum(1 for r in rows11
                     if r["strict_inside_selected_domain"] == "yes"
                     and float(r["off_max_cfd_screen"]) <= 0.6)
    n_strict_pass06 = sum(1 for r in rows11
                          if r["strict_inside_selected_domain"] == "yes"
                          and float(r["off_max_cfd_screen"]) <= 0.6
                          and r["bulge_gate"] == "pass")
    n_strict_pass07 = sum(1 for r in rows11
                          if r["strict_inside_selected_domain"] == "yes"
                          and r["bulge_gate"] == "pass")
    lines.append("")
    lines.append(f"严格域内且 screen<=0.7 的候选数: {n_strict}；其中 screen<=0.6: {n_strict06}，"
                 f"screen<=0.6 且 gate=pass: {n_strict_pass06}，gate=pass(任意<=0.7): {n_strict_pass07}")
    # possible pairs among valid candidates
    approved = [r for r in rows11 if r["valid_approved_candidate"] == "yes"]
    fallback = [r for r in rows11 if r["valid_fallback_candidate"] == "yes"]
    def pair_check(pool):
        pairs = []
        for i in range(len(pool)):
            for j in range(i + 1, len(pool)):
                if abs(int(pool[i]["cut_site"]) - int(pool[j]["cut_site"])) >= 50:
                    pairs.append((pool[i]["protospacer"], pool[j]["protospacer"],
                                  abs(int(pool[i]["cut_site"]) - int(pool[j]["cut_site"]))))
        return pairs
    ap = pair_check(approved)
    fp = pair_check(fallback)
    lines.append(f"满足全部硬性约束(严格域内+screen<=0.6+gate pass)的候选数: {len(approved)}；"
                 f"可组成间距>=50bp 双 guide 组合数: {len(ap)}")
    lines.append(f"fallback 级(screen<=0.7+gate pass)严格域内候选数: {len(fallback)}；"
                 f"可组成间距>=50bp 双 guide 组合数: {len(fp)}")
    for a, b, sp in fp[:10]:
        lines.append(f"  fallback 组合: {a} + {b} (间距 {sp} bp)")
    if len(approved) >= 2 and ap:
        concl = "存在满足全部硬性约束的域内双 guide 组合，需人工审核。"
    elif len(approved) == 1:
        concl = "仅 1 个严格域内候选满足硬性约束，无法组成双 guide 组合。"
    elif n_strict06 == 0:
        concl = ("严格域内且 screen<=0.6 的候选数为 0；当前硬性约束下不存在合格域内双 guide 组合。"
                 + (" 仅存在 fallback 级(screen 0.6-0.7)组合，仍需人工审核且不满足 0.6 脱靶阈值。"
                    if fp else ""))
    else:
        concl = "硬性约束下无合格双 guide 组合（见上表候选 gate/screen 细节）。"
    lines.append("结论: " + concl)
    lines.append("说明: 唯一 screen<=0.6 的 in_domain=yes 候选 AACAGCAGCTCAAAGATCGT 位于域边界外 "
                 f"{5} aa（±30bp 窗口内，非严格域内）且 bulge_gate=review (hold)，不得绕过。")
    (OUT / "LOC_Os11g02480_in_domain_pair_check.txt").write_text(
        "\n".join(lines) + "\n", encoding="utf-8")
    print(f"[gate_followup] done: boundary_alt={len(alt_rows)} "
          f"11g02480_rows={len(rows11)}")


if __name__ == "__main__":
    main()
