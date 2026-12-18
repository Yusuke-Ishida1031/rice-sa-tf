# -*- coding: utf-8 -*-
"""Construct-compatibility audit: internal BsaI sites in guide cassettes.

The pYLCRISPR/Cas9-MH/B Golden Gate system uses BsaI; any internal BsaI
recognition site (GGTCTC or GAGACC) inside a guide spacer/cassette blocks
assembly.  This script:
  1) audits vfinal3 formal (82), vfinal3 selected (94), vfinal2 selected (94)
     and all vfinal3 scored candidates (7936) for internal BsaI sites;
  2) builds a fully verified BsaI-free strict-domain replacement proposal for
     any formal guide carrying an internal BsaI site (currently
     LOC_Os09g25070 g2, AGGCGGAGACCGTGAAGGAT, contains GAGACC);
  3) appends a blocking decision item to manual_review/manual_review_decisions.tsv.

Does not modify formal vfinal3 outputs.
"""
import csv
import datetime
import gzip
import sys
from collections import Counter, defaultdict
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
    analyze_deletion, load_annotations, read_tsv, write_tsv,
)
from off_target import OffTargetIndex  # noqa: E402
from phaseA_domain_fix_audit import batch_deepspcas9  # noqa: E402
from reference import (  # noqa: E402
    domain_genomic_interval, load_genome, load_locus_transcripts,
    load_paralog_map, load_pfam, load_transcripts, revcomp,
)
from safety_gate import evaluate_bulge_gate, gate_reason  # noqa: E402

BASE = ROOT / "results" / "09_crispr"
VF3 = BASE / "opt" / "vfinal3"
VF2 = BASE / "opt" / "vfinal2"
PA = BASE / "phaseA_vfinal3"
OUT = PA
MR = PA / "manual_review"
NOW = datetime.datetime.now().strftime("%Y-%m-%d %H:%M:%S")
BASELINE = "vfinal3 (independent, fixed coordinates; based on f773c35)"
REFERENCE = "MSU release 7 on IRGSP-1.0 (Nipponbare)"
MAX_MM = 4
CAP = 0.7


def read_gz_tsv(p):
    with gzip.open(p, "rt", encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def has_bsai(s):
    return ("GGTCTC" in s) or ("GAGACC" in s)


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
    MR.mkdir(parents=True, exist_ok=True)
    tx = load_transcripts()
    by_locus = load_locus_transcripts(tx)
    genome = load_genome(sorted({t.chrom for t in tx.values()}))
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

    vf3_sel = read_tsv(VF3 / "guides_selected.tsv")
    vf3_all = read_gz_tsv(VF3 / "guides_all_scored.tsv.gz")
    vf3_sum = {r["candidate"]: r for r in read_tsv(VF3 / "candidate_summary.tsv")}
    vf2_sel = read_tsv(VF2 / "guides_selected.tsv")
    vf3_dec = {}
    for r in read_tsv(VF3 / "bulge_gate_decisions.tsv"):
        vf3_dec[r["protospacer"]] = r
    gate_cache = {}
    for fname, key in (
            ("boundary_window_alternatives.tsv", "candidate_protospacer"),
            ("LOC_Os11g02480_in_domain_gate_followup.tsv", "protospacer")):
        p = PA / fname
        if p.exists():
            for r in read_tsv(p):
                if r.get("bulge_gate") in ("pass", "review", "excluded"):
                    gate_cache[r[key]] = {
                        "gate": r["bulge_gate"],
                        "reason": r.get("bulge_gate_reason", ""),
                        "max_prob": r.get("bulge_max_prob", ""),
                        "max_cds_off": r.get("bulge_max_cds_off", ""),
                    }

    # ---------------- BsaI audit across scopes ----------------
    audit = []

    def add_scope(scope, rows, protospacer_key="protospacer", locus_key=None):
        hits = []
        for r in rows:
            ps = r[protospacer_key]
            if has_bsai(ps):
                hits.append((r.get(locus_key or "locus", r.get("candidate", "")),
                             r.get("guide_no", r.get("cassette_no", "")), ps))
        audit.append({
            "scope": scope, "n_checked": len(rows),
            "n_with_internal_bsai": len(hits),
            "hits": "; ".join(f"{l} g{g} {ps}" for l, g, ps in hits) or "none",
        })
        return hits

    formal_hits = add_scope("vfinal3_formal_82", read_tsv(
        PA / "formal_guides" / "guides_selected.tsv"), "protospacer", "candidate")
    add_scope("vfinal3_selected_94", vf3_sel, "protospacer", "candidate")
    add_scope("vfinal2_selected_94", vf2_sel, "protospacer", "candidate")
    add_scope("vfinal3_all_scored_7936", vf3_all, "protospacer", "locus")
    write_tsv(OUT / "construct_compat_audit.tsv",
              ["scope", "n_checked", "n_with_internal_bsai", "hits"], audit)

    # ---------------- replacement proposal for BsaI-carrying formal guides ----------------
    # group formal hits by locus/guide_no; currently only LOC_Os09g25070 g2
    by_gene = defaultdict(dict)
    for g in vf3_sel:
        by_gene[g["candidate"]][g["guide_no"]] = g
    alt_by_locus = defaultdict(list)
    for r in vf3_all:
        alt_by_locus[r["locus"]].append(r)

    proposal_rows = []
    for locus, gno, ps_bad in formal_hits:
        partner_no = "2" if gno == "1" else "1"
        partner = by_gene[locus][partner_no]
        cur = by_gene[locus][gno]
        m = members.get(locus, {})
        iso = m.get("isoform_used") or vf3_sum.get(locus, {}).get("isoform", "")
        t = tx[iso]
        fam = vf3_sum.get(locus, {}).get("family", "")
        acc = m.get("pfam_domain") or FAMILY_DOMAIN.get(fam)
        ds = int(m.get("domain_start", 0) or 0)
        de = int(m.get("domain_end", 0) or 0)
        ranges = selected_domain_ranges(iso, acc, ds, de, pfam5, interpro)
        dom_offsets = set()
        for a, b in ranges:
            dom_offsets.update(range((a - 1) * 3 + 1, b * 3 + 1))

        def pm(g_a, g_b):
            d = analyze_deletion([g_a, g_b], t, pfam5.get(iso, []),
                                 interpro.get(iso, []))
            ov = sorted(set(d["cds_offsets"]) & dom_offsets)
            d["selected_domain_overlap_bp"] = len(ov)
            return d

        cur_d = pm(cur, partner)
        partner_cut = int(partner["cut_site"])
        cands_pool = []
        for x in alt_by_locus[locus]:
            cut = int(x["cut_site"])
            off = t.cds_offset_of_genomic(cut)
            aa = (off - 1) // 3 + 1 if off else None
            if not aa or not any(a <= aa <= b for a, b in ranges):
                continue
            prom = PROMOTER_CYCLE[(int(gno) - 1) % len(PROMOTER_CYCLE)]
            rule = "ok" if x["protospacer"][0] == PROMOTER_START_BASE.get(prom, "") else "mismatch"
            spacer = x["protospacer"][1:] if rule == "ok" else x["protospacer"]
            if has_bsai(x["protospacer"]) or has_bsai(spacer):
                continue
            screen = float(x.get("off_max_cfd_screen") or 0)
            sp = abs(cut - partner_cut)
            if screen > 0.6 or sp < 50:
                continue
            if abs(float(x.get("coverage") or 0) - 1.0) > 1e-9:
                continue
            # genome/PAM match
            seq = genome[x["chrom"]]
            gs, ge = int(x["guide_start"]), int(x["guide_end"])
            if x["strand"] == "+":
                ok_g = (seq[gs - 1:gs - 1 + 20] == x["protospacer"]
                        and seq[ge:ge + 3] == x["pam"])
            else:
                ok_g = (seq[gs - 1:gs - 1 + 20] == revcomp(x["protospacer"])
                        and seq[gs - 4:gs - 1] == revcomp(x["pam"]))
            if not ok_g:
                continue
            d = pm(x, partner)
            cands_pool.append((x, aa, screen, sp, rule, prom, d))
        # DeepSpCas9 for pool
        deeps = batch_deepspcas9(genome, [c[0] for c in cands_pool]) if cands_pool else []
        # gate evaluation + exact off-target
        index = None
        recs = []
        for (x, aa, screen, sp, rule, prom, d), dsc in zip(cands_pool, deeps):
            ps = x["protospacer"]
            dec = vf3_dec.get(ps)
            if dec and dec.get("gate") in ("pass", "review", "excluded"):
                gate, reason = dec["gate"], dec.get("reason", "")
                mprob, mcds, gsrc = dec.get("bulge_max_prob", ""), dec.get("bulge_max_cds_off", ""), "vfinal3_full_run"
            elif ps in gate_cache:
                gc = gate_cache[ps]
                gate, reason = gc["gate"], gc["reason"]
                mprob, mcds, gsrc = gc["max_prob"], gc["max_cds_off"], "followup_cache"
            else:
                if index is None:
                    index = OffTargetIndex(genome)
                res = evaluate_bulge_gate(
                    index, locus, ps, x["chrom"], int(x["guide_start"]),
                    x["strand"], gene_ix, by_locus, pfam3,
                    cocut.get(locus, frozenset()), hard_prob=0.9,
                    med_prob=0.5, fold_min=0.8)
                gate, reason = res["gate"], gate_reason(res)
                mprob, mcds, gsrc = res["max_prob"], res["max_cds_off"], "followup_evaluation"
            recs.append({
                "x": x, "aa": aa, "screen": screen, "sp": sp, "rule": rule,
                "prom": prom, "d": d, "deep": dsc, "gate": gate,
                "reason": reason, "mprob": mprob, "mcds": mcds,
                "gsrc": gsrc,
            })
        # exact check for gate-pass candidates
        exact_map = {}
        gate_pass = [r for r in recs if r["gate"] == "pass"]
        if gate_pass:
            if index is None:
                index = OffTargetIndex(genome)
            for r in gate_pass:
                ps = r["x"]["protospacer"]
                gs = int(r["x"]["guide_start"])
                chrom = r["x"]["chrom"]
                exceeded, _ = index.scan_exact_until(ps, MAX_MM, cap=CAP,
                                                     exclude=(chrom, gs))
                if exceeded:
                    exact_map[ps] = {"exceeded_cap07": "yes",
                                     "off_max_cfd_exact": "", "off_n_exact": "",
                                     "off_host_cds_exact": "", "exact_top_hit": ""}
                else:
                    hits = [h for h in index.scan_exact(ps, MAX_MM)
                            if not (h["mismatches"] == 0 and h["chrom"] == chrom
                                    and abs(h["guide_start"] - gs) < 20)]
                    top = hits[0] if hits else None
                    host = gene_ix.host(top["chrom"], top["guide_start"]) if top else ""
                    exact_map[ps] = {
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
                print(f"[construct_compat] exact {ps} -> {exact_map[ps]['exceeded_cap07']} "
                      f"max={exact_map[ps]['off_max_cfd_exact']} n={exact_map[ps]['off_n_exact']}",
                      flush=True)
        for r in recs:
            x = r["x"]
            ps = x["protospacer"]
            ex = exact_map.get(ps, {"exceeded_cap07": "not_run_gate_not_pass",
                                    "off_max_cfd_exact": "", "off_n_exact": "",
                                    "off_host_cds_exact": "", "exact_top_hit": ""})
            try:
                exv = float(ex["off_max_cfd_exact"]) if ex["off_max_cfd_exact"] != "" else None
            except ValueError:
                exv = None
            passes = (r["gate"] == "pass" and ex["exceeded_cap07"] == "no"
                      and exv is not None and exv <= 0.6)
            d = r["d"]
            cur_off = t.cds_offset_of_genomic(int(cur["cut_site"]))
            cur_aa = (cur_off - 1) // 3 + 1 if cur_off else ""
            proposal_rows.append({
                "baseline_version": BASELINE, "reference_genome": REFERENCE,
                "generated_at": NOW,
                "locus": locus,
                "symbol": vf3_sum.get(locus, {}).get("symbol", ""),
                "slot_guide_no": gno,
                "current_protospacer": cur["protospacer"],
                "current_issue": "internal_BsaI_site_GAGACC_in_protospacer",
                "current_aa_pos": cur_aa,
                "current_deepspcas9": cur.get("deepspcas9", ""),
                "current_off_max_cfd": cur.get("off_max_cfd", ""),
                "current_bulge_gate": cur.get("bulge_gate", ""),
                "current_pair_genomic_len_bp": cur_d["genomic_len"],
                "current_pair_cds_deleted_bp": cur_d["cds_deleted_bp"],
                "current_pair_cds_mod3": cur_d["cds_mod3"],
                "current_pair_cds_frame_preserved": cur_d["cds_frame_preserved"],
                "current_pair_selected_domain_overlap_bp": cur_d["selected_domain_overlap_bp"],
                "candidate_protospacer": ps,
                "candidate_pam": x["pam"],
                "candidate_chrom": x["chrom"],
                "candidate_guide_start": x["guide_start"],
                "candidate_guide_end": x["guide_end"],
                "candidate_strand": x["strand"],
                "candidate_cut_site": x["cut_site"],
                "candidate_aa_pos": r["aa"],
                "candidate_domain_edge_status": "strict_inside",
                "candidate_selected_domain": f"{acc}(aa{ds}-{de})",
                "candidate_deepspcas9": r["deep"],
                "candidate_off_max_cfd_screen": round(r["screen"], 4),
                "candidate_exceeded_cap07": ex["exceeded_cap07"],
                "candidate_off_max_cfd_exact": ex["off_max_cfd_exact"],
                "candidate_off_n_exact": ex["off_n_exact"],
                "candidate_off_host_cds_exact": ex["off_host_cds_exact"],
                "candidate_exact_top_hit": ex["exact_top_hit"],
                "candidate_bulge_gate": r["gate"],
                "candidate_bulge_gate_reason": r["reason"],
                "candidate_bulge_max_prob": r["mprob"],
                "candidate_bulge_max_cds_off": r["mcds"],
                "candidate_gate_source": r["gsrc"],
                "candidate_spacing_to_partner_bp": r["sp"],
                "candidate_coverage": x.get("coverage", ""),
                "candidate_isoforms_hit": x.get("isoforms_hit", ""),
                "candidate_genome_match": "yes",
                "candidate_bsai_free": "yes",
                "candidate_cassette_promoter": r["prom"],
                "candidate_start_base_rule": r["rule"],
                "candidate_pair_genomic_len_bp": d["genomic_len"],
                "candidate_pair_genomic_mod3": d["genomic_mod3"],
                "candidate_pair_cds_deleted_bp": d["cds_deleted_bp"],
                "candidate_pair_cds_mod3": d["cds_mod3"],
                "candidate_pair_cds_frame_preserved": d["cds_frame_preserved"],
                "candidate_pair_affected_protein_aa_range": f"{d['aa_min']}-{d['aa_max']}",
                "candidate_pair_exons_affected": ",".join(str(z) for z in d["exons"]),
                "candidate_pair_spans_intron": d["spans_intron"],
                "candidate_pair_selected_domain_overlap_bp": d["selected_domain_overlap_bp"],
                "candidate_pair_pfam_overlap_bp": sum(z["bp"] for z in d["pfam_ov"]),
                "candidate_pair_pfam_overlap_detail": "; ".join(
                    f"{z['acc']}:{z['name']}(aa{z['ps']}-{z['pe']},{z['bp']}bp)"
                    for z in d["pfam_ov"]) or "none",
                "candidate_pair_interpro_overlap_detail": "; ".join(
                    f"{z['ipr']}:{z['desc']}(aa{z['ms']}-{z['me']},{z['bp']}bp)"
                    for z in d["ip_ov"]) or "none",
                "passes_all_checks": "yes" if passes else "no",
            })
    proposal_rows.sort(key=lambda r: (
        r["passes_all_checks"] != "yes",
        -r["candidate_pair_selected_domain_overlap_bp"],
        -float(r["candidate_deepspcas9"] or 0),
        float(r["candidate_off_max_cfd_exact"] or 9)))
    if proposal_rows:
        write_tsv(OUT / "LOC_Os09g25070_g2_replacement_proposal.tsv",
                  list(proposal_rows[0].keys()), proposal_rows)
    best = next((r for r in proposal_rows if r["passes_all_checks"] == "yes"), None)
    for r in proposal_rows:
        r["recommended"] = "yes" if best is not None and \
            r["candidate_protospacer"] == best["candidate_protospacer"] else "no"
    if proposal_rows:
        write_tsv(OUT / "LOC_Os09g25070_g2_replacement_proposal.tsv",
                  list(proposal_rows[0].keys()), proposal_rows)

    # ---------------- summary ----------------
    lines = []
    lines.append("vfinal3 载体构建兼容性审计：内部 BsaI 位点")
    lines.append("=" * 72)
    lines.append(f"基准: {BASELINE}; 参考: {REFERENCE}; 生成: {NOW}")
    lines.append("")
    lines.append("审阅依据: pYLCRISPR/Cas9-MH/B 使用说明（用户提供，未公开资料，仅本地只读审阅，"
                 "未复制进仓库、未上传）；该载体系统使用 BsaI Golden Gate，表达盒内部不得含 BsaI 位点")
    lines.append("（GGTCTC 或 GAGACC）。")
    lines.append("")
    for a in audit:
        lines.append(f"  {a['scope']}: checked={a['n_checked']}, with_internal_BsaI={a['n_with_internal_bsai']}"
                     + (f" -> {a['hits']}" if a['hits'] != "none" else ""))
    lines.append("")
    if formal_hits:
        lines.append("阻断性发现:")
        lines.append("  vfinal3 正式 82 条 guide 中 1 条含内部 BsaI 位点: LOC_Os09g25070 g2 "
                     "AGGCGGAGACCGTGAAGGAT (GAGACC); BsaI Golden Gate 会切开该表达盒，")
        lines.append("  该 guide 不能按 pYLCRISPR/Cas9-MH/B 系统构建。vfinal2 94 条中无此问题；")
        lines.append("  该 guide 是 vfinal3 负链修复后新入选的槽位，说明当前 Phase A 缺少 BsaI 位点过滤规则。")
        lines.append("  建议: (1) 在 Phase A 候选硬过滤中加入内部 BsaI 位点检查（protospacer 及 19/20-nt")
        lines.append("  表达 spacer 均不得含 GGTCTC/GAGACC），用于后续修订版本；")
        lines.append("  (2) 在正式冻结前替换 LOC_Os09g25070 g2；已验证的无 BsaI 严格域内替代见")
        lines.append("  LOC_Os09g25070_g2_replacement_proposal.tsv；")
        lines.append("  (3) 本轮不自动修改 vfinal3 正式选点/Phase B/审计，待人工批准后统一应用。")
        if best:
            lines.append(f"  推荐替代: {best['candidate_protospacer']} (aa{best['candidate_aa_pos']}, "
                         f"DeepSpCas9={best['candidate_deepspcas9']}, "
                         f"screen={best['candidate_off_max_cfd_screen']}, "
                         f"exact={best['candidate_off_max_cfd_exact']}, "
                         f"gate={best['candidate_bulge_gate']}, "
                         f"spacing={best['candidate_spacing_to_partner_bp']} bp, "
                         f"coverage={best['candidate_coverage']}, "
                         f"删除覆盖域={best['candidate_pair_selected_domain_overlap_bp']} bp vs "
                         f"当前 {best['current_pair_selected_domain_overlap_bp']} bp)")
        else:
            lines.append("  未找到通过全部验证的无 BsaI 严格域内替代候选，需重新设计该槽位。")
    else:
        lines.append("未发现正式 guide 含内部 BsaI 位点。")
    (OUT / "construct_compat_summary.txt").write_text("\n".join(lines) + "\n",
                                                      encoding="utf-8")

    # ---------------- append blocking decision to manual_review ledger ----------------
    dec_path = MR / "manual_review_decisions.tsv"
    if dec_path.exists() and formal_hits:
        rows = read_tsv(dec_path)
        item_id = "construct_BsaI_LOC_Os09g25070_g2"
        rows = [r for r in rows if r.get("item_id") != item_id]
        rows.append({
            "item_id": item_id,
            "locus": "LOC_Os09g25070",
            "symbol": vf3_sum.get("LOC_Os09g25070", {}).get("symbol", ""),
            "slot_or_guide": "g2",
            "current_status": "approved (construct-incompatible)",
            "evidence_summary": (
                "LOC_Os09g25070 g2 AGGCGGAGACCGTGAAGGAT 含 GAGACC (BsaI); "
                "pYL BsaI Golden Gate 会切开表达盒；vfinal3 正式 82 条中仅此 1 条；vfinal2 无；"
                "推荐替代 " + (best["candidate_protospacer"] if best else "none")
                + " (严格域内/BsaI-free/已复核)."),
            "recommended_decision": "replace_before_freeze_pending_user_approval",
            "decision_status": "blocking_issue_pending_user_approval",
            "followup": ("冻结前必须替换为无内部 BsaI 位点的 guide 并重新生成 Phase B/审计；"
                         "建议同时在 Phase A 增加 BsaI 硬过滤规则。"),
        })
        write_tsv(dec_path, list(rows[0].keys()), rows)

    print(f"[construct_compat] formal_hits={len(formal_hits)} "
          f"proposal_rows={len(proposal_rows)} best={best['candidate_protospacer'] if best else 'none'}")


if __name__ == "__main__":
    main()
