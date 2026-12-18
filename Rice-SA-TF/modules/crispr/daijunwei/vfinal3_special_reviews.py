# -*- coding: utf-8 -*-
"""Targeted biological/risk review records for the two special vfinal3 genes.

1. LOC_Os11g02480 (held, review_required):
   - AACAGCAGCTCAAAGATCGT risk record: genome match, cut/aa/domain distance,
     exact <=4mm off-target profile, full bulge scan with per-hit tier under
     the provisional gate (0.9/0.5/0.8), paralog background of bulge hosts.
   - alternatives table: every strict in-domain candidate with screen / deep /
     bulge gate / spacing-to-selected, showing why no valid in-domain pair.
2. LOC_Os02g45054 (no_valid_design):
   - alternatives table: all 16 strict in-domain candidates (all screen > 0.7)
     and the two selected N-terminal non-domain guides marked exploratory only.

Outputs under results/09_crispr/phaseA_vfinal3/.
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
from design_targets import FAMILY_DOMAIN  # noqa: E402
from functional_review import clean, load_annotations, read_tsv, write_tsv  # noqa: E402
from phaseA_domain_fix_audit import batch_deepspcas9  # noqa: E402
from reference import (  # noqa: E402
    domain_genomic_interval, load_genome, load_locus_transcripts,
    load_paralog_map, load_pfam, load_transcripts, revcomp,
)
from safety_gate import classify_hit, hit_consequence  # noqa: E402

BASE = ROOT / "results" / "09_crispr"
VF3 = BASE / "opt" / "vfinal3"
OUT = BASE / "phaseA_vfinal3"
CAND_DIR = OUT / "review_candidates" / "LOC_Os11g02480_AACAG"
NOW = datetime.datetime.now().strftime("%Y-%m-%d %H:%M:%S")
BASELINE = "vfinal3 (independent, fixed coordinates; based on f773c35)"
REFERENCE = "MSU release 7 on IRGSP-1.0 (Nipponbare)"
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
    tx = load_transcripts()
    by_locus = load_locus_transcripts(tx)
    brief, rapmap, rapann, pfam5, interpro, go = load_annotations()
    pfam3 = load_pfam()
    cands, members, _paralogs_old = load_all_candidates()
    paralogs = load_paralog_map()
    genome = load_genome(sorted({t.chrom for t in tx.values()}))
    vf3_all = read_gz_tsv(VF3 / "guides_all_scored.tsv.gz")
    vf3_sel = read_tsv(VF3 / "guides_selected.tsv")
    vf3_sum = {r["candidate"]: r for r in read_tsv(VF3 / "candidate_summary.tsv")}
    vf3_dec = {}
    if (VF3 / "bulge_gate_decisions.tsv").exists():
        for r in read_tsv(VF3 / "bulge_gate_decisions.tsv"):
            vf3_dec[r["protospacer"]] = r
    gate_fu = {}
    fu_p = OUT / "LOC_Os11g02480_in_domain_gate_followup.tsv"
    if fu_p.exists():
        for r in read_tsv(fu_p):
            gate_fu[r["protospacer"]] = r

    def host_annotation(locus):
        if not locus:
            return ""
        b = brief.get(locus, {})
        rapids = sorted(rapmap.get(locus, []))
        rapdesc = clean(rapann[rapids[0]].get("Description", ""), 160) \
            if rapids and rapids[0] in rapann else ""
        return (clean(b.get("annotation", ""), 120)
                + (f" | RAP: {rapids[0]} {rapdesc}" if rapdesc else ""))

    def gene_meta(locus):
        m = members.get(locus, {})
        iso = m.get("isoform_used") or vf3_sum.get(locus, {}).get("isoform", "")
        t = tx[iso]
        fam = vf3_sum.get(locus, {}).get("family", "")
        acc = m.get("pfam_domain") or FAMILY_DOMAIN.get(fam)
        ds = int(m.get("domain_start", 0) or 0)
        de = int(m.get("domain_end", 0) or 0)
        lo, hi = domain_genomic_interval(t, acc, ds, de)
        return {
            "iso": iso, "tx": t, "fam": fam, "acc": acc, "ds": ds, "de": de,
            "ranges": selected_domain_ranges(iso, acc, ds, de, pfam5, interpro),
            "span": (min(lo, hi), max(lo, hi)),
            "protein_len": t.spliced_len // 3,
        }

    def candidate_table(locus):
        mt = gene_meta(locus)
        t = mt["tx"]
        sel_cuts = [int(g["cut_site"]) for g in vf3_sel
                    if g["candidate"] == locus]
        sel_ps = {g["protospacer"]: g["guide_no"] for g in vf3_sel
                  if g["candidate"] == locus}
        rows = [x for x in vf3_all if x["locus"] == locus]
        deep = batch_deepspcas9(genome, rows)
        out = []
        for x, dsc in zip(rows, deep):
            cut = int(x["cut_site"])
            off = t.cds_offset_of_genomic(cut)
            aa = (off - 1) // 3 + 1 if off else None
            in_sel = any(ps <= aa <= pe for ps, pe in mt["ranges"]) if aa else False
            dist_aa = ""
            if aa and mt["ranges"]:
                dist_aa = min(0 if ps <= aa <= pe else min(abs(aa - ps), abs(aa - pe))
                              for ps, pe in mt["ranges"])
            gdist = max(mt["span"][0] - cut, cut - mt["span"][1], 0)
            dec = vf3_dec.get(x["protospacer"], {})
            fu = gate_fu.get(x["protospacer"], {})
            screen = float(x.get("off_max_cfd_screen") or 0)
            sp = min((abs(cut - c) for c in sel_cuts), default=99999)
            gate = fu.get("bulge_gate") or dec.get("gate", "not_evaluated")
            gate_reason = fu.get("bulge_gate_reason") or dec.get("reason", "")
            gate_src = fu.get("gate_source") or (
                "vfinal3_full_run" if dec else "not_evaluated")
            valid = (in_sel and screen <= 0.7 and sp >= 50 and gate == "pass")
            out.append({
                "baseline_version": BASELINE, "reference_genome": REFERENCE,
                "generated_at": NOW, "locus": locus,
                "symbol": vf3_sum.get(locus, {}).get("symbol", ""),
                "family": mt["fam"], "strand": t.strand,
                "protospacer": x["protospacer"], "pam": x["pam"],
                "chrom": x["chrom"], "guide_start": x["guide_start"],
                "guide_end": x["guide_end"], "cut_site": cut,
                "cds_offset": "" if off is None else off,
                "aa_pos": "" if aa is None else aa,
                "selected_domain": f"{mt['acc']}(aa{mt['ds']}-{mt['de']})",
                "strict_inside_selected_domain": "yes" if in_sel else "no",
                "domain_edge_status": "strict_inside" if in_sel else
                ("within_30bp_window" if x.get("in_domain") == "yes" else "outside"),
                "domain_distance_aa": dist_aa,
                "domain_genomic_distance_bp": gdist,
                "deepspcas9": dsc,
                "off_max_cfd_screen": round(screen, 4),
                "off_n_le4mm_screen": x.get("off_n_le4mm_screen", ""),
                "coverage": x.get("coverage", ""),
                "in_domain_flag": x.get("in_domain", ""),
                "place_rank": x.get("place_rank", ""),
                "bulge_gate": gate,
                "bulge_reason": gate_reason,
                "bulge_gate_source": gate_src,
                "min_cut_distance_to_selected": sp,
                "spacing_ge50_to_selected": "yes" if sp >= 50 else "no",
                "selected_in_vfinal3": "yes" if x["protospacer"] in sel_ps else "no",
                "selected_guide_no": sel_ps.get(x["protospacer"], ""),
                "meets_screen_le_0.6": "yes" if screen <= 0.6 else "no",
                "meets_screen_le_0.7": "yes" if screen <= 0.7 else "no",
                "valid_in_domain_candidate_under_constraints": "yes" if valid else "no",
                "exploratory_only": "yes" if (locus == "LOC_Os02g45054") else "no",
            })
        out.sort(key=lambda r: (0 if r["strict_inside_selected_domain"] == "yes" else 1,
                                r["off_max_cfd_screen"],
                                -float(r["deepspcas9"] or 0)))
        return mt, out

    # ---------------- LOC_Os11g02480 ----------------
    mt11, alt11 = candidate_table("LOC_Os11g02480")
    write_tsv(OUT / "LOC_Os11g02480_alternatives_review.tsv",
              list(alt11[0].keys()), alt11)
    strict11 = [r for r in alt11 if r["strict_inside_selected_domain"] == "yes"]
    flag11 = [r for r in alt11 if r["in_domain_flag"] == "yes"]
    valid11 = [r for r in alt11
               if r["valid_in_domain_candidate_under_constraints"] == "yes"]

    # ---------------- LOC_Os02g45054 ----------------
    mt02, alt02 = candidate_table("LOC_Os02g45054")
    write_tsv(OUT / "LOC_Os02g45054_alternatives_review.tsv",
              list(alt02[0].keys()), alt02)
    strict02 = [r for r in alt02 if r["strict_inside_selected_domain"] == "yes"]
    flag02 = [r for r in alt02 if r["in_domain_flag"] == "yes"]
    valid02 = [r for r in alt02
               if r["valid_in_domain_candidate_under_constraints"] == "yes"]

    # ---------------- AACAG candidate risk review ----------------
    c11 = [x for x in vf3_all if x["protospacer"] == REVIEW_CANDIDATE][0]
    t = mt11["tx"]
    cut = int(c11["cut_site"])
    off = t.cds_offset_of_genomic(cut)
    aa = (off - 1) // 3 + 1 if off else None
    in_sel = any(ps <= aa <= pe for ps, pe in mt11["ranges"]) if aa else False
    dist_aa = min(0 if ps <= aa <= pe else min(abs(aa - ps), abs(aa - pe))
                  for ps, pe in mt11["ranges"]) if aa else ""
    gdist = max(mt11["span"][0] - cut, cut - mt11["span"][1], 0)
    gs = int(c11["guide_start"])
    seq = genome[c11["chrom"]]
    if c11["strand"] == "+":
        ok_ps = seq[gs - 1:gs - 1 + 20] == c11["protospacer"]
        ok_pam = seq[gs + 19:gs + 22] == c11["pam"]
    else:
        ok_ps = seq[gs - 1:gs - 1 + 20] == revcomp(c11["protospacer"])
        ok_pam = seq[gs - 4:gs - 1] == revcomp(c11["pam"])
    dec = vf3_dec.get(REVIEW_CANDIDATE, {})
    exact = {}
    exact_p = CAND_DIR / "exact_offtarget.tsv"
    if exact_p.exists():
        ex = read_tsv(exact_p)
        exact = ex[0] if ex else {}
    bulge_rows = []
    if (CAND_DIR / "bulge_off_targets.tsv").exists():
        bulge_rows = read_tsv(CAND_DIR / "bulge_off_targets.tsv")
    bsum = {}
    if (CAND_DIR / "bulge_summary.tsv").exists():
        bs = read_tsv(CAND_DIR / "bulge_summary.tsv")
        bsum = bs[0] if bs else {}

    # recompute per-hit tier under the provisional gate (0.9/0.5/0.8)
    cocut_set = set()
    for h, cls, ident in paralogs.get("LOC_Os11g02480", []):
        if ident >= 0.90 and h in {c[0] for c in cands}:
            cocut_set.add(h)
    risk_rows = []
    tier_counts = {}
    for h in bulge_rows:
        prob = float(h["bulge_prob"])
        fmin = float(h["fold_min"]) if h.get("fold_min") not in ("", None) else prob
        host = h.get("host_locus", "")
        region = h.get("host_region", "")
        is_self = host == "LOC_Os11g02480"
        is_cocut = host in cocut_set and not is_self
        hcut = (int(h["off_guide_start"]) + 16 if h["off_strand"] == "+"
                else int(h["off_guide_end"]) - 16)
        cons, cds_off, dom = hit_consequence(host, hcut, by_locus, pfam3) \
            if host else ("intergenic", None, "")
        tier = classify_hit(prob, region, cons, fmin, is_self=is_self,
                            is_cocut=is_cocut)
        tier_counts[tier] = tier_counts.get(tier, 0) + 1
        if tier in ("hard_exclude", "manual_review") or prob >= 0.5:
            pl_class = ""
            for hl, cls, ident in paralogs.get("LOC_Os11g02480", []):
                if hl == host:
                    pl_class = f"{cls}(identity={ident})"
                    break
            risk_rows.append({
                "baseline_version": BASELINE, "reference_genome": REFERENCE,
                "generated_at": NOW,
                "locus": "LOC_Os11g02480", "protospacer": REVIEW_CANDIDATE,
                "bulge_type": h["bulge_type"], "bulge_pos": h["bulge_pos"],
                "mismatches": h["mismatches"], "cfd_bulge": h["cfd_bulge"],
                "bulge_prob": prob, "fold_min": h.get("fold_min", ""),
                "fold_max": h.get("fold_max", ""),
                "off_chrom": h["off_chrom"],
                "off_guide_start": h["off_guide_start"],
                "off_guide_end": h["off_guide_end"],
                "off_strand": h["off_strand"], "off_pam": h["off_pam"],
                "host_locus": host, "host_region": region,
                "host_cut": hcut, "host_consequence": cons,
                "host_cds_offset": "" if cds_off is None else cds_off,
                "host_pfam_overlap": dom,
                "host_paralog_class": pl_class,
                "host_annotation": host_annotation(host),
                "tier_provisional_gate": tier,
            })
    risk_rows.sort(key=lambda r: (-float(r["bulge_prob"]),
                                  -float(r["fold_min"] or 0)))
    if risk_rows:
        write_tsv(OUT / "LOC_Os11g02480_candidate_risk_review.tsv",
                  list(risk_rows[0].keys()), risk_rows)

    top = risk_rows[0] if risk_rows else {}
    lines = []
    lines.append("LOC_Os11g02480 候选 AACAGCAGCTCAAAGATCGT 独立风险审查记录")
    lines.append("=" * 72)
    lines.append(f"基准: {BASELINE}")
    lines.append(f"参考基因组: {REFERENCE}")
    lines.append(f"生成时间: {NOW}")
    lines.append("")
    lines.append("一、候选基本信息与参考基因组匹配")
    lines.append("-" * 72)
    lines.append(f"  基因: LOC_Os11g02480 ({vf3_sum.get('LOC_Os11g02480', {}).get('symbol', '')}, {mt11['fam']})")
    lines.append(f"  所选结构域: {mt11['acc']} aa{mt11['ds']}-{mt11['de']} (基因组 {mt11['span'][0]}-{mt11['span'][1]})")
    lines.append(f"  候选序列: {c11['protospacer']}  PAM: {c11['pam']}")
    lines.append(f"  位置: {c11['chrom']}:{c11['guide_start']}-{c11['guide_end']}({c11['strand']})  cut={cut}")
    lines.append(f"  参考基因组 protospacer 匹配: {ok_ps}; PAM 匹配: {ok_pam}")
    lines.append(f"  CDS offset={off}; aa={aa}; 严格落入所选域: {'yes' if in_sel else 'no'}; "
                 f"边界外 {dist_aa} aa / {gdist} bp (in_domain flag={c11.get('in_domain')})")
    cand_deep = batch_deepspcas9(genome, [c11])[0]
    lines.append(f"  DeepSpCas9={cand_deep}; "
                 f"coverage={c11.get('coverage', '')}; off_max_cfd_screen={c11.get('off_max_cfd_screen', '')}")
    lines.append(f"  vfinal3 bulge gate: {dec.get('gate', '')} | {dec.get('reason', '')}")
    lines.append("")
    lines.append("二、精确 <=4mm 脱靶背景（exact_offtarget_check, cap 0.7）")
    lines.append("-" * 72)
    if exact:
        lines.append(f"  exceeded_cap07={exact.get('exceeded_cap07', '')}; "
                     f"off_max_cfd_exact={exact.get('off_max_cfd_exact', '')}; "
                     f"off_n_exact={exact.get('off_n_exact', '')}; "
                     f"off_host_cds_exact={exact.get('off_host_cds_exact', '')}")
        lines.append(f"  top_hit: {exact.get('top_hit', '')}")
    else:
        lines.append("  (exact_offtarget.tsv 缺失)")
    ex_full_p = CAND_DIR / "exact_offtargets_full.tsv"
    if ex_full_p.exists():
        ex_full = read_tsv(ex_full_p)
        by_region = {}
        by_paralog = {}
        for r in ex_full:
            by_region[r["host_region"]] = by_region.get(r["host_region"], 0) + 1
            key = r["host_paralog_class"] or "not_in_homolog_table"
            by_paralog[key] = by_paralog.get(key, 0) + 1
        lines.append(f"  全量 <=4mm 命中明细: {len(ex_full)} 条 (exact_offtargets_full.tsv); "
                     f"按宿主区域={by_region}; 按宿主旁系等级={by_paralog}")
        lines.append("  cfd 最高前 5 条:")
        for r in ex_full[:5]:
            lines.append(f"    cfd={r['cfd']} mm{r['mismatches']} {r['off_chrom']}:"
                         f"{r['off_guide_start']}{r['off_strand']} {r['off_pam']} "
                         f"host={r['host_locus'] or 'intergenic'} {r['host_region']} "
                         f"paralog={r['host_paralog_class'] or '-'}")
    lines.append("")
    lines.append("三、Bulge 风险（bulge_scan 全量扫描 + 临时闸门 0.9/0.5/0.8 复核）")
    lines.append("-" * 72)
    if bsum:
        lines.append(f"  候选位点 n_candidates={bsum.get('n_candidates', '')}; "
                     f"novel DNA={bsum.get('n_novel_dna', '')} (max_prob={bsum.get('max_prob_dna', '')}); "
                     f"novel RNA={bsum.get('n_novel_rna', '')} (max_prob={bsum.get('max_prob_rna', '')})")
    lines.append(f"  命中总数={len(bulge_rows)}; 临时闸门分级计数={tier_counts}")
    if top:
        lines.append("  最高风险命中:")
        lines.append(f"    {top['bulge_type']} bulge b{top['bulge_pos']} mm{top['mismatches']} "
                     f"cfd_bulge={top['cfd_bulge']} bulge_prob={top['bulge_prob']} "
                     f"fold_min={top['fold_min']} fold_max={top['fold_max']}")
        lines.append(f"    宿主: {top['off_chrom']}:{top['off_guide_start']}-{top['off_guide_end']}"
                     f"({top['off_strand']}) PAM={top['off_pam']} host={top['host_locus']} "
                     f"region={top['host_region']} consequence={top['host_consequence']} "
                     f"cds_offset={top['host_cds_offset']} pfam={top['host_pfam_overlap'] or 'none'}")
        lines.append(f"    宿主旁系背景: {top['host_paralog_class'] or 'not in homolog table'}")
        lines.append(f"    宿主注释: {top['host_annotation']}")
    n_manual = tier_counts.get("manual_review", 0)
    n_hard = tier_counts.get("hard_exclude", 0)
    lines.append("")
    lines.append("四、生物学解释与处理结论")
    lines.append("-" * 72)
    if top and top.get("host_locus") == "LOC_Os12g02420":
        lines.append("  - 最高风险 bulge 命中位于 LOC_Os12g02420 CDS，模型概率接近 1 且 5 折一致")
        lines.append("    (fold_min 接近 1)，提示真实存在的 bulge 型切割风险，而非低置信噪声。")
        lines.append("  - LOC_Os12g02420 与 LOC_Os11g02480 为 near_identical 旁系同源 (identity 0.969)，")
        lines.append("    但不在 47 个候选基因集合内，因此不属于设计定义的冗余共切 (cocut) 伙伴；")
        lines.append("    若使用该 guide，可能同时影响 OsWRKY46 及其近同源旁系基因，需明确评估是否接受。")
        lines.append("  - 负链坐标修复后该宿主位点 consequence 为 CDS_other（非 Pfam 域内），")
        lines.append("    因此闸门分级由 hard_exclude 降为 manual_review，但风险概率本身未变。")
    lines.append(f"  - 临时闸门分级: hard_exclude={n_hard}, manual_review={n_manual}; 闸门结论保持 review (hold)。")
    lines.append("  - 精确 <=4mm 脱靶背景同样指向该旁系: 最高 CFD 命中为 LOC_Os12g02420 CDS 的")
    lines.append("    1-mismatch 位点 (cfd 0.5333)，另有 91 条 <=4mm 命中（27 条位于宿主 CDS），")
    lines.append("    说明该 guide 的主要序列相近风险集中于 OsWRKY46 近同源旁系。")
    lines.append("  - 该候选自身位于所选 WRKY 域 (PF03106 aa44-105) 边界外，并非严格域内 guide。")
    lines.append("  - 处理: 保持 review_required；不得绕过 bulge_gate；不得自动改为 pass；")
    lines.append("    不纳入 vfinal3 正式候选集合或 Phase B；仅在独立人工审核并重新验证后另行决定。")
    lines.append("")
    lines.append("五、LOC_Os11g02480 域内替代候选检查")
    lines.append("-" * 72)
    lines.append(f"  严格落入所选域 (PF03106 aa44-105) 的候选数: {len(strict11)}")
    lines.append(f"  in_domain=yes（含 ±30bp 边界窗口）的候选数: {len(flag11)}"
                 f"（其中 {len(flag11) - len(strict11)} 个仅在边界窗口内，非严格域内）")
    n06 = sum(1 for r in flag11 if r["meets_screen_le_0.6"] == "yes")
    n07 = sum(1 for r in flag11 if r["meets_screen_le_0.7"] == "yes")
    ngate = sum(1 for r in flag11 if r["bulge_gate"] == "pass")
    lines.append(f"  窗口含域内候选 off_max_cfd_screen<=0.6: {n06}; <=0.7: {n07}; "
                 f"bulge_gate=pass: {ngate}")
    lines.append(f"  满足全部约束(严格域内+screen<=0.7+spacing>=50+gate pass): {len(valid11)}")
    pool = sorted(flag11, key=lambda r: (r["off_max_cfd_screen"],
                                         -float(r["deepspcas9"] or 0)))
    if pool:
        lines.append("  域内/窗口候选摘要 (按 screen 升序前 12):")
        for r in pool[:12]:
            lines.append(f"    {r['protospacer']} aa{r['aa_pos']} "
                         f"edge={r['domain_edge_status']} cut={r['cut_site']} "
                         f"deep={r['deepspcas9']} screen={r['off_max_cfd_screen']} "
                         f"gate={r['bulge_gate']} spacing={r['min_cut_distance_to_selected']} "
                         f"valid={r['valid_in_domain_candidate_under_constraints']}")
    lines.append("  结论: " + ("存在满足全部约束的域内候选，需人工审核后决定。"
                              if valid11 else
                              "当前约束下不存在合格的域内双 guide 组合（含 bulge_gate 限制），"
                              "该基因暂无满足全部设计约束的方案。"))
    (OUT / "LOC_Os11g02480_candidate_risk_summary.txt").write_text(
        "\n".join(lines) + "\n", encoding="utf-8")

    # ---------------- combined summary ----------------
    out2 = []
    out2.append("特殊基因审阅摘要（vfinal3 Phase A）")
    out2.append("=" * 72)
    out2.append(f"基准: {BASELINE}; 参考: {REFERENCE}; 生成: {NOW}")
    out2.append("")
    out2.append("LOC_Os02g45054 (no_valid_design):")
    out2.append(f"  所选域 {mt02['acc']} aa{mt02['ds']}-{mt02['de']} "
                f"(基因组 {mt02['span'][0]}-{mt02['span'][1]})")
    out2.append(f"  严格域内候选数: {len(strict02)}; in_domain=yes(含±30bp 窗口): {len(flag02)}; "
                f"screen<=0.6: "
                f"{sum(1 for r in flag02 if r['meets_screen_le_0.6'] == 'yes')}; "
                f"screen<=0.7: {sum(1 for r in flag02 if r['meets_screen_le_0.7'] == 'yes')}; "
                f"gate pass: {sum(1 for r in flag02 if r['bulge_gate'] == 'pass')}; "
                f"满足全部约束: {len(valid02)}")
    min_screen = min((r["off_max_cfd_screen"] for r in flag02), default=None)
    out2.append(f"  域内候选最小 off_max_cfd_screen: {min_screen}")
    sel02 = [r for r in alt02 if r["selected_in_vfinal3"] == "yes"]
    for r in sel02:
        out2.append(f"  当前 vfinal3 选中 guide g{r['selected_guide_no']}: {r['protospacer']} "
                    f"aa{r['aa_pos']} edge={r['domain_edge_status']} "
                    f"deep={r['deepspcas9']} screen={r['off_max_cfd_screen']} "
                    f"gate={r['bulge_gate']} -> 仅探索性非域内候选")
    out2.append("  结论: 不降低脱靶阈值；不将 N 端非域内 guide 作为正式结构域靶向设计；")
    out2.append("        保持 no_valid_design；保留为待解决设计目标。")
    out2.append("")
    out2.append("LOC_Os11g02480 (review_required):")
    out2.append(f"  严格域内候选数: {len(strict11)}; in_domain=yes(含±30bp 窗口): {len(flag11)}; "
                f"满足全部约束: {len(valid11)}")
    out2.append(f"  审查候选 {REVIEW_CANDIDATE}: bulge_gate={dec.get('gate', '')}; "
                f"最高风险命中 {top.get('bulge_type', '')} b{top.get('bulge_pos', '')} "
                f"prob={top.get('bulge_prob', '')} host={top.get('host_locus', '')} "
                f"({top.get('host_paralog_class', '')})")
    out2.append("  结论: 保持 review_required；不得绕过 bulge_gate；不纳入正式候选/Phase B。")
    (OUT / "special_gene_review_summary.txt").write_text(
        "\n".join(out2) + "\n", encoding="utf-8")
    print(f"[vfinal3_special_reviews] 02g45054 strict={len(strict02)} valid={len(valid02)}; "
          f"11g02480 strict={len(strict11)} valid={len(valid11)}; "
          f"AACAG bulge hits={len(bulge_rows)} tiers={tier_counts} top={top.get('host_locus', '')}")


if __name__ == "__main__":
    main()
