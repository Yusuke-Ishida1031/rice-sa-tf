# -*- coding: utf-8 -*-
"""vfinal3_revision1 functional classification, recipient-validation targets,
and revision1-vs-vfinal3 comparison summary.

Outputs under results/09_crispr/phaseB_vfinal3_revision1_review/.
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

from design_iterations import load_all_candidates  # noqa: E402
from design_targets import FAMILY_DOMAIN  # noqa: E402
from functional_review import (  # noqa: E402
    ASSESSMENT, analyze_deletion, clean, ipr_ov_str, load_annotations,
    pfam_ov_str, pfam_str, read_tsv, write_tsv,
)
from reference import (  # noqa: E402
    domain_genomic_interval, load_genome, load_transcripts,
)

BASE = ROOT / "results" / "09_crispr"
VF3 = BASE / "opt" / "vfinal3"
R1 = BASE / "opt" / "vfinal3_revision1"
R1A = BASE / "phaseA_vfinal3_revision1"
FORMAL = R1A / "formal_guides"
PHASEB = BASE / "phaseB_vfinal3_revision1"
AUDIT = BASE / "phaseB_vfinal3_revision1_audit"
OUT = BASE / "phaseB_vfinal3_revision1_review"
VF3_REVIEW_ROW = BASE / "phaseB_vfinal3_review" / "pair_deletion_cds_review_vfinal3.tsv"
NOW = datetime.datetime.now().strftime("%Y-%m-%d %H:%M:%S")
BASELINE = ("vfinal3_revision1 (vfinal3 + 6 approved replacements + internal "
            "BsaI Phase A hard filter; based on 4a53f31)")
REFERENCE = "MSU release 7 on IRGSP-1.0 (Nipponbare)"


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
    genome = load_genome(sorted({t.chrom for t in tx.values()}))
    brief, rapmap, rapann, pfam, interpro, go = load_annotations()
    cands, members, paralogs = load_all_candidates()
    formal = read_tsv(FORMAL / "guides_selected.tsv")
    r1_sel = read_tsv(R1 / "guides_selected.tsv")
    vf3_sel = read_tsv(VF3 / "guides_selected.tsv")
    status_gene = {r["locus"]: r for r in
                   read_tsv(R1A / "vfinal3_revision1_gene_status.tsv")}
    status_slot = {(r["locus"], r["guide_no"]): r for r in
                   read_tsv(R1A / "vfinal3_revision1_slot_status.tsv")}
    vf3_formal = read_tsv(BASE / "phaseA_vfinal3" / "formal_guides" /
                          "guides_selected.tsv")
    by_gene = defaultdict(list)
    for g in formal:
        by_gene[g["candidate"]].append(g)
    for k in by_gene:
        by_gene[k].sort(key=lambda r: int(r["guide_no"]))

    # ---- functional classification (formal genes) ----
    vf3_formal_by_locus = defaultdict(list)
    for r in vf3_formal:
        vf3_formal_by_locus[r["candidate"]].append(r)
    all_rows, inframe_rows, pfam_rows = [], [], []
    for locus in sorted(by_gene):
        gs = by_gene[locus]
        m = members.get(locus, {})
        fam = status_gene.get(locus, {}).get("family", "")
        iso = m.get("isoform_used") or gs[0].get("isoform", "")
        t = tx[iso]
        acc = m.get("pfam_domain") or FAMILY_DOMAIN.get(fam)
        ds = int(m.get("domain_start", 0) or 0)
        de = int(m.get("domain_end", 0) or 0)
        d = analyze_deletion(gs, t, pfam.get(iso, []), interpro.get(iso, []))
        rapids = sorted(rapmap.get(locus, []))
        rapdesc = clean(rapann[rapids[0]].get("Description", ""), 220) \
            if rapids and rapids[0] in rapann else "NA"
        same_as_vf3 = (sorted(x["protospacer"] for x in gs)
                       == sorted(x["protospacer"] for x in
                                 vf3_formal_by_locus.get(locus, [])))
        if same_as_vf3 and locus in ASSESSMENT:
            ev, impact, verify = ASSESSMENT[locus]
            review_basis = "沿用既有校正审阅（revision1 选点与 vfinal3 正式集一致）"
        else:
            pf_txt = pfam_ov_str(d["pfam_ov"]) if d["pfam_ov"] else "未覆盖 Pfam 域"
            ip_txt = ipr_ov_str(d["ip_ov"]) if d["ip_ov"] else "无 InterPro 重叠"
            if d["pfam_ov"] or d["ip_ov"]:
                ev = "基于序列/结构域推断（revision1 重新计算，非实验验证）"
            elif d["cds_frame_preserved"] == "no":
                ev = "基于序列推断（移码，未覆盖注释结构域；功能后果不确定）"
            else:
                ev = "当前证据不足（框内删除且未覆盖注释结构域）"
            impact = (
                f"基因组删除 {d['genomic_len']} bp（mod3={d['genomic_mod3']}），"
                f"外显子 {','.join(str(x) for x in d['exons']) or 'none'}"
                f"{'（跨内含子）' if d['spans_intron'] == 'yes' else ''}；"
                f"CDS 实际删除 {d['cds_deleted_bp']} bp（mod3={d['cds_mod3']}，"
                f"{'框内' if d['cds_frame_preserved'] == 'yes' else '移码'}），"
                f"aa{d['aa_min']}–{d['aa_max']}；Pfam: {pf_txt}；InterPro: {ip_txt}。"
                "框内删除不等同功能保留，结构域重叠不等同实验失活，需人工复核。")
            verify = "T0 扩增子测序确认实际修复；蛋白/表型验证；结合结构域边界与文献复核。"
            review_basis = ("revision1 重新计算（选点相对 vfinal3 正式集变化："
                            "已批准替换）")
        st_map = status_slot.get((locus, "1"), {}), status_slot.get((locus, "2"), {})
        slot_statuses = ";".join(
            f"g{no}={s.get('slot_status', '')}" for no, s in zip(("1", "2"), st_map))
        row = {
            "baseline_version": BASELINE, "reference_genome": REFERENCE,
            "generated_at": NOW, "locus": locus,
            "symbol": status_gene.get(locus, {}).get("symbol", ""),
            "family": fam, "strand": t.strand, "isoform": iso,
            "protein_length_aa": t.spliced_len // 3,
            "guide1_no": gs[0]["guide_no"], "guide1_protospacer": gs[0]["protospacer"],
            "guide1_cut": gs[0]["cut_site"],
            "guide2_no": gs[1]["guide_no"], "guide2_protospacer": gs[1]["protospacer"],
            "guide2_cut": gs[1]["cut_site"],
            "genomic_deletion_len_bp": d["genomic_len"],
            "genomic_mod3": d["genomic_mod3"],
            "cds_deleted_bp": d["cds_deleted_bp"],
            "cds_mod3": d["cds_mod3"],
            "cds_frame_preserved": d["cds_frame_preserved"],
            "affected_protein_aa_range": f"{d['aa_min']}-{d['aa_max']}",
            "exons_affected": ",".join(str(x) for x in d["exons"]),
            "exons_fully_removed": ",".join(str(x) for x in d["exons_fully_removed"]) or "none",
            "spans_intron": d["spans_intron"],
            "pfam_domains_all": pfam_str(pfam.get(iso, [])),
            "pfam_overlap_bp_corrected": sum(x["bp"] for x in d["pfam_ov"]),
            "pfam_overlap_detail": pfam_ov_str(d["pfam_ov"]),
            "pfam_affected": "yes" if d["pfam_ov"] else "no",
            "interpro_overlapping": ipr_ov_str(d["ip_ov"]),
            "interpro_affected": "yes" if d["ip_ov"] else "no",
            "rap_id": rapids[0] if rapids else "NA",
            "rap_description": rapdesc,
            "msu_annotation": clean(brief.get(locus, {}).get("annotation", ""), 160),
            "evidence_level": ev, "possible_functional_impact": impact,
            "verification_needed": verify,
            "slot_statuses": slot_statuses,
            "review_basis": review_basis,
            "gene_status": status_gene.get(locus, {}).get("gene_status", ""),
        }
        all_rows.append(row)
        if d["genomic_mod3"] == 0:
            inframe_rows.append(row)
        if not d["pfam_ov"]:
            pfam_rows.append(row)
    write_tsv(OUT / "pair_deletion_cds_review_vfinal3_revision1.tsv",
              list(all_rows[0].keys()), all_rows)
    write_tsv(OUT / "inframe_deletion_review.tsv",
              list(inframe_rows[0].keys()) if inframe_rows else list(all_rows[0].keys()),
              inframe_rows)
    write_tsv(OUT / "pfam_uncovered_review.tsv",
              list(pfam_rows[0].keys()) if pfam_rows else list(all_rows[0].keys()),
              pfam_rows)

    # ---- recipient validation targets ----
    guide_targets = []
    for g in formal:
        gs, ge = int(g["guide_start"]), int(g["guide_end"])
        chrom = g["chrom"]
        ref23 = genome[chrom][gs - 1:ge + 3] if g["strand"] == "+" \
            else genome[chrom][gs - 4:ge]
        guide_targets.append({
            "baseline_version": BASELINE, "reference_genome": REFERENCE,
            "generated_at": NOW, "candidate": g["candidate"],
            "guide_no": g["guide_no"], "design_status": g.get("design_status", ""),
            "chrom": chrom, "guide_start": gs, "guide_end": ge,
            "strand": g["strand"], "cut_site": g["cut_site"],
            "protospacer": g["protospacer"], "pam": g["pam"],
            "guide_strand_23nt": g["protospacer"] + g["pam"],
            "ref_plus_strand_target_23nt": ref23,
            "checks": "SNP/InDel in protospacer(1-20), PAM(1-3), seed(8-20), "
                      "cut site; classify match/mismatch/PAM loss",
            "recipient_validation_status": "recipient_validation_pending",
        })
    write_tsv(OUT / "recipient_validation_targets.tsv",
              list(guide_targets[0].keys()), guide_targets)

    amp = read_tsv(PHASEB / "amplicon_primers.tsv")
    primer_targets = []
    sq_done = set()
    for r in amp:
        chrom = r["chrom"]
        for role, name, seq, pos in (
                ("fwd", r["fwd_name"], r["fwd_seq"], int(r["fwd_pos"])),
                ("rev", r["rev_name"], r["rev_seq"], int(r["rev_pos"]))):
            gplus = genome[chrom][pos - 1:pos - 1 + len(seq)]
            primer_targets.append({
                "baseline_version": BASELINE, "reference_genome": REFERENCE,
                "generated_at": NOW, "source": "phaseB_vfinal3_revision1",
                "candidate": r["candidate"], "guide_no": r["guide_no"],
                "pair_no": r["pair_no"], "primer_role": role,
                "primer_name": name, "primer_seq": seq, "chrom": chrom,
                "genome_pos": pos, "genome_plus_binding_seq": gplus,
                "checks": "SNP/InDel in primer binding site, especially 3' 1-5 nt",
            })
        sq_key = (r["candidate"], r["guide_no"])
        if sq_key not in sq_done:
            sq_done.add(sq_key)
            sseq = r["seq_primer_seq"]
            spos = int(r["seq_primer_pos"])
            gplus = genome[chrom][spos - 1:spos - 1 + len(sseq)]
            primer_targets.append({
                "baseline_version": BASELINE, "reference_genome": REFERENCE,
                "generated_at": NOW, "source": "phaseB_vfinal3_revision1",
                "candidate": r["candidate"], "guide_no": r["guide_no"],
                "pair_no": "shared",
                "primer_role": "SQ(" + r["seq_primer_dir"] + ")",
                "primer_name": r["seq_primer_name"], "primer_seq": sseq,
                "chrom": chrom, "genome_pos": spos,
                "genome_plus_binding_seq": gplus,
                "checks": "SNP/InDel in SQ binding site, especially 3' 1-5 nt",
            })
    write_tsv(OUT / "recipient_primer_binding_targets.tsv",
              list(primer_targets[0].keys()), primer_targets)

    interval_rows = []
    for locus in sorted(by_gene):
        gs = by_gene[locus]
        c1, c2 = int(gs[0]["cut_site"]), int(gs[1]["cut_site"])
        lo, hi = min(c1, c2), max(c1, c2)
        seq = genome[gs[0]["chrom"]][lo:hi]
        t = tx[members.get(locus, {}).get("isoform_used", "")]
        interval_rows.append({
            "baseline_version": BASELINE, "reference_genome": REFERENCE,
            "generated_at": NOW, "candidate": locus,
            "symbol": status_gene.get(locus, {}).get("symbol", ""),
            "chrom": gs[0]["chrom"], "strand": t.strand,
            "cut1": c1, "cut2": c2,
            "interval_start_after_cut1": lo + 1,
            "interval_end_at_cut2": hi,
            "interval_len_bp": hi - lo,
            "interval_sequence_plus_strand": seq,
            "checks": "compare recipient vs reference interval sequence; "
                      "recompute deletion length and CDS frame in recipient",
            "recipient_validation_status": "recipient_validation_pending",
        })
    write_tsv(OUT / "recipient_dual_guide_intervals.tsv",
              list(interval_rows[0].keys()), interval_rows)

    checklist = f"""实验材料（转化受体）适配检查清单 — vfinal3_revision1
==========================================================
基准版本: {BASELINE}
Phase B: results/09_crispr/phaseB_vfinal3_revision1 (从 revision1 Phase A 全新生成)
参考基因组: {REFERENCE}
生成时间: {NOW}
当前状态: 未提供实验材料（受体品种）序列；全部检查项为 recipient_validation_pending，
不得将 Nipponbare 参考基因组与实验受体默认视为一致。

一、所需输入数据
1. 受体基因组组装 FASTA（或覆盖目标位点/引物区的靶向序列）。
2. 原始 reads（WGS >=20x 或目标区域扩增子 >=100x）、平台/样本/品种信息。
3. VCF（SNP/InDel；含 FILTER/PASS 与基因型）；建议提供 BAM/CRAM 复核。
4. 多份材料/单株时提供样本清单。

二、检查项
1. {len(guide_targets)} 条正式 guide 靶位点 SNP/InDel（protospacer 20 nt + PAM 3 nt，
   含上下游 200 bp 窗口）；重点种子区 8-20 与近 PAM 区。
2. PAM 完整性（NGG；PAM 内 SNP/InDel 及新 PAM）。
3. {len(primer_targets) - len(sq_done)} 条扩增子引物结合区（{len(amp)} 对 fwd/rev）
   与 {len(sq_done)} 条 SQ 引物结合区 SNP/InDel；重点 3' 端 1-5 nt。
4. 电子 PCR：{len(amp)} 对引物的产物长度、序列、guide 切点包含情况；与参考比较。
5. {len(interval_rows)} 个双 guide 删除区间序列差异；按材料序列重新计算删除长度
   与 CDS 阅读框（见 pair_deletion_cds_review_vfinal3_revision1.tsv）。
6. 汇总影响 guide 结合/引物扩增的变异；不得自动修改 guide/引物/载体。

三、配套结构化目标表
- recipient_validation_targets.tsv ({len(guide_targets)} 行)
- recipient_primer_binding_targets.tsv ({len(primer_targets)} 行)
- recipient_dual_guide_intervals.tsv ({len(interval_rows)} 行)
- 所有结果保留参考版本、材料版本/样本 ID、软件参数与判定结论。
"""
    (OUT / "recipient_genotype_validation_checklist.txt").write_text(
        checklist, encoding="utf-8")

    # ---- comparison revision1 vs vfinal3 ----
    def metrics(rows):
        ds = [float(r["deepspcas9"]) for r in rows if r.get("deepspcas9") not in ("", None)]
        off = [float(r["off_max_cfd"]) for r in rows if r.get("off_max_cfd") not in ("", None)]
        cov = [float(r["coverage"]) for r in rows if r.get("coverage") not in ("", None)]
        return {
            "n": len(rows),
            "deep_mean": round(sum(ds) / len(ds), 2) if ds else None,
            "deep_min": round(min(ds), 2) if ds else None,
            "off_mean": round(sum(off) / len(off), 4) if off else None,
            "off_max": round(max(off), 4) if off else None,
            "full_cov": sum(1 for x in cov if abs(x - 1.0) < 1e-9),
            "bulge_pass": sum(1 for r in rows if r.get("bulge_gate") == "pass"),
        }

    vf3_formal_metrics = metrics(vf3_formal)
    r1_formal_metrics = metrics(formal)
    changes = read_tsv(R1A / "vfinal3_revision1_vs_vfinal3_changes.tsv")
    changed_slots = [r for r in changes if r["changed"] == "yes"]
    # pair deletion changes for common formal genes
    vf3_formal_by_locus2 = defaultdict(list)
    for r in vf3_formal:
        vf3_formal_by_locus2[r["candidate"]].append(r)
    del_changes = []
    for locus in sorted(by_gene):
        gs3 = vf3_formal_by_locus2.get(locus, [])
        gs1 = by_gene[locus]
        if len(gs3) != 2:
            continue
        m = members.get(locus, {})
        iso = m.get("isoform_used") or gs1[0].get("isoform", "")
        t = tx[iso]
        d3 = analyze_deletion(sorted(gs3, key=lambda x: int(x["guide_no"])), t,
                              pfam.get(iso, []), interpro.get(iso, []))
        d1 = analyze_deletion(gs1, t, pfam.get(iso, []), interpro.get(iso, []))
        changed = (d3["genomic_len"] != d1["genomic_len"]
                   or d3["cds_deleted_bp"] != d1["cds_deleted_bp"]
                   or d3["cds_mod3"] != d1["cds_mod3"])
        if changed:
            del_changes.append({
                "locus": locus, "symbol": status_gene.get(locus, {}).get("symbol", ""),
                "vfinal3_genomic_len": d3["genomic_len"],
                "revision1_genomic_len": d1["genomic_len"],
                "vfinal3_cds_deleted_bp": d3["cds_deleted_bp"],
                "revision1_cds_deleted_bp": d1["cds_deleted_bp"],
                "vfinal3_cds_mod3": d3["cds_mod3"],
                "revision1_cds_mod3": d1["cds_mod3"],
                "vfinal3_pfam_overlap_bp": sum(x["bp"] for x in d3["pfam_ov"]),
                "revision1_pfam_overlap_bp": sum(x["bp"] for x in d1["pfam_ov"]),
            })
    if del_changes:
        write_tsv(OUT / "vfinal3_revision1_vs_vfinal3_deletion_changes.tsv",
                  list(del_changes[0].keys()), del_changes)

    # audit summary counts
    def audit_counts(p):
        if not p.exists():
            return {}
        rows = read_tsv(p)
        return dict(Counter(r["status"] for r in rows))
    aud3 = audit_counts(BASE / "phaseB_vfinal3_audit" / "audit_summary.tsv")
    aud1 = audit_counts(AUDIT / "audit_summary.tsv")
    pb3 = {"build_plan": len(read_tsv(BASE / "phaseB_vfinal3" / "build_plan.tsv")),
           "primers_order": len(read_tsv(BASE / "phaseB_vfinal3" / "primers_order.tsv")),
           "amplicon_primers": len(read_tsv(BASE / "phaseB_vfinal3" / "amplicon_primers.tsv"))}
    pb1 = {"build_plan": len(read_tsv(PHASEB / "build_plan.tsv")),
           "primers_order": len(read_tsv(PHASEB / "primers_order.tsv")),
           "amplicon_primers": len(amp)}

    lines = []
    lines.append("vfinal3_revision1 与 vfinal3 差异总结")
    lines.append("=" * 72)
    lines.append(f"基准: {BASELINE}")
    lines.append(f"参考基因组: {REFERENCE}")
    lines.append(f"生成时间: {NOW}")
    lines.append("")
    lines.append("一、版本与状态")
    lines.append("-" * 72)
    gc = Counter(r["gene_status"] for r in status_gene.values())
    sc = Counter(r["slot_status"] for r in status_slot.values())
    lines.append(f"  47 基因状态: {dict(gc)}")
    lines.append(f"  94 槽位状态: {dict(sc)}")
    lines.append(f"  Phase B 正式纳入基因: {len(by_gene)}; guide: {len(formal)}")
    lines.append(f"  所有基因/槽位 recipient_validation_status = recipient_validation_pending")
    lines.append("")
    lines.append("二、槽位 guide 变化（vfinal3 正式 82 + 暂缓槽位 -> revision1）")
    lines.append("-" * 72)
    lines.append(f"  guide 序列变化槽位: {len(changed_slots)} / 94")
    for r in changed_slots:
        lines.append(f"    {r['locus']} g{r['guide_no']}: {r['vfinal3_protospacer']} -> "
                     f"{r['new_protospacer']} ({r['change_reason']}; "
                     f"{r['vfinal3_slot_status']} -> {r['revision1_slot_status']})")
    lines.append(f"  revision1 正式 Phase B 纳入: {len(formal)} 槽位（vfinal3: 82）")
    lines.append("")
    lines.append("三、活性、脱靶、覆盖对比")
    lines.append("-" * 72)
    lines.append(f"  vfinal3 formal (82): {vf3_formal_metrics}")
    lines.append(f"  revision1 formal ({len(formal)}): {r1_formal_metrics}")
    lines.append("")
    lines.append("四、双 guide 删除区间变化（共同正式基因）")
    lines.append("-" * 72)
    lines.append(f"  删除区间/长度/CDS 后果变化的共同基因数: {len(del_changes)}")
    for x in del_changes:
        lines.append(f"    {x['locus']} {x['symbol']}: genomic {x['vfinal3_genomic_len']}->{x['revision1_genomic_len']}bp; "
                     f"CDS {x['vfinal3_cds_deleted_bp']}->{x['revision1_cds_deleted_bp']}bp; "
                     f"mod3 {x['vfinal3_cds_mod3']}->{x['revision1_cds_mod3']}")
    lines.append("")
    lines.append("五、Phase B 引物/扩增子文件对比")
    lines.append("-" * 72)
    lines.append(f"  vfinal3: {pb3}")
    lines.append(f"  revision1: {pb1}")
    lines.append("")
    lines.append("六、功能域覆盖与功能分类")
    lines.append("-" * 72)
    lines.append(f"  revision1 formal 中 CDS 框内(mod3=0)基因: {sum(1 for r in all_rows if r['cds_frame_preserved']=='yes')} / {len(all_rows)}")
    lines.append(f"  revision1 formal 中 CDS 移码(mod3!=0)基因: {sum(1 for r in all_rows if r['cds_frame_preserved']=='no')} / {len(all_rows)}")
    lines.append(f"  基因组层面 mod3==0 的框内删除候选（inframe_deletion_review.tsv）: {len(inframe_rows)} / {len(all_rows)}")
    lines.append(f"  revision1 formal 中无 Pfam 重叠基因: {len(pfam_rows)}（{'; '.join(r['locus'] for r in pfam_rows)}）")
    lines.append(f"  上述无 Pfam 基因中有非 Pfam InterPro 域重叠: {sum(1 for r in pfam_rows if r['interpro_affected']=='yes')} / {len(pfam_rows)}")
    lines.append(f"  revision1 formal 中任意 InterPro 条目重叠(含 Pfam 对应 IPR): {sum(1 for r in all_rows if r['interpro_affected']=='yes')} / {len(all_rows)}")
    lines.append("  说明: 功能后果为注释/序列推断，不是实验验证；框内删除不等同功能保留，结构域重叠不等同实验失活。")
    lines.append("")
    lines.append("七、审计结果")
    lines.append("-" * 72)
    lines.append(f"  vfinal3 Phase B audit: {aud3}")
    lines.append(f"  revision1 Phase B audit: {aud1}")
    lines.append("")
    lines.append("八、人工暂缓继承与待确认事项")
    lines.append("-" * 72)
    lines.append("  - LOC_Os03g20310 g2 review_required（不批准替换；49bp 间距硬约束不放宽）。")
    lines.append("  - LOC_Os11g02480 review_required（AACAGCAGCTCAAAGATCGT 不接受；旁系风险）。")
    lines.append("  - LOC_Os02g45054 no_valid_design（0.7 硬阈值不降低）。")
    lines.append("  - 02g03960 g2 / 11g02520 g2 / 12g02440 g2 conditional（辅助删除设计）。")
    lines.append("  - 载体协议确认（U6 启动子组合 / SP 引物）: protocol_confirmation_pending。")
    lines.append("  - 受体材料基因组验证: recipient_validation_pending。")
    (OUT / "VFINAL3_REVISION1_SUMMARY.txt").write_text("\n".join(lines) + "\n",
                                                       encoding="utf-8")

    readme = f"""vfinal3_revision1 Phase B 审阅与受体材料验证目录
========================================================
基准版本: {BASELINE}
参考基因组: {REFERENCE}
生成时间: {NOW}
生成脚本: modules/crispr/vfinal3r1_review.py

文件清单:
- inframe_deletion_review.tsv / pfam_uncovered_review.tsv /
  pair_deletion_cds_review_vfinal3_revision1.tsv: 正式基因功能分类
- recipient_genotype_validation_checklist.txt /
  recipient_validation_targets.tsv / recipient_primer_binding_targets.tsv /
  recipient_dual_guide_intervals.tsv: 受体验证目标（全部 pending）
- vfinal3_revision1_vs_vfinal3_deletion_changes.tsv /
  VFINAL3_REVISION1_SUMMARY.txt: 与 vfinal3 差异总结
- README.txt: 本文件

边界: 所有功能判断为注释/序列推断，不是实验验证；受体材料序列未提供，
recipient_validation_status=recipient_validation_pending；revision1 等待人工最终验收。
"""
    (OUT / "README.txt").write_text(readme, encoding="utf-8")
    print(f"[vfinal3r1_review] outputs -> {OUT}")
    print(f"[vfinal3r1_review] formal_genes={len(all_rows)} inframe={len(inframe_rows)} "
          f"pfam_uncovered={len(pfam_rows)} amp={len(amp)} "
          f"changed_slots={len(changed_slots)} del_changes={len(del_changes)}")


if __name__ == "__main__":
    main()
