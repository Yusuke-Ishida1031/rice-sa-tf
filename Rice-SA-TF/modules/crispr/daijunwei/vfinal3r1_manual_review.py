# -*- coding: utf-8 -*-
"""Manual final-review pack for vfinal3_revision1.

Outputs under results/09_crispr/phaseA_vfinal3_revision1/manual_review/:
  manual_review_summary.txt            human-readable terminal review pack
  manual_review_pending_slots.tsv      slots still needing human confirmation
  protocol_confirmation_pending.tsv    vector-protocol items pending lab confirm
  recipient_validation_pending.tsv     recipient-material validation checklist
                                       (pointer to the structured target tables)

All previous manual decisions are inherited unchanged; the 6 approved
replacements are recorded as applied-and-verified (with pointers to the
replacement verification table).
"""
import csv
import datetime
import sys
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
CRISPR_DIR = ROOT / "modules" / "crispr"
if str(CRISPR_DIR) not in sys.path:
    sys.path.insert(0, str(CRISPR_DIR))

from functional_review import read_tsv, write_tsv  # noqa: E402

BASE = ROOT / "results" / "09_crispr"
R1A = BASE / "phaseA_vfinal3_revision1"
OUT = R1A / "manual_review"
NOW = datetime.datetime.now().strftime("%Y-%m-%d %H:%M:%S")
BASELINE = ("vfinal3_revision1 (vfinal3 + 6 approved replacements + internal "
            "BsaI Phase A hard filter; based on 4a53f31)")
REFERENCE = "MSU release 7 on IRGSP-1.0 (Nipponbare)"

APPROVED_REPLACEMENTS = {
    ("LOC_Os09g25070", "2"): "CCATTGGTACCCATCCTTCA",
    ("LOC_Os01g53040", "2"): "TCAAAGGCTCACCCTTTCCA",
    ("LOC_Os03g08460", "1"): "TGAGCCTCGCGCCCTTGCCG",
    ("LOC_Os09g24820", "2"): "TGGTGCCGCGACATCGGCGT",
    ("LOC_Os07g40570", "2"): "CTGGATAGACCTACTGATGA",
    ("LOC_Os08g43090", "2"): "TGTCAACTGTGCTGAGAGTG",
}


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    slots = read_tsv(R1A / "vfinal3_revision1_slot_status.tsv")
    genes = read_tsv(R1A / "vfinal3_revision1_gene_status.tsv")
    ver = read_tsv(R1A / "vfinal3_revision1_replacement_verification.tsv")
    audit = read_tsv(R1A / "phaseA_vfinal3_revision1_audit_summary.tsv")
    recon_checks = read_tsv(R1A / "vfinal3_revision1_inclusion_reconciliation_checks.tsv") \
        if (R1A / "vfinal3_revision1_inclusion_reconciliation_checks.tsv").exists() else []
    pb_audit = read_tsv(BASE / "phaseB_vfinal3_revision1_audit" / "audit_summary.tsv") \
        if (BASE / "phaseB_vfinal3_revision1_audit" / "audit_summary.tsv").exists() else []
    vec = read_tsv(R1A / "vector_protocol_compatibility_checks.tsv") \
        if (R1A / "vector_protocol_compatibility_checks.tsv").exists() else []

    sc = Counter(r["slot_status"] for r in slots)
    gc = Counter(r["gene_status"] for r in genes)
    n_formal_genes = sum(1 for g in genes if g["phaseB_included"] == "yes")
    n_formal_guides = n_formal_genes * 2

    # pending slot table (every slot not approved)
    pend_rows = []
    for r in slots:
        if r["slot_status"] == "approved":
            continue
        pend_rows.append({
            "baseline_version": BASELINE, "reference_genome": REFERENCE,
            "generated_at": NOW,
            "locus": r["locus"], "symbol": r["symbol"], "guide_no": r["guide_no"],
            "slot_status": r["slot_status"],
            "gene_status": genes[[g["locus"] for g in genes].index(r["locus"])]["gene_status"],
            "formal_included": genes[[g["locus"] for g in genes].index(r["locus"])]["phaseB_included"],
            "protospacer": r["protospacer"],
            "domain_edge_status": r["domain_edge_status"],
            "status_reason": r["status_reason"],
            "inherited_from": ("vfinal3 manual review (2026-12); rerun does not "
                               "change manual decisions"),
            "action_needed": (
                "人工最终确认后方可改变状态；revision1 不自动批准" if
                r["slot_status"] in ("review_required", "no_valid_design")
                else "conditional 状态已纳入 Phase B；功能/表型验证仍需实验确认"),
        })
    write_tsv(OUT / "manual_review_pending_slots.tsv",
              list(pend_rows[0].keys()), pend_rows)

    # protocol confirmation pending items
    proto_rows = [
        {"item_id": "u6_promoter_combination",
         "item": "OsU6a(盒1)+OsU6c(盒2) 启动子组合 vs 说明书 2 靶点推荐 U3—U6a",
         "current_status": "protocol_confirmation_pending",
         "detail": "两盒均为 pYL U3/U6 启动子组且互不相同；管线沿用 Zeng2018/"
                   "CRISPR-GE 约定。需实验室确认实际在库 pYLgRNA-U# 质粒组合。",
         "needed_action": "确认实际质粒版本后批准/调整启动子组合"},
        {"item_id": "plasmid_version",
         "item": "pYLCRISPR/Cas9-MH/B 实际质粒版本与说明书一致性",
         "current_status": "protocol_confirmation_pending",
         "detail": "设计基于公开常数与说明书文字；未获得实际质粒序列。",
         "needed_action": "以实际质粒测序/酶切图核对黏端、启动子、SP 引物结合位置"},
        {"item_id": "sp_primers_equivalence",
         "item": "SP-L1/L2/R + Cas9-f/r（Zeng2018）与说明书 SP1/SP2 的序列/方向/结合位置等价性",
         "current_status": "protocol_confirmation_pending",
         "detail": "逐条对照见 vector_protocol_compatibility/SP_primer_protocol_comparison.tsv；"
                   "两者未被宣称等价；说明书未公开序列未复制进仓库。",
         "needed_action": "实验室按实际试剂盒核对，必要时补充合成 SP1/SP2 等效引物"},
        {"item_id": "u6c_last_sequencing",
         "item": "U6c 位于末位时的测序引物方案（说明书提示用 SP2 方向）",
         "current_status": "protocol_confirmation_pending",
         "detail": "所有 revision1 构建的盒2 均为 OsU6c（末位）；管线 colony_pcr_note "
                   "用 SP-R + 盒2 反向引物。",
         "needed_action": "确认 SP-R/SP2 在实际载体上的结合位置与读序方向"},
        {"item_id": "colony_pcr_scheme",
         "item": "菌落 PCR 引物配对方案（SP-R + 各盒反向引物 vs SP1+第一盒反向/SP2+末盒正向）",
         "current_status": "protocol_confirmation_pending",
         "detail": "管线方案与说明书方案不同；未自动改动任何引物。",
         "needed_action": "实验室确认后可按说明书调整（需新订单文件，本版不自动改）"},
        {"item_id": "diagnostic_digest",
         "item": "诊断酶切方案（Zeng2018 SpeI/MluI 连接子 vs 说明书 AscI 释放）",
         "current_status": "protocol_confirmation_pending",
         "detail": "digest_note 已逐条核对与序列一致；两方案不冲突。",
         "needed_action": "按实验室现有载体说明选择酶切方案"},
        {"item_id": "bsai_activity",
         "item": "说明书提示 BsaI 易失活，使用前需先检测酶活性",
         "current_status": "protocol_confirmation_pending",
         "detail": "revision1 已排除全部表达盒内部 BsaI 位点；Golden Gate 依赖载体自身"
                   "BsaI 位点活性。",
         "needed_action": "实验前按说明书检测 BsaI 活性"},
    ]
    write_tsv(OUT / "protocol_confirmation_pending.tsv",
              ["item_id", "item", "current_status", "detail",
               "needed_action"], proto_rows)

    # recipient validation pending
    rec_rows = [{
        "item_id": "recipient_genome_validation",
        "scope": "all 47 target genes / all formal guides / all primers",
        "current_status": "recipient_validation_pending",
        "detail": "受体材料（转化受体品种）基因组序列未提供；参考基因组为 "
                  "IRGSP-1.0 (Nipponbare)，不得默认与受体一致。",
        "structured_targets": "phaseB_vfinal3_revision1_review/recipient_*.tsv "
                              "（靶位点/引物结合区/双 guide 删除区间）",
        "needed_action": "提供受体序列后逐位点判型；不影响本设计文件的生成",
    }]
    write_tsv(OUT / "recipient_validation_pending.tsv",
              ["item_id", "scope", "current_status", "detail",
               "structured_targets", "needed_action"], rec_rows)

    ver_pass = sum(1 for r in ver if r["verification_status"] == "pass")
    recon_pass = sum(1 for c in recon_checks if c["status"] == "PASS")
    recon_fail = sum(1 for c in recon_checks if c["status"] == "FAIL")
    pb_fail = sum(1 for r in pb_audit if r["status"] == "FAIL")
    vec_fail = sum(1 for c in vec if c["status"] == "FAIL")
    audit_fail = sum(1 for r in audit
                     if r["check"] == "failures" and r["value"] != "0")

    lines = []
    lines.append("vfinal3_revision1 人工终审决策包（manual review summary）")
    lines.append("=" * 72)
    lines.append(f"基准: {BASELINE}")
    lines.append(f"参考基因组: {REFERENCE}")
    lines.append(f"生成时间: {NOW}")
    lines.append("")
    lines.append("一、版本状态总览")
    lines.append("-" * 72)
    lines.append(f"  47 基因 / 94 槽位；槽位状态: {dict(sc)}")
    lines.append(f"  基因状态: {dict(gc)}")
    lines.append(f"  正式纳入 Phase B: {n_formal_genes} 基因 / {n_formal_guides} guide")
    lines.append(f"  6 条已批准替换验证: {ver_pass}/6 pass"
                 f"（明细: vfinal3_revision1_replacement_verification.tsv）")
    lines.append(f"  纳入对账: {recon_pass} PASS / {recon_fail} FAIL")
    lines.append(f"  Phase B 审计 FAIL 项: {pb_fail}; 载体审计 FAIL 项: {vec_fail}; "
                 f"Phase A 审计失败项: {audit_fail}")
    lines.append("")
    lines.append("二、已应用的人工决策（本轮已执行，留档）")
    lines.append("-" * 72)
    lines.append("  1) 6 条 guide 替换（2026-12 人工批准）已作为 Phase A pin 约束应用，")
    lines.append("     并在 revision1 全量重跑中通过全部硬性检查后正式纳入:")
    for (locus, gno), ps in sorted(APPROVED_REPLACEMENTS.items()):
        v = next((r for r in ver if r["locus"] == locus
                  and r["slot_guide_no"] == gno), {})
        lines.append(f"      {locus} g{gno} -> {ps} "
                     f"(pair CDS {v.get('pair_cds_deleted_bp', '')} bp / "
                     f"mod3={v.get('pair_cds_mod3', '')}; "
                     f"verification={v.get('verification_status', '')})")
    lines.append("  2) 内部 BsaI 位点硬过滤已升级为 Phase A 硬约束（P0）:")
    lines.append("     - GGTCTC（正向）与 GAGACC（反向互补）两方向均检查；")
    lines.append("     - 检查完整 protospacer、19/20nt 表达 spacer、4 种启动子的")
    lines.append("       promoter|spacer 跨边界序列与最终表达盒；")
    lines.append("     - vfinal3 全部 7936 候选独立重扫: 39 条命中 / 14 基因")
    lines.append("       （protospacer 层 36 条 / 13 基因，与此前人工审查统计一致；")
    lines.append("       另发现 3 条仅在 OsU6c 启动子边界成位点的候选——仅查 protospacer 会漏检）;")
    lines.append("     - revision1 正式 guide / Phase B 表达盒 0 内部 BsaI 位点。")
    lines.append("  3) 全部人工暂缓决策原样继承，未因重跑而改变:")
    lines.append("     - LOC_Os03g20310 g2 review_required（不批准替换；49bp 不算 50bp；")
    lines.append("       不接受 DeepSpCas9 约 6.1 的极低活性替代）")
    lines.append("     - LOC_Os11g02480 review_required（不接受 AACAGCAGCTCAAAGATCGT；")
    lines.append("       旁系 LOC_Os12g02420 共切风险）")
    lines.append("     - LOC_Os02g45054 no_valid_design（off_max_cfd_screen 0.7 硬阈值不降低）")
    lines.append("     - 02g03960 g2 / 11g02520 g2 / 12g02440 g2 conditional（辅助删除设计）")
    lines.append("")
    lines.append("三、仍需人工确认的槽位（明细: manual_review_pending_slots.tsv）")
    lines.append("-" * 72)
    for r in pend_rows:
        lines.append(f"  {r['locus']} g{r['guide_no']}: {r['slot_status']}"
                     f"（gene={r['gene_status']}, included={r['formal_included']}）")
    lines.append("")
    lines.append("四、载体协议兼容性待确认清单（明细: protocol_confirmation_pending.tsv）")
    lines.append("-" * 72)
    for r in proto_rows:
        lines.append(f"  {r['item_id']}: {r['item']} -> {r['needed_action']}")
    lines.append("")
    lines.append("五、受体材料验证待完成清单（明细: recipient_validation_pending.tsv）")
    lines.append("-" * 72)
    lines.append("  recipient_validation_pending: 47 基因全部待真实受体材料验证；")
    lines.append("  靶位点/引物结合区/删除区间结构化目标表已生成，待受体序列到位后判型。")
    lines.append("")
    lines.append("六、终审注意事项")
    lines.append("-" * 72)
    lines.append("  - revision1 不是自动冻结版本；需人工最终验收后才可冻结。")
    lines.append("  - Bulge 闸门参数 0.9/0.5/0.8 为当前工程配置，不是已验证的生物学安全阈值。")
    lines.append("  - 功能/表型推断均为注释与序列层面推断，未经实验验证。")
    lines.append("  - 本轮未订购引物、未启动实验、未 commit/push。")
    lines.append("  - 用户提供的 pYLCRISPR/Cas9-MH/B 未公开说明书仅本地只读审阅；")
    lines.append("    其未公开序列未复制进仓库或任何交付报告。")
    (OUT / "manual_review_summary.txt").write_text("\n".join(lines) + "\n",
                                                   encoding="utf-8")
    print(f"[manual_review-r1] pending_slots={len(pend_rows)} "
          f"protocol_items={len(proto_rows)} ver_pass={ver_pass}/6")


if __name__ == "__main__":
    main()
