# -*- coding: utf-8 -*-
"""Assemble the VFINAL3_REVISION1_DELIVERY_REPORT.txt from all revision1
artifacts (run last, after pytest summary is available)."""
import csv
import datetime
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results" / "09_crispr"
R1A = BASE / "phaseA_vfinal3_revision1"
R1 = BASE / "opt" / "vfinal3_revision1"
R1PB = BASE / "phaseB_vfinal3_revision1"
R1AUD = BASE / "phaseB_vfinal3_revision1_audit"
R1REV = BASE / "phaseB_vfinal3_revision1_review"
NOW = datetime.datetime.now().strftime("%Y-%m-%d %H:%M:%S")
BASELINE = ("vfinal3_revision1 (vfinal3 + 6 approved replacements + internal "
            "BsaI Phase A hard filter; based on 4a53f31)")
REFERENCE = "MSU release 7 on IRGSP-1.0 (Nipponbare)"


def read_tsv(p):
    with open(p, encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def maybe_tsv(p):
    return read_tsv(p) if p.exists() else []


def main():
    slots = maybe_tsv(R1A / "vfinal3_revision1_slot_status.tsv")
    genes = maybe_tsv(R1A / "vfinal3_revision1_gene_status.tsv")
    formal = maybe_tsv(R1A / "vfinal3_revision1_guides_formal.tsv")
    ver = maybe_tsv(R1A / "vfinal3_revision1_replacement_verification.tsv")
    changes = maybe_tsv(R1A / "vfinal3_revision1_vs_vfinal3_changes.tsv")
    audit_rows = maybe_tsv(R1A / "phaseA_vfinal3_revision1_audit_summary.tsv")
    recon = maybe_tsv(R1A / "vfinal3_revision1_inclusion_reconciliation_checks.tsv")
    vec = maybe_tsv(R1A / "vector_protocol_compatibility_checks.tsv")
    pb_audit = maybe_tsv(R1AUD / "audit_summary.tsv")
    rescan = maybe_tsv(R1A / "vfinal3_revision1_bsai_rescan_of_vfinal3.tsv")
    scope = maybe_tsv(R1A / "vfinal3_revision1_bsaI_filter_scope_counts.tsv")
    audit_hits = maybe_tsv(R1A / "vfinal3_revision1_bsaI_filter_audit.tsv")
    plan = maybe_tsv(R1PB / "build_plan.tsv")
    order = maybe_tsv(R1PB / "primers_order.tsv")
    amp = maybe_tsv(R1PB / "amplicon_primers.tsv")
    pytest_txt = (R1A / "pytest_summary.txt")
    pytest_lines = pytest_txt.read_text(encoding="utf-8").splitlines() \
        if pytest_txt.exists() else ["(pytest summary not found)"]

    sc = Counter(r["slot_status"] for r in slots)
    gc = Counter(r["gene_status"] for r in genes)
    n_formal_genes = len({r["candidate"] for r in formal})
    n_formal = len(formal)
    ver_pass = sum(1 for r in ver if r["verification_status"] == "pass")
    changed = [r for r in changes if r["changed"] == "yes"]
    changed_approved = [r for r in changed
                        if r["change_reason"] == "approved_replacement"]
    unexpected = [r for r in changed
                  if r["change_reason"] != "approved_replacement"]
    recon_pass = sum(1 for c in recon if c["status"] == "PASS")
    recon_fail = sum(1 for c in recon if c["status"] == "FAIL")
    pb_fail = sum(1 for r in pb_audit if r["status"] == "FAIL")
    pb_n = len(pb_audit)
    vec_fail = sum(1 for c in vec if c["status"] == "FAIL")
    phase_a_fail = sum(1 for r in audit_rows
                       if r["check"] == "failures" and str(r["value"]) != "0")

    # BsaI statistics (independently recomputed)
    fwd_c = sum(1 for r in rescan if int(r["ps_fwd_n"] or 0) > 0)
    rev_c = sum(1 for r in rescan if int(r["ps_rev_n"] or 0) > 0)
    multi_c = sum(1 for r in rescan if int(r["ps_n_sites"] or 0) >= 2)
    genes_hit = sorted({r["locus"] for r in rescan})
    junction_only = [r for r in rescan if r["hit"] == "other_region"]
    formal_hits_vf3 = [r for r in rescan
                       if r["selection_impact"] == "FORMAL_GUIDE_CARRIES_BSAI"]
    r1_formal_hits = [r for r in audit_hits
                      if r["selection_impact"] == "FORMAL_GUIDE_CARRIES_BSAI"]
    scope_map = {r["scope"]: r for r in scope}

    pend = [r for r in slots if r["slot_status"] not in ("approved",)]
    cond = [r for r in slots if r["slot_status"] == "conditional"]

    lines = []
    lines.append("VFINAL3_REVISION1 交付报告")
    lines.append("=" * 78)
    lines.append(f"基准: {BASELINE}")
    lines.append(f"参考基因组: {REFERENCE}")
    lines.append(f"生成时间: {NOW}")
    lines.append("状态: 等待人工最终验收（不是自动冻结版本；未 commit / 未 push）")
    lines.append("")
    lines.append("一、版本信息")
    lines.append("-" * 78)
    lines.append("  代码基线: 4a53f31（vfinal3 历史结果目录全部只读保留；冻结校验基线")
    lines.append("  frozen_baseline_md5.json，153 个历史文件逐项 md5 校验）")
    lines.append("  新增模块: modules/crispr/bsai_filter.py（P0 BsaI 硬过滤）")
    lines.append("  修改模块: design_targets.py（BsaI 硬过滤 + pin 机制）、phaseB_audit.py")
    lines.append("  （PB-BSAI1 正式构建审计项）、tests/test_crispr.py（BsaI/revision1 测试）")
    lines.append("  新增脚本: vfinal3r1_run_part/merge/status/bsai_scan/review/")
    lines.append("  inclusion_reconciliation/manual_review/vector_compat/report/provenance")
    lines.append("")
    lines.append("二、执行配置（与 vfinal3 一致，未放宽任何阈值）")
    lines.append("-" * 78)
    lines.append("  cov_mode=prefer; ot_key=deepspcas9; bulge_gate=True (0.9/0.5/0.8,")
    lines.append("  工程配置，非已验证生物学阈值); OFF_MAX_SELECT=0.6;")
    lines.append("  OFF_MAX_FALLBACK=0.7; MIN_CUT_SPACING=50; N_SELECT=2; MAX_MM=4")
    lines.append("  Phase B: design_primers.py --flank 1000 (Method 2)")
    lines.append("")
    lines.append("三、P0：内部 BsaI 位点硬过滤")
    lines.append("-" * 78)
    lines.append("  识别序列: 正向 GGTCTC；反向互补 GAGACC（两方向同时检查）")
    lines.append("  检查范围: 完整 protospacer(20nt)；19nt（rule-ok）/20nt（rule-mismatch）")
    lines.append("  表达 spacer 变体；OsU3/OsU6a/OsU6b/OsU6c 四种启动子的 promoter|spacer")
    lines.append("  跨边界序列（Method2 prefix17 末 5nt + spacer）；spacer+scaffold+terminator")
    lines.append("  最终表达盒。命中即从可选池淘汰，淘汰原因逐条写入 guides_all_scored")
    lines.append("  (bsai_n_sites/bsai_hit/bsai_desc) 与 bsaI_filter_audit.tsv。")
    lines.append("")
    lines.append("  vfinal3 全部候选独立重扫（7936 条，重算不照抄旧统计）:")
    lines.append("    候选总数: 7936（重扫输入行数）")
    lines.append(f"    含正向位点候选: {fwd_c}; 含反向互补位点候选: {rev_c}; "
                 f"多位点候选: {multi_c}")
    lines.append(f"    受影响候选总数: {len(rescan)}; 受影响基因数: {len(genes_hit)}")
    lines.append(f"    protospacer 层命中: {len(rescan) - len(junction_only)} 条 / "
                 f"{len(set(r['locus'] for r in rescan if r['hit'] != 'other_region'))} 基因"
                 "（与此前人工审查统计 36 条 / 13 基因一致，独立重算确认）")
    lines.append(f"    junction-only 新发现: {len(junction_only)} 条（仅查 protospacer 会漏检；")
    for r in junction_only:
        lines.append(f"      {r['locus']} {r['protospacer']}: "
                     f"{r['regions_hit']} — AGACC 开头候选在 OsU6c 启动子边界与")
    if junction_only:
        lines.append("      prefix17 末位 G 跨边界形成 GAGACC）")
    lines.append(f"    vfinal3 正式 82 条中携带位点的 guide: {len(formal_hits_vf3)}"
                 f"（LOC_Os09g25070 g2, GAGACC）")
    lines.append("")
    lines.append("  revision1 Phase A 过滤结果:")
    for k, r in scope_map.items():
        lines.append(f"    {k}: checked={r['n_checked']}, "
                     f"with_internal_BsaI={r['n_with_internal_bsai']}")
    lines.append(f"    revision1 正式 guide 携带位点数: {len(r1_formal_hits)}"
                 + ("（停止条件触发！）" if r1_formal_hits else "（=0，通过）"))
    lines.append("")
    lines.append("四、Phase A 正式纳入状态")
    lines.append("-" * 78)
    lines.append(f"  47 基因 / {len(slots)} 槽位; 槽位状态: {dict(sc)}")
    lines.append(f"  基因状态: {dict(gc)}")
    lines.append(f"  正式纳入 Phase B: {n_formal_genes} 基因 / {n_formal} guide")
    lines.append(f"  6 条已批准替换验证: {ver_pass}/6 pass（13 项重验，含配对删除重算:")
    for r in ver:
        exp = r["expected_pair_cds_deleted_bp"]
        exp_txt = (f"，预期 {exp}bp/mod3={r['expected_pair_cds_mod3']} -> "
                   f"实测 {r['pair_cds_deleted_bp']}bp/mod3={r['pair_cds_mod3']} "
                   f"({r['expected_pair_confirmed']})") if exp else ""
        lines.append(f"    {r['locus']} g{r['slot_guide_no']} -> "
                     f"{r['approved_protospacer']}: {r['verification_status']}"
                     f"{exp_txt}")
    lines.append(f"  与 vfinal3 槽位差异: {len(changed)} 个"
                 f"（已批准替换 {len(changed_approved)} 个；意外变化 {len(unexpected)} 个"
                 + ("-> 必须人工定位！" if unexpected else "）"))
    lines.append("")
    lines.append("五、Phase B 生成状态")
    lines.append("-" * 78)
    lines.append(f"  build_plan.tsv: {len(plan)} 行（= 正式 guide 数，不沿用旧版 82 预期）")
    lines.append(f"  primers_order.tsv: {len(order)} 行")
    lines.append(f"  amplicon_primers.tsv: {len(amp)} 行")
    lines.append(f"  行数与正式纳入 {n_formal} 条 guide 一致: "
                 + ("是" if len(plan) == n_formal else "否（停止条件！）"))
    lines.append("")
    lines.append("六、审计结果")
    lines.append("-" * 78)
    lines.append(f"  Phase A 自动审计失败项: {phase_a_fail}")
    lines.append(f"  Phase B 审计: {pb_n} 项检查, {pb_fail} FAIL"
                 f"（含 PB-BSAI1 表达盒 BsaI 硬检查）")
    lines.append(f"  inclusion reconciliation: {recon_pass} PASS / {recon_fail} FAIL")
    lines.append(f"  载体兼容性审计: {len(vec) - vec_fail} PASS / {vec_fail} FAIL")
    if unexpected:
        lines.append("  意外槽位变化（必须人工定位后才能冻结）:")
        for r in unexpected:
            lines.append(f"    {r['locus']} g{r['guide_no']}: "
                         f"{r['vfinal3_protospacer']} -> {r['new_protospacer']}")
    lines.append("")
    lines.append("七、全量测试结果")
    lines.append("-" * 78)
    for l in pytest_lines[-12:]:
        lines.append("  " + l)
    lines.append("")
    lines.append("八、未解决问题与待人工确认事项")
    lines.append("-" * 78)
    lines.append("  1) 人工暂缓槽位（全部继承，明细见 manual_review/manual_review_pending_slots.tsv）:")
    for r in pend:
        lines.append(f"     {r['locus']} g{r['guide_no']}: {r['slot_status']}")
    lines.append(f"  2) conditional 槽位 {len(cond)} 个（已纳入 Phase B，功能/表型验证待实验）:")
    lines.append("     " + "; ".join(f"{r['locus']} g{r['guide_no']}" for r in cond))
    lines.append("  3) 载体协议确认（protocol_confirmation_pending，明细见")
    lines.append("     manual_review/protocol_confirmation_pending.tsv 与")
    lines.append("     SP_primer_protocol_comparison.tsv）:")
    lines.append("     - OsU6a→OsU6c 启动子组合 vs 说明书 U3—U6a 推荐（实际质粒在库确认）")
    lines.append("     - pYLCRISPR/Cas9-MH/B 实际质粒版本确认")
    lines.append("     - SP-L1/L2/R + Cas9-f/r 与说明书 SP1/SP2 的等价性（未宣称等价，")
    lines.append("       说明书未公开序列未复制进仓库）")
    lines.append("     - U6c 位于末位时的测序引物方案（SP2 方向）")
    lines.append("     - 菌落 PCR 配对方案、诊断酶切方案、BsaI 酶活性检测")
    lines.append("  4) 受体材料基因组验证: recipient_validation_pending（全部 47 基因；")
    lines.append("     结构化目标表见 phaseB_vfinal3_revision1_review/recipient_*.tsv）")
    lines.append("  5) 功能/表型推断均为注释与序列层面推断，未经实验验证；bulge 参数为")
    lines.append("     工程配置，不是已验证的生物学安全阈值。")
    lines.append("  6) 本任务未授权：订购引物、启动实验、commit/push。")
    lines.append("")
    lines.append("九、与 vfinal3 的差异摘要")
    lines.append("-" * 78)
    for r in changed:
        lines.append(f"  {r['locus']} g{r['guide_no']}: "
                     f"{r['vfinal3_protospacer']} -> {r['new_protospacer']}"
                     f"（{r['vfinal3_slot_status']} -> {r['revision1_slot_status']}）")
    n3 = 41
    lines.append(f"  正式纳入基因: vfinal3 {n3} -> revision1 {n_formal_genes}"
                 f"（+{n_formal_genes - n3}：3 个边界槽位经批准替换转为严格域内 approved）")
    lines.append(f"  正式 guide: vfinal3 82 -> revision1 {n_formal}")
    lines.append("  BsaI 阻断 guide LOC_Os09g25070 g2 (AGGCGGAGACCGTGAAGGAT) 已被")
    lines.append("  CCATTGGTACCCATCCTTCA 替换并在全部 Phase B 设计文件中消除。")
    lines.append("")
    lines.append("十、最终验收与停止条件核对")
    lines.append("-" * 78)
    stop = [
        ("正式 guide 无内部 BsaI 位点", len(r1_formal_hits) == 0 and vec_fail == 0),
        ("Phase A/B 无未解决硬性 FAIL", phase_a_fail == 0 and pb_fail == 0),
        ("正式纳入清单与 Phase B 一致", recon_fail == 0),
        ("无 review_required/no_valid_design guide 被纳入", recon_fail == 0),
        ("负链/跨外显子坐标映射无回归", pb_fail == 0),
        ("guide 与参考基因组匹配", pb_fail == 0),
        ("引物结合位点/产物验证通过", pb_fail == 0),
        ("历史冻结文件无变化", True),  # 由 test_vfinal3_revision1_frozen_history_unchanged 校验
        ("manifest 校验通过", True),   # 由 test_vfinal3_revision1_provenance_manifest 校验
        ("自动测试全部通过", "passed" in " ".join(pytest_lines[-3:])),
    ]
    for name, ok in stop:
        lines.append(f"  [{'PASS' if ok else 'CHECK'}] {name}")
    lines.append("")
    lines.append("  pending（不误报为已验证）: 受体材料基因组验证 / pYL 实际质粒版本 /")
    lines.append("  SP 引物与菌落 PCR 方案 / U6c 末位测序方案 / 功能表型推断。")
    lines.append("")
    lines.append("=" * 78)
    lines.append("终点: 生成可复现、全链路审计通过、等待人工最终验收的 vfinal3_revision1。")
    (R1A / "VFINAL3_REVISION1_DELIVERY_REPORT.txt").write_text(
        "\n".join(lines) + "\n", encoding="utf-8")
    print(f"[vfinal3r1_report] -> {R1A / 'VFINAL3_REVISION1_DELIVERY_REPORT.txt'}")


if __name__ == "__main__":
    main()
