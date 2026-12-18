# -*- coding: utf-8 -*-
"""Write vfinal3 provenance / run record and a machine-readable file manifest.

Outputs (under results/09_crispr/phaseA_vfinal3/):
  version_info.txt   code versions, config, input md5, run commands, status
  file_manifest.tsv  md5/rows/columns of every vfinal3 output + key scripts
  README.txt         directory guide
"""
import csv
import datetime
import hashlib
import platform
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results" / "09_crispr"
OUT = BASE / "phaseA_vfinal3"
NOW = datetime.datetime.now().strftime("%Y-%m-%d %H:%M:%S")


def md5_file(p):
    h = hashlib.md5()
    with open(p, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def git(*args):
    try:
        return subprocess.check_output(
            ["git", "-C", str(ROOT), *args], text=True).strip()
    except Exception:
        return ""


def count_rows_cols(p):
    if p.suffix == ".gz":
        import gzip
        with gzip.open(p, "rt", encoding="utf-8") as fh:
            rows = list(csv.reader(fh, delimiter="\t"))
    else:
        with open(p, encoding="utf-8") as fh:
            rows = list(csv.reader(fh, delimiter="\t"))
    if not rows:
        return 0, 0
    return max(0, len(rows) - 1), len(rows[0])


def main():
    import numpy
    import onnxruntime
    OUT.mkdir(parents=True, exist_ok=True)
    # ---- inputs ----
    inputs = [
        ROOT / "database" / "genome" / "all.chrs.con",
        ROOT / "database" / "annotation" / "all.gff3",
        ROOT / "database" / "annotation" / "all.pfam",
        ROOT / "database" / "annotation" / "all.interpro",
        ROOT / "database" / "annotation" / "all.locus_brief_info.7.0",
        ROOT / "database" / "annotation" / "all.GOSlim_assignment",
        ROOT / "results" / "08_homology" / "candidate_homology_summary.tsv",
        ROOT / "results" / "08_homology" / "homologs_per_TF.tsv",
        ROOT / "modules" / "crispr" / "data" / "deepspcas9.onnx",
    ]
    # ---- outputs ----
    out_dirs = [
        BASE / "opt" / "vfinal3",
        BASE / "phaseA_vfinal3",
        BASE / "phaseB_vfinal3",
        BASE / "phaseB_vfinal3_audit",
        BASE / "phaseB_vfinal3_review",
    ]
    scripts = [
        ROOT / "modules" / "crispr" / n for n in (
            "reference.py", "design_targets.py", "safety_gate.py",
            "bulge_scan.py", "on_target_deep.py", "design_iterations.py",
            "design_primers.py", "primer_design.py", "phaseB_audit.py",
            "functional_review.py", "phaseA_domain_fix_audit.py",
            "changed_slot_review.py", "vfinal3_run_part.py",
            "vfinal3_merge.py", "vfinal3_status.py", "vfinal3_review.py",
            "vfinal3_special_reviews.py", "vfinal3_gate_followup.py",
            "vfinal3_aacag_exact_full.py", "vfinal3_inclusion_reconciliation.py",
            "vfinal3_manual_review.py", "vfinal3_vector_compat.py",
            "vfinal3_construct_compat.py", "vfinal3_provenance.py",
        )
    ]
    scripts.append(ROOT / "tests" / "test_crispr.py")

    manifest = []
    for d in out_dirs:
        if not d.exists():
            continue
        for p in sorted(d.rglob("*")):
            if not p.is_file():
                continue
            if p.name in ("version_info.txt", "file_manifest.tsv", "README.txt"):
                continue
            try:
                rel = p.resolve().relative_to(ROOT.resolve())
            except ValueError:
                rel = p
            nrow, ncol = count_rows_cols(p) if p.suffix in (".tsv", ".gz") \
                else ("", "")
            manifest.append({
                "file": str(rel).replace("\\", "/"),
                "rows": nrow, "columns": ncol,
                "md5": md5_file(p),
            })
    for p in scripts:
        if p.exists():
            manifest.append({
                "file": str(p.relative_to(ROOT)).replace("\\", "/"),
                "rows": "", "columns": "", "md5": md5_file(p),
            })
    with open(OUT / "file_manifest.tsv", "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, ["file", "rows", "columns", "md5"],
                           delimiter="\t")
        w.writeheader()
        w.writerows(manifest)

    head = git("rev-parse", "HEAD")
    status = git("status", "--short")
    dirty = [x for x in status.splitlines() if x.strip()]
    lines = []
    lines.append("vfinal3 版本溯源与运行记录")
    lines.append("=" * 72)
    lines.append(f"生成时间: {NOW}")
    lines.append(f"工作目录: {ROOT}")
    lines.append("")
    lines.append("一、代码版本与历史基线")
    lines.append("-" * 72)
    lines.append(f"当前 HEAD: {head}（vfinal3 工作区改动尚未提交）")
    lines.append("已冻结历史提交（保留不覆盖）: d1ceb82, 971479f, 4524051, 72e56ca, f773c35")
    lines.append("本轮直接依赖:")
    lines.append("  f773c35 fix: correct negative-strand domain coordinates and audit Phase A impact")
    lines.append("  4a53f31 docs: add Phase A changed-slot biological review")
    lines.append(f"工作区未提交文件数: {len(dirty)}（vfinal3 脚本/结果/临时文件）")
    lines.append("")
    lines.append("二、设计配置（与 vfinal2 相同，未放宽任何硬性阈值）")
    lines.append("-" * 72)
    lines.append("Phase A: cov_mode=prefer; ot_key=deepspcas9; bulge_gate=True;")
    lines.append("  bulge_hard_prob=0.9; bulge_med_prob=0.5; bulge_fold_min=0.8;")
    lines.append("  OFF_MAX_SELECT=0.6; OFF_MAX_FALLBACK=0.7; MIN_CUT_SPACING=50;")
    lines.append("  N_SELECT=2; MAX_MM=4")
    lines.append("Phase B: design_primers.py --flank 1000 (Method 2, OsU6a/OsU6c)")
    lines.append("Bulge 阈值仍为试运行配置，不是已验证的生物学安全标准。")
    lines.append("")
    lines.append("三、Phase A 执行方式")
    lines.append("-" * 72)
    lines.append("完整重跑 47 基因（不复用 vfinal2 选点）：4 个确定性分片并行")
    lines.append("  python modules/crispr/vfinal3_run_part.py --part i --nparts 4 --out-dir results/09_crispr/opt/vfinal3_parts/parti")
    lines.append("  分片按 sorted(locus)[i::4] 切分；每片传入 full_candidates=全部 47 基因，")
    lines.append("  使共切伙伴（cocut_partners）与 host_is_candidate 与全量运行完全一致。")
    lines.append("  由于冗余共切对 LOC_Os03g20310 <-> LOC_Os07g48820 落在不同分片，")
    lines.append("  额外执行定向重跑（同参数，full_candidates=47）:")
    lines.append("  python modules/crispr/vfinal3_run_part.py --part 99 --out-dir results/09_crispr/opt/vfinal3_parts/part_cocut --loci LOC_Os03g20310,LOC_Os07g48820")
    lines.append("  再由 vfinal3_merge.py 合并（part_cocut 覆盖这两个基因）到 opt/vfinal3/。")
    lines.append("  等价性验证: 未受负链坐标修复影响的基因选点应与 vfinal2 完全一致；")
    lines.append("  受影响的 21 个基因应与 opt/vfinal2_domainfix_check 一致（由 vfinal3_status 审计）。")
    lines.append("后续步骤命令:")
    lines.append("  python modules/crispr/vfinal3_status.py")
    lines.append("  python modules/crispr/vfinal3_gate_followup.py")
    lines.append("  python modules/crispr/vfinal3_special_reviews.py")
    lines.append("  python modules/crispr/vfinal3_aacag_exact_full.py")
    lines.append("  python modules/crispr/design_primers.py --guides-tsv results/09_crispr/phaseA_vfinal3/formal_guides/guides_selected.tsv --out-dir results/09_crispr/phaseB_vfinal3 --flank 1000")
    lines.append("  python modules/crispr/phaseB_audit.py --phaseb-dir results/09_crispr/phaseB_vfinal3 --guides-dir results/09_crispr/phaseA_vfinal3/formal_guides --vfinal-dir results/09_crispr/opt/vfinal3 --audit-dir results/09_crispr/phaseB_vfinal3_audit --expected-changed 0 --label vfinal3 --guides-out-name guides_formal.tsv --changed-out-name changed_slots_vfinal3_vs_vfinal3.tsv")
    lines.append("  python modules/crispr/vfinal3_review.py")
    lines.append("  python modules/crispr/vfinal3_inclusion_reconciliation.py")
    lines.append("  python modules/crispr/vfinal3_manual_review.py")
    lines.append("  python modules/crispr/vfinal3_vector_compat.py")
    lines.append("  python modules/crispr/vfinal3_construct_compat.py")
    lines.append("  python modules/crispr/vfinal3_provenance.py")
    lines.append("")
    lines.append("四、输入文件（md5）")
    lines.append("-" * 72)
    for p in inputs:
        if p.exists():
            lines.append(f"  {md5_file(p)}  {p.relative_to(ROOT)}  ({p.stat().st_size} B)")
        else:
            lines.append(f"  MISSING  {p}")
    lines.append("")
    lines.append("五、运行环境")
    lines.append("-" * 72)
    lines.append(f"  Python {platform.python_version()}; numpy {numpy.__version__}; "
                 f"onnxruntime {onnxruntime.__version__}; {platform.platform()}")
    lines.append("")
    lines.append("六、版本状态与未决事项")
    lines.append("-" * 72)
    lines.append("  - 状态体系: approved / conditional / review_required / no_valid_design /")
    lines.append("    recipient_validation_pending（所有基因/槽位均待真实受体材料验证）。")
    lines.append("  - 4 个边界窗口槽位 review_required（LOC_Os01g53040 g2, LOC_Os03g08460 g1,")
    lines.append("    LOC_Os03g20310 g2, LOC_Os09g24820 g2）；不得自动批准。")
    lines.append("  - LOC_Os11g02480 review_required（两条 fallback guide 均非域内；")
    lines.append("    候选 AACAGCAGCTCAAAGATCGT bulge_gate=review(hold)，需独立审核）。")
    lines.append("  - LOC_Os02g45054 no_valid_design（16 个域内候选 off_max_cfd_screen 全部 >0.7；")
    lines.append("    不降低阈值，不将 N 端非域内 guide 宣称为结构域靶向设计）。")
    lines.append("  - 3 个非域内辅助 guide conditional（02g03960 g2 / 11g02520 g2 / 12g02440 g2）。")
    lines.append("  - 人工审查轮新增: P0 formal inclusion reconciliation（8/8 PASS）；边界/conditional")
    lines.append("    替代候选 exact/bulge/间距/覆盖/删除区间验证与决策包（manual_review/）；")
    lines.append("    LOC_Os11g02480 旁系共切评估；载体方案与用户提供 pYLCRISPR/Cas9-MH/B 使用说明")
    lines.append("    兼容性审阅（该未公开文档仅本地只读审阅，未复制进仓库、未上传）。")
    lines.append("  - 载体构建阻断: LOC_Os09g25070 g2 含内部 BsaI 位点 (GAGACC)，VEC-01 FAIL；")
    lines.append("    正式 82 条中仅此 1 条；已提供无 BsaI 替代候选 CCATTGGTACCCATCCTTCA 供审批；")
    lines.append("    建议后续在 Phase A 增加内部 BsaI 位点硬过滤。解决前不得冻结 vfinal3。")
    lines.append("  - 本轮未自动改动正式 vfinal3 选点/Phase B/审计；未冻结/提交/推送。")
    lines.append("")
    lines.append("七、输出文件 md5 清单")
    lines.append("-" * 72)
    lines.append(f"  见 {OUT.name}/file_manifest.tsv（{len(manifest)} 个文件）")
    (OUT / "version_info.txt").write_text("\n".join(lines) + "\n",
                                          encoding="utf-8")

    readme = f"""vfinal3 Phase A 状态、审计与溯源目录
====================================
生成时间: {NOW}
基准: vfinal3（独立全量重跑；基于 f773c35 负链坐标修复 + 4a53f31 变化槽位审阅）
参考基因组: MSU release 7 on IRGSP-1.0 (Nipponbare)

文件:
- vfinal3_slot_status.tsv        94 槽位状态台账（含域边界/距离/活性/脱靶/bulge/状态/理由）
- vfinal3_gene_status.tsv        47 基因状态台账（Phase B 纳入判定、删除区间、CDS 后果）
- vfinal3_guides_formal.tsv      正式纳入 Phase B 的 guide（approved + conditional）
- formal_guides/                 Phase B 输入包（guides_selected/candidate_summary/guides_all_scored）
- boundary_window_review.tsv     边界窗口槽位审阅（4 个显式 + 额外窗口槽位，含严格域内替代候选统计）
- boundary_window_alternatives.tsv / boundary_window_alternatives_summary.tsv  边界替代候选 gate 复核
- LOC_Os11g02480_candidate_review.tsv  AACAGCAGCTCAAAGATCGT 风险审查记录
- vfinal3_formal_inclusion_reconciliation.tsv / vfinal3_inclusion_reconciliation_checks.tsv
  / vfinal3_inclusion_reconciliation_summary.txt  P0 正式纳入一致性对账（47 基因 ↔ 41/82）
- manual_review/                  人工审查决策包（边界/conditional 替代验证、旁系共切评估、02g45054 说明、
                                  decision ledger、proposed Phase B primer preview）
- vector_protocol_compatibility_checks.tsv / vector_protocol_compatibility_review.txt
                                  载体/引物方案与 pYLCRISPR/Cas9-MH/B 使用说明兼容性审阅
- construct_compat_audit.tsv / construct_compat_summary.txt / LOC_Os09g25070_g2_replacement_proposal.tsv
                                  内部 BsaI 位点阻断审计与替换提案
- VFINAL3_MANUAL_REVIEW_ADDENDUM.txt  本轮人工审查交付补充说明
- phaseA_vfinal3_audit.txt / phaseA_vfinal3_audit_summary.tsv  Phase A 自动审计
- version_info.txt               代码版本/配置/输入 md5/运行记录
- file_manifest.tsv              全部 vfinal3 输出与关键脚本的 md5/行数/列数
- review_candidates/             LOC_Os11g02480 候选的 bulge_scan/exact_offtarget_check 独立复核结果
"""
    (OUT / "README.txt").write_text(readme, encoding="utf-8")
    print(f"[vfinal3_provenance] manifest={len(manifest)} -> {OUT}")


if __name__ == "__main__":
    main()
