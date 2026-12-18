# -*- coding: utf-8 -*-
"""CRISPR 载体设计阶段（09）统一入口。

Phase A/B 以及各载体脚本原本需要手工按顺序执行，容易漏步或读错版本。
本入口固定依赖顺序，逐阶段检查产物并顺序调用原脚本（不重复实现分析逻辑）：

    phase_a            design_targets.py      靶点枚举 / 脱靶 / guide 选择
    phase_b            design_primers.py      引物订单与金门组装方案
    high_assoc         design_high_assoc.py   关联靶标数>=3 的单基因 2 盒载体
    other_family       design_other_family.py 其他家族高关联载体
    coknock_optimize   optimize_coknock.py    双基因共敲 guide 联合优化
    coknock_design     design_coknock.py      双基因共敲 4 盒载体
    audit              audit_results.py       独立审计（可选 --exact）

用法：
    python modules/crispr/runner.py                 # 全链路
    python modules/crispr/runner.py --from phase_b  # 复用 Phase A 结果
    python modules/crispr/runner.py --only audit
    python modules/crispr/runner.py --skip-other-family --skip-audit
"""
import argparse
import subprocess
import sys
import time
from datetime import datetime
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
LOG_PATH = ROOT / "logs" / "crispr_pipeline.log"

# 上游阶段（Module 1-8）产物；缺失则 09 无法开始，给出明确报错而不是中途崩
REQUIRED_INPUTS = [
    ("database/genome/all.chrs.con", "MSU7 基因组序列"),
    ("database/annotation/all.gff3", "MSU7 注释"),
    ("database/annotation/all.pfam", "Pfam 结构域"),
    ("results/08_homology/candidate_homology_summary.tsv", "候选 TF 汇总"),
    ("results/08_homology/homologs_per_TF.tsv", "候选 TF 同源表"),
    ("results/07_phylogeny/WRKY/members.tsv", "WRKY 家族成员"),
    ("results/07_phylogeny/AP2ERF/members.tsv", "AP2/ERF 家族成员"),
    ("results/07_phylogeny/bZIP/members.tsv", "bZIP 家族成员"),
    ("results/07_phylogeny/other_family_members.tsv", "其他家族成员"),
    ("results/05_integration/top20_TF_per_SA_gene.tsv", "TF-靶基因关联数"),
]

STAGES = [
    ("phase_a", "design_targets.py", "Phase A 靶点设计与脱靶扫描"),
    ("phase_b", "design_primers.py", "Phase B 引物与金门组装"),
    ("high_assoc", "design_high_assoc.py", "高关联单基因 2 盒载体"),
    ("other_family", "design_other_family.py", "其他家族高关联载体"),
    ("coknock_optimize", "optimize_coknock.py", "共敲 guide 联合优化"),
    ("coknock_design", "design_coknock.py", "共敲 4 盒载体与订单"),
    ("audit", "audit_results.py", "CRISPR 结果独立审计"),
]
STAGE_INDEX = {name: i for i, (name, _, _) in enumerate(STAGES)}


def _log(fh, msg):
    line = f"[crispr] {msg}"
    print(line, flush=True)
    fh.write(line + "\n")
    fh.flush()


def check_inputs():
    """返回缺失输入列表；空列表表示可以开始。"""
    missing = []
    for rel, label in REQUIRED_INPUTS:
        if not (ROOT / rel).exists():
            missing.append(f"{rel}（{label}）")
    return missing


def _stage_command(script, audit_exact, skip_other_phase_a):
    cmd = [sys.executable, str(ROOT / "modules" / "crispr" / script)]
    if script == "audit_results.py" and audit_exact:
        cmd.append("--exact")
    if script == "design_other_family.py" and skip_other_phase_a:
        cmd.append("--skip-phasea")
    return cmd


def select_stages(from_stage=None, only_stage=None):
    if only_stage:
        if only_stage not in STAGE_INDEX:
            raise ValueError(f"未知阶段: {only_stage}")
        return [s for s in STAGES if s[0] == only_stage]
    if from_stage:
        if from_stage not in STAGE_INDEX:
            raise ValueError(f"未知阶段: {from_stage}")
        return STAGES[STAGE_INDEX[from_stage]:]
    return list(STAGES)


def run_stages(stages, audit_exact=False, skip_other_phase_a=False, log_path=LOG_PATH):
    """顺序执行阶段；任一阶段失败立即停止，返回失败阶段名列表。"""
    log_path.parent.mkdir(parents=True, exist_ok=True)
    failed = []
    started = time.perf_counter()
    with open(log_path, "a", encoding="utf-8") as fh:
        _log(fh, f"===== start {datetime.now().isoformat(timespec='seconds')} =====")
        for name, script, label in stages:
            _log(fh, f"--- {name}: {label} ({script}) ---")
            t0 = time.perf_counter()
            proc = subprocess.run(_stage_command(script, audit_exact, skip_other_phase_a),
                                  cwd=str(ROOT), capture_output=True, text=True,
                                  encoding="utf-8", errors="replace")
            for line in (proc.stdout or "").splitlines():
                fh.write("  " + line + "\n")
            for line in (proc.stderr or "").splitlines():
                fh.write("  ! " + line + "\n")
            if proc.returncode != 0:
                _log(fh, f"{name} FAILED (exit {proc.returncode}), "
                         f"{time.perf_counter() - t0:.1f}s")
                failed.append(name)
                break
            _log(fh, f"{name} OK ({time.perf_counter() - t0:.1f}s)")
        status = "FAILED: " + ",".join(failed) if failed else "OK"
        _log(fh, f"===== {status} total {time.perf_counter() - started:.1f}s =====")
    return failed


def run(cfg=None, logger=None, runlog=None):
    """run_pipeline 模块接口：缺失输入时报错，其余顺序执行。"""
    missing = check_inputs()
    if missing:
        msg = "09 阶段缺少上游产物: " + "; ".join(missing)
        if runlog is not None:
            runlog.add("Module9", "run", "FAILED", msg)
        raise FileNotFoundError(msg)
    failed = run_stages(STAGES)
    if runlog is not None:
        runlog.add("Module9", "run", "FAILED" if failed else "OK",
                   f"failed={failed}" if failed else "7 阶段全部完成")
    if failed:
        raise RuntimeError(f"CRISPR 阶段失败: {failed}")
    return {"stages": [s[0] for s in STAGES], "failed": failed}


def main(argv=None):
    ap = argparse.ArgumentParser(description="CRISPR 载体设计全链路（09 阶段）")
    ap.add_argument("--from", dest="from_stage", default=None,
                    choices=[s[0] for s in STAGES], help="从指定阶段开始（复用之前结果）")
    ap.add_argument("--only", default=None, choices=[s[0] for s in STAGES],
                    help="只运行单个阶段")
    ap.add_argument("--skip-other-family", action="store_true",
                    help="跳过其他家族载体（该阶段含全蛋白组同源扫描，耗时较长）")
    ap.add_argument("--skip-other-phase-a", action="store_true",
                    help="其他家族阶段复用既有 phaseA 输出")
    ap.add_argument("--audit-exact", action="store_true",
                    help="审计时增加全基因组 exact 脱靶重扫（15-25 分钟）")
    ap.add_argument("--skip-audit", action="store_true")
    args = ap.parse_args(argv)

    missing = check_inputs()
    if missing:
        print("[crispr] 缺少上游产物，无法开始：", file=sys.stderr)
        for item in missing:
            print("  - " + item, file=sys.stderr)
        return 2

    stages = select_stages(args.from_stage, args.only)
    if args.skip_other_family:
        stages = [s for s in stages if s[0] != "other_family"]
    if args.skip_audit:
        stages = [s for s in stages if s[0] != "audit"]
    if not stages:
        print("[crispr] 没有需要执行的阶段")
        return 0

    failed = run_stages(stages, audit_exact=args.audit_exact,
                        skip_other_phase_a=args.skip_other_phase_a)
    if failed:
        print(f"[crispr] 失败阶段: {failed}；日志 {LOG_PATH}", file=sys.stderr)
        return 1
    print(f"[crispr] 完成 {len(stages)} 个阶段；日志 {LOG_PATH}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
