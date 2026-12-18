"""Rice-SA-TF 一键入口。

用法：
    python run_pipeline.py --config config/config.yaml
    python run_pipeline.py --modules 1,2,3
    python run_pipeline.py --from 4 --skip-expression
    python run_pipeline.py --modules 7          # CRISPR 载体设计（09 阶段）
"""
from __future__ import annotations

import argparse
import importlib
import logging
import re
import sys
import time
import traceback
from datetime import datetime
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))

from modules.common import config as cfgmod  # noqa: E402
from modules.common import tables  # noqa: E402
from modules.common.logging_utils import setup_logger  # noqa: E402
from modules.common.provenance import RunLog, software_versions  # noqa: E402

LOC_PATTERN = re.compile(r"^LOC_Os\d{2}g\d{5}$")
REQUIRED_PACKAGES = ["numpy", "pandas", "scipy", "matplotlib", "openpyxl", "networkx", "yaml", "requests"]

MODULES = {
    1: ("Module 1 基因信息", "modules.gene_annotation.runner"),
    2: ("Module 2 启动子提取", "modules.promoter.runner"),
    3: ("Module 3 Motif 与候选 TF", "modules.motif.runner"),
    4: ("Module 4 表达与共表达", "modules.expression.runner"),
    5: ("Module 5 证据整合与排序", "modules.integration.runner"),
    6: ("Module 6 质控与报告", "modules.report.runner"),
    7: ("Module 7 CRISPR 载体设计", "modules.crispr.runner"),
}


def _module0(cfg: dict, logger, runlog) -> dict:
    """输入检查、目录初始化、依赖与数据库完整性核查。"""
    out = cfgmod.result_dir(cfg, "init")
    for key in ("gene", "promoter", "motif", "expression", "integration", "report"):
        cfgmod.result_dir(cfg, key)

    # 输入检查
    gene_path = cfgmod.input_file(cfg, "gene_list")
    if not gene_path.exists():
        raise FileNotFoundError(f"目标基因列表不存在: {gene_path}")
    genes = pd.read_csv(gene_path, dtype=str, encoding="utf-8-sig").fillna("")
    if "gene_id" not in genes.columns:
        raise ValueError("target_genes.csv 必须包含 gene_id 列")
    if "gene_name" not in genes.columns:
        genes["gene_name"] = ""

    genes["id_format_ok"] = genes["gene_id"].str.match(LOC_PATTERN)
    duplicated = genes.loc[genes["gene_id"].duplicated(keep=False), "gene_id"].tolist()
    genes["duplicated"] = genes["gene_id"].isin(duplicated)

    bad = genes[~genes["id_format_ok"]]
    if not bad.empty:
        logger.error("以下基因 ID 格式不符合 LOC_Os##g#####: %s", bad["gene_id"].tolist())

    # 依赖检查
    versions = software_versions()
    deps = [{"package": name,
             "status": "OK" if versions.get(name, "not_installed") != "not_installed" else "MISSING",
             "version": versions.get(name, "not_installed")} for name in REQUIRED_PACKAGES]

    # 数据库文件检查
    db_rows = []
    for group in ("msu", "ensembl", "rapdb", "jaspar"):
        section = cfg["databases"].get(group, {})
        folder = {"msu": "annotation", "ensembl": "annotation", "rapdb": "annotation",
                  "jaspar": "motif"}[group]
        for key, value in section.items():
            if key in {"base_url", "release", "version", "genome", "tss_tolerance_bp"}:
                continue
            path = cfgmod.db_dir(cfg, folder) / str(value)
            db_rows.append({"group": group, "file": str(value), "required": True,
                            "exists": path.exists(),
                            "size_mb": round(path.stat().st_size / 1e6, 2) if path.exists() else 0})
    genome_path = cfgmod.db_dir(cfg, "genome") / cfg["databases"]["msu"]["genome"]
    db_rows.append({"group": "genome", "file": cfg["databases"]["msu"]["genome"], "required": True,
                    "exists": genome_path.exists(),
                    "size_mb": round(genome_path.stat().st_size / 1e6, 2) if genome_path.exists() else 0})

    # 表达数据集由 Module 4 自动下载，缺失不算错误
    expr_cfg = cfg.get("expression", {})
    if expr_cfg.get("enabled") and expr_cfg.get("dataset"):
        accession = str(expr_cfg["dataset"])
        for name in (f"{accession}-raw-counts.tsv", f"{accession}.condensed-sdrf.tsv"):
            path = cfgmod.db_dir(cfg, "expression") / accession / name
            db_rows.append({"group": "expression", "file": f"{accession}/{name}", "required": False,
                            "exists": path.exists(),
                            "size_mb": round(path.stat().st_size / 1e6, 2) if path.exists() else 0})

    missing = [r["file"] for r in db_rows if not r["exists"] and r["required"]]
    tables.write_xlsx(
        {
            "input_genes": genes,
            "dependencies": pd.DataFrame(deps),
            "database_files": pd.DataFrame(db_rows),
            "software": pd.DataFrame([{"item": k, "value": v} for k, v in versions.items()]),
        },
        out / "project_init.xlsx",
        notes={
            "项目": cfg["project"]["name"],
            "注释版本": cfg["project"]["genome_version"],
            "开始时间": datetime.now().isoformat(timespec="seconds"),
            "配置文件": cfg["_config_path"],
            "缺失数据库文件": "; ".join(missing) if missing else "无",
        },
    )

    if bad.empty and not duplicated:
        status = "OK"
    else:
        status = "FAIL" if not bad.empty else "WARN"
    runlog.add("Module0", "init", status,
               f"genes={len(genes)}, duplicate={len(set(duplicated))}, missing_db={len(missing)}")
    logger.info("Module 0 完成：%d 个基因，缺失数据文件 %d 个", len(genes), len(missing))

    if status == "FAIL":
        raise ValueError("输入基因 ID 格式错误，请修正 input/target_genes.csv 后重跑")
    msu = cfg["databases"]["msu"]
    critical_files = {msu["genome"], msu["gff3"], msu["locus_info"], msu["interpro"],
                      msu["pfam"], cfg["databases"]["jaspar"]["meme"]}
    critical = [m for m in missing if m in critical_files]
    if critical:
        raise FileNotFoundError(f"缺失核心数据文件: {critical}")
    return {"genes": genes, "dependencies": deps, "database_files": db_rows}


def _parse_modules(value: str | None, from_module: int | None) -> list[int]:
    if value:
        return sorted({int(x) for x in value.replace(" ", "").split(",") if x})
    if from_module:
        return [m for m in MODULES if m >= from_module]
    # 默认仍为主分析 1-6；模块 7（CRISPR）依赖 07/08 的独立脚本产物，
    # 需显式 --modules 7 或 --from 7 才执行，避免默认流程在中途报缺文件。
    return [m for m in MODULES if m <= 6]


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Rice-SA-TF 自动化分析流程")
    parser.add_argument("--config", default=str(ROOT / "config" / "config.yaml"))
    parser.add_argument("--modules", default=None, help="例如 1,2,3；默认全部")
    parser.add_argument("--from", dest="from_module", type=int, default=None, help="从第 N 个模块开始")
    parser.add_argument("--skip-expression", action="store_true", help="跳过 Module 4")
    parser.add_argument("--skip-report", action="store_true", help="跳过 Module 6")
    parser.add_argument("--log-level", default="INFO")
    args = parser.parse_args(argv)

    cfg = cfgmod.load_config(args.config)
    if args.skip_expression:
        cfg["expression"]["enabled"] = False

    logger = setup_logger(cfgmod.log_dir(cfg),
                          level=getattr(logging, args.log_level.upper(), logging.INFO))
    runlog = RunLog()
    modules = _parse_modules(args.modules, args.from_module)
    if args.skip_expression:
        modules = [m for m in modules if m != 4]
    if args.skip_report:
        modules = [m for m in modules if m != 6]

    logger.info("=" * 72)
    logger.info("Rice-SA-TF 启动：模块 %s", modules)
    logger.info("配置文件：%s", cfg["_config_path"])

    state: dict = {}
    try:
        state["init"] = _module0(cfg, logger, runlog)
    except Exception as exc:  # noqa: BLE001
        logger.error("Module 0 失败：%s", exc)
        runlog.add("Module0", "init", "FAILED", str(exc))
        runlog.save(cfgmod.log_dir(cfg) / "run_log_failed.tsv")
        return 1

    failed: list[int] = []
    skipped = [m for m in MODULES if m not in modules]
    # 增量重跑时明确记录本轮范围，避免把「复用既有结果」误读成完整重算
    runlog.add("Pipeline", "scope", "OK",
               f"executed={modules}; skipped={skipped}; 未执行模块复用 results/ 下既有结果")
    for number in modules:
        label, target = MODULES[number]
        logger.info("-" * 72)
        logger.info("%s 开始", label)
        started = time.perf_counter()
        try:
            module = importlib.import_module(target)
            state[number] = module.run(cfg, logger, runlog)
            elapsed = time.perf_counter() - started
            runlog.add(f"Module{number}", "run", "OK", f"duration={elapsed:.1f}s")
            logger.info("%s 完成（%.1f s）", label, elapsed)
        except Exception as exc:  # noqa: BLE001
            failed.append(number)
            logger.error("%s 失败：%s", label, exc)
            logger.debug(traceback.format_exc())
            runlog.add(f"Module{number}", "run", "FAILED", str(exc))
            if number <= 3 or number == 5:
                logger.error("后续依赖该模块的任务已停止")
                break

    runlog.save(cfgmod.log_dir(cfg) / f"run_log_{datetime.now().strftime('%Y%m%d_%H%M%S')}.tsv")
    # Module 6 在自己返回前就写过一次 run_log，这里补写以带上 Module6 的耗时行
    report_dir = cfgmod.result_dir(cfg, "report", create=False)
    if 6 in state and report_dir.exists():
        runlog.save(report_dir / "run_log.tsv")
    logger.info("=" * 72)
    if failed:
        logger.error("流程结束，失败模块：%s", failed)
        return 1
    logger.info("流程全部完成，结果位于 %s", cfgmod.root(cfg) / "results")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
