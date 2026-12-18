# -*- coding: utf-8 -*-
"""Freeze-prep Phase 5: vector-protocol pending items + four-level validation
status classification.

Consolidates the protocol-confirmation list (7 items) and classifies every
claim in the freeze package into exactly one of:
  L1 计算设计结果          (computed design artefact, reproducible)
  L2 参考基因组序列推断    (inference from the reference genome/annotation)
  L3 真实受体材料验证      (pending -- recipient genotype validation)
  L4 后续实验表型验证      (pending -- wet-lab functional/phenotype evidence)

Output: results/09_crispr/phaseA_vfinal3_revision1/
        VECTOR_PROTOCOL_PENDING_ITEMS.txt
"""
import datetime
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results" / "09_crispr"
R1A = BASE / "phaseA_vfinal3_revision1"
NOW = datetime.datetime.now().strftime("%Y-%m-%d %H:%M:%S")


def main():
    proto = [
        ("VP-1", "OsU6a 与 OsU6c 启动子选择",
         "当前 2 盒构型统一 OsU6a（盒1）+ OsU6c（盒2），均属说明书 U3/U6a/U6b/U6c "
         "启动子组且两盒互不相同；管线沿用 Zeng2018/CRISPR-GE 约定，说明书对 2 靶点"
         "推荐 U3—U6a。两者均与 pYLgRNA-U# 质粒兼容，但在未确认实际质粒前不宣称完全兼容。",
         "确认实验室在库 pYLgRNA-U# 质粒（OsU6a/OsU6c 质粒是否为说明书同版本），"
         "批准 OsU6a→OsU6c 组合或按说明书调整"),
        ("VP-2", "实际使用的 pYL 质粒版本",
         "设计基于公开常数与说明书文字；未获得实际质粒序列。",
         "以实际质粒测序/酶切图核对黏端、启动子、SP 引物结合位置"),
        ("VP-3", "SP-L1/L2/R 与 SP1/SP2 的对应关系",
         "管线用 Zeng2018 命名 SP-L1/L2/R + Cas9-f/r；说明书 SP1/SP2 未公开序列"
         "未复制进仓库；逐条对照见 SP_primer_protocol_comparison.tsv；"
         "两者未被宣称等价。",
         "实验室按实际试剂盒核对 SP1/SP2 与 SP-L1/L2/R 的序列、方向、结合位置，"
         "必要时补充合成等效引物"),
        ("VP-4", "U6c 末端测序方案",
         "所有 revision1 构建盒2 均为 OsU6c（末位）；说明书提示 U6c 位于末位时"
         "测序用 SP2 方向引物；管线 colony_pcr_note 采用 SP-R + 盒2 反向引物。",
         "确认 SP-R/SP2 在实际载体上的结合位置与读序方向"),
        ("VP-5", "菌落 PCR 方案",
         "说明书推荐 SP1+第一盒反向 或 SP2+末盒正向；管线采用 SP-R+各盒反向引物；"
         "方案不同，未自动改动任何引物。",
         "实验室确认后如需按说明书调整，需生成新订单文件（本版不改）"),
        ("VP-6", "诊断酶切方案",
         "说明书用 AscI 释放串联 gRNA 盒；管线沿用 Zeng2018 连接子 SpeI/MluI "
         "方案；digest_note 已逐条与序列核对一致（内部 MluI/SpeI 均为 0 条）。",
         "按实验室现有载体说明选择酶切方案"),
        ("VP-7", "BsaI 酶活性检测方案",
         "说明书提示 BsaI 易失活，使用前需先检测活性；revision1 已排除全部表达盒"
         "内部 BsaI 位点，Golden Gate 依赖载体自身 BsaI 位点活性。",
         "实验前按说明书检测 BsaI 活性"),
    ]
    L = []
    L.append("VECTOR PROTOCOL PENDING ITEMS — vfinal3_revision1 冻结准备 Phase 5")
    L.append("=" * 78)
    L.append(f"生成时间: {NOW}")
    L.append("")
    L.append("一、载体协议待确认事项（7 项，全部 protocol_confirmation_pending）")
    L.append("-" * 78)
    for vid, item, current, action in proto:
        L.append(f"[{vid}] {item}")
        L.append(f"    现状: {current}")
        L.append(f"    待办: {action}")
        L.append(f"    状态: protocol_confirmation_pending")
        L.append("")
    L.append("二、四级验证状态区分")
    L.append("-" * 78)
    L.append("  L1 计算设计结果（可复现，已全部审计通过）:")
    L.append("    - 47 基因 / 94 槽位状态机、44 基因 / 88 guide 正式集")
    L.append("    - Phase A 全量选点（off-target/bulge/间距/BsaI 硬约束）")
    L.append("    - Phase B 引物/扩增子/表达盒（88 盒 BsaI 独立扫描 clean）")
    L.append("    - inclusion reconciliation 10/10、Phase B audit 13 PASS、")
    L.append("      vector compat 7 PASS、final consistency 7 PASS")
    L.append("  L2 参考基因组序列推断（注释与序列层面推断，非实验验证）:")
    L.append("    - 功能/结构域覆盖判断（Pfam/InterPro 重叠、框内/移码后果）")
    L.append("    - 基因功能与表型预期（文献与注释推断）")
    L.append("    - bulge 闸门参数 0.9/0.5/0.8 为工程配置，非已验证生物学阈值")
    L.append("  L3 真实受体材料验证（未完成 — recipient_validation_pending）:")
    L.append("    - 47 基因靶位点 SNP/InDel 判型（结构化目标表已就绪）")
    L.append("    - 引物结合区变异检查（524 对扩增子引物 + 88 SQ）")
    L.append("    - 双 guide 删除区间序列差异与受体背景下的 CDS 阅读框重算")
    L.append("  L4 后续实验表型验证（未开始）:")
    L.append("    - T0 双位点编辑判型、蛋白/表型验证、冗余基因对的功能补偿分析")
    L.append("")
    L.append("三、保密声明")
    L.append("-" * 78)
    L.append("  用户提供的 pYLCRISPR/Cas9-MH/B 未公开说明书仅本地只读审阅；其未公开")
    L.append("  序列未复制进仓库或任何交付报告；本清单只记录核对结论与待办。")
    (R1A / "VECTOR_PROTOCOL_PENDING_ITEMS.txt").write_text(
        "\n".join(L) + "\n", encoding="utf-8")
    print(f"[vector-items] {len(proto)} pending items -> "
          f"VECTOR_PROTOCOL_PENDING_ITEMS.txt")


if __name__ == "__main__":
    main()
