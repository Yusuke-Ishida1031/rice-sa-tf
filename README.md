# Rice SA-TF CRISPR/Cas9 敲除载体设计工具

![version](https://img.shields.io/badge/version-vfinal4__fusion__20261220-1e6b52)
![python](https://img.shields.io/badge/python-3.11%2B-2f6f8f)
![license](https://img.shields.io/badge/license-Academic%20Non--Commercial%201.0-a8432f)

> 一个面向水稻转录因子的 CRISPR/Cas9 敲除设计与载体组装工具：从候选基因列表出发，完成 guide 设计与硬约束准入、引物与表达盒方案、骨架核对与环状质粒组装，以及只读交叉审计。

**快速导航**：[设计方法](docs/design.md) · [输入与输出](docs/outputs.md) · [骨架与载体组装](docs/vector_assembly.md) · [使用与复现](docs/usage.md) · [团队贡献](docs/contributions.md) · [文档中心](docs/README.md)

---

## 这个工具做什么

| 阶段 | 功能 |
|---|---|
| **Phase A：靶点设计与准入** | 对候选转录因子枚举全基因组 guide，计算 on-target 活性与 CFD 脱靶，做 bulge 风险评估、结构域与剪接体覆盖检查、内部 BsaI 硬过滤与双 guide 配对，输出带状态的候选表 |
| **Phase B：引物与表达盒方案** | 为入选基因生成 Method 2 重叠 PCR 引物、Golden Gate 位置引物、T0 扩增/测序引物、菌落 PCR 与酶切鉴定方案，以及载体构建表 |
| **骨架核对与载体组装** | 解析 SnapGene `.dna` 或 FASTA 骨架，核对 Golden Gate 接口与构建兼容性；按 Zeng 2018 体系组装完整环状质粒，输出 `.gb` / `.fasta` 与独立复核表 |
| **只读 fusion audit** | 在不修改正式设计的前提下，做 bCFD、热力学 bulge、RAP-DB/Ensembl 剪接体、引物热力学 QC、启动子布局兼容性与 T0 跨切口缺失 PCR 审计，输出 watchlist |

设计原则：**安全性是准入条件，不是排序指标**。脱靶、bulge、结构域覆盖、切点间距、内部 BsaI 等约束作为硬过滤执行；没有合格候选时输出明确状态，而不是降低阈值凑数。

```mermaid
flowchart LR
  A["输入：候选基因 / 基因组 / 注释 / 模型"] --> B["Phase A：guide 设计与准入"]
  B --> C["Phase B：引物与表达盒方案"]
  C --> D["骨架核对与载体组装"]
  D --> E["输出：质粒 .gb / .fasta 与方案表"]
  B --> F["只读 Fusion 审计"]
  F --> G["输出：审计表与 watchlist"]
```

---

## 输入文件

| 输入 | 形式 / 位置 | 说明 |
|---|---|---|
| 候选基因列表 | `Rice-SA-TF/input/target_genes.csv` | `gene_id, gene_name, expected_role`；定义待设计的目标基因 |
| 项目配置 | `Rice-SA-TF/config/config.yaml` | 物种、参考数据库路径、启动子/motif/表达参数等 |
| 参考基因组 | 外部 FASTA（如 MSU7 / IRGSP-1.0） | Phase A 靶点枚举、脱靶与 bulge 扫描、T0 跨切口 PCR |
| 基因与转录本注释 | 外部 GFF3/GTF（MSU7、RAP-DB、Ensembl） | 基因结构、异构体、剪接体一致性审计 |
| 蛋白结构域注释 | 外部 Pfam/InterPro 注释 | 结构域覆盖与域内靶点筛选 |
| 表达数据（可选） | 外部表达矩阵（如 PRJDB13649） | 表达加权异构体覆盖审计 |
| 候选/同源表（可选） | `--candidates-tsv` / `--homologs-tsv` | 自定义候选池或旁系同源映射 |
| 公开模型/权重 | `Rice-SA-TF/modules/crispr/data/` | CFD、RS2、CRISPR-Bulge 模型文件；DeepSpCas9 权重不随仓库分发，需自行获取并本地转换（见 docs/usage.md） |
| Phase A 结果 | `guides_selected.tsv` | Phase B 的输入 |
| 骨架图谱 | SnapGene `.dna` 或 FASTA | `backbone_verify.py` / `vector_assembler.py` 的输入 |
| 参考骨架（可选） | FASTA | 用于骨架差异核对 |
| 启动子模板 | 外部 FASTA 目录（`--plasmid-dir`） | 载体组装时构建 gRNA 表达盒 |
| Phase B 结果 | `build_plan.tsv` / `amplicon_primers.tsv` | 载体组装与引物 QC/跨切口 PCR 的输入 |

> 参考基因组、注释、表达数据、质粒模板与骨架图谱不随仓库分发；请自备数据并通过命令行参数或 `config/config.yaml` 指定。

---

## 输出结构

运行结果默认写入 `results/`（已 gitignore），按阶段组织：

```text
results/
├── phaseA/
│   ├── guides_all_scored.tsv.gz          # 所有枚举靶点及注释
│   ├── guides_selected.tsv               # 每个 TF 入选的可订购 guide
│   ├── off_targets_selected.tsv.gz       # 入选 guide 的脱靶明细
│   ├── candidate_summary.tsv             # 每个 TF 一行汇总
│   ├── bulge_gate_decisions.tsv          # bulge 闸门判定明细
│   ├── gate_slot_summary.tsv             # 槽位级闸门汇总
│   ├── selected_guide_bulge_top_hits.tsv # 入选 guide 的 bulge 高风险的命中
│   └── pin_validation.tsv                # 固定/替换位点复核
├── phaseB/
│   ├── build_plan.tsv                    # 每个表达盒的构建方案
│   ├── primers_order.tsv                 # 引物订单明细
│   └── amplicon_primers.tsv              # T0 扩增/测序引物
├── fusion_audit/
│   ├── bcfd_guide_audit.tsv              # bCFD 全基因组 bulge 审计
│   ├── thermo_bulge_guide_audit.tsv      # 热力学 bulge 第二模型审计
│   ├── isoform_concordance_audit.tsv     # RAP-DB / Ensembl / 表达加权覆盖
│   ├── genotyping_qc_details.tsv         # 引物 NN Tm / 发夹 / 二聚体 QC
│   ├── genotyping_qc_summary.tsv         # 引物 QC 汇总
│   ├── protocol_promoter_compare.tsv     # 启动子布局兼容性对比
│   ├── t0_spanning_deletion_plan.tsv     # T0 跨切口缺失 PCR 方案
│   ├── final_guide_audit.tsv             # 双模型 + 剪接体 consensus 分层
│   └── fusion_audit_summary.json         # 审计汇总
└── vector_assembly/
    ├── vectors/                          # 每个构建的 *.gb 与 *.fasta
    ├── backbone_used.gb                  # 本次组装使用的骨架注释
    ├── vector_assembly_summary.tsv/.json # 组装汇总
    ├── vector_assembly_verification.tsv  # 逐项独立复核记录
    ├── overhang_audit.tsv                # 黏端审计
    ├── colony_pcr_plan.tsv               # 菌落 PCR 方案
    ├── sequencing_plan.tsv               # 测序方案
    └── digest_plan.tsv                   # 酶切方案
```

各文件的列定义与字段说明见 [输入与输出](docs/outputs.md)。

---

## 仓库结构

```text
.
├── README.md
├── LICENSE                  # Rice-SA-TF 学术非商用许可 1.0（英文正文）
├── NOTICE                   # 版权、强制署名与第三方组件声明
├── CITATION.cff             # 引用元数据（GitHub "Cite this repository"）
├── docs/
│   ├── README.md            # 文档中心
│   ├── design.md            # 设计方法、硬约束与状态机
│   ├── outputs.md           # 输入/输出结构与字段说明
│   ├── vector_assembly.md   # 骨架核对与载体组装模块
│   ├── usage.md             # 环境、数据、命令与测试
│   └── contributions.md     # 团队贡献与模块来源
└── Rice-SA-TF/
    ├── run_pipeline.py          # 全流程入口
    ├── config/config.yaml       # 项目配置
    ├── environment/environment.yaml
    ├── input/target_genes.csv   # 候选基因输入
    ├── workflow/Snakefile       # Snakemake 工作流（模块 0–8）
    ├── modules/
    │   ├── common/              # 公共读取/配置/日志/快照工具
    │   ├── gene_annotation/     # Module 1 基因注释
    │   ├── promoter/            # Module 2 启动子
    │   ├── motif/               # Module 3 motif 分析
    │   ├── expression/          # Module 4 表达证据
    │   ├── integration/         # Module 5 证据整合
    │   ├── report/              # Module 6 报告与质控
    │   ├── phylogeny/           # Module 7 系统发育
    │   ├── homology/            # Module 8 同源扫描
    │   └── crispr/              # 主干 CRISPR 算法
    │       ├── design_targets.py          # Phase A
    │       ├── design_primers.py          # Phase B
    │       ├── design_coknock.py          # 双基因共敲 4 盒载体
    │       ├── design_high_assoc.py       # 高关联单基因 2 盒载体
    │       ├── design_other_family.py     # 其他家族高关联载体
    │       ├── bsai_filter.py             # 内部 BsaI 硬过滤（含跨边界）
    │       ├── on_target.py / on_target_deep.py
    │       ├── off_target.py / bulge_scan.py / bulge_risk_audit.py / crispr_bulge_model.py
    │       ├── safety_gate.py / phaseB_audit.py / *reconciliation* / vfinal3r1_* 审计脚本
    │       ├── fusion/                    # 只读交叉审计与组装增强层
    │       │   ├── bcfd.py
    │       │   ├── thermo_bulge.py
    │       │   ├── isoform.py
    │       │   ├── genotyping_qc.py
    │       │   ├── protocol_compat.py
    │       │   ├── backbone_verify.py
    │       │   ├── vector_assembler.py
    │       │   ├── spanning_pcr.py
    │       │   └── run_fusion_audit.py
    │       └── data/                      # 公开模型/权重（DeepSpCas9 权重需本地转换）
    └── tests/
```

> main 分支只保留方法与算法代码、配置、测试、环境与文档；参考数据库、运行结果与实验数据不随 main 分发。

---

## 快速开始

```bash
# 创建环境
conda env create -f Rice-SA-TF/environment/environment.yaml
conda activate rice-sa-tf

# 运行测试（未提供数据文件时，数据依赖测试自动 skip）
python -m pytest Rice-SA-TF/tests -q
```

常用入口：

```bash
# Phase A：靶点设计
python Rice-SA-TF/modules/crispr/design_targets.py \
  --families "WRKY,AP2/ERF,bZIP" --out-dir <phaseA_out_dir>

# Phase B：引物与组装方案
python Rice-SA-TF/modules/crispr/design_primers.py \
  --guides-tsv <guides_selected.tsv> --out-dir <phaseB_out_dir> --flank 1000

# 只读 fusion audit
python Rice-SA-TF/modules/crispr/fusion/run_fusion_audit.py \
  --rice-root <data-root> \
  --guides-tsv <formal-guides.tsv> \
  --amplicon-tsv <amplicon-primers.tsv> \
  --out-dir <fusion_out_dir> \
  --steps bcfd,thermo_bulge,isoform,genotyping,protocol,spanning_pcr,consensus \
  --workers 8

# 骨架核对
python Rice-SA-TF/modules/crispr/fusion/backbone_verify.py \
  --backbone-dna <backbone.dna> --reference-fasta <reference.fasta> \
  --build-plan <build_plan.tsv> --guides-tsv <formal-guides.tsv> \
  --out-dir <backbone_out_dir>

# 载体组装
python Rice-SA-TF/modules/crispr/fusion/vector_assembler.py \
  --backbone-dna <backbone.dna> --plasmid-dir <plasmid-templates-dir> \
  --build-plan <build_plan.tsv> --guides-tsv <formal-guides.tsv> \
  --out-dir <vector_out_dir>
```

更多参数、输入数据要求与输出字段见 [使用与复现](docs/usage.md) 与 [输入与输出](docs/outputs.md)。

---

## 文档

| 文档 | 内容 |
|---|---|
| [设计方法](docs/design.md) | Phase A/B 设计逻辑、硬约束、状态机、只读审计架构 |
| [输入与输出](docs/outputs.md) | 输入文件要求、输出目录结构与各表字段说明 |
| [骨架与载体组装](docs/vector_assembly.md) | 骨架解析、接口核对、Golden Gate 组装与独立复核 |
| [使用与复现](docs/usage.md) | 环境安装、命令行入口、参数与测试说明 |
| [团队贡献](docs/contributions.md) | 团队成员分工与模块归属 |
| [文档中心](docs/README.md) | 所有文档入口 |

---

## 团队贡献

本项目由团队 5 位成员在各自分支上独立提交 MVP，再按“安全硬约束优先、可审计、可复现”的标准评审并融合。正式版本以 [@Yusuke-Ishida1031](https://github.com/Yusuke-Ishida1031) 的主干算法为基础，吸收其他成员经过独立验证的组件。

| 成员 | 核心贡献 | 相关模块 |
|---|---|---|
| **[@Yusuke-Ishida1031](https://github.com/Yusuke-Ishida1031)** | 主干 Phase A/B 算法；硬约束准入（DeepSpCas9、CFD、CRISPR-Bulge、结构域/剪接体、切点间距、内部 BsaI 硬过滤）；状态机与审计脚本；骨架核对；最终整合 | `modules/crispr/`；`fusion/backbone_verify.py`；`fusion/spanning_pcr.py`；`fusion/run_fusion_audit.py` |
| **[@Aleph31](https://github.com/Aleph31)** | 全基因组 bulge 索引、CRISPRoff R-loop 热力学、RAP-DB/Ensembl/PRJDB13649 剪接体一致性、Zeng 2018 完整质粒组装、NN 热力学引物 QC | `fusion/isoform.py`；`fusion/genotyping_qc.py`；`fusion/vector_assembler.py`；`fusion/thermo_bulge.py` |
| **[@May-597](https://github.com/May-597)** | 透明 bulge-extended CFD（bCFD）全基因组扫描、区域 brute-force 交叉核查、2014 说明书启动子布局规则 | `fusion/bcfd.py`；`fusion/protocol_compat.py` |
| **[@why666-big](https://github.com/why666-big)** | 共敲 guide 联合优化、盒序穷举、说明书兼容启动子布局与分步构建手册 | `fusion/protocol_compat.py` 的布局口径；盒序优化列入后续路线图 |
| **[@liu-112](https://github.com/liu-112)** | 跨 guide 共同脱靶硬规则（同一非预期切点被多条 guide 命中即淘汰组合） | 列入后续共敲/多靶点 Phase B 复核路线图 |

详见 [团队贡献](docs/contributions.md)。

---

## 数据可用性

- 本仓库**不包含任何数据文件**：参考基因组、基因注释、表达矩阵、蛋白结构域注释、质粒模板、骨架图谱、运行结果与实验数据均需在本地提供或生成。
- 输入数据通过命令行参数或 `config/config.yaml` 指定；输出默认写入 `results/`（已 gitignore）。
- 计算设计、脱靶/bulge 预测与载体组装结果需经湿实验验证；所有 guide 的受体材料验证状态由运行结果中的状态字段记录。

---

## 许可与使用声明

本仓库采用自定义的 [Rice-SA-TF Academic Non-Commercial License 1.0](LICENSE)（英文正文为权威版本，内容要点见下）。

- **禁止商用；商业使用需另行书面授权**：许可仅限学术研究、教学、个人学习与非营利科研机构的非商业研究。任何商业用途（包括营利机构内部研发、企业资助或控制的商业项目、纳入付费产品或服务、商业育种 / 种子生产 / 农业生物技术产品开发等）须事先取得团队书面授权：GitHub [@Yusuke-Ishida1031](https://github.com/Yusuke-Ishida1031) 或邮箱 Daijunwi@outlook.com。
- **非商业使用必须注明贡献**：在论文、预印本、学位论文、会议报告、项目报告，以及对外分发的衍生代码 / 工具 / 流程文档中，必须在显著位置保留版权与许可声明，并写出下方固定署名句、引用本仓库；修改版须说明修改内容；对外分发的衍生版本必须继续采用同一许可（相同方式共享），不得删改原署名、改名冒充原创或暗示团队背书。
- **引用**：引用元数据见 [CITATION.cff](CITATION.cff)，GitHub 仓库侧栏会显示 "Cite this repository"。
- **第三方组件**：CRISPR-Bulge 权重（MIT，须保留其版权与许可声明）、DeepSpCas9 权重（不随仓库分发，需自行从 DeepGE 获取并本地转换；学术非商用、禁止再分发）、可选 CRISOT（CC BY-NC 2.0 + PCT 专利）各自受其原许可约束，不因本仓库许可而放宽；完整清单见 [NOTICE](NOTICE)。
- **免责**：本仓库为计算设计与组装模拟结果，按现状提供、不作任何担保；不替代湿实验验证、受体材料核对与生物安全审查。

必须写入的署名句：

> This work used the Rice-SA-TF CRISPR/Cas9 design pipeline (https://github.com/Yusuke-Ishida1031/rice-sa-tf, version vfinal4_fusion_20261220), © 2026 Rice-SA-TF Team — Yusuke-Ishida1031, Aleph31, May-597, why666-big, liu-112, licensed under the Rice-SA-TF Academic Non-Commercial License 1.0.

---

## 参考来源

- Doench JG, et al. Optimized sgRNA design to maximize activity and minimize off-target effects of CRISPR-Cas9. *Nature Biotechnology*, 2016. https://doi.org/10.1038/nbt.3437
- Kim HK, et al. DeepSpCas9: a deep learning model for predicting SpCas9 activity. *Nature Biotechnology*, 2019. https://doi.org/10.1038/s41587-019-0234-5
- Zeng D, et al. A streamlined CRISPR/Cas9 system for rice. *Molecular Plant*, 2018. https://doi.org/10.1016/j.molp.2018.03.010
- Rice Annotation Project Database (RAP-DB): https://rapdb.dna.affrc.go.jp/
- Ensembl Plants *Oryza sativa* IRGSP-1.0: https://plants.ensembl.org/Oryza_sativa/
- MSU Rice Genome Annotation Project release 7 / IRGSP-1.0
- Sugimoto N, et al. 1995; SantaLucia J. 1998（热力学 bulge 与引物 NN Tm 计算依据）
