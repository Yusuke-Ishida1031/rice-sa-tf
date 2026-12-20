# Rice SA-TF CRISPR/Cas9 敲除载体设计

![version](https://img.shields.io/badge/version-vfinal4__fusion__20261220-1e6b52)
![tests](https://img.shields.io/badge/tests-90%20passed%20%2F%2032%20skipped-1e6b52)
![python](https://img.shields.io/badge/python-3.11%2B-2f6f8f)

> 面向水稻水杨酸（SA）合成通路候选转录因子的**可审计 CRISPR/Cas9 敲除设计与载体组装流程**：从 47 个候选基因出发，经过硬约束准入、引物/表达盒设计、实际骨架 Golden Gate 组装与只读交叉审计，最终交付 **44 个基因 / 88 条 guide / 44 个环状质粒**。

**快速导航**：[设计方法](docs/design.md) · [结果总览](docs/results.md) · [实际骨架与组装](docs/backbone.md) · [使用与复现](docs/usage.md) · [团队贡献](docs/contributions.md) · [文档中心](docs/README.md)

---

## 核心结果一览

| 项目 | 结果 |
|---|---|
| 候选 SA-TF | 47 个基因 / 94 个 guide 槽位 |
| 正式纳入 | **44 个基因 / 88 条 guide**（85 approved + 3 conditional） |
| 明确排除 | 3 个基因（`no_valid_design`）；0 个 `review_required` |
| 最终载体 | **44 个 2 盒 pYLCRISPR/Cas9 Pubi-H 环状质粒** |
| 实际骨架 | `pYLCRISPR/Cas9 Pubi-H`，17,619 bp |
| 最终质粒长度 | 18,437–18,439 bp |
| 独立复核 | **660 / 660 PASS**（44 质粒 × 15 类检查） |
| 最终 BsaI 位点 | 0（44/44） |
| 黏端审计 | 44/44 PASS；88/88 正式 guide 与设计一致 |
| 只读审计 watchlist | T0 22 条 / T1 12 条 / T2 29 条 / clear 25 条 |
| T0 跨切口缺失 PCR | 44/44 基因可用（42 标准 ≤3 kb + 2 扩展 3–5 kb） |
| 测试 | 未提供数据文件：`90 passed, 32 skipped`；提供 `.dna`/质粒模板：`92 passed, 30 skipped` |

```mermaid
flowchart LR
  A["47 候选 / 94 guide 槽位"] --> B["Phase A 硬约束准入"]
  B --> C["44 基因 / 88 guide"]
  C --> D["Phase B 引物与表达盒"]
  D --> E["Pubi-H 骨架组装"]
  E --> F["44 环状质粒 / 660 项 PASS"]
  C --> G["只读 Fusion 审计"]
  G --> H["T0 / T1 watchlist"]
```

---

## 项目简介

水稻 SA 合成通路与抗病防御、逆境响应密切相关。本项目通过对候选转录因子进行 CRISPR/Cas9 敲除，构建 T0 突变体并开展表达/表型验证，从而筛选值得进一步功能研究的 SA 通路转录因子。

本仓库提供从候选基因到可合成质粒的完整设计流程：

1. **Phase A — 靶点设计与硬约束准入**：对 47 个候选 SA-TF（94 个 guide 槽位）进行全基因组靶点枚举、on-target/off-target 评分、bulge 风险评估、结构域与剪接体覆盖检查、内部 BsaI 硬过滤与双 guide 配对；
2. **Phase B — 引物与表达盒方案**：为正式纳入的基因生成 Method 2 重叠 PCR 引物、Golden Gate 位置引物、T0 扩增/测序引物、菌落 PCR 与酶切鉴定方案；
3. **实际骨架组装**：基于实际 `pYLCRISPR/Cas9 Pubi-H` 图谱，按 Zeng 2018 体系把两个 gRNA 表达盒组装进骨架，输出完整环状质粒 `.gb` / `.fasta` 文件；
4. **只读融合审计**：在不修改正式设计的前提下，用独立模型/注释做交叉审计，输出 T0/T1/T2 watchlist 供湿实验优先复核。

**设计原则**：安全性是准入条件，不是排序指标。结构域覆盖、脱靶阈值、Bulge 闸门、切点间距与内部 BsaI 过滤都是硬约束；宁可明确报告“无合格设计”，也不降低标准去凑满 47 × 2 矩阵。

---

## 设计方法摘要

### Phase A：硬约束准入

- **候选集**：47 个 SA-TF（Top-3 家族 36 个 + 其他家族高关联 11 个），94 个 guide 槽位；参考基因组 MSU release 7 / IRGSP-1.0（日本晴）。
- **On-target**：Doench Rule Set 2（RS2）与 DeepSpCas9 活性评分；按 DeepSpCas9 排序。
- **脱靶**：Doench 2016 CFD 全 PAM（≤4 错配）最大 CFD **≤ 0.6**；保留 0.7 fallback 定义但本次不降档；冗余双敲的预期共切单列 `cocut` 口径。
- **Bulge 闸门**：CRISPR-Bulge 五折 ONNX 集成模型，按 `0.9 / 0.5 / 0.8` 工程阈值输出 `pass / manual_review / hard_exclude`（试运行配置，不是已验证的生物学安全阈值）。
- **结构与剪接体**：Pfam/InterPro 蛋白空间合并结构域；`cov_mode=prefer` 覆盖全部注释异构体；严格域内优先。
- **内部 BsaI 硬过滤**：同时检查正向 `GGTCTC` 与反向互补 `GAGACC`，覆盖 protospacer、19/20 nt 表达 spacer、四种启动子（OsU3/OsU6a/OsU6b/OsU6c）的 promoter|spacer 跨边界、spacer+scaffold+terminator 与最终表达盒；命中即淘汰并留痕。
- **配对与坏靶**：每条基因 2 条 guide，切点间距 **≥ 50 bp**；过滤 GC 异常、多聚 T、与 scaffold 配对等坏靶。
- **状态机**：`approved / conditional / review_required / no_valid_design`；所有槽位保留 `recipient_validation_status=recipient_validation_pending`。

### Phase B：引物、表达盒与组装方案

- Method 2 重叠 PCR 引物（`gR-T#` / `U#-T#`）、Golden Gate 第二轮位置引物（`B-R/2`、`2/3`、`3/4`、`4/B-L` 等按 pYL 体系配对）；
- T0 判型扩增/测序引物（每靶点多对备选 + 内部测序引物）、菌落 PCR 与酶切鉴定方案、载体构建表；
- 典型全量产出：`build_plan.tsv` 88 行、`primers_order.tsv` 457 行、`amplicon_primers.tsv` 524 行；
- 载体/引物协议按 2018 发布版协议 + 项目现行约定：2 盒 `OsU6a(LacZ)—OsU6c`、4 盒 `OsU6a→OsU6c→OsU3→OsU6b`；不采用 2014-07-05 旧讲义 `U3—U6a` 布局。

### 实际骨架核对与组装

- 实际 `pYLCRISPR/Cas9 Pubi-H.dna`（17,619 bp；SHA256 `4b1dd9ed5721122c7c02d3d43f3ad4021bcde0bf6f8a1a8ac0ca27176eff3365`）已完成核对：
  - Golden Gate 克隆接口（BsaI B-L `GAGACC` @5222、B-R `GGTCTC` @5899、689 bp stuffer、黏端 `CGAG/CGGT`、侧翼 ±200 bp）与公开参考 KR029109.1 逐碱基一致；
  - 与参考存在 18 个编辑事件（净 +1,200 bp；碱基一致率 99.9269%，不含 gap），包括 1,199 bp 骨架插入、HygR p.A95S、CaMV 35S/ubi1 启动子变异及 ubi1 模糊碱基 N@17361；这些差异位于克隆接口之外，列为湿实验前核对项；
  - 44 个双盒构建 / 88 条 guide 全部兼容。
- 以实际骨架组装：44/44 基因、88/88 表达盒全部成功；最终质粒长度 18,437–18,439 bp；最终 BsaI=0；660 项独立复核全部 PASS；Potapov 黏端审计 44/44 PASS；88/88 正式 guide 一致。

### 只读 fusion audit 增强层

在不修改正式集合与任何硬约束的前提下，融合其他独立 MVP 中经过验证的审计/QC 组件：

| 模块 | 贡献来源 | 功能 |
|---|---|---|
| `fusion/bcfd.py` | [@May-597](https://github.com/May-597) | 全基因组 bulge（1–2 nt，≤4 错配，NGG，双链）穷举扫描 + 透明 bCFD 评分；区域 brute-force 交叉核查 |
| `fusion/thermo_bulge.py` | [@Aleph31](https://github.com/Aleph31) | CRISPRoff/uCRISPR R-loop 热力学 bulge 第二模型（NGG+NAG+NGA；只读会签） |
| `fusion/isoform.py` | [@Aleph31](https://github.com/Aleph31) | RAP-DB 2026 / Ensembl Plants 57 / PRJDB13649 剪接体一致性与表达加权覆盖审计 |
| `fusion/genotyping_qc.py` | [@Aleph31](https://github.com/Aleph31) | SantaLucia NN Tm、全长反平行发夹、3′-锚定自/异二聚体 QC |
| `fusion/protocol_compat.py` | [@May-597](https://github.com/May-597) + [@why666-big](https://github.com/why666-big) | 2014 说明书 `U3–U6a` vs 现行 `OsU6a–OsU6c` 启动子布局兼容性对比（信息性） |
| `fusion/backbone_verify.py` | [@Yusuke-Ishida1031](https://github.com/Yusuke-Ishida1031) | SnapGene `.dna`/FASTA 解析、与 KR029109 精确差异、Golden Gate 接口与 Phase B 兼容性核对 |
| `fusion/vector_assembler.py` | [@Aleph31](https://github.com/Aleph31) | Zeng 2018 Method-2 + BsaI Golden Gate 完整环状质粒组装；支持自定义骨架图谱；Biopython 独立复核 |
| `fusion/spanning_pcr.py` | [@Yusuke-Ishida1031](https://github.com/Yusuke-Ishida1031) | 基于既有 Phase B `amplicon_primers.tsv` 的 T0 跨切口缺失 PCR 方案（不新设计引物） |
| `fusion/run_fusion_audit.py` | [@Yusuke-Ishida1031](https://github.com/Yusuke-Ishida1031) | 统一 CLI：`--steps bcfd,thermo_bulge,isoform,genotyping,protocol,spanning_pcr,consensus` |

**最新审计结果（88 条正式 guide / 524 行引物）**：

- bCFD：46 pass / 30 watch / 12 fail（>0.6），最高 0.7828；
- 热力学 bulge：45 pass / 32 watch（0.25–0.60）/ 11 high（≥0.60），最高 0.9933；
- 双模型 consensus：T0 22 条（dual_high 1：`LOC_Os12g37415 g2`；single_high 21）、T1 12 条（dual_watch 10；RAP-DB discordant 2）、T2 29 条、clear 25 条；
- RAP-DB 剪接体：4 条 discordant（`LOC_Os03g08490 g1/g2`、`LOC_Os09g24820 g1/g2`）；Ensembl 非 constitutive/覆盖<1 共 15 条；
- 引物热力学 QC：524 行中 36 行带提示（30 行 `|ΔTm_NN|>4°C`、6 行二聚体、0 行 Tm 越界/发夹）；
- T0 跨切口缺失 PCR：44/44 基因 ready（42 标准 ≤3000 bp；2 扩展 3001–5000 bp：`LOC_Os01g39330` 3548 bp、`LOC_Os11g29870` 3382 bp）。

> 以上均为只读 watchlist 信号，不自动改写正式 44 基因 / 88 guide，不自动拒绝或替换；湿实验阶段建议优先复核 T0/T1 与 36 行引物 QC 提示。详见 [结果总览](docs/results.md)。

---

## 最终决策：为什么是 44 而不是 47

- **排除（3 个 `no_valid_design`）**：
  - `LOC_Os02g45054`（OsIDD4/SID1）：所有域内候选均超过 0.6/0.7 脱靶筛选阈值；不降低 0.7 阈值；
  - `LOC_Os03g20310`（OsTGA3）：无配对同时满足严格域内 + 切点间距 ≥50 bp + 可接受活性；49 bp 间距替代与低活性替代均不接受；
  - `LOC_Os11g02480`（OsWRKY46）：fallback guide 均位于 WRKY 结构域外；候选序列对 `LOC_Os12g02420` 存在旁系 1-mismatch + 高风险 bulge。
- **条件批准（3 个）**：`LOC_Os02g03960`、`LOC_Os11g02520`、`LOC_Os12g02440` 保留为已纳入 Phase B 的辅助设计，`conditional` 标注与 caveat 不变。
- 最终账本：94 槽位 = `approved 85 / conditional 3 / no_valid_design 6`；47 基因 = `approved 41 / conditional 3 / no_valid_design 3`；正式 Phase B 为 44 基因 / 88 条 guide。

> **与 [@Aleph31](https://github.com/Aleph31) 的 Pro V2 47 基因候选池的关系**：该扩展版本覆盖更广、工程交付完整，但重新纳入了本次排除的 3 个基因，并存在 17/45 框内删除（含超大片段或结构域损失）、部分基因域外切点、独立 bCFD 仍有非共敲 >0.6 信号等问题。因此它保留为**候选升级池**，不并入本次正式集合；未来若做 v5 扩展，需要逐项人工审批。

---

## 仓库结构

```text
Rice-SA-TF/
├── README.md                          # 项目主页（本文件）
├── docs/                              # 公共文档
│   ├── README.md                      # 文档中心
│   ├── design.md                      # 设计方法、硬约束与状态机
│   ├── results.md                     # 最终结果、审计与 watchlist
│   ├── backbone.md                    # 实际骨架核对与载体组装
│   ├── usage.md                       # 环境、数据、命令与输出说明
│   └── contributions.md               # 团队贡献与模块来源
├── run_pipeline.py                    # 全流程入口
├── config/config.yaml                 # 项目配置
├── environment/environment.yaml       # 运行环境
├── input/target_genes.csv             # 9 个 SA 通路靶基因
├── workflow/Snakefile                 # Snakemake 工作流（模块 0–8）
├── modules/
│   ├── common/                        # 公共读取/配置/日志/快照工具
│   ├── gene_annotation/               # Module 1 基因注释
│   ├── promoter/                      # Module 2 启动子
│   ├── motif/                         # Module 3 motif 分析
│   ├── expression/                    # Module 4 表达证据
│   ├── integration/                   # Module 5 证据整合
│   ├── report/                        # Module 6 报告与质控
│   ├── phylogeny/                     # Module 7 系统发育
│   ├── homology/                      # Module 8 同源扫描
│   └── crispr/                        # 主干 CRISPR 算法
│       ├── design_targets.py          # Phase A：靶点枚举/评分/脱靶/准入
│       ├── design_primers.py          # Phase B：引物/表达盒/组装方案
│       ├── design_coknock.py          # 双基因共敲 4 盒载体
│       ├── design_high_assoc.py       # 高关联单基因 2 盒载体
│       ├── design_other_family.py     # 其他家族高关联载体
│       ├── bsai_filter.py             # 内部 BsaI 位点硬过滤（含跨边界）
│       ├── on_target.py / on_target_deep.py   # RS2 / DeepSpCas9
│       ├── off_target.py / bulge_scan.py / bulge_risk_audit.py / crispr_bulge_model.py
│       ├── safety_gate.py / phaseB_audit.py / *reconciliation* / vfinal3r1_* 审计与复审脚本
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
│       └── data/                      # 公开模型/权重（CFD、RS2、DeepSpCas9、CRISPR-Bulge）
└── tests/
    ├── test_core.py
    ├── test_crispr.py                 # 主干检查（未提供数据文件时数据依赖项自动 skip）
    ├── test_fusion.py                 # fusion audit 单元测试
    ├── test_backbone_verify.py        # 实际骨架核对测试
    ├── test_vector_assembler.py       # 载体组装器测试
    ├── test_final_fusion.py           # thermo_bulge / spanning_pcr / consensus 测试
    ├── test_tf_family_members.py
    └── data/azimuth_1000guides.csv
```

> 本仓库只保留方法与算法代码、配置、测试、环境与文档；参考数据库、运行结果、实验文档与质粒数据文件不随仓库分发。

---

## 快速开始

### 环境

- 基础环境见 `Rice-SA-TF/environment/environment.yaml`（Python 3.11、numpy、scipy、pandas、matplotlib、pyyaml、snakemake、biopython 等）。
- `deepspcas9.onnx` 与 `crispr_bulge/*.onnx` 为纯 NumPy 推理，不需要 GPU。
- `fusion/vector_assembler.py` 需要 `biopython`。
- 可选：CRISOT（`crisot_score.py` 与 `candidate_crisot_screen.py` 需要 `--crisot-dir` 指向自行准备的官方 CRISOT 副本）。

### 测试

```bash
# 在仓库根目录执行；未提供数据文件时依赖结果文件的测试自动 skip
python -m pytest Rice-SA-TF/tests -q
# 未提供数据文件：90 passed, 32 skipped
# 提供 .dna / 质粒模板时：92 passed, 30 skipped
```

### 常用入口

```bash
# 1) Phase A 靶点设计（Top-3 家族）
python Rice-SA-TF/modules/crispr/design_targets.py --families "WRKY,AP2/ERF,bZIP"

# 2) Phase B 引物与组装方案
python Rice-SA-TF/modules/crispr/design_primers.py \
  --guides-tsv <guides_selected.tsv> \
  --out-dir <phaseB_out_dir> --flank 1000

# 3) 双基因共敲 / 高关联载体 / 其他家族
python Rice-SA-TF/modules/crispr/design_coknock.py
python Rice-SA-TF/modules/crispr/design_high_assoc.py
python Rice-SA-TF/modules/crispr/design_other_family.py --skip-phasea

# 4) 审计与复审（按需）
python Rice-SA-TF/modules/crispr/audit_results.py
python Rice-SA-TF/modules/crispr/phaseB_audit.py

# 5) 只读 fusion audit
python Rice-SA-TF/modules/crispr/fusion/run_fusion_audit.py \
  --rice-root <data-root> \
  --guides-tsv <formal-guides.tsv> \
  --amplicon-tsv <amplicon-primers.tsv> \
  --out-dir <out-dir> \
  --steps bcfd,thermo_bulge,isoform,genotyping,protocol,spanning_pcr,consensus \
  --workers 8

# 6) 实际骨架图谱核对
python Rice-SA-TF/modules/crispr/fusion/backbone_verify.py \
  --backbone-dna <pYLCRISPR_Cas9Pubi-H.dna> \
  --reference-fasta <reference-backbone.fasta> \
  --build-plan <build_plan.tsv> \
  --guides-tsv <formal-guides.tsv> \
  --out-dir <out-dir>

# 7) 实际骨架载体组装
python Rice-SA-TF/modules/crispr/fusion/vector_assembler.py \
  --backbone-dna <pYLCRISPR_Cas9Pubi-H.dna> \
  --plasmid-dir <plasmid-templates-dir> \
  --build-plan <build_plan.tsv> \
  --guides-tsv <formal-guides.tsv> \
  --out-dir <out-dir>
```

更完整的参数、数据目录与输出文件说明见 [使用与复现](docs/usage.md)。

---

## 文档

| 文档 | 内容 |
|---|---|
| [设计方法](docs/design.md) | Phase A/B 设计逻辑、硬约束、状态机、实际骨架组装与 fusion audit 架构 |
| [结果总览](docs/results.md) | 47 → 44 基因/88 guide 结果、排除与条件批准、T0/T1 watchlist、审计数字 |
| [实际骨架与组装](docs/backbone.md) | Pubi-H 骨架核对、与 KR029109 差异、44 个质粒组装与 660 项复核 |
| [使用与复现](docs/usage.md) | 环境安装、数据布局、命令行入口、输出文件与测试说明 |
| [团队贡献](docs/contributions.md) | 5 位成员的贡献、模块归属与评审结论 |
| [文档中心](docs/README.md) | 所有文档的入口与阅读顺序 |

---

## 团队贡献

本项目由团队 5 位成员在各自分支上独立提交 MVP，再按“安全硬约束优先、可审计、可复现”的标准评审并融合。正式版本以 [@Yusuke-Ishida1031](https://github.com/Yusuke-Ishida1031) 的 `vfinal3_revision1` / `vfinal4_final` 为主干，吸收其他成员经过独立验证的组件。

| 成员 | 核心贡献 | 已并入正式发布的组件 |
|---|---|---|
| **[@Yusuke-Ishida1031](https://github.com/Yusuke-Ishida1031)**（正式主干） | 47 基因 Phase A 全量设计；硬约束准入（DeepSpCas9、CFD≤0.6、CRISPR-Bulge、结构域/剪接体、切距≥50 bp、内部 BsaI 硬过滤）；状态机与 D01–D17 决策账本；Phase B 引物/表达盒/组装方案；最终发布整合 | 主干算法 `modules/crispr/`；`fusion/backbone_verify.py`；`fusion/spanning_pcr.py` 整合；`fusion/run_fusion_audit.py` 扩展 |
| **[@Aleph31](https://github.com/Aleph31)** | 全基因组 bulge 索引、CRISPRoff R-loop 热力学、RAP-DB/Ensembl/PRJDB13649 剪接体一致性、Zeng 2018 完整质粒组装、NN 热力学引物 QC；Pro V2 47 基因/45 载体扩展池 | `fusion/isoform.py`；`fusion/genotyping_qc.py`；`fusion/vector_assembler.py`；`fusion/thermo_bulge.py` |
| **[@May-597](https://github.com/May-597)** | 透明 bulge-extended CFD（bCFD）全基因组扫描、区域 brute-force 交叉核查、2014 说明书启动子布局规则；无缓存端到端重跑规范 | `fusion/bcfd.py`；`fusion/protocol_compat.py` 的 2014 布局规则来源 |
| **[@why666-big](https://github.com/why666-big)** | 共敲 guide 联合优化、24 种盒序穷举、说明书兼容启动子布局与分步构建手册 | `fusion/protocol_compat.py` 的说明书兼容布局口径；盒序优化列入后续路线图 |
| **[@liu-112](https://github.com/liu-112)** | 跨 guide 共同脱靶硬规则：不同 guide 对同一非预期切点均有 CFD≥0.2 命中即淘汰组合 | 列入后续共敲/多靶点 Phase B 复核路线图（尚未并入正式代码） |

详见 [团队贡献](docs/contributions.md)。

---

## 数据与可复现性

- 参考基因组（MSU release 7 / IRGSP-1.0）、RAP-DB 2026-02-05 注释、Ensembl Plants 57、PRJDB13649 表达数据、质粒模板与模型权重不随仓库分发；复现时请自备数据并通过命令行参数或 `config/config.yaml` 指向数据目录。
- 所有测试在缺少数据文件时会自动 skip 数据依赖项；纯方法代码测试无需外部数据库即可运行。
- 计算设计结果与实验数据请保存在 `results/`（已 gitignore），不要提交到主分支。
- 正式发布标签：`vfinal4_fusion_20261220`；对应 GitHub Release 可在仓库 Releases 页面查看。

---

## 边界与未决事项

- **受体材料验证**：所有槽位继续保留 `recipient_validation_status=recipient_validation_pending`；参考基因组不能替代真实受体材料序列。
- **骨架差异核对**：实际 Pubi-H 图谱与公开参考 KR029109.1 存在 18 个编辑事件（HygR p.A95S、1,199 bp 插入、ubi1 N@17361 等），虽位于 Golden Gate 克隆接口之外，仍需湿实验前核对。
- **BsaI 活性检测**：VP-7 保留为湿实验前置 SOP。
- **启动子布局确认**：现行约定为 `OsU6a–OsU6c`；若实物 kit 实际要求 2014 说明书 `OsU3–OsU6a` 布局，25/44 基因的 19/20 nt 规则会变化，需先确认再下单。
- **T0/T1 watchlist 与 36 行引物 QC 提示**：只读审计信号，建议在引物下单、T0 分型与测序时优先人工复核。
- **Pubi-B 骨架**：尚未提供实际图谱，当前仅完成 Pubi-H。
- 本仓库为计算设计与组装模拟结果，不替代湿实验验证；功能/表型为注释层面推断。

---

## 参考来源

- Doench JG, et al. Optimized sgRNA design to maximize activity and minimize off-target effects of CRISPR-Cas9. *Nature Biotechnology*, 2016. https://doi.org/10.1038/nbt.3437
- Kim HK, et al. DeepSpCas9: a deep learning model for predicting SpCas9 activity. *Nature Biotechnology*, 2019. https://doi.org/10.1038/s41587-019-0234-5
- Zeng D, et al. A streamlined CRISPR/Cas9 system for rice. *Molecular Plant*, 2018. https://doi.org/10.1016/j.molp.2018.03.010
- Rice Annotation Project Database (RAP-DB) 2026-02-05: https://rapdb.dna.affrc.go.jp/
- Ensembl Plants *Oryza sativa* IRGSP-1.0 release 57: https://plants.ensembl.org/Oryza_sativa/
- MSU Rice Genome Annotation Project release 7 / IRGSP-1.0
- Sugimoto N, et al. 1995; SantaLucia J. 1998（热力学 bulge 与引物 NN Tm 计算依据）
