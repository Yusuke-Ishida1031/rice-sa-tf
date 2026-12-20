# 使用与复现

本文档说明环境安装、数据目录、命令行入口、输出文件与测试方式。所有路径占位符（如 `<data-root>`）请替换为实际路径。

## 1. 环境要求

- Python 3.11+；
- 基础依赖见 `Rice-SA-TF/environment/environment.yaml`：numpy、scipy、pandas、matplotlib、pyyaml、snakemake、biopython 等；
- `deepspcas9.onnx` 与 `crispr_bulge/*.onnx` 为纯 NumPy 推理，不需要 GPU；
- `fusion/vector_assembler.py` 需要 `biopython`；
- 可选：CRISOT（`crisot_score.py` 与 `candidate_crisot_screen.py` 需要 `--crisot-dir` 指向自行准备的官方 CRISOT 副本）。

```bash
# 示例：创建环境
conda env create -f Rice-SA-TF/environment/environment.yaml
conda activate rice-sa-tf
```

## 2. 数据目录

仓库只保留代码与文档；运行所需的数据请自备，并通过命令行参数或 `Rice-SA-TF/config/config.yaml` 指向数据目录。常见数据包括：

| 数据 | 用途 |
|---|---|
| 参考基因组 FASTA（MSU release 7 / IRGSP-1.0） | Phase A 靶点枚举、脱靶/bulge 扫描、T0 跨切口 PCR |
| 基因/转录本注释（MSU7、RAP-DB 2026-02-05、Ensembl Plants 57） | 候选基因、结构域、剪接体一致性审计 |
| 表达数据（PRJDB13649） | 表达加权异构体覆盖审计 |
| 模型权重 | 仓库 `Rice-SA-TF/modules/crispr/data/` 已包含 CFD、RS2、DeepSpCas9、CRISPR-Bulge 等公开模型/权重 |
| 质粒模板 FASTA | `vector_assembler.py` 组装表达盒（KR029103/105/107/108 等公开质粒序列） |
| 实际骨架图谱 | `backbone_verify.py` / `vector_assembler.py`（SnapGene `.dna` 或 FASTA） |

> 参考数据库、运行结果、质粒数据文件不随仓库分发；`results/`、`database/`、`logs/` 已在 `.gitignore` 中屏蔽。

## 3. 命令行入口

### 3.1 Phase A：靶点设计

```bash
python Rice-SA-TF/modules/crispr/design_targets.py --families "WRKY,AP2/ERF,bZIP"
```

输出包括候选 guide 评分、脱靶、bulge 闸门、结构域/剪接体覆盖与槽位状态等结果。

### 3.2 Phase B：引物与组装方案

```bash
python Rice-SA-TF/modules/crispr/design_primers.py \
  --guides-tsv <guides_selected.tsv> \
  --out-dir <phaseB_out_dir> --flank 1000
```

其他入口：

```bash
python Rice-SA-TF/modules/crispr/design_coknock.py
python Rice-SA-TF/modules/crispr/design_high_assoc.py
python Rice-SA-TF/modules/crispr/design_other_family.py --skip-phasea
```

### 3.3 审计与复审

```bash
python Rice-SA-TF/modules/crispr/audit_results.py
python Rice-SA-TF/modules/crispr/phaseB_audit.py
```

### 3.4 只读 fusion audit

```bash
python Rice-SA-TF/modules/crispr/fusion/run_fusion_audit.py \
  --rice-root <data-root> \
  --guides-tsv <formal-guides.tsv> \
  --amplicon-tsv <amplicon-primers.tsv> \
  --out-dir <out-dir> \
  --steps bcfd,thermo_bulge,isoform,genotyping,protocol,spanning_pcr,consensus \
  --workers 8
```

步骤可按需选择；所有输出写入 `--out-dir`，不修改输入文件。

### 3.5 实际骨架核对

```bash
python Rice-SA-TF/modules/crispr/fusion/backbone_verify.py \
  --backbone-dna <pYLCRISPR_Cas9Pubi-H.dna> \
  --reference-fasta <reference-backbone.fasta> \
  --build-plan <build_plan.tsv> \
  --guides-tsv <formal-guides.tsv> \
  --out-dir <out-dir>
```

### 3.6 实际骨架载体组装

```bash
python Rice-SA-TF/modules/crispr/fusion/vector_assembler.py \
  --backbone-dna <pYLCRISPR_Cas9Pubi-H.dna> \
  --plasmid-dir <plasmid-templates-dir> \
  --build-plan <build_plan.tsv> \
  --guides-tsv <formal-guides.tsv> \
  --out-dir <out-dir>
```

## 4. 输出文件说明

### 4.1 Phase B

| 文件 | 说明 |
|---|---|
| `build_plan.tsv` | 每个表达盒的构建方案（启动子、protospacer、引物、退火温度等） |
| `primers_order.tsv` | 引物订单明细 |
| `amplicon_primers.tsv` | T0 扩增/测序引物（含多对备选） |

### 4.2 fusion audit

| 文件 | 说明 |
|---|---|
| `bcfd_guide_audit.tsv` | 88 条 guide 的 bCFD 全基因组扫描结果 |
| `thermo_bulge_guide_audit.tsv` | 热力学 bulge 第二模型结果 |
| `isoform_concordance_audit.tsv` | RAP-DB / Ensembl / 表达加权覆盖审计 |
| `genotyping_qc_details.tsv` / `genotyping_qc_summary.tsv` | 引物 NN Tm、发夹、二聚体 QC |
| `protocol_promoter_compare.tsv` | 2014 说明书 vs 现行启动子布局对比（信息性） |
| `t0_spanning_deletion_plan.tsv` | 44 基因 T0 跨切口缺失 PCR 方案 |
| `final_guide_audit.tsv` | 双模型 bulge + RAP-DB 剪接体 consensus 分层 |
| `fusion_audit_summary.json` | 汇总指标与运行信息 |

### 4.3 实际骨架与组装

| 文件 | 说明 |
|---|---|
| `vector_assembly_summary.tsv` / `.json` | 44 个质粒的组装汇总 |
| `vector_assembly_verification.tsv` | 660 项逐项复核记录 |
| `overhang_audit.tsv` | Potapov 黏端审计 |
| `colony_pcr_plan.tsv` / `sequencing_plan.tsv` / `digest_plan.tsv` | 菌落 PCR、测序与酶切方案 |
| `vectors/*.gb` / `*.fasta` | 44 个最终环状质粒文件 |
| `backbone_used.gb` | 本次组装使用的实际骨架注释 |

## 5. 测试

```bash
# 在仓库根目录执行；未提供数据文件时依赖结果文件的测试自动 skip
python -m pytest Rice-SA-TF/tests -q
# 未提供数据文件：90 passed, 32 skipped
# 提供 .dna / 质粒模板时：92 passed, 30 skipped
```

测试覆盖：

- `test_core.py`：公共工具与基础模块；
- `test_crispr.py`：主干 CRISPR 算法（数据依赖项自动 skip）；
- `test_fusion.py`：bCFD、isoform、genotyping QC、protocol 对比；
- `test_backbone_verify.py`：SnapGene `.dna`/FASTA 解析与骨架核对；
- `test_vector_assembler.py`：完整环状质粒组装与独立复核；
- `test_final_fusion.py`：thermo_bulge、spanning_pcr、consensus 分层。

## 6. 常见问题

**Q：为什么运行 fusion audit 时某些步骤被 skip？**
A：对应数据文件缺失（如参考基因组、RAP-DB/Ensembl 注释或表达矩阵）时，该步骤返回 `skipped`，不影响其他步骤。

**Q：为什么测试有 skipped？**
A：依赖本地数据文件的测试在缺少数据时会自动 skip；纯方法代码测试无需外部数据库即可运行。

**Q：会修改正式 guide 集合吗？**
A：不会。fusion audit、backbone_verify、vector_assembler 均为只读审计/模拟，不修改正式 44 基因 / 88 guide 或 Phase B 引物。

**Q：如何复现 44 个质粒？**
A：准备实际骨架 `.dna`、4 个启动子模板 FASTA、`build_plan.tsv` 与正式 guide 表，运行 `vector_assembler.py` 即可；预期输出 `ALL_CONSTRUCTS_ASSEMBLED_AND_VERIFIED`、44 个质粒、660/660 PASS。
