# 使用与复现

本文档说明环境安装、数据准备、命令行入口、输出文件与测试方式。所有路径占位符（如 `<data-root>`）请替换为实际路径。

## 1. 环境要求

- Python 3.11+；
- 基础依赖见 `Rice-SA-TF/environment/environment.yaml`：numpy、scipy、pandas、matplotlib、pyyaml、snakemake、biopython 等；
- `crispr_bulge/*.onnx` 为纯 NumPy 推理，不需要 GPU；DeepSpCas9 权重不随仓库分发，需自行从 DeepGE 下载页获取官方归档并用 `convert_deepspcas9_onnx.py` 本地转换为 `deepspcas9.onnx`（见 `on_target_deep.py` 说明）；
- `fusion/vector_assembler.py` 需要 `biopython`；
- 可选：CRISOT（`crisot_score.py` 与 `candidate_crisot_screen.py` 需要 `--crisot-dir` 指向自行准备的官方 CRISOT 副本）。

```bash
conda env create -f Rice-SA-TF/environment/environment.yaml
conda activate rice-sa-tf
```

## 2. 数据准备

仓库只保留代码与文档；运行所需数据请自备，并通过命令行参数或 `Rice-SA-TF/config/config.yaml` 指定。常见数据包括：

| 数据 | 用途 |
|---|---|
| 参考基因组 FASTA（如 MSU release 7 / IRGSP-1.0） | Phase A 靶点枚举、脱靶/bulge 扫描、T0 跨切口 PCR |
| 基因/转录本注释（MSU7、RAP-DB、Ensembl） | 基因结构、结构域、剪接体一致性审计 |
| 表达数据（如 PRJDB13649） | 表达加权异构体覆盖审计 |
| 蛋白结构域注释（Pfam/InterPro） | 结构域覆盖筛选 |
| 候选/同源表（可选） | 自定义候选池或旁系映射 |
| 模型权重 | 仓库 `Rice-SA-TF/modules/crispr/data/` 已包含 CFD、RS2、CRISPR-Bulge 等公开模型/权重；DeepSpCas9 权重需自行本地转换 |
| 质粒模板 FASTA | `vector_assembler.py` 构建 gRNA 表达盒 |
| 骨架图谱（SnapGene `.dna` 或 FASTA） | `backbone_verify.py` / `vector_assembler.py` |

> 参考数据库、运行结果、质粒数据文件不随仓库分发；`results/`、`database/`、`logs/` 已在 `.gitignore` 中屏蔽。

## 3. 命令行入口

### 3.1 Phase A：靶点设计

```bash
python Rice-SA-TF/modules/crispr/design_targets.py \
  --families "WRKY,AP2/ERF,bZIP" \
  --out-dir <phaseA_out_dir>
```

常用参数：

| 参数 | 说明 |
|---|---|
| `--families` | 目标 TF 家族列表（逗号分隔） |
| `--candidates-tsv` | 自定义候选基因表（可选） |
| `--homologs-tsv` | 自定义同源/旁系表（可选） |
| `--out-dir` | 输出目录 |
| `--cov-mode` | 异构体覆盖模式：`off / prefer / strict` |
| `--ot-key` | on-target 排序键：`rs2 / deepspcas9` |
| `--bulge-gate` | 启用 bulge 闸门 |
| `--bulge-hard-prob` / `--bulge-med-prob` / `--bulge-fold-min` | bulge 闸门阈值参数 |

### 3.2 Phase B：引物与组装方案

```bash
python Rice-SA-TF/modules/crispr/design_primers.py \
  --guides-tsv <guides_selected.tsv> \
  --out-dir <phaseB_out_dir> \
  --flank 1000
```

其他入口：

```bash
python Rice-SA-TF/modules/crispr/design_coknock.py
python Rice-SA-TF/modules/crispr/design_high_assoc.py
python Rice-SA-TF/modules/crispr/design_other_family.py --skip-phasea --flank 1000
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
  --out-dir <fusion_out_dir> \
  --steps bcfd,thermo_bulge,isoform,genotyping,protocol,spanning_pcr,consensus \
  --workers 8
```

可选参数：`--genome-fasta`、`--rap-msu`、`--rap-gtf`、`--ensembl-gff`、`--expr-csv`、`--thermo-max-mm`、`--limit`。某步骤缺少数据文件时返回 `skipped`，不影响其他步骤。

### 3.5 骨架核对

```bash
python Rice-SA-TF/modules/crispr/fusion/backbone_verify.py \
  --backbone-dna <backbone.dna> \
  --reference-fasta <reference.fasta> \
  --build-plan <build_plan.tsv> \
  --guides-tsv <formal-guides.tsv> \
  --out-dir <backbone_out_dir>
```

### 3.6 载体组装

```bash
python Rice-SA-TF/modules/crispr/fusion/vector_assembler.py \
  --backbone-dna <backbone.dna> \
  --plasmid-dir <plasmid-templates-dir> \
  --build-plan <build_plan.tsv> \
  --guides-tsv <formal-guides.tsv> \
  --out-dir <vector_out_dir>
```

## 4. 输出文件

完整输出目录结构与字段说明见 [输入与输出](outputs.md)。核心文件：

| 阶段 | 文件 | 说明 |
|---|---|---|
| Phase A | `guides_selected.tsv` | 入选 guide（供 Phase B 使用） |
| Phase A | `guides_all_scored.tsv.gz` | 所有枚举靶点及评分 |
| Phase B | `build_plan.tsv` | 每个表达盒的构建方案 |
| Phase B | `primers_order.tsv` | 引物订单明细 |
| Phase B | `amplicon_primers.tsv` | T0 扩增/测序引物 |
| fusion audit | `final_guide_audit.tsv` | 双模型 + 剪接体 consensus 分层 |
| fusion audit | `t0_spanning_deletion_plan.tsv` | T0 跨切口缺失 PCR 方案 |
| 载体组装 | `vectors/*.gb` / `*.fasta` | 完整环状质粒文件 |
| 载体组装 | `vector_assembly_verification.tsv` | 逐项独立复核记录 |

## 5. 测试

```bash
# 在仓库根目录执行；未提供数据文件时依赖结果的测试自动 skip
python -m pytest Rice-SA-TF/tests -q
```

可选集成测试通过环境变量启用：

| 环境变量 | 用途 |
|---|---|
| `RICE_SA_BACKBONE_DNA` | 实际骨架 `.dna` 路径 |
| `RICE_SA_REFERENCE_FASTA` | 参考骨架 FASTA 路径（backbone_verify 集成测试） |
| `RICE_SA_PLASMID_DIR` | 启动子模板 FASTA 目录（vector_assembler 集成测试） |

未设置这些变量或文件不存在时，对应集成测试自动 skip。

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
A：依赖本地数据文件或环境变量的测试在缺少数据时会自动 skip；纯方法代码测试无需外部数据库即可运行。

**Q：会修改正式 guide 集合吗？**
A：不会。fusion audit、backbone_verify、vector_assembler 均为只读审计/模拟，不修改输入文件或既有正式设计。

**Q：如何复现载体组装？**
A：准备骨架 `.dna`/FASTA、启动子模板 FASTA 目录、`build_plan.tsv` 与正式 guide 表，运行 `vector_assembler.py`；预期输出 `ALL_CONSTRUCTS_ASSEMBLED_AND_VERIFIED` 以及每个构建的 `.gb` / `.fasta` 与复核表。
