# 骨架核对与载体组装

本文档说明骨架核对模块 `fusion/backbone_verify.py` 与载体组装模块 `fusion/vector_assembler.py` 的输入、检查项与输出。

## 1. 骨架核对（backbone_verify）

### 1.1 输入

| 参数 | 说明 |
|---|---|
| `--backbone-dna` | 实际骨架图谱（SnapGene `.dna` 或 FASTA） |
| `--reference-fasta`（可选） | 公开参考骨架 FASTA，用于差异核对 |
| `--build-plan`（可选） | Phase B `build_plan.tsv`，用于构建兼容性检查 |
| `--guides-tsv`（可选） | 正式 guide 表，用于 guide 一致性检查 |
| `--out-dir` | 输出目录 |

### 1.2 核对内容

- 解析 SnapGene `.dna` 的序列、feature、引物与元数据，或解析 FASTA；
- 与参考序列做环状旋转对齐，输出替换/插入/缺失等编辑事件与一致率；
- 核对 BsaI Golden Gate 接口：位点数量与位置、stuffer 长度与序列、黏端、侧翼序列；
- 检查项目引物结合位点（如 SP-L1/SP-R、Cas9 引物）是否保留；
- 检查骨架 CDS 序列与翻译（如 Cas9、HygR、KanR、pVS1 等）及模糊碱基；
- 用 `build_plan.tsv` / `guides_selected.tsv` 重算双盒构建兼容性与最终 BsaI 位点。

### 1.3 输出

| 文件 | 说明 |
|---|---|
| `backbone_verification_summary.json` | 骨架信息、接口、比较、引物、构建兼容性汇总 |
| `BACKBONE_VERIFICATION_REPORT.md` | 可读核对报告 |
| `backbone_sequence_variants.tsv` | 与参考序列的差异明细 |
| `backbone_features.tsv` | 骨架 feature 列表 |
| `backbone_primer_sites.tsv` | 引物结合位点核对 |
| `backbone_build_compat.tsv` | 构建兼容性明细 |
| `D07_BACKBONE_ADDENDUM.md` | 决策记录补充（如启用） |

总体状态示例：`CLONING_INTERFACE_IDENTICAL_DISCREPANCIES_OUTSIDE_INTERFACE` 或 `ALL_CONSTRUCTS_COMPATIBLE`（具体以实际输入为准）。

## 2. 载体组装（vector_assembler）

### 2.1 输入

| 参数 | 说明 |
|---|---|
| `--backbone-dna` | 实际骨架图谱（SnapGene `.dna` 或 FASTA） |
| `--plasmid-dir` | 启动子模板 FASTA 目录（用于构建 gRNA 表达盒） |
| `--build-plan` | Phase B `build_plan.tsv` |
| `--guides-tsv`（可选） | 正式 guide 表，用于逐条核对 |
| `--backbone-key` | 骨架 key（默认 `Pubi-H`，可自定义） |
| `--out-dir` | 输出目录 |

### 2.2 组装方法

- 按 Zeng 2018 Method-2 + BsaI Golden Gate 体系，将两个 gRNA 表达盒（`OsU6a` 与 `OsU6c`）插入骨架的 BsaI 位点之间；
- 支持自定义骨架图谱（SnapGene `.dna` 或 FASTA），自动把骨架 feature 转为 GenBank 注释；
- 用 Biopython 独立复核组装产物，并生成黏端、菌落 PCR、测序与酶切方案。

### 2.3 独立复核项

每个构建通常包含以下检查（具体项以实际输出为准）：

| 检查项 | 说明 |
|---|---|
| 长度匹配 | 最终质粒长度与预期一致 |
| BsaI 位点 | 最终质粒 BsaI 位点为 0 |
| 酶切位点 | AscI / MluI / SpeI 位点与条带符合预期 |
| 侧翼与引物位点 | 侧翼序列与 SP-L1/SP-R 等引物结合位点保留 |
| 表达盒完整性 | 各表达盒序列完整 |
| 骨架 CDS | 骨架功能元件 CDS 序列与翻译一致（如 Cas9、HygR、KanR、pVS1 等） |
| 黏端审计 | Potapov 黏端审计通过，无冲突/回文/串扰 |
| guide 一致 | 组装质粒中的 protospacer 与正式 guide 表一致 |

### 2.4 输出

| 文件 | 说明 |
|---|---|
| `vectors/<gene_id>_<backbone_key>.gb` | 完整环状质粒 GenBank 文件 |
| `vectors/<gene_id>_<backbone_key>.fasta` | 完整环状质粒 FASTA 序列 |
| `backbone_used.gb` | 本次组装使用的骨架注释 |
| `vector_assembly_summary.tsv` / `.json` | 组装汇总（长度、插入长度、BsaI、复核统计、状态） |
| `vector_assembly_verification.tsv` | 逐项复核记录（`check / status / detail`） |
| `overhang_audit.tsv` | 黏端审计 |
| `colony_pcr_plan.tsv` | 菌落 PCR 方案 |
| `sequencing_plan.tsv` | 测序方案 |
| `digest_plan.tsv` | 酶切鉴定方案 |

总体状态：全部构建通过时为 `ALL_CONSTRUCTS_ASSEMBLED_AND_VERIFIED`。

## 3. 使用示例

```bash
# 骨架核对
python Rice-SA-TF/modules/crispr/fusion/backbone_verify.py \
  --backbone-dna <backbone.dna> \
  --reference-fasta <reference.fasta> \
  --build-plan <build_plan.tsv> \
  --guides-tsv <formal-guides.tsv> \
  --out-dir <backbone_out_dir>

# 载体组装
python Rice-SA-TF/modules/crispr/fusion/vector_assembler.py \
  --backbone-dna <backbone.dna> \
  --plasmid-dir <plasmid-templates-dir> \
  --build-plan <build_plan.tsv> \
  --guides-tsv <formal-guides.tsv> \
  --out-dir <vector_out_dir>
```

## 4. 注意事项

- `--plasmid-dir` 需要提供启动子模板 FASTA；模板序列不随仓库分发。
- 骨架图谱与参考序列可能存在差异；差异位点与 BsaI 活性需结合湿实验核对。
- 组装与复核为计算模拟，不替代湿实验验证。
