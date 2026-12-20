# 实际骨架与载体组装

本文档说明实际 `pYLCRISPR/Cas9 Pubi-H` 骨架的核对结果、与公开参考的差异，以及 44 个双盒载体的组装与独立复核。

## 1. 实际骨架基本信息

| 项目 | 值 |
|---|---|
| 文件 | `pYLCRISPR Cas9Pubi-H.dna`（SnapGene 二进制） |
| 长度 | 17,619 bp |
| GC 含量 | 52.432% |
| SHA256 | `4b1dd9ed5721122c7c02d3d43f3ad4021bcde0bf6f8a1a8ac0ca27176eff3365` |
| 公开参考 | GenBank KR029109.1（16,419 bp） |
| 核对结论 | Golden Gate 克隆接口与参考一致；差异位于接口之外 |

## 2. Golden Gate 克隆接口核对

| 元件 | 结果 |
|---|---|
| BsaI 位点 | 恰好 2 个：B-L `GAGACC` @5222，B-R `GGTCTC` @5899 |
| stuffer | 689 bp，与参考逐碱基一致 |
| 黏端 | `CGAG` / `CGGT`，与 Phase B 构建要求一致 |
| 侧翼序列 | ±200 bp 与参考一致 |
| 引物结合位点 | SP-L1、SP-R、Cas9-f/r 保留 |
| Phase B 兼容性 | 44 基因 / 88 盒全部兼容；最终质粒 BsaI = 0 |
| 模拟质粒长度 | 18,437–18,439 bp |

## 3. 与公开参考 KR029109.1 的差异

实际骨架与参考序列相比：

- 18 个编辑事件：6 个替换、7 个插入（共 1,206 bp）、5 个缺失（共 6 bp）；
- 净长度变化：**+1,200 bp**；
- 碱基一致率：**99.9269%**（16,407 / 16,419，不含 gap）；
- 全长一致率：93.0894%（16,407 / 17,625，含 1,199 bp 插入空位列）。

重点差异：

| 差异 | 位置/说明 |
|---|---|
| 1,199 bp 未注释骨架插入 | 位于 pCAMBIA 骨架区，在 T-DNA 与克隆模块之外 |
| HygR p.A95S | 参考 1060 / 实际骨架 14877（nt 283 G>T） |
| CaMV 35S promoter 及相邻区 | 4 个变异 |
| ubi1 promoter | 3 个变异，含模糊碱基 N@17361；Cas9 CDS 区间 0 差异 |
| pVS1 RepA/骨架 | 若干 indel/SNP（如 pVS1 RepA +G @8725） |

这些差异不落在 Golden Gate 克隆接口内，因此不影响 44 个双盒构建的兼容性；但它们属于湿实验前需要核对的实际图谱差异。

## 4. 44 个载体组装结果

组装方法：Zeng 2018 Method-2 + BsaI Golden Gate；每个基因两个表达盒，分别由 `OsU6a` 与 `OsU6c` 驱动。

| 指标 | 结果 |
|---|---|
| 基因数 | 44 / 44 |
| 表达盒数 | 88 / 88 |
| 最终质粒长度 | 18,437–18,439 bp |
| 长度分布 | 18,437 bp × 7；18,438 bp × 16；18,439 bp × 21 |
| 插入片段长度 | 1,511–1,513 bp |
| 最终 BsaI 位点 | 0（44/44） |
| 独立复核 | 660 / 660 PASS |
| 黏端审计 | 44/44 PASS |
| 正式 guide 一致 | 88 / 88，0 mismatch |
| 总体状态 | `ALL_CONSTRUCTS_ASSEMBLED_AND_VERIFIED` |

### 4.1 每个质粒的 15 类复核

每个质粒检查 15 项，44 个质粒共 660 项，全部 PASS：

| 检查项 | 说明 |
|---|---|
| `length_match` | 最终质粒长度与预期一致 |
| `zero_bsai` | 最终质粒 BsaI 位点为 0 |
| `asci_digest` | AscI 酶切位点/条带符合预期 |
| `mlui_digest` | MluI 酶切位点/条带符合预期 |
| `spei_sites` | SpeI 位点符合预期 |
| `flanking_seq_primers` | 侧翼序列与 SP-L1/SP-R 引物结合位点保留 |
| `cassette_1_intact` | 表达盒 1 完整 |
| `cassette_2_intact` | 表达盒 2 完整 |
| `backbone_CDS_SV40 NLS` | 骨架 CDS：SV40 NLS 序列/翻译一致 |
| `backbone_CDS_Cas9` | 骨架 CDS：Cas9 序列/翻译一致 |
| `backbone_CDS_nucleoplasmin NLS` | 骨架 CDS：nucleoplasmin NLS 一致 |
| `backbone_CDS_pVS1 StaA` | 骨架 CDS：pVS1 StaA 一致 |
| `backbone_CDS_pVS1 RepA` | 骨架 CDS：pVS1 RepA 一致 |
| `backbone_CDS_KanR` | 骨架 CDS：KanR 一致 |
| `backbone_CDS_HygR` | 骨架 CDS：HygR 一致 |

### 4.2 质粒文件命名

- `<基因ID>_Pubi_H.gb`：GenBank 格式，可用 SnapGene 打开查看注释、表达盒与酶切位点；
- `<基因ID>_Pubi_H.fasta`：FASTA 序列，可用于序列比对或合成订单核对。

## 5. 复现命令

```bash
# 骨架图谱核对
python Rice-SA-TF/modules/crispr/fusion/backbone_verify.py \
  --backbone-dna <pYLCRISPR_Cas9Pubi-H.dna> \
  --reference-fasta <reference-backbone.fasta> \
  --build-plan <build_plan.tsv> \
  --guides-tsv <formal-guides.tsv> \
  --out-dir <out-dir>

# 实际骨架载体组装
python Rice-SA-TF/modules/crispr/fusion/vector_assembler.py \
  --backbone-dna <pYLCRISPR_Cas9Pubi-H.dna> \
  --plasmid-dir <plasmid-templates-dir> \
  --build-plan <build_plan.tsv> \
  --guides-tsv <formal-guides.tsv> \
  --out-dir <out-dir>
```

其中 `--plasmid-dir` 需要 4 个启动子模板 FASTA（KR029103/105/107/108 等公开质粒序列，不随代码仓库分发）。

## 6. 边界与湿实验前检查

- **骨架差异核对**：HygR p.A95S、1,199 bp 插入、ubi1 N@17361、CaMV 35S/ubi1 变异需结合实测确认。
- **BsaI 活性检测**：VP-7 保留为湿实验前置 SOP。
- **Pubi-B 骨架**：尚未提供实际图谱，当前只完成 Pubi-H。
- **受体材料**：`recipient_validation_pending` 不变。
- 本页为计算组装与序列级复核，不替代湿实验验证。
