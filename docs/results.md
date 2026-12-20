# 结果总览

本文档汇总 `vfinal4_fusion_20261220` 的正式设计结果、载体组装结果与只读审计结果。方法细节见 [设计方法](design.md)，骨架核对见 [实际骨架与组装](backbone.md)。

## 1. 发布摘要

| 项目 | 结果 |
|---|---|
| 版本 | `vfinal4_fusion_20261220`（2026-12-20） |
| 候选 SA-TF | 47 个基因 / 94 个 guide 槽位 |
| 正式纳入 | **44 个基因 / 88 条 guide**（85 approved + 3 conditional） |
| 明确排除 | 3 个基因（`no_valid_design`）；0 个 `review_required` |
| 最终载体 | **44 个 2 盒 pYLCRISPR/Cas9 Pubi-H 环状质粒** |
| 实际骨架 | `pYLCRISPR/Cas9 Pubi-H`，17,619 bp |
| 最终质粒长度 | 18,437–18,439 bp（7 个 18,437；16 个 18,438；21 个 18,439） |
| 独立复核 | **660 / 660 PASS**（44 质粒 × 15 类检查） |
| 最终 BsaI 位点 | 0（44/44） |
| 黏端审计 | 44/44 PASS；88/88 正式 guide 与设计一致 |
| 审计 watchlist | T0 22 条 / T1 12 条 / T2 29 条 / clear 25 条 |
| T0 跨切口缺失 PCR | 44/44 基因可用（42 标准 ≤3 kb + 2 扩展 3–5 kb） |
| 测试 | 未提供数据文件 `90 passed, 32 skipped`；提供 `.dna`/质粒模板 `92 passed, 30 skipped` |

## 2. 基因与 guide 纳入结果

### 2.1 状态账本

| 层级 | approved | conditional | review_required | no_valid_design | 合计 |
|---|---:|---:|---:|---:|---:|
| 基因 | 41 | 3 | 0 | 3 | 47 |
| guide 槽位 | 85 | 3 | 0 | 6 | 94 |

正式 Phase B 纳入：**44 个基因 / 88 条 guide**。

### 2.2 家族分布（44 个正式基因）

| 家族 | 基因数 |
|---|---:|
| WRKY | 13 |
| bZIP | 13 |
| AP2/ERF | 8 |
| Homeobox | 5 |
| NAC | 3 |
| bHLH | 1 |
| HSF | 1 |

### 2.3 guide 质量指标（88 条正式 guide）

| 指标 | 范围 / 数值 |
|---|---|
| DeepSpCas9 | 34.4–83.7（均值 64.2） |
| RS2 | 0.342–0.765（均值 0.604） |
| GC 含量 | 35–85%（均值 57.6%） |
| 最大 CFD | 0.5923（低于 0.6 硬阈值） |
| 链分布 | 正链 47 / 负链 41 |
| 切点间距 | 50–2,424 bp（中位数 134 bp） |
| 内部 BsaI 位点 | 88/88 为 0 |
| CRISPR-Bulge 主闸门 | 88/88 `pass`（3 个 conditional 槽位保留较高 bulge 风险标注） |

### 2.4 缺失片段与结构域覆盖

- 44 个基因的双 guide 基因组缺失长度：**50–2,424 bp**；
- CDS 缺失长度：**18–562 bp**；
- 44/44 基因的缺失片段均与所选结构域重叠（最小重叠 3 bp）；
- 30 个基因为移码缺失（CDS 缺失长度非 3 的倍数），14 个为整码缺失（3 的倍数）；两类都要求覆盖选定结构域。

### 2.5 最终排除的 3 个基因

| 基因 | 符号 | 家族 | 排除理由 |
|---|---|---|---|
| `LOC_Os02g45054` | OsIDD4/SID1 | C2H2 | 所有域内候选均超过 0.6/0.7 脱靶筛选阈值；不降低 0.7 阈值，也不释放域外探索性 guide |
| `LOC_Os03g20310` | OsTGA3 | bZIP | 没有配对同时满足严格域内 + 切点间距 ≥50 bp + 可接受活性；49 bp 间距替代与低活性域内替代均不接受 |
| `LOC_Os11g02480` | OsWRKY46 | WRKY | fallback guide 均位于 WRKY 结构域外；候选序列对 `LOC_Os12g02420` 存在旁系 1-mismatch + 高风险 bulge |

### 2.6 条件批准的 3 个基因

| 基因 | 符号 | 家族 | 处理 |
|---|---|---|---|
| `LOC_Os02g03960` | OsbZIP14 | bZIP | 已纳入 Phase B；保留 conditional 标注与 caveat |
| `LOC_Os11g02520` | OsWRKY89/OsWRKY104 | WRKY | 已纳入 Phase B；保留 conditional 标注与 caveat |
| `LOC_Os12g02440` | — | WRKY | 已纳入 Phase B；保留 conditional 标注与 caveat |

## 3. 载体组装结果

| 指标 | 结果 |
|---|---|
| 组装基因数 | 44 / 44 |
| 表达盒数 | 88 / 88 |
| 最终质粒长度 | 18,437–18,439 bp |
| 插入片段长度 | 1,511–1,513 bp |
| 最终 BsaI 位点 | 0（44/44） |
| 独立复核 | 660 / 660 PASS |
| 黏端审计 | 44/44 PASS |
| 正式 guide 一致 | 88 / 88，0 mismatch |

每个质粒的 15 类检查（44 × 15 = 660 项）全部 PASS：

- 长度匹配；
- 最终 BsaI = 0；
- AscI / MluI / SpeI 酶切位点与条带符合预期；
- 侧翼序列与 SP-L1/SP-R 引物结合位点保留；
- 表达盒 1、表达盒 2 完整；
- 骨架 CDS（SV40 NLS、Cas9、nucleoplasmin NLS、pVS1 StaA、pVS1 RepA、KanR、HygR）序列/翻译一致。

## 4. 只读审计结果

### 4.1 bCFD（[@May-597](https://github.com/May-597)）

- 88 条正式 guide 全基因组 bulge 扫描：**46 pass / 30 watch / 12 fail（>0.6）**；
- 最高 bCFD：**0.7828**（`LOC_Os06g39906 g1`，DNA 1-nt bulge + 4 mm）；
- 阈值：fail >0.6；watch 0.5–0.6；bCFD 是透明扩展评分，未经过实验校准，只读作为独立复核信号。

### 4.2 热力学 bulge（[@Aleph31](https://github.com/Aleph31)）

- 88 条正式 guide 全基因组 NGG+NAG+NGA bulge 扫描：**45 pass / 32 watch（0.25–0.60）/ 11 high（≥0.60）**；
- 最高热力学 bulge 分数：**0.9933**（`LOC_Os03g08470 g1`）；
- 只读第二模型会签，不替代主闸门。

### 4.3 双模型 consensus 分层

| 层级 | guide 数 |
|---|---:|
| T0（dual_high 1 + single_high 21） | 22 |
| T1（dual_watch 10 + RAP-DB discordant 2） | 12 |
| T2（single_model_watch） | 29 |
| clear | 25 |

- 唯一的 `dual_high`：`LOC_Os12g37415 g2`（bCFD 0.6261，热力学 0.913）；
- RAP-DB discordant 共 4 条：`LOC_Os03g08490 g1/g2`、`LOC_Os09g24820 g1/g2`；其中 `LOC_Os09g24820 g1/g2` 因 bulge high 归入 T0，`LOC_Os03g08490 g1/g2` 归入 T1。

### 4.4 RAP-DB / Ensembl 剪接体一致性

- RAP-DB 2026：88 条中 **4 条 discordant**（`LOC_Os03g08490 g1/g2` 落在 RAP-DB 注释内含子区；`LOC_Os09g24820 g1/g2` 位于 UTR 而非 CDS）；
- Ensembl Plants 57：非 constitutive 或表达加权覆盖 <1 共 **15 条**，最低表达加权覆盖 0.0。

### 4.5 引物热力学 QC

- 524 行 `amplicon_primers.tsv` 中 **36 行带提示**：
  - 30 行 `|ΔTm_NN| > 4°C`；
  - 6 行 3′-二聚体风险；
  - 0 行 Tm 超出 50–68°C；
  - 0 行发夹风险。

### 4.6 启动子布局兼容性（信息性）

- 现行约定：`OsU6a–OsU6c`；
- 若改按 2014 说明书 `OsU3–OsU6a` 布局，44 个基因中有 25 个的 19/20 nt 规则会变化（当前 30 条 19 nt → 17 条）；
- 该对比仅用于说明影响，不改变现行约定。

### 4.7 T0 跨切口缺失 PCR 方案

- 44/44 基因均有可用方案（复用既有 Phase B 引物，不新设计引物）；
- 42 个标准方案（WT 产物 ≤3,000 bp），2 个扩展方案（3,001–5,000 bp）：
  - `LOC_Os01g39330`：WT 3,548 bp，预期缺失产物 1,405 bp；
  - `LOC_Os11g29870`：WT 3,382 bp，预期缺失产物 958 bp；
- 37 个基因使用同 guide 引物对，7 个使用跨 guide 引物对。

## 5. T0 watchlist（22 条 guide）

| 基因 | guide | protospacer | bCFD max | 热力学 max | RAP-DB 一致 | 分层 |
|---|---:|---|---:|---:|---|---|
| `LOC_Os01g53040` | 1 | `GGAGAGGAGCCGGAACGACC` | 0.5043 | 0.7708 | 是 | `T0_single_bulge_high` |
| `LOC_Os02g03960` | 1 | `GGCGCTTATGGAGCAGCGGC` | 0.5126 | 0.9004 | 是 | `T0_single_bulge_high` |
| `LOC_Os02g03960` | 2 | `GCATCGTCAAGCGGGAGCGG` | 0.4503 | 0.8150 | 是 | `T0_single_bulge_high` |
| `LOC_Os02g16680` | 1 | `TGGACGTTAAGAGAATGAGA` | 0.6213 | 0.1725 | 是 | `T0_single_bulge_high` |
| `LOC_Os03g08460` | 2 | `AGCAAGAAGAGCAAGTACAG` | 0.6261 | 0.2110 | 是 | `T0_single_bulge_high` |
| `LOC_Os03g08470` | 1 | `GAGATCCGCGACCCGCACAA` | 0.5307 | 0.9933 | 是 | `T0_single_bulge_high` |
| `LOC_Os03g08470` | 2 | `CCTTGGCCTTGCTGCCGCGG` | 0.5379 | 0.8998 | 是 | `T0_single_bulge_high` |
| `LOC_Os05g10620` | 1 | `CCACTGGCACAAGGAAGCGG` | 0.6019 | 0.1476 | 是 | `T0_single_bulge_high` |
| `LOC_Os05g10620` | 2 | `CTGGAGGCCAAGGTGAAGGA` | 0.5548 | 0.9041 | 是 | `T0_single_bulge_high` |
| `LOC_Os05g25770` | 2 | `CAAGTACGACCAGCTGTGCA` | 0.6168 | 0.2764 | 是 | `T0_single_bulge_high` |
| `LOC_Os05g50310` | 1 | `GCGGATGCAGAAGCAGGACG` | 0.6224 | 0.2994 | 是 | `T0_single_bulge_high` |
| `LOC_Os06g07030` | 1 | `GCCGCGGAGGTAGAACACGG` | 0.5830 | 0.8587 | 是 | `T0_single_bulge_high` |
| `LOC_Os06g39906` | 1 | `TAAGTGGTTTGAGGATAGAA` | 0.7828 | 0.4009 | 是 | `T0_single_bulge_high` |
| `LOC_Os07g48450` | 2 | `GGGGACGGGGCACTGCCCGG` | 0.4115 | 0.8826 | 是 | `T0_single_bulge_high` |
| `LOC_Os08g42400` | 1 | `TCCAGGTGCGAGCAGCGACG` | 0.6373 | 0.2315 | 是 | `T0_single_bulge_high` |
| `LOC_Os08g42400` | 2 | `CGAGCTTGAAGAGGTTGTGG` | 0.6026 | 0.2767 | 是 | `T0_single_bulge_high` |
| `LOC_Os09g24820` | 1 | `TCACCGCCGAGCAGAAGCAG` | 0.6219 | 0.4974 | 否 | `T0_single_bulge_high` |
| `LOC_Os09g24820` | 2 | `TGGTGCCGCGACATCGGCGT` | 0.4746 | 0.7348 | 否 | `T0_single_bulge_high` |
| `LOC_Os12g02440` | 1 | `TCTTAAGCAGGAGCTACTAC` | 0.6064 | 0.2444 | 是 | `T0_single_bulge_high` |
| `LOC_Os12g02440` | 2 | `TATCATGGACAACCACAACT` | 0.6720 | 0.4941 | 是 | `T0_single_bulge_high` |
| `LOC_Os12g10630` | 2 | `GAGCAGAAGGCGCGGATGCT` | 0.4594 | 0.9760 | 是 | `T0_single_bulge_high` |
| `LOC_Os12g37415` | 2 | `CCTGGACGAGCTGGTGCAGG` | 0.6261 | 0.9130 | 是 | `T0_dual_bulge_high` |

## 6. T1 复核项（12 条 guide）

| 基因 | guide | protospacer | bCFD max | 热力学 max | RAP-DB 一致 | 分层 |
|---|---:|---|---:|---:|---|---|
| `LOC_Os03g08490` | 1 | `GCGAGGCCGAGCAAGTACTG` | 0.3938 | 0.1996 | 否 | `T1_rapdb_discordant` |
| `LOC_Os03g08490` | 2 | `CCAGACGCGGACGCCCTCGA` | 0.4383 | 0.5499 | 否 | `T1_rapdb_discordant` |
| `LOC_Os01g07120` | 2 | `ATGTCCGTTGCCTGACACCG` | 0.5928 | 0.2772 | 是 | `T1_dual_bulge_watch` |
| `LOC_Os01g54890` | 1 | `ACGGCCGCCGCCTCACACCG` | 0.5238 | 0.5426 | 是 | `T1_dual_bulge_watch` |
| `LOC_Os05g25770` | 1 | `GTCGTCAAGAACCTCGACGA` | 0.5341 | 0.3358 | 是 | `T1_dual_bulge_watch` |
| `LOC_Os05g50310` | 2 | `GGCGCCAGGTGTTCAAGGTG` | 0.5325 | 0.2742 | 是 | `T1_dual_bulge_watch` |
| `LOC_Os06g09390` | 2 | `CTTATGATGCTGAAGCACGA` | 0.5741 | 0.3058 | 是 | `T1_dual_bulge_watch` |
| `LOC_Os06g50310` | 2 | `AACAACCTCCTCCTCCAGCG` | 0.5346 | 0.2714 | 是 | `T1_dual_bulge_watch` |
| `LOC_Os11g02520` | 2 | `TAGCATGGACAACCACAACT` | 0.5442 | 0.4941 | 是 | `T1_dual_bulge_watch` |
| `LOC_Os11g45850` | 2 | `CTTCGACGTCGTGTACCACG` | 0.5512 | 0.3948 | 是 | `T1_dual_bulge_watch` |
| `LOC_Os12g32250` | 2 | `CCTATGCTGGATGTAATGTT` | 0.5687 | 0.3058 | 是 | `T1_dual_bulge_watch` |
| `LOC_Os12g40920` | 1 | `TTAATGCAAAGCGGACAAGG` | 0.5420 | 0.2613 | 是 | `T1_dual_bulge_watch` |

> T0/T1 是湿实验优先复核清单，不是自动淘汰清单。建议在引物下单、T0 分型与测序时优先检查这些位点。

## 7. 边界与湿实验前检查清单

- [ ] 受体材料序列验证（所有槽位 `recipient_validation_pending`）。
- [ ] 核对实际骨架差异：HygR p.A95S、1,199 bp 插入、ubi1 N@17361 等 18 个编辑事件。
- [ ] BsaI 活性检测（VP-7）。
- [ ] 确认实物 kit 的启动子布局与现行 `OsU6a–OsU6c` 一致。
- [ ] 优先复核 36 行引物热力学 QC 提示与 T0/T1 watchlist。
- [ ] 若需要 Pubi-B 骨架，需先提供实际图谱再重新组装与复核。

> 计算设计与组装结果不替代湿实验验证；功能/表型为注释层面推断。
