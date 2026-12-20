# 设计方法

本文档说明 Rice SA-TF 工具的设计逻辑、硬约束、状态机与只读审计架构。输入/输出字段见 [输入与输出](outputs.md)。

## 1. 设计目标与原则

工具面向水稻转录因子的 CRISPR/Cas9 敲除设计，输入候选基因列表与参考数据，输出可合成的 guide 方案、引物/表达盒方案、环状质粒文件与只读审计表。

设计原则：

1. **安全性是准入条件，不是排序指标**。脱靶、bulge、结构域、切点间距、内部 BsaI 等约束作为硬过滤，而不是排序时加权。
2. **不降低标准凑数**。若某基因没有满足硬约束的候选，输出明确状态并保留拒绝依据。
3. **可审计、可复现**。每个槽位保留设计状态与审计记录；正式集合确定后，只读审计不自动改写设计。
4. **计算与湿实验边界清晰**。所有 guide 保留受体材料验证状态字段；参考基因组不能替代真实受体材料验证。

## 2. 总体流程

```mermaid
flowchart LR
  A["输入：候选基因 / 基因组 / 注释 / 模型"] --> B["Phase A：guide 设计与准入"]
  B --> C["Phase B：引物与表达盒方案"]
  C --> D["骨架核对与载体组装"]
  D --> E["输出：质粒 .gb / .fasta 与方案表"]
  B --> F["只读 Fusion 审计"]
  F --> G["输出：审计表与 watchlist"]
```

## 3. Phase A：全基因组靶点设计与硬约束准入

### 3.1 输入与候选集

- 候选基因列表：`Rice-SA-TF/input/target_genes.csv`（或通过 `--candidates-tsv` 指定自定义候选表）；
- 参考基因组 FASTA（如 MSU release 7 / IRGSP-1.0）；
- 基因/转录本注释、蛋白结构域注释（Pfam/InterPro）；
- 可选：同源/旁系映射表（`--homologs-tsv`）、表达数据。

每个候选基因默认设计 2 个 guide 槽位。

### 3.2 硬约束与实现

| 约束 | 默认规则 | 实现/说明 |
|---|---|---|
| On-target 活性 | Doench Rule Set 2（RS2）与 DeepSpCas9 评分；按 `--ot-key` 排序 | `on_target.py` / `on_target_deep.py` |
| 脱靶 CFD | 全 PAM（≤4 错配）最大 CFD ≤ 0.6；保留 0.7 fallback 定义但默认不降档 | `off_target.py`；冗余双敲的预期共切单列 `cocut` 口径 |
| Bulge 闸门 | CRISPR-Bulge 五折 ONNX 集成模型；默认阈值 `0.9 / 0.5 / 0.8`，输出 `pass / manual_review / hard_exclude` | `bulge_scan.py` / `bulge_risk_audit.py` / `crispr_bulge_model.py`；阈值为工程配置，不是已验证的生物学安全阈值 |
| 结构域覆盖 | Pfam/InterPro 蛋白空间合并结构域；`--cov-mode` 可选 `off / prefer / strict` | 优先让双 guide 缺失覆盖选定结构域，不为凑数放行域外候选 |
| 剪接体覆盖 | 覆盖注释异构体 | 结合注释与表达加权覆盖评估 |
| 内部 BsaI 过滤 | 同时检查正向 `GGTCTC` 与反向互补 `GAGACC` | `bsai_filter.py`；覆盖 protospacer、19/20 nt 表达 spacer、OsU3/OsU6a/OsU6b/OsU6c 的 promoter\|spacer 跨边界、spacer+scaffold+terminator 与最终表达盒；命中即淘汰并留痕 |
| 双 guide 配对 | 每条基因 2 条 guide；切点间距 ≥ 50 bp | 过滤 GC 异常、多聚 T、与 scaffold 配对等坏靶 |
| 受体材料状态 | 保留 `recipient_validation_pending` | 无受体材料序列时不以参考基因组代替 |

### 3.3 状态机

Phase A 输出四态状态机：

| 状态 | 含义 |
|---|---|
| `approved` | 满足全部硬约束，进入正式 Phase B |
| `conditional` | 可进入 Phase B，但保留特定 caveat |
| `review_required` | 需要人工决策，暂不进入正式 Phase B |
| `no_valid_design` | 没有满足硬约束的候选 |

最终纳入 Phase B 的集合由状态表与人工决策记录共同确定；`no_valid_design` 基因不生成引物与载体。

### 3.4 人工决策与只读原则

- 候选替换、排除、条件批准等决策应记录在决策台账中（基因、槽位、原因、日期）；
- 一旦正式集合冻结，后续审计脚本只读，不自动改写正式 guide、引物或决策；
- 任何修改需人工复核并走新的审批/重跑流程。

## 4. Phase B：引物、表达盒与组装方案

Phase B 读取 Phase A 的 `guides_selected.tsv`，为正式基因生成：

- **Method 2 重叠 PCR 引物**：`gR-T#` / `U#-T#`；
- **Golden Gate 第二轮位置引物**：`B-R/2`、`2/3`、`3/4`、`4/B-L` 等按 pYL 体系配对；
- **T0 判型引物**：每个靶点多对扩增引物 + 内部测序引物；
- **克隆鉴定**：菌落 PCR、测序与酶切方案；
- **载体构建表**：每个表达盒的启动子、protospacer、引物序列与退火温度。

### 4.1 载体/引物协议

- 2 盒载体：`OsU6a(LacZ)—OsU6c`；
- 4 盒载体：`OsU6a→OsU6c→OsU3→OsU6b`；
- Pps/Pgs（2018 Table 2/3）、SP-L1/L2/R、菌落 PCR、MluI/SpeI（2018 亦允许 AscI）按现行流程；
- 不采用 2014-07-05 旧讲义 `U3—U6a` 布局；
- 若实物 kit 要求 2014 说明书布局，部分基因的 19/20 nt spacer 规则会变化，需先确认再下单。

## 5. 骨架核对与载体组装

`fusion/backbone_verify.py` 解析 SnapGene `.dna` 或 FASTA 骨架，核对 Golden Gate 接口、与参考序列的差异、引物结合位点与 Phase B 兼容性；`fusion/vector_assembler.py` 按 Zeng 2018 Method-2 + BsaI Golden Gate 组装完整环状质粒，并用 Biopython 独立复核。

输入、检查项与输出见 [骨架与载体组装](vector_assembly.md)。

## 6. 只读 fusion audit 增强层

在不修改正式集合与硬约束的前提下，工具在 `Rice-SA-TF/modules/crispr/fusion/` 提供只读交叉审计组件：

| 模块 | 贡献来源 | 功能 | 是否改变主干准入 |
|---|---|---|---|
| `bcfd.py` | [@May-597](https://github.com/May-597) | 全基因组 bulge（1–2 nt，≤4 错配，NGG，双链）穷举扫描 + 透明 bCFD 评分；区域 brute-force 交叉核查 | 否 |
| `thermo_bulge.py` | [@Aleph31](https://github.com/Aleph31) | CRISPRoff/uCRISPR R-loop 热力学 bulge 第二模型（NGG+NAG+NGA；只读会签） | 否 |
| `isoform.py` | [@Aleph31](https://github.com/Aleph31) | RAP-DB / Ensembl / 表达数据剪接体一致性与表达加权覆盖审计 | 否 |
| `genotyping_qc.py` | [@Aleph31](https://github.com/Aleph31) | SantaLucia NN Tm、全长反平行发夹、3′-锚定自/异二聚体 QC | 否 |
| `protocol_compat.py` | [@May-597](https://github.com/May-597) + [@why666-big](https://github.com/why666-big) | 2014 说明书 `U3–U6a` vs 现行 `OsU6a–OsU6c` 启动子布局兼容性对比（信息性） | 否 |
| `backbone_verify.py` | [@Yusuke-Ishida1031](https://github.com/Yusuke-Ishida1031) | SnapGene `.dna`/FASTA 解析、参考差异、Golden Gate 接口与 Phase B 兼容性核对 | 否 |
| `vector_assembler.py` | [@Aleph31](https://github.com/Aleph31) | Zeng 2018 完整环状质粒组装；支持自定义骨架；Biopython 独立复核 | 否 |
| `spanning_pcr.py` | [@Yusuke-Ishida1031](https://github.com/Yusuke-Ishida1031) | 基于既有 Phase B `amplicon_primers.tsv` 的 T0 跨切口缺失 PCR 方案（不新设计引物） | 否 |
| `run_fusion_audit.py` | [@Yusuke-Ishida1031](https://github.com/Yusuke-Ishida1031) | 统一 CLI：`--steps bcfd,thermo_bulge,isoform,genotyping,protocol,spanning_pcr,consensus` | 否 |

### 6.1 双模型 consensus 分层

`final_guide_audit.tsv` 把两个 bulge 模型与 RAP-DB 剪接体审计合并为 watchlist：

| 层级 | 定义 |
|---|---|
| `T0_dual_bulge_high` | 两个 bulge 模型均为 high |
| `T0_single_bulge_high` | 任一 bulge 模型为 high |
| `T1_rapdb_discordant` | RAP-DB 剪接体不一致（且未归入 T0） |
| `T1_dual_bulge_watch` | 两个 bulge 模型均为 watch |
| `T2_single_bulge_watch` | 单模型 watch |
| `clear` | 无上述信号 |

> 这些信号只用于湿实验优先复核，不自动改写正式 guide 集合，不自动拒绝或替换 guide。

## 7. 边界与未决事项

- **受体材料验证**：结果表中的 `recipient_validation_status` 初始为 `recipient_validation_pending`，需在湿实验阶段确认。
- **骨架差异**：实际骨架与公开参考可能存在差异，需核对差异位点与 BsaI 活性。
- **启动子布局**：需确认实物 kit 的启动子布局与工具默认约定一致。
- **引物 QC 与 watchlist**：只读提示，建议在引物下单、T0 分型与测序时优先复核。
- 计算设计与组装结果不替代湿实验验证。
