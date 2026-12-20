# 设计方法

本文档说明 Rice SA-TF 从 47 个候选 SA 通路转录因子到 44 个环状敲除载体的设计逻辑、硬约束、状态机与只读审计架构。结果数字见 [结果总览](results.md)。

## 1. 设计目标与原则

项目目标是对水稻水杨酸（SA）合成通路候选转录因子进行 CRISPR/Cas9 敲除，构建 T0 突变体并开展表达/表型验证。

设计原则：

1. **安全性是准入条件，不是排序指标**。脱靶、bulge、结构域、切点间距、内部 BsaI 等约束全部作为硬过滤，而不是在排序时加权。
2. **不为凑满矩阵而放宽标准**。候选集是 47 个基因 × 2 guide = 94 个槽位；如果某基因没有合格设计，就明确标记 `no_valid_design` 并排除。
3. **可审计、可复现**。每个槽位保留设计状态、拒绝理由与审计记录；正式集合冻结后，只读审计不自动改写设计。
4. **计算与湿实验边界清晰**。所有 guide 保留 `recipient_validation_status=recipient_validation_pending`，参考基因组不能替代真实受体材料验证。

## 2. 总体流程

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

## 3. Phase A：全基因组靶点设计与硬约束准入

### 3.1 候选集与参考

- **候选集**：47 个 SA-TF（Top-3 家族 36 个 + 其他家族高关联 11 个），每个基因 2 个 guide 槽位，共 94 个槽位。
- **参考基因组**：MSU release 7 / IRGSP-1.0（日本晴）。
- **候选池来源**：上游模块（启动子 motif、表达证据、同源/系统发育等）输出的 SA 通路候选转录因子列表。

### 3.2 硬约束与实现

| 约束 | 规则 | 实现/说明 |
|---|---|---|
| On-target 活性 | RS2 与 DeepSpCas9 评分；按 DeepSpCas9 排序 | `on_target.py` / `on_target_deep.py`；避免只按序列规则选点 |
| 脱靶 CFD | 全 PAM（≤4 错配）最大 CFD **≤ 0.6** | `off_target.py`；保留 0.7 fallback 定义但本次不降档；冗余双敲的预期共切单列 `cocut` 口径 |
| Bulge 闸门 | CRISPR-Bulge 五折 ONNX 集成模型，输出 `pass / manual_review / hard_exclude` | `bulge_scan.py` / `bulge_risk_audit.py` / `crispr_bulge_model.py`；阈值 `0.9 / 0.5 / 0.8` 是工程试运行配置，不是已验证的生物学安全阈值 |
| 结构域覆盖 | Pfam/InterPro 蛋白空间合并结构域；严格域内优先 | 优先让双 guide 缺失覆盖选定结构域；不为凑数放行域外候选 |
| 剪接体覆盖 | `cov_mode=prefer` 覆盖全部注释异构体 | 评估 guide 在注释异构体中的覆盖情况 |
| 内部 BsaI 过滤 | 同时检查正向 `GGTCTC` 与反向互补 `GAGACC` | `bsai_filter.py`；覆盖 protospacer、19/20 nt 表达 spacer、OsU3/OsU6a/OsU6b/OsU6c 的 promoter\|spacer 跨边界、spacer+scaffold+terminator 与最终表达盒；命中即淘汰并留痕 |
| 双 guide 配对 | 每条基因 2 条 guide；切点间距 **≥ 50 bp** | 过滤 GC 异常、多聚 T、与 scaffold 配对等坏靶 |
| 受体材料状态 | 所有槽位保留 `recipient_validation_pending` | 无受体材料序列时不以参考基因组代替 |

### 3.3 状态机

Phase A 输出四态状态机：

| 状态 | 含义 |
|---|---|
| `approved` | 满足全部硬约束，进入正式 Phase B |
| `conditional` | 已纳入 Phase B，但保留特定 caveat（如 bulge 风险标注） |
| `review_required` | 需要人工决策，暂不进入正式 Phase B |
| `no_valid_design` | 没有满足硬约束的候选，明确排除 |

最终决策（`vfinal4_final`，D01–D17 决策账本）后：

- 94 个槽位 = `approved 85 / conditional 3 / no_valid_design 6`；
- 47 个基因 = `approved 41 / conditional 3 / no_valid_design 3`；
- 0 个 `review_required`；
- 正式 Phase B 为 **44 个基因 / 88 条 guide**。

### 3.4 最终排除与条件批准

**排除的 3 个基因（`no_valid_design`）**：

- `LOC_Os02g45054`（OsIDD4/SID1）：所有域内候选均超过 0.6/0.7 脱靶筛选阈值；不降低 0.7 阈值，也不释放域外探索性 guide。
- `LOC_Os03g20310`（OsTGA3）：没有配对同时满足“严格域内 + 切点间距 ≥50 bp + 可接受活性”；49 bp 间距替代与低活性域内替代均不接受。
- `LOC_Os11g02480`（OsWRKY46）：fallback guide 均位于 WRKY 结构域外；候选序列对 `LOC_Os12g02420` 存在旁系 1-mismatch + 高风险 bulge。

**条件批准的 3 个基因**：

- `LOC_Os02g03960`（OsbZIP14）
- `LOC_Os11g02520`（OsWRKY89/OsWRKY104）
- `LOC_Os12g02440`

这 3 个基因保留为已纳入 Phase B 的辅助设计，`conditional` 标注与 caveat 不变；它们也是后续 T0/T1 复核的重点对象。

### 3.5 与 [@Aleph31](https://github.com/Aleph31) 的 Pro V2 47 基因候选池的关系

团队评估过 [@Aleph31](https://github.com/Aleph31) 的 Pro V2 扩展版本（47 基因 / 45 载体）。该版本覆盖更广、工程交付完整，但重新纳入了本次排除的 3 个基因，并存在 17/45 框内删除（含超大片段或结构域损失）、部分基因域外切点、独立 bCFD 仍有非共敲 >0.6 信号等问题。因此它保留为**候选升级池**，不并入本次正式集合；未来若做 v5 扩展，需要逐项人工审批。

## 4. Phase B：引物、表达盒与组装方案

Phase B 为 44 个正式基因的 88 个表达盒生成完整构建方案：

- **Method 2 重叠 PCR 引物**：`gR-T#` / `U#-T#`；
- **Golden Gate 第二轮位置引物**：`B-R/2`、`2/3`、`3/4`、`4/B-L` 等按 pYL 体系配对；
- **T0 判型引物**：每靶点多对扩增引物 + 内部测序引物；
- **克隆鉴定**：菌落 PCR、测序与酶切方案；
- **载体构建表**：每个表达盒的启动子、protospacer、引物序列与退火温度。

典型全量产出：

| 文件 | 行数 | 内容 |
|---|---|---|
| `build_plan.tsv` | 88 | 88 个表达盒的构建方案 |
| `primers_order.tsv` | 457 | 引物订单明细 |
| `amplicon_primers.tsv` | 524 | T0 扩增/测序引物 |

### 4.1 载体/引物协议

- 2 盒载体：`OsU6a(LacZ)—OsU6c`；
- 4 盒载体：`OsU6a→OsU6c→OsU3→OsU6b`；
- Pps/Pgs（2018 Table 2/3）、SP-L1/L2/R、菌落 PCR、MluI/SpeI（2018 亦允许 AscI）按现行流程；
- 不采用 2014-07-05 旧讲义 `U3—U6a` 布局；
- 现行约定若与实物 kit 不一致（例如实物要求 2014 说明书布局），44 个基因中有 25 个的 19/20 nt 规则会变化，需要先确认再下单。

## 5. 实际骨架核对与载体组装

实验室实际骨架为 `pYLCRISPR/Cas9 Pubi-H`（17,619 bp）。Golden Gate 接口（BsaI B-L `GAGACC` @5222、B-R `GGTCTC` @5899、689 bp stuffer、黏端 `CGAG/CGGT`、侧翼 ±200 bp）与公开参考 KR029109.1 逐碱基一致；骨架与参考存在 18 个编辑事件（净 +1,200 bp），位于克隆接口之外。

以实际骨架组装：

- 44/44 基因、88/88 表达盒全部成功；
- 最终质粒长度 18,437–18,439 bp；
- 最终 BsaI 位点 = 0；
- 660 项独立复核全部 PASS；
- Potapov 黏端审计 44/44 PASS；
- 88/88 正式 guide 与设计一致。

详细核对与差异清单见 [实际骨架与组装](backbone.md)。

## 6. 只读 fusion audit 增强层

在不修改正式集合与任何硬约束的前提下，项目融合其他独立 MVP 中经过验证的审计/QC 组件，统一放在 `Rice-SA-TF/modules/crispr/fusion/`。

| 模块 | 贡献来源 | 功能 | 是否改变主干准入 |
|---|---|---|---|
| `bcfd.py` | [@May-597](https://github.com/May-597) | 全基因组 bulge（1–2 nt，≤4 错配，NGG，双链）穷举扫描 + 透明 bCFD 评分；区域 brute-force 交叉核查 | 否 |
| `thermo_bulge.py` | [@Aleph31](https://github.com/Aleph31) | CRISPRoff/uCRISPR R-loop 热力学 bulge 第二模型（NGG+NAG+NGA；只读第二模型会签） | 否 |
| `isoform.py` | [@Aleph31](https://github.com/Aleph31) | RAP-DB 2026 / Ensembl Plants 57 / PRJDB13649 剪接体一致性与表达加权覆盖审计 | 否 |
| `genotyping_qc.py` | [@Aleph31](https://github.com/Aleph31) | SantaLucia NN Tm、全长反平行发夹、3′-锚定自/异二聚体 QC | 否 |
| `protocol_compat.py` | [@May-597](https://github.com/May-597) + [@why666-big](https://github.com/why666-big) | 2014 说明书 `U3–U6a` vs 现行 `OsU6a–OsU6c` 启动子布局兼容性对比（信息性） | 否 |
| `backbone_verify.py` | [@Yusuke-Ishida1031](https://github.com/Yusuke-Ishida1031) | SnapGene `.dna`/FASTA 解析、与 KR029109 精确差异、Golden Gate 接口与 Phase B 兼容性核对 | 否 |
| `vector_assembler.py` | [@Aleph31](https://github.com/Aleph31) | Zeng 2018 Method-2 + BsaI Golden Gate 完整环状质粒组装；支持自定义骨架图谱；Biopython 独立复核 | 否 |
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

> 这些信号只用于湿实验优先复核，不自动改写正式 44 基因 / 88 guide，不自动拒绝或替换 guide。

## 7. 边界与未决事项

- **受体材料验证**：所有槽位保留 `recipient_validation_pending`。
- **骨架差异核对**：HygR p.A95S、1,199 bp 插入、ubi1 N@17361 等差异需湿实验前核对。
- **BsaI 活性检测**：VP-7 保留为湿实验前置 SOP。
- **启动子布局确认**：现行 `OsU6a–OsU6c` 约定不变；若实物 kit 要求 2014 说明书布局，需先确认。
- **T0/T1 watchlist 与引物 QC 提示**：建议在引物下单、T0 分型与测序时优先复核。
- **Pubi-B 骨架**：尚未提供实际图谱，当前仅完成 Pubi-H。
- 计算设计与组装结果不替代湿实验验证。
