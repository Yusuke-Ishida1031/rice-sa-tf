# 团队贡献

本项目由团队 5 位成员在各自分支上独立提交 MVP，再按“安全硬约束优先、可审计、可复现”的标准评审并融合。正式版本以 [@Yusuke-Ishida1031](https://github.com/Yusuke-Ishida1031) 的 `vfinal3_revision1` / `vfinal4_final` 为主干，吸收其他成员经过独立验证的组件。

## 1. 评审标准

1. **方向契合**：是否围绕 SA 通路候选转录因子完成真实可用的敲除载体设计，而不是只做局部演示。
2. **安全闭环**：是否把脱靶、bulge、结构域覆盖、切点间距、内部 BsaI 等作为硬约束，而不是排序附属指标。
3. **可审计性**：是否有明确状态机、拒绝理由、审计记录与测试。
4. **可复现性**：是否能在干净环境中重跑并得到一致结果。
5. **交付完备性**：是否能输出引物、表达盒、组装方案与完整质粒文件。

## 2. 成员贡献与模块归属

| 成员 | 核心贡献 | 已并入正式发布的组件 |
|---|---|---|
| **[@Yusuke-Ishida1031](https://github.com/Yusuke-Ishida1031)**（正式主干） | 47 基因 Phase A 全量设计；硬约束准入（DeepSpCas9、CFD≤0.6、CRISPR-Bulge、结构域/剪接体、切距≥50 bp、内部 BsaI 硬过滤）；状态机与 D01–D17 决策账本；Phase B 引物/表达盒/组装方案；最终发布整合 | 主干算法 `Rice-SA-TF/modules/crispr/`；`fusion/backbone_verify.py`；`fusion/spanning_pcr.py` 整合；`fusion/run_fusion_audit.py` 扩展；最终审计与交付 |
| **[@Aleph31](https://github.com/Aleph31)** | 算法深度与交付完备性突出：全基因组 bulge 索引、CRISPRoff R-loop 热力学、RAP-DB/Ensembl/PRJDB13649 剪接体一致性、Zeng 2018 完整质粒组装、NN 热力学引物 QC；Pro V2 47 基因/45 载体扩展池 | `fusion/isoform.py`；`fusion/genotyping_qc.py`；`fusion/vector_assembler.py`；`fusion/thermo_bulge.py`；实际骨架 44/44 组装 |
| **[@May-597](https://github.com/May-597)** | 可复现性与独立审计标杆：透明 bulge-extended CFD（bCFD）全基因组扫描、区域 brute-force 交叉核查、2014 说明书启动子布局规则；无缓存端到端重跑规范 | `fusion/bcfd.py`；`fusion/protocol_compat.py` 的 2014 布局规则来源；双模型会签 |
| **[@why666-big](https://github.com/why666-big)** | 共敲 guide 联合优化、24 种盒序穷举、说明书兼容启动子布局与分步构建手册 | `fusion/protocol_compat.py` 的说明书兼容布局口径；盒序优化与构建手册列入后续路线图 |
| **[@liu-112](https://github.com/liu-112)** | 跨 guide 共同脱靶硬规则：不同 guide 对同一非预期切点均有 CFD≥0.2 命中即淘汰组合；共敲组合比较 | 跨 guide 共同脱靶规则列入后续共敲/多靶点 Phase B 复核路线图（尚未并入正式代码） |

## 3. 模块来源与只读原则

| 模块 | 来源 | 说明 |
|---|---|---|
| `fusion/bcfd.py` | [@May-597](https://github.com/May-597) | 透明 bCFD 全基因组扫描 + 区域 brute-force 交叉核查 |
| `fusion/thermo_bulge.py` | [@Aleph31](https://github.com/Aleph31) | CRISPRoff/uCRISPR R-loop 热力学 bulge 第二模型 |
| `fusion/isoform.py` | [@Aleph31](https://github.com/Aleph31) | RAP-DB 2026 / Ensembl 57 / PRJDB13649 剪接体一致性 |
| `fusion/genotyping_qc.py` | [@Aleph31](https://github.com/Aleph31) | SantaLucia NN Tm / 发夹 / 3′-二聚体 QC |
| `fusion/protocol_compat.py` | [@May-597](https://github.com/May-597) + [@why666-big](https://github.com/why666-big) | 2014 说明书 vs 现行启动子布局对比（信息性） |
| `fusion/backbone_verify.py` | [@Yusuke-Ishida1031](https://github.com/Yusuke-Ishida1031) | SnapGene `.dna`/FASTA 解析与实际骨架核对 |
| `fusion/vector_assembler.py` | [@Aleph31](https://github.com/Aleph31) | Zeng 2018 完整环状质粒组装与 Biopython 独立复核 |
| `fusion/spanning_pcr.py` | [@Yusuke-Ishida1031](https://github.com/Yusuke-Ishida1031) | 基于既有 Phase B 引物的 T0 跨切口缺失 PCR 方案 |
| `fusion/run_fusion_audit.py` | [@Yusuke-Ishida1031](https://github.com/Yusuke-Ishida1031) | 统一 CLI 与双模型 consensus 输出 |

> 所有 fusion audit 组件均为**只读审计/模拟**：不修改正式 44 基因 / 88 guide、Phase B 引物、硬约束或 D01–D17 决策；任何变更需要人工复核并走新的审批/重跑流程。

## 4. 与 [@Aleph31](https://github.com/Aleph31) 的 Pro V2 47 基因候选池的关系

[@Aleph31](https://github.com/Aleph31) 的 Pro V2 扩展版本（47 基因 / 45 载体 / 94 guide / 90 质粒）在覆盖度与工程交付上完整，团队也对其做过独立复核。它没有被并入本次正式集合，原因是：

- 重新纳入了本次排除的 3 个基因（`LOC_Os02g45054`、`LOC_Os03g20310`、`LOC_Os11g02480`）；
- 存在 17/45 框内删除（含 SG04 2,877 bp 大片段、SG12 结构域 C 端损失等）；
- SG07/SG15 退化为域外切点，与“不放宽结构域覆盖”的硬约束冲突；
- 独立 bCFD 仍有非共敲 >0.6 的信号；
- 共敲载体 `off_max_cfd_nocut` 口径与既有 v1.5 口径不同（COK01 的 `off_max_cfd=1.0` 经核实为预期共敲伙伴互切，残余最大 CFD 0.3706，但该设计仍需共敲审批）。

因此它保留为**候选升级池**，未来若做 v5 扩展需要逐项人工审批，而不是直接替换正式集合。

## 5. 发布与后续路线图

### 5.1 当前发布

- 版本：`vfinal4_fusion_20261220`
- 正式集合：44 基因 / 88 guide / 44 个双盒载体
- 实际骨架：Pubi-H（17,619 bp）
- 最终质粒：18,437–18,439 bp，660/660 复核 PASS，最终 BsaI = 0
- 发布标签：`vfinal4_fusion_20261220`

### 5.2 后续路线图

1. **[@Aleph31](https://github.com/Aleph31)**：7 策略 Nash-Pareto + 200 场景权重扰动（仅限 gate-pass 候选内排序）；全基因组新引物设计（当前 `spanning_pcr.py` 仅复用既有 Phase B 引物）。
2. **[@May-597](https://github.com/May-597)**：无缓存端到端逐字节重跑规范；bCFD / CRISPR-Bulge / 热力学模型三方会签发布前检查。
3. **[@why666-big](https://github.com/why666-big)**：4 盒载体 24 种盒序穷举优化与分步构建手册。
4. **[@liu-112](https://github.com/liu-112)**：跨 guide 共同脱靶硬规则并入共敲/多靶点 Phase B 复核。
5. **湿实验反馈**：根据 T0/T1 watchlist、引物 QC 与实测骨架差异，决定是否需要 v5 扩展或替代候选。

## 6. 参与贡献

- 新算法/修复请从独立分支提交，并补充对应测试；
- 提交前运行 `python -m pytest Rice-SA-TF/tests -q`，确保不破坏现有测试；
- 不要把数据库、运行结果、实验文档或质粒数据文件提交到主分支；
- 涉及正式 guide 集合、硬约束或决策账本的变更，必须单独审批并完整记录依据。
