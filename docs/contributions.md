# 团队贡献

本项目由团队 5 位成员在各自分支上独立提交 MVP，再按“安全硬约束优先、可审计、可复现”的标准评审并融合。正式版本以 [@Yusuke-Ishida1031](https://github.com/Yusuke-Ishida1031) 的主干算法为基础，吸收其他成员经过独立验证的组件。

## 1. 评审标准

1. **方向契合**：围绕水稻 SA 通路候选转录因子完成可用的敲除载体设计。
2. **安全闭环**：把脱靶、bulge、结构域覆盖、切点间距、内部 BsaI 等作为硬约束，而不是排序附属指标。
3. **可审计性**：有明确状态机、拒绝理由、审计记录与测试。
4. **可复现性**：能在干净环境中重跑并得到一致结果。
5. **交付完备性**：能输出引物、表达盒、组装方案与完整质粒文件。

## 2. 成员贡献与模块归属

| 成员 | 核心贡献 | 相关模块 |
|---|---|---|
| **[@Yusuke-Ishida1031](https://github.com/Yusuke-Ishida1031)** | 主干 Phase A/B 算法；硬约束准入（DeepSpCas9、CFD、CRISPR-Bulge、结构域/剪接体、切点间距、内部 BsaI 硬过滤）；状态机与审计脚本；骨架核对；最终整合 | `Rice-SA-TF/modules/crispr/`；`fusion/backbone_verify.py`；`fusion/spanning_pcr.py`；`fusion/run_fusion_audit.py` |
| **[@Aleph31](https://github.com/Aleph31)** | 全基因组 bulge 索引、CRISPRoff R-loop 热力学、RAP-DB/Ensembl/PRJDB13649 剪接体一致性、Zeng 2018 完整质粒组装、NN 热力学引物 QC | `fusion/isoform.py`；`fusion/genotyping_qc.py`；`fusion/vector_assembler.py`；`fusion/thermo_bulge.py` |
| **[@May-597](https://github.com/May-597)** | 透明 bulge-extended CFD（bCFD）全基因组扫描、区域 brute-force 交叉核查、2014 说明书启动子布局规则 | `fusion/bcfd.py`；`fusion/protocol_compat.py` |
| **[@why666-big](https://github.com/why666-big)** | 共敲 guide 联合优化、盒序穷举、说明书兼容启动子布局与分步构建手册 | `fusion/protocol_compat.py` 的布局口径；盒序优化列入后续路线图 |
| **[@liu-112](https://github.com/liu-112)** | 跨 guide 共同脱靶硬规则（同一非预期切点被多条 guide 命中即淘汰组合） | 列入后续共敲/多靶点 Phase B 复核路线图 |

## 3. 模块来源与只读原则

| 模块 | 来源 | 说明 |
|---|---|---|
| `fusion/bcfd.py` | [@May-597](https://github.com/May-597) | 透明 bCFD 全基因组扫描 + 区域 brute-force 交叉核查 |
| `fusion/thermo_bulge.py` | [@Aleph31](https://github.com/Aleph31) | CRISPRoff/uCRISPR R-loop 热力学 bulge 第二模型 |
| `fusion/isoform.py` | [@Aleph31](https://github.com/Aleph31) | RAP-DB / Ensembl / PRJDB13649 剪接体一致性 |
| `fusion/genotyping_qc.py` | [@Aleph31](https://github.com/Aleph31) | SantaLucia NN Tm / 发夹 / 3′-二聚体 QC |
| `fusion/protocol_compat.py` | [@May-597](https://github.com/May-597) + [@why666-big](https://github.com/why666-big) | 2014 说明书 vs 现行启动子布局对比（信息性） |
| `fusion/backbone_verify.py` | [@Yusuke-Ishida1031](https://github.com/Yusuke-Ishida1031) | SnapGene `.dna`/FASTA 解析与骨架核对 |
| `fusion/vector_assembler.py` | [@Aleph31](https://github.com/Aleph31) | Zeng 2018 完整环状质粒组装与 Biopython 独立复核 |
| `fusion/spanning_pcr.py` | [@Yusuke-Ishida1031](https://github.com/Yusuke-Ishida1031) | 基于既有 Phase B 引物的 T0 跨切口缺失 PCR 方案 |
| `fusion/run_fusion_audit.py` | [@Yusuke-Ishida1031](https://github.com/Yusuke-Ishida1031) | 统一 CLI 与双模型 consensus 输出 |

> 所有 fusion audit 组件均为**只读审计/模拟**：不修改输入文件、正式 guide 集合、Phase B 方案或既有决策；任何变更需要人工复核并走新的审批/重跑流程。

## 4. 评审结论与后续路线图

- 主干算法保留全量候选评估与硬约束准入，不因个别基因无合格设计而降低阈值；
- 其他成员的组件以只读审计、独立复核或候选升级池形式并入，不替代主干准入；
- 后续路线图：
  1. [@Aleph31](https://github.com/Aleph31)：多策略 Pareto 排序（仅限 gate-pass 候选内）与全基因组新引物设计；
  2. [@May-597](https://github.com/May-597)：无缓存端到端逐字节重跑规范；bCFD / CRISPR-Bulge / 热力学模型三方会签；
  3. [@why666-big](https://github.com/why666-big)：4 盒载体盒序穷举优化与分步构建手册；
  4. [@liu-112](https://github.com/liu-112)：跨 guide 共同脱靶硬规则并入共敲/多靶点 Phase B 复核；
  5. 根据湿实验反馈决定是否扩展候选池或替换设计。

## 5. 参与贡献

- 新算法/修复请从独立分支提交，并补充对应测试；
- 提交前运行 `python -m pytest Rice-SA-TF/tests -q`；
- 不要把数据库、运行结果、实验文档或质粒数据文件提交到主分支；
- 涉及正式 guide 集合、硬约束或决策记录的变更，必须单独审批并完整记录依据。
