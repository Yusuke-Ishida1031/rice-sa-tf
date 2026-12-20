# Rice SA-TF CRISPR/Cas9 敲除载体设计算法仓库

本仓库是「基于启动子 motif 反向筛选水稻 SA 合成通路候选转录因子」项目的 **方法与算法代码库**，核心任务是对候选 SA-TF 进行 CRISPR/Cas9 敲除靶点（guide）设计、T0 判型引物设计与 pYLCRISPR/Cas9 载体组装方案设计。

**当前版本（2026-12-20 最终融合发布 `vfinal4_fusion_20261220`）：`vfinal3_revision1` 主干 + fusion audit 增强层 + `vfinal4_final` 最终决策包 + `backbone_verify` 实际骨架核对 + `vector_assembler`（aleph31 载体组装器实际骨架实跑）+ `thermo_bulge` 第二模型 + `spanning_pcr`/`consensus` 最终审计**（吸收 aleph31 / wujiaqin 等 MVP 的独立审计、载体组装与湿实验 QC 组件；全部计算侧待决策项已关闭，正式集合仍为 **44 基因 / 88 条 guide**，未做任何放宽或替换；实验室提供的 pYLCRISPR/Cas9Pubi-H 骨架图谱已完成核对并跑通 44 个完整环状质粒组装，见第一、五节）。

> **main 分支定位（2026-12-19 起）**
>
> - main **只保留方法与算法文件**（`modules/`、`tests/`、`workflow/`、`config/`、`environment/`、`run_pipeline.py`、本 README）。
> - **不再提交任何实验数据、数据库、结果表、grant_docs、bg、执行说明、载体网页与手稿**；这些内容全部只保存在本机。
> - 本地存档目录：`<archive>\ `（含 `database/`、`results/`、`logs/`、`work/`、`grant_docs/`、`bg/`、`stage1_notes/`、`stage2_notes/`、`manual_cloning_notes/`、`crispr-vector-web/`、`external_input_20261203/`、历史文档以及 5 位成员 MVP 代码/结果的完整归档）。
> - `.gitignore` 已屏蔽上述数据与文档路径；以后请勿把这些内容再提交进 main。历史数据仍保留在 Git 历史与各人工作分支中用于溯源。

---

## 一、团队 MVP 评审与最优算法选定

2026-12-18，团队 5 位成员在各自分支上围绕 CRISPR 载体设计提交了独立 MVP；2026-12-19 按同一套标准完成评审。评审围绕项目既定方向：**安全性是准入条件而非排序附属指标；不得为凑齐基因×2 guide 矩阵牺牲结构域覆盖、脱靶阈值、Bulge 闸门等硬约束；宁可明确报告无合格设计，也不放宽约束。**

### 1.1 评审结论

| 成员（来源分支 @ 提交） | 算法/交付范围 | 核心亮点 | 主要局限 | 评审定位 |
|---|---|---|---|---|
| **daijunwei**（`daijunwei @ e73f731`） | **vfinal3_revision1**：47 基因 Phase A 全量重跑；44 基因 / 88 条 guide 正式纳入；Phase B 重新生成 | 唯一完成 **47 基因全量候选矩阵** 且严格执行硬约束：DeepSpCas9 活性排序、CFD≤0.6（不放宽 0.7 fallback）、CRISPR-Bulge 闸门、结构域/剪接体覆盖、切点间距 ≥50 bp；**内部 BsaI 位点硬过滤**（含正/反向互补序列、19/20 nt 表达 spacer、启动子跨边界 junction）；明确给出 `approved/conditional/review_required/no_valid_design` 状态机与 `recipient_validation_pending`；全链路审计与 98 项 pytest 通过 | 尚未生成完整环状质粒文件（仅 Phase B 组装方案与订单）；载体协议仍有待湿实验确认项；3 个 `review_required` 槽位与 2 个 `no_valid_design` 槽位待人工决策 | **最优，正式采用为 main 唯一主干算法** |
| **aleph31**（`aleph31_pro @ df574ca`） | V2 优化器：20 个高关联基因 / 40 条 guide / 18 个载体；36 个完整环状质粒；240 对 T0 引物；21/21 跨切口 PCR | **算法深度与交付完备性最高**：1.28 亿位点 CSR 全基因组 bulge 索引（1-bp/2-bp/NGA）、CRISPRoff R-loop 热力学、RAP-DB 2026/Ensembl 57/PRJDB13649 剪接体一致性、7 策略 Nash-Bargaining 多目标 Pareto + 200 场景权重扰动鲁棒性、Zeng 2018 重叠 PCR + BsaI Golden Gate 完整载体模拟；自检审计 94/94 PASS、独立复算 5/5 PASS、83 项测试通过 | 仅覆盖 20 基因高关联子集，不是 47 基因全量矩阵；`SG04` 采用 2877 bp 整码删除、`SG12` 结构域 C 端损失、`SG07`/`SG15` 退化为域外切点，**与“不放宽结构域覆盖”的硬约束冲突**；共敲载体采用 `off_max_cfd_nocut` 门控导致总 CFD 可到 1.0，偏离既有 v1.5 口径；`Pubi-H/B` 骨架需与实验室实物核对 | **算法科学性第一、最佳增强候选；作为后续融合升级模块保留** |
| **wujiaqin**（`wujiaqin @ 58cf53a`） | 47 基因候选池 / 94 guide；迭代 5 bulge 感知配对重选；20 基因 / 18 载体 / 40 盒 pYL 构建表 | 端到端**无缓存干净重跑**并逐字节对账；自建 bulge 脱靶扫描与 bCFD 闸门，敢于暴露问题并如实列出 5 个未决基因；`pyl_docx_vectors.py` 严格按 2014 版单子叶 pYL 说明书流程生成构建表；审计 52 OK / 2 WARN / 0 PROBLEM | 交付 40 条 guide 中仍有 **8 条 bulge bCFD > 0.6**（跨不过自设闸门）；5 个 unresolved 基因保留迭代 4 旧配对；bCFD 是 CFD 的透明扩展、未经实验校准；主体仍沿用迭代 4 选点，非全局重构 | **可复现性与独立审计标杆；bulge 审计与端到端复现规范值得吸收** |
| **wuhaoyu**（`why @ c5918c5`） | 基线 + 双基因共敲联合优化；20 基因 / 18 载体 / 40 guide；24 种盒序穷举；U3–U6a 说明书兼容启动子布局 | 共敲 guide 联合优化收益明确（COK01 min RS2 0.4385→0.6430、域内靶点 2→4；COK02 残余最大 CFD 0.4840→0.3683、残余 CFD 总和 17.75→14.45）；盒序 24 排列优化；审计 53 项 0 FAIL、68 项测试通过；提供分步载体构建手册 | 实质优化集中在 COK01/COK02 两个共敲载体，其余 16 个单基因载体沿用基线 guide，未按 bulge/isoform/BsaI 等新约束重新验证；残余 CFD 口径允许总 CFD 含预期共切达 1.0；整体属增量优化而非全量重构 | **Phase B 盒序优化与说明书兼容布局的最佳组件来源** |
| **liu-112**（`liu-112 @ 5eab0f4`） | 4 个基因 / 2 套双敲 4-guide 组合比较；共同脱靶风险筛选 | 提出并实现**跨 guide 共同脱靶硬规则**：不同 guide 对同一非预期切点均有 CFD ≥0.2 命中即淘汰该组合；COK02 `V2-089` 通过新旧门槛入选，COK01 明确报告无可行解（符合宁缺毋滥原则）；603 s 无缓存通跑；测试通过（68 passed / 2 skipped） | 仅覆盖 2 对共敲基因，不是完整设计流程 | **跨 guide 共同脱靶规则值得并入后续版本** |

### 1.2 为什么选 `vfinal3_revision1`

1. **方向契合**：它是 5 份 MVP 中唯一同时满足「47 基因全量覆盖 + 不放宽任何安全/结构域/Bulge/BsaI 硬约束 + 如实报告无合格设计」的方案；其余方案或缩窄到 20 基因子集，或保留了超闸门/域外/大片段取舍。
2. **安全闭环**：把内部 BsaI 位点（含启动子跨边界）提升为 Phase A 硬过滤；对已批准替换做 13 项复核；对 `LOC_Os02g45054` 维持 `no_valid_design` 而不降低 0.7 阈值；对 `LOC_Os03g20310 g2`、`LOC_Os11g02480` 维持 `review_required`。
3. **可审计性**：47 基因 / 94 槽位状态台账、Phase A 自动审计 0 失败、Phase B 17 项检查 0 FAIL、文件一致性 7 PASS、正式纳入对账 10 PASS、载体兼容性 7 PASS，且 `recipient_validation_pending` 未被改写为已验证。

> 说明：aleph31 在算法深度与交付完备性（完整质粒、多策略鲁棒性、剪接体一致性）上明显领先，但其对个别基因的域覆盖取舍与项目硬约束冲突。评审决定保留其最强组件列入下一版融合路线（见第五节），本次不替换主干，以保证 main 现行方法唯一且约束口径一致。

---

## 二、主干算法（vfinal3_revision1）概览

算法代码已落地到 `Rice-SA-TF/modules/crispr/`（源自 `daijunwei @ e73f731`，逐字节对应 `daijunwei` 分支的 vfinal3_revision1 实现）。

### Phase A：全基因组靶点设计与硬约束准入

- **候选集**：47 个候选 SA-TF（Top-3 家族 36 个 + 其他家族高关联 11 个），共 94 个 guide 槽位；参考基因组 MSU release 7 / IRGSP-1.0（日本晴）。
- **On-target**：Doench Rule Set 2（RS2）与 DeepSpCas9 活性评分（`data/rs2_model_nopos.json`、`data/deepspcas9.onnx`）；按 `ot_key=deepspcas9` 排序。
- **脱靶**：Doench 2016 CFD 全 PAM（≤4 错配）最大 CFD ≤0.6（保留 0.7 fallback 定义但本次不降档）；冗余双敲的预期共切单列 `cocut` 口径。
- **Bulge 闸门**：CRISPR-Bulge 五折 ONNX 集成模型（`data/crispr_bulge/`），按 `0.9/0.5/0.8` 工程阈值输出 `pass / manual_review / hard_exclude`（试运行配置，**不是已验证的生物学安全阈值**）。
- **结构与剪接体约束**：Pfam/InterPro 蛋白空间合并结构域；`cov_mode=prefer` 覆盖全部注释异构体；严格域内优先，不为凑满矩阵而放行域外候选。
- **BsaI 硬过滤（vfinal3_revision1 P0）**：同时检查正向 `GGTCTC` 与反向互补 `GAGACC`，覆盖 protospacer、19/20 nt 表达 spacer、四种启动子（OsU3/OsU6a/OsU6b/OsU6c）的 promoter|spacer 跨边界、spacer+scaffold+terminator 与最终表达盒；命中即淘汰并逐条留痕。
- **其他**：GC/多聚 T/与 scaffold 配对等坏靶规则；每条基因 2 条 guide 且切点间距 ≥50 bp；6 条已批准替换经 13 项复核通过。
- **状态机（vfinal3_revision1 原状态，最终决策见下）**：94 槽位结果 `approved=86 / conditional=3 / review_required=3 / no_valid_design=2`；基因级 `approved=41 / conditional=3 / review_required=2 / no_valid_design=1`；**正式 Phase B 纳入 44 基因 / 88 条 guide**；全部槽位 `recipient_validation_status=recipient_validation_pending`。
- **未纳入基因（最终）**：`LOC_Os02g45054`（no_valid_design）、`LOC_Os03g20310`（无合格配对，最终排除）、`LOC_Os11g02480`（旁系风险/域外，最终排除），详见下方最终决策。

### Phase B：引物与载体组装方案

- Method 2 重叠 PCR 引物（`gR-T#` / `U#-T#`）、Golden Gate 第二轮位置引物（`B-R/2`、`2/3`、`3/4`、`4/B-L` 等按 pYL 体系配对）。
- T0 判型扩增/测序引物（每靶点多对备选 + 内部测序引物）、菌落 PCR 与酶切鉴定方案、载体构建表。
- 在该配置下最近一次全量运行产出（结果文件仅本地存档，不入仓库）：`build_plan.tsv` 88 行、`primers_order.tsv` 457 行、`amplicon_primers.tsv` 524 行；Phase B 审计 17 项检查 0 FAIL，文件一致性 7 PASS，正式纳入对账 10 PASS，载体兼容性 7 PASS（含 `protocol_confirmation_pending` 待确认清单）。

### 最终决策（2026-12-19 定稿，`vfinal4_final`；本地存档含完整决策台账 D01–D17）

- **3 个待决基因最终排除为 `no_valid_design`**：
  - `LOC_Os03g20310`（OsTGA3）：无同时满足严格域内 + 间距 ≥50 bp + 可接受活性的配对；49 bp 间距替代与低活性域内替代均不接受，整基因排除；
  - `LOC_Os11g02480`（OsWRKY46）：fallback guide 均域外，`AACAGCAGCTCAAAGATCGT` 对 `LOC_Os12g02420` 存在旁系 1-mismatch + 高风险 bulge，整基因排除；
  - `LOC_Os02g45054`（OsIDD4/SID1）：维持 `no_valid_design`，0.7 阈值不降低。
  - 最终状态：94 槽位 = **approved 85 / conditional 3 / no_valid_design 6**；47 基因 = **approved 41 / conditional 3 / no_valid_design 3**；**0 个 `review_required`**；正式 Phase B 仍为 **44 基因 / 88 条 guide**（与 vfinal3_revision1 逐字节一致）。
- **3 个 `conditional` 槽位**（`LOC_Os02g03960 g2`、`LOC_Os11g02520 g2`、`LOC_Os12g02440 g2`）保留为已纳入 Phase B 的辅助设计，条件标注不变。
- **载体/引物协议统一按 2018 发布版协议 + 项目现行约定**：2 盒 `OsU6a(LacZ)—OsU6c`、4 盒 `OsU6a→OsU6c→OsU3→OsU6b`；Pps/Pgs（2018 Table 2/3）、SP-L1/L2/R、菌落 PCR、MluI/SpeI（2018 亦允许 AscI）均按现行流程；不采用 2014-07-05 旧讲义 `U3—U6a`；VP-1/3/4/5/6 关闭，VP-7（BsaI 活性检测）保留为湿实验前置 SOP。
- **实际骨架核对（2026-12-19 补充更新）**：已收到实验室提供的 `pYLCRISPR/Cas9Pubi-H.dna` 图谱文件（SnapGene 二进制，17619 bp），通过新增 `fusion/backbone_verify.py` 完成核对（见 5.4）：其 Golden Gate 克隆接口（BsaI B-L/B-R、689 bp stuffer、黏端 `CGAG/CGGT`、侧翼 ±200 bp）与公开参考 KR029109.1 逐碱基一致，44 个双盒构建 / 88 条 guide 兼容性保持（用提供图谱重算 44/44 compatible、最终质粒 BsaI=0）；图谱与参考存在 18 个编辑事件 / 净 +1200 bp 差异（1199 bp 骨架插入、HygR p.A95S、CaMV 35S 与 ubi1 启动子变异及 ubi1 模糊碱基 N 等），D07 更新为“Golden Gate 设计部分关闭、差异位点待湿实验核对”（见 5.4 清单）；正式 44 基因 / 88 条 guide 与 Phase B 表未改动。
- **fusion audit 发现处理（只读信号，不改正式集合，均记入 T0 优先 watchlist）**：bCFD 12 条 >0.6（10 基因，最高 0.7828）/ 30 watch 保留原正式集，bCFD 未校准不新增硬门控（D13）；RAP-DB 4 条 discordant（`LOC_Os03g08490 g1/g2`、`LOC_Os09g24820 g1/g2`）按 MSU7 主注释保留并列为 T0 优先验证（D14）；36 行引物热力学提示保留现有引物、列为下单前优先核对（D15）。
- **受体材料验证**：所有槽位继续保留 `recipient_validation_pending`（无受体材料序列，不能以参考基因组代替）；功能/表型为注释层面推断，需湿实验验证。
- **无需重跑 Phase A/B**：最终决策未改变 44/88 正式集合与 Phase B 引物；已重跑 fusion audit 与全量测试（74 passed / 30 skipped）。

---

## 三、目录结构（main 清理后）

```text
水稻SA/
├── README.md                          # 本文件：定位、评审结论、算法与复现说明
├── .gitignore                         # 屏蔽数据库/结果/文档/手稿等仅本地内容
├── .gitattributes                     # 数据不再入库（LFS 配置已停用）
└── Rice-SA-TF/
    ├── run_pipeline.py                # 全流程入口
    ├── config/config.yaml             # 项目配置（物种、数据库路径、权重等）
    ├── environment/environment.yaml   # 运行环境
    ├── input/target_genes.csv         # 9 个 SA 通路靶基因（方法输入定义）
    ├── workflow/Snakefile             # Snakemake 工作流（模块 0–8）
    ├── modules/
    │   ├── common/                    # 公共读取/配置/日志/快照工具
    │   ├── gene_annotation/           # Module 1 基因注释
    │   ├── promoter/                  # Module 2 启动子
    │   ├── motif/                     # Module 3 motif 分析
    │   ├── expression/                # Module 4 表达证据
    │   ├── integration/               # Module 5 证据整合
    │   ├── report/                    # Module 6 报告与质控
    │   ├── phylogeny/                 # Module 7 系统发育
    │   ├── homology/                  # Module 8 同源扫描
    │   └── crispr/                    # 主干 CRISPR 算法（vfinal3_revision1）
    │       ├── design_targets.py      # Phase A：靶点枚举/评分/脱靶/准入
    │       ├── design_primers.py      # Phase B：引物/表达盒/组装方案
    │       ├── design_coknock.py      # 双基因共敲 4 盒载体
    │       ├── design_high_assoc.py   # 高关联单基因 2 盒载体
    │       ├── design_other_family.py # 其他家族高关联载体
    │       ├── bsai_filter.py         # 内部 BsaI 位点硬过滤（含跨边界）
    │       ├── on_target.py / on_target_deep.py   # RS2 / DeepSpCas9
    │       ├── off_target.py / bulge_scan.py / bulge_risk_audit.py / crispr_bulge_model.py
    │       ├── crisot_score.py        # CRISOT 特异性（需本地 CRISOT，可选）
    │       ├── safety_gate.py / phaseB_audit.py / *reconciliation* / vfinal3r1_* 审计与复审脚本
    │       ├── fusion/                # fusion audit 增强层（只读交叉审计，不修改主干准入）
    │       │   ├── bcfd.py            # wujiaqin：透明 bulge-extended CFD (bCFD) 全基因组扫描
    │       │   ├── isoform.py         # aleph31：RAP-DB 2026 / Ensembl 57 / PRJDB13649 剪接体一致性
    │       │   ├── genotyping_qc.py   # aleph31：SantaLucia NN Tm / 发夹 / 全长 3' 二聚体 QC
    │       │   ├── protocol_compat.py # wujiaqin/wuhaoyu：2014 说明书 vs 现行启动子布局对比
    │       │   ├── backbone_verify.py # SnapGene .dna 解析 + 实际骨架图谱核对（D07）
    │       │   ├── vector_assembler.py# aleph31 Zeng 2018 完整环状质粒组装器（支持自定义骨架图谱）
    │       │   ├── thermo_bulge.py    # aleph31 CRISPRoff/uCRISPR R-loop 热力学 bulge 第二模型（只读审计）
    │       │   ├── spanning_pcr.py    # 基于 Phase B 现有引物的 T0 跨切口缺失 PCR 方案（只读）
    │       │   └── run_fusion_audit.py# 统一 CLI（含双模型 consensus；输出只写本地 results/，不入库）
    │       └── data/                  # 公开模型/权重（cfd_data.json、rs2_model_nopos.json、deepspcas9.onnx、crispr_bulge/*.onnx）
    └── tests/
        ├── test_core.py
        ├── test_crispr.py             # 98 项主干检查（无本地数据时数据依赖项自动 skip）
        ├── test_fusion.py             # 7 项 fusion audit 单元测试
        ├── test_backbone_verify.py    # 6 项实际骨架核对测试
        ├── test_vector_assembler.py   # 5 项载体组装器测试
        ├── test_final_fusion.py       # 5 项最终融合（thermo_bulge / spanning_pcr / consensus）测试
        ├── test_tf_family_members.py
        └── data/azimuth_1000guides.csv
```

**明确不在 main 的内容**（全部位于本地存档）：`Rice-SA-TF/database/`、`Rice-SA-TF/results/`、`Rice-SA-TF/logs/`、`Rice-SA-TF/work/`、`/work/`、`/grant_docs/`、`/bg/`、`/crispr-vector-web/`、`/external_input_20261203/`、`/stage1_notes/`、`/stage2_notes/`、`/manual_cloning_notes/`、`/crispr_ge_input_pkg_20261202.md`、`/paralog_ko_plan_20261204.docx`、`/NOTICE_main.txt`。

---

## 四、环境、测试与复现

### 4.1 环境

- 基础环境见 `Rice-SA-TF/environment/environment.yaml`（Python 3.11、numpy、scipy、pandas、matplotlib、pyyaml、snakemake、biopython 等）。
- 推荐直接使用本地已有的 Python 3.12 环境；`deepspcas9.onnx` 与 `crispr_bulge/*.onnx` 为纯 NumPy 推理，不需要 GPU；`fusion/vector_assembler.py`（aleph31 载体组装器）需要 `biopython`（已加入 environment.yaml 的 pip 依赖）。
- 可选：CRISOT（`crisot_score.py` 与 `candidate_crisot_screen.py` 需要 `--crisot-dir` 指向本地官方 CRISOT 副本，原位于 `work/crisot/CRISOT`，不在 main）。

### 4.2 测试

```bash
# 在仓库根目录执行（无本地结果数据时，依赖结果文件的测试自动 skip）
python -m pytest Rice-SA-TF/tests -q
# 清理后实测：90 passed, 32 skipped（纯方法代码，含 fusion audit 7 项、backbone_verify 6 项、vector_assembler 5 项与 final fusion 5 项测试；本地提供 .dna/质粒模板时 2 项集成测试额外通过，共 92 passed / 30 skipped）
# 完整数据环境（daijunwei 分支 / 本地恢复结果）主干实测：98 passed
```

### 4.3 本地数据摆放与复现

实验数据不在仓库中，复现前请把本地存档目录中的对应内容放回（或软链接到）仓库工作区：

```text
Rice-SA-TF/
├── database/        <- 从 存档\Rice-SA-TF\database\ 恢复（MSU7 基因组/注释、RAP-DB、Ensembl、motif、表达数据等）
├── results/         <- 从 存档\Rice-SA-TF\results\ 恢复（前期模块产物与 09_crispr 结果）
├── logs/            <- 可选（运行日志）
└── work/            <- 可选（本地缓存/工具；CRISOT 等）
```

常用入口（全部从仓库根目录 `水稻SA/` 或 `Rice-SA-TF/` 执行）：

```bash
# 1) Phase A 靶点设计（Top-3 家族）
python Rice-SA-TF/modules/crispr/design_targets.py --families "WRKY,AP2/ERF,bZIP"

# 2) Phase B 引物与组装方案（传入 Phase A guides_selected.tsv，指定输出目录）
python Rice-SA-TF/modules/crispr/design_primers.py \
  --guides-tsv Rice-SA-TF/results/09_crispr/guides_selected.tsv \
  --out-dir Rice-SA-TF/results/09_crispr/phaseB_check --flank 1000

# 3) 双基因共敲 / 高关联载体 / 其他家族
python Rice-SA-TF/modules/crispr/design_coknock.py
python Rice-SA-TF/modules/crispr/design_high_assoc.py
python Rice-SA-TF/modules/crispr/design_other_family.py --skip-phasea

# 4) 审计与复审（按需）
python Rice-SA-TF/modules/crispr/audit_results.py
python Rice-SA-TF/modules/crispr/phaseB_audit.py

# 5) fusion audit 增强层（只读交叉审计；数据在何处就指向何处）
python Rice-SA-TF/modules/crispr/fusion/run_fusion_audit.py \
  --rice-root "<archive>/Rice-SA-TF" \
  --steps bcfd,isoform,genotyping,protocol --workers 8

# 6) 实际骨架图谱核对（SnapGene .dna / FASTA；只读审计，输出仅写本地 results）
python Rice-SA-TF/modules/crispr/fusion/backbone_verify.py \
  --backbone-dna "<path>/pYLCRISPR Cas9Pubi-H.dna" \
  --reference-fasta "<archive>/results/sensitivity_v1.1/wp3_backbone_provenance/reference_backbone.fasta" \
  --build-plan "<archive>/results/09_crispr/daijunwei/phaseB_vfinal3_revision1/build_plan.tsv" \
  --guides-tsv "<archive>/results/09_crispr/daijunwei/phaseA_vfinal3_revision1/vfinal3_revision1_guides_formal.tsv" \
  --out-dir "<archive>/results/09_crispr/daijunwei/backbone_verification_20261219"
```

说明：不同脚本的具体参数/输出目录以各模块顶部 docstring 为准；`vfinal3r1_*` 脚本是本次正式版本的审计与复审记录入口。**请勿把运行产生的 `results/`、`database/`、`logs/` 等再提交到 main。**

---

## 五、fusion audit 增强层（2026-12-19 已并入）与后续路线图

在不改动 vfinal3_revision1 任何准入硬约束的前提下，把其他 MVP 中经过独立验证的审计/QC 能力整合为 `Rice-SA-TF/modules/crispr/fusion/`（只读交叉审计层，输出只写本地 `results/`，不入库）。

### 5.1 已并入模块与贡献归属

| 模块 | 贡献来源 | 功能 | 是否改变主干准入 |
|---|---|---|---|
| `fusion/bcfd.py` | **wujiaqin（May-597）**（`bulge_off_target.py` 的 `BulgeScanner`/bCFD 评分 + `bulge_audit.py` 的区域 brute-force 交叉核查） | Cas-OFFinder 式全基因组 RNA/DNA bulge（1–2 nt，≤4 错配，NGG，双链）穷举扫描 + 透明 bCFD 扩展评分；`scan_region_bruteforce` 提供无索引区域穷举对照；作为独立 second-model 交叉审计，标出 >0.6 / 0.5–0.6 的 guide | 否（只读审计；不作为唯一准入） |
| `fusion/isoform.py` | **aleph31**（`knockout_bio.RiceIsoformConcordance`） | 用 RAP-DB 2026-02-05 外显子 + Ensembl Plants 57 CDS + PRJDB13649 表达加权，对 88 条正式 guide 的切点做跨注释剪接体一致性审计 | 否（只读审计，差异列入人工复核） |
| `fusion/genotyping_qc.py` | **aleph31**（`knockout_bio.py` DNA_NN4 热力学 + `genotyping_pro._oligo_thermo_ok` 阈值） | SantaLucia & Hicks 2004 NN Tm（含盐/Mg 校正）、全长反平行发夹、全长 3′-锚定自/异二聚体 QC；审计 524 行 amplicon primers | 否（Phase B 引物质控信号） |
| `fusion/protocol_compat.py` | **wujiaqin**（`pyl_docx_vectors.py` 的 2014 说明书 U3–U6a 规则）+ **wuhaoyu**（说明书兼容启动子布局） | 逐基因比较现行 OsU6a–OsU6c 与 2014 单子叶说明书 OsU3–OsU6a 的 19/20 nt 规则差异，量化 VP-1 待确认项影响 | 否（信息性对比） |
| `fusion/backbone_verify.py` | 本项目（daijunwei） | SnapGene `.dna`/FASTA 解析、与 KR029109 精确差异、Golden Gate 接口、CDS/翻译/模糊碱基与 Phase B 兼容性核对 | 否（只读核对） |
| `fusion/vector_assembler.py` | **aleph31**（`vector_assembler_zeng2018.py`，`aleph31_pro @ df574ca`） | Zeng 2018 Method-2 + BsaI Golden Gate 完整环状质粒组装；支持 SnapGene/FASTA 自定义骨架；Biopython 独立复核与菌落 PCR/测序/酶切方案 | 否（只读模拟） |
| `fusion/thermo_bulge.py` | **aleph31**（`offtarget_pro.py`，`aleph31_pro @ 2630951a`） | CRISPRoff/uCRISPR R-loop 热力学 bulge 第二模型（Sugimoto 1995 / SantaLucia 1998 / 位置惩罚 / Boltzmann 占有率）；全基因组 NGG+NAG+NGA 1-bp≤2mm、2-bp≤1mm、NGA 1-bp≤1mm 扫描；只读第二模型会签 | 否（只读第二模型） |
| `fusion/spanning_pcr.py` | 本项目整合（参考 aleph31 `genotyping_pro` 跨切口 PCR 思路） | 从既有 Phase B `amplicon_primers.tsv` 选择上游 F/下游 R，输出 T0 跨切口缺失 PCR 方案（44/44 基因，优先已验证同 guide 引物对，不新设计引物） | 否（只读交付方案） |
| `fusion/run_fusion_audit.py` | 本项目整合 | 统一 CLI：`--steps bcfd,thermo_bulge,isoform,genotyping,protocol,spanning_pcr,consensus`；`final_guide_audit.tsv` 合并双模型 bulge + RAP-DB 剪接体分层 watchlist | 否（只读审计） |

### 5.2 首轮本地数据审计发现（vfinal3_revision1：88 条正式 guide / 524 行引物；结果留在本地存档，不入库）

- **wujiaqin bCFD 交叉审计**：对 88 条正式 guide 完成全基因组 bulge 扫描（8 线程约 631 s）——**46 pass / 30 watch / 12 fail_bulge_gate（>0.6）**，最高 bCFD 0.7828（`LOC_Os06g39906 g1`，DNA 1-nt bulge + 4 mm）；12 条 fail 分布于 10 个基因（`LOC_Os02g16680 g1`、`LOC_Os03g08460 g2`、`LOC_Os05g10620 g1`、`LOC_Os05g25770 g2`、`LOC_Os05g50310 g1`、`LOC_Os06g39906 g1`、`LOC_Os08g42400 g1/g2`、`LOC_Os09g24820 g1`、`LOC_Os12g02440 g1/g2`、`LOC_Os12g37415 g2`）。该口径与主闸门 CRISPR-Bulge ONNX 模型存在差异（bCFD 是透明扩展而非实验校准概率），仅作为**独立人工复核信号**，不替代主闸门、不自动改动正式集合；逐条明细见本地存档 `fusion_audit_vfinal3_revision1/bcfd_guide_audit.tsv`。
- **aleph31 剪接体一致性审计**：88 条中 **4 条 RAP-DB 不一致**——
  - `LOC_Os03g08490 g1/g2`（Chr3:4368051 / 4367991）：落在 MSU7 CDS 但位于 RAP-DB 2026 注释的内含子区；
  - `LOC_Os09g24820 g1/g2`（Chr9:14812967 / 14812878）：位于 RAP-DB/Ensembl 注释的 UTR 而非 CDS；
  - 另有 15 条在 Ensembl 57 中非 constitutive 或表达加权覆盖 <1（含上述 4 条），最低覆盖 0.0。以上作为**人工复核项**提交（不自动改写正式集合，不自动拒绝）。
- **aleph31 引物热力学 QC**：524 行扩增引物中 36 行带提示——30 行 `|ΔTm_NN|>4°C`、6 行 3′-二聚体风险、0 行 Tm 超出 50–68°C；建议优先复核这些引物对（详见本地 `genotyping_qc_details.tsv`）。
- **启动子布局兼容性对比（信息性，非要求复核）**：项目既定约定、既有 `manual_cloning_notes/载体序列表.csv`（32 基因 / 64 盒全部为 OsU6a + OsU6c）、`constants.PROMOTER_CYCLE` 及 vfinal3_revision1 一致，现行布局均为 `OsU6a–OsU6c`，**按现行约定无需改动**。该对比仅说明“若实验室实物 kit 实际要求 2014 说明书 `OsU3–OsU6a` 布局”这一假设情形下的影响：44 个正式基因中 25 个的 19/20 nt spacer 规则会变化（当前 30 条 19 nt → 17 条）。该载体协议待确认项原已列在 vfinal3_revision1 自身的 `VECTOR_PROTOCOL_PENDING_ITEMS.txt`（VP-1），fusion 仅量化影响，不新增复核要求；实验室确认实物试剂盒与现行 OsU6a/OsU6c 体系一致后即可按现行结果执行。
- **重要原则**：以上都是只读审计信号，**不自动修改 vfinal3_revision1 的 88 条正式 guide、Phase B 引物与状态机，不降低/放宽任何硬约束**；任何变更需人工复核并走审批/重跑流程。

### 5.3 尚未并入的路线图（按优先级）

1. **aleph31**：`vector_assembler_zeng2018.py` 完整环状质粒模拟组装 + Biopython 独立复核（已并入 `fusion/vector_assembler.py` 并支持自定义骨架图谱，已用实验室提供图谱 `pYLCRISPR/Cas9Pubi-H.dna` 实跑 44/44 构建通过，见 5.4/5.5）；`offtarget_pro.py` 的 CSR 1-bp/2-bp/NGA 完备 bulge + CRISPRoff R-loop 热力学（**2026-12-20 已并入 `fusion/thermo_bulge.py` 作为第二模型，见 5.6**）；`vector_opt_pro.py` 7 策略 Nash-Pareto + 200 场景 ±30% 权重扰动（仍列路线图，仅限 gate-pass 候选内排序）；`genotyping_pro.py` 全基因组单拷贝、旁系 3′-端特异性、跨切口缺失 PCR（Tm/发夹/二聚体 QC 已并入，跨切口方案以 `fusion/spanning_pcr.py` 基于现有引物实现，全基因组新引物设计仍列路线图）。
2. **wujiaqin（May-597）**：无缓存端到端逐字节重跑规范；将 bCFD 与 CRISPR-Bulge 三方会签作为发布前检查之一（2026-12-19 补充：`bulge_audit.py` 的区域 brute-force 交叉核查 `scan_region_bruteforce` 已并入 `fusion/bcfd.py` 并加测试；2026-12-20 双模型会签已落地，见 5.6）。
3. **wuhaoyu**：4 盒载体 24 种盒序穷举优化与 `U3-U6a(-U6b-U6c)` 说明书兼容布局；按实际 pYL 说明书生成分步构建手册。
4. **liu-112**：跨 guide 共同脱靶风险硬规则（同一残余切点 CFD≥0.2 的共享命中即拒绝组合），并入共敲/多靶点 Phase B 复核。

### 5.4 实际骨架图谱核对（`backbone_verify`，2026-12-19 补充）

- **模块**：`Rice-SA-TF/modules/crispr/fusion/backbone_verify.py`（纯 Python，无第三方依赖）：解析 SnapGene 二进制 `.dna`（序列、feature、引物、Notes 元数据）或 FASTA；环状旋转对齐参考序列并输出精确编辑事件；核查 BsaI Golden Gate 接口、项目引物结合位点、CDS 翻译/模糊碱基、Phase B 双盒构建兼容性。只读审计，输出只写本地 results，不入库。
- **输入文件**：实验室提供的 `pYLCRISPR Cas9Pubi-H.dna`（归档副本 SHA256 `4b1dd9ed5721122c7c02d3d43f3ad4021bcde0bf6f8a1a8ac0ca27176eff3365`；17619 bp；SnapGene 元数据 Created 2021-03-23 / LastModified 2021-05-11 / Type Synthetic / `ConfirmedExperimentally=0`）；公开参考为 GenBank KR029109.1（16419 bp）。
- **核对结论**（完整报告见本地存档 `results/09_crispr/daijunwei/backbone_verification_20261219/` 的 `BACKBONE_VERIFICATION_REPORT.md` 与 `D07_BACKBONE_ADDENDUM.md`，不入库）：
  - **Golden Gate 克隆接口与参考完全一致**：全序列恰好 2 个 BsaI 位点（B-L `GAGACC` @5222，B-R `GGTCTC` @5899），689 bp stuffer 与侧翼 ±200 bp 逐碱基一致，黏端 `CGAG/CGGT` 一致；克隆模块内部差异 0；SP-L1/SP-R/Cas9-f/Cas9-r 结合位点保持。
  - **与 Phase B 兼容性**：44 基因 / 88 盒配对（`B-R/2 + 2/B-L`、OsU6a+OsU6c）全部匹配；以提供图谱为骨架复用 WP3 兼容性审计逻辑重算：88/88 guide、44/44 构建 compatible，最终质粒 BsaI=0，模拟环状质粒长度 18437–18439 bp（每个较参考骨架构建 +1200 bp）。
  - **图谱 vs 参考差异**：18 个编辑事件（6 替换、7 插入共 1206 bp、5 缺失共 6 bp；净 +1200 bp）；碱基一致率 99.9269%（16407/16419，不含 gap 列），全长一致率 93.0894%（16407/17625，含 1199 bp 插入空位列）。重点：1199 bp 未注释骨架插入（uploaded 12243–13441，pCAMBIA 骨架区、T-DNA 与克隆模块之外）；HygR p.A95S（ref 1060 / uploaded 14877）；CaMV 35S promoter 及相邻区 4 个变异；ubi1 promoter 3 个变异（含模糊碱基 N @17361；Cas9 CDS 区间 0 差异）；pVS1 RepA/骨架若干 indel/SNP。
  - **D07 更新**：由“无骨架文件、不可计算核对”更新为 `USER_PROVIDED_BACKBONE_MAP_AUDITED`：Golden Gate/guide 设计部分关闭（正式集合与 Phase B 不变、无需重跑）；图谱差异位点与 BsaI 活性检测（VP-7）、受体序列验证（D17）仍列为湿实验核对项（差异核对清单见本地存档 `D07_BACKBONE_ADDENDUM.md`）。`recipient_validation_pending` 保持不变。

### 5.5 aleph31 载体组装器并入与实际骨架实跑（2026-12-19 补充）

- **模块**：`Rice-SA-TF/modules/crispr/fusion/vector_assembler.py`，源自 aleph31 MVP `vector_assembler_zeng2018.py`（`aleph31_pro @ df574ca`；共同作者 Aleph31），并做两项适配：
  1. 支持任意自定义骨架图谱（SnapGene `.dna` 或 FASTA，经 `backbone_verify.load_sequence_file` 解析并把 SnapGene feature 转为 GenBank 注释），不再局限于公开 KR029109/110；
  2. 新增 CLI：从 Phase B `build_plan.tsv` 读取 44 基因/88 盒，输出完整 `.gb/.fasta` 质粒序列及组装校验/黏端审计/菌落 PCR/测序/酶切方案表；只读模拟，结果仅写本地 results。
- **实际骨架实跑结果**（输出在本地存档 `results/09_crispr/daijunwei/backbone_verification_20261219/aleph31_vector_assembler/`，不入库）：
  - 以实验室提供图谱 `pYLCRISPR/Cas9Pubi-H.dna`（17619 bp）为骨架，**44/44 基因、88/88 表达盒全部组装成功并独立 Biopython 复核通过**；
  - 最终环状质粒长度 **18437–18439 bp**（与 `backbone_verify`/WP3 模拟一致，较参考骨架构建 +1200 bp）；最终 BsaI 位点 **0**；
  - 验证检查 **660 项全部 PASS**（长度、BsaI=0、MluI/AscI/SpeI 酶切带、SP-L1/SP-R、cassette 完整性、骨架 CDS 的 DNA+蛋白一致）；Potapov 黏端审计 44/44 PASS；88/88 formal guide 一致；
  - 输出：`vectors/*.gb`、`vectors/*.fasta`（各 44 个）、`vector_assembly_summary.tsv/json`、`vector_assembly_verification.tsv`、`overhang_audit.tsv`、`colony_pcr_plan.tsv`、`sequencing_plan.tsv`、`digest_plan.tsv`、`backbone_used.gb`。
- **复现命令**：
  ```bash
  python Rice-SA-TF/modules/crispr/fusion/vector_assembler.py \
    --backbone-dna "<archive>/results/09_crispr/daijunwei/backbone_verification_20261219/input/pYLCRISPR_Cas9Pubi-H.dna" \
    --plasmid-dir "<archive>/MVP代码归档/crispr_aleph31/data/plasmids" \
    --build-plan "<archive>/results/09_crispr/daijunwei/phaseB_vfinal3_revision1/build_plan.tsv" \
    --guides-tsv "<archive>/results/09_crispr/daijunwei/phaseA_vfinal3_revision1/vfinal3_revision1_guides_formal.tsv" \
    --out-dir "<archive>/results/09_crispr/daijunwei/backbone_verification_20261219/aleph31_vector_assembler"
  ```
- 说明：`--plasmid-dir` 只需 4 个启动子模板 FASTA（KR029103/105/107/108，公开质粒序列，仅本地存档提供，不入 main）；随机/自定义骨架也可通过 FASTA 输入。正式 44 基因 / 88 条 guide 与 Phase B 表未做任何修改。

### 5.6 最终融合发布 `vfinal4_fusion_20261220`（2026-12-20）

- **正式集合冻结**：仍为 vfinal4_final 的 **44 基因 / 88 条 guide / 44 个 2 盒载体**，未修改任何 guide、Phase B 引物/订单、硬约束或 D01–D17 最终决策；本次仅新增只读审计/交付模块并生成最终发布审计报告。
- **新增模块**：
  1. `fusion/thermo_bulge.py`：源自 aleph31 Pro V2 `offtarget_pro.py`（`aleph31_pro @ 2630951a`）的 CRISPRoff/uCRISPR R-loop 热力学 bulge 第二模型（Sugimoto 1995 / SantaLucia 1998 / 位置惩罚 / Boltzmann 占有率；NGG+NAG+NGA，1-bp≤2mm、2-bp≤1mm、NGA 1-bp≤1mm）；只读第二模型会签。
  2. `fusion/spanning_pcr.py`：从既有 Phase B `amplicon_primers.tsv` 选择跨切口 F/R 引物，输出 T0 跨切口缺失 PCR 方案（不新设计引物）。
  3. `fusion/run_fusion_audit.py` 扩展 `thermo_bulge`、`spanning_pcr`、`consensus` 步骤；`final_guide_audit.tsv` 合并双模型 bulge + RAP-DB 剪接体分层 watchlist。
- **最终审计结果**（输出在本地存档 `results/09_crispr/daijunwei/FINAL_vfinal4_fusion_20261220/`，不入库）：
  - wujiaqin bCFD（88 条）：**46 pass / 30 watch / 12 fail（>0.6）**，max 0.7828；
  - aleph31 thermo_bulge（88 条）：**45 pass / 32 watch（0.25–0.60）/ 11 high（≥0.60）**，max 0.9933；
  - 双模型 consensus：**T0=22**（dual_high 1：`LOC_Os12g37415 g2`；single_high 21）、**T1=12**（dual_watch 10；RAP-DB discordant 2 条，另有 2 条因 bulge 归入 T0）、**T2=29**、**clear=25**；
  - RAP-DB 剪接体一致性：4 条 discordant（`LOC_Os03g08490 g1/g2`、`LOC_Os09g24820 g1/g2`）；Ensembl 非 constitutive/覆盖<1 共 15 条；
  - 引物热力学 QC：524 行中 36 行提示（30 行 `|ΔTm_NN|>4°C`、6 行二聚体、0 行 Tm 越界/发夹）；
  - 启动子布局兼容性：信息性对比，若改 2014 说明书布局有 25/44 基因 19/20 nt 规则变化，现行 OsU6a–OsU6c 约定不变；
  - T0 跨切口缺失 PCR 方案：**44/44 基因 ready**（42 个标准 ≤3000 bp；2 个扩展 3001–5000 bp：`LOC_Os01g39330` 3548 bp、`LOC_Os11g29870` 3382 bp）；
  - 实际骨架载体组装：**44/44 通过**，长度 18437–18439 bp，**660 项复核 PASS / 0 FAIL**，BsaI=0，Potapov 黏端 44/44 PASS，88/88 formal guide 一致。
- **原则**：所有 bCFD / thermo_bulge / RAP-DB / 引物 QC 信号均为只读 watchlist（T0/T1/T2），**不自动改写正式 44/88，不自动拒绝或替换**；湿实验前仍执行 D07/D17 实际图谱差异、BsaI 活性检测与受体序列验证。aleph31 Pro V2 47 基因/45 载体版本仍为候选升级池（未并入正式集合，原因见本地存档评估报告）。
- **发布包**：`results/09_crispr/daijunwei/FINAL_vfinal4_fusion_20261220/`（含 `FINAL_RELEASE_vfinal4_fusion_20261220.md`、`fusion_audit/`、`vector_assembly/` 44 个 `.gb/.fasta`、`MANIFEST.sha256`）。
- **测试**：无本地数据 `90 passed / 32 skipped`；本地带 `.dna`/质粒模板 `92 passed / 30 skipped`。

---

## 六、历史分支与贡献记录

| 成员 | 分支 | 最后提交 | MVP 归档位置 | 本轮已并入/参考的贡献 |
|---|---|---|---|---|
| daijunwei（正式主干） | `daijunwei` / `origin/daijunwei` | `e73f731` | 已并入 `Rice-SA-TF/modules/crispr/` | **主干 vfinal3_revision1**：47 基因 Phase A、全量硬约束（DeepSpCas9/CFD/Bulge/结构域/间距/BsaI 硬过滤）、状态机、Phase B、审计与 98 项测试 |
| aleph31 | `aleph31_pro` / `origin/aleph31_pro`（另有 `aleph31`） | `2630951a`（Pro V2 47 基因 + SnapGene Pubi-H 重装；MVP 归档 `df574ca`） | 本地存档 `MVP代码归档\crispr_aleph31` + 评估存档 `aleph31_pro_v2_47genes_review_20261219` | **已并入** `fusion/isoform.py`（RAP-DB 2026/Ensembl 57/PRJDB13649 剪接体一致性）、`fusion/genotyping_qc.py`（SantaLucia NN Tm/发夹/3′二聚体）、`fusion/vector_assembler.py`（完整环状质粒组装+实际骨架）与 `fusion/thermo_bulge.py`（CRISPRoff R-loop 热力学第二模型）；7 策略 Nash-Pareto 重选与全基因组新引物设计仍列 5.3 路线图（不替代正式集合） |
| wujiaqin | `wujiaqin` / `origin/wujiaqin` | `58cf53a` | 本地存档 `MVP代码归档\crispr_wujiaqin` | **已并入** `fusion/bcfd.py`（透明 bCFD bulge 全基因组扫描）与 `fusion/protocol_compat.py`（2014 说明书启动子规则来源）；无缓存端到端重跑规范列入 5.3 |
| wuhaoyu | `why` / `origin/why`（另有 `shitboy-wuhaoyu`） | `c5918c5` | 本地存档 `MVP代码归档\crispr_wuhaoyu` | **已参考**：`protocol_compat.py` 的 2014 说明书 U3–U6a 布局口径；24 盒序优化与构建手册列入 5.3 |
| liu-112 | `liu-112` / `origin/liu-112` | `5eab0f4` | 本地存档 `MVP代码归档\crispr_liu-112` | 跨 guide 共同脱靶硬规则列入 5.3 路线图（尚未并入代码） |

各人原始结果与说明 README 已完整保存在本地存档 `Rice-SA-TF/results/09_crispr/<成员>/` 及 `MVP代码归档/` 中；Git 历史分支仍可追溯，main 工作树不再保留数据副本。

---

## 七、提交纪律

- main 只允许提交方法/算法代码、配置、测试、环境与文档（README）；**禁止提交任何实验数据、数据库、结果表、日志、缓存、grant_docs、bg、执行说明、载体网页与手稿**。
- 任何新结果请保存在本地 `Rice-SA-TF/results/`（已 gitignore），必要时通过本地归档/外部存储管理；不要再把 main 当作数据仓库。
- 提交前请运行 `python -m pytest Rice-SA-TF/tests -q`，并确认 `git status` 中不包含任何数据文件。
