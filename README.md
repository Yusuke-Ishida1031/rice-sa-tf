# Rice SA-TF CRISPR/Cas9 敲除载体设计算法仓库

本仓库是「基于启动子 motif 反向筛选水稻 SA 合成通路候选转录因子」项目的 **方法与算法代码库**，核心任务是对候选 SA-TF 进行 CRISPR/Cas9 敲除靶点（guide）设计、T0 判型引物设计与 pYLCRISPR/Cas9 载体组装方案设计。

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
- **状态机**：94 槽位结果 `approved=86 / conditional=3 / review_required=3 / no_valid_design=2`；基因级 `approved=41 / conditional=3 / review_required=2 / no_valid_design=1`；**正式 Phase B 纳入 44 基因 / 88 条 guide**；全部槽位 `recipient_validation_status=recipient_validation_pending`。
- **未纳入基因**：`LOC_Os02g45054`（no_valid_design，域内候选脱靶超阈，不放宽）、`LOC_Os03g20310`（g2 review_required，49 bp 间距替代被拒）、`LOC_Os11g02480`（review_required，旁系风险未解决）。

### Phase B：引物与载体组装方案

- Method 2 重叠 PCR 引物（`gR-T#` / `U#-T#`）、Golden Gate 第二轮位置引物（`B-R/2`、`2/3`、`3/4`、`4/B-L` 等按 pYL 体系配对）。
- T0 判型扩增/测序引物（每靶点多对备选 + 内部测序引物）、菌落 PCR 与酶切鉴定方案、载体构建表。
- 在该配置下最近一次全量运行产出（结果文件仅本地存档，不入仓库）：`build_plan.tsv` 88 行、`primers_order.tsv` 457 行、`amplicon_primers.tsv` 524 行；Phase B 审计 17 项检查 0 FAIL，文件一致性 7 PASS，正式纳入对账 10 PASS，载体兼容性 7 PASS（含 `protocol_confirmation_pending` 待确认清单）。

### 已明确保留的未决/待确认项

- 3 个 `review_required` 槽位（`LOC_Os03g20310 g2`、`LOC_Os11g02480 g1/g2`）的人工终审；
- `LOC_Os02g45054` 维持 `no_valid_design`，不降低脱靶阈值；
- 载体协议 7 项 `protocol_confirmation_pending`（OsU6a→OsU6c 启动子组合、实际 pYL 质粒版本、SP-L1/L2/R 与说明书 SP1/SP2 对应、U6c 末位测序、菌落 PCR、诊断酶切、BsaI 活性检测）；
- 受体材料序列验证全部 `recipient_validation_pending`；功能/表型判断为注释推断，未经湿实验验证。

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
    │       └── data/                  # 公开模型/权重（cfd_data.json、rs2_model_nopos.json、deepspcas9.onnx、crispr_bulge/*.onnx）
    └── tests/
        ├── test_core.py
        ├── test_crispr.py             # 98 项检查（无本地数据时数据依赖项自动 skip）
        ├── test_tf_family_members.py
        └── data/azimuth_1000guides.csv
```

**明确不在 main 的内容**（全部位于本地存档）：`Rice-SA-TF/database/`、`Rice-SA-TF/results/`、`Rice-SA-TF/logs/`、`Rice-SA-TF/work/`、`/work/`、`/grant_docs/`、`/bg/`、`/crispr-vector-web/`、`/external_input_20261203/`、`/stage1_notes/`、`/stage2_notes/`、`/manual_cloning_notes/`、`/crispr_ge_input_pkg_20261202.md`、`/paralog_ko_plan_20261204.docx`、`/NOTICE_main.txt`。

---

## 四、环境、测试与复现

### 4.1 环境

- 基础环境见 `Rice-SA-TF/environment/environment.yaml`（Python 3.11、numpy、scipy、pandas、matplotlib、pyyaml、snakemake 等）。
- 推荐直接使用本地已有的 Python 3.12 环境；`deepspcas9.onnx` 与 `crispr_bulge/*.onnx` 为纯 NumPy 推理，不需要 GPU。
- 可选：CRISOT（`crisot_score.py` 与 `candidate_crisot_screen.py` 需要 `--crisot-dir` 指向本地官方 CRISOT 副本，原位于 `work/crisot/CRISOT`，不在 main）。

### 4.2 测试

```bash
# 在仓库根目录执行（无本地结果数据时，依赖结果文件的测试自动 skip）
python -m pytest Rice-SA-TF/tests -q
# 清理后实测：68 passed, 30 skipped（纯方法代码）
# 完整数据环境（daijunwei 分支 / 本地恢复结果）实测：98 passed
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
```

说明：不同脚本的具体参数/输出目录以各模块顶部 docstring 为准；`vfinal3r1_*` 脚本是本次正式版本的审计与复审记录入口。**请勿把运行产生的 `results/`、`database/`、`logs/` 等再提交到 main。**

---

## 五、后续融合清单（评审建议，暂未并入主干）

1. **来自 aleph31（优先）**
   - `vector_assembler_zeng2018.py`：完整环状质粒模拟组装与 Biopython 独立复核（36 个 `.gb/.fasta`）；
   - `RiceIsoformConcordance`（RAP-DB 2026-02-05 + Ensembl 57 + PRJDB13649）：多注释剪接体一致性硬检查；
   - `offtarget_pro.py` 的 1.28 亿位点 CSR 1-bp/2-bp/NGA bulge 全基因组完全检索 + CRISPRoff/uCRISPR R-loop 热力学；
   - 7 策略 Nash-Bargaining 多目标与 200 场景 ±30% 权重扰动鲁棒性评估；
   - `genotyping_pro.py`：全基因组单拷贝、近缘旁系 3′-端区分、SantaLucia NN Tm 与全长 3′-二聚体 QC、跨切口缺失 PCR。
2. **来自 wujiaqin**：bulge bCFD 全量审计流水线与无缓存端到端可复现规范；将其独立审计作为主干发布前必跑检查（发现差异时以不放松硬约束为原则处理）。
3. **来自 wuhaoyu**：4 盒载体 24 种盒序穷举优化与 `U3-U6a(-U6b-U6c)` 说明书兼容启动子布局；与实验室实物 pYL 试剂盒核对后并入 Phase B。
4. **来自 liu-112**：跨 guide 共同脱靶风险硬规则（同一残余切点 CFD≥0.2 的共享命中即拒绝组合），并入共敲/多靶点 Phase B 复核。

---

## 六、历史分支与贡献记录

| 成员 | 分支 | 最后提交 | MVP 归档位置 |
|---|---|---|---|
| daijunwei（正式主干） | `daijunwei` / `origin/daijunwei` | `e73f731` | 已并入 `Rice-SA-TF/modules/crispr/` |
| aleph31 | `aleph31_pro` / `origin/aleph31_pro`（另有 `aleph31`） | `df574ca` | 本地存档 `MVP代码归档\crispr_aleph31` |
| wujiaqin | `wujiaqin` / `origin/wujiaqin` | `58cf53a` | 本地存档 `MVP代码归档\crispr_wujiaqin` |
| wuhaoyu | `why` / `origin/why`（另有 `shitboy-wuhaoyu`） | `c5918c5` | 本地存档 `MVP代码归档\crispr_wuhaoyu` |
| liu-112 | `liu-112` / `origin/liu-112` | `5eab0f4` | 本地存档 `MVP代码归档\crispr_liu-112` |

各人原始结果与说明 README 已完整保存在本地存档 `Rice-SA-TF/results/09_crispr/<成员>/` 及 `MVP代码归档/` 中；Git 历史分支仍可追溯，main 工作树不再保留数据副本。

---

## 七、提交纪律

- main 只允许提交方法/算法代码、配置、测试、环境与文档（README）；**禁止提交任何实验数据、数据库、结果表、日志、缓存、grant_docs、bg、执行说明、载体网页与手稿**。
- 任何新结果请保存在本地 `Rice-SA-TF/results/`（已 gitignore），必要时通过本地归档/外部存储管理；不要再把 main 当作数据仓库。
- 提交前请运行 `python -m pytest Rice-SA-TF/tests -q`，并确认 `git status` 中不包含任何数据文件。
