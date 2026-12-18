# wujiaqin 的 CRISPR 载体设计 MVP（代码）

> 本文件夹由本人维护，其他人请勿修改。来源分支：`wujiaqin` @ `58cf53a`
> （代码快照与 `wujiaqin` 分支 `Rice-SA-TF/modules/crispr/` 顶层脚本及 `data/` 逐字节一致）

## 方法概述

- **一句话概述**：在精确 CFD ≤ 0.6 硬闸门基础上引入 Bulge 脱靶穷举搜索与 bCFD ≤ 0.6 硬闸门，对水稻 SA-TF 候选做迭代 5 配对重选，并按 2014 版单子叶 pYLCRISPR/Cas9-MH/B 流程（overlapping PCR + BsaI 边切边连）生成 18 个载体 / 40 个 sgRNA 表达盒的引物与组装表。

### 代码快照内容

- `design_targets.py`：Phase A 主流程（靶点枚举、评分、全基因组脱靶搜索、每条基因选 2 条 guide）。
- `design_primers.py`、`design_high_assoc.py`、`design_coknock.py`、`design_other_family.py`：Phase B 引物 / 表达盒 / 载体表；其中 `design_other_family.py` 覆盖其他家族 11 基因（可选含同源扫描）。
- `iteration2_reselect.py` ~ `iteration5_reselect.py`：迭代 2–5 的重选脚本；**最终 MVP 为 `iteration5_reselect.py`**（Bulge 闸门 + 精确闸门下全量合格池穷举配对）。
- `bulge_off_target.py`、`bulge_audit.py`：Bulge 脱靶扫描器（RNA/DNA bulge 1–2 nt、对齐错配 ≤4、经典 NGG、正负链穷举）与 bCFD 扩展打分（Doench 2016 CFD 同一 0–1 刻度，透明可复算，未用实验数据校准）及全量审计。
- `pyl_docx_vectors.py`：按 2014 版单子叶 pYL 文件规则生成 U3/U6 启动子顺序、19/20 nt 规则、第一轮/第二轮引物、边切边连方案。
- `off_target.py`：种子索引搜索 + 向量化精确 CFD 扫描（含 NumPy 1.26 `uint64` 位移类型修复，`58cf53a`）。
- `on_target.py`、`target_engine.py`、`cfd.py`、`primer_design.py`、`reference.py`、`constants.py`、`audit_results.py`：评分、引物、参考数据与独立审计模块。
- `data/`：`cfd_data.json`（CFD 权重）与 `rs2_model_nopos.json`（RS2 模型）。
- `work/`：分支根目录 `work/` 下 3 个辅助脚本快照（`audit_iteration2_results.py`、`compare_iteration2.py`、`compare_history.py`）。

> 说明：原脚本使用仓库相对路径（`Rice-SA-TF/modules/crispr` 与 `Rice-SA-TF/results/09_crispr`），复现请在 `wujiaqin` 分支根目录 `Rice-SA-TF/` 下运行对应原路径命令；本快照目录用于归档代码，不单独作为可执行入口。依赖的参考基因组/注释、`results/05_integration` 等输入来自仓库公共数据。

## 入口与复现

- **依赖环境**：Python 3.9+、`numpy`（本次验证环境 Python 3.9.12、NumPy 1.26.4）。仅当 `design_other_family.py` 不带 `--skip-phasea` 做完整同源扫描时，还需 `parasail`（1.3.4）、`pyfamsa`（0.7.0，依赖 `scoring_matrices`）；只跑 Phase B（`--skip-phasea`）不需要。无需 GPU/外网。
- **关键参数与阈值**：
  - 精确脱靶硬闸门：全 PAM、≤4 错配最高 CFD ≤ 0.6（`cfd_fallback = no`）；Bulge 硬闸门：bCFD ≤ 0.6（RNA/DNA bulge 1–2 nt、对齐错配 ≤4、NGG、正负链穷举）。
  - 合格池：坏靶为空、切点位于 CDS、筛选期 CFD ≤ 0.6、place_rank 最佳档、RS2 ≥ max(0.55, 迭代 4 该基因最低 RS2 − 0.05)、coverage ≥ 迭代 4 最低覆盖度。
  - 配对硬规则：两条 guide 切点间距 ≥ 50 bp，精确 CFD ≤ 0.6，bCFD ≤ 0.6；字典序目标 `max(精确 CFD, bCFD) → bCFD → 精确 CFD 之和 → -min RS2 → -min coverage → 间距 100–600 bp 优先 → GC 贴近 60% → 切点靠前`。
  - 接纳规则：迭代 4 配对越过 Bulge 闸门则强制替换为该字典序最优可行配对；否则要求严格 Pareto 不劣且达到增益阈值。`COK01` 双敲对 `LOC_Os11g02520/LOC_Os12g02440` 冻结不变。
  - 载体构建：2014 版单子叶 pYLCRISPR/Cas9-MH（HPT）或 -MB（Bar）流程；2 靶点启动子顺序 U3–U6a，4 靶点 U3–U6a–U6b–U6c；第 20 位碱基与启动子起始碱基一致时用 19 nt，否则 20 nt；边切边连 Golden Gate。
- **复现命令**（在 `wujiaqin` 分支根目录 `Rice-SA-TF/` 下执行；本分支已按此链路做过一次从原始输入的干净端到端补跑，结果与已提交结果一致）：
  ```bash
  git checkout wujiaqin            # @ 58cf53a

  # Phase A：36 个主候选（WRKY / AP2/ERF / bZIP）
  python modules/crispr/design_targets.py --families "WRKY,AP2/ERF,bZIP"

  # Phase A+B：其他家族 11 基因（含同源扫描；需先 pip install parasail pyfamsa）
  python modules/crispr/design_other_family.py --flank 1000

  # 迭代 5：全量合格池 Bulge + 精确重扫与配对重选
  python modules/crispr/iteration5_reselect.py --stage all --rescan --workers 12

  # Phase B 与下游
  python modules/crispr/iteration2_phaseb.py --iteration 5
  python work/compare_iteration2.py --prev 4 --new 5
  python work/compare_history.py --iterations 1 2 3 4 5
  python work/audit_iteration2_results.py --iteration 5
  python modules/crispr/bulge_audit.py --iteration 5 --workers 12
  python modules/crispr/pyl_docx_vectors.py --iteration 5
  ```
- **对应结果**：见 `Rice-SA-TF/results/09_crispr/wujiaqin/`（最终包在 `iteration5/`，方法、逐基因结果、未决问题与复现细节见该目录 `README.md`）。

## 注意

- 单文件 ≤ 40MB（本快照所有文件均 < 0.25MB）。
- 请勿改动仓库其他公共文件（`modules/crispr` 顶层脚本、`config`、`tests` 等）；本目录为个人快照，不影响 `main` 公共模块。
- 未触碰、未上传任何未公开协议/说明书 docx 文件。
