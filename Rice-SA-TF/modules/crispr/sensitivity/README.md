# sensitivity_v1 — bCFD / isoform / Pareto 敏感性分析代码

独立分支：`sensitivity/v1-bcfd-isoform-pareto`。本目录只包含可复现实验代码，不包含任何实验数据或结果（结果写入本地存档 `Rice-SA-TF/results/sensitivity_v1/`，不入 GitHub）。

## 脚本

- `run_bcfd_pool118.py`：在 118 条原硬门控候选池（47 基因）上补算 wujiaqin bCFD（复用已冻结 88 条 formal guide bCFD，仅补算其余 30 条；8 线程约 4 min）。
- `run_isoform_all.py`：对完整枚举池 7,936 条候选与 118 条池计算 aleph31 RAP-DB 2026 / Ensembl 57 / PRJDB13649 剪接体一致性。
- `run_experiments_abcd.py`：基线核对 + 实验 A（bCFD）/ B（isoform）/ C（联合 C0–C6）/ D（Pareto + 200 权重扰动）；写入所有实验表与 `06_comparative_analysis/master_comparison.tsv`。
- `run_reports_and_validation.py`：生物学逐 guide/逐基因复核、比较分析、Phase B 影响、验证 JSON、6 张图、6 份报告、SHA256 manifest。
- `sensitivity_core.py`：公共路径、数据加载、注释分类、配对选择 helper。

## 原则

- 冻结基线 `vfinal3_revision1` 全部文件只读复用，不修改任何正式 Phase A/B 文件。
- 新信号（bCFD / RAP-DB / Ensembl）仅做敏感性分析与只读审计，不自动成为正式硬门控。
- 所有结果、报告、图与 manifest 写入本地数据根 `results/sensitivity_v1/`。
