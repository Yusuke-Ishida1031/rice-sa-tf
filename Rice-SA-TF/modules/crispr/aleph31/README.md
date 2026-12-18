# aleph31 的 CRISPR 载体设计 MVP（代码）

> 本文件夹由本人维护，其他人请勿修改。来源分支：`aleph31_pro @ df574ca`（在 `aleph31` 与 `aleph31_pro` 中选定 `aleph31_pro` V2 作为 MVP；本快照与 `aleph31_pro @ df574ca` 逐字节一致）

## 放置内容

- 核心设计、生物物理与脱靶引擎、引物设计及载体组装代码快照（17 个模块文件 + `verify_pro_design.py` + `test_crispr_pro.py`）：
  - `knockout_bio.py`：Sugimoto (1995) RNA:DNA 杂交能与 CRISPRoff 净 R-loop、Zuker Turner-2004 + Pol III 3'-`UUUU` RNA 折叠、Bae (2014) 跨断口 MMEJ + `d=1` 同聚物 + `(-4,-3)` 水稻 `+1` 插入模型、蛋白空间多库融合结构域（`all.pfam` + `all.interpro`）、植物 NMD、多家族核心 DNA 接触基序、精确 0-based 断口双靶点协同及 `RiceIsoformConcordance`（RAP-DB 2026-02-05 + Ensembl 57 + PRJDB13649）。
  - `offtarget_pro.py`：`BulgeOffTargetIndex` V2（12 染色体约 1.28 亿 `NGG+NAG+NGA` 位点双分裂种子 `uint32` CSR 索引，100% 完备覆盖 `1-bp+2mm`、`2-bp+1mm` 与 `NGA 1-bp+1mm`）、CRISPRoff/uCRISPR R-loop 热力学打分、`RiceBioContext` V2（切点锚定多基因/多剪接体/ncRNA/双链 2 kb 启动子/4 套 RNA-seq 队列与 SA 合成途径保护）及 PAM 统一风险聚合。
  - `vector_opt_pro.py`：4 轴 7 策略多目标 Pareto 优化（`S0_Baseline_Main` ~ `S6_Nash_Bargaining`）、200 场景 ±30% 权重扰动鲁棒性检验、4-表达盒 8 路联合排布。
  - `genotyping_pro.py`：全基因组精确单拷贝扫描、近缘旁系 3'-端特异性区分、SantaLucia (2004) NN Tm 与全长 3'-二聚体 QC、T0 单点 6 对引物 + 共享内部 Sanger 测序引物 + 非对称翼区跨切口缺失 PCR（21/21 全覆盖）。
  - `vector_assembler_zeng2018.py`：严格依据公开文献 Ma et al. (2015, *Mol Plant* 8:1274-1284)、Zeng et al. (2018, *Sci Sin Vitae* 48) 及 NCBI 公开质粒序列（`KR029103/105/107/108/109/110`）模拟第一轮 PCR、第二轮重叠 PCR（Method-2）、Potapov (2018) 4-nt 黏性末端正交性审计与一锅法 BsaI Golden Gate 边切边连组装，输出 36 个完整注释环状质粒及菌落 PCR / 酶切 / Sanger 测序方案。
  - `run_all_pro.py`、`audit_results.py`、`verify_pro_design.py`、`test_crispr_pro.py`：全流程调度、94 项仓库审计、5 阶段无缓存独立复算与 83 项自动化测试。
- 公开数据与模板序列（`data/`）：`cfd_data.json`、`rs2_model_nopos.json` 及 NCBI 公开质粒 `plasmids/KR029103.fa`、`KR029105.fa`、`KR029107.fa`、`KR029108.fa`、`KR029109.fa`、`KR029110.fa`、`ncbi_109.gb`、`ncbi_110.gb`。

## 方法概述

- **一句话概述**：基于水稻 SA-TF 多注释剪接体一致性（RAP-DB 2026-02-05 + Ensembl 57 + PRJDB13649）、1.28 亿位点 1-bp/2-bp/NGA Bulge CSR + CRISPRoff R-loop 热力学全基因组脱靶引擎与 4 轴 Nash-Bargaining Pareto 优化，完成 18 个多靶点敲除载体设计、240 对 T0 分型与 21/21 跨切口引物设计及 36 个 `pYLCRISPR/Cas9Pubi-H/B` 环状表达质粒（Zeng 2018 Method-2 重叠 PCR + BsaI Golden Gate）全流程组装与零缓存独立验证。

## 入口与复现

- **依赖环境**：Python 3.9+、`numpy`、`biopython`、`pytest`（无需 GPU/外网）。
- **关键参数**：精确脱靶硬门槛（单基因 `off_max_cfd <= 0.6`，共敲除 `off_max_cfd_nocut <= 0.6`）、`RS2 >= 0.38`（优先 `>= 0.40`）、切点间距 `>= 50 bp`、结构域剪接体 100% 覆盖、5 级硬偏好级联（RAP-DB 一致性 → 0 Graf 毒基序 → 0 `1-bp<=1mm` NGG/NAG 意外 CDS bulge → 折叠健康度 → `p_null_shi >= 0.35`）、自动 7 策略择优（`--winner-strategy auto`，选定 `S6_Nash_Bargaining`）。
- **复现命令**（在工作分支 `aleph31_pro` 根目录执行）：
  ```bash
  git checkout aleph31_pro
  python Rice-SA-TF/modules/crispr/run_all_pro.py --workers 8 --winner-strategy auto
  python Rice-SA-TF/modules/crispr/audit_results.py
  python Rice-SA-TF/work/verify_pro_design.py
  pytest Rice-SA-TF/tests -v
  ```
- **对应结果**：见 `Rice-SA-TF/results/09_crispr/aleph31/`。

## 注意

- 单文件 ≤ 40MB，超限已压缩或未纳入缓存大文件。
- 未改动仓库 `main` 上的任何公共文件（`modules/crispr` 顶层脚本、`results/09_crispr` 顶层文件、`config`、`tests` 等）。
