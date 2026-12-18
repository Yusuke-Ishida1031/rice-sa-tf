# wuhaoyu 的 CRISPR 载体设计 MVP（代码）

> 本文件夹由本人维护，其他人请勿修改。来源分支：`why`（迭代提交 `0195f4c` / `cf8b4a0` / `6a8ffc6` / `a7d47e8`）

## 方法概述

在 3 个候选 TF 家族（WRKY / AP2-ERF / bZIP）中，对关联靶基因数 ≥3 的成员做双基因共敲：
每个基因选 2 条 guide，一个 pYLCRISPR/Cas9-MH/B 载体装 4 个 gRNA 表达盒，采用 overlapping PCR
获得表达盒后与载体 BsaI 边切边连。guide 用 RS2 + 结构域 + 残余 CFD 联合优化，盒序用 24 种
排列穷举（启动子固定 U3—U6a—U6b—U6c）。

## 入口与复现

```bash
# 依赖：Python 3.12，pandas / numpy / scipy / biopython / parasail / pyfamsa / matplotlib
# 9 阶段统一入口（Phase A/B、高关联单基因、其他家族、共敲、审计）
python modules/crispr/runner.py --from phase_b

# 或只重跑共敲部分（复用已选 guide）
python modules/crispr/optimize_coknock.py
python modules/crispr/design_coknock.py
python modules/crispr/audit_results.py
```

关键参数：残余非共敲 CFD ≤ 0.6；每基因 2 条 guide；共敲载体 4 盒，启动子
`OsU3/OsU6a/OsU6b/OsU6c`；金门配对 `B-R/2、2/3、3/4、4/B-L`。

## 目录说明

- `code/`：本分支 `modules/crispr/` 的设计代码快照（与 `why` 分支一致），仅供审阅；
  实际运行仍使用仓库顶层公共脚本，本文件夹不覆盖公共模块。
- 注意：快照中的脚本以 `modules/crispr` 为工作目录/导入路径设计，直接在本目录运行不会生效。

## 对应结果

见 `Rice-SA-TF/results/09_crispr/wuhaoyu/`。

## 注意

- 单文件 ≤ 40MB，超限请压缩（.gz / .zip）后再提交
- 请勿改动仓库其他公共文件（modules/crispr 顶层脚本、config、tests 等）；如确需修改，先在群里同步
