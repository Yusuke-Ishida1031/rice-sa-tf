# wuhaoyu 的 CRISPR 载体设计 MVP（代码）

> 本文件夹由本人维护，其他人请勿修改。来源分支：`why`（迭代提交 `0195f4c` / `cf8b4a0` / `6a8ffc6` / `a7d47e8` / `c5918c5`）

## 方法概述

覆盖 3 个候选 TF 家族（WRKY / AP2-ERF / bZIP）中关联靶基因数 ≥3 的全部 19 个成员
（另含 1 个同源伙伴）：每个基因选 2 条 guide，单基因装 2 盒、双基因共敲装 4 盒，
overlapping PCR 获得表达盒后与 pYLCRISPR/Cas9-MH/B 骨架 BsaI 边切边连。guide 用
RS2 + 结构域 + 残余 CFD 联合优化；启动子遵循使用说明 4.4（2 盒 U3—U6a，
4 盒 U3—U6a—U6b—U6c），共敲盒序用 24 种排列穷举。

## 入口与复现

```bash
# 依赖：Python 3.12，pandas / numpy / scipy / biopython / parasail / pyfamsa / matplotlib
# 9 阶段统一入口（Phase A/B、高关联单基因、其他家族、共敲、审计）
python modules/crispr/runner.py --from phase_b

# 单基因双靶点载体（2 盒，U3—U6a）
python modules/crispr/design_high_assoc.py
python modules/crispr/design_other_family.py --skip-phasea

# 双基因共敲（4 盒）
python modules/crispr/optimize_coknock.py
python modules/crispr/design_coknock.py
python modules/crispr/audit_results.py
```

关键参数：残余非共敲 CFD ≤ 0.6；每基因 2 条 guide；单基因 2 盒、共敲 4 盒；
金门配对 `B-R/2、2/3、3/4、4/B-L`。

## 目录说明

- `code/`：本分支 `modules/crispr/` 的设计代码快照（与 `why` 分支一致），仅供审阅；
  实际运行仍使用仓库顶层公共脚本，本文件夹不覆盖公共模块。
- 注意：快照中的脚本以 `modules/crispr` 为工作目录/导入路径设计，直接在本目录运行不会生效。

## 对应结果

见 `Rice-SA-TF/results/09_crispr/wuhaoyu/`。

## 注意

- 单文件 ≤ 40MB，超限请压缩（.gz / .zip）后再提交
- 请勿改动仓库其他公共文件（modules/crispr 顶层脚本、config、tests 等）；如确需修改，先在群里同步
