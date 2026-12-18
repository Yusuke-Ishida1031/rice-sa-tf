# liu-112 的 CRISPR 载体设计 MVP（代码）

> 本文件夹由本人维护，其他人请勿修改。来源分支：`liu-112`（`45bfe65`）

## 放置内容

- 本人 MVP 的设计代码快照（从本人工作分支复制，不影响 main 上的公共模块）
- 关键配置（阈值、基因列表、参数文件等）

## 方法概述与复现

- **方法概述**：沿用 `main` 的评分和双敲基线，比较四靶点组合，将判型覆盖、逐靶点脱靶和共同脱靶作为选解约束。
- **入口与复现**：使用 Python 3.12、NumPy 1.26.4。从仓库根目录运行，先确认参考 FASTA 与 GFF3 已通过 Git LFS 完整还原、`results/09_crispr` 顶层前期输入表可读。测试另需 pytest。
- **对应结果**：见[个人结果目录](../../../results/09_crispr/liu-112/README.md)。

```powershell
python -B Rice-SA-TF/modules/crispr/liu-112/run_mvp.py
python -B -m pytest -p no:cacheprovider Rice-SA-TF/modules/crispr/liu-112/test_wrky_joint_risk.py -q
```

入口串行运行基线、第一轮筛查、第二轮组合比较和第五轮共同脱靶选解，不复用旧扫描结果，也不重跑上游 TF 筛选。默认输出到临时目录；可用 `--out-dir` 指定尚不存在的目录。若目标位于 `Rice-SA-TF` 内，必须放在个人结果目录下。

覆盖 4 个基因、2 套双敲设计，每套计划 4 条 guide。`COK01` 在当前候选池和门槛下无可行解；`COK02` 的 `V2-089` 通过共同脱靶复核，推荐 4 条 guide。

## 注意

- 单文件 ≤ 40MB，超限请压缩（.gz / .zip）后再提交
- 请勿改动仓库其他公共文件（modules/crispr 顶层脚本、config、tests 等）；如确需修改，先在群里同步
