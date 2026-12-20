# Rice SA-TF 文档中心

本目录是 Rice SA-TF 项目的公共文档中心，面向希望了解设计逻辑、复现结果或参与后续维护的读者。主项目说明见仓库根目录的 [README.md](../README.md)。

## 阅读顺序

| 顺序 | 文档 | 你会了解什么 |
|---|---|---|
| 1 | [设计方法](design.md) | Phase A/B 如何设计、硬约束是什么、状态机与最终决策逻辑、只读 fusion audit 的组成 |
| 2 | [结果总览](results.md) | 47 → 44 基因 / 88 guide 的结果、排除与条件批准、T0/T1 watchlist、审计数字 |
| 3 | [实际骨架与组装](backbone.md) | 实际 Pubi-H 骨架核对、与 KR029109 的差异、44 个质粒的组装与 660 项复核 |
| 4 | [使用与复现](usage.md) | 环境安装、数据目录、命令行入口、输出文件与测试说明 |
| 5 | [团队贡献](contributions.md) | 5 位成员的贡献、模块归属、评审结论与后续路线图 |

## 当前版本

- 版本：`vfinal4_fusion_20261220`（2026-12-20）
- 主干：`vfinal3_revision1` / `vfinal4_final`
- 正式集合：44 个基因 / 88 条 guide / 44 个双盒载体
- 实际骨架：`pYLCRISPR/Cas9 Pubi-H`（17,619 bp）
- 最终质粒：18,437–18,439 bp，660/660 复核 PASS，最终 BsaI = 0

## 文档约定

- 文中的 `<data-root>`、`<out-dir>`、`<formal-guides.tsv>` 等为命令行占位符，请替换为实际路径。
- 所有“只读审计 / watchlist”均不自动修改正式 44 基因 / 88 guide，也不自动拒绝或替换 guide。
- 所有 guide 槽位保留 `recipient_validation_status=recipient_validation_pending`；计算设计与组装结果不替代湿实验验证。
- 参考数据库、运行结果、质粒数据文件不随代码仓库分发；复现前请自备数据。

## 快速链接

- [GitHub 仓库](https://github.com/Yusuke-Ishida1031/rice-sa-tf)
- [最新 Release](https://github.com/Yusuke-Ishida1031/rice-sa-tf/releases/tag/vfinal4_fusion_20261220)
- [返回主 README](../README.md)
