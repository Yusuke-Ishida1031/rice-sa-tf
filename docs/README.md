# Rice SA-TF 文档中心

本目录是 Rice SA-TF 项目的公共文档，介绍工具的设计方法、输入输出、骨架与载体组装、使用方式与团队贡献。主项目说明见仓库根目录的 [README.md](../README.md)。

## 阅读顺序

| 顺序 | 文档 | 内容 |
|---|---|---|
| 1 | [设计方法](design.md) | Phase A/B 设计逻辑、硬约束、状态机、只读 fusion audit 架构 |
| 2 | [输入与输出](outputs.md) | 输入文件要求、输出目录结构、各表字段说明 |
| 3 | [骨架与载体组装](vector_assembly.md) | 骨架解析、接口核对、Golden Gate 组装与独立复核 |
| 4 | [使用与复现](usage.md) | 环境安装、命令行入口、参数与测试说明 |
| 5 | [团队贡献](contributions.md) | 团队成员分工、模块归属与后续路线图 |

## 约定

- 文中 `<data-root>`、`<out-dir>`、`<formal-guides.tsv>` 等为命令行占位符，请替换为实际路径。
- 所有 fusion audit 均为只读审计：不修改正式 guide 集合、Phase B 方案或既有决策。
- 计算设计与组装结果需经湿实验验证；受体材料验证状态由结果表中的状态字段记录。
- 本仓库不包含参考数据库、运行结果、质粒数据或实验文档；请在本地提供输入数据并保存输出。

## 快速链接

- [GitHub 仓库](https://github.com/Yusuke-Ishida1031/rice-sa-tf)
- [最新 Release](https://github.com/Yusuke-Ishida1031/rice-sa-tf/releases/tag/vfinal4_fusion_20261220)
- [许可与使用声明](../LICENSE) · [版权与第三方声明](../NOTICE) · [引用元数据](../CITATION.cff)
- [返回主 README](../README.md)
