# daijunwei 的 CRISPR 载体设计 MVP（代码）

来源分支：`daijunwei` @ e73f731（feat: vfinal3_revision1 full rebuild）

## 方法概述

基于 vfinal3 全量重建的独立设计版本 vfinal3_revision1：

- Phase A 新增内部 BsaI 位点硬过滤：同时检查正向 GGTCTC、反向互补 GAGACC 以及启动子跨边界 junction 形成的识别序列，覆盖 protospacer、表达 spacer 及 19/20 nt 所有长度
- 应用 6 条已批准 guide 替换
- 配置与 vfinal3 保持一致：cov_mode=prefer、ot_key=deepspcas9、bulge_gate=True、阈值 0.9/0.5/0.8（试运行配置）、常规脱靶上限 0.6 / fallback 0.7、最小切点间距 50 bp

## 关键结果

- 47 基因全量重跑，正式纳入 44 基因 / 88 条 guide
- 槽位状态：approved 86 / conditional 3 / review_required 3 / no_valid_design 2
- BsaI 过滤共淘汰 39 条候选（含 3 条启动子跨边界位点）
- Phase B：build_plan 88 行 / primers_order 457 行 / amplicon_primers 524 行，审计 13 PASS / 0 FAIL
- 全量测试 98 passed / 0 failed

## 待确认项

- 3 个 review_required 槽位最终决策（LOC_Os03g20310 g2、LOC_Os11g02480、LOC_Os02g45054）
- 载体协议兼容性确认
- 受体材料序列验证（当前状态 recipient_validation_pending）

对应结果包见 `Rice-SA-TF/results/09_crispr/daijunwei/`
