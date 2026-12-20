# 输入与输出

本文档说明各模块的输入文件、输出目录结构与主要表格字段。字段名以实际运行输出为准；不同版本可能增加列，但核心字段保持稳定。

## 1. 输入文件

### 1.1 仓库内输入

| 文件 | 说明 |
|---|---|
| `Rice-SA-TF/input/target_genes.csv` | 候选靶基因列表；列为 `gene_id, gene_name, expected_role` |
| `Rice-SA-TF/config/config.yaml` | 项目配置：物种、参考基因组/注释路径、启动子/motif/表达参数等 |
| `Rice-SA-TF/modules/crispr/data/` | 公开模型/权重：`cfd_data.json`、`rs2_model_nopos.json`、`crispr_bulge/*.onnx` 等（DeepSpCas9 权重不随仓库分发，需自行本地转换） |

### 1.2 外部数据输入

以下数据不随仓库分发，请自备并通过命令行参数或 `config/config.yaml` 指定：

| 输入 | 用途 | 相关参数 |
|---|---|---|
| 参考基因组 FASTA（如 MSU7 / IRGSP-1.0） | 靶点枚举、脱靶/bulge 扫描、跨切口 PCR | `--rice-root` / `--genome-fasta` / `config.yaml` |
| 基因/转录本注释（MSU7、RAP-DB、Ensembl） | 基因结构、异构体、剪接体审计 | `--rap-msu` / `--rap-gtf` / `--ensembl-gff` / `config.yaml` |
| 蛋白结构域注释（Pfam/InterPro） | 结构域覆盖与域内筛选 | `config.yaml` |
| 表达矩阵（可选，如 PRJDB13649） | 表达加权异构体覆盖 | `--expr-csv` / `config.yaml` |
| 候选/同源表（可选） | 自定义候选池或旁系映射 | `--candidates-tsv` / `--homologs-tsv` |
| 骨架图谱（SnapGene `.dna` 或 FASTA） | 骨架核对与载体组装 | `--backbone-dna` |
| 参考骨架 FASTA（可选） | 与骨架图谱做差异核对 | `--reference-fasta` |
| 启动子模板 FASTA 目录 | 载体组装时构建 gRNA 表达盒 | `--plasmid-dir` |
| Phase A 结果 `guides_selected.tsv` | Phase B 输入 | `--guides-tsv` |
| Phase B 结果 `build_plan.tsv` | 载体组装输入 | `--build-plan` |
| Phase B 结果 `amplicon_primers.tsv` | 引物 QC 与 T0 跨切口 PCR 输入 | `--amplicon-tsv` |

## 2. 输出目录结构

运行结果默认写入 `results/`（已 gitignore）：

```text
results/
├── phaseA/
│   ├── guides_all_scored.tsv.gz
│   ├── guides_selected.tsv
│   ├── off_targets_selected.tsv.gz
│   ├── candidate_summary.tsv
│   ├── bulge_gate_decisions.tsv
│   ├── gate_slot_summary.tsv
│   ├── selected_guide_bulge_top_hits.tsv
│   └── pin_validation.tsv
├── phaseB/
│   ├── build_plan.tsv
│   ├── primers_order.tsv
│   └── amplicon_primers.tsv
├── fusion_audit/
│   ├── bcfd_guide_audit.tsv
│   ├── thermo_bulge_guide_audit.tsv
│   ├── isoform_concordance_audit.tsv
│   ├── genotyping_qc_details.tsv
│   ├── genotyping_qc_summary.tsv
│   ├── protocol_promoter_compare.tsv
│   ├── t0_spanning_deletion_plan.tsv
│   ├── final_guide_audit.tsv
│   └── fusion_audit_summary.json
└── vector_assembly/
    ├── vectors/
    │   ├── <gene_id>_<backbone_key>.gb
    │   └── <gene_id>_<backbone_key>.fasta
    ├── backbone_used.gb
    ├── vector_assembly_summary.tsv
    ├── vector_assembly_summary.json
    ├── vector_assembly_verification.tsv
    ├── overhang_audit.tsv
    ├── colony_pcr_plan.tsv
    ├── sequencing_plan.tsv
    └── digest_plan.tsv
```

## 3. Phase A 输出

| 文件 | 说明 |
|---|---|
| `guides_all_scored.tsv.gz` | 所有枚举靶点及注释、评分、脱靶、bulge 等字段 |
| `guides_selected.tsv` | 每个候选基因入选的 guide（供 Phase B 使用）；含 protospacer、PAM、位置、链、切点、GC、活性评分、脱靶、bulge、BsaI、状态等 |
| `off_targets_selected.tsv.gz` | 入选 guide 的脱靶明细 |
| `candidate_summary.tsv` | 每个候选基因一行汇总（guide 数、符号、旁系标记等） |
| `bulge_gate_decisions.tsv` | bulge 闸门逐条判定 |
| `gate_slot_summary.tsv` | 槽位级闸门汇总 |
| `selected_guide_bulge_top_hits.tsv` | 入选 guide 的高风险 bulge 命中 |
| `pin_validation.tsv` | 固定/替换位点的复核记录 |

主要状态字段：

- `design_status` / `slot_status`：`approved / conditional / review_required / no_valid_design`；
- `gene_status`：基因级状态；
- `recipient_validation_status`：受体材料验证状态（默认 `recipient_validation_pending`）；
- `bsai_n_sites` / `bsai_hit`：内部 BsaI 检查结果；
- `bulge_gate`：`pass / manual_review / hard_exclude`。

## 4. Phase B 输出

| 文件 | 主要列 | 说明 |
|---|---|---|
| `build_plan.tsv` | `candidate, family, symbol, cassette_no, promoter, protospacer, pam, primer_fwd_name, primer_fwd, primer_fwd_tm, primer_rev_name, primer_rev, primer_rev_tm, adapter_top, adapter_bottom, start_base_rule, gg_pair, colony_pcr_note` | 每个表达盒的构建方案 |
| `primers_order.tsv` | `group, candidate, symbol, item, name, seq, len, tm, note` | 引物订单明细 |
| `amplicon_primers.tsv` | `candidate, symbol, guide_no, chrom, guide_start, guide_end, strand, pair_no, fwd_name, fwd_seq, fwd_pos, fwd_tm, rev_name, rev_seq, rev_pos, rev_tm, product_bp, seq_primer_name, seq_primer_dir, seq_primer_seq, seq_primer_pos, seq_primer_tm` | T0 扩增/测序引物 |

## 5. fusion audit 输出

| 文件 | 主要列 | 说明 |
|---|---|---|
| `bcfd_guide_audit.tsv` | `candidate, guide_no, protospacer, bcfd_max, bcfd_n_gt06, bcfd_verdict, bcfd_total_hits, bcfd_top_*` | bCFD 全基因组 bulge 审计；`bcfd_verdict`：`pass / watch / fail_bulge_gate` |
| `thermo_bulge_guide_audit.tsv` | `candidate, guide_no, protospacer, thermo_max_bulge_score, thermo_verdict, thermo_n_*, thermo_top_*` | 热力学 bulge 第二模型；`thermo_verdict`：`pass / watch_ge025 / high_ge06` |
| `isoform_concordance_audit.tsv` | `candidate, guide_no, protospacer, chrom, cut_site, candidate_in_domain, rapdb_id, rapdb_cds_concordant, ensembl_n_isoforms, ensembl_n_cds_hit, ensembl_constitutive_cds, expr_weighted_iso_cov` | 剪接体一致性与表达加权覆盖 |
| `genotyping_qc_details.tsv` | `candidate, guide_no, pair_no, fwd_*, rev_*, sq_*, pair_hetero_dimer_*, dtm_nn, flags, qc_status` | 引物 NN Tm、发夹、自/异二聚体 QC |
| `genotyping_qc_summary.tsv` | `metric, value` | 引物 QC 汇总 |
| `protocol_promoter_compare.tsv` | `candidate, g1_protospacer, g2_protospacer, current_*, manual_*, layout_changes_primer_rule` | 2014 说明书 vs 现行启动子布局对比（信息性） |
| `t0_spanning_deletion_plan.tsv` | `candidate, chrom, left_cut, right_cut, cut_span_bp, fwd_name, fwd_seq, fwd_pos, fwd_guide_no, rev_name, rev_seq, rev_pos, rev_guide_no, same_guide_pair, wt_product_bp, expected_del_product_bp, fwd_cut_margin_bp, rev_cut_margin_bp, assay_class, status` | T0 跨切口缺失 PCR 方案 |
| `final_guide_audit.tsv` | `candidate, guide_no, protospacer, bcfd_max, bcfd_verdict, thermo_max_bulge_score, thermo_verdict, rapdb_cds_concordant, ensembl_constitutive_cds, expr_weighted_iso_cov, dual_bulge_flag, watchlist_tier` | 双模型 + 剪接体 consensus 分层 |
| `fusion_audit_summary.json` | — | 各步骤状态、计数、阈值、耗时与输出路径 |

`final_guide_audit.tsv` 的 `watchlist_tier` 取值：`T0_dual_bulge_high`、`T0_single_bulge_high`、`T1_rapdb_discordant`、`T1_dual_bulge_watch`、`T2_single_bulge_watch`、`clear`。

## 6. 载体组装输出

| 文件 | 主要列 | 说明 |
|---|---|---|
| `vectors/<gene_id>_<backbone_key>.gb` | — | 完整环状质粒 GenBank 文件（可用 SnapGene 打开） |
| `vectors/<gene_id>_<backbone_key>.fasta` | — | 完整环状质粒 FASTA 序列 |
| `backbone_used.gb` | — | 本次组装使用的骨架注释 |
| `vector_assembly_summary.tsv` | `gene_id, length_bp, insert_bp, n_cassettes, bsai_sites_final, overhang_audit_pass, n_verify_checks, n_verify_fail, status` | 每个构建的组装汇总 |
| `vector_assembly_summary.json` | — | 总体状态、构建数、长度范围、复核统计等 |
| `vector_assembly_verification.tsv` | `gene_id, backbone, gb_file, check, status, detail` | 逐项独立复核记录 |
| `overhang_audit.tsv` | `gene_id, n_cassettes, overhangs_5to3, unique_ok, palindromes, n_crosstalk, n_hamming1, potapov_audit` | 黏端审计 |
| `colony_pcr_plan.tsv` | `vector_id, backbone, assay, primer_1, primer_2, expected_bp, note` | 菌落 PCR 方案 |
| `sequencing_plan.tsv` | `vector_id, backbone, cassette_no, promoter, candidate, protospacer, seq_primer, read_dist_bp, direction, readable_le800bp` | 测序方案 |
| `digest_plan.tsv` | `gene_id, backbone, length_bp, insert_bp, n_cassettes, bsai_sites_final, mlui_sites, mlui_frags_bp, asci_sites, asci_frags_bp, spei_sites, spei_frags_bp, gb_file, fasta_file` | 酶切鉴定方案 |

## 7. 运行环境与文件约定

- 所有表格默认 UTF-8 编码、制表符分隔（`.tsv`）；
- 结果目录可用 `--out-dir` 自定义；
- 输出为只读审计/模拟结果，不会修改输入文件或既有正式设计；
- 仓库不保存任何运行输出与数据文件。
