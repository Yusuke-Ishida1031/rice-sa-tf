"""Module 2：参考基因组核查与启动子自动提取。"""
from __future__ import annotations

from datetime import datetime

import pandas as pd

from modules.common import config as cfgmod
from modules.common import tables
from modules.common.provenance import file_md5
from modules.promoter import extraction, genome, qc, region_qc


def _read_tsv(path) -> pd.DataFrame:
    return pd.read_csv(path, sep="\t", encoding="utf-8-sig")


def run(cfg: dict, logger, runlog) -> dict:
    out = cfgmod.result_dir(cfg, "promoter")
    gene_out = cfgmod.result_dir(cfg, "gene")
    msu = cfg["databases"]["msu"]
    genome_path = cfgmod.db_dir(cfg, "genome") / msu["genome"]

    reader = genome.load_genome(genome_path)
    logger.info("基因组载入完成，contig 数 %d", len(reader.contigs))

    genes = _read_tsv(gene_out / "promoter_inputs.tsv")
    transcripts = _read_tsv(gene_out / "transcript_information.tsv")
    transcript_counts = transcripts.groupby("gene_id").size().to_dict()

    bounds = genome.check_gene_bounds(genes, reader)
    if (bounds["status"] == "FAIL").any():
        logger.warning("基因坐标越界: %s", bounds[bounds["status"] == "FAIL"]["gene_id"].tolist())

    loci = genome.load_all_loci(cfgmod.db_dir(cfg, "annotation") / msu["locus_info"])

    gene_spans = region_qc.load_gene_spans(
        cfgmod.db_dir(cfg, "annotation") / msu["gff3"],
        {str(x) for x in genes["chrom"].unique()},
    )
    logger.info("邻近基因区间载入完成：%d 条染色体", len(gene_spans))

    lengths = [int(x) for x in cfg["promoter"]["upstream_lengths"]]
    all_records = {}
    coord_rows, qc_frames = [], []
    masked_bp: dict[tuple[str, int], int] = {}
    overlap_rows: list[dict] = []

    for length in lengths:
        records = [
            extraction.extract(
                reader,
                row["gene_id"],
                row.get("gene_name", "") or "",
                str(row["chrom"]),
                row["strand"],
                int(row["tss"]),
                length,
            )
            for _, row in genes.iterrows()
        ]
        all_records[length] = records
        tables.write_fasta(
            [(f"{r.gene_id}_up{r.upstream} {r.gene_name} chr{r.chrom}:{r.start}-{r.end}({r.strand})", r.sequence)
             for r in records],
            out / f"promoter_{length}bp.fa",
        )

        # 掩蔽版本：把邻近基因体覆盖的碱基替换为 N
        masked_records = []
        for rec in records:
            chrom = str(rec.chrom)
            hits = region_qc.find_overlaps(gene_spans.get(chrom, []), chrom,
                                            rec.start, rec.end, rec.gene_id)
            masked_seq, n_masked = region_qc.mask_sequence(rec.sequence, rec.start, rec.end,
                                                           rec.strand, hits)
            masked_bp[(rec.gene_id, length)] = n_masked
            masked_records.append(
                (f"{rec.gene_id}_up{length} {rec.gene_name} "
                 f"chr{rec.chrom}:{rec.start}-{rec.end}({rec.strand})", masked_seq)
            )
            for hit in hits:
                overlap_rows.append({
                    "upstream_bp": length, "gene_id": rec.gene_id, "gene_name": rec.gene_name,
                    "chrom": chrom, "promoter_start": rec.start, "promoter_end": rec.end,
                    "strand": rec.strand,
                    "other_gene_id": hit["other_gene_id"],
                    "other_strand": hit["other_strand"],
                    "other_start": hit["other_start"], "other_end": hit["other_end"],
                    "overlap_bp": hit["overlap_bp"], "overlap_pct": hit["overlap_pct"],
                    "same_strand": "Y" if hit["other_strand"] == rec.strand else "N",
                })
        tables.write_fasta(masked_records, out / f"promoter_{length}bp_masked.fa")

        for rec in records:
            coord_rows.append(rec.to_row())

        frame = qc.quality_table(records, loci, transcript_counts)
        frame.insert(0, "upstream_bp", length)
        qc_frames.append(frame)
        logger.info("upstream %d bp: 提取 %d 条，平均长度 %.0f bp", length, len(records),
                    frame["obtained_length"].mean())

    coord_df = pd.DataFrame(coord_rows)
    coord_df["start_0based"] = coord_df["genomic_start"] - 1
    coord_df["masked_bp"] = [
        masked_bp.get((g, int(bp)), 0)
        for g, bp in zip(coord_df["gene_id"], coord_df["upstream_bp"])
    ]
    coord_df["masked_fraction"] = (coord_df["masked_bp"] / coord_df["obtained_length"]).round(4)
    overlap_df = pd.DataFrame(overlap_rows)
    tables.write_tsv(overlap_df, out / "promoter_overlap_regions.tsv")
    bed = coord_df.assign(
        chrom="Chr" + coord_df["chrom"].astype(str),
        name=coord_df["region_label"],
        score=0,
        strand=coord_df["strand"],
    )[["chrom", "start_0based", "genomic_end", "name", "score", "strand"]]
    bed.columns = ["chrom", "start", "end", "name", "score", "strand"]
    tables.write_tsv(bed, out / "promoter_coordinates.bed")
    tables.write_tsv(coord_df, out / "promoter_coordinates.tsv")

    qc_df = pd.concat(qc_frames, ignore_index=True)
    tables.write_xlsx(
        {
            "promoter_information": coord_df,
            "genome_contigs": genome.contig_table(reader),
            "gene_bound_check": bounds,
            "overlap_regions": overlap_df,
        },
        out / "promoter_information.xlsx",
        notes={
            "基因组版本": cfg["project"]["genome_version"],
            "TSS 定义": cfg["promoter"]["tss_definition"],
            "坐标系": "基因组坐标为 1-based 闭区间；BED 为 0-based 半开区间",
            "重叠": "overlap_regions 列出启动子窗口内的其它基因；promoter_*_masked.fa 已将这些区间替换为 N",
            "md5": file_md5(genome_path),
            "生成时间": datetime.now().isoformat(timespec="seconds"),
        },
    )
    tables.write_xlsx(
        {"quality_control": qc_df},
        out / "promoter_quality_control.xlsx",
        notes={"判定规则": "长度不足或 N>20% 为 FAIL；存在截断/邻居重叠/高 N 为 WARN"},
    )

    failed = qc_df[qc_df["status"] == "FAIL"]
    status = "OK" if failed.empty else "PARTIAL"

    if cfg.get("output", {}).get("pdf_report", True):
        try:
            _promoter_report(out, coord_df, qc_df, genes, int(cfg["promoter"]["primary_length"]))
        except Exception as exc:  # noqa: BLE001
            logger.error("启动子报告生成失败：%s", exc)

    runlog.add("Module2", "promoter_extraction", status,
               f"窗口 {lengths}，FAIL {len(failed)} 条")
    logger.info("Module 2 完成，输出 %s", out)
    return {"records": all_records, "coordinates": coord_df, "qc": qc_df}


def _promoter_report(out, coord_df: pd.DataFrame, qc_df: pd.DataFrame,
                     genes: pd.DataFrame, primary: int) -> None:
    """单模块 PDF：主窗口坐标、QC 结论与长度概览。"""
    from modules.report import figures, report

    names = dict(zip(genes["gene_id"], genes.get("gene_name", "")))
    main_qc = qc_df[qc_df["upstream_bp"] == primary]
    main_coords = coord_df[coord_df["upstream_bp"] == primary] \
        if "upstream_bp" in coord_df.columns else coord_df

    figure = figures.promoter_architecture(main_coords, names,
                                           out / "promoter_lengths.pdf", dpi=300)
    doc = report._Pdf(out / "promoter_extraction_report.pdf")
    doc.table_page(
        "启动子提取报告",
        main_coords[["gene_id", "gene_name", "chrom", "genomic_start", "genomic_end",
                     "strand", "tss", "upstream_bp", "obtained_length"]],
        subtitle=f"主窗口 {primary} bp；基因组坐标 1-based 闭区间，负链序列已反向互补",
        font_size=7,
        display_names={"gene_id": "基因ID", "gene_name": "名称", "chrom": "染色体",
                       "genomic_start": "起点", "genomic_end": "终点", "strand": "链",
                       "tss": "TSS", "upstream_bp": "窗口(bp)", "obtained_length": "实得(bp)"},
    )
    doc.table_page(
        "质量控制",
        main_qc[["gene_id", "obtained_length", "gc_content", "n_fraction",
                 "truncated_at_contig_edge", "overlapping_gene", "status", "flags"]],
        subtitle="长度不足或 N>20% 记 FAIL；截断、邻居重叠、高 N 记 WARN",
        font_size=7,
        display_names={"gene_id": "基因ID", "obtained_length": "长度(bp)", "gc_content": "GC",
                       "n_fraction": "N 比例", "truncated_at_contig_edge": "边界截断",
                       "overlapping_gene": "重叠基因", "status": "状态", "flags": "标记"},
    )
    doc.image_page("长度概览", figure.with_suffix(".png"))
    doc.close()
