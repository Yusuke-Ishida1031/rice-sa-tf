"""Module 1：基因信息自动获取与核查。"""
from __future__ import annotations

from datetime import datetime
from pathlib import Path

import pandas as pd

from modules.common import config as cfgmod
from modules.common import tables
from modules.common.provenance import file_md5
from modules.gene_annotation import ensembl, functional, msu, rapdb, uniprot


def _structure_rows(gene: dict) -> list[dict]:
    rows = []
    for tx_id, tx in gene["transcripts"].items():
        rows.append(
            {
                "gene_id": gene["gene_id"],
                "transcript_id": tx_id,
                "chrom": gene["chrom"],
                "strand": tx["strand"],
                "transcript_start": tx["start"],
                "transcript_end": tx["end"],
                "tss": tx["tss"],
                "exon_count": len(tx["exons"]),
                "intron_count": max(0, len(tx["exons"]) - 1),
                "cds_length_bp": tx["cds_length"],
                "has_5utr": bool(tx["utr5"]),
                "has_3utr": bool(tx["utr3"]),
                "exons": ";".join(f"{s}-{e}" for s, e in tx["exons"]),
                "cds": ";".join(f"{s}-{e}" for s, e in tx["cds"]),
            }
        )
    return rows


def run(cfg: dict, logger, runlog) -> dict:
    out = cfgmod.result_dir(cfg, "gene")
    db = cfgmod.db_dir(cfg, "annotation")
    targets = msu.read_target_genes(cfgmod.input_file(cfg, "gene_list"))
    target_ids = set(targets["gene_id"])
    logger.info("目标基因 %d 个: %s", len(target_ids), ", ".join(sorted(target_ids)))

    locus_info = msu.read_locus_info(db / cfg["databases"]["msu"]["locus_info"], target_ids)
    locus_info = locus_info.merge(targets, on="gene_id", how="right")
    logger.info("MSU 注释命中 %d/%d", locus_info["start"].notna().sum(), len(targets))

    genes = msu.parse_gff3(db / cfg["databases"]["msu"]["gff3"], target_ids)
    logger.info("GFF3 解析基因结构 %d 个", len(genes))

    prefixes = {f"{g}." for g in target_ids}
    go_df = msu.load_go(db / cfg["databases"]["msu"]["go"], prefixes)
    interpro_df = msu.load_interpro(db / cfg["databases"]["msu"]["interpro"], prefixes)
    pfam_df = msu.load_pfam(db / cfg["databases"]["msu"]["pfam"], prefixes)
    cds = msu.load_sequences(db / cfg["databases"]["msu"]["cds"], prefixes)
    pep = msu.load_sequences(db / cfg["databases"]["msu"]["pep"], prefixes)

    ens_df = ensembl.cross_validate(db / cfg["databases"]["ensembl"]["gff3"], genes)
    ens_map = ens_df.set_index("gene_id").to_dict("index")

    rapdb_cfg = cfg["databases"].get("rapdb", {})
    rap_tolerance = int(rapdb_cfg.get("tss_tolerance_bp", rapdb.TSS_TOLERANCE_BP))
    rap_index = rapdb.load_index(
        db / rapdb_cfg["rap_msu"],
        db / rapdb_cfg["annotation"],
        db / rapdb_cfg["gtf"],
    )
    logger.info("RAP-DB r%s 载入完成，位点映射 %d 条", rapdb_cfg.get("release", "NA"),
                len(rap_index["loci_map"]))

    gene_rows, tx_rows, struct_rows, func_rows, evidence_rows = [], [], [], [], []
    rap_rows: list[dict] = []
    seq_records: list[tuple[str, str]] = []
    pep_records: list[tuple[str, str]] = []
    promoter_inputs = []

    for _, target in targets.iterrows():
        gid = target["gene_id"]
        name = target.get("gene_name", "") or ""
        if gid not in genes:
            evidence_rows.append(
                {
                    "gene_id": gid,
                    "gene_name": name,
                    "status": "FAILED",
                    "reason": "GFF3 中未找到该基因模型",
                    "checked_at": datetime.now().isoformat(timespec="seconds"),
                }
            )
            continue

        gene = genes[gid]
        info = locus_info[locus_info["gene_id"] == gid]
        model = str(info["model"].iloc[0]) if not info.empty and pd.notna(info["model"].iloc[0]) else ""
        tx_id, tx_rule = msu.representative_transcript(gene, model)
        tx = gene["transcripts"][tx_id]
        ens = ens_map.get(gid, {})
        rap = rapdb.assess(rap_index, gid, tx["tss"], gene["chrom"],
                           tx["end"] - tx["start"] + 1, tolerance=rap_tolerance)
        rap_rows.append(rap)

        gene_rows.append(
            {
                "gene_id": gid,
                "gene_name": name,
                "chrom": gene["chrom"],
                "start": gene["start"],
                "end": gene["end"],
                "strand": gene["strand"],
                "gene_length_bp": gene["end"] - gene["start"] + 1,
                "transcript_count": len(gene["transcripts"]),
                "representative_transcript": tx_id,
                "representative_rule": tx_rule,
                "tss": tx["tss"],
                "msu_annotation": gene["note"] or (info["annotation"].iloc[0] if not info.empty else ""),
                "ensembl_gene_id": ens.get("ensembl_gene_id", ""),
                "coordinate_consistent": ens.get("coordinate_consistent", "NA"),
                "rapdb_id": rap["rapdb_locus_id"],
                "cgnl_symbol": rap["cgnl_symbol"],
                "cgnl_name": rap["cgnl_name"],
                "rapdb_tss": rap["rapdb_tss"],
                "tss_delta_bp": rap["tss_delta_bp"],
                "tss_consistent": rap["tss_consistent"],
                "source": "MSU7/RGSP + RAP-DB",
            }
        )

        for row in _structure_rows(gene):
            row["is_representative"] = row["transcript_id"] == tx_id
            struct_rows.append(row)

        tx_rows.append(
            {
                "gene_id": gid,
                "transcript_id": tx_id,
                "chrom": gene["chrom"],
                "strand": gene["strand"],
                "start": tx["start"],
                "end": tx["end"],
                "tss": tx["tss"],
                "tss_definition": "5'UTR 外端" if tx["utr5"] else "转录本 5' 端",
                "exon_count": len(tx["exons"]),
                "cds_length_bp": tx["cds_length"],
                "cds_available": tx_id in cds,
                "protein_available": tx_id in pep,
                "protein_length_aa": len(pep.get(tx_id, "").rstrip("*")),
            }
        )

        if tx_id in cds:
            seq_records.append((f"{gid}|{tx_id}", cds[tx_id]))
        if tx_id in pep:
            pep_records.append((f"{gid}|{tx_id}", pep[tx_id]))

        profile = functional.build_function_profile(
            gid, gene["note"], gene.get("Note", ""), go_df, interpro_df, pfam_df, tx_id,
            curated_names=[rap["cgnl_symbol"], rap["cgnl_name"],
                           rap["cgnl_symbol_synonyms"], rap["rapdb_description"]],
        )
        profile["gene_name"] = name
        func_rows.append(profile)

        uni = uniprot.lookup([ens.get("ensembl_gene_id", ""), gid])
        evidence_rows.append(
            {
                "gene_id": gid,
                "gene_name": name,
                "status": "OK",
                "reason": "",
                "pathway_role": profile["pathway_role"],
                "role_reason": profile["role_reason"],
                "evidence_level": profile["evidence_level"],
                "msu_source": "MSU7 all.gff3 + locus_brief_info",
                "rapdb_source": f"RAP-DB r{rapdb_cfg.get('release', 'NA')} representative annotation",
                "rapdb_id": rap["rapdb_locus_id"],
                "cgnl_symbol": rap["cgnl_symbol"],
                "cgnl_name": rap["cgnl_name"],
                "rapdb_description": rap["rapdb_description"],
                "rapdb_tss": rap["rapdb_tss"],
                "tss_delta_bp": rap["tss_delta_bp"],
                "tss_consistent": rap["tss_consistent"],
                "rapdb_model_flag": rap["model_flag"],
                "rapdb_note": rap["rapdb_note"],
                "ensembl_source": f"Ensembl Plants r{cfg['databases']['ensembl']['release']}",
                "ensembl_gene_id": ens.get("ensembl_gene_id", ""),
                "coordinate_consistent": ens.get("coordinate_consistent", "NA"),
                "uniprot_id": uni.get("uniprot_id", "NA"),
                "uniprot_function": uni.get("uniprot_function", "NA"),
                "manual_review_required": "Y",
                "checked_at": datetime.now().isoformat(timespec="seconds"),
            }
        )
        promoter_inputs.append(
            {
                "gene_id": gid,
                "gene_name": name,
                "chrom": gene["chrom"],
                "strand": gene["strand"],
                "tss": tx["tss"],
                "gene_start": gene["start"],
                "gene_end": gene["end"],
                "representative_transcript": tx_id,
            }
        )
        logger.info("  %-16s %s chr%s:%s-%s TSS=%s (%s)", gid, name, gene["chrom"],
                    gene["start"], gene["end"], tx["tss"], tx_id)

    gene_df = pd.DataFrame(gene_rows)
    tx_df = pd.DataFrame(tx_rows)
    struct_df = pd.DataFrame(struct_rows)
    func_df = pd.DataFrame(func_rows)
    evidence_df = pd.DataFrame(evidence_rows)
    promoter_df = pd.DataFrame(promoter_inputs)
    rap_df = pd.DataFrame(rap_rows)

    tables.write_tsv(promoter_df, out / "promoter_inputs.tsv")
    tables.write_tsv(gene_df, out / "gene_coordinates.tsv")
    tables.write_tsv(tx_df, out / "transcript_information.tsv")
    tables.write_tsv(struct_df, out / "gene_structure.tsv")
    tables.write_tsv(rap_df, out / "rapdb_cross_validation.tsv")
    tables.write_xlsx(
        {
            "gene_summary": gene_df,
            "transcript": tx_df,
            "structure": struct_df,
            "cross_validation": ens_df,
            "rapdb_cross_validation": rap_df,
            "functional_class": func_df,
        },
        out / "gene_annotation.xlsx",
        notes={"注释版本": "MSU/RGAP release 7 (IRGSP-1.0) + RAP-DB "
                          f"{rapdb_cfg.get('release', 'NA')} 交叉验证",
               "生成时间": datetime.now().isoformat(timespec="seconds")},
    )
    tables.write_xlsx({"function_annotation": func_df}, out / "gene_function_annotation.xlsx")
    tables.write_xlsx({"evidence_report": evidence_df}, out / "gene_evidence_report.xlsx")
    tables.write_fasta(seq_records, out / "CDS_sequences.fa")
    tables.write_fasta(pep_records, out / "protein_sequences.fa")

    provenance = []
    root = cfgmod.root(cfg)
    for key in ("locus_info", "gff3", "cds", "pep", "go", "interpro", "pfam"):
        path = db / cfg["databases"]["msu"][key]
        provenance.append(
            {
                "category": "annotation",
                "name": key,
                "version": cfg["databases"]["msu"].get("version", "MSU7"),
                "source": cfg["databases"]["msu"]["base_url"],
                "md5": file_md5(path),
                # v2.5：相对项目根记录，不泄漏本机绝对路径
                "path": str(path.resolve().relative_to(root.resolve())).replace("\\", "/"),
                "retrieved_at": datetime.fromtimestamp(path.stat().st_mtime).isoformat(timespec="seconds")
                if path.exists() else "NA",
            }
        )
    for key in ("rap_msu", "annotation", "gtf"):
        path = db / rapdb_cfg[key]
        provenance.append(
            {
                "category": "rapdb",
                "name": key,
                "version": rapdb_cfg.get("release", "NA"),
                "source": rapdb_cfg.get("base_url", "https://rapdb.dna.naro.go.jp/"),
                "md5": file_md5(path),
                "path": str(path.resolve().relative_to(root.resolve())).replace("\\", "/"),
                "retrieved_at": datetime.fromtimestamp(path.stat().st_mtime).isoformat(timespec="seconds")
                if path.exists() else "NA",
            }
        )
    tables.write_tsv(pd.DataFrame(provenance), out / "database_provenance.tsv")

    failed = evidence_df[evidence_df["status"] != "OK"] if not evidence_df.empty else pd.DataFrame()
    if not failed.empty:
        logger.warning("有 %d 个基因未能完成注释: %s", len(failed), failed["gene_id"].tolist())
    runlog.add("Module1", "gene_annotation", "OK" if failed.empty else "PARTIAL",
               f"成功 {len(gene_df)}/{len(targets)}")
    logger.info("Module 1 完成，输出目录 %s", out)
    return {"genes": gene_df, "promoters": promoter_df, "failed": failed}
