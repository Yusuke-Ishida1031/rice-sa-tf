"""RAP-DB（IRGSP-1.0 代表注释）交叉验证层。

定位
- 主注释与基因模型仍以 MSU7 为准（保证 LOC_Os ID 与启动子坐标体系不变）；
- RAP-DB 作为独立复核层，提供 LOC_Os ↔ Os 位点映射、CGSNL 规范基因名、
  官方功能描述、GO/InterPro 注释，以及代表转录本 5' 端用于 TSS 交叉验证。

设计说明
- RAP-DB 的 loc 可能对应多个 MSU 转录本，这里按基因粒度归一化；
- 若 RAP 代表转录本显著短于 MSU 模型（<50%），标记 rapdb_partial_model，
  该情形下 RAP 5' 端只是部分 cDNA 的起点，不能作为 TSS 使用。
"""
from __future__ import annotations

import gzip
from pathlib import Path

import pandas as pd

TSS_TOLERANCE_BP = 200
TSS_REVIEW_BP = 500
PARTIAL_MODEL_RATIO = 0.5


def _open(path: str | Path):
    path = Path(path)
    if path.suffix == ".gz":
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return open(path, encoding="utf-8", errors="replace")


def _norm_chrom(value: str) -> str:
    text = str(value or "").strip()
    for prefix in ("chr", "Chr", "CHR"):
        if text.startswith(prefix):
            text = text[len(prefix):]
            break
    try:
        return str(int(text))
    except ValueError:
        return text


def load_rap_msu(path: str | Path) -> dict[str, str]:
    """LOC_Os 位点 -> RAP-DB 位点（Os 编号）。"""
    mapping: dict[str, str] = {}
    with _open(path) as fh:
        for line in fh:
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 2:
                continue
            rap_locus = fields[0].strip()
            for msu_tx in fields[1].split(","):
                msu_tx = msu_tx.strip()
                if not msu_tx or msu_tx == "None":
                    continue
                mapping[msu_tx.rsplit(".", 1)[0]] = rap_locus
    return mapping


def load_transcripts(path: str | Path, loci: set[str]) -> dict[str, dict]:
    """解析 GTF，返回每个 RAP 位点的代表转录本及 5' 端坐标。"""
    out: dict[str, dict] = {}
    exon_count: dict[str, int] = {}
    with _open(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 9:
                continue
            attrs = fields[8]
            if 'gene_id "' not in attrs or 'transcript_id "' not in attrs:
                continue
            locus = attrs.split('gene_id "')[1].split('"')[0]
            if locus not in loci:
                continue
            tx_id = attrs.split('transcript_id "')[1].split('"')[0]
            ftype = fields[2]
            if ftype == "transcript":
                start, end, strand = int(fields[3]), int(fields[4]), fields[6]
                out[locus] = {
                    "rapdb_transcript_id": tx_id,
                    "rapdb_chrom": _norm_chrom(fields[0]),
                    "rapdb_start": start,
                    "rapdb_end": end,
                    "rapdb_strand": strand,
                    "rapdb_tss": start if strand == "+" else end,
                    "rapdb_transcript_length": end - start + 1,
                }
            elif ftype == "exon":
                exon_count[tx_id] = exon_count.get(tx_id, 0) + 1
    for rec in out.values():
        rec["rapdb_exon_count"] = exon_count.get(rec["rapdb_transcript_id"], 0)
    return out


def load_annotation(path: str | Path, loci: set[str]) -> dict[str, dict]:
    """读取代表转录本注释：规范基因名、功能描述、GO/InterPro。"""
    out: dict[str, dict] = {}
    with _open(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        idx = {name: i for i, name in enumerate(header)}

        def get(fields: list[str], key: str) -> str:
            pos = idx.get(key)
            if pos is None or pos >= len(fields):
                return ""
            value = fields[pos].strip()
            return "" if value in ("", "N/A", "NA", "-") else value

        for line in fh:
            fields = line.rstrip("\n").split("\t")
            if len(fields) < len(header):
                fields += [""] * (len(header) - len(fields))
            locus = get(fields, "Locus_ID")
            if locus not in loci:
                continue
            rec = out.setdefault(locus, {
                "rapdb_transcript_ids": [],
                "cgnl_symbol": "",
                "cgnl_name": "",
                "cgnl_symbol_synonyms": "",
                "rapdb_description": "",
                "rapdb_go": "",
                "rapdb_interpro": "",
                "curation_date": "",
                "literature_pmid": "",
            })
            rec["rapdb_transcript_ids"].append(get(fields, "Transcript_ID"))
            for src, dst in (
                ("CGSNL Gene Symbol", "cgnl_symbol"),
                ("CGSNL Gene Name", "cgnl_name"),
                ("RAP-DB Gene Symbol Synonym(s)", "cgnl_symbol_synonyms"),
                ("Description", "rapdb_description"),
                ("GO", "rapdb_go"),
                ("InterPro", "rapdb_interpro"),
                ("Curation Date", "curation_date"),
                ("Literature PMID", "literature_pmid"),
            ):
                if not rec[dst]:
                    rec[dst] = get(fields, src)
    for rec in out.values():
        rec["rapdb_transcript_ids"] = ",".join(t for t in rec["rapdb_transcript_ids"] if t)
    return out


def load_index(rap_msu_path: str | Path, annotation_path: str | Path,
               gtf_path: str | Path) -> dict:
    """一次性载入三份 RAP-DB 文件，供逐基因判定复用。"""
    loci_map = load_rap_msu(rap_msu_path)
    loci = set(loci_map.values())
    return {
        "loci_map": loci_map,
        "gtf": load_transcripts(gtf_path, loci),
        "ann": load_annotation(annotation_path, loci),
    }


def assess(index: dict, gene_id: str, msu_tss: int, msu_chrom: str,
           msu_transcript_length: int, tolerance: int = TSS_TOLERANCE_BP,
           review: int = TSS_REVIEW_BP) -> dict:
    """单基因判定：RAP-DB 映射、法规基因名与 TSS 一致性。"""
    locus = index["loci_map"].get(gene_id, "")
    gt = index["gtf"].get(locus, {})
    an = index["ann"].get(locus, {})
    m_tss = int(msu_tss)
    r_tss = gt.get("rapdb_tss")

    delta = pd.NA
    consistent = "missing"
    flag = "ok"
    notes: list[str] = []

    if r_tss is None:
        flag = "no_rapdb_model"
        notes.append("RAP-DB 无代表转录本模型")
    else:
        delta = int(r_tss) - m_tss
        r_len = gt.get("rapdb_transcript_length") or 0
        m_len = msu_transcript_length or 0
        if str(gt.get("rapdb_chrom")) != str(msu_chrom):
            consistent = "discordant"
            flag = "chrom_mismatch"
            notes.append(f"染色体不一致（RAP {gt.get('rapdb_chrom')} / MSU {msu_chrom}）")
        elif m_len and r_len < PARTIAL_MODEL_RATIO * m_len:
            consistent = "discordant"
            flag = "rapdb_partial_model"
            notes.append(f"RAP 代表转录本仅 {r_len} bp（MSU {m_len} bp），疑为部分 cDNA 模型，TSS 以 MSU 为准")
        elif abs(delta) <= tolerance:
            consistent = "identical" if delta == 0 else "small_shift"
            notes.append("TSS 一致" if delta == 0 else f"5'UTR 长度差异 {abs(delta)} bp，属常见可变起始")
        elif abs(delta) <= review:
            consistent = "moderate_shift"
            flag = "utr_length_difference"
            notes.append(f"TSS 相差 {abs(delta)} bp，5'UTR 注释长度不同；主窗口仍用 MSU，建议人工确认")
        else:
            consistent = "discordant"
            flag = "tss_shift"
            notes.append(f"TSS 相差 {abs(delta)} bp（>{review}），需人工核查")

    return {
        "gene_id": gene_id,
        "rapdb_locus_id": locus,
        "rapdb_transcript_id": gt.get("rapdb_transcript_id", ""),
        "cgnl_symbol": an.get("cgnl_symbol", ""),
        "cgnl_name": an.get("cgnl_name", ""),
        "cgnl_symbol_synonyms": an.get("cgnl_symbol_synonyms", ""),
        "rapdb_description": an.get("rapdb_description", ""),
        "rapdb_go": an.get("rapdb_go", ""),
        "rapdb_interpro": an.get("rapdb_interpro", ""),
        "curation_date": an.get("curation_date", ""),
        "literature_pmid": an.get("literature_pmid", ""),
        "rapdb_chrom": gt.get("rapdb_chrom", ""),
        "rapdb_start": gt.get("rapdb_start", pd.NA),
        "rapdb_end": gt.get("rapdb_end", pd.NA),
        "rapdb_strand": gt.get("rapdb_strand", ""),
        "rapdb_transcript_length": gt.get("rapdb_transcript_length", pd.NA),
        "rapdb_exon_count": gt.get("rapdb_exon_count", pd.NA),
        "rapdb_tss": gt.get("rapdb_tss", pd.NA),
        "msu_tss": m_tss,
        "tss_delta_bp": delta,
        "tss_consistent": consistent,
        "model_flag": flag,
        "rapdb_note": "；".join(notes),
    }


def cross_validate(index: dict, gene_df: pd.DataFrame, tx_df: pd.DataFrame) -> pd.DataFrame:
    """以 MSU 为主、RAP-DB 为镜像，输出逐基因的映射与 TSS 一致性判定。"""
    tx_len = {
        row["gene_id"]: int(row["end"]) - int(row["start"]) + 1
        for _, row in tx_df.iterrows()
    }
    rows = [
        assess(index, row["gene_id"], int(row["tss"]), str(row["chrom"]),
               tx_len.get(row["gene_id"], 0))
        for _, row in gene_df.iterrows()
    ]
    return pd.DataFrame(rows)
