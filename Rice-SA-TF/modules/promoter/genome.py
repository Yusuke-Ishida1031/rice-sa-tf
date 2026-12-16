"""参考基因组核查与准确坐标提取。"""
from __future__ import annotations

from pathlib import Path

import pandas as pd

from modules.common.fasta import FastaReader


def load_genome(path: str | Path) -> FastaReader:
    return FastaReader(path)


def contig_table(reader: FastaReader) -> pd.DataFrame:
    return pd.DataFrame(
        [{"contig": c, "length_bp": reader.length(c)} for c in reader.contigs]
    )


def check_gene_bounds(genes: pd.DataFrame, reader: FastaReader) -> pd.DataFrame:
    rows = []
    for _, gene in genes.iterrows():
        contig = f"Chr{gene['chrom']}"
        if contig not in reader.index:
            rows.append({"gene_id": gene["gene_id"], "check": "contig_present", "status": "FAIL",
                         "detail": f"FASTA 中缺少 {contig}"})
            continue
        seq_len = reader.length(contig)
        ok = int(gene["gene_end"]) <= seq_len and int(gene["gene_start"]) >= 1
        rows.append({"gene_id": gene["gene_id"], "check": "gene_within_contig",
                     "status": "PASS" if ok else "FAIL",
                     "detail": f"{contig} 长度 {seq_len}, 基因 {gene['gene_start']}-{gene['gene_end']}"})
    return pd.DataFrame(rows)


def load_all_loci(path: str | Path) -> pd.DataFrame:
    df = pd.read_csv(path, sep="\t", dtype=str).fillna("")
    df = df.rename(columns={"chr": "chrom", "locus": "gene_id", "ori": "strand"})
    df["chrom"] = df["chrom"].str.replace("^Chr", "", regex=True)
    for col in ("start", "stop"):
        df[col] = pd.to_numeric(df[col], errors="coerce")
    df = df.dropna(subset=["start", "stop"])
    return df[["gene_id", "chrom", "start", "stop", "strand", "is_TE"]]
