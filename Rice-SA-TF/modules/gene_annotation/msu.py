"""MSU/RGAP release 7 注释解析：基因坐标、转录本结构、TSS、序列与功能注释。"""
from __future__ import annotations

from pathlib import Path
from urllib.parse import unquote

import pandas as pd

STRUCT_TYPES = {"exon", "CDS", "five_prime_UTR", "three_prime_UTR"}


def read_target_genes(path: str | Path) -> pd.DataFrame:
    df = pd.read_csv(path, dtype=str).fillna("")
    required = {"gene_id"}
    if not required.issubset(df.columns):
        raise ValueError(f"基因列表缺少必需列 {required}: {path}")
    df["gene_id"] = df["gene_id"].str.strip()
    if "gene_name" not in df.columns:
        df["gene_name"] = ""
    df["gene_name"] = df["gene_name"].str.strip()
    duplicates = df["gene_id"][df["gene_id"].duplicated()].tolist()
    if duplicates:
        raise ValueError(f"基因列表存在重复 ID: {sorted(set(duplicates))}")
    return df


def read_locus_info(path: str | Path, targets: set[str]) -> pd.DataFrame:
    rows = []
    with open(path, encoding="utf-8", errors="replace") as fh:
        header = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            if len(line) < 9:
                continue
            parts = line.rstrip("\n").split("\t")
            record = dict(zip(header, parts))
            if record.get("locus") in targets:
                rows.append(record)
    df = pd.DataFrame(rows)
    if df.empty:
        return df
    df = df.rename(columns={"locus": "gene_id", "chr": "chrom", "ori": "strand"})
    df["chrom"] = df["chrom"].astype(str).str.replace("^Chr", "", regex=True)
    for col in ("start", "stop"):
        df[col] = pd.to_numeric(df[col], errors="coerce").astype("Int64")
    return df


def _parse_attributes(field: str) -> dict[str, str]:
    attrs: dict[str, str] = {}
    for item in field.strip().split(";"):
        if "=" not in item:
            continue
        key, value = item.split("=", 1)
        attrs[key.strip()] = unquote(value.strip())
    return attrs


def parse_gff3(path: str | Path, targets: set[str]) -> dict[str, dict]:
    """抽取目标基因的完整结构信息。"""
    keep: list[tuple[str, dict]] = []
    with open(path, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            if not any(t in line for t in targets):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 9:
                continue
            attrs = _parse_attributes(fields[8])
            keep.append(
                (
                    fields[1],
                    {
                        "chrom": fields[0].replace("Chr", ""),
                        "type": fields[2],
                        "start": int(fields[3]),
                        "end": int(fields[4]),
                        "strand": fields[6],
                        "source": fields[1],
                        **attrs,
                    },
                )
            )

    genes: dict[str, dict] = {}
    for _, rec in keep:
        if rec["type"] != "gene":
            continue
        gid = rec.get("ID", "")
        if gid in targets:
            genes[gid] = {
                "gene_id": gid,
                "chrom": rec["chrom"],
                "start": rec["start"],
                "end": rec["end"],
                "strand": rec["strand"],
                "note": rec.get("Note", ""),
                "transcripts": {},
            }

    for _, rec in keep:
        if rec["type"] != "mRNA":
            continue
        parent = rec.get("Parent", "").split(",")[0]
        if parent not in genes:
            continue
        genes[parent]["transcripts"][rec.get("ID", "")] = {
            "transcript_id": rec.get("ID", ""),
            "start": rec["start"],
            "end": rec["end"],
            "strand": rec["strand"],
            "exons": [],
            "cds": [],
            "utr5": [],
            "utr3": [],
        }

    tmap = {
        tid: gid
        for gid, gene in genes.items()
        for tid in gene["transcripts"]
    }
    for _, rec in keep:
        if rec["type"] not in STRUCT_TYPES:
            continue
        parent = rec.get("Parent", "").split(",")[0]
        gid = tmap.get(parent)
        if gid is None:
            continue
        tx = genes[gid]["transcripts"][parent]
        span = (rec["start"], rec["end"])
        if rec["type"] == "exon":
            tx["exons"].append(span)
        elif rec["type"] == "CDS":
            tx["cds"].append(span)
        elif rec["type"] == "five_prime_UTR":
            tx["utr5"].append(span)
        else:
            tx["utr3"].append(span)

    for gene in genes.values():
        for tx in gene["transcripts"].values():
            for key in ("exons", "cds", "utr5", "utr3"):
                tx[key] = sorted(tx[key])
            tx["cds_length"] = sum(e - s + 1 for s, e in tx["cds"])
            tx["tss"] = transcript_tss(tx)
    return genes


def transcript_tss(tx: dict) -> int:
    """TSS 取代表转录本 5' 端；有 5'UTR 注释时取 UTR 外端。"""
    if tx["utr5"]:
        if tx["strand"] == "+":
            return min(start for start, _ in tx["utr5"])
        return max(end for _, end in tx["utr5"])
    return tx["start"] if tx["strand"] == "+" else tx["end"]


def representative_transcript(gene: dict, model: str = "") -> tuple[str, str]:
    """返回 (转录本 ID, 选择依据)。优先使用注释标注的代表转录本。"""
    transcripts = gene["transcripts"]
    if model and model in transcripts:
        return model, "MSU is_representative"
    repr_ids = [t for t in transcripts if t.endswith(".1")]
    if repr_ids:
        return repr_ids[0], "suffix_.1"
    longest = max(transcripts, key=lambda t: transcripts[t]["cds_length"])
    return longest, "longest_CDS"


def load_sequences(path: str | Path, prefixes: set[str]) -> dict[str, str]:
    """读取 all.cds / all.pep，仅保留命中前缀的转录本。"""
    sequences: dict[str, str] = {}
    current = None
    chunks: list[str] = []
    with open(path, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith(">"):
                if current and chunks:
                    sequences[current] = "".join(chunks)
                name = line[1:].split()[0]
                current = name if any(name.startswith(p) for p in prefixes) else None
                chunks = []
            elif current:
                chunks.append(line.strip())
    if current and chunks:
        sequences[current] = "".join(chunks)
    return sequences


def load_go(path: str | Path, prefixes: set[str]) -> pd.DataFrame:
    rows = []
    with open(path, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 6:
                continue
            if any(fields[0].startswith(p) for p in prefixes):
                rows.append(
                    {
                        "transcript_id": fields[0],
                        "go_id": fields[1],
                        "go_class": fields[2],
                        "go_term": fields[3],
                        "evidence": fields[4],
                        "source": fields[5],
                    }
                )
    return pd.DataFrame(rows)


def load_interpro(path: str | Path, prefixes: set[str]) -> pd.DataFrame:
    rows = []
    with open(path, encoding="utf-8", errors="replace") as fh:
        header = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            fields = line.rstrip("\n").split("\t")
            if len(fields) < len(header) or not any(fields[0].startswith(p) for p in prefixes):
                continue
            rows.append(dict(zip(header, fields)))
    df = pd.DataFrame(rows)
    if not df.empty:
        df["evalue"] = pd.to_numeric(df["evalue"], errors="coerce")
    return df


def load_pfam(path: str | Path, prefixes: set[str]) -> pd.DataFrame:
    rows = []
    with open(path, encoding="utf-8", errors="replace") as fh:
        header = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            fields = line.rstrip("\n").split("\t")
            if len(fields) < len(header) or not any(fields[0].startswith(p) for p in prefixes):
                continue
            rows.append(dict(zip(header, fields)))
    return pd.DataFrame(rows)
