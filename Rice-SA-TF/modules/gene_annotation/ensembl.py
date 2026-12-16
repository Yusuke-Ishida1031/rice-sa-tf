"""Ensembl Plants 注释交叉验证（基于 IRGSP-1.0 坐标比对，不依赖 ID 转换表）。"""
from __future__ import annotations

import gzip
from pathlib import Path

import pandas as pd


def _open(path: str | Path):
    path = Path(path)
    if path.suffix == ".gz":
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return open(path, encoding="utf-8", errors="replace")


def load_ensembl_genes(path: str | Path) -> tuple[dict, dict]:
    """返回 (genes, mrna_counts)。genes: id -> 记录；mrna_counts: gene_id -> 转录本数。"""
    genes: dict[str, dict] = {}
    mrna_counts: dict[str, int] = {}
    with _open(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 9:
                continue
            ftype = fields[2]
            if ftype not in ("gene", "mRNA"):
                continue
            attrs = {}
            for item in fields[8].split(";"):
                if "=" in item:
                    key, value = item.split("=", 1)
                    attrs[key.strip()] = value.strip()
            if ftype == "gene":
                gid = attrs.get("ID", "").replace("gene:", "")
                genes[gid] = {
                    "gene_id": gid,
                    "chrom": fields[0].replace("Chr", ""),
                    "start": int(fields[3]),
                    "end": int(fields[4]),
                    "strand": fields[6],
                    "biotype": attrs.get("biotype", ""),
                }
            else:
                parent = attrs.get("Parent", "").replace("gene:", "")
                mrna_counts[parent] = mrna_counts.get(parent, 0) + 1
    return genes, mrna_counts


def _overlap(a_start: int, a_end: int, b_start: int, b_end: int) -> int:
    return max(0, min(a_end, b_end) - max(a_start, b_start) + 1)


def cross_validate(path: str | Path, msu_genes: dict) -> pd.DataFrame:
    genes, mrna_counts = load_ensembl_genes(path)
    by_chrom: dict[str, list[dict]] = {}
    for rec in genes.values():
        by_chrom.setdefault(rec["chrom"], []).append(rec)

    rows = []
    for locus, gene in msu_genes.items():
        chrom = gene["chrom"]
        candidates = [
            rec
            for rec in by_chrom.get(chrom, [])
            if _overlap(gene["start"], gene["end"], rec["start"], rec["end"]) > 0
        ]
        if not candidates:
            rows.append(
                {
                    "gene_id": locus,
                    "ensembl_gene_id": "",
                    "ensembl_chrom": "",
                    "ensembl_start": pd.NA,
                    "ensembl_end": pd.NA,
                    "ensembl_strand": "",
                    "ensembl_transcripts": pd.NA,
                    "overlap_bp": 0,
                    "jaccard": 0.0,
                    "strand_consistent": "",
                    "coordinate_consistent": "no_overlap",
                    "note": "IRGSP-1.0 上未找到重叠基因",
                }
            )
            continue
        best = max(candidates, key=lambda r: _overlap(gene["start"], gene["end"], r["start"], r["end"]))
        ov = _overlap(gene["start"], gene["end"], best["start"], best["end"])
        union = max(gene["end"], best["end"]) - min(gene["start"], best["start"]) + 1
        jaccard = ov / union
        strand_ok = best["strand"] == gene["strand"]
        rows.append(
            {
                "gene_id": locus,
                "ensembl_gene_id": best["gene_id"],
                "ensembl_chrom": best["chrom"],
                "ensembl_start": best["start"],
                "ensembl_end": best["end"],
                "ensembl_strand": best["strand"],
                "ensembl_transcripts": mrna_counts.get(best["gene_id"], 0),
                "overlap_bp": ov,
                "jaccard": round(jaccard, 4),
                "strand_consistent": bool(strand_ok),
                "coordinate_consistent": "high" if jaccard >= 0.8 and strand_ok else "partial",
                "note": f"重叠基因数={len(candidates)}",
            }
        )
    return pd.DataFrame(rows)
