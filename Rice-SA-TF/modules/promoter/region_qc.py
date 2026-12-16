"""启动子区域质量核查：识别与邻近基因模型的重叠，并生成掩蔽版本。

背景
- 启动子窗口是"按距离切"的，可能切进邻近基因的外显子/UTR；
- 落在邻近基因体内的 motif 不能安全地归给目标基因；
- 因此同时保留原始版本与"掩蔽版本"（把邻近基因体覆盖的碱基替换为 N），
  用于判断候选是否依赖这段有争议的区域。
"""
from __future__ import annotations

from pathlib import Path


def load_gene_spans(gff3_path: str | Path, chroms: set[str]) -> dict[str, list[tuple]]:
    """一次遍历 GFF3，收集指定染色体上所有 gene 的区间。"""
    spans: dict[str, list[tuple]] = {}
    with open(gff3_path, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 9 or fields[2] != "gene":
                continue
            chrom = fields[0].replace("Chr", "")
            if chrom not in chroms:
                continue
            attr = fields[8]
            if "ID=" not in attr:
                continue
            gene_id = attr.split("ID=")[1].split(";")[0]
            spans.setdefault(chrom, []).append((gene_id, int(fields[3]), int(fields[4]), fields[6]))
    for chrom in spans:
        spans[chrom].sort(key=lambda x: x[1])
    return spans


def find_overlaps(spans: list[tuple], chrom: str, start: int, end: int,
                  target_id: str) -> list[dict]:
    """返回与 [start, end] 相交的其它基因及其重叠长度。"""
    rows = []
    for gene_id, g_start, g_end, strand in spans:
        if gene_id == target_id:
            continue
        if g_end < start or g_start > end:
            continue
        overlap = min(end, g_end) - max(start, g_start) + 1
        rows.append({
            "other_gene_id": gene_id,
            "other_start": g_start,
            "other_end": g_end,
            "other_strand": strand,
            "overlap_bp": overlap,
            "overlap_pct": round(overlap / (end - start + 1) * 100, 1),
        })
    return sorted(rows, key=lambda r: -r["overlap_bp"])


def mask_sequence(sequence: str, start: int, end: int, strand: str,
                  overlaps: list[dict]) -> tuple[str, int]:
    """把邻近基因体覆盖的碱基替换为 N；返回 (掩蔽后序列, 掩蔽碱基数)。"""
    chars = list(sequence)
    length = end - start + 1
    masked = 0
    for hit in overlaps:
        a = max(start, hit["other_start"])
        b = min(end, hit["other_end"])
        if b < a:
            continue
        if strand == "+":
            i0, i1 = a - start, b - start
        else:  # 负链序列已反向互补：基因组坐标越大，序列下标越小
            i0, i1 = end - b, end - a
        for idx in range(max(0, i0), min(length - 1, i1) + 1):
            if chars[idx] != "N":
                chars[idx] = "N"
                masked += 1
    return "".join(chars), masked
