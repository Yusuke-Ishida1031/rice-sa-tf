"""启动子区间计算与序列提取。"""
from __future__ import annotations

from dataclasses import dataclass

from modules.common.fasta import FastaReader
from modules.common.seq import revcomp


@dataclass
class PromoterRecord:
    gene_id: str
    gene_name: str
    chrom: str
    strand: str
    tss: int
    upstream: int
    start: int          # 基因组 1-based 起点（正链坐标）
    end: int            # 基因组 1-based 终点
    requested_length: int
    obtained_length: int
    truncated: bool
    sequence: str       # 统一输出为“相对 TSS 的上游方向”序列

    def to_row(self) -> dict:
        return {
            "gene_id": self.gene_id,
            "gene_name": self.gene_name,
            "chrom": self.chrom,
            "strand": self.strand,
            "tss": self.tss,
            "upstream_bp": self.upstream,
            "genomic_start": self.start,
            "genomic_end": self.end,
            "requested_length": self.requested_length,
            "obtained_length": self.obtained_length,
            "truncated_at_contig_edge": self.truncated,
            "region_label": f"{self.gene_id}_up{self.upstream}",
        }


def promoter_interval(chrom: str, tss: int, strand: str, upstream: int,
                      contig_length: int) -> tuple[int, int, bool]:
    """返回 (start, end, truncated)，均为 1-based 闭区间。"""
    if strand == "+":
        start = tss - upstream
        end = tss - 1
    else:
        start = tss + 1
        end = tss + upstream

    truncated = False
    if start < 1:
        start = 1
        truncated = True
    if end > contig_length:
        end = contig_length
        truncated = True
    return start, end, truncated


def extract(reader: FastaReader, gene_id: str, gene_name: str, chrom: str, strand: str,
            tss: int, upstream: int) -> PromoterRecord:
    contig = f"Chr{chrom}"
    start, end, truncated = promoter_interval(chrom, tss, strand, upstream, reader.length(contig))
    raw = reader.fetch(contig, start, end)
    sequence = raw if strand == "+" else revcomp(raw)
    return PromoterRecord(
        gene_id=gene_id,
        gene_name=gene_name,
        chrom=chrom,
        strand=strand,
        tss=int(tss),
        upstream=upstream,
        start=start,
        end=end,
        requested_length=upstream,
        obtained_length=len(sequence),
        truncated=truncated,
        sequence=sequence,
    )
