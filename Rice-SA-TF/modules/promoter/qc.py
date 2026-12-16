"""启动子提取质量检查。"""
from __future__ import annotations

import pandas as pd

from modules.common.seq import gc_content, n_fraction
from modules.promoter.extraction import PromoterRecord


def neighbor_overlap(record: PromoterRecord, loci: pd.DataFrame) -> tuple[str, int]:
    """检查启动子区间是否与其它基因模型重叠。"""
    subset = loci[(loci["chrom"] == record.chrom) & (loci["gene_id"] != record.gene_id)]
    if subset.empty:
        return "", 0
    ov = (
        subset[["start", "stop"]]
        .assign(overlap=lambda d: (d["stop"].clip(upper=record.end) - d["start"].clip(lower=record.start) + 1).clip(lower=0))
        .sort_values("overlap", ascending=False)
    )
    top = ov.iloc[0]
    if top["overlap"] <= 0:
        return "", 0
    gene_id = subset.loc[top.name, "gene_id"]
    return gene_id, int(top["overlap"])


def quality_table(records: list[PromoterRecord], loci: pd.DataFrame,
                  transcript_counts: dict[str, int]) -> pd.DataFrame:
    rows = []
    for rec in records:
        neighbor, overlap_bp = neighbor_overlap(rec, loci)
        n_frac = n_fraction(rec.sequence)
        length_ok = rec.obtained_length == rec.requested_length

        flags = []
        if not length_ok:
            flags.append("length_short")
        if rec.truncated:
            flags.append("contig_edge")
        if n_frac > 0.05:
            flags.append("high_N")
        if neighbor:
            flags.append("overlaps_neighbor_gene")
        if transcript_counts.get(rec.gene_id, 1) > 1:
            flags.append("multiple_transcripts")

        status = "FAIL" if (not length_ok or n_frac > 0.2) else ("WARN" if flags else "PASS")
        rows.append(
            {
                "gene_id": rec.gene_id,
                "region": f"up{rec.upstream}",
                "obtained_length": rec.obtained_length,
                "length_match": length_ok,
                "n_fraction": round(n_frac, 4),
                "gc_content": round(gc_content(rec.sequence), 4),
                "truncated_at_contig_edge": rec.truncated,
                "overlapping_gene": neighbor,
                "overlap_bp": overlap_bp,
                "transcript_count": transcript_counts.get(rec.gene_id, 1),
                "flags": ";".join(flags),
                "status": status,
            }
        )
    return pd.DataFrame(rows)
