"""顺式作用元件注释（基于策展的 IUPAC 元件表）。"""
from __future__ import annotations

from pathlib import Path

import pandas as pd

from modules.common.seq import find_iupac


def load_elements(path: str | Path) -> pd.DataFrame:
    df = pd.read_csv(path, sep="\t", dtype=str).fillna("")
    for col in ("element_id", "element_name", "tf_family", "iupac", "element_type"):
        df[col] = df[col].str.strip()
    return df


def scan(elements: pd.DataFrame, promoters: dict[str, str]) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """返回 (命中明细, 元件×基因计数矩阵, 每元件汇总)。

    promoters: {gene_id: 序列}，序列方向统一为“上游方向”。
    位置以距 TSS 的距离表示（负值 = 上游）。
    """
    hits, counts, summaries = [], [], []
    for _, element in elements.iterrows():
        row_counts = {"element_id": element["element_id"], "element_name": element["element_name"],
                      "tf_family": element["tf_family"], "element_type": element["element_type"]}
        total = 0
        genes_hit = 0
        for gene_id, seq in promoters.items():
            gene_hits = find_iupac(seq, element["iupac"], both_strands=True)
            row_counts[gene_id] = len(gene_hits)
            total += len(gene_hits)
            genes_hit += 1 if gene_hits else 0
            length = len(seq)
            for hit in gene_hits:
                hits.append(
                    {
                        "element_id": element["element_id"],
                        "element_name": element["element_name"],
                        "tf_family": element["tf_family"],
                        "element_type": element["element_type"],
                        "gene_id": gene_id,
                        "strand": hit["strand"],
                        "start_in_promoter": hit["start"],
                        "end_in_promoter": hit["end"],
                        "distance_to_tss": -(length - hit["end"]) - 1,
                        "matched_seq": hit["match"],
                    }
                )
        row_counts["total_hits"] = total
        row_counts["genes_with_element"] = genes_hit
        row_counts["mean_per_promoter"] = round(total / max(len(promoters), 1), 2)
        counts.append(row_counts)
        summaries.append(
            {
                "element_id": element["element_id"],
                "element_name": element["element_name"],
                "tf_family": element["tf_family"],
                "element_type": element["element_type"],
                "total_hits": total,
                "genes_with_element": genes_hit,
                "shared_by_all_genes": genes_hit == len(promoters),
                "iupac": element["iupac"],
                "description": element["description"],
                "source": element["source"],
            }
        )
    return pd.DataFrame(hits), pd.DataFrame(counts), pd.DataFrame(summaries)
