"""Motif → TF 家族 → 水稻成员映射，以及 TF-target 矩阵构建。"""
from __future__ import annotations

import pandas as pd


def motif_signal_table(best: pd.DataFrame, meta: pd.DataFrame, used_motifs: set[str]) -> pd.DataFrame:
    """把最佳命中表与 JASPAR 家族注释合并，只保留达到条件的记录。"""
    if best.empty:
        return pd.DataFrame()
    merged = best.merge(
        meta[["motif_id", "motif_name", "jaspar_family", "tf_family", "jaspar_class",
              "mapping_status", "mapping_source", "species", "tax_group"]],
        on="motif_id",
        how="left",
        suffixes=("", "_meta"),
    )
    merged["tf_family"] = merged["tf_family"].fillna("")
    merged["_used"] = merged["motif_id"].isin(used_motifs)
    return merged


def family_target_evidence(signal: pd.DataFrame, pvalue_threshold: float,
                           fdr_threshold: float) -> pd.DataFrame:
    """聚合成 (TF 家族, 目标基因) 级别的证据。"""
    if signal.empty:
        return pd.DataFrame()
    passed = signal[
        (signal["best_pvalue"] <= pvalue_threshold)
        & (signal["best_qvalue"] <= fdr_threshold)
        & (signal["tf_family"] != "")
    ]
    if passed.empty:
        return pd.DataFrame()

    grouped = (
        passed.groupby(["tf_family", "gene_id"])
        .agg(
            n_motifs=("motif_id", "nunique"),
            motif_ids=("motif_id", lambda s: ";".join(sorted(set(s)))),
            best_pvalue=("best_pvalue", "min"),
            best_qvalue=("best_qvalue", "min"),
            best_score=("best_score", "max"),
            best_distance_to_tss=("best_distance_to_tss", lambda s: int(s.iloc[0])),
        )
        .reset_index()
    )
    return grouped.sort_values(["tf_family", "best_pvalue"])


def build_matrices(evidence: pd.DataFrame, families: list[str],
                   targets: list[str]) -> tuple[pd.DataFrame, pd.DataFrame]:
    """返回 (命中 motif 数矩阵, 0/1 关系矩阵)。"""
    counts = pd.DataFrame(0, index=families, columns=targets)
    binary = pd.DataFrame(0, index=families, columns=targets)
    for _, row in evidence.iterrows():
        if row["tf_family"] in counts.index and row["gene_id"] in counts.columns:
            counts.loc[row["tf_family"], row["gene_id"]] = int(row["n_motifs"])
            binary.loc[row["tf_family"], row["gene_id"]] = 1
    counts.index.name = "tf_family"
    binary.index.name = "tf_family"
    return counts.reset_index(), binary.reset_index()


def expand_members(evidence: pd.DataFrame, members: pd.DataFrame) -> pd.DataFrame:
    """把家族级证据展开到具体水稻成员（成员级证据仍待表达数据收缩）。"""
    if evidence.empty or members.empty:
        return pd.DataFrame()
    expanded = evidence.merge(
        members[["gene_id", "tf_family", "annotation"]].rename(
            columns={"gene_id": "tf_member_id", "annotation": "member_annotation"}
        ),
        on="tf_family",
        how="inner",
    )
    expanded["member_level_status"] = "family_level_evidence_pending_expression"
    return expanded.sort_values(["tf_family", "best_pvalue", "tf_member_id"])


def family_statistics(evidence: pd.DataFrame, members: pd.DataFrame, targets: list[str]) -> pd.DataFrame:
    if evidence.empty:
        return pd.DataFrame()
    stats = (
        evidence.groupby("tf_family")
        .agg(
            n_target_genes=("gene_id", "nunique"),
            n_motifs=("motif_ids", "nunique"),
            best_pvalue=("best_pvalue", "min"),
            best_qvalue=("best_qvalue", "min"),
        )
        .reset_index()
    )
    member_counts = members.groupby("tf_family").size().rename("rice_member_count").reset_index()
    stats = stats.merge(member_counts, on="tf_family", how="left")
    stats["rice_member_count"] = stats["rice_member_count"].fillna(0).astype(int)
    stats["target_genes"] = stats["n_target_genes"].astype(str) + "/" + str(len(targets))
    stats["shared_regulator"] = stats["n_target_genes"] >= 2
    return stats.sort_values(["n_target_genes", "best_pvalue"], ascending=[False, True])
