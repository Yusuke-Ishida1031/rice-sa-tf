"""图表：顺式元件/motif 分布、候选证据热图、TF-target 网络、权重敏感性。"""
from __future__ import annotations

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker as mticker
import numpy as np
import pandas as pd

plt.rcParams["font.sans-serif"] = ["Microsoft YaHei", "SimHei", "DengXian", "DejaVu Sans"]
plt.rcParams["axes.unicode_minus"] = False

FAMILY_COLOR = "#2f6f9f"
GENE_COLOR = "#c46a3a"
ACCENT = "#7a4f9e"
GRID = "#e3e6ea"


def _labels(ids: list[str], names: dict[str, str]) -> list[str]:
    return [f"{names.get(i, '')}\n{i[-7:]}" if names.get(i) else i[-7:] for i in ids]


def _save(fig, out_path: Path, dpi: int) -> Path:
    """同时输出 PDF（交付）与 PNG（报告内嵌）。"""
    out_path = Path(out_path)
    fig.savefig(out_path, dpi=dpi)
    if out_path.suffix.lower() == ".pdf":
        fig.savefig(out_path.with_suffix(".png"), dpi=dpi)
    return out_path


def motif_distribution(cis_counts: pd.DataFrame, pwm_matrix: pd.DataFrame,
                       target_ids: list[str], names: dict[str, str], out_path: Path,
                       dpi: int = 300) -> Path:
    """左：策展顺式元件 × 目标基因计数热图；右：TF 家族 × 目标基因 PWM 命中热图。"""
    fig, axes = plt.subplots(1, 2, figsize=(13, 6.2),
                             gridspec_kw={"width_ratios": [1.35, 1]})

    if not cis_counts.empty:
        # 与 Module 5 主模型一致：核心启动子元件（TATA/CAAT）不作为 TF 证据展示
        counts = cis_counts
        if "element_type" in counts.columns:
            counts = counts[counts["element_type"].astype(str).str.lower() != "core"]
    else:
        counts = cis_counts
    if not counts.empty:
        columns = [c for c in target_ids if c in counts.columns]
        matrix = counts.set_index("element_name")[columns].astype(float)
        matrix = matrix.loc[matrix.sum(axis=1).sort_values(ascending=False).index]
        _heatmap(axes[0], matrix.to_numpy(), list(matrix.index), _labels(columns, names),
                 "顺式元件命中数（不含核心元件）", "A. 策展顺式元件分布")
    else:
        axes[0].text(0.5, 0.5, "无顺式元件结果", ha="center", va="center")
        axes[0].axis("off")

    if not pwm_matrix.empty:
        columns = [c for c in target_ids if c in pwm_matrix.columns]
        matrix = pwm_matrix.set_index("tf_family")[columns].astype(float)
        matrix = matrix.loc[matrix.sum(axis=1).sort_values(ascending=False).index]
        _heatmap(axes[1], matrix.to_numpy(), list(matrix.index), _labels(columns, names),
                 "达到阈值的 motif 数", "B. PWM 扫描家族分布", cmap="YlGnBu")
    else:
        axes[1].text(0.5, 0.5, "无 PWM 命中", ha="center", va="center")
        axes[1].axis("off")

    fig.suptitle("9 个 SA 相关基因启动子（2000 bp）顺式元件与 PWM motif 分布", fontsize=13)
    fig.tight_layout(rect=(0, 0, 1, 0.96))
    _save(fig, out_path, dpi)
    plt.close(fig)
    return out_path


def _heatmap(ax, data: np.ndarray, rows: list[str], cols: list[str], cbar_label: str,
             title: str, cmap: str = "OrRd") -> None:
    im = ax.imshow(data, aspect="auto", cmap=cmap, interpolation="nearest")
    ax.set_xticks(range(len(cols)), cols, rotation=90, fontsize=8)
    ax.set_yticks(range(len(rows)), rows, fontsize=9)
    ax.set_title(title, fontsize=11, loc="left")
    for i in range(data.shape[0]):
        for j in range(data.shape[1]):
            value = data[i, j]
            if value:
                ax.text(j, i, f"{int(value)}", ha="center", va="center", fontsize=7,
                        color="#1a1a1a" if value < data.max() * 0.65 else "white")
    ax.set_xticks(np.arange(-0.5, len(cols), 1), minor=True)
    ax.set_yticks(np.arange(-0.5, len(rows), 1), minor=True)
    ax.grid(which="minor", color="white", linewidth=0.8)
    ax.tick_params(which="minor", length=0)
    cbar = plt.colorbar(im, ax=ax, fraction=0.04, pad=0.03)
    cbar.ax.set_title(cbar_label, fontsize=7.5, pad=8)
    cbar.ax.tick_params(labelsize=7)
    if data.max() <= 10:
        cbar.locator = mticker.MaxNLocator(integer=True)
        cbar.update_ticks()


def evidence_heatmap(ranking_df: pd.DataFrame, out_path: Path, dpi: int = 300) -> Path:
    """候选家族各维度得分热图，缺失证据留白。"""
    dims = ["motif_score", "coexpression_score", "de_score", "annotation_score"]
    labels = ["Motif", "共表达", "差异表达", "功能先验"]
    df = ranking_df.copy()
    for dim in dims:
        if dim not in df.columns:
            df[dim] = np.nan
    data = df[dims].apply(pd.to_numeric, errors="coerce").to_numpy(dtype=float)

    fig, ax = plt.subplots(figsize=(7.2, 0.42 * len(df) + 2.2))
    cmap = plt.get_cmap("YlGnBu").copy()
    cmap.set_bad("#f0f0f0")
    im = ax.imshow(np.ma.masked_invalid(data), aspect="auto", cmap=cmap, vmin=0, vmax=100)
    ax.set_xticks(range(len(labels)), labels, fontsize=9)
    ax.set_yticks(range(len(df)),
                  [f"{r.tf_family} ({int(r['rank'])})" for _, r in df.iterrows()], fontsize=8)
    for i in range(data.shape[0]):
        for j in range(data.shape[1]):
            if np.isfinite(data[i, j]):
                ax.text(j, i, f"{data[i, j]:.0f}", ha="center", va="center", fontsize=7)
            else:
                ax.text(j, i, "NA", ha="center", va="center", fontsize=7, color="#9aa0a6")
    ax.set_xticks(np.arange(-0.5, len(labels), 1), minor=True)
    ax.set_yticks(np.arange(-0.5, len(df), 1), minor=True)
    ax.grid(which="minor", color="white", linewidth=0.8)
    ax.tick_params(which="minor", length=0)
    cbar = plt.colorbar(im, ax=ax, fraction=0.035, pad=0.02)
    cbar.set_label("维度得分（0-100）", fontsize=8)
    ax.set_title("候选 TF 家族证据维度得分（括号内为综合排名）", fontsize=11, loc="left")
    fig.tight_layout()
    _save(fig, out_path, dpi)
    plt.close(fig)
    return out_path


def motif_target_network(target_level: pd.DataFrame, ranking_df: pd.DataFrame,
                         names: dict[str, str], out_path: Path, dpi: int = 300,
                         max_families: int = 8) -> Path:
    """家族–目标基因二分网络；边权表示该家族在该基因启动子上的证据强度。"""
    import networkx as nx

    top = ranking_df.head(max_families)["tf_family"].tolist()
    edges = target_level[target_level["tf_family"].isin(top)].copy()
    graph = nx.Graph()
    for family in top:
        rank = int(ranking_df.loc[ranking_df["tf_family"] == family, "rank"].iloc[0])
        graph.add_node(family, kind="family", rank=rank)
    for gene in edges["gene_id"].unique():
        graph.add_node(gene, kind="gene", label=names.get(gene, gene))

    for _, row in edges.iterrows():
        if row["relation_binary"] != 1:
            continue
        weight = 1 + np.log1p(row["pwm_n_motifs"] + row["cis_hits"])
        graph.add_edge(row["tf_family"], row["gene_id"], weight=weight,
                       source=row["evidence_source"])

    fig, ax = plt.subplots(figsize=(9.5, 6.5))
    n_fam = max(len(top), 1)
    n_gene = max(sum(1 for _, d in graph.nodes(data=True) if d["kind"] == "gene"), 1)
    family_nodes = [n for n, d in graph.nodes(data=True) if d["kind"] == "family"]
    gene_nodes = [n for n, d in graph.nodes(data=True) if d["kind"] == "gene"]
    pos = {}
    for i, node in enumerate(sorted(family_nodes,
                                    key=lambda x: graph.nodes[x]["rank"])):
        pos[node] = (0.0, 1 - i / max(n_fam - 1, 1) if n_fam > 1 else 0.5)
    for i, node in enumerate(gene_nodes):
        pos[node] = (1.0, 1 - i / max(n_gene - 1, 1) if n_gene > 1 else 0.5)

    pwm_edges = [(u, v) for u, v in graph.edges() if graph[u][v]["source"] != "cis_element_only"]
    cis_edges = [(u, v) for u, v in graph.edges() if graph[u][v]["source"] == "cis_element_only"]
    nx.draw_networkx_edges(graph, pos, ax=ax, edgelist=cis_edges,
                           width=[graph[u][v]["weight"] * 0.6 for u, v in cis_edges],
                           edge_color="#cfd6dd", style="dashed", alpha=0.75)
    nx.draw_networkx_edges(graph, pos, ax=ax, edgelist=pwm_edges,
                           width=[graph[u][v]["weight"] * 1.1 for u, v in pwm_edges],
                           edge_color="#7f8fa3", alpha=0.85)
    nx.draw_networkx_nodes(graph, pos, nodelist=family_nodes, ax=ax, node_size=1500,
                           node_color=FAMILY_COLOR, node_shape="o")
    nx.draw_networkx_nodes(graph, pos, nodelist=gene_nodes, ax=ax, node_size=1300,
                           node_color=GENE_COLOR, node_shape="s")
    nx.draw_networkx_labels(graph, pos, ax=ax,
                            labels={n: n for n in family_nodes}, font_size=9,
                            font_color="white")
    nx.draw_networkx_labels(graph, pos, ax=ax,
                            labels={n: names.get(n, n) or n for n in gene_nodes},
                            font_size=9)
    ax.axis("off")
    ax.set_xlim(-0.25, 1.25)
    ax.set_title("候选 TF 家族 – SA 相关目标基因 调控网络", fontsize=11)
    ax.text(0.5, -0.03,
            "实线：PWM 序列层面支持（含/不含元件）；虚线：仅策展顺式元件支持。"
            "连线为预测的 motif / 顺式元件证据，不代表已验证结合、激活或抑制。",
            transform=ax.transAxes, ha="center", fontsize=8, color="#5c6672")
    fig.tight_layout()
    _save(fig, out_path, dpi)
    plt.close(fig)
    return out_path


def ranking_sensitivity(sens_compare: pd.DataFrame, out_path: Path, dpi: int = 300) -> Path:
    """不同权重方案下的排名变化（斜率图）。"""
    rank_cols = [c for c in sens_compare.columns if c.endswith("_rank")]
    if not rank_cols:
        return out_path
    fig, ax = plt.subplots(figsize=(9.5, 0.42 * len(sens_compare) + 2.4))
    x = np.arange(len(rank_cols))
    for _, row in sens_compare.iterrows():
        y = [row[c] for c in rank_cols]
        ax.plot(x, y, marker="o", markersize=4, linewidth=1.4, alpha=0.85)
        ax.annotate(row["tf_family"], (x[0], y[0]), xytext=(-8, 0), textcoords="offset points",
                    ha="right", va="center", fontsize=8)
        ax.annotate(int(y[-1]), (x[-1], y[-1]), xytext=(8, 0), textcoords="offset points",
                    ha="left", va="center", fontsize=8)
    ax.set_xticks(x, [c.replace("_rank", "") for c in rank_cols], rotation=20, fontsize=8)
    ax.set_ylabel("排名（1 = 最优）")
    ax.invert_yaxis()
    ax.grid(axis="y", color=GRID)
    ax.set_title("权重敏感性：不同权重方案下候选家族排名变化", fontsize=11)
    fig.tight_layout()
    _save(fig, out_path, dpi)
    plt.close(fig)
    return out_path


def promoter_architecture(coords: pd.DataFrame, names: dict[str, str],
                         out_path: Path, dpi: int = 300) -> Path:
    """各基因 TSS 上游各窗口长度与坐标一致性概览。"""
    fig, ax = plt.subplots(figsize=(9, 0.45 * len(coords) + 1.8))
    df = coords.copy()
    labels = [f"{names.get(g, '')} ({g[-7:]})" if names.get(g) else g for g in df["gene_id"]]
    y = np.arange(len(df))
    ax.barh(y, df["obtained_length"], color="#5f8f6f", alpha=0.85)
    ax.set_yticks(y, labels, fontsize=8)
    ax.set_xlabel("提取长度 (bp)")
    ax.set_title("启动子序列提取长度（2000 bp 窗口）", fontsize=11)
    for i, value in enumerate(df["obtained_length"]):
        ax.text(value + 10, i, f"{int(value)}", va="center", fontsize=7)
    ax.set_xlim(0, df["obtained_length"].max() * 1.15)
    ax.grid(axis="x", color=GRID)
    fig.tight_layout()
    _save(fig, out_path, dpi)
    plt.close(fig)
    return out_path


def family_stability_bars(stability: pd.DataFrame, out_path: Path, dpi: int = 300) -> Path:
    """家族进入 Top5 的情景比例。"""
    if stability is None or stability.empty:
        return out_path
    df = stability.sort_values("top5_frequency")
    fig, ax = plt.subplots(figsize=(8.2, 0.42 * len(df) + 1.8))
    y = np.arange(len(df))
    colors = [ACCENT if f == df["top5_frequency"].max() else FAMILY_COLOR for f in df["top5_frequency"]]
    ax.barh(y, df["top5_frequency"] * 100, color=colors, alpha=0.88)
    for i, (value, mean_rank) in enumerate(zip(df["top5_frequency"], df["mean_rank"])):
        ax.text(value * 100 + 1, i, f"{value * 100:.0f}%（均名 {mean_rank:.1f}）", va="center", fontsize=7.5)
    ax.set_yticks(y, df["tf_family"], fontsize=9)
    ax.set_xlabel("进入前 5 名的情景比例 (%)")
    ax.set_xlim(0, 112)
    ax.set_title("家族排名的情景稳定性：Top5 出现频率", fontsize=11)
    ax.grid(axis="x", color=GRID)
    fig.tight_layout()
    _save(fig, out_path, dpi)
    plt.close(fig)
    return out_path


def family_rank_distribution(rank_long: pd.DataFrame, out_path: Path,
                             dpi: int = 300) -> Path:
    """各家族在全部情景下的排名分布。"""
    if rank_long is None or rank_long.empty:
        return out_path
    order = rank_long.groupby("tf_family")["rank"].mean().sort_values().index.tolist()
    data = [rank_long.loc[rank_long["tf_family"] == family, "rank"].to_numpy() for family in order]
    fig, ax = plt.subplots(figsize=(9.6, 4.6))
    box = ax.boxplot(data, labels=order, patch_artist=True, widths=0.62,
                     medianprops={"color": "#333333", "linewidth": 1.2},
                     flierprops={"marker": ".", "markersize": 2, "alpha": 0.35})
    for patch in box["boxes"]:
        patch.set_facecolor(FAMILY_COLOR)
        patch.set_alpha(0.55)
    ax.set_ylabel("情景内排名（1 = 最优）")
    ax.invert_yaxis()
    ax.set_title("家族排名的情景分布（越低越稳定靠前）", fontsize=11)
    ax.grid(axis="y", color=GRID)
    plt.setp(ax.get_xticklabels(), rotation=35, ha="right", fontsize=8.5)
    fig.tight_layout()
    _save(fig, out_path, dpi)
    plt.close(fig)
    return out_path


def member_stability_heatmap(member_transition: pd.DataFrame, out_path: Path,
                             top_n: int = 30, dpi: int = 300) -> Path:
    """成员在 12 个 motif 情景下的排名热图（筛选名次，与报告主表一致）。"""
    if member_transition is None or member_transition.empty:
        return out_path
    rank_col = "provisional_rank" if "provisional_rank" in member_transition.columns else "score_rank"
    means = member_transition.groupby("gene_id")[rank_col].mean().nsmallest(top_n)
    subset = member_transition[member_transition["gene_id"].isin(means.index)]
    pivot = subset.pivot_table(index="gene_id", columns="scenario_id",
                               values=rank_col, aggfunc="min")
    pivot = pivot.reindex(means.index)
    fig, ax = plt.subplots(figsize=(10.5, 0.33 * len(pivot) + 1.8))
    data = pivot.to_numpy(dtype=float)
    image = ax.imshow(data, aspect="auto", cmap="viridis_r")
    ax.set_xticks(range(pivot.shape[1]), pivot.columns, rotation=45, ha="right", fontsize=7)
    ax.set_yticks(range(pivot.shape[0]), pivot.index, fontsize=7)
    for i in range(pivot.shape[0]):
        for j in range(pivot.shape[1]):
            value = data[i, j]
            if np.isfinite(value):
                ax.text(j, i, f"{int(value)}", ha="center", va="center", fontsize=5.5,
                        color="white" if value > np.nanmedian(data) else "black")
    ax.set_title("成员级暂定排名在不同 motif 情景下的稳定性", fontsize=11)
    fig.colorbar(image, ax=ax, fraction=0.025, pad=0.02, label="排名")
    fig.tight_layout()
    _save(fig, out_path, dpi)
    plt.close(fig)
    return out_path


def target_expression_response(target_de: pd.DataFrame, names: dict[str, str],
                               out_path: Path, dpi: int = 300) -> Path:
    """9 个目标基因在侵染处理下的 log2FC；显著者实心，未显著者描边。"""
    if target_de is None or target_de.empty:
        return out_path
    df = target_de.copy().sort_values("log2fc")
    labels = [f"{names.get(g, '')} ({g[-7:]})" if names.get(g) else g for g in df["gene_id"]]
    y = np.arange(len(df))
    significant = df["significant"].astype(bool).to_numpy()
    colors = ["#b3452f" if value > 0 else "#2f6f9f" for value in df["log2fc"]]

    fig, ax = plt.subplots(figsize=(8.4, 0.44 * len(df) + 1.9))
    bars = ax.barh(y, df["log2fc"], color=colors, alpha=0.9)
    for bar, is_sig in zip(bars, significant):
        if not is_sig:
            bar.set_facecolor("white")
            bar.set_edgecolor(colors[int(bar.get_y() + 0.5)])
            bar.set_linewidth(1.4)
    ax.axvline(0, color="#333333", linewidth=0.9)
    ax.set_yticks(y, labels, fontsize=8)
    ax.set_xlabel("log2 fold change（处理 vs 对照）")
    ax.set_title("目标基因对病原侵染的转录响应（实心 = FDR 显著）", fontsize=11)
    for i, (value, fdr) in enumerate(zip(df["log2fc"], df["fdr"])):
        offset = 0.05 if value >= 0 else -0.05
        ax.text(value + offset, i, f"{value:+.2f}  FDR={fdr:.1e}",
                va="center", ha="left" if value >= 0 else "right", fontsize=7)
    span = max(abs(df["log2fc"]).max() * 1.9, 1.0)
    ax.set_xlim(-span, span)
    ax.grid(axis="x", color=GRID)
    fig.tight_layout()
    _save(fig, out_path, dpi)
    plt.close(fig)
    return out_path
