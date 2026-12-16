"""背景启动子富集检验：判断 motif / 顺式元件是否真的高于随机背景。

动机
- AAAG 这类短序列在植物启动子中普遍存在，"目标启动子都有"本身不构成证据；
- 随机抽取等长基因组窗口（GC 尽量匹配），比较命中率，才能判断是否富集；
- 输出经验 P 值与富集倍数，作为 motif 证据特异性的独立校验。

统计设计（v2）
- 判据从「单条启动子 min-p <= 阈值」改为「每 kb 命中密度」，
  避免在 ~4000 窗口上取极值导致单条启动子 FPR 高达 4%–33%。
- 检验从二项检验改为置换检验：以背景启动子的密度分布为零模型，
  重复抽取 n_target 条计算均值，得到目标集均值的经验 p 值。
- 多重检验：对全部 motif 的置换 p 值做 BH 校正（不再先按目标过筛 motif）。

统计设计（v3）
- 家族级显著性不再用条目级 p 值的 Fisher 合并：同家族 PWM 扫的是同一批启动子，
  条目间高度相关，Fisher 的独立性假定会给出严重反保守的 p（SBP 曾因此得到 1e-23）。
- 改为家族层置换：先把同家族条目的「每 kb 密度」按背景启动子取平均，
  再沿用同一组共享置换索引抽样，零模型自动保留条目间相关结构。
- 家族级 p 与条目级 p 分别做 BH；家族层结果写入 background_enrichment_family.tsv。
"""
from __future__ import annotations

import multiprocessing as mp
from typing import Optional

import numpy as np
import pandas as pd
from scipy import stats

from modules.common.seq import revcomp
from modules.motif import cis_elements


def sample_background(reader, chroms: list[str], length: int, n: int,
                      target_gc: float, tolerance: float = 0.03,
                      seed: int = 20260101, max_attempts: int = 2000000) -> dict[str, str]:
    """随机抽取等长基因组窗口，GC 接近目标启动子均值。"""
    rng = np.random.default_rng(seed)
    contigs = [f"Chr{c}" for c in chroms if f"Chr{c}" in reader.contigs]
    if not contigs:
        return {}
    lengths = {c: reader.length(c) for c in contigs}
    out: dict[str, str] = {}
    attempts = 0
    while len(out) < n and attempts < max_attempts:
        attempts += 1
        chrom = contigs[int(rng.integers(0, len(contigs)))]
        if lengths[chrom] <= length + 1:
            continue
        start = int(rng.integers(1, lengths[chrom] - length))
        seq = reader.fetch(chrom, start, start + length - 1)
        if not seq:
            continue
        gc = (seq.count("G") + seq.count("C")) / len(seq)
        if abs(gc - target_gc) > tolerance:
            continue
        out[f"bg{len(out):05d}_{chrom}_{start}"] = seq
    return out


def sample_promoter_background(reader, loci: pd.DataFrame, exclude_ids: set[str],
                               length: int, n: int, target_gc: float,
                               tolerance: float = 0.03, seed: int = 20260102) -> dict[str, str]:
    """从非目标基因的 TSS 上游窗口抽样，作为"真实启动子"背景。

    以基因 5' 端近似 TSS（正链取 start，负链取 stop），与目标提取规则一致。
    """
    rng = np.random.default_rng(seed)
    candidates = loci[~loci["gene_id"].isin(exclude_ids)].copy()
    if candidates.empty:
        return {}
    candidates = candidates.sort_values("gene_id").reset_index(drop=True)
    order = rng.permutation(len(candidates))
    out: dict[str, str] = {}
    for idx in order:
        if len(out) >= n:
            break
        row = candidates.iloc[int(idx)]
        chrom = f"Chr{row['chrom']}"
        if chrom not in reader.contigs:
            continue
        start, stop, strand = int(row["start"]), int(row["stop"]), str(row["strand"])
        if strand == "+":
            a, b = start - length, start - 1
        else:
            a, b = stop + 1, stop + length
        contig_len = reader.length(chrom)
        if a < 1 or b > contig_len:
            continue
        seq = reader.fetch(chrom, a, b)
        if not seq or len(seq) < length:
            continue
        if strand == "-":
            seq = revcomp(seq)
        gc = (seq.count("G") + seq.count("C")) / len(seq)
        if abs(gc - target_gc) > tolerance:
            continue
        out[f"prom{len(out):05d}_{row['gene_id']}"] = seq
    return out


def _gc(sequences: dict[str, str]) -> float:
    total = gc = 0
    for seq in sequences.values():
        total += len(seq)
        gc += seq.count("G") + seq.count("C")
    return gc / max(total, 1)


def _family_rows(observed: dict[str, float], bg_vectors: dict[str, np.ndarray],
                 family_of: dict[str, str], n_perm: int, n_t: int, n_bg: int,
                 seed: int, label: str, evidence_type: str,
                 shared_indices: Optional[np.ndarray] = None,
                 known_families: Optional[set[str]] = None) -> pd.DataFrame:
    """家族层置换检验。

    统计量：同家族条目的目标平均密度（对背景启动子取平均后再抽样）。
    零模型：与条目级共用同一组共享置换索引，逐条 motif 的相关结构因此被保留，
    不再依赖 Fisher 合并的独立性假定。
    """
    family_of = {str(k): str(v).strip() for k, v in family_of.items() if str(v).strip()}

    def _tokens(value: str) -> list[str]:
        text = str(value).strip()
        if not text:
            return []
        # 家族名本身可能含斜杠（如 AP2/ERF），已登记的家族不再拆分
        if known_families and text in known_families:
            return [text]
        parts = [t.strip() for t in text.replace(";", "/").split("/") if t.strip()]
        if known_families:
            kept = [p for p in parts if p in known_families]
            if kept:
                return kept
        return parts

    families = sorted({tok for value in family_of.values() for tok in _tokens(value)
                       if tok.lower() != "nan"})
    if not families:
        return pd.DataFrame()
    if shared_indices is None:
        shared_indices = np.random.default_rng(seed).integers(0, n_bg, size=(n_perm, n_t))
    rows = []
    for family in families:
        ids = [i for i in observed if family in _tokens(family_of.get(i, ""))
               and i in bg_vectors and len(bg_vectors[i]) == n_bg]
        if not ids:
            continue
        matrix = np.vstack([np.asarray(bg_vectors[i], dtype=float) for i in ids])
        averaged = matrix.mean(axis=0)
        value = float(np.mean([observed[i] for i in ids]))
        pvalue, fold_enrichment = _permutation_pvalue(
            np.array([value]), averaged, n_perm, shared_indices)
        bg_means = {i: max(float(np.mean(bg_vectors[i])), 1e-12) for i in ids}
        best_item = max(ids, key=lambda i: observed[i] / bg_means[i])
        rows.append({
            "evidence_type": evidence_type,
            "background_type": label,
            "tf_family": family,
            "n_items": len(ids),
            "best_item": best_item,
            "target_mean": round(value, 4),
            "background_mean": round(float(np.mean(averaged)), 4),
            "fold_enrichment": fold_enrichment,
            "pvalue": float(pvalue),
        })
    return pd.DataFrame(rows)


def cis_enrichment(elements: list, target: dict[str, str],
                   background: dict[str, str], label: str = "genomic",
                   n_perm: int = 10000, seed: int = 20260101,
                   known_families: Optional[set[str]] = None
                   ) -> tuple[pd.DataFrame, pd.DataFrame]:
    """顺式元件在目标启动子与背景启动子中的出现率比较。

    返回 (条目级结果, 家族级置换结果)。条目级保留出现率与 Fisher 精确检验，
    家族级用元件×启动子的命中数做置换，与 PWM 层口径一致。
    """
    _, target_counts, _ = cis_elements.scan(elements, target)
    _, bg_counts, _ = cis_elements.scan(elements, background)
    target_ids = [c for c in target_counts.columns if c in target]
    bg_ids = [c for c in bg_counts.columns if c in background]

    rows, observed, vectors, family_of = [], {}, {}, {}
    for _, element in target_counts.iterrows():
        t_values = pd.to_numeric(element[target_ids], errors="coerce").fillna(0)
        b_row = bg_counts[bg_counts["element_id"] == element["element_id"]]
        if b_row.empty:
            continue
        b_values = pd.to_numeric(b_row.iloc[0][bg_ids], errors="coerce").fillna(0)
        n_t = len(target_ids)
        k_t = int((t_values > 0).sum())
        n_b = len(bg_ids)
        k_b = int((b_values > 0).sum())
        rate = k_b / max(n_b, 1)
        # 背景出现率为 0 时不能用 binomtest(rate=0)（会返回 p=1，方向相反）。
        # 用 Fisher 精确检验处理 2×2 表，零背景命中会得到该分辨率下最小的 p。
        pvalue = stats.fisher_exact(
            [[k_t, max(n_t - k_t, 0)], [k_b, max(n_b - k_b, 0)]],
            alternative="greater",
        ).pvalue if (k_t > 0 or k_b > 0) else 1.0
        rows.append({
            "evidence_type": "cis_element",
            "background_type": label,
            "item": element["element_id"],
            "tf_family": element.get("tf_family", ""),
            "target_promoters_with_hit": k_t,
            "target_promoters_total": n_t,
            "background_promoters_total": n_b,
            "target_rate": round(k_t / max(n_t, 1), 3),
            "background_rate": round(rate, 3),
            "fold_enrichment": round((k_t / max(n_t, 1)) / rate, 2) if rate > 0 else np.inf,
            "pvalue": pvalue,
        })
        observed[element["element_id"]] = float(t_values.mean())
        vectors[element["element_id"]] = b_values.to_numpy(dtype=float)
        family_of[element["element_id"]] = str(element.get("tf_family", "")).strip()
    items = pd.DataFrame(rows)
    family = _family_rows(observed, vectors, family_of, n_perm, len(target_ids),
                          len(bg_ids), seed, label, "cis_element",
                          known_families=known_families) if items.shape[0] else pd.DataFrame()
    return items, family



def _permutation_pvalue(target_density: np.ndarray, bg_density: np.ndarray,
                        n_perm: int, shared_indices: np.ndarray) -> tuple[float, float]:
    """对单个 motif 做置换检验。

    shared_indices: (n_perm, n_t) 的背景抽样索引，所有 motif 共享同一组置换，
                    保证不同 motif 的 p 值可比。
    返回 (pvalue, fold_enrichment)。
    """
    n_t = len(target_density)
    observed = float(np.mean(target_density))
    bg_mean = float(np.mean(bg_density))
    # 零分布：每组 n_t 条背景的密度均值
    null_means = bg_density[shared_indices].mean(axis=1)
    pvalue = (np.sum(null_means >= observed) + 1.0) / (n_perm + 1.0)
    fold_enrichment = observed / bg_mean if bg_mean > 0 else np.inf
    return float(pvalue), float(fold_enrichment)


def pwm_enrichment(motifs: list, meta: pd.DataFrame, target: dict[str, str],
                   background: dict[str, str], background_model: np.ndarray,
                   pvalue_threshold: float, fdr_threshold: float,
                   both_strands: bool, logger=None,
                   label: str = "genomic", n_perm: int = 10000,
                   n_workers: Optional[int] = None,
                   perm_seed: int = 20260101,
                   known_families: Optional[set[str]] = None
                   ) -> tuple[pd.DataFrame, pd.DataFrame]:
    """PWM 富集检验：基于每 kb 命中密度的置换检验。

    统计量：目标启动子的平均密度 vs 背景启动子的平均密度。
    零模型：从背景中重复抽取 n_target 条，计算密度均值分布。
    p 值：经验尾概率（(sum(null >= observed) + 1) / (n_perm + 1)）。
    返回 (条目级结果, 家族级置换结果)。
    """
    from modules.motif import scan

    if not motifs:
        return pd.DataFrame(), pd.DataFrame()

    if n_workers is None:
        n_workers = min(mp.cpu_count(), 4)

    # 只取每条启动子的命中密度：背景检验不需要 q 值与命中明细
    target_dens = scan.densities(
        target, motifs, background_model, pvalue_threshold,
        both_strands=both_strands, n_workers=n_workers,
    )
    background_dens = scan.densities(
        background, motifs, background_model, pvalue_threshold,
        both_strands=both_strands, n_workers=n_workers,
    )
    if logger:
        logger.info("  背景 PWM 扫描完成：%d 个 motif × %d 条背景启动子", len(motifs), len(background))

    n_bg = len(background)
    family_col = "tf_family" if "tf_family" in meta.columns else "jaspar_family"
    lookup = dict(zip(meta["motif_id"], meta[family_col]))

    # 按 motif 收集目标与背景的密度向量（长度不足未扫描的启动子为 NaN，剔除）
    target_density: dict[str, np.ndarray] = {}
    bg_density: dict[str, np.ndarray] = {}
    for motif_id, values in target_dens.items():
        target_density[motif_id] = values[~np.isnan(values)]
    for motif_id, values in background_dens.items():
        bg_density[motif_id] = values[~np.isnan(values)]

    if not target_density:
        return pd.DataFrame(), pd.DataFrame()

    n_t = len(target)
    rng = np.random.default_rng(perm_seed)
    # 共享置换索引：所有 motif（含家族层）使用同一组背景抽样，保证 p 值可比
    shared_indices = rng.integers(0, n_bg, size=(n_perm, n_t))

    rows, observed = [], {}
    for motif_id, t_dens in target_density.items():
        family = lookup.get(motif_id, "")
        family = family if isinstance(family, str) else ""
        b_dens = bg_density.get(motif_id, np.zeros(n_bg))
        pvalue, fold_enrichment = _permutation_pvalue(t_dens, b_dens, n_perm, shared_indices)
        k_t = int((t_dens > 0).sum())
        k_b = int((b_dens > 0).sum())
        rows.append({
            "evidence_type": "PWM",
            "background_type": label,
            "item": motif_id,
            "tf_family": family,
            "target_promoters_with_hit": k_t,
            "target_promoters_total": n_t,
            "background_promoters_total": n_bg,
            "target_rate": round(k_t / max(n_t, 1), 3),
            "background_rate": round(k_b / max(n_bg, 1), 3),
            "target_mean_density": round(float(np.mean(t_dens)), 4),
            "background_mean_density": round(float(np.mean(b_dens)), 4),
            "fold_enrichment": fold_enrichment,
            "pvalue": pvalue,
        })
        observed[motif_id] = float(np.mean(t_dens))
    family_of = {m: (lookup.get(m) if isinstance(lookup.get(m), str) else "")
                 for m in observed}
    families = _family_rows(observed, bg_density, family_of, n_perm, n_t, n_bg,
                            perm_seed, label, "PWM", shared_indices=shared_indices,
                            known_families=known_families)
    return pd.DataFrame(rows), families


def add_fdr(table: pd.DataFrame, fdr_threshold: float = 0.05) -> pd.DataFrame:

    """按证据类型 × 背景层分别做 BH 校正。

    PWM 与顺式元件是两套不同的检验（805 个 PWM vs 21 个元件），
    合并做 BH 会让元件检验被 PWM 的数量稀释，因此分开校正。
    """
    if table is None or table.empty:
        return table
    from modules.expression.coexpression import _bh

    frames = []
    keys = [c for c in ("evidence_type", "background_type") if c in table.columns]
    groups = table.groupby(keys, dropna=False) if keys else [("all", table)]
    for _, group in groups:
        part = group.copy()
        part["fdr"] = _bh(part["pvalue"].to_numpy())
        # enriched 只认 FDR（与 config 的 fdr_threshold 一致）；名义显著另列保留
        part["enriched"] = part["fdr"] <= float(fdr_threshold)
        part["nominal_enriched"] = (part["pvalue"] <= 0.05) & (
            pd.to_numeric(part["fold_enrichment"], errors="coerce").fillna(0) > 1)
        frames.append(part)
    out = pd.concat(frames, ignore_index=True)
    return out.sort_values(["background_type", "evidence_type", "pvalue", "fold_enrichment"],
                           ascending=[True, True, True, False])
