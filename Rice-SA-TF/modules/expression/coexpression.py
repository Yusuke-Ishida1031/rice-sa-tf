"""表达矩阵读取、差异表达接入点与 TF-target 共表达计算。"""
from __future__ import annotations

import multiprocessing as mp
from pathlib import Path
from typing import Optional

import numpy as np
import pandas as pd
from scipy import stats

# worker 全局变量
_WORKER_MATRIX: pd.DataFrame | None = None
_WORKER_TARGETS: list[str] = []
_WORKER_METHODS: tuple[str, ...] = ()
_WORKER_MIN_SAMPLES: int = 8
_WORKER_N_EFF: int = 0


def read_expression_matrix(path: str | Path) -> pd.DataFrame:
    """读取表达矩阵：首列为基因 ID，其余列为样本。

    支持 TSV/CSV，自动去除转录本后缀以统一到 LOC_Os 基因级。
    """
    path = Path(path)
    sep = "\t" if path.suffix.lower() in {".tsv", ".txt"} else ","
    df = pd.read_csv(path, sep=sep, encoding="utf-8-sig")
    df = df.rename(columns={df.columns[0]: "gene_id"})
    df["gene_id"] = df["gene_id"].astype(str).str.split(".").str[0]
    numeric = df.drop(columns=["gene_id"])
    numeric = numeric.apply(pd.to_numeric, errors="coerce")
    numeric.insert(0, "gene_id", df["gene_id"].values)
    return numeric.groupby("gene_id", as_index=True).mean()


def _bh(pvalues: np.ndarray) -> np.ndarray:
    n = len(pvalues)
    if n == 0:
        return pvalues
    order = np.argsort(pvalues)
    ranked = pvalues[order] * n / (np.arange(n) + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    out = np.empty_like(ranked)
    out[order] = np.clip(ranked, 0, 1)
    return out


def demean_by_group(matrix: pd.DataFrame, groups: pd.Series) -> pd.DataFrame:
    """按处理组去均值，扣除处理主效应（B4 修复）。

    对每个基因，减去其在各处理组内的均值，保留组内变异用于共表达分析。
    groups: 索引为样本名、值为处理组标签的 Series。
    """
    aligned = groups.reindex(matrix.columns)
    if aligned.isna().any():
        # 有样本未提供分组，无法去均值，原样返回
        return matrix
    out = matrix.copy()
    for grp in aligned.unique():
        cols = aligned[aligned == grp].index
        if len(cols) > 1:
            out[cols] = out[cols].sub(out[cols].mean(axis=1), axis=0)
    return out


def _corr_one_tf(tf: str) -> list[dict]:
    """worker：计算单个 TF 与所有目标基因的相关性。"""
    rows: list[dict] = []
    if tf not in _WORKER_MATRIX.index:
        return rows
    x = _WORKER_MATRIX.loc[tf].to_numpy(dtype=float)
    for target in _WORKER_TARGETS:
        if tf == target:
            continue
        if target not in _WORKER_MATRIX.index:
            continue
        y = _WORKER_MATRIX.loc[target].to_numpy(dtype=float)
        mask = np.isfinite(x) & np.isfinite(y)
        if mask.sum() < _WORKER_MIN_SAMPLES:
            continue
        n_used = int(mask.sum())
        n_eff = int(_WORKER_N_EFF) if _WORKER_N_EFF else n_used
        df = max(n_eff - 2, 1)
        for method in _WORKER_METHODS:
            if method == "pearson":
                r, _ = stats.pearsonr(x[mask], y[mask])
            else:
                r, _ = stats.spearmanr(x[mask], y[mask])
            # 去组均值后样本不再独立：p 值按有效自由度计算，而不是原始样本数
            r = float(np.clip(r, -0.999999, 0.999999))
            with np.errstate(divide="ignore", invalid="ignore"):
                t_stat = r * np.sqrt(df / max(1.0 - r * r, 1e-12))
            p = float(2.0 * stats.t.sf(abs(t_stat), df))
            rows.append({
                "tf_member_id": tf,
                "target_gene": target,
                "method": method,
                "r": round(r, 4),
                "pvalue": p,
                "n_samples": n_used,
                "n_eff": n_eff,
            })
    return rows


def correlate(matrix: pd.DataFrame, tf_ids: list[str], target_ids: list[str],
              methods: tuple[str, ...] = ("pearson", "spearman"),
              min_samples: int = 8,
              groups: Optional[pd.Series] = None,
              n_workers: Optional[int] = None) -> pd.DataFrame:
    """计算每个候选 TF 与每个目标基因的表达相关性。

    B4 修复：若提供 groups（样本→处理组映射），先按组去均值再计算相关性，
    扣除处理主效应，避免共表达被菌株处理差异驱动。
    多进程：TF 级并行，矩阵通过 Pool initializer 注入 worker。
    """
    # B4: 按处理组去均值
    n_groups = int(groups.nunique()) if groups is not None else 0
    if groups is not None:
        matrix = demean_by_group(matrix, groups)

    usable_tfs = [g for g in tf_ids if g in matrix.index]
    usable_targets = [g for g in target_ids if g in matrix.index]
    n_samples = matrix.shape[1]
    # 去组均值消耗了 n_groups 个自由度；有效样本数按 n - n_groups 计
    n_eff = max(n_samples - n_groups, 3) if n_groups else n_samples
    if n_samples < min_samples or not usable_tfs or not usable_targets:
        return pd.DataFrame()

    if n_workers is None:
        n_workers = min(mp.cpu_count(), max(1, len(usable_tfs) // 4))

    rows: list[dict] = []
    if n_workers <= 1 or len(usable_tfs) <= 4:
        # 单进程
        global _WORKER_MATRIX, _WORKER_TARGETS, _WORKER_METHODS, _WORKER_MIN_SAMPLES, _WORKER_N_EFF
        _WORKER_MATRIX = matrix
        _WORKER_TARGETS = usable_targets
        _WORKER_METHODS = methods
        _WORKER_MIN_SAMPLES = min_samples
        _WORKER_N_EFF = n_eff
        for tf in usable_tfs:
            rows.extend(_corr_one_tf(tf))
    else:
        # 多进程
        ctx = mp.get_context("spawn")
        with ctx.Pool(processes=n_workers, initializer=_init_corr_worker,
                      initargs=(matrix, usable_targets, methods, min_samples, n_eff)) as pool:
            # imap（保序）而非 imap_unordered：完成顺序不稳定会改变并列行的
            # 排列，导致同一输入两次运行的输出表 MD5 不一致。
            for result in pool.imap(_corr_one_tf, usable_tfs, chunksize=max(1, len(usable_tfs) // (n_workers * 4))):
                rows.extend(result)

    df = pd.DataFrame(rows)
    if df.empty:
        return df
    df["fdr"] = _bh(df["pvalue"].to_numpy())
    df["direction"] = np.where(df["r"] > 0, "positive", "negative")
    # 末两级为唯一键：fdr/r 并列时给出确定顺序，避免行序随并行完成顺序漂移
    return df.sort_values(["method", "fdr", "r", "tf_member_id", "target_gene"],
                          ascending=[True, True, False, True, True])


def _init_corr_worker(matrix, targets, methods, min_samples, n_eff=0):
    global _WORKER_MATRIX, _WORKER_TARGETS, _WORKER_METHODS, _WORKER_MIN_SAMPLES, _WORKER_N_EFF
    _WORKER_MATRIX = matrix
    _WORKER_TARGETS = targets
    _WORKER_METHODS = methods
    _WORKER_MIN_SAMPLES = min_samples
    _WORKER_N_EFF = n_eff


def summarize(correlations: pd.DataFrame, threshold: float, fdr_threshold: float) -> pd.DataFrame:
    """保留任一方法达到阈值的 TF，并合并方法信息。"""
    if correlations.empty:
        return correlations
    df = correlations[
        (correlations["r"].abs() >= threshold) & (correlations["fdr"] <= fdr_threshold)
    ].copy()
    if df.empty:
        return df
    df["abs_r"] = df["r"].abs()
    df = df.sort_values("abs_r", ascending=False)
    agg = (
        df.groupby("tf_member_id")
        .agg(
            target_genes=("target_gene", lambda s: ";".join(sorted(set(s)))),
            method=("method", lambda s: ";".join(sorted(set(s)))),
            r=("r", "max"),
            best_abs_r=("abs_r", "max"),
            pvalue=("pvalue", "min"),
            fdr=("fdr", "min"),
            n_targets=("target_gene", "nunique"),
        )
        .reset_index()
    )
    return agg.sort_values(["fdr", "r"], ascending=[True, False])
