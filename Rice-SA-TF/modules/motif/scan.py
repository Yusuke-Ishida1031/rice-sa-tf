"""在启动子集上执行 PWM 扫描并计算 p 值 / FDR。

设计要点
- 负链使用真正的反向互补序列（revcomp）+ 反向互补矩阵，与正链坐标一致。
- 每条 motif×gene 同时记录 min-p（最佳位点）与密度（每 kb 命中数）。
- 富集检验应使用密度（density）而非 min-p 作为「有无命中」判据，
  避免在 ~4000 窗口上取极值导致单条启动子假阳性率高达 4%–33%。
- 多进程：motif 级并行，序列编码通过 Pool initializer 注入 worker 全局，
  避免每个任务重复 pickle 大数组。
"""
from __future__ import annotations

import multiprocessing as mp
from typing import Optional

import numpy as np
import pandas as pd

from modules.common.seq import revcomp
from modules.motif import pwm

# worker 全局变量（由 Pool initializer 注入）
_WORKER_ENCODINGS: dict[str, tuple[np.ndarray, np.ndarray, int]] = {}
_WORKER_PARAMS: dict = {}


def _windows(onehot: np.ndarray, width: int) -> np.ndarray:
    from numpy.lib.stride_tricks import sliding_window_view

    return sliding_window_view(onehot, (width, 4))[:, 0, :, :]


def _encode_sequences(sequences: dict[str, str]) -> dict[str, tuple[np.ndarray, np.ndarray, int]]:
    """把启动子编码成双链 one-hot。

    在 worker 内部执行：进程间只传原始字符串（约 20 MB），
    不再把编码后的数组（约 640 MB）pickle 给每个 worker。
    """
    return {
        gene_id: (
            pwm._onehot(seq.upper()),
            pwm._onehot(revcomp(seq.upper())),
            len(seq),
        )
        for gene_id, seq in sequences.items()
    }


def _init_worker(sequences, params):
    """Pool initializer：worker 侧自行编码序列，注入为只读全局。"""
    global _WORKER_ENCODINGS, _WORKER_PARAMS
    _WORKER_ENCODINGS = _encode_sequences(sequences)
    _WORKER_PARAMS = params


def _score_motif(motif: pwm.Motif, keep_scores: bool = True) -> dict[str, dict]:
    """计算 motif 在每条启动子双链上的得分与 p 值。"""
    background = _WORKER_PARAMS["background"]
    both_strands = _WORKER_PARAMS["both_strands"]

    scores = pwm.score_matrix(motif, background)
    dist, offset = pwm.score_distribution(scores, background)
    tail = pwm.pvalue_lookup(dist, offset)
    width = motif.width

    cache: dict[str, dict] = {}
    for gene_id, (onehot, onehot_rc, length) in _WORKER_ENCODINGS.items():
        if length < width:
            continue
        plus_scores = np.einsum("ijk,jk->i", _windows(onehot, width),
                                scores.astype(np.float32))
        plus_p = pwm.lookup_pvalues(plus_scores, tail, offset)
        if both_strands:
            # 负链：用原始 motif 扫反向互补序列（revcomp），坐标经 _locate 镜像回正链
            minus_scores = np.einsum("ijk,jk->i", _windows(onehot_rc, width),
                                     scores.astype(np.float32))
            minus_p = pwm.lookup_pvalues(minus_scores, tail, offset)
            all_scores = np.concatenate([plus_scores, minus_scores])
            all_p = np.concatenate([plus_p, minus_p])
        else:
            all_scores = plus_scores
            all_p = plus_p
        entry = {"length": length, "n_plus": plus_scores.size, "p": all_p}
        if keep_scores:
            entry["scores"] = all_scores
        cache[gene_id] = entry
    return cache


def _scan_one_motif(motif: pwm.Motif) -> tuple[list[dict], list[dict]]:
    """worker：扫描单个 motif，返回 (hit_rows, best_rows)。"""
    pvalue_threshold = _WORKER_PARAMS["pvalue_threshold"]
    fdr_threshold = _WORKER_PARAMS["fdr_threshold"]
    hit_pvalue = _WORKER_PARAMS["hit_pvalue"]
    width = motif.width

    cache = _score_motif(motif)

    hit_rows: list[dict] = []
    best_rows: list[dict] = []
    if not cache:
        return hit_rows, best_rows

    combined = np.concatenate([cache[g]["p"] for g in cache])
    combined_q = pwm.bh_fdr(combined)

    cursor = 0
    for gene_id, info in cache.items():
        size = info["p"].size
        q = combined_q[cursor:cursor + size]
        cursor += size
        length = info["length"]
        all_p = info["p"]
        all_scores = info["scores"]
        n_plus = info["n_plus"]

        best_idx = int(np.argmin(all_p))
        start_plus, end_plus, strand = _locate(best_idx, n_plus, width, length)
        n_hits = int((all_p <= pvalue_threshold).sum())
        density = n_hits / max(length, 1) * 1000.0
        best_rows.append(
            {
                "motif_id": motif.motif_id,
                "motif_name": motif.name,
                "gene_id": gene_id,
                "best_pvalue": float(all_p[best_idx]),
                "best_qvalue": float(q[best_idx]),
                "best_score": float(all_scores[best_idx]),
                "best_strand": strand,
                "best_start_in_promoter": int(start_plus),
                "best_distance_to_tss": -(length - end_plus) - 1,
                "n_positions_tested": int(all_p.size),
                "n_hits_p": n_hits,
                "density_per_kb": round(float(density), 4),
            }
        )

        if hit_pvalue is None:
            continue
        for idx in np.nonzero(all_p <= hit_pvalue)[0]:
            s_plus, e_plus, s_strand = _locate(int(idx), n_plus, width, length)
            hit_rows.append(
                {
                    "motif_id": motif.motif_id,
                    "motif_name": motif.name,
                    "gene_id": gene_id,
                    "strand": s_strand,
                    "start_in_promoter": int(s_plus),
                    "end_in_promoter": int(e_plus),
                    "distance_to_tss": -(length - e_plus) - 1,
                    "score": float(all_scores[idx]),
                    "pvalue": float(all_p[idx]),
                    "qvalue": float(q[idx]),
                }
            )
    return hit_rows, best_rows


def scan(promoters: dict[str, str], motifs: list[pwm.Motif], background: np.ndarray,
         pvalue_threshold: float, fdr_threshold: float, both_strands: bool = True,
         hit_pvalue: float = 1e-3, logger=None,
         n_workers: Optional[int] = None) -> tuple[pd.DataFrame, pd.DataFrame]:
    """返回 (命中明细, 每个 motif×gene 的最佳命中)。

    FDR 按 motif 内部（该 motif 在所有启动子、双链上的全部窗口）做 BH 校正，
    与 FIMO 的"每个 motif 单独报告 q 值"语义一致。

    n_workers: 进程数；None 表示自动（min(cpu_count, len(motifs))），
               1 表示单进程不启 pool（避免 spawn 开销，适合小数目 motif）。
    """
    encodings = _encode_sequences(promoters)

    if not motifs:
        return pd.DataFrame(), pd.DataFrame()

    if n_workers is None:
        n_workers = min(mp.cpu_count(), len(motifs))

    hit_rows: list[dict] = []
    best_rows: list[dict] = []

    if n_workers <= 1 or len(motifs) == 1:
        # 单进程路径：直接调用 worker 逻辑，省去进程间通信
        global _WORKER_ENCODINGS, _WORKER_PARAMS
        _WORKER_ENCODINGS = encodings
        _WORKER_PARAMS = {
            "background": background,
            "pvalue_threshold": pvalue_threshold,
            "fdr_threshold": fdr_threshold,
            "both_strands": both_strands,
            "hit_pvalue": hit_pvalue,
        }
        for index, motif in enumerate(motifs, start=1):
            h, b = _scan_one_motif(motif)
            hit_rows.extend(h)
            best_rows.extend(b)
            if logger and index % 100 == 0:
                logger.info("  PWM 扫描进度 %d/%d", index, len(motifs))
    else:
        # 多进程路径：motif 级并行；只传原始序列，编码在各 worker 内部完成
        params = {
            "background": background,
            "pvalue_threshold": pvalue_threshold,
            "fdr_threshold": fdr_threshold,
            "both_strands": both_strands,
            "hit_pvalue": hit_pvalue,
        }
        ctx = mp.get_context("spawn")
        chunks = max(1, len(motifs) // (n_workers * 8))
        with ctx.Pool(processes=n_workers, initializer=_init_worker,
                      initargs=(promoters, params)) as pool:
            # imap（保序）而非 imap_unordered：并行完成顺序不稳定会让输出
            # 表的行序在两次相同运行间变化，破坏字节级可复现性。
            for index, (h, b) in enumerate(
                pool.imap(_scan_one_motif, motifs, chunksize=chunks),
                start=1,
            ):
                hit_rows.extend(h)
                best_rows.extend(b)
                if logger and index % 100 == 0:
                    logger.info("  PWM 扫描进度 %d/%d", index, len(motifs))

    hits = pd.DataFrame(hit_rows)
    best = pd.DataFrame(best_rows)
    if hits.empty:
        return hits, best

    hits["pass_threshold"] = (hits["pvalue"] <= pvalue_threshold) & (hits["qvalue"] <= fdr_threshold)
    return hits, best


def _scan_one_motif_density(motif: pwm.Motif) -> tuple[str, np.ndarray]:
    """worker：只计算命中密度（背景富集检验所需）。

    与 scan() 中 density_per_kb 的定义完全一致（p <= pvalue_threshold 的位点数 / kb），
    跳过 FDR 校正与命中明细，避免为未使用的列做千万级排序和行对象构造。
    """
    pvalue_threshold = _WORKER_PARAMS["pvalue_threshold"]
    cache = _score_motif(motif, keep_scores=False)

    density = np.full(len(_WORKER_ENCODINGS), np.nan)
    for index, gene_id in enumerate(_WORKER_ENCODINGS):
        info = cache.get(gene_id)
        if info is None:
            continue
        n_hits = int((info["p"] <= pvalue_threshold).sum())
        density[index] = round(n_hits / max(info["length"], 1) * 1000.0, 4)
    return motif.motif_id, density


def densities(promoters: dict[str, str], motifs: list[pwm.Motif], background: np.ndarray,
              pvalue_threshold: float, both_strands: bool = True,
              n_workers: Optional[int] = None) -> dict[str, np.ndarray]:
    """返回 {motif_id: 每条启动子的命中密度}，供背景富集置换检验使用。

    数值与 scan() 的 density_per_kb 列逐值一致，只是不计算 q 值与命中明细。
    输出向量按 promoters 顺序对齐；该 motif 无法扫描的启动子（长度不足）为 NaN。
    """
    if not motifs:
        return {}

    if n_workers is None:
        n_workers = min(mp.cpu_count(), len(motifs))

    params = {
        "background": background,
        "pvalue_threshold": pvalue_threshold,
        "both_strands": both_strands,
    }
    out: dict[str, np.ndarray] = {}

    if n_workers <= 1 or len(motifs) == 1:
        global _WORKER_ENCODINGS, _WORKER_PARAMS
        _WORKER_ENCODINGS = _encode_sequences(promoters)
        _WORKER_PARAMS = params
        for motif in motifs:
            motif_id, values = _scan_one_motif_density(motif)
            out[motif_id] = values
        return out

    ctx = mp.get_context("spawn")
    chunks = max(1, len(motifs) // (n_workers * 8))
    with ctx.Pool(processes=n_workers, initializer=_init_worker,
                  initargs=(promoters, params)) as pool:
        # imap（保序）：字典插入顺序须稳定，否则富集检验输出行序不可复现
        for motif_id, values in pool.imap(
            _scan_one_motif_density, motifs, chunksize=chunks
        ):
            out[motif_id] = values
    return out


def _locate(index: int, n_plus: int, width: int, length: int) -> tuple[int, int, str]:
    if index < n_plus:
        pos = index
        return pos + 1, pos + width, "+"
    pos = index - n_plus
    return length - (pos + width) + 1, length - pos, "-"
