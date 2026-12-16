"""PWM 扫描引擎：读取 MEME 格式矩阵，背景模型校正，精确 p 值与 FDR。

设计说明
- 背景默认由目标启动子集估计（植物启动子 AT-rich，均匀背景会产生大量假阳性）。
- p 值通过背景下的得分分布精确计算（动态规划），不依赖 FIMO。
- 若安装 MEME Suite，可通过 backend: fimo 调用官方实现做交叉验证。
"""
from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import numpy as np

from modules.common.seq import revcomp

BASES = "ACGT"
BASE_INDEX = {b: i for i, b in enumerate(BASES)}
RESOLUTION = 100  # 每 bit 的分档数


@dataclass
class Motif:
    motif_id: str
    name: str
    matrix: np.ndarray  # shape (w, 4)

    @property
    def width(self) -> int:
        return int(self.matrix.shape[0])


def parse_meme(path: str | Path) -> list[Motif]:
    motifs: list[Motif] = []
    motif_id = name = None
    rows: list[list[float]] = []
    in_matrix = False

    with open(path, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith("MOTIF"):
                if motif_id and rows:
                    motifs.append(Motif(motif_id, name, np.array(rows, dtype=float)))
                parts = line.split()
                motif_id = parts[1]
                name = parts[2] if len(parts) > 2 else parts[1]
                rows = []
                in_matrix = False
            elif line.startswith("letter-probability matrix"):
                in_matrix = True
            elif in_matrix and line.strip():
                values = line.split()
                if len(values) >= 4:
                    try:
                        rows.append([float(values[0]), float(values[1]), float(values[2]), float(values[3])])
                    except ValueError:
                        in_matrix = False
    if motif_id and rows:
        motifs.append(Motif(motif_id, name, np.array(rows, dtype=float)))
    return motifs


def sequence_background(sequences: list[str], pseudocount: float = 1.0) -> np.ndarray:
    counts = np.array([1.0, 1.0, 1.0, 1.0]) * pseudocount
    for seq in sequences:
        for base in seq.upper():
            idx = BASE_INDEX.get(base)
            if idx is not None:
                counts[idx] += 1
    return counts / counts.sum()


def uniform_background() -> np.ndarray:
    return np.array([0.25, 0.25, 0.25, 0.25])


def score_matrix(motif: Motif, background: np.ndarray, pseudocount: float = 0.01) -> np.ndarray:
    probs = np.clip(motif.matrix, pseudocount, None)
    probs = probs / probs.sum(axis=1, keepdims=True)
    return np.log2(probs / background[None, :])


def score_distribution(scores: np.ndarray, background: np.ndarray) -> tuple[np.ndarray, int]:
    """返回 (null 得分分布, 偏移)，索引 i 对应得分 (i - offset) / RESOLUTION。"""
    width = scores.shape[0]
    per_col_min = scores.min(axis=1)
    per_col_max = scores.max(axis=1)
    min_total = float(per_col_min.sum())
    max_total = float(per_col_max.sum())
    offset = int(np.ceil(-min_total * RESOLUTION)) + 4
    bins = int(np.ceil((max_total - min_total) * RESOLUTION)) + 16

    current = np.zeros(bins)
    current[offset] = 1.0
    for col in range(width):
        nxt = np.zeros(bins)
        cur_idx = np.nonzero(current)[0]
        cur_val = current[cur_idx]
        for base in range(4):
            shift = int(np.floor(scores[col, base] * RESOLUTION))
            target = cur_idx + shift
            valid = (target >= 0) & (target < bins)
            nxt[target[valid]] += cur_val[valid] * background[base]
        current = nxt
    return current, offset


def pvalue_lookup(dist: np.ndarray, offset: int) -> np.ndarray:
    """返回“得分 >= s”的尾概率查询数组（按分档索引）。

    取整会让可达最高分落在最后一个非零分箱之下，因此高于该分箱的取值
    统一返回最高分箱的尾概率，避免把可达的最优匹配误判为 0。
    """
    tail = np.cumsum(dist[::-1])[::-1]
    nonzero = np.nonzero(dist)[0]
    top = int(nonzero.max()) if nonzero.size else len(dist) - 1
    tail = tail.copy()
    tail[top + 1:] = tail[top]
    return np.clip(tail, 1e-300, 1.0)


def lookup_pvalues(scores: np.ndarray, tail: np.ndarray, offset: int) -> np.ndarray:
    """得分 -> 尾概率；tail 索引 i 对应得分 (i - offset)/RESOLUTION。"""
    idx = np.floor(np.asarray(scores, dtype=float) * RESOLUTION).astype(int) + offset
    idx = np.clip(idx, 0, len(tail) - 1)
    return tail[idx]


def _onehot(seq: str) -> np.ndarray:
    seq = seq.upper()
    arr = np.zeros((len(seq), 4), dtype=np.float32)
    for i, base in enumerate(seq):
        idx = BASE_INDEX.get(base)
        if idx is None:
            arr[i, :] = 0.25
        else:
            arr[i, idx] = 1.0
    return arr


def scan_sequence(seq: str, scores: np.ndarray, both_strands: bool = True) -> np.ndarray:
    """返回每个窗口的得分矩阵 (窗口数 × 2)，第 1 列为正链，第 2 列为负链得分。"""
    from numpy.lib.stride_tricks import sliding_window_view

    width = scores.shape[0]
    if len(seq) < width:
        return np.zeros((0, 2), dtype=np.float32)

    onehot = _onehot(seq)
    windows = sliding_window_view(onehot, (width, 4))[:, 0, :, :]
    plus = np.einsum("ijk,jk->i", windows, scores.astype(np.float32))

    # 负链：用原始 scores 扫反向互补序列（revcomp），坐标镜像回正链
    onehot_rc = _onehot(revcomp(seq))
    windows_rc = sliding_window_view(onehot_rc, (width, 4))[:, 0, :, :]
    minus = np.einsum("ijk,jk->i", windows_rc, scores.astype(np.float32))
    return np.column_stack([plus, minus]) if both_strands else plus[:, None]


def bh_fdr(pvalues: np.ndarray, n_tests: int | None = None) -> np.ndarray:
    p = np.asarray(pvalues, dtype=float)
    if p.size == 0:
        return p
    m = n_tests if n_tests is not None else p.size
    order = np.argsort(p)
    ranked = p[order]
    q = ranked * m / np.arange(1, p.size + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty_like(q)
    out[order] = np.clip(q, 0, 1)
    return out
