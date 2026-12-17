# -*- coding: utf-8 -*-
"""CRISPR-Bulge (OrensteinLab) ONNX ensemble scorer for bulge off-targets.

权重：OrensteinLab/CRISPR-Bulge（MIT License），5 折 classification c_2
（GRU-Embd）ONNX，由 convert_crisprbulge_onnx.py 从官方 h5 转出并校验。
论文：Sheridan RM et al., bioRxiv 2023.11.01.565099。

输入契约（与作者 evaluations/position_effect.ipynb 及
OT_deep_score_src 的 build_sequence_features(bulges=True, aligned=True,
padding=GAP, ONE_HOT) 管线逐位一致）：

- 对齐串对 (Align.sgRNA, Align.off-target)，等长、5'->3'、guide 取向；
- 基准 23 字符 = 20nt protospacer + 3nt PAM（guide 侧 PAM 区固定 "NGG"，
  off-target 侧为真实基因组 PAM）；
- DNA bulge（基因组多一碱基）= guide 侧插 "-"（两侧 24 字符）；
- RNA bulge（guide 多一碱基）= off-target 侧对应槽位替换为 "-"（两侧
  23 字符），再左侧 rjust(24, "-") 补齐（Padding_type.GAP 语义）；
- token = 5*g + t，g/t 为两侧字符在字母表 ACGT- 中的序号（"-"=4）；
  guide 侧 "N"（PAM 首位）取对角 token（5*c+c，c=对侧字符序号），与
  create_nucleotides_to_position_mapping 的 N 映射一致；
- Embedding 模型输入 = one-hot argmax 后的 token 序列（作者 notebook
  同款），int32 [N,24]。

输出：5 折 sigmoid 切割概率的均值（bulge_prob）。分数语义为「切割
概率」，与 CFD 不同口径，勿直接数值比较。
"""
from pathlib import Path

import numpy as np

DATA_DIR = Path(__file__).resolve().parent / "data" / "crispr_bulge"
SEQ_LEN = 24
ALPHABET = "ACGT-"
CHAR_IDX = {c: i for i, c in enumerate(ALPHABET)}
MAX_TOKEN = len(ALPHABET) ** 2          # 25；("A","A")..("-","-")

_ENSEMBLE = None


def tokenize_pair(g_str, t_str):
    """Aligned (guide, off-target) strings -> int32 token row [24].

    两侧 rjust(24, "-") 后逐位编码；guide 侧 "N" 取对角 token。
    """
    g_str = g_str.rjust(SEQ_LEN, "-")
    t_str = t_str.rjust(SEQ_LEN, "-")
    if len(g_str) != SEQ_LEN or len(t_str) != SEQ_LEN:
        raise ValueError(f"aligned strings must be <= {SEQ_LEN} chars")
    toks = np.empty(SEQ_LEN, dtype=np.int32)
    for j, (gc, tc) in enumerate(zip(g_str, t_str)):
        if gc == "N":
            c = 4 if tc == "-" else CHAR_IDX[tc]
            toks[j] = 5 * c + c
            continue
        a = 4 if gc == "-" else CHAR_IDX[gc]
        b = 4 if tc == "-" else CHAR_IDX[tc]
        toks[j] = 5 * a + b
    return toks


def aligned_strings(guide, off_proto, pam3, bulge_type, b):
    """Build the aligned (guide, off-target) strings for one bulge hit.

    guide:     20nt protospacer (ACGT)
    off_proto: guide-orientation aligned off-target window,
               21 chars for DNA bulges (positions -1..19 of the normal
               frame; the extra base sits at slot b) or 20 slots for
               RNA bulges with "-" replacing the slot paired to the
               bulged guide base (see bulge_scan for the frame math)
    pam3:      off-target 3nt PAM (guide orientation, e.g. "TGG")
    bulge_type: "DNA" (extra genomic base) or "RNA" (extra guide base)
    b:         bulge slot, 0..19 (guide coordinate of the gap / extra base)

    返回的字符串对可直接喂 tokenize_pair。
    """
    if bulge_type == "DNA":
        if len(off_proto) != 21:
            raise ValueError("DNA bulge needs a 21-char off-target window")
        g_str = guide[:b] + "-" + guide[b:] + "NGG"      # 24
        t_str = off_proto + pam3                          # 24
    elif bulge_type == "RNA":
        if len(off_proto) != 20:
            raise ValueError("RNA bulge needs a 20-slot off-target window")
        g_str = guide + "NGG"                             # 23 -> padded
        t_str = off_proto + pam3                          # 23 -> padded
    else:
        raise ValueError(f"unknown bulge_type {bulge_type!r}")
    return g_str, t_str


def load_ensemble(weights_dir=None):
    """Load the 5 fold ONNX sessions once (cached)."""
    global _ENSEMBLE
    if _ENSEMBLE is None:
        import onnxruntime as ort
        wdir = Path(weights_dir) if weights_dir else DATA_DIR
        paths = sorted(wdir.glob("crisprbulge_c2_class_fold*.onnx"))
        if len(paths) != 5:
            raise FileNotFoundError(
                f"expected 5 CRISPR-Bulge fold ONNX files under {wdir}, "
                f"found {len(paths)}; run convert_crisprbulge_onnx.py first")
        _ENSEMBLE = [
            ort.InferenceSession(str(p), providers=["CPUExecutionProvider"])
            for p in paths]
    return _ENSEMBLE


def ensemble_probs_folds(tokens):
    """Per-fold classification probabilities, shape [5, N].

    tokens: int32 array [N,24].  Used by the safety gate for model-level
    review (fold agreement / spread), not just the ensemble mean.
    """
    sessions = load_ensemble()
    tokens = np.ascontiguousarray(tokens, dtype=np.int32)
    preds = [s.run(None, {s.get_inputs()[0].name: tokens})[0].ravel()
             for s in sessions]
    return np.stack(preds, axis=0).astype(np.float32)


def ensemble_probs(tokens):
    """Mean classification probability over the 5 folds.

    tokens: int32 array [N,24] -> float32 [N].
    """
    return ensemble_probs_folds(tokens).mean(axis=0).astype(np.float32)
