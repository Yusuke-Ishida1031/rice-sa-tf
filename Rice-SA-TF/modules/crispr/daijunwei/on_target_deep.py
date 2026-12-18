# -*- coding: utf-8 -*-
"""DeepSpCas9 (Kim HK et al. 2019, Sci Adv 5:eaax9249) scoring interface.

权重获取（2026-12-17 已解除阻塞）：官方模型归档可从 DeepGE 下载页
https://www.deepcrispr.info/download -> DeepSpCas9 "Download Model" 获取
（https://s3-ha.nrp-nautilus.io/deepge-public/DeepSpCas9/DeepSpCas9.tar.gz，
含 TF1 checkpoint、README、environment.yml、LICENSE）。许可为学术非商用、
禁止再分发，因此权重不进本仓库：每人自行下载归档后用
convert_deepspcas9_onnx.py 重建为 modules/crispr/data/deepspcas9.onnx
（重建结果与官方 TF1 图逐点核对，最大偏差 1.1e-05）。使用须引用 DeepGE
与 Kim et al. 2019（见归档内 CITATION.md）。

启用路径：`design_targets.py --ot-key deepspcas9` 或
`design_iterations.py --iter 2`（本模块自动加载，CPU 推理，无需 GPU）。
输入 float32 [N,30,4]，ACGT one-hot 30mer 上下文 = 4nt 上游 + 20nt
protospacer + 3nt PAM + 3nt 下游；输出 [N,1] 活性分，量表 0-100（官方
工具输出保留 3 位小数），非 ACGT 位 one-hot 全零。
"""
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
MODEL_PATH = Path(__file__).resolve().parent / "data" / "deepspcas9.onnx"

_INPUT_LEN = 30
_IDX = {"A": 0, "C": 1, "G": 2, "T": 3}
_session = None


def deepspcas9_available() -> bool:
    return MODEL_PATH.exists()


def _get_session():
    global _session
    if _session is None:
        import onnxruntime as ort
        _session = ort.InferenceSession(
            str(MODEL_PATH), providers=["CPUExecutionProvider"])
    return _session


def _onehot(ctx30):
    arr = np.zeros((1, _INPUT_LEN, 4), dtype=np.float32)
    for i, ch in enumerate(ctx30):
        arr[0, i, _IDX[ch]] = 1.0
    return arr


def deepspcas9_score(ctx30):
    """DeepSpCas9 activity score of one 30mer context, or None on bad input."""
    if len(ctx30) != _INPUT_LEN:
        return None
    if set(ctx30.upper()) - set("ACGT"):
        return None
    sess = _get_session()
    inp = {sess.get_inputs()[0].name: _onehot(ctx30.upper())}
    out = sess.run(None, inp)[0]
    return float(out.reshape(-1)[0])
