# -*- coding: utf-8 -*-
"""DeepSpCas9 (Kim HK et al. 2019, Sci Adv 5:eaax9249) scoring interface.

权重获取现状（2026-12-17 记录，阻塞原因与启用路径）：

1. 原始 DeepSpCas9 权重未以文件形式公开发布——官方仅提供网页工具
   http://deepcrispr.info/DeepSpCas9（NiceGUI WebSocket 交互式应用，无批量
   API；自动化不可靠且不可复现）。GitHub 全网检索确认无官方 checkpoint，
   无第三方转换版本。
2. DeepSpCas9variants 仓库（NahyeKim/DeepSpCas9variants）含 TF1 checkpoint
   （58MB/个，9 个），但 ①README 为空、目录->变体映射未文档化；②模型第二
   输入 "Feature" 的语义无法从公开渠道验证（论文正文付费墙）；③需 TF1 兼容
   层。三项合计不满足科学使用标准，未采用。

启用路径：把官方/自转换的权重导出为 ONNX（输入 float32 [N,30,4]，ACGT
one-hot 30mer 上下文 = 4nt 上游 + 20nt protospacer + 3nt PAM + 3nt 下游；
输出 [N,1] 活性分），放到 modules/crispr/data/deepspcas9.onnx，然后
`design_targets.py --ot-key deepspcas9` 即可直接工作（本模块自动加载，
CPU 推理，无需 GPU）。
"""
from pathlib import Path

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
    import numpy as np
    if len(ctx30) != _INPUT_LEN:
        return None
    if set(ctx30.upper()) - set("ACGT"):
        return None
    sess = _get_session()
    inp = {sess.get_inputs()[0].name: _onehot(ctx30.upper())}
    return float(sess.run(None, inp)[0][0])
