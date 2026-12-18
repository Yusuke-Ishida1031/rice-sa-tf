# -*- coding: utf-8 -*-
"""Convert the official DeepSpCas9 TF1 checkpoint to the ONNX file consumed
by on_target_deep.py (modules/crispr/data/deepspcas9.onnx).

权重来源（DeepGE 下载页 https://www.deepcrispr.info/download -> DeepSpCas9
"Download Model"，归档含 README/environment.yml/LICENSE/CITATION.md）：

  https://s3-ha.nrp-nautilus.io/deepge-public/DeepSpCas9/DeepSpCas9.tar.gz

许可：学术非商用（LICENSE 第 2 节）；**禁止再分发**——因此权重不出现在
本仓库，每位使用者自行从官方下载页获取归档并用本脚本转换，引用 DeepGE
与 Kim et al. 2019 (Sci Adv 5:eaax9249)。

用法（转换机需 tensorflow-cpu + torch + onnx/onnxruntime）：
  tar -xzf DeepSpCas9.tar.gz
  python modules/crispr/convert_deepspcas9_onnx.py \
      --archive <解压目录>/DeepSpCas9 \
      --out modules/crispr/data/deepspcas9.onnx

网络重建自 bin/DeepCas9.py（TF1 图，逐层对应）：
  输入 [N,1,30,4] one-hot（A/C/G/T 通道，非 ACGT 位全零）
  三条并行 VALID 卷积（k=3/5/7，通道 100/70/40）+ ReLU
    + 宽度方向 avg_pool(window 2, stride 2, SAME)
  flatten（按 [N,1,W,F] 行主序）concat -> 2790
  FC 2790->80 ReLU -> FC 80->60 ReLU -> 线性输出 1
  （dropout 仅训练期生效，推理恒等）
导出契约与 on_target_deep.py 一致：输入 float32 [N,30,4]，输出 [N,1]。

校验：先以官方 meta graph + checkpoint 还原推理得参考分（权威），再比对
torch 导出的 ONNX 在 onnxruntime 下的输出；阈值 1e-4，超出即失败退出。
"""
import argparse
import datetime
import shutil
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
DEFAULT_OUT = ROOT / "modules" / "crispr" / "data" / "deepspcas9.onnx"
SOURCE_URL = "https://s3-ha.nrp-nautilus.io/deepge-public/DeepSpCas9/DeepSpCas9.tar.gz"

# TF checkpoint 变量名 -> (角色, 期望形状)
CKPT_VARS = {
    "conv1_W": ("conv1", (1, 3, 4, 100)),
    "conv1_b": ("conv1", (100,)),
    "conv2_W": ("conv2", (1, 5, 4, 70)),
    "conv2_b": ("conv2", (70,)),
    "conv3_W": ("conv3", (1, 7, 4, 40)),
    "conv3_b": ("conv3", (40,)),
    "Fully_Connected_Layer1/W_fcl1": ("fc1", (2790, 80)),
    "Fully_Connected_Layer1/B_fcl1": ("fc1", (80,)),
    "Fully_Connected_Layer2/W_fcl2": ("fc2", (80, 60)),
    "Fully_Connected_Layer2/B_fcl2": ("fc2", (60,)),
    "Output_Layer/W_out": ("out", (60, 1)),
    "Output_Layer/B_out": ("out", (1,)),
}

# 官方 examples/example_input.txt 第 2/3 行序列中按 DeepGE 流程取的真实
# NGG 30mer（4nt 上游 + 20nt 原间隔序列 + NGG + 3nt 下游），连同随机
# one-hot 一起参与校验（固定回归向量）。
FIXED_30MERS = [
    "GAGTACTGATGGCTAGCTCTGTCTGGCAAG",
    "ACTTACCACACTCTGTCATTAAAGGGGAGC",
]


def load_tf_weights(ckpt_prefix):
    """Read the TF1 checkpoint with tf.compat.v1 (no GPU, no training)."""
    import tensorflow as tf
    tf1 = tf.compat.v1
    tf1.disable_v2_behavior()          # graph mode + ref variables: Saver 需要
    tf1.logging.set_verbosity(tf1.logging.ERROR)
    found = dict(tf1.train.list_variables(ckpt_prefix))
    out = {}
    for name, (role, shape) in CKPT_VARS.items():
        if name not in found:
            raise SystemExit(f"checkpoint missing variable {name!r}; "
                             f"have: {sorted(found)}")
        if tuple(found[name]) != shape:
            raise SystemExit(f"variable {name!r} shape {found[name]} != "
                             f"expected {shape}")
        v = tf1.Variable(np.zeros(shape, np.float32), name="load_" + name.replace("/", "_"))
        out[name] = v
    with tf1.Session() as sess:
        saver = tf1.train.Saver(var_list=out)
        saver.restore(sess, ckpt_prefix)
        out = sess.run(out)
    return out


def reference_scores_tf(archive_dir, onehots):
    """Inference with the ORIGINAL TF1 graph restored from the meta file.

    TF >= 2.20 removed tf.compat.v1.import_meta_graph, so import the
    MetaGraphDef manually (graph_def + Saver.from_proto)."""
    import tensorflow as tf
    from tensorflow.core.protobuf import meta_graph_pb2
    tf1 = tf.compat.v1
    tf1.disable_v2_behavior()
    tf1.logging.set_verbosity(tf1.logging.ERROR)
    tf1.reset_default_graph()
    mgd = meta_graph_pb2.MetaGraphDef()
    mgd.ParseFromString((Path(archive_dir) / "bin" / "DeepCas9_weight.meta")
                        .read_bytes())
    for node in mgd.graph_def.node:          # clear_devices=True equivalent
        node.ClearField("device")
    graph = tf.Graph()
    with graph.as_default():
        tf1.import_graph_def(mgd.graph_def, name="")
        saver = tf1.train.Saver.from_proto(mgd.saver_def)
    inp_t = out_t = None
    for op in graph.get_operations():
        if op.type == "Placeholder":
            try:
                shp = op.outputs[0].shape.as_list()
            except (ValueError, TypeError):
                continue
            if len(shp) == 4 and shp[0] is None and shp[-1] == 4:
                inp_t = op.outputs[0]
        if op.type == "BiasAdd" and op.name.startswith("Output_Layer"):
            out_t = op.outputs[0]
    if inp_t is None or out_t is None:
        raise SystemExit("cannot locate input placeholder / Output_Layer "
                         "BiasAdd in the meta graph")
    bool_ph = [op.outputs[0] for op in graph.get_operations()
               if op.type == "Placeholder" and op.outputs[0].dtype == tf.bool]
    with tf1.Session(graph=graph) as sess:
        saver.restore(sess, str(Path(archive_dir) / "bin" / "DeepCas9_weight"))
        feed = {inp_t: onehots[:, None, :, :].astype(np.float32)}
        feed.update({ph: False for ph in bool_ph})
        return sess.run([out_t], feed_dict=feed)[0][:, 0]


def build_torch_model(w):
    """1:1 rebuild of bin/DeepCas9.py inference graph in torch.

    TF conv2d weight [1,k,4,F] on [N,1,30,4] == Conv1d over the sequence
    axis with weight [F,4,k] on [N,4,30]; TF flatten of [N,1,W,F] equals
    torch transpose->flatten of [N,F,W]; avg_pool SAME window2/stride2 on
    even widths == AvgPool1d(2,2).
    """
    import torch
    import torch.nn as nn
    import torch.nn.functional as F

    class DeepSpCas9(nn.Module):
        def __init__(self):
            super().__init__()
            self.c1 = nn.Conv1d(4, 100, 3)
            self.c2 = nn.Conv1d(4, 70, 5)
            self.c3 = nn.Conv1d(4, 40, 7)
            self.pool = nn.AvgPool1d(2, stride=2, ceil_mode=True)
            self.fc1 = nn.Linear(2790, 80)
            self.fc2 = nn.Linear(80, 60)
            self.out = nn.Linear(60, 1)

        def forward(self, x):                      # [N,30,4]
            x = x.transpose(1, 2)                  # [N,4,30]
            feats = []
            for conv in (self.c1, self.c2, self.c3):
                y = F.relu(conv(x))                # [N,F,W']
                y = self.pool(y)                   # [N,F,W'/2]
                y = y.transpose(1, 2).reshape(y.shape[0], -1)
                feats.append(y)
            z = torch.cat(feats, dim=1)            # [N,2790]
            z = F.relu(self.fc1(z))
            z = F.relu(self.fc2(z))
            return self.out(z)                     # [N,1]

    m = DeepSpCas9()
    with torch.no_grad():
        for name, conv in (("conv1", m.c1), ("conv2", m.c2), ("conv3", m.c3)):
            tf_w = torch.from_numpy(w[f"{name}_W"])          # [1,k,4,F]
            conv.weight.copy_(tf_w.permute(3, 2, 1, 0).reshape(conv.weight.shape))
            conv.bias.copy_(torch.from_numpy(w[f"{name}_b"]))
        m.fc1.weight.copy_(torch.from_numpy(w["Fully_Connected_Layer1/W_fcl1"].T))
        m.fc1.bias.copy_(torch.from_numpy(w["Fully_Connected_Layer1/B_fcl1"]))
        m.fc2.weight.copy_(torch.from_numpy(w["Fully_Connected_Layer2/W_fcl2"].T))
        m.fc2.bias.copy_(torch.from_numpy(w["Fully_Connected_Layer2/B_fcl2"]))
        m.out.weight.copy_(torch.from_numpy(w["Output_Layer/W_out"].T))
        m.out.bias.copy_(torch.from_numpy(w["Output_Layer/B_out"]))
    m.eval()
    return m


def validation_inputs():
    rng = np.random.default_rng(20190719)          # paper month, fixed seed
    rand = rng.integers(0, 4, size=(4096, 30))
    oh = np.zeros((rand.shape[0], 30, 4), np.float32)
    oh[np.arange(30)[None, :], rand] = 1.0
    fixed = np.zeros((len(FIXED_30MERS), 30, 4), np.float32)
    IDX = {"A": 0, "C": 1, "G": 2, "T": 3}
    for i, s in enumerate(FIXED_30MERS):
        for j, ch in enumerate(s):
            fixed[i, j, IDX[ch]] = 1.0
    zero = np.zeros((1, 30, 4), np.float32)        # N-in-context edge case
    return np.concatenate([oh, fixed, zero]).astype(np.float32)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--archive", required=True,
                    help="extracted DeepSpCas9 archive directory")
    ap.add_argument("--out", default=str(DEFAULT_OUT))
    args = ap.parse_args()
    archive = Path(args.archive)
    ckpt_prefix = archive / "bin" / "DeepCas9_weight"
    if not ckpt_prefix.with_suffix(".index").exists():
        raise SystemExit(f"no TF checkpoint under {archive / 'bin'}")

    print("[convert] loading official checkpoint (tf.compat.v1)")
    w = load_tf_weights(str(ckpt_prefix))

    print("[convert] building torch graph + ONNX export")
    import torch
    model = build_torch_model(w)
    x = torch.from_numpy(validation_inputs())
    with torch.no_grad():
        torch_scores = model(x).numpy()[:, 0]

    onnx_path = Path(args.out)
    onnx_path.parent.mkdir(parents=True, exist_ok=True)
    torch.onnx.export(
        model, x[:1], str(onnx_path), input_names=["ctx30"],
        output_names=["score"], opset_version=13, do_constant_folding=True,
        dynamic_axes={"ctx30": {0: "N"}, "score": {0: "N"}},
        dynamo=False,
    )
    # provenance metadata（含许可与引用义务，便于下游追溯）
    import onnx
    m = onnx.load(str(onnx_path))
    for k, v in {
        "source": SOURCE_URL,
        "source_paper": "Kim HK et al. 2019 Sci Adv 5:eaax9249 (DeepSpCas9)",
        "converted": datetime.datetime.now().strftime("%Y-%m-%d"),
        "converter": "modules/crispr/convert_deepspcas9_onnx.py (torch rebuild of TF1 graph)",
        "input": "float32 [N,30,4] one-hot ACGT; 4nt upstream + 20nt protospacer + NGG + 3nt downstream, protospacer strand; non-ACGT positions all-zero",
        "output": "float32 [N,1] on-target activity score",
        "license": "academic non-commercial use only; no redistribution; cite DeepGE + source paper",
    }.items():
        prop = m.metadata_props.add()
        prop.key, prop.value = k, v
    onnx.save(m, str(onnx_path))

    print("[convert] validation vs ORIGINAL TF graph")
    ref = reference_scores_tf(archive, x.numpy())
    d_tf = np.abs(torch_scores - ref)
    print(f"  torch vs tf-graph: max|d|={d_tf.max():.3e} mean|d|={d_tf.mean():.3e}")

    import onnxruntime as ort
    sess = ort.InferenceSession(str(onnx_path), providers=["CPUExecutionProvider"])
    onnx_scores = sess.run(None, {sess.get_inputs()[0].name: x.numpy()})[0][:, 0]
    d_or = np.abs(onnx_scores - ref)
    print(f"  onnxruntime vs tf-graph: max|d|={d_or.max():.3e} mean|d|={d_or.mean():.3e}")
    if d_or.max() >= 1e-4:
        raise SystemExit(f"FAIL: onnx deviates from the official model "
                         f"(max|d|={d_or.max():.3e} >= 1e-4)")
    print(f"  score range: [{ref.min():.4f}, {ref.max():.4f}] "
          f"(example 30mer scores: "
          f"{np.round(ref[4096:4096 + len(FIXED_30MERS)], 3).tolist()})")
    print(f"[convert] PASS -> {onnx_path} ({onnx_path.stat().st_size:,} bytes)")


if __name__ == "__main__":
    main()
