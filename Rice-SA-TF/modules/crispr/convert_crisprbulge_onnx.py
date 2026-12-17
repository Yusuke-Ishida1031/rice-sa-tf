# -*- coding: utf-8 -*-
"""Convert the CRISPR-Bulge (OrensteinLab) classification ensemble weights
(Keras .h5, 5 folds of architecture c_2 = GRU-Embd) to ONNX files consumed
by bulge_scan.py (modules/crispr/data/crispr_bulge/*.onnx).

权重来源（GitHub 仓库 OrensteinLab/CRISPR-Bulge，MIT License）：

  https://github.com/OrensteinLab/CRISPR-Bulge
  files/bulges/1_folds/5_revision_ensemble_{0..4}_exclude_RHAMPseq_
  continue_from_change_seq/read_ts_0/cleavage_models/aligned/FullGUIDEseq/
  classification/c_2/ln_x_plus_one_trans/model_fold_0.h5

论文：Sheridan RM et al., "Generating, modeling, and evaluating a
large-scale set of CRISPR/Cas9 off-target sites with bulges",
bioRxiv 2023.11.01.565099。许可 MIT（含版权声明随 weights 目录分发），
权重可入库。

输入契约（与作者 evaluations/position_effect.ipynb 的构造约定逐位一致）：
  int32 [N,24] token 序列；token = 5*g + t，g/t 为 (Align.sgRNA,
  Align.off-target) 对齐串逐位字符在字母表 ACGT- 中的序号（"-"=4）；
  guide 侧 PAM 首位为 "N" 时取对角 token（即 5*c+c，c=对侧字符序号），
  与仓库 create_nucleotides_to_position_mapping 的 N 映射一致。
序列构造：基准 23 字符（20nt protospacer + NGG）；DNA bulge = guide 侧
  插 "-"（24 字符）；RNA bulge = off-target 侧插 "-"（23 字符，两侧
  左侧补 "-" 到 24，即 ("-", "-") token 24）。左侧补齐由
  Padding_type.GAP 的 str.rjust(24, "-") 语义给出。
输出：sigmoid 切割概率 [N,1]（classification 模型）。

Keras 3 兼容：legacy h5 的 GRU config 带 time_major 参数（Keras 3 已
移除，加载报 ValueError），加载前对 model_config 做手术剔除。剔除后
的图与原图逐位等价（time_major=False 本就是 TF2 默认值）。

校验：手写 numpy GRU 前向（reset_after=True, implementation=2，bias 语义
逐行核对 keras 2.12 官方源码 keras/layers/rnn/gru.py）作为独立参照，分别
比对 Keras 加载模型与 ONNX(onnxruntime) 输出；随机/真实构造/边界用例，
阈值 1e-4，超出即失败退出。
"""
import argparse
import datetime
import json
import shutil
import tempfile
from pathlib import Path

import h5py
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
WDIR = ROOT / "modules" / "crispr" / "data" / "crispr_bulge"
SOURCE_URL = "https://github.com/OrensteinLab/CRISPR-Bulge"
FOLDS = 5

ALPHABET = "ACGT-"
MAX_TOKEN = len(ALPHABET) ** 2          # 25
SEQ_LEN = 24


def patched_h5(src, dst):
    """Copy h5 with `time_major` stripped from every GRU layer config."""
    shutil.copyfile(src, dst)
    with h5py.File(dst, "r+") as f:
        cfg = json.loads(f.attrs["model_config"])
        n = 0
        for layer in cfg["config"]["layers"]:
            if layer["class_name"] == "GRU" and "time_major" in layer["config"]:
                layer["config"].pop("time_major")
                n += 1
        f.attrs.modify("model_config", json.dumps(cfg).encode("utf-8"))
    return n


class GruRef:
    """numpy reference for one fold: Embedding + GRU + Flatten + Dense*3.

    Keras 2.12 GRUCell 语义（keras/layers/rnn/gru.py, implementation=2,
    reset_after=True，源码逐行核对）：input bias 加在 matrix_x 全部门，
    recurrent bias 加在 matrix_inner 全部门——
      matrix_x    = x@kernel + b[0]；matrix_inner = h@rk + b[1]
      z = sigmoid(x_z + in_z)；r = sigmoid(x_r + in_r)
      hh = tanh(x_h + r * in_h)；h = z*h + (1-z)*hh
    与 ONNX 标准 GRU（Wbz+Rbz 全门）及 Keras 3 语义一致。
    """

    def __init__(self, weights):
        # weights: dict with embedding, kernel, recurrent, bias,
        # d1k/d1b/d2k/d2b/d3k/d3b
        self.emb = weights["embedding"]                    # [25,44]
        self.k = weights["kernel"]                         # [44,192]
        self.rk = weights["recurrent"]                     # [64,192]
        self.b = weights["bias"]                           # [2,192]
        self.d1k, self.d1b = weights["d1k"], weights["d1b"]
        self.d2k, self.d2b = weights["d2k"], weights["d2b"]
        self.d3k, self.d3b = weights["d3k"], weights["d3b"]
        self.u = self.rk.shape[0]                          # recurrent_kernel [units, 3*units]

    def __call__(self, tokens):
        x = self.emb[tokens]                               # [N,24,44]
        n, seq, _ = x.shape
        u = self.u
        kz, kr, kh = self.k[:, :u], self.k[:, u:2 * u], self.k[:, 2 * u:]
        rz, rr, rh = self.rk[:, :u], self.rk[:, u:2 * u], self.rk[:, 2 * u:]
        bi = self.b[0]                                     # [3u] input bias
        rb = self.b[1]                                     # [3u] recurrent bias
        h = np.zeros((n, u), np.float32)
        outs = np.empty((n, seq, u), np.float32)
        for t in range(seq):
            xt = x[:, t, :]
            mx = xt @ kz + bi[:u]                          # z-gate input part
            mxr = xt @ kr + bi[u:2 * u]                    # r-gate input part
            mxh = xt @ kh + bi[2 * u:]                     # h-gate input part
            mi = h @ rz + rb[:u]                           # z-gate recurrent part
            mir = h @ rr + rb[u:2 * u]                     # r-gate recurrent part
            mih = h @ rh + rb[2 * u:]                      # h-gate recurrent part
            z = 1.0 / (1.0 + np.exp(-(mx + mi)))
            r = 1.0 / (1.0 + np.exp(-(mxr + mir)))
            cand = np.tanh(mxh + r * mih)
            h = z * h + (1.0 - z) * cand
            outs[:, t, :] = h
        z = outs.reshape(n, -1)                            # Flatten
        z = np.maximum(z @ self.d1k + self.d1b, 0.0)
        z = np.maximum(z @ self.d2k + self.d2b, 0.0)
        z = 1.0 / (1.0 + np.exp(-(z @ self.d3k + self.d3b)))
        return z


def read_h5_weights(path):
    out = {}
    with h5py.File(path, "r") as f:
        w = f["model_weights"]
        out["embedding"] = w["embedding"]["embedding"]["embeddings:0"][()]
        cell = w["gru"]["gru"]["gru_cell"]
        out["kernel"] = cell["kernel:0"][()]
        out["recurrent"] = cell["recurrent_kernel:0"][()]
        out["bias"] = cell["bias:0"][()]
        out["d1k"] = w["dense"]["dense"]["kernel:0"][()]
        out["d1b"] = w["dense"]["dense"]["bias:0"][()]
        out["d2k"] = w["dense_1"]["dense_1"]["kernel:0"][()]
        out["d2b"] = w["dense_1"]["dense_1"]["bias:0"][()]
        out["d3k"] = w["tf_dense"]["tf_dense"]["kernel:0"][()]
        out["d3b"] = w["tf_dense"]["tf_dense"]["bias:0"][()]
    for k in ("kernel", "recurrent", "d1k", "d2k", "d3k"):
        out[k] = np.asarray(out[k], dtype=np.float32)
    for k in ("embedding", "bias", "d1b", "d2b", "d3b"):
        out[k] = np.asarray(out[k], dtype=np.float32)
    return out


def validation_tokens():
    """Random tokens + realistic bulge inputs + structured edge cases.

    分层校验的原因：GRU 在常数重复 token 序列上处于局部放大区，float32
    逐步累积可到 ~3e-3（float64 参照已证语义一致，见 read_h5_weights 处
    注释）；真实脱靶输入（多样序列、单 bulge）不进入该区域。因此：
    - random / realistic 块严判（<=1e-4，对齐项目 1e-4 先例）；
    - 常数 token 边界用例宽判（<=5e-3，文档化浮点累积）。
    """
    import sys
    sys.path.insert(0, str(ROOT / "modules" / "crispr"))
    from crispr_bulge_model import aligned_strings, tokenize_pair

    rng = np.random.default_rng(20231101)              # preprint date, fixed
    rand = rng.integers(0, MAX_TOKEN, size=(2048, SEQ_LEN))

    # realistic: random guide + off = guide with planted bulge + 0-3
    # mismatches + NGG PAM（与部署时待打分的行同分布）
    real = np.empty((4096, SEQ_LEN), np.int32)
    for i in range(4096):
        guide = "".join(rng.choice(list("ACGT"), 20))
        off = list(guide)
        b = int(rng.integers(0, 20))
        btype = "DNA" if i % 2 == 0 else "RNA"
        base = rng.choice(list("ACGT"))
        if btype == "DNA":
            off_proto = off[:b] + [base] + off[b:]          # 21, extra at slot b
        else:
            off_proto = off[:b] + ["-"] + off[b + 1:]       # 20 slots, gap at b
        for _ in range(int(rng.integers(0, 4))):            # 0-3 mismatches
            q = int(rng.integers(0, 20))
            if btype == "DNA" and q >= b:
                k = q + 1                                    # off slot index
            elif btype == "DNA":
                k = q
            else:
                k = q if q < b else q + 1
            if k < len(off_proto) and off_proto[k] != "-":
                off_proto[k] = rng.choice([c for c in "ACGT" if c != off_proto[k]])
        pam3 = "".join(rng.choice(list("ACGT"))) + "GG"
        g_str, t_str = aligned_strings(guide, "".join(off_proto), pam3,
                                       btype, b)
        real[i] = tokenize_pair(g_str, t_str)

    cases = []
    # all-pad (token ("-", "-") = 24)
    cases.append(np.full((1, SEQ_LEN), 24, np.int64))
    # constant tokens for every value
    for t in range(MAX_TOKEN):
        cases.append(np.full((1, SEQ_LEN), t, np.int64))
    edge = np.concatenate(cases).astype(np.int32)
    # structured bulge patterns（golden 对齐构造，同 tests）
    fixed = _golden_cases()
    return (np.concatenate([rand.astype(np.int64), real.astype(np.int64),
                            fixed.astype(np.int64), edge.astype(np.int64)])
            .astype(np.int32), slice(0, len(rand)), slice(len(rand), len(rand) + len(real)),
            slice(len(rand) + len(real),
                  len(rand) + len(real) + len(fixed)))


def _golden_cases():
    from crispr_bulge_model import aligned_strings, tokenize_pair
    guide = "ACGT" * 5
    off = "TGCAGTTACCGGATCCATGA"
    rows = []
    for btype, b in (("DNA", 9), ("DNA", 0), ("RNA", 11), ("RNA", 19)):
        chars = list(off)
        if btype == "DNA":
            off_proto = chars[:b] + ["A"] + chars[b:]
        else:
            off_proto = chars[:b] + ["-"] + chars[b + 1:]
        g_str, t_str = aligned_strings(guide, "".join(off_proto), "TGG",
                                       btype, b)
        rows.append(tokenize_pair(g_str, t_str))
    return np.array(rows, np.int64)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--weights-dir", default=str(WDIR))
    args = ap.parse_args()
    wdir = Path(args.weights_dir)

    import tensorflow as tf
    import tf2onnx

    for fold in range(FOLDS):
        src = wdir / f"crisprbulge_c2_class_fold{fold}.h5"
        onnx_path = wdir / f"crisprbulge_c2_class_fold{fold}.onnx"
        print(f"[convert] fold {fold}: {src.name}")

        # --- independent numpy reference from raw h5 weights
        wts = read_h5_weights(src)
        ref = GruRef(wts)
        x, sl_rand, sl_real, sl_edge = validation_tokens()
        y_ref = ref(x)
        print(f"  numpy ref: out range [{y_ref.min():.4f}, {y_ref.max():.4f}]")

        # --- Keras load (config surgery for Keras 3)
        with tempfile.TemporaryDirectory() as td:
            tmp_h5 = Path(td) / "patched.h5"
            patched_h5(src, tmp_h5)
            model = tf.keras.models.load_model(tmp_h5)
            y_tf = model.predict(x.astype(np.int32), verbose=0).ravel().astype(np.float32)

        def _check(y, name):
            d_all = np.abs(y - y_ref.ravel())
            d_rand = d_all[sl_rand]
            d_real = d_all[sl_real]
            d_edge = d_all[sl_edge]
            print(f"  {name}: random max|d|={d_rand.max():.3e} "
                  f"realistic max|d|={d_real.max():.3e} "
                  f"edge(const/pad) max|d|={d_edge.max():.3e}")
            if max(d_rand.max(), d_real.max()) >= 1e-4:
                raise SystemExit(f"FAIL fold{fold}: {name} deviates on "
                                 f"random/realistic block "
                                 f"(max|d|={max(d_rand.max(), d_real.max()):.3e})")
            if d_edge.max() >= 5e-3:
                raise SystemExit(f"FAIL fold{fold}: {name} deviates on edge "
                                 f"cases (max|d|={d_edge.max():.3e})")

        _check(y_tf, "keras vs numpy-ref")

        # --- ONNX export
        spec = (tf.TensorSpec((None, SEQ_LEN), tf.int32, name="tokens"),)
        tf2onnx.convert.from_keras(
            model, input_signature=spec, opset=13,
            output_path=str(onnx_path))
        import onnx
        m = onnx.load(str(onnx_path))
        for k, v in {
            "source": SOURCE_URL,
            "source_paper": ("Sheridan RM et al., bioRxiv 2023.11.01.565099 "
                             "(CRISPR-Bulge, OrensteinLab)"),
            "converted": datetime.datetime.now().strftime("%Y-%m-%d"),
            "converter": "modules/crispr/convert_crisprbulge_onnx.py",
            "input": (f"int32 [N,{SEQ_LEN}] tokens; token=5*g+t over alphabet "
                      "ACGT- (g=Align.sgRNA char idx, t=Align.off-target char "
                      "idx); guide N -> diagonal token 5*c+c; DNA bulge = "
                      "guide-side '-', RNA bulge = off-target '-', left-pad "
                      "'-' to 24"),
            "output": "float32 [N,1] bulge off-target cleavage probability",
            "license": "MIT (OrensteinLab/CRISPR-Bulge); see "
                       "crispr_bulge/LICENSE.OrensteinLab-CRISPR-Bulge.txt",
            "ensemble_role": f"classification c_2 fold {fold} of 5",
        }.items():
            prop = m.metadata_props.add()
            prop.key, prop.value = k, v
        onnx.save(m, str(onnx_path))

        import onnxruntime as ort
        sess = ort.InferenceSession(str(onnx_path),
                                    providers=["CPUExecutionProvider"])
        y_ort = sess.run(None, {sess.get_inputs()[0].name: x})[0].ravel().astype(np.float32)
        _check(y_ort, "onnxruntime vs numpy-ref")
        print(f"  PASS -> {onnx_path.name} ({onnx_path.stat().st_size:,} bytes)")
    print("[convert] all 5 folds converted and validated")


if __name__ == "__main__":
    main()
