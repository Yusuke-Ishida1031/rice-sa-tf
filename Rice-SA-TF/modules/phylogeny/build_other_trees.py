# -*- coding: utf-8 -*-
"""Phase 2 extension: non-top3 TF family (13 families) phylogenetic trees.

沿用 modules/phylogeny/build_trees.py（top3: WRKY / AP2-ERF / bZIP）的方法：
- 成员：results/05_integration/top20_TF_per_SA_gene.tsv 中非前三家族的 TF；
- isoform：携带家族域命中的最长转录本（并列取域 bit 高者，再按 isoform id）；
- 主树：家族 DNA-binding 域序列（Pfam 优先）→ FAMSA 比对（gap>50% 列剔除）
  → p-distance NJ → 1000 次列重采样 bootstrap；
- 交叉验证：JTT 校正距离 NJ（1000 bootstrap）与 IQ-TREE ML（JTT + UFBoot 1000，
  序列数 <4 时跳过）；
- 敏感性：全长蛋白树与结构域树 RF 比较；
- 页面：沿用 top3_family_trees.pdf 的 2x2 页面版式（左上主树 + 右热图，
  左下 JTT 树，右下 ML 树；每个家族一页）。

域选择与回退（与 top3 的差异，需在图注/成员表标明）：
- Pfam 域：NAC(PF02365)、bHLH(PF00010)、MYB(PF00249)、Homeobox(PF00046)、
  ARF(PF02362)、HSF(PF00447)、NF-Y(PF00808)、Dof(PF02701)、GATA(PF00320)、
  GRAS(PF03514)、MADS(PF00319)、SBP(PF03110)，均取 bit 最高 hit（同 AP2/bZIP）；
- Pfam 缺失时的 InterPro 同家族域回退（† 标记，边界谨慎）：
  * bHLH：2 个基因无 PF00010，改用 IPR001092/IPR011598 同域
    （ProfileScan PS50888 / HMMSmart SM00353 / superfamily SSF47459）；
  * C2H2：all.pfam 无可用 PF00096 注释，全部改用 PROSITE IPR007087 C2H2 域
    （ProfileScan PS50157 优先，缺失用 PatternScan PS00028）；
  * Homeobox：4 个 HD-ZIP 用 PF00046；4 个 ZF-HD 用 InterPro homeodomain 坐标
    （HMMTigr TIGR01565 优先，缺失用 Gene3D G3DSA:1.10.10.60）；
    LOC_Os11g03420 仅 105 aa、只有 ZF-HD_dimer，无 homeodomain，未纳入树（成员表保留）。
- 覆盖度 <80% 的 Pfam 域标 *（沿用 top3 规则）。

文本输出（results/07_phylogeny/）：
- <TAG>/members.tsv, alignment_{domain,fulllen}_{full,trimmed}.fa,
  tree.nwk/tree.png/tree_clades.tsv, tree_jtt.nwk/tree_clades_jtt.tsv,
  tree_ml.nwk/tree_clades_ml.tsv（n>=4）, tree_fulllen.nwk/tree_clades_fulllen.tsv
- other_family_trees.pdf（8 个可建树家族各一页 + 单成员家族说明页）
- all_family_trees.pdf（top3 3页 + 上述页，若 top3_family_trees.pdf 存在）
- other_family_members.tsv, other_tree_comparison.tsv, other_redundant_pairs.tsv

Usage: python modules/phylogeny/build_other_trees.py [--only NAC,bHLH]
"""
from __future__ import annotations

import argparse
import csv
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
from Bio import Phylo
from Bio.Phylo.TreeConstruction import DistanceTreeConstructor

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import colormaps
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.colors import Normalize
from matplotlib.patches import Rectangle

sys.path.insert(0, str(Path(__file__).resolve().parent))
import build_trees as bt  # reuse loaders / distance / bootstrap / JTT / tree writers

ROOT = Path(__file__).resolve().parents[2]
TOP20 = ROOT / "results" / "05_integration" / "top20_TF_per_SA_gene.tsv"
PFAM = ROOT / "database" / "annotation" / "all.pfam"
INTERPRO = ROOT / "database" / "annotation" / "all.interpro"
OUT = ROOT / "results" / "07_phylogeny"

TOP3 = {"WRKY", "AP2/ERF", "bZIP"}

# Pfam 模型长度（覆盖度分母）：同 build_trees 口径，取 all.pfam 全库最大 hmm_match_end
# （各模型均观察到 hmm_start=1 的近全长 hit，除 PF00447/PF02701 外）。
HMM_MODEL_LEN = {
    "PF02365": 129, "PF00010": 54, "PF00249": 48, "PF00046": 57,
    "PF02362": 95, "PF00447": 102, "PF00808": 65, "PF02701": 63,
    "PF00320": 36, "PF03514": 374, "PF00319": 51, "PF03110": 79,
}

# 家族配置：tag 目录名、展示名、Pfam 模型、InterPro 回退规则
FAMILIES = {
    "NAC": {"tag": "NAC", "pfam": {"PF02365"}},
    "bHLH": {"tag": "bHLH", "pfam": {"PF00010"},
             "alt_ipr": {"IPR001092", "IPR011598"},
             "alt_priority": [("ProfileScan", "PS50888"),
                              ("HMMSmart", "SM00353"),
                              ("superfamily", "SSF47459")]},
    "MYB": {"tag": "MYB", "pfam": {"PF00249"}},
    "C2H2": {"tag": "C2H2", "pfam": set(),
             "alt_ipr": {"IPR007087"},
             "alt_priority": [("ProfileScan", "PS50157"),
                              ("PatternScan", "PS00028")]},
    "Homeobox": {"tag": "Homeobox", "pfam": {"PF00046"},
                 "alt_ipr": {"IPR006455", "IPR012287"},
                 "alt_priority": [("HMMTigr", "TIGR01565"),
                                  ("Gene3D", "G3DSA:1.10.10.60")]},
    "ARF": {"tag": "ARF", "pfam": {"PF02362"}},
    "HSF": {"tag": "HSF", "pfam": {"PF00447"}},
    "NF-Y": {"tag": "NFY", "pfam": {"PF00808"}},
    "Dof": {"tag": "Dof", "pfam": {"PF02701"}},
    "GATA": {"tag": "GATA", "pfam": {"PF00320"}},
    "GRAS": {"tag": "GRAS", "pfam": {"PF03514"}},
    "MADS": {"tag": "MADS", "pfam": {"PF00319"}},
    "SBP": {"tag": "SBP", "pfam": {"PF03110"}},
}

# PDF 页序（按家族成员规模大致降序）
PAGE_ORDER = ["NAC", "bHLH", "MYB", "C2H2", "Homeobox", "ARF", "NF-Y", "HSF"]
SINGLETON_FAMS = ["Dof", "GATA", "GRAS", "MADS", "SBP"]


def load_members():
    """family -> tf_id -> {family, annotation, targets, ranks, meta_r} (non-top3)."""
    fam_members = defaultdict(dict)
    with open(TOP20, encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            fam, fid = row["tf_family"], row["tf_id"]
            if fam in TOP3 or fam not in FAMILIES:
                continue
            info = fam_members[fam].setdefault(
                fid, {"tf_id": fid, "family": fam, "annotation": row["annotation"],
                      "targets": set(), "ranks": [], "meta_r": {}})
            info["targets"].add(row["target_name"])
            info["ranks"].append(int(row["rank_in_target"]))
            info["meta_r"][row["target_name"]] = float(row["coexpr_r_meta"])
    return fam_members


def load_interpro_hits(loci):
    """locus -> [(method, method_acc, ipr_acc, start, end, evalue, isoform)]"""
    want = set(loci)
    out = defaultdict(list)
    with open(INTERPRO, encoding="utf-8", errors="replace") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            loc = r["model"][:14]
            if loc not in want:
                continue
            try:
                s, e = int(r["match_start"]), int(r["match_end"])
            except (TypeError, ValueError):
                continue
            out[loc].append((r["method"], r["method_acc"], r.get("ipr_acc", ""),
                             s, e, r.get("evalue", ""), r["model"]))
    return out


def select_domain(fam, loc, isoforms, pfam_hits, alt_hits):
    """选 isoform 与家族域；Pfam 优先，缺失时用 InterPro 同家族域回退。"""
    cfg = FAMILIES[fam]
    recs = isoforms.get(loc, {})
    if not recs:
        return None
    # 1) Pfam
    by_iso = defaultdict(list)
    for h in pfam_hits.get(loc, []):
        if h[0] in cfg["pfam"] and h[4] in recs:
            by_iso[h[4]].append(h)
    if by_iso:
        iso = sorted(by_iso, key=lambda k: (-len(recs[k]),
                                            -max(h[3] for h in by_iso[k]), k))[0]
        hits = by_iso[iso]
        h = max(hits, key=lambda x: (x[3], x[6] - x[5], x[1]))  # best bit
        cov = (h[6] - h[5] + 1) / HMM_MODEL_LEN[h[0]] if h[0] in HMM_MODEL_LEN else None
        return {"iso": iso, "seq": recs[iso], "domain": (h[1], h[2]), "pfam": h[0],
                "bit": h[3], "coverage": cov, "source": "Pfam",
                "source_acc": h[0], "source_method": "Pfam"}
    # 2) InterPro fallback
    prio = cfg.get("alt_priority", [])
    if prio:
        rank = {ma: i for i, ma in enumerate(prio)}
        ipr_ok = cfg.get("alt_ipr", set())
        by_iso = defaultdict(list)
        for method, macc, ipr, s, e, ev, iso in alt_hits.get(loc, []):
            if (method, macc) not in rank or iso not in recs:
                continue
            if ipr_ok and ipr not in ipr_ok:
                continue
            by_iso[iso].append((rank[(method, macc)], -(e - s + 1), s,
                                method, macc, ipr, s, e))
        if by_iso:
            iso = sorted(by_iso, key=lambda k: (-len(recs[k]), k))[0]
            h = sorted(by_iso[iso], key=lambda x: (x[0], x[1], x[2]))[0]
            return {"iso": iso, "seq": recs[iso], "domain": (h[6], h[7]),
                    "pfam": None, "bit": None, "coverage": None,
                    "source": "InterPro", "source_acc": h[4],
                    "source_method": h[3], "ipr": h[5]}
    # 3) no usable domain
    iso = max(recs, key=lambda k: (len(recs[k]), k))
    return {"iso": iso, "seq": recs[iso], "domain": None, "pfam": None, "bit": None,
            "coverage": None, "source": "NA", "source_acc": "NA", "source_method": "NA"}


# ---------------------------------------------------------------- plotting (extended)
def _render_tree(ax, tree, members, partial, alt, unit="aa substitutions/site"):
    """Same style as build_trees._render_tree, with * (partial) and † (InterPro fallback)."""
    tips = tree.get_terminals()
    n = len(tips)
    y_of, xs = {}, {}

    def assign_y(cl, counter):
        if cl.is_terminal():
            y_of[id(cl)] = counter[0]
            counter[0] += 1
        else:
            for ch in cl.clades:
                assign_y(ch, counter)
            ys = [y_of[id(ch)] for ch in cl.clades]
            y_of[id(cl)] = (min(ys) + max(ys)) / 2

    assign_y(tree.root, [0])

    def assign_x(cl, x0):
        x = x0 + (cl.branch_length or 0.0)
        xs[id(cl)] = x
        for ch in cl.clades:
            assign_x(ch, x)

    assign_x(tree.root, 0.0)
    span = max(max(xs.values()), 1e-6)
    edge = "#2b2b2b"

    for cl in tree.get_nonterminals(order="preorder"):
        x_node = xs[id(cl)]
        ys = []
        for ch in cl.clades:
            ys.append(y_of[id(ch)])
            ax.plot([x_node, xs[id(ch)]], [y_of[id(ch)]] * 2, color=edge, lw=1.2,
                    solid_capstyle="round", zorder=2)
        ax.plot([x_node, x_node], [min(ys), max(ys)], color=edge, lw=1.2,
                solid_capstyle="round", zorder=2)

    for cl in tree.get_nonterminals(order="preorder"):
        if cl is tree.root or cl.confidence is None:
            continue
        c = "#1a7f37" if cl.confidence >= 70 else ("#6b6b6b" if cl.confidence >= 50 else "#b0b0b0")
        ax.text(xs[id(cl)] - 0.012 * span, y_of[id(cl)] + 0.12, f"{cl.confidence:.0f}",
                fontsize=6.8, color=c, ha="right", va="bottom", zorder=6)

    for t in tips:
        nt = len(members[t.name]["targets"]) if t.name in members else 0
        col = bt._tip_color(nt)
        mark = (" *" if t.name in partial else "") + (" †" if t.name in alt else "")
        ax.plot([xs[id(t)]], [y_of[id(t)]], marker="o", ms=4.5,
                mfc=col, mec="white", mew=0.7, zorder=5)
        ax.text(xs[id(t)] + 0.015 * span, y_of[id(t)], bt._short_tip(t.name) + mark,
                fontsize=8, color=col, fontweight="bold" if nt >= 3 else "normal",
                va="center")

    sb = bt._nice_scale(span)
    ax.plot([0, sb], [-0.62, -0.62], color=edge, lw=1.4)
    ax.text(sb / 2, -0.78, f"{sb:g} {unit}", fontsize=7.5,
            ha="center", va="top", color=edge)
    ax.set_xlim(-0.05 * span, span * 1.30)
    ax.set_ylim(-1.9, n - 0.3)
    ax.axis("off")


def plot_family_page(tree, jtree, mtree, fam_label, domain_label, members,
                     target_order, members_note, partial=None, alt=None,
                     extra_footnote="", ml_note="", pdf_pages=None, out_png=None):
    partial, alt = partial or set(), alt or set()
    tips = tree.get_terminals()
    n = len(tips)

    fig = plt.figure(figsize=(17, 11.2))
    gs = fig.add_gridspec(2, 2, width_ratios=[1.55, 1.0], height_ratios=[1, 1],
                          left=0.035, right=0.985, top=0.865, bottom=0.105,
                          wspace=0.05, hspace=0.40)
    ax_nj, ah = fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1])
    ax_j, ax_m = fig.add_subplot(gs[1, 0]), fig.add_subplot(gs[1, 1])

    _render_tree(ax_nj, tree, members, partial, alt)
    ax_nj.set_title(f"主树：结构域序列 NJ（p-distance，bootstrap {bt.N_BOOT}次）",
                    fontsize=10.5, loc="left", color="#222222")
    _render_tree(ax_j, jtree, members, partial, alt)
    ax_j.set_title(f"交叉验证：JTT 校正距离 NJ（bootstrap {bt.N_BOOT}次）",
                   fontsize=10.5, loc="left", color="#222222")
    if mtree is not None:
        _render_tree(ax_m, mtree, members, partial, alt)
        ax_m.set_title(f"交叉验证：IQ-TREE 最大似然（JTT 模型，UFBoot {bt.N_BOOT}次）",
                       fontsize=10.5, loc="left", color="#222222")
    else:
        msg = ml_note or "IQ-TREE 未运行，ML 树缺失"
        ax_m.text(0.5, 0.5, msg, ha="center", va="center",
                  fontsize=11, color="#888888", transform=ax_m.transAxes)
        ax_m.axis("off")
        ax_m.set_title("交叉验证：IQ-TREE 最大似然（JTT 模型，UFBoot）",
                       fontsize=10.5, loc="left", color="#222222")

    cmap, norm = colormaps["RdBu_r"], Normalize(vmin=-1, vmax=1)
    for i, t in enumerate(tips):
        mr = members.get(t.name, {}).get("meta_r", {})
        nt = len(members[t.name]["targets"]) if t.name in members else 0
        mark = (" *" if t.name in partial else "") + (" †" if t.name in alt else "")
        ah.text(-0.08, i, bt._short_tip(t.name) + mark, fontsize=7.5,
                color=bt._tip_color(nt), ha="right", va="center",
                fontweight="bold" if nt >= 3 else "normal")
        for j, tg in enumerate(target_order):
            r = mr.get(tg)
            face = "#efefef" if r is None else cmap(norm(r))
            ah.add_patch(Rectangle((j + 0.06, i - 0.38), 0.88, 0.76,
                                   facecolor=face, edgecolor="white", lw=1))
            if r is not None:
                ah.text(j + 0.5, i, f"{r:.2f}", fontsize=6.5, ha="center",
                        va="center", color="white" if abs(r) > 0.55 else "#222222",
                        zorder=5)
    for j, tg in enumerate(target_order):
        ah.text(j + 0.5, -1.05, tg, fontsize=8, ha="center", va="top",
                rotation=40, color="#333333")
    ah.set_xlim(-1.05, len(target_order))
    ah.set_ylim(-1.9, n - 0.3)
    ah.axis("off")
    ah.set_title("与9个SA靶基因的meta共表达相关系数 r", fontsize=10, pad=14,
                 color="#333333")

    fig.suptitle(f"{fam_label} 候选TF系统发育树（{domain_label}，三法对比）",
                 fontsize=13.5, fontweight="bold", x=0.035, ha="left", y=0.972)
    fig.text(0.035, 0.932, members_note, fontsize=9, color="#444444", ha="left")
    fig.text(0.035, 0.900,
             "FAMSA比对（gap>50%列剔除）；节点数字 = 支持率(%)：绿≥70 可引用 / 深灰50-70 / "
             "浅灰<50 = unresolved（短比对重采样方差大，<50不作决策依据；决策仅引用≥70的末端分支）",
             fontsize=9, color="#555555", ha="left")
    legend = ("叶点标签为 LOC_Os 位点号（省略前缀）；颜色 = 关联靶基因数（红≥3 / 橙2 / 黑1）；"
              "* = Pfam域部分匹配（覆盖率<80%）")
    if alt:
        legend += "；† = Pfam缺失改用InterPro同家族域坐标（边界谨慎）"
    fig.text(0.035, 0.052, legend, fontsize=9, color="#555555", ha="left")
    line2 = ("热图 = coexpr_r_meta（红正、蓝负、灰未入top20）；热图行序与主树（左上）叶序一致"
             "（每行左侧标注TF号，JTT/ML 树叶序不同需按行标签核对）；"
             "拓扑分歧与RF距离见 other_tree_comparison.tsv")
    if extra_footnote:
        line2 += "；" + extra_footnote
    fig.text(0.035, 0.024, line2, fontsize=9, color="#555555", ha="left")

    if out_png is not None:
        fig.savefig(out_png, dpi=200)
    if pdf_pages is not None:
        pdf_pages.savefig(fig)
    plt.close(fig)


def plot_singleton_page(singletons, members_map, target_order, pdf_pages=None, out_png=None):
    """单成员家族说明页（仅1个成员，无法构建系统发育树）。"""
    fig = plt.figure(figsize=(17, 11.2))
    fig.suptitle("单成员家族（仅1个成员，无法构建系统发育树）",
                 fontsize=14, fontweight="bold", x=0.035, ha="left", y=0.955)
    fig.text(0.035, 0.915,
             "以下家族在 top20_TF_per_SA_gene.tsv 中各只有 1 个 TF 成员；单序列无法进行比对/建树，"
             "仅列出其家族域注释与共表达证据（热图见 all_families_top20_heatmap.pdf）。",
             fontsize=9.5, color="#444444", ha="left")
    ax = fig.add_axes([0.035, 0.15, 0.93, 0.72])
    ax.axis("off")
    col_labels = ["家族", "TF", "isoform", "结构域注释", "结构域区间(aa)",
                  "关联靶标(meta r)"]
    cell = []
    for fam in SINGLETON_FAMS:
        for tf, c in singletons[fam].items():
            m = members_map[fam][tf]
            targets = "; ".join(f"{tg} r={m['meta_r'][tg]:.2f}" for tg in sorted(m["targets"],
                                key=target_order.index))
            dom = c["source_acc"] if c["domain"] else "NA"
            coords = f"{c['domain'][0]}-{c['domain'][1]}" if c["domain"] else "NA"
            cell.append([fam, tf, c["iso"], f"{c['source_method']}:{dom}", coords, targets])
    table = ax.table(cellText=cell, colLabels=col_labels, loc="upper center",
                     cellLoc="left", colLoc="left", colWidths=[0.08, 0.17, 0.16, 0.15, 0.11, 0.33])
    table.auto_set_font_size(False)
    table.set_fontsize(9.5)
    table.scale(1, 2.0)
    for (r, col), cellobj in table.get_celld().items():
        cellobj.set_edgecolor("#cccccc")
        if r == 0:
            cellobj.set_text_props(fontweight="bold", color="#333333")
            cellobj.set_facecolor("#f0f0f0")
    fig.text(0.035, 0.075,
             "注：结构域均为 Pfam 单域命中（取最长携带域 isoform；覆盖度见 other_family_members.tsv）。",
             fontsize=9, color="#555555", ha="left")
    if out_png is not None:
        fig.savefig(out_png, dpi=200)
    if pdf_pages is not None:
        pdf_pages.savefig(fig)
    plt.close(fig)


# ---------------------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--only", default="", help="comma-separated family names (for debugging)")
    args = ap.parse_args()
    only = {x.strip() for x in args.only.split(",") if x.strip()}

    plt.rcParams["font.family"] = "sans-serif"
    plt.rcParams["font.sans-serif"] = ["Microsoft YaHei", "SimHei", "DejaVu Sans"]
    plt.rcParams["axes.unicode_minus"] = False

    OUT.mkdir(parents=True, exist_ok=True)
    fam_members = load_members()
    all_ids = [m["tf_id"] for fam in fam_members.values() for m in fam.values()]
    isoforms = bt.load_isoforms(all_ids)
    pfam_hits = bt.load_pfam_domains(all_ids)
    alt_hits = load_interpro_hits(all_ids)

    target_order = []
    with open(TOP20, encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            if row["target_name"] not in target_order:
                target_order.append(row["target_name"])

    chosen_all, selected_meta = {}, {}
    for fam in FAMILIES:
        members = fam_members.get(fam, {})
        chosen, meta = {}, {}
        for loc in sorted(members):
            c = select_domain(fam, loc, isoforms, pfam_hits, alt_hits)
            if c is not None:
                chosen[loc] = c
                meta[loc] = c["source"] != "NA"
        chosen_all[fam] = chosen
        selected_meta[fam] = meta

    summary, comparison, zero_pairs, singletons = [], [], [], {f: {} for f in SINGLETON_FAMS}
    run_fams = [f for f in PAGE_ORDER if (not only or f in only)]
    pdf = PdfPages(OUT / "other_family_trees.pdf") if not only else None
    print("[build_other_trees] families:", {f: len(fam_members[f]) for f in FAMILIES})

    for fam in FAMILIES:
        cfg = FAMILIES[fam]
        members = fam_members.get(fam, {})
        chosen = chosen_all[fam]
        # member rows (all top20 members, including no-domain / singleton)
        for g, m in sorted(members.items(), key=lambda x: (-len(x[1]["targets"]),
                                                          min(x[1]["ranks"]), x[0])):
            c = chosen.get(g, {})
            d = c.get("domain")
            cov = c.get("coverage")
            if c.get("source") == "Pfam":
                flag = "partial" if (cov is not None and cov < bt.COV_MIN) else "ok"
            elif c.get("source") == "InterPro":
                flag = "alt"
            else:
                flag = "no_domain"
            summary.append([
                fam, g, len(m["targets"]), ";".join(sorted(m["targets"])), min(m["ranks"]),
                c.get("iso", "NA"), c.get("source", "NA"),
                c.get("source_acc", "NA"),
                d[0] if d else "NA", d[1] if d else "NA",
                (d[1] - d[0] + 1) if d else "NA",
                f"{cov:.2f}" if cov is not None else "NA", flag,
            ])
        if fam in SINGLETON_FAMS:
            singletons[fam] = chosen
            continue
        if fam not in run_fams:
            continue

        fdir = OUT / cfg["tag"]
        fdir.mkdir(exist_ok=True)
        # clear stale optional outputs on rerun
        for stale in ("tree_ml.nwk", "tree_clades_ml.tsv"):
            p = fdir / stale
            if p.exists():
                p.unlink()

        # members.tsv (include all members; tree uses those with domain)
        with open(fdir / "members.tsv", "w", newline="", encoding="utf-8") as fh:
            w = csv.writer(fh, delimiter="\t")
            w.writerow(["tf_id", "n_targets", "targets", "best_rank_min", "isoform_used",
                        "protein_length", "domain_source", "domain_acc",
                        "domain_start", "domain_end", "domain_length",
                        "domain_bit_score", "hmm_model_len", "domain_coverage",
                        "domain_flag", "annotation"])
            for g, m in sorted(members.items(), key=lambda x: (-len(x[1]["targets"]),
                                                              min(x[1]["ranks"]), x[0])):
                c = chosen.get(g, {})
                d = c.get("domain")
                cov = c.get("coverage")
                src = c.get("source", "NA")
                acc = c.get("source_acc", "NA")
                if src == "Pfam":
                    flag = "partial" if (cov is not None and cov < bt.COV_MIN) else "ok"
                elif src == "InterPro":
                    flag = "alt"
                else:
                    flag = "no_domain"
                bit = f"{c.get('bit'):.1f}" if c.get("bit") else "NA"
                mlen = HMM_MODEL_LEN.get(acc, "NA") if src == "Pfam" else "NA"
                w.writerow([g, len(m["targets"]), ";".join(sorted(m["targets"])),
                            min(m["ranks"]), c.get("iso", "NA"), len(c.get("seq", "")),
                            src, acc,
                            d[0] if d else "NA", d[1] if d else "NA",
                            (d[1] - d[0] + 1) if d else "NA",
                            bit, mlen, f"{cov:.2f}" if cov is not None else "NA",
                            flag, m["annotation"]])

        dom = [(g, c["seq"][c["domain"][0] - 1:c["domain"][1]])
               for g, c in chosen.items() if c["domain"]]
        dlen = sorted(len(s) for _, s in dom)
        note_line = (f"基于Pfam保守DNA结合结构域 {sorted(cfg['pfam'])}，"
                     f"{len(dom)}条序列，结构域长度 {dlen[0]}-{dlen[-1]} aa")
        partial = {g for g, c in chosen.items()
                   if c["source"] == "Pfam" and c.get("coverage") is not None
                   and c["coverage"] < bt.COV_MIN}
        alt = {g for g, c in chosen.items() if c["source"] == "InterPro"}
        n_members = len(members)
        no_dom = [g for g in members if g not in chosen or chosen[g]["domain"] is None]

        if fam == "bHLH":
            note_line = (f"Pfam PF00010 HLH {len(dom) - len(alt)}条 + InterPro同域回退"
                         f"（† PS50888/SSF47459，{len(alt)}条），{len(dom)}条序列，"
                         f"结构域长度 {dlen[0]}-{dlen[-1]} aa")
            domain_label = "Pfam/InterPro域"
        elif fam == "C2H2":
            note_line = (f"all.pfam缺PF00096可用注释，改用PROSITE IPR007087 C2H2域"
                         f"（† PS50157/PS00028），{len(dom)}条序列，"
                         f"结构域长度 {dlen[0]}-{dlen[-1]} aa（极短，bootstrap分辨率低，仅作参考）")
            domain_label = "PROSITE域"
        elif fam == "Homeobox":
            note_line = ("HD-ZIP 4条用Pfam PF00046；ZF-HD 4条用InterPro homeodomain坐标"
                         "（† TIGR01565/Gene3D）；共8条，48-66 aa；"
                         + ("11g03420仅105aa ZF-HD_dimer无homeodomain未纳入树" if no_dom else ""))
            domain_label = "Pfam/InterPro域"
        elif fam == "MYB":
            note_line = (f"基于Pfam Myb_DNA-binding PF00249（多Myb重复基因取bit最高单域），"
                         f"{len(dom)}条序列，结构域长度 {dlen[0]}-{dlen[-1]} aa；"
                         f"单重复与R2R3混合，深部关系谨慎")
            domain_label = "Pfam结构域"
        elif fam == "HSF":
            note_line = (f"基于Pfam HSF_DNA-bind PF00447，{len(dom)}条序列，"
                         f"结构域长度 {dlen[0]}-{dlen[-1]} aa；仅2个成员，仅展示两序列距离，"
                         f"无内部节点支持率")
            domain_label = "Pfam结构域"
        elif fam == "NF-Y":
            note_line = (f"基于Pfam CBFD_NFYB_HMF PF00808，{len(dom)}条序列，"
                         f"结构域长度 {dlen[0]}-{dlen[-1]} aa；仅3个成员，无内部节点可评估，树仅示意")
            domain_label = "Pfam结构域"
        elif fam == "ARF":
            note_line = (f"基于Pfam B3 DNA结合结构域 PF02362，{len(dom)}条序列，"
                         f"结构域长度 {dlen[0]}-{dlen[-1]} aa")
            domain_label = "Pfam结构域"
        else:
            domain_label = "Pfam结构域"

        # primary: domain p-distance NJ
        tree, names, dom_splits, st = bt.run_tree(dom, fdir, "domain", primary=True)
        # cross-check 1: JTT NJ
        jdm, jtt_mean = bt.jtt_distance_matrix(st["aln_trim"])
        jtree = DistanceTreeConstructor().nj(jdm)
        bt.annotate_support(jtree.root, names,
                            bt.bootstrap_support(st["aln_trim"], dist="jtt"))
        bt.clamp_negative(jtree)
        bt.write_tree_files(jtree, fdir, "tree_jtt.nwk", "tree_clades_jtt.tsv")
        jtt_splits = bt.splits_of(jtree.root, names)
        jtt_shared, jtt_rf = len(dom_splits & jtt_splits), len(dom_splits ^ jtt_splits)

        # cross-check 2: ML only when n>=4 (IQ-TREE minimum meaningful)
        ml_shared, ml_rf = "NA", "NA"
        mtree = None
        ml_note = ""
        if len(names) >= 4:
            ml_nwk = bt.run_ml_tree(fdir, cfg["tag"])
            if ml_nwk:
                mtree = Phylo.read(ml_nwk, "newick")
                bt.clamp_negative(mtree)
                bt.write_tree_files(mtree, fdir, "tree_ml.nwk", "tree_clades_ml.tsv")
                ml_splits = bt.splits_of(mtree.root, names)
                ml_shared, ml_rf = len(dom_splits & ml_splits), len(dom_splits ^ ml_splits)
            else:
                ml_note = "IQ-TREE 未运行或失败，ML 树缺失"
        else:
            ml_note = f"序列数={len(names)}（<4），未运行 IQ-TREE ML"

        # page
        plot_family_page(tree, jtree, mtree, fam, domain_label, members, target_order,
                         members_note=note_line, partial=partial, alt=alt,
                         ml_note=ml_note, pdf_pages=pdf, out_png=fdir / "tree.png")

        # sensitivity: full-length tree
        fl = [(g, c["seq"]) for g, c in chosen.items() if c["domain"]]
        fl_tree, fl_names, fl_splits, fl_st = bt.run_tree(fl, fdir, "fulllen", primary=False)
        shared = len(dom_splits & fl_splits)
        rf = len(dom_splits ^ fl_splits)
        comparison.append([cfg["tag"], len(names), st["ncol_trim"], f"{st['mean_pid']:.3f}",
                           fl_st["ncol_trim"], f"{fl_st['mean_pid']:.3f}",
                           len(dom_splits), shared, rf,
                           f"{jtt_mean:.3f}", jtt_shared, jtt_rf, ml_shared, ml_rf])
        zero_pairs.extend(bt.find_zero_pairs(fam, members, names, st["dm"],
                                             fl_names, fl_st["dm"]))

        print(f"[{fam}] n={len(names)}/{n_members} domlen={dlen[0]}-{dlen[-1]} "
              f"cols={st['ncol_trim']}/{st['ncol_full']} mean_pid={st['mean_pid']:.3f} "
              f"splits={len(dom_splits)} JTT_RF={jtt_rf} ML_RF={ml_rf} "
              f"fulllen_RF={rf} neg={st['neg_branch']} partial={len(partial)} alt={len(alt)}")

    if not only:
        # singleton/summary pages
        plot_singleton_page(singletons, fam_members, target_order,
                            pdf_pages=pdf, out_png=OUT / "singleton_families_note.png")
        pdf.close()

        with open(OUT / "other_family_members.tsv", "w", newline="", encoding="utf-8") as fh:
            w = csv.writer(fh, delimiter="\t")
            w.writerow(["family", "tf_id", "n_targets", "targets", "best_rank_min",
                        "isoform_used", "domain_source", "domain_acc",
                        "domain_start", "domain_end", "domain_length",
                        "domain_coverage", "domain_flag"])
            w.writerows(summary)
        with open(OUT / "other_tree_comparison.tsv", "w", newline="", encoding="utf-8") as fh:
            w = csv.writer(fh, delimiter="\t")
            w.writerow(["family", "n_taxa", "domain_cols", "domain_mean_pid",
                        "fulllen_cols", "fulllen_mean_pid",
                        "domain_splits", "shared_splits", "RF_distance",
                        "jtt_mean_distance", "jtt_vs_domain_shared", "jtt_vs_domain_RF",
                        "ml_vs_domain_shared", "ml_vs_domain_RF"])
            w.writerows(comparison)
        with open(OUT / "other_redundant_pairs.tsv", "w", newline="", encoding="utf-8") as fh:
            w = csv.writer(fh, delimiter="\t")
            w.writerow(["family", "gene_a", "gene_b", "domain_pid", "fulllen_pid",
                        "same_chromosome", "n_targets_a", "n_targets_b", "recommended_keep"])
            w.writerows(zero_pairs)

        # combined all_family_trees.pdf = existing top3 pages + new other pages
        top3_pdf = OUT / "top3_family_trees.pdf"
        if top3_pdf.exists():
            try:
                import fitz
                merged = fitz.open()
                for src in (top3_pdf, OUT / "other_family_trees.pdf"):
                    d = fitz.open(str(src))
                    merged.insert_pdf(d)
                    d.close()
                merged.save(str(OUT / "all_family_trees.pdf"))
                merged.close()
                print("written:", OUT / "all_family_trees.pdf")
            except Exception as e:  # noqa: BLE001
                print("[WARN] merge all_family_trees.pdf failed:", e, file=sys.stderr)

    print("written:", OUT / "other_family_trees.pdf")


if __name__ == "__main__":
    main()
