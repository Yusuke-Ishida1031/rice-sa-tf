# -*- coding: utf-8 -*-
"""Iteration 5 (#5): multi-objective ranking view over the already-selected
guides (36 baseline + 11 other-family). Pure analysis layer -- no guide is
re-selected, no baseline file is touched.

Outputs results/09_crispr/opt/v5_pareto/:
- ranking_view.tsv      one row per guide: normalized dimensions, weighted
                        composite score, and its Pareto onion-layer rank
- README.txt            weight/定义 notes

Dimensions (higher = better unless noted):
  ot        = RS2 activity (0-1, from guides_selected)
  spec      = 1 - off_max_cfd (residual off-target worst-case, 0-1)
  cov       = isoform coverage (fraction of annotated isoforms cut in CDS)
  mit       = mit_specificity / 100
Composite default weights: ot .35 / spec .35 / cov .20 / mit .10 (heuristic,
documented; the point of this view is to expose trade-offs, not to replace
the lexicographic selection).

Pareto: guide A dominates B iff A >= B on all four dimensions and > on at
least one; layer 1 = non-dominated set, onion-peeled for layer rank.

Usage: python modules/crispr/ranking_view.py [--w-ot .35 --w-spec .35 --w-cov .20 --w-mit .10]
       [--src-dir DIR] [--out-dir DIR]
  --src-dir: read guides_selected.tsv from one opt/ version dir (e.g.
    opt/vfinal) instead of the baseline pair; --out-dir defaults to the
    src dir in that case.
"""
import argparse
import csv
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
CRISPR_DIR = ROOT / "modules" / "crispr"
sys_path = str(CRISPR_DIR)
if sys_path not in __import__("sys").path:
    __import__("sys").path.insert(0, sys_path)

OUT_DIR = ROOT / "results" / "09_crispr"
OTHER_A = OUT_DIR / "other_family_high_assoc" / "phaseA"
OPT = OUT_DIR / "opt" / "v5_pareto"

COLS = ["candidate", "guide_no", "protospacer", "pam", "in_domain", "place_rank",
        "coverage", "rs2", "off_max_cfd", "mit_specificity",
        "d_ot", "d_spec", "d_cov", "d_mit", "weighted", "pareto_layer",
        "rank_by_weighted"]


def load_guides(src_dir=None):
    if src_dir:
        paths = [Path(src_dir) / "guides_selected.tsv"]
    else:
        paths = [OUT_DIR / "guides_selected.tsv", OTHER_A / "guides_selected.tsv"]
    rows = []
    for p in paths:
        with open(p, encoding="utf-8") as fh:
            rows.extend(csv.DictReader(fh, delimiter="\t"))
    return rows


def pareto_layers(rows, dims):
    """Onion layers: layer 1 = non-dominated set; returns layer per row index.

    A dominates B iff A >= B on every dimension and > on at least one."""
    n = len(rows)
    remaining = set(range(n))
    layer = [0] * n
    cur = 1
    while remaining:
        idxs = list(remaining)
        front = []
        for i in idxs:
            dominated = False
            for j in idxs:
                if i == j:
                    continue
                ge = all(rows[j][d] >= rows[i][d] for d in dims)
                gt = any(rows[j][d] > rows[i][d] for d in dims)
                if ge and gt:
                    dominated = True
                    break
            if not dominated:
                front.append(i)
        for i in front:
            layer[i] = cur
            remaining.discard(i)
        cur += 1
    return layer


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--w-ot", type=float, default=0.35)
    ap.add_argument("--w-spec", type=float, default=0.35)
    ap.add_argument("--w-cov", type=float, default=0.20)
    ap.add_argument("--w-mit", type=float, default=0.10)
    ap.add_argument("--src-dir", default=None,
                    help="opt version dir with guides_selected.tsv "
                         "(default: baseline pair)")
    ap.add_argument("--out-dir", default=None,
                    help="output dir (default: src dir if --src-dir, else v5 dir)")
    args = ap.parse_args()
    wsum = args.w_ot + args.w_spec + args.w_cov + args.w_mit
    if abs(wsum - 1.0) > 1e-9:
        raise SystemExit("weights must sum to 1.0")

    raw = load_guides(args.src_dir)
    rows = []
    for r in raw:
        rows.append({
            "candidate": r["candidate"], "guide_no": r["guide_no"],
            "protospacer": r["protospacer"], "pam": r["pam"],
            "in_domain": r["in_domain"], "place_rank": r["place_rank"],
            "coverage": float(r["coverage"]),
            "d_ot": float(r["rs2"]),
            "d_spec": 1.0 - float(r["off_max_cfd"]),
            "d_cov": float(r["coverage"]),
            "d_mit": float(r["mit_specificity"]) / 100.0,
        })
    for r in rows:
        r["weighted"] = round(args.w_ot * r["d_ot"] + args.w_spec * r["d_spec"]
                              + args.w_cov * r["d_cov"] + args.w_mit * r["d_mit"], 6)

    dims = ["d_ot", "d_spec", "d_cov", "d_mit"]
    layers = pareto_layers(rows, dims)
    for r, L in zip(rows, layers):
        r["pareto_layer"] = L
    rows.sort(key=lambda r: (-r["weighted"], r["candidate"], int(r["guide_no"])))
    for i, r in enumerate(rows, 1):
        r["rank_by_weighted"] = i

    out = Path(args.out_dir) if args.out_dir else (
        Path(args.src_dir) if args.src_dir else OPT)
    out.mkdir(parents=True, exist_ok=True)
    with open(out / "ranking_view.tsv", "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, COLS, delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    n_layer1 = sum(1 for r in rows if r["pareto_layer"] == 1)
    # the version dir's own README.txt belongs to the iteration note
    # (design_iterations); derived layers use prefixed names in src-dir mode
    readme_name = "README_ranking.txt" if args.src_dir else "README.txt"
    with open(out / readme_name, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("迭代5（#5 多目标排序视图）说明\n")
        fh.write(f"权重: ot={args.w_ot} spec={args.w_spec} cov={args.w_cov} mit={args.w_mit}\n")
        fh.write(f"guide 来源: {args.src_dir or 'baseline（results/09_crispr + other_family phaseA）'}\n")
        fh.write("维度: d_ot=RS2, d_spec=1-off_max_cfd, d_cov=异构体覆盖, d_mit=MIT/100\n")
        fh.write("Pareto 支配关系基于四维 (d_ot,d_spec,d_cov,d_mit)，逐层剥离。\n")
        fh.write("本视图仅作展示/比较，不改变任何已交付选择。\n")
    print(f"[ranking_view] {len(rows)} guides, layer1={n_layer1} -> {out}")
    print(f"[ranking_view] top-5 by weighted:")
    for r in rows[:5]:
        print(f"  #{r['rank_by_weighted']} {r['candidate']} g{r['guide_no']} "
              f"rs2={r['d_ot']:.3f} off={1 - r['d_spec']:.3f} cov={r['d_cov']:.2f} "
              f"layer={r['pareto_layer']} w={r['weighted']:.4f}")


if __name__ == "__main__":
    main()
