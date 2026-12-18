# -*- coding: utf-8 -*-
"""Reliability comparison: v2.10 baseline vs vfinal (cov_mode=prefer +
ot_key=deepspcas9). Quantifies whether the algorithm upgrade made the
delivered guide set more defensible, per dimension:

- on-target activity: DeepSpCas9 (Kim 2019) computed for BOTH sets with the
  same 30mer context rule as design_targets (baseline guides were selected
  under RS2 and carry no deepspcas9 column -- scored here on the fly with
  the same ONNX weight, so the comparison is apples-to-apples);
- legacy on-target heuristic (RS2) reported for continuity, not as verdict;
- safety gates: off_max_cfd mean/max, >0.6 count, cfd_fallback count,
  residual (nocut) max;
- knockout guarantee: isoform coverage mean / full-coverage slot count;
- independent risk views recomputed on each guide set: CRISOT-Spec
  (opt/v3_elevation_aggregation vs final dir) and bulge scan
  (opt/v4_bulge vs final dir); missing files are reported, not fatal.

Outputs <final_dir>/reliability_guides.tsv (94 paired slots) +
<final_dir>/reliability_summary.tsv (aggregate rows) and a console digest.
This script is a reporting layer -- it never re-selects guides.

Usage: python modules/crispr/reliability_compare.py [--final-dir DIR]
       [--base-dir DIR] [--out-dir DIR]
  --base-dir: compare against this opt version's guides_selected.tsv
    (e.g. opt/vfinal) instead of the v2.10 baseline pair; baseline CRISOT /
    bulge stats then come from the base dir too.
  --out-dir: output dir (default: final dir).
"""
import argparse
import csv
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
CRISPR_DIR = ROOT / "modules" / "crispr"
if str(CRISPR_DIR) not in sys.path:
    sys.path.insert(0, str(CRISPR_DIR))

from reference import OUT_DIR, load_genome, revcomp  # noqa: E402

BASE = OUT_DIR
OTHER_A = OUT_DIR / "other_family_high_assoc" / "phaseA"
OPT = OUT_DIR / "opt"
V3 = OPT / "v3_elevation_aggregation"
V4 = OPT / "v4_bulge"

SLOT_COLS = ["candidate", "guide_no", "status", "old_ps", "new_ps",
             "old_deepspcas9", "new_deepspcas9", "old_rs2", "new_rs2",
             "old_coverage", "new_coverage", "old_off_max_cfd",
             "new_off_max_cfd", "old_mit", "new_mit",
             "d_deepspcas9", "d_off_max_cfd"]


def read_tsv(p):
    with open(p, encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def load_baseline_guides():
    rows = []
    for p in (BASE / "guides_selected.tsv", OTHER_A / "guides_selected.tsv"):
        rows.extend(read_tsv(p))
    return rows


def ctx30(genome, r):
    """Same 30mer rule as design_targets: 4nt upstream + spacer + PAM + 3nt dn."""
    chrom_len = len(genome[r["chrom"]])
    gs, ge = int(r["guide_start"]), int(r["guide_end"])
    if r["strand"] == "+" and gs - 5 >= 0 and ge + 6 <= chrom_len:
        up = genome[r["chrom"]][gs - 5:gs - 1]
        dn = genome[r["chrom"]][ge + 3:ge + 6]
    elif r["strand"] == "-" and ge + 4 <= chrom_len and gs - 7 >= 0:
        up = revcomp(genome[r["chrom"]][ge:ge + 4])
        dn = revcomp(genome[r["chrom"]][gs - 7:gs - 4])
    else:
        return None
    ctx = up + r["protospacer"] + r["pam"] + dn
    if len(ctx) != 30 or set(ctx.upper()) - set("ACGT"):
        return None
    return ctx


def mean(vals):
    vals = [v for v in vals if v is not None]
    return sum(vals) / len(vals) if vals else None


def median(vals):
    vals = sorted(v for v in vals if v is not None)
    n = len(vals)
    if not n:
        return None
    mid = n // 2
    return vals[mid] if n % 2 else (vals[mid - 1] + vals[mid]) / 2.0


def fmt(x, nd=4):
    return "" if x is None else f"{x:.{nd}f}"


def spec_stats(p):
    if not p.exists():
        return None
    rows = read_tsv(p)
    spec = [float(r["crisot_spec"]) for r in rows]
    return {"mean": mean(spec), "min": min(spec),
            "lt09": sum(1 for s in spec if s < 0.9),
            "n_ngg_rows": sum(int(r["n_off_ngg"]) for r in rows),
            "n": len(rows)}


def bulge_stats(p):
    if not p.exists():
        return None
    rows = read_tsv(p)
    probs = [max(float(r["max_prob_dna"]), float(r["max_prob_rna"]))
             for r in rows]
    return {"sites": sum(int(r["n_novel_dna"]) + int(r["n_novel_rna"])
                         for r in rows),
            "max_prob": max(probs) if probs else None}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--final-dir", default=None,
                    help="opt version dir of the combined run "
                         "(default: opt/vfinal)")
    ap.add_argument("--base-dir", default=None,
                    help="compare against this opt version dir instead of "
                         "the v2.10 baseline pair")
    ap.add_argument("--out-dir", default=None,
                    help="output dir (default: final dir)")
    args = ap.parse_args()
    final_dir = Path(args.final_dir) if args.final_dir else OPT / "vfinal"
    base_dir = Path(args.base_dir) if args.base_dir else None
    out_dir = Path(args.out_dir) if args.out_dir else final_dir

    old_rows = (read_tsv(base_dir / "guides_selected.tsv") if base_dir
                else load_baseline_guides())
    new_rows = read_tsv(final_dir / "guides_selected.tsv")
    old = {(r["candidate"], int(r["guide_no"])): r for r in old_rows}
    new = {(r["candidate"], int(r["guide_no"])): r for r in new_rows}
    print(f"[reliability] base guides={len(old)} final guides={len(new)}",
          flush=True)

    # ---- DeepSpCas9 for the base set (same weight + context rule) ----
    from on_target_deep import deepspcas9_score
    need_ctx = [r for r in old_rows if r.get("deepspcas9", "") == ""]
    genome = load_genome(sorted({r["chrom"] for r in need_ctx})) if need_ctx else {}
    n_unscored = 0
    for k, r in old.items():
        if r.get("deepspcas9", "") != "":
            r["_deep"] = r["deepspcas9"]
            continue
        ctx = ctx30(genome, r)
        v = deepspcas9_score(ctx) if ctx else None
        if v is None:
            n_unscored += 1
        r["_deep"] = "" if v is None else round(v, 3)
    print(f"[reliability] base deepspcas9 scored={len(old) - n_unscored} "
          f"unscoreable={n_unscored}", flush=True)

    # ---- paired slot table -----------------------------------------------
    slots = []
    for k in sorted(set(old) | set(new)):
        o, n = old.get(k), new.get(k)
        if o and n:
            status = "unchanged" if o["protospacer"] == n["protospacer"] \
                else "replaced"
        else:
            status = "dropped" if o else "added"
        od = float(o["_deep"]) if o and o["_deep"] != "" else None
        nd = float(n["deepspcas9"]) if n and n.get("deepspcas9", "") != "" \
            else None
        ooff = float(o["off_max_cfd"]) if o else None
        noff = float(n["off_max_cfd"]) if n else None
        slots.append({
            "candidate": k[0], "guide_no": k[1], "status": status,
            "old_ps": o["protospacer"] if o else "",
            "new_ps": n["protospacer"] if n else "",
            "old_deepspcas9": o["_deep"] if o else "",
            "new_deepspcas9": n.get("deepspcas9", "") if n else "",
            "old_rs2": o["rs2"] if o else "", "new_rs2": n["rs2"] if n else "",
            "old_coverage": o["coverage"] if o else "",
            "new_coverage": n["coverage"] if n else "",
            "old_off_max_cfd": o["off_max_cfd"] if o else "",
            "new_off_max_cfd": n["off_max_cfd"] if n else "",
            "old_mit": o["mit_specificity"] if o else "",
            "new_mit": n["mit_specificity"] if n else "",
            "d_deepspcas9": fmt(nd - od) if (od is not None and nd is not None) else "",
            "d_off_max_cfd": fmt(noff - ooff) if (ooff is not None and noff is not None) else "",
        })
    out_dir.mkdir(parents=True, exist_ok=True)
    with open(out_dir / "reliability_guides.tsv", "w", newline="",
              encoding="utf-8") as fh:
        w = csv.DictWriter(fh, SLOT_COLS, delimiter="\t")
        w.writeheader()
        w.writerows(slots)

    # ---- aggregates -------------------------------------------------------
    replaced = [s for s in slots if s["status"] == "replaced"]
    d_scores = [float(s["d_deepspcas9"]) for s in replaced
                if s["d_deepspcas9"] != ""]
    gate_new = [float(s["new_off_max_cfd"]) for s in slots
                if s["new_off_max_cfd"] != ""]
    gate_old = [float(s["old_off_max_cfd"]) for s in slots
                if s["old_off_max_cfd"] != ""]
    fb_old = sum(1 for r in old_rows if r.get("cfd_fallback") == "yes")
    fb_new = sum(1 for r in new_rows if r.get("cfd_fallback") == "yes")
    cov_new = [float(s["new_coverage"]) for s in slots if s["new_coverage"]]
    cov_old = [float(s["old_coverage"]) for s in slots if s["old_coverage"]]
    spec_o = spec_stats((base_dir / "crisot_guide_spec.tsv") if base_dir
                        else (V3 / "crisot_guide_spec.tsv"))
    spec_n = spec_stats(final_dir / "crisot_guide_spec.tsv")
    bul_o = bulge_stats((base_dir / "bulge_summary.tsv") if base_dir
                        else (V4 / "bulge_summary.tsv"))
    bul_n = bulge_stats(final_dir / "bulge_summary.tsv")

    def num(v, nd=4):
        return "" if v is None else round(v, nd)

    summary = [
        ("guides_total", len(old), len(new), "", "36+11 基因 x 2 槽位"),
        ("replaced_slots", 0, len(replaced), "", "protospacer 相对基线更换"),
        ("deepspcas9_mean", num(mean([s["_deep"] and float(s["_deep"])
                                      for s in old.values() if s["_deep"]])),
         num(mean([float(r["deepspcas9"]) for r in new_rows
                   if r.get("deepspcas9", "") != ""])),
         "", "主 on-target 指标 (Kim 2019, 0-100)"),
        ("deepspcas9_median",
         num(median([float(s["_deep"]) for s in old.values() if s["_deep"]])),
         num(median([float(r["deepspcas9"]) for r in new_rows
                     if r.get("deepspcas9", "") != ""])), "", ""),
        ("deepspcas9_min",
         num(min(float(s["_deep"]) for s in old.values() if s["_deep"])),
         num(min(float(r["deepspcas9"]) for r in new_rows
                 if r.get("deepspcas9", "") != "")), "", ""),
        ("replaced_slots_dscore_mean", "", num(mean(d_scores)),
         "", "被更换槽位的新旧 deepspcas9 差 (新-旧)"),
        ("replaced_slots_dscore_gt0",
         "", sum(1 for d in d_scores if d > 0), "", "更换后分数提升的槽位数"),
        ("rs2_mean", num(mean([float(s["old_rs2"]) for s in slots
                               if s["old_rs2"] != ""])),
         num(mean([float(s["new_rs2"]) for s in slots if s["new_rs2"] != ""])),
         "", "legacy 启发式, 仅连续性参考"),
        ("coverage_mean", num(mean(cov_old)), num(mean(cov_new)),
         "", "异构体覆盖"),
        ("coverage_full_slots", sum(1 for c in cov_old if c == 1.0),
         sum(1 for c in cov_new if c == 1.0), "", "全覆盖槽位数"),
        ("off_max_cfd_mean", num(mean(gate_old), 4), num(mean(gate_new), 4),
         "", "脱靶最坏情形 (含共切口径)"),
        ("off_max_cfd_max", num(max(gate_old), 4), num(max(gate_new), 4),
         "", "0.6/0.7 闸门口径"),
        ("off_max_cfd_gt06", sum(1 for c in gate_old if c > 0.6),
         sum(1 for c in gate_new if c > 0.6), "", "超 0.6 闸门槽位数"),
        ("cfd_fallback_yes", fb_old, fb_new, "", "0.7 宽限轮回退槽位"),
        ("off_max_cfd_nocut_max",
         num(max(float(r["off_max_cfd_nocut"]) for r in old_rows
                 if r.get("off_max_cfd_nocut") != ""), 4),
         num(max(float(r["off_max_cfd_nocut"]) for r in new_rows
                 if r.get("off_max_cfd_nocut") != ""), 4),
         "", "残余旁系口径"),
        ("mit_specificity_mean",
         num(mean([float(s["old_mit"]) for s in slots if s["old_mit"]])),
         num(mean([float(s["new_mit"]) for s in slots if s["new_mit"]])),
         "", "MIT 视图特异性 (0-100)"),
        ("crisot_spec_mean", num(spec_o["mean"]) if spec_o else "missing",
         num(spec_n["mean"]) if spec_n else "missing",
         "", "CRISOT 视图敏感性 (top-30 口径)"),
        ("crisot_spec_min", num(spec_o["min"]) if spec_o else "missing",
         num(spec_n["min"]) if spec_n else "missing", "", ""),
        ("crisot_spec_lt09", spec_o["lt09"] if spec_o else "missing",
         spec_n["lt09"] if spec_n else "missing", "", "spec<0.9 guide 数"),
        ("bulge_novel_sites", bul_o["sites"] if bul_o else "missing",
         bul_n["sites"] if bul_n else "missing", "", "novel bulge 位点总数"),
        ("bulge_max_prob", num(bul_o["max_prob"]) if bul_o else "missing",
         num(bul_n["max_prob"]) if bul_n else "missing",
         "", "全组最大 bulge 切割概率"),
    ]
    with open(out_dir / "reliability_summary.tsv", "w", newline="",
              encoding="utf-8") as fh:
        w = csv.DictWriter(fh, ["metric", "baseline", "vfinal", "delta", "note"],
                           delimiter="\t")
        w.writeheader()
        w.writerows({"metric": m, "baseline": b, "vfinal": f,
                     "delta": d, "note": nt}
                    for m, b, f, d, nt in summary)

    print(f"[reliability] paired slots -> {out_dir / 'reliability_guides.tsv'}")
    print(f"[reliability] summary -> {out_dir / 'reliability_summary.tsv'}")
    for m, b, f, d, nt in summary:
        print(f"  {m:32s} baseline={b!s:>12s} vfinal={f!s:>12s}  {nt}")


if __name__ == "__main__":
    main()
