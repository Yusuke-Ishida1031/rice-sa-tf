# -*- coding: utf-8 -*-
"""Pareto improvement report across algorithm versions (long-term metric).

Reports, for each version, the dimensions agreed as the standing review
table: DeepSpCas9 mean / worst guide activity, raw high-risk bulge guide
count (max bulge_prob >= 0.9), standard off-target violations
(off_max_cfd > 0.6), full-coverage slots, plus bulge >0.5 count and CRISOT
spec mean when available.

Gate decision statistics are reported separately from raw risk counts:
  hard_exclude candidates, manual_review candidates, pass candidates,
  and slots unfilled due to hold.  Versions without a bulge gate
  (v2.10 / vfinal) show NA -- raw risk counts are NOT gate exclusions.

Versions:
  v2.10  : baseline guides (results/09_crispr + other_family phaseA),
           bulge audit opt/v4_bulge, CRISOT opt/v3_elevation_aggregation
  vfinal : results/09_crispr/opt/vfinal
  vfinal2: results/09_crispr/opt/vfinal2 (included automatically if present)

Baseline DeepSpCas9 is computed on the fly with the same ONNX weight and
30mer context rule as design_targets (baseline guides predate the column).

Usage:
  python modules/crispr/pareto_report.py [--out results/09_crispr/opt/pareto_report.tsv]
"""
import argparse
import csv
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
CRISPR_DIR = ROOT / "modules" / "crispr"
if str(CRISPR_DIR) not in sys.path:
    sys.path.insert(0, str(CRISPR_DIR))

from reference import OUT_DIR  # noqa: E402


def read_tsv(p):
    with open(p, encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def load_baseline_guides():
    return (read_tsv(OUT_DIR / "guides_selected.tsv")
            + read_tsv(OUT_DIR / "other_family_high_assoc" / "phaseA" /
                       "guides_selected.tsv"))


def load_version(label):
    opt = OUT_DIR / "opt"
    if label == "v2.10":
        return {
            "guides": load_baseline_guides(),
            "bulge": opt / "v4_bulge" / "bulge_summary.tsv",
            "crisot": opt / "v3_elevation_aggregation" / "crisot_guide_spec.tsv",
            "dir": None,
        }
    if label == "vfinal":
        d = opt / "vfinal"
    elif label == "vfinal2":
        d = opt / "vfinal2"
        if not (d / "guides_selected.tsv").exists():
            return None
    else:
        raise SystemExit(f"unknown version label {label}")
    return {
        "guides": read_tsv(d / "guides_selected.tsv"),
        "bulge": d / "bulge_summary.tsv",
        "crisot": d / "crisot_guide_spec.tsv",
        "dir": d,
    }


def compute_metrics(cfg):
    guides = cfg["guides"]
    rows = [r for r in guides]
    n = len(rows)
    deep = []
    for r in rows:
        v = r.get("deepspcas9", "")
        if v != "":
            deep.append(float(v))
    if len(deep) < n:
        # baseline: score with the same DeepSpCas9 ONNX weight/context rule
        from on_target_deep import deepspcas9_score
        from reference import load_genome
        from reliability_compare import ctx30
        chroms = sorted({r["chrom"] for r in rows})
        genome = load_genome(chroms)
        deep = []
        for r in rows:
            ctx = ctx30(genome, r)
            v = deepspcas9_score(ctx) if ctx else None
            if v is not None:
                deep.append(float(v))
    off = [float(r["off_max_cfd"]) for r in rows if r.get("off_max_cfd", "") != ""]
    cov = [float(r["coverage"]) for r in rows if r.get("coverage", "") != ""]
    fb = sum(1 for r in rows if r.get("cfd_fallback") == "yes")
    out = {
        "n_guides": n,
        "deepspcas9_mean": round(sum(deep) / len(deep), 2) if deep else None,
        "deepspcas9_min": round(min(deep), 2) if deep else None,
        "high_risk_bulge_guides": None,
        "bulge_gt05_guides": None,
        "off_max_cfd_violations_gt06": sum(1 for c in off if c > 0.6),
        "cfd_fallback_yes": fb,
        "full_coverage_slots": sum(1 for c in cov if c == 1.0),
        "coverage_mean": round(sum(cov) / len(cov), 4) if cov else None,
        "crisot_spec_mean": None,
        "gate_hard_exclude_candidates": None,
        "gate_manual_review_candidates": None,
        "gate_pass_candidates": None,
        "gate_unfilled_slots_due_to_hold": None,
    }
    bp = cfg["bulge"]
    if bp.exists():
        b = read_tsv(bp)
        mx = [max(float(r["max_prob_dna"]), float(r["max_prob_rna"])) for r in b]
        out["high_risk_bulge_guides"] = sum(1 for x in mx if x >= 0.9)
        out["bulge_gt05_guides"] = sum(1 for x in mx if x > 0.5)
    cp = cfg["crisot"]
    if cp.exists():
        c = read_tsv(cp)
        out["crisot_spec_mean"] = round(
            sum(float(r["crisot_spec"]) for r in c) / len(c), 4)
    d = cfg.get("dir")
    if d is not None:
        trail = d / "bulge_gate_decisions.tsv"
        if trail.exists():
            t = read_tsv(trail)
            uniq = {}
            for r in t:
                key = (r["locus"], r["protospacer"])
                uniq[key] = r["gate"]
            out["gate_hard_exclude_candidates"] = sum(
                1 for v in uniq.values() if v == "excluded")
            out["gate_manual_review_candidates"] = sum(
                1 for v in uniq.values() if v == "review")
            out["gate_pass_candidates"] = sum(
                1 for v in uniq.values() if v == "pass")
        slots = d / "gate_slot_summary.tsv"
        if slots.exists():
            s = read_tsv(slots)
            out["gate_unfilled_slots_due_to_hold"] = sum(
                int(r.get("slots_unfilled_due_to_hold") or 0) for r in s)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=str(OUT_DIR / "opt" / "pareto_report.tsv"))
    args = ap.parse_args()

    labels = ["v2.10", "vfinal"]
    if (OUT_DIR / "opt" / "vfinal2" / "guides_selected.tsv").exists():
        labels.append("vfinal2")
    cfgs = {lab: load_version(lab) for lab in labels}
    metrics = {lab: compute_metrics(cfgs[lab]) for lab in labels}

    keys = [
        ("deepspcas9_mean", "DeepSpCas9 mean (0-100)"),
        ("deepspcas9_min", "worst guide DeepSpCas9 (min)"),
        ("high_risk_bulge_guides", "raw high-risk bulge guides (>=0.9)"),
        ("bulge_gt05_guides", "raw bulge guides (>0.5)"),
        ("gate_hard_exclude_candidates", "gate hard_exclude candidates"),
        ("gate_manual_review_candidates", "gate manual_review candidates"),
        ("gate_pass_candidates", "gate pass candidates"),
        ("gate_unfilled_slots_due_to_hold", "slots unfilled due to hold"),
        ("off_max_cfd_violations_gt06", "standard off-target violations (>0.6)"),
        ("cfd_fallback_yes", "CFD fallback slots (0.7 tier)"),
        ("full_coverage_slots", "full isoform coverage slots"),
        ("coverage_mean", "coverage mean"),
        ("crisot_spec_mean", "CRISOT spec mean (top-30 view)"),
        ("n_guides", "guides"),
    ]
    lines = ["Pareto improvement report", "=" * 60]
    header = f"{'metric':42s} " + " ".join(f"{lab:>10s}" for lab in labels)
    lines.append(header)
    for key, desc in keys:
        vals = []
        for lab in labels:
            v = metrics[lab][key]
            vals.append("NA" if v is None else str(v))
        lines.append(f"{desc:42s} " + " ".join(f"{v:>10s}" for v in vals))
    text = "\n".join(lines) + "\n"
    print(text)

    with open(args.out, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["metric"] + labels + ["note"])
        for key, desc in keys:
            w.writerow([key] + [metrics[lab][key] if metrics[lab][key]
                                is not None else "NA" for lab in labels]
                       + [desc])
    print(f"[pareto] -> {args.out}")


if __name__ == "__main__":
    main()
