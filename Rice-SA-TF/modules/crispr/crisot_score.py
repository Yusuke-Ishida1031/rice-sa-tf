# -*- coding: utf-8 -*-
"""Iteration 3 (#3 off-target aggregation upgrade) -- CRISOT-Score /
CRISOT-Spec rescoring of the already-selected 94 guides (36 baseline
+ 11 other-family). Pure analysis layer -- no guide is re-selected, no
baseline file is touched.

Citation (corrected 2026-12-17; "CRISOTerm (Chen et al. 2020)" never existed):
  CRISOT suite: Chen Q, Chuai G, et al. "Genome-wide CRISPR off-target
  prediction and optimization using RNA-DNA interaction fingerprints."
  Nat Commun 2023;14:7521. doi:10.1038/s41467-023-42695-4.
Official code: github.com/bm2-lab/CRISOT (clone to work/crisot/CRISOT;
  override with --crisot-dir). License CC BY-NC 2.0 + PCT patent: the
  parameter file models/crisot_score_param.pkl is NOT redistributed with
  this repo (same rule as deepspcas9.onnx).

Caliber (documented in opt/v3_elevation_aggregation/README.txt):
- CRISOT-Score = per-position base-pair interaction lookup (20 spacer
  positions), linear y = a*sum + b, clipped to [0,1]. The function reads
  only the spacer, but the model was trained on NGG pairs, so only NGG
  off-target rows are scored; non-NGG rows are counted and excluded
  (their CFD ceiling is 0.259 anyway).
- CRISOT-Spec = 10 / (10 + P_off); P_off = sum over score bins of
  count * prob_weight (bins/weights shipped in the official pkl).
- Our off_targets tables are the per-guide top-30 truncated view, so Spec
  here is a table-view sensitivity score, NOT the genome-wide Spec of the
  paper (same caliber as the existing mit_specificity column).
- Golden anchors verified against the official README / example outputs:
  on==off 0.9473928688501404; pair 0.6892195294509914;
  example.csv spec 0.8296024039222938. Mismatch = hard failure.

Usage: python modules/crispr/crisot_score.py [--crisot-dir DIR]
       [--src-dir DIR] [--out-dir DIR]
  --src-dir: read guides_selected.tsv / off_targets_selected.tsv.gz from one
    opt/ version dir (e.g. opt/vfinal) instead of the baseline pair;
    --out-dir defaults to the src dir in that case (derived layers stay
    next to the version they describe).
"""
import argparse
import csv
import gzip
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
CRISPR_DIR = ROOT / "modules" / "crispr"
if str(CRISPR_DIR) not in sys.path:
    sys.path.insert(0, str(CRISPR_DIR))

from reference import OUT_DIR  # noqa: E402

BASE = OUT_DIR
OTHER_A = OUT_DIR / "other_family_high_assoc" / "phaseA"
OPT = OUT_DIR / "opt" / "v3_elevation_aggregation"
DEFAULT_CRISOT_DIR = ROOT.parent / "work" / "crisot" / "CRISOT"

ANCHOR_ON_EQ_OFF = 0.9473928688501404
ANCHOR_PAIR2 = 0.6892195294509914
ANCHOR_EXAMPLE_SPEC = 0.8296024039222938

GUIDE_COLS = ["candidate", "family", "symbol", "guide_no", "protospacer", "pam",
              "crisot_on_score", "crisot_spec", "crisot_poff",
              "n_off_ngg", "n_off_total", "mit_specificity", "off_max_cfd"]
ROW_COLS = ["candidate", "guide_no", "off_chrom", "off_guide_start",
            "off_guide_end", "off_strand", "off_protospacer", "off_pam",
            "off_23nt", "mismatches", "cfd", "crisot_score"]
CMP_COLS = ["candidate", "guide_no", "mit_spec_100", "mit_spec_01",
            "crisot_spec"]


def load_guides(src_dir=None):
    if src_dir:
        paths = [Path(src_dir) / "guides_selected.tsv"]
    else:
        paths = [BASE / "guides_selected.tsv", OTHER_A / "guides_selected.tsv"]
    rows = []
    for p in paths:
        with open(p, encoding="utf-8") as fh:
            rows.extend(csv.DictReader(fh, delimiter="\t"))
    return rows


def load_offtargets(src_dir=None):
    if src_dir:
        paths = [Path(src_dir) / "off_targets_selected.tsv.gz"]
    else:
        paths = [BASE / "off_targets_selected.tsv.gz",
                 OTHER_A / "off_targets_selected.tsv.gz"]
    rows = []
    for p in paths:
        with gzip.open(p, "rt", encoding="utf-8") as fh:
            rows.extend(csv.DictReader(fh, delimiter="\t"))
    return rows


def load_crisot(crisot_dir):
    """Import the official crisot_modules from the clone and self-check."""
    crisot_dir = Path(crisot_dir).resolve()
    mod_py = crisot_dir / "crisot_modules.py"
    if not mod_py.exists():
        raise SystemExit(
            f"CRISOT clone not found at {crisot_dir}\n"
            "  git clone --depth 1 https://github.com/bm2-lab/CRISOT.git "
            "work/crisot/CRISOT   (from the repo root)  "
            "or pass --crisot-dir")
    if str(crisot_dir) not in sys.path:
        sys.path.insert(0, str(crisot_dir))
    import crisot_modules as cm  # official implementation, param pkl on import
    c = cm.CRISOT(cm.param_df, None)
    self_check(c, crisot_dir)
    return c


def self_check(c, crisot_dir):
    """Golden anchors from the official README + example spec output."""
    a = float(c.single_score_("GAGTCCGAGCAGAAGAAGAANGG",
                              "GAGTCCGAGCAGAAGAAGAANGG"))
    b = float(c.single_score_("GAGTCCGAGCAGAAGAAGAANGG",
                              "GAGTCCGAGGAGAAGACGAAGGG"))
    import pandas as pd
    ex = pd.read_csv(Path(crisot_dir) / "example" / "example.csv")
    s = float(c.spec(data_df=ex))
    for name, got, want in (("on==off", a, ANCHOR_ON_EQ_OFF),
                            ("pair2", b, ANCHOR_PAIR2),
                            ("example spec", s, ANCHOR_EXAMPLE_SPEC)):
        if abs(got - want) > 1e-12:
            raise SystemExit(f"CRISOT anchor mismatch [{name}]: "
                             f"got {got!r}, expected {want!r}")
    print(f"[crisot self-check] 3/3 anchors exact "
          f"(on==off, pair2, example spec={s:.16f})")


def score_guides(c, guides, off_rows):
    """Per-guide CRISOT on-score / Spec + per-NGG-row scores."""
    by_guide = {}
    for r in off_rows:
        by_guide.setdefault((r["candidate"], r["protospacer"], r["pam"]),
                            []).append(r)
    guide_out, row_out, cmp_out = [], [], []
    for g in guides:
        on23 = g["protospacer"] + g["pam"]
        if len(on23) != 23 or not g["pam"].endswith("GG"):
            raise SystemExit(
                f"on-target not 23nt NGG: {g['candidate']} "
                f"{g['protospacer']}+{g['pam']} (CRISOT caliber)")
        rows = by_guide.get((g["candidate"], g["protospacer"], g["pam"]), [])
        ngg, nogg, scores = [], 0, []
        for r in rows:
            off23 = r["off_protospacer"] + r["off_pam"]
            if "N" in off23:
                raise SystemExit(
                    f"N in off-target 23mer, unexpected from scan_exact: "
                    f"{g['candidate']} {r['off_chrom']}:{r['off_guide_start']}")
            if r["off_pam"].endswith("GG"):
                ngg.append((r, off23))
            else:
                nogg += 1
        for r, off23 in ngg:
            scores.append(float(c.single_score_(on23, off23)))
        score_arr = np.array(scores) if scores else np.zeros(0)
        poff = float(c.single_aggre_(score_arr, out_cnt=False))
        spec = float(c.single_spec_(score_arr))
        on_score = float(c.single_score_(on23, on23))
        guide_out.append({
            "candidate": g["candidate"], "family": g["family"],
            "symbol": g["symbol"], "guide_no": g["guide_no"],
            "protospacer": g["protospacer"], "pam": g["pam"],
            "crisot_on_score": round(on_score, 6),
            "crisot_spec": round(spec, 6),
            "crisot_poff": round(poff, 6),
            "n_off_ngg": len(ngg), "n_off_total": len(rows),
            "mit_specificity": g["mit_specificity"],
            "off_max_cfd": g["off_max_cfd"],
        })
        cmp_out.append({
            "candidate": g["candidate"], "guide_no": g["guide_no"],
            "mit_spec_100": g["mit_specificity"],
            "mit_spec_01": round(float(g["mit_specificity"]) / 100.0, 6),
            "crisot_spec": round(spec, 6),
        })
        for (r, off23), s in zip(ngg, scores):
            row_out.append({
                "candidate": g["candidate"], "guide_no": g["guide_no"],
                "off_chrom": r["off_chrom"],
                "off_guide_start": r["off_guide_start"],
                "off_guide_end": r["off_guide_end"],
                "off_strand": r["off_strand"],
                "off_protospacer": r["off_protospacer"],
                "off_pam": r["off_pam"], "off_23nt": off23,
                "mismatches": r["mismatches"], "cfd": r["cfd"],
                "crisot_score": round(s, 6),
            })
    return guide_out, row_out, cmp_out


def write_tsv(path, cols, rows):
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t")
        w.writeheader()
        w.writerows(rows)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--crisot-dir", default=str(DEFAULT_CRISOT_DIR))
    ap.add_argument("--src-dir", default=None,
                    help="opt version dir with guides_selected.tsv + "
                         "off_targets_selected.tsv.gz (default: baseline pair)")
    ap.add_argument("--out-dir", default=None,
                    help="output dir (default: src dir if --src-dir, else v3 dir)")
    args = ap.parse_args()

    guides = load_guides(args.src_dir)
    off_rows = load_offtargets(args.src_dir)
    print(f"[crisot_score] src={args.src_dir or 'baseline'} "
          f"guides={len(guides)} off-target rows={len(off_rows)}", flush=True)
    c = load_crisot(args.crisot_dir)
    guide_out, row_out, cmp_out = score_guides(c, guides, off_rows)

    out = Path(args.out_dir) if args.out_dir else (
        Path(args.src_dir) if args.src_dir else OPT)
    out.mkdir(parents=True, exist_ok=True)
    write_tsv(out / "crisot_guide_spec.tsv", GUIDE_COLS, guide_out)
    write_tsv(out / "crisot_offtarget_scores.tsv", ROW_COLS, row_out)
    write_tsv(out / "comparison_vs_mit.tsv", CMP_COLS, cmp_out)

    import pandas as pd
    mit = pd.Series([r["mit_spec_01"] for r in cmp_out])
    crs = pd.Series([r["crisot_spec"] for r in cmp_out])
    rho = mit.corr(crs, method="spearman")
    n0 = sum(1 for r in guide_out if r["n_off_ngg"] == 0)
    print(f"[crisot_score] rows scored (NGG)={len(row_out)} "
          f"guides with 0 NGG off-target rows={n0}")
    print(f"[crisot_score] Spearman(mit_spec/100, crisot_spec) = {rho:.4f}")
    top_old = max(cmp_out, key=lambda r: float(r["mit_spec_01"]))
    top_new = max(cmp_out, key=lambda r: float(r["crisot_spec"]))
    print(f"[crisot_score] top by MIT  : {top_old['candidate']} "
          f"g{top_old['guide_no']} mit={top_old['mit_spec_01']}")
    print(f"[crisot_score] top by CRISOT: {top_new['candidate']} "
          f"g{top_new['guide_no']} spec={top_new['crisot_spec']}")
    print(f"[crisot_score] done -> {out}")


if __name__ == "__main__":
    main()
