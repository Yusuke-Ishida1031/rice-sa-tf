# -*- coding: utf-8 -*-
"""Candidate-level CRISOT specificity analysis (iteration-3 enhancement).

For a candidate guide table (e.g. LOC_Os07g44950_candidate_screen.tsv), run
the official CRISOT-Score / CRISOT-Spec on each candidate's top-30 off-target
view (same top-30 view / NGG-only caliber as crisot_score.py).  Two modes:

  --mode exact  (default): exhaustive genome-wide scan_exact, filter the
                intended on-target, take the top-30 by CFD -- matches the
                caliber of the selected-guide CRISOT layer exactly, but
                slower (use for a shortlist).
  --mode search          : fast seed-index search top-30 (screen-level; can
                miss seed-mismatch sites, use for large candidate pools).

Output columns: crisot_on_score, crisot_spec, crisot_poff, n_off_ngg,
n_off_total, top_off_max_cfd.

This is an analysis layer for Stage-2 ranking / manual review; it does not
re-select guides.  Requires the official CRISOT clone at work/crisot/CRISOT
(or --crisot-dir).

Usage:
  python modules/crispr/candidate_crisot_screen.py \
      --candidates-tsv results/09_crispr/opt/vfinal_risk_audit/LOC_Os07g44950_candidate_screen.tsv \
      --out results/09_crispr/opt/vfinal_risk_audit/LOC_Os07g44950_candidate_crisot.tsv
"""
import argparse
import csv
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
CRISPR_DIR = ROOT / "modules" / "crispr"
if str(CRISPR_DIR) not in sys.path:
    sys.path.insert(0, str(CRISPR_DIR))

from crisot_score import DEFAULT_CRISOT_DIR, load_crisot  # noqa: E402
from off_target import OffTargetIndex  # noqa: E402
from reference import load_genome, load_transcripts  # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--candidates-tsv", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--crisot-dir", default=str(DEFAULT_CRISOT_DIR))
    ap.add_argument("--max-off", type=int, default=30)
    ap.add_argument("--mode", choices=["exact", "search"], default="exact",
                    help="exact = scan_exact top-30 (matches CRISOT layer); "
                         "search = fast seed-index top-30 (screen-level)")
    args = ap.parse_args()

    with open(args.candidates_tsv, encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    tx_all = load_transcripts()
    chroms = sorted({t.chrom for t in tx_all.values()})
    genome = load_genome(chroms)
    index = OffTargetIndex(genome)
    c = load_crisot(args.crisot_dir)

    out = []
    for i, r in enumerate(rows, 1):
        ps, pam = r["protospacer"], r["pam"]
        chrom, gs = r["chrom"], int(r["guide_start"])
        on23 = ps + pam
        if args.mode == "exact":
            all_ots = index.scan_exact(ps, 4)
            ots = [o for o in all_ots
                   if not (o["mismatches"] == 0 and o["chrom"] == chrom
                           and abs(o["guide_start"] - gs) < 20)]
            ots = ots[:args.max_off]
        else:
            ots = index.search(ps, max_mismatches=4, max_results=args.max_off)
            ots = [o for o in ots
                   if not (o["mismatches"] == 0 and o["chrom"] == chrom
                           and abs(o["guide_start"] - gs) < 20)]
        ngg, nogg, scores = [], 0, []
        for o in ots:
            off23 = o["off_protospacer"] + o["pam"]
            if "N" in off23:
                nogg += 1
                continue
            if o["pam"].endswith("GG"):
                ngg.append((o, off23))
            else:
                nogg += 1
        for o, off23 in ngg:
            scores.append(float(c.single_score_(on23, off23)))
        arr = np.array(scores) if scores else np.zeros(0)
        poff = float(c.single_aggre_(arr, out_cnt=False))
        spec = float(c.single_spec_(arr))
        on_score = float(c.single_score_(on23, on23))
        out.append({
            "locus": r.get("locus", ""), "protospacer": ps, "pam": pam,
            "chrom": chrom, "guide_start": gs, "strand": r.get("strand", ""),
            "crisot_on_score": round(on_score, 6),
            "crisot_spec": round(spec, 6),
            "crisot_poff": round(poff, 6),
            "n_off_ngg": len(ngg), "n_off_total": len(ots),
            "top_off_max_cfd": max((o["cfd"] for o in ots), default=0.0),
        })
        print(f"[cand_crisot] {i}/{len(rows)} {ps} spec={spec:.4f} "
              f"poff={poff:.6f} ngg={len(ngg)}", flush=True)

    cols = ["locus", "protospacer", "pam", "chrom", "guide_start", "strand",
            "crisot_on_score", "crisot_spec", "crisot_poff",
            "n_off_ngg", "n_off_total", "top_off_max_cfd"]
    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    with open(args.out, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t")
        w.writeheader()
        w.writerows(out)
    print(f"[cand_crisot] done -> {args.out}")


if __name__ == "__main__":
    main()
