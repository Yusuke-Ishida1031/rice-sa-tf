# -*- coding: utf-8 -*-
"""Run one deterministic slice of the full vfinal3 Phase A (47 genes)."""
import argparse
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "modules" / "crispr"))
from design_iterations import load_all_candidates  # noqa: E402
from design_targets import run_design  # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--part", type=int, required=True)
    ap.add_argument("--nparts", type=int, default=4)
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--loci", default="",
                    help="comma-separated locus list override (targeted rerun)")
    args = ap.parse_args()
    cands, members, paralogs = load_all_candidates()
    cands = sorted(cands, key=lambda x: x[0])
    if args.loci:
        want = set(args.loci.split(","))
        part = [c for c in cands if c[0] in want]
    else:
        part = cands[args.part::args.nparts]
    print(f"[vfinal3 part {args.part}/{args.nparts}] genes={len(part)}", flush=True)
    run_design(part, members, paralogs, args.out_dir, cov_mode="prefer",
               ot_key="deepspcas9", bulge_gate=True, bulge_hard_prob=0.9,
               bulge_med_prob=0.5, bulge_fold_min=0.8,
               full_candidates=cands)


if __name__ == "__main__":
    main()
