# -*- coding: utf-8 -*-
"""Run one deterministic slice of the full vfinal3_revision1 Phase A (47 genes).

Identical scientific parameters to vfinal3 (cov_mode=prefer, ot_key=deepspcas9,
bulge_gate 0.9/0.5/0.8, OFF_MAX 0.6/0.7, MIN_CUT_SPACING=50); two additions:
  1) internal BsaI-site hard filter (bsai_filter.py, promoted to Phase A);
  2) pinned replacement slots for the 6 user-approved guide replacements
     (validated against every hard gate inside run_design; a failed pin
     leaves its slot empty and is written to pin_validation.tsv).
"""
import argparse
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "modules" / "crispr"))
from design_iterations import load_all_candidates  # noqa: E402
from design_targets import run_design  # noqa: E402

# 6 user-approved guide replacements (manual review decision, 2026-12).
# Each one is re-validated from scratch inside run_design; approval does not
# bypass any hard gate.
PIN_GUIDES = {
    "LOC_Os09g25070": {2: "CCATTGGTACCCATCCTTCA"},
    "LOC_Os01g53040": {2: "TCAAAGGCTCACCCTTTCCA"},
    "LOC_Os03g08460": {1: "TGAGCCTCGCGCCCTTGCCG"},
    "LOC_Os09g24820": {2: "TGGTGCCGCGACATCGGCGT"},
    "LOC_Os07g40570": {2: "CTGGATAGACCTACTGATGA"},
    "LOC_Os08g43090": {2: "TGTCAACTGTGCTGAGAGTG"},
}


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
        pins = {k: v for k, v in PIN_GUIDES.items() if k in want}
    else:
        part = cands[args.part::args.nparts]
        want = {c[0] for c in part}
        pins = {k: v for k, v in PIN_GUIDES.items() if k in want}
    print(f"[vfinal3_revision1 part {args.part}/{args.nparts}] "
          f"genes={len(part)} pinned={sorted(pins)}", flush=True)
    run_design(part, members, paralogs, args.out_dir, cov_mode="prefer",
               ot_key="deepspcas9", bulge_gate=True, bulge_hard_prob=0.9,
               bulge_med_prob=0.5, bulge_fold_min=0.8,
               full_candidates=cands, pin_guides=pins)


if __name__ == "__main__":
    main()
