# -*- coding: utf-8 -*-
"""Stage B rebuild for an iteration directory (default: iteration 2).

Consumes <iter>/{guides_selected,candidate_summary,off_targets_selected.tsv.gz}
plus <iter>/other_family_high_assoc/phaseA/ (written by the reselection
script), then:

1. design_primers (flat, flank 600) -> build_plan / primers_order /
   amplicon_primers for the 36 candidates;
2. design_coknock.main   -> <iter>/coknock_4cassette/   (COK01-02);
3. design_high_assoc.main-> <iter>/high_assoc_2cassette/(SG01-05);
4. design_other_family (--skip-phasea, flank 1000) -> <iter>/other_family_high_assoc/
   (SG06-16).

Usage:
    python modules/crispr/iteration2_phaseb.py            # iteration 2
    python modules/crispr/iteration2_phaseb.py --iteration 3
"""
import argparse
import shutil
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
CRISPR_DIR = ROOT / "modules" / "crispr"
sys.path.insert(0, str(CRISPR_DIR))

import design_coknock  # noqa: E402
import design_high_assoc  # noqa: E402
import design_other_family  # noqa: E402

BASE = ROOT / "results" / "09_crispr"


def log(msg):
    print(f"[phaseb] {msg}", flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--iteration", type=int, default=2)
    args = ap.parse_args()
    out = BASE / f"iteration{args.iteration}"

    cmd = [sys.executable, str(CRISPR_DIR / "design_primers.py"),
           "--guides-tsv", str(out / "guides_selected.tsv"),
           "--out-dir", str(out), "--flank", "600"]
    log(f"running design_primers (flat, flank 600) for {out}")
    subprocess.run(cmd, check=True)

    dst = out / "other_family_high_assoc"
    dst.mkdir(parents=True, exist_ok=True)
    shutil.copy2(BASE / "other_family_high_assoc" / "homologs_per_TF.tsv",
                 dst / "homologs_per_TF.tsv")
    shutil.copy2(BASE / "other_family_high_assoc" / "phaseA" / "candidates_input.tsv",
                 dst / "phaseA" / "candidates_input.tsv")

    design_coknock.OUT_DIR = out
    log("building coknock_4cassette")
    design_coknock.main()

    design_high_assoc.OUT_DIR = out
    log("building high_assoc_2cassette")
    design_high_assoc.main()

    design_other_family.OUT_DIR = out
    old_argv = sys.argv
    sys.argv = ["design_other_family.py", "--skip-phasea", "--flank", "1000"]
    try:
        log("building other_family_high_assoc (flank 1000)")
        design_other_family.main()
    finally:
        sys.argv = old_argv

    for sub in ("coknock_4cassette", "high_assoc_2cassette",
                "other_family_high_assoc"):
        n = sum(1 for _ in open(out / sub / "vector_plan.tsv",
                                encoding="utf-8")) - 1
        log(f"{sub}: vector_plan.tsv {n} cassettes")


if __name__ == "__main__":
    main()
