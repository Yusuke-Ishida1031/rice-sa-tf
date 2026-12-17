# -*- coding: utf-8 -*-
"""Iteration 2 Stage B: rebuild the 18-vector batch from iteration-2 guides.

Consumes results/09_crispr/iteration2/{guides_selected,candidate_summary,
off_targets_selected.tsv.gz} produced by iteration2_reselect.py, then:

1. design_primers (flat, flank 600) -> build_plan / primers_order /
   amplicon_primers for the 20 genes of the batch;
2. design_coknock.main   -> iteration2/coknock_4cassette/   (COK01-02);
3. design_high_assoc.main-> iteration2/high_assoc_2cassette/(SG01-05);
4. design_other_family (--skip-phasea, flank 1000) with the 11 other-family
   guides split into iteration2/other_family_high_assoc/phaseA/
   -> iteration2/other_family_high_assoc/ (SG06-16).

Usage: python modules/crispr/iteration2_phaseb.py
"""
import csv
import gzip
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

OUT = ROOT / "results" / "09_crispr" / "iteration2"
BASE = ROOT / "results" / "09_crispr"


def log(msg):
    print(f"[iteration2-phaseb] {msg}", flush=True)


def read_tsv(path, gz=False):
    op = gzip.open if gz else open
    with op(path, "rt", encoding="utf-8-sig", newline="") as fh:
        rdr = csv.DictReader(fh, delimiter="\t")
        return rdr.fieldnames, list(rdr)


def write_tsv(path, cols, rows, gz=False):
    op = gzip.open if gz else open
    with op(path, "wt", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t")
        w.writeheader()
        w.writerows(rows)


def main():
    other_phase_a = BASE / "other_family_high_assoc" / "phaseA"
    loci_other = [r["locus"] for r in read_tsv(
        other_phase_a / "candidates_input.tsv")[1]]
    log(f"other-family loci: {len(loci_other)}")

    cmd = [sys.executable, str(CRISPR_DIR / "design_primers.py"),
           "--guides-tsv", str(OUT / "guides_selected.tsv"),
           "--out-dir", str(OUT), "--flank", "600"]
    log("running design_primers (flat, flank 600)")
    subprocess.run(cmd, check=True)

    dst = OUT / "other_family_high_assoc"
    phase_a = dst / "phaseA"
    phase_a.mkdir(parents=True, exist_ok=True)
    shutil.copy2(BASE / "other_family_high_assoc" / "homologs_per_TF.tsv",
                 dst / "homologs_per_TF.tsv")
    shutil.copy2(other_phase_a / "candidates_input.tsv",
                 phase_a / "candidates_input.tsv")

    design_coknock.OUT_DIR = OUT
    log("building coknock_4cassette")
    design_coknock.main()

    design_high_assoc.OUT_DIR = OUT
    log("building high_assoc_2cassette")
    design_high_assoc.main()

    design_other_family.OUT_DIR = OUT
    old_argv = sys.argv
    sys.argv = ["design_other_family.py", "--skip-phasea", "--flank", "1000"]
    try:
        log("building other_family_high_assoc (flank 1000)")
        design_other_family.main()
    finally:
        sys.argv = old_argv

    for sub in ("coknock_4cassette", "high_assoc_2cassette",
                "other_family_high_assoc"):
        n = sum(1 for _ in open(OUT / sub / "vector_plan.tsv",
                                encoding="utf-8")) - 1
        log(f"{sub}: vector_plan.tsv {n} cassettes")


if __name__ == "__main__":
    main()
