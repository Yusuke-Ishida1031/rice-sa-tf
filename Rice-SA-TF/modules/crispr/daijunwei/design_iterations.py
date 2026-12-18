# -*- coding: utf-8 -*-
"""Algorithm-iteration runner: rerun Phase A for all 47 candidate genes
(36 Top3-family baseline + 11 other-family) under a variant configuration,
writing results to a versioned directory under results/09_crispr/opt/ so the
v2.10 baseline outputs are never overwritten, plus an old-vs-new comparison
report.

Iterations (see NOTICE in each opt/ directory):
  iter1  cov_mode="prefer"  ot_key="rs2"          -> opt/v1_isoform_constraint
  iter2  cov_mode="off"     ot_key="deepspcas9"   -> opt/v2_deepspcas9
  final  cov_mode="prefer"  ot_key="deepspcas9"   -> opt/vfinal
  final2 cov_mode="prefer"  ot_key="deepspcas9" + bulge_gate=True
         (provisional thresholds 0.9 / 0.5 / fold_min 0.8) -> opt/vfinal2
         (deferred: do NOT run until the gate rules are approved)

Usage: python modules/crispr/design_iterations.py --iter 1|2|final|final2
"""
import argparse
import csv
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
CRISPR_DIR = ROOT / "modules" / "crispr"
sys.path.insert(0, str(CRISPR_DIR))

from design_targets import run_design  # noqa: E402
from reference import OUT_DIR  # noqa: E402

BASE = OUT_DIR
OTHER = OUT_DIR / "other_family_high_assoc"
OTHER_A = OTHER / "phaseA"
OPT = OUT_DIR / "opt"

ITERATIONS = {
    "1": ("v1_isoform_constraint", dict(cov_mode="prefer", ot_key="rs2")),
    "2": ("v2_deepspcas9", dict(cov_mode="off", ot_key="deepspcas9")),
    "final": ("vfinal", dict(cov_mode="prefer", ot_key="deepspcas9")),
    "final2": ("vfinal2", dict(
        cov_mode="prefer", ot_key="deepspcas9", bulge_gate=True,
        bulge_hard_prob=0.9, bulge_med_prob=0.5, bulge_fold_min=0.8)),
}


def load_all_candidates():
    """36 Top3-family baseline candidates + 11 other-family candidates."""
    from design_targets import (
        load_candidates, load_candidate_tsv, load_homolog_tsv,
        load_paralog_map, load_phenotype_members,
    )
    base_candidates = load_candidates()
    members = load_phenotype_members()
    paralogs = load_paralog_map()
    cand2, mem2 = load_candidate_tsv(OTHER_A / "candidates_input.tsv")
    hom2 = load_homolog_tsv(OTHER / "homologs_per_TF.tsv")
    members.update(mem2)
    paralogs.update(hom2)
    candidates = base_candidates + cand2
    return candidates, members, paralogs


def compare(old_files, new_file, report_path, iter_label):
    """Per-guide old-vs-new comparison across the 47-gene union."""
    def load(p):
        with open(p, encoding="utf-8") as fh:
            return list(csv.DictReader(fh, delimiter="\t"))

    old = {}
    for p in old_files:
        if p.exists():
            for r in load(p):
                old[(r["candidate"], int(r["guide_no"]))] = r
    new_rows = load(new_file)
    new = {(r["candidate"], int(r["guide_no"])): r for r in new_rows}
    rows, changed = [], 0
    for key in sorted(set(old) | set(new)):
        o, n = old.get(key), new.get(key)
        gid = f"{key[0]} g{key[1]}"
        if o and not n:
            rows.append({"guide": gid, "status": "dropped",
                         "old_ps": o["protospacer"], "new_ps": "",
                         "old_cov": o["coverage"], "new_cov": "",
                         "old_rank": o["place_rank"], "new_rank": "",
                         "old_ot": o.get("rs2"), "new_ot": "",
                         "old_off": o["off_max_cfd"], "new_off": ""})
            changed += 1
        elif n and not o:
            rows.append({"guide": gid, "status": "added",
                         "old_ps": "", "new_ps": n["protospacer"],
                         "old_cov": "", "new_cov": n["coverage"],
                         "old_rank": "", "new_rank": n["place_rank"],
                         "old_ot": "", "new_ot": n.get("rs2"),
                         "old_off": "", "new_off": n["off_max_cfd"]})
            changed += 1
        elif o["protospacer"] != n["protospacer"] or o["pam"] != n["pam"]:
            rows.append({"guide": gid, "status": "replaced",
                         "old_ps": o["protospacer"], "new_ps": n["protospacer"],
                         "old_cov": o["coverage"], "new_cov": n["coverage"],
                         "old_rank": o["place_rank"], "new_rank": n["place_rank"],
                         "old_ot": o.get("rs2"), "new_ot": n.get("rs2"),
                         "old_off": o["off_max_cfd"], "new_off": n["off_max_cfd"]})
            changed += 1
        else:
            rows.append({"guide": gid, "status": "unchanged",
                         "old_ps": o["protospacer"], "new_ps": n["protospacer"],
                         "old_cov": o["coverage"], "new_cov": n["coverage"],
                         "old_rank": o["place_rank"], "new_rank": n["place_rank"],
                         "old_ot": o.get("rs2"), "new_ot": n.get("rs2"),
                         "old_off": o["off_max_cfd"], "new_off": n["off_max_cfd"]})
    cols = ["guide", "status", "old_ps", "new_ps", "old_cov", "new_cov",
            "old_rank", "new_rank", "old_ot", "new_ot", "old_off", "new_off"]
    with open(report_path, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    n_old, n_new = len(old), len(new)
    print(f"[compare {iter_label}] guides old={n_old} new={n_new} "
          f"changed={changed} unchanged={n_old + n_new - 2 * changed}")
    return changed


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--iter", required=True, choices=sorted(ITERATIONS))
    args = ap.parse_args()
    name, cfg = ITERATIONS[args.iter]
    out_dir = OPT / name
    candidates, members, paralogs = load_all_candidates()
    print(f"[design_iterations] {len(candidates)} candidates -> {out_dir} "
          f"({cfg})", flush=True)
    run_design(candidates, members, paralogs, out_dir, **cfg)

    # ---- comparison vs current baseline (36 + 11 guides) ----------------
    old_files = [BASE / "guides_selected.tsv", OTHER_A / "guides_selected.tsv"]
    changed = compare(old_files, out_dir / "guides_selected.tsv",
                      out_dir / "comparison_vs_baseline.tsv", args.iter)
    # ---- short README distinguishing the iteration ----------------------
    note = {
        "1": ("v1_isoform_constraint: cov_mode=prefer -- within the same "
              "placement tier, guides cutting every annotated isoform's CDS "
              "rank before partial ones; RS2 ranking otherwise unchanged."),
        "2": ("v2_deepspcas9: ot_key=deepspcas9 -- DeepSpCas9 (Kim 2019) "
              "replaces RS2 as the on-target ranking column; coverage "
              "handling unchanged (v2.10 legacy)."),
        "final": ("vfinal: cov_mode=prefer + ot_key=deepspcas9 -- combined "
                  "isoform-coverage preference and DeepSpCas9 ranking."),
        "final2": ("vfinal2: vfinal + Stage-1 bulge safety gate -- "
                   "hard_exclude/manual_review candidates are held out of "
                   "automatic selection; only pass candidates are ranked by "
                   "DeepSpCas9. Thresholds are provisional (0.9/0.5/0.8)."),
    }[args.iter]
    with open(out_dir / "README.txt", "w", encoding="utf-8", newline="\n") as fh:
        fh.write("迭代版本说明 (iteration note)\n")
        fh.write(f"iteration: {args.iter} -> {name}\n")
        fh.write(f"config: {cfg}\n")
        fh.write(f"{note}\n")
        fh.write("基线结果未被覆盖：baseline = results/09_crispr/ 与 "
                 "other_family_high_assoc/phaseA/（v2.10_20261204 口径）。\n")
        fh.write(f"对比报告: comparison_vs_baseline.tsv ({changed} guides changed)\n")
    print(f"[design_iterations] done: {out_dir}")


if __name__ == "__main__":
    main()
