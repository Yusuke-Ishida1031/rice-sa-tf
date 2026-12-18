# -*- coding: utf-8 -*-
"""Multi-iteration vector comparison for the delivered batch.

Reads every requested iteration (1 = results/09_crispr baseline, N>=2 =
results/09_crispr/iterationN) and writes
<last>/vector_comparison_<iters joined by _>.tsv with one row per vector.

Usage:
    python work/compare_history.py --iterations 1 2 3 4 5
"""
import argparse
import csv
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
BASE = ROOT / "results" / "09_crispr"
SUB = ["coknock_4cassette", "high_assoc_2cassette", "other_family_high_assoc"]


def rows(path):
    with open(path, encoding="utf-8-sig", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def iter_dir(n):
    return BASE if n == 1 else BASE / f"iteration{n}"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--iterations", type=int, nargs="+", required=True)
    args = ap.parse_args()
    its = args.iterations
    per_iter = {}
    order = []
    genes = {}
    for n in its:
        d = iter_dir(n)
        per_iter[n] = {}
        for sub in SUB:
            for r in rows(d / sub / "vector_summary.tsv"):
                vid = r["vector_id"]
                if vid not in genes:
                    order.append(vid)
                    genes[vid] = r["genes"]
                plan = [p for p in rows(d / sub / "vector_plan.tsv")
                        if p["vector_id"] == vid]
                per_iter[n][vid] = (r, plan)

    cols = ["vector_id", "genes"]
    for n in its:
        cols += [f"max_cfd_it{n}", f"nocut_it{n}", f"min_rs2_it{n}"]
        if n >= 3:
            cols.append(f"digest_it{n}")
    out = []
    for vid in order:
        row = {"vector_id": vid, "genes": genes[vid]}
        for n in its:
            s, plan = per_iter[n][vid]
            row[f"max_cfd_it{n}"] = s["max_off_cfd"]
            row[f"nocut_it{n}"] = s["max_off_cfd_nocut"]
            row[f"min_rs2_it{n}"] = "%.4f" % min(
                float(p["rs2"]) for p in plan)
            if n >= 3:
                row[f"digest_it{n}"] = s["digest_enzyme"]
        out.append(row)

    dst = iter_dir(its[-1]) / (
        "vector_comparison_" + "_".join(str(n) for n in its) + ".tsv")
    with open(dst, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t")
        w.writeheader()
        w.writerows(out)
    print(f"{len(out)} vectors x {len(its)} iterations -> {dst}")


if __name__ == "__main__":
    main()
