# -*- coding: utf-8 -*-
"""Vector comparison between two iterations of the delivered batch.

Reads the per-vector tables of results/09_crispr (iteration 1 baseline) or
results/09_crispr/iterationN and writes <new>/vector_comparison.tsv:

    vector_id, genes, n_cassettes,
    old/new max_off_cfd (incl. co-cut), old/new max_off_cfd_nocut,
    old/new min RS2, changed cassettes, digest enzyme

Usage:
    python work/compare_iteration2.py                 # 1 vs 2
    python work/compare_iteration2.py --prev 2 --new 3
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
    ap.add_argument("--prev", type=int, default=1)
    ap.add_argument("--new", type=int, default=2)
    args = ap.parse_args()
    old_dir, new_dir = iter_dir(args.prev), iter_dir(args.new)

    out = []
    for sub in SUB:
        old_sum = {r["vector_id"]: r for r in rows(old_dir / sub / "vector_summary.tsv")}
        new_sum = {r["vector_id"]: r for r in rows(new_dir / sub / "vector_summary.tsv")}
        old_plan = {}
        for r in rows(old_dir / sub / "vector_plan.tsv"):
            old_plan.setdefault(r["vector_id"], []).append(r)
        new_plan = {}
        for r in rows(new_dir / sub / "vector_plan.tsv"):
            new_plan.setdefault(r["vector_id"], []).append(r)
        for vid in new_sum:
            o, n = old_sum[vid], new_sum[vid]
            op = {r["cassette_no"]: r for r in old_plan[vid]}
            np_ = {r["cassette_no"]: r for r in new_plan[vid]}
            changed = [
                f"c{c}:{op[c]['protospacer']}->{np_[c]['protospacer']}"
                for c in np_ if op[c]["protospacer"] != np_[c]["protospacer"]]
            out.append({
                "vector_id": vid, "genes": n["genes"],
                "n_cassettes": n["n_cassettes"],
                "old_max_off_cfd": o["max_off_cfd"],
                "new_max_off_cfd": n["max_off_cfd"],
                "old_max_off_cfd_nocut": o["max_off_cfd_nocut"],
                "new_max_off_cfd_nocut": n["max_off_cfd_nocut"],
                "old_min_rs2": "%.4f" % min(float(r["rs2"]) for r in old_plan[vid]),
                "new_min_rs2": "%.4f" % min(float(r["rs2"]) for r in new_plan[vid]),
                "old_digest": o["digest_enzyme"], "new_digest": n["digest_enzyme"],
                "changed_cassettes": ";".join(changed) if changed else "",
            })

    path = new_dir / "vector_comparison.tsv"
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, list(out[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(out)
    changed = sum(1 for r in out if r["changed_cassettes"])
    print(f"{len(out)} vectors, {changed} with changed cassettes "
          f"(iteration {args.prev} -> {args.new}) -> {path}")
    for r in out:
        if r["changed_cassettes"]:
            print(f"  {r['vector_id']} {r['genes']}: "
                  f"CFD {r['old_max_off_cfd']}->{r['new_max_off_cfd']}, "
                  f"minRS2 {r['old_min_rs2']}->{r['new_min_rs2']}")


if __name__ == "__main__":
    main()
