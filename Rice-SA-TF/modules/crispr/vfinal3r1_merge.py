# -*- coding: utf-8 -*-
"""Merge parallel vfinal3_revision1 Phase A part outputs into opt/vfinal3_revision1.

Same logic as vfinal3_merge.py (each part runs run_design with
full_candidates=all 47 so co-cut partners and host_is_candidate match a full
run; part_cocut overrides the LOC_Os03g20310 <-> LOC_Os07g48820 redundancy
pair which falls in different slices).
"""
import csv
import gzip
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results" / "09_crispr" / "opt"
PARTS = BASE / "vfinal3_revision1_parts"
OUT = BASE / "vfinal3_revision1"


def read_tsv(p):
    with open(p, encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def read_gz(p):
    with gzip.open(p, "rt", encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def write_tsv(p, cols, rows):
    with open(p, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t")
        w.writeheader()
        w.writerows(rows)


def write_gz(p, cols, rows):
    with gzip.open(p, "wt", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t")
        w.writeheader()
        w.writerows(rows)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    part_dirs = sorted([d for d in PARTS.glob("part*") if d.is_dir()])
    if not part_dirs:
        raise SystemExit("no part dirs")
    print("parts:", [d.name for d in part_dirs])
    cocut_dir = PARTS / "part_cocut"
    override_loci = set()
    if (cocut_dir / "candidate_summary.tsv").exists():
        override_loci = {r["candidate"]
                         for r in read_tsv(cocut_dir / "candidate_summary.tsv")}
    print("override loci:", sorted(override_loci))

    def merge(fname, read_fn, write_fn, sort_key, locus_key):
        rows, cols, over = [], None, []
        for d in part_dirs:
            p = d / fname
            if not p.exists():
                continue
            rr = read_fn(p)
            if cols is None and rr:
                cols = list(rr[0].keys())
            if d.name == "part_cocut":
                over.extend(rr)
            else:
                rows.extend(rr)
        if over:
            rows = [r for r in rows if locus_key(r) not in override_loci]
            rows.extend(over)
        if cols:
            rows.sort(key=sort_key)
            write_fn(OUT / fname, cols, rows)
            print("merged", fname, len(rows))
        return rows

    # plain TSVs
    merge("guides_selected.tsv", read_tsv, write_tsv,
          lambda r: (r["candidate"], int(r["guide_no"])),
          lambda r: r["candidate"])
    merge("candidate_summary.tsv", read_tsv, write_tsv,
          lambda r: r["candidate"], lambda r: r["candidate"])
    merge("bulge_gate_decisions.tsv", read_tsv, write_tsv,
          lambda r: (r["locus"], r["protospacer"]), lambda r: r["locus"])
    merge("gate_slot_summary.tsv", read_tsv, write_tsv,
          lambda r: r["locus"], lambda r: r["locus"])
    merge("selected_guide_bulge_top_hits.tsv", read_tsv, write_tsv,
          lambda r: (r["locus"], int(r["guide_no"]),
                     -float(r.get("bulge_prob", 0) or 0)),
          lambda r: r["locus"])
    merge("pin_validation.tsv", read_tsv, write_tsv,
          lambda r: (r["locus"], int(r["slot_guide_no"])),
          lambda r: r["locus"])
    # gz TSVs
    merge("guides_all_scored.tsv.gz", read_gz, write_gz,
          lambda r: (r["locus"], int(r["guide_start"]), r["protospacer"]),
          lambda r: r["locus"])
    all_loci = set()
    if (OUT / "candidate_summary.tsv").exists():
        all_loci = {r["candidate"] for r in read_tsv(OUT / "candidate_summary.tsv")}
    off_rows = merge(
        "off_targets_selected.tsv.gz", read_gz, write_gz,
        lambda r: (r.get("candidate", r.get("locus", "")),
                   str(r.get("guide_no", "")),
                   str(r.get("off_chrom", "")),
                   str(r.get("off_guide_start", r.get("guide_start", "")))),
        lambda r: r.get("candidate", r.get("locus", "")))
    if off_rows and all_loci:
        # host_is_candidate must reflect the full 47-candidate set (slice runs
        # otherwise only see their own slice)
        changed = 0
        for r in off_rows:
            if "host_is_candidate" in r and "host_locus" in r:
                want = "yes" if r["host_locus"] in all_loci else "no"
                if r["host_is_candidate"] != want:
                    r["host_is_candidate"] = want
                    changed += 1
        if changed:
            cols = list(off_rows[0].keys())
            off_rows.sort(key=lambda r: (r.get("candidate", ""),
                                         str(r.get("off_chrom", "")),
                                         str(r.get("off_guide_start", ""))))
            write_gz(OUT / "off_targets_selected.tsv.gz", cols, off_rows)
            print("recomputed host_is_candidate rows:", changed)


if __name__ == "__main__":
    main()
