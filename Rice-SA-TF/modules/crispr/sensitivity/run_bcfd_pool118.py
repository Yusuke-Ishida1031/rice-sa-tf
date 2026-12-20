# -*- coding: utf-8 -*-
"""Compute wujiaqin bCFD for the complete original-eligible pool (118 candidates).

The 88 formal guides already have bCFD from fusion_audit_vfinal3_revision1;
this script computes the remaining candidates in bulge_gate_decisions.tsv so
experiment A uses the full original-gate pool (all 47 genes), not only the 88
formal guides. Results go to the local sensitivity_v1 output tree.
"""
from __future__ import annotations

import csv
import os
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

REPO = Path(__file__).resolve().parents[4]          # repo root 水稻SA
CRISPR = REPO / "Rice-SA-TF" / "modules" / "crispr"
for p in (str(CRISPR / "fusion"), str(CRISPR)):
    if p not in sys.path:
        sys.path.insert(0, p)

from bcfd import BulgeScanner, audit_guides_bcfd, load_genome_fasta  # noqa: E402

ARCH = Path(os.environ.get("SENS_ARCHIVE", str(REPO.parent / "local_archive" / "Rice-SA-TF")))
OUT = ARCH / "results" / "sensitivity_v1" / "experiment_A_bcfd"
OUT.mkdir(parents=True, exist_ok=True)


def read_tsv(p):
    with open(p, encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write_tsv(p, rows, cols):
    with open(p, "w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def main():
    t0 = time.time()
    pool = read_tsv(ARCH / "results" / "09_crispr" / "daijunwei" /
                    "opt" / "vfinal3_revision1" / "bulge_gate_decisions.tsv")
    existing = read_tsv(ARCH / "results" / "09_crispr" / "daijunwei" /
                        "fusion_audit_vfinal3_revision1" / "bcfd_guide_audit.tsv")
    ex_by = {(r["candidate"], r["protospacer"]): r for r in existing}
    for r in pool:
        r.setdefault("candidate", r["locus"])
        r.setdefault("guide_no", "")
        r.setdefault("protospacer", r["protospacer"])
        r.setdefault("guide_start", r["guide_start"])
        r.setdefault("guide_end", r["guide_end"])
        r.setdefault("strand", r["strand"])
        r.setdefault("chrom", r["chrom"])
    # map existing by (locus, protospacer) -> candidate is locus
    for r in pool:
        r["candidate"] = r["locus"]
    ex2 = {(r["candidate"], r["protospacer"]): r for r in existing}
    missing = [r for r in pool if (r["candidate"], r["protospacer"]) not in ex2]
    print(f"pool={len(pool)} existing={len(existing)} overlap_used={len(pool)-len(missing)} missing={len(missing)}", flush=True)
    new_rows = []
    if missing:
        genome = load_genome_fasta(ARCH / "database" / "genome" / "all.chrs.con")
        scanner = BulgeScanner(genome=genome)

        def task(r):
            out = audit_guides_bcfd([r], scanner)[0]
            out["locus"] = r["locus"]
            out["guide_no"] = r.get("guide_no", "")
            return out

        with ThreadPoolExecutor(max_workers=8) as ex:
            for i, out in enumerate(ex.map(task, missing), 1):
                new_rows.append(out)
                print(f"  {i}/{len(missing)} {out['locus']} {out['protospacer']} max={out['bcfd_max']} verdict={out['bcfd_verdict']}", flush=True)
    # merge: use existing rows for overlap, new for rest; keep pool metadata
    merged = []
    new_by = {(r["locus"], r["protospacer"]): r for r in new_rows}
    for r in pool:
        key = (r["locus"], r["protospacer"])
        src = ex2.get(key) or new_by.get(key)
        if src is None:
            continue
        row = dict(r)
        for k in ["bcfd_max", "bcfd_n_gt06", "bcfd_verdict", "bcfd_total_hits",
                  "bcfd_top_chrom", "bcfd_top_strand", "bcfd_top_site",
                  "bcfd_top_pam", "bcfd_top_off_protospacer", "bcfd_top_type",
                  "bcfd_top_size", "bcfd_top_pos", "bcfd_top_mismatches",
                  "bcfd_top_mismatch_desc"]:
            row[k] = src.get(k, "")
        merged.append(row)
    cols = list(pool[0].keys()) + ["bcfd_max", "bcfd_n_gt06", "bcfd_verdict",
                                   "bcfd_total_hits", "bcfd_top_chrom", "bcfd_top_strand",
                                   "bcfd_top_site", "bcfd_top_pam", "bcfd_top_off_protospacer",
                                   "bcfd_top_type", "bcfd_top_size", "bcfd_top_pos",
                                   "bcfd_top_mismatches", "bcfd_top_mismatch_desc"]
    out_p = OUT / "bcfd_pool118.tsv"
    write_tsv(out_p, merged, cols)
    print(f"done -> {out_p} rows={len(merged)} elapsed={time.time()-t0:.1f}s", flush=True)


if __name__ == "__main__":
    main()
