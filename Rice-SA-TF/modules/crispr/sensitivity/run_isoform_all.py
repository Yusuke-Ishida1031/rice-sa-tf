# -*- coding: utf-8 -*-
"""Evaluate aleph31 RAP-DB/Ensembl isoform concordance on the full 7936-candidate
pool and the 118-candidate original-gate pool (all 47 genes)."""
from __future__ import annotations

import csv
import os
import gzip
import sys
import time
from pathlib import Path

REPO = Path(__file__).resolve().parents[4]
CRISPR = REPO / "Rice-SA-TF" / "modules" / "crispr"
for p in (str(CRISPR / "fusion"), str(CRISPR)):
    if p not in sys.path:
        sys.path.insert(0, p)

from isoform import RiceIsoformConcordance  # noqa: E402

ARCH = Path(os.environ.get("SENS_ARCHIVE", str(REPO.parent / "local_archive" / "Rice-SA-TF")))
OUT = ARCH / "results" / "sensitivity_v1" / "experiment_B_isoform"
OUT.mkdir(parents=True, exist_ok=True)

ANNOT = ARCH / "database" / "annotation"
EXPR = ARCH / "database" / "expression" / "PRJDB13649" / "source" / "PRJDB13649_transcript_count_matrix.csv"


def read_tsv_gz(p):
    with gzip.open(p, "rt", encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def read_tsv(p):
    with open(p, encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write_tsv_gz(p, rows, cols):
    with gzip.open(p, "wt", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def write_tsv(p, rows, cols):
    with open(p, "w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def main():
    t0 = time.time()
    full = read_tsv_gz(ARCH / "results" / "09_crispr" / "daijunwei" /
                       "opt" / "vfinal3_revision1" / "guides_all_scored.tsv.gz")
    pool = read_tsv(ARCH / "results" / "09_crispr" / "daijunwei" /
                    "opt" / "vfinal3_revision1" / "bulge_gate_decisions.tsv")
    loci = sorted({r["locus"] for r in full})
    conc = RiceIsoformConcordance(
        target_loci=loci,
        rap_msu_path=ANNOT / "rapdb" / "RAP-MSU_2026-02-05.txt.gz",
        rap_gtf_path=ANNOT / "rapdb" / "IRGSP-1.0_representative_transcript_exon_2026-02-05.gtf.gz",
        ensembl_gff3_path=ANNOT / "Oryza_sativa.IRGSP-1.0.57.gff3.gz",
        expr_csv_path=EXPR,
    )
    print(f"loaded concordance in {time.time()-t0:.1f}s; evaluating {len(full)} candidates...", flush=True)

    extra = ["rapdb_id", "rapdb_cds_concordant", "ensembl_n_isoforms",
             "ensembl_n_cds_hit", "ensembl_constitutive_cds", "expr_weighted_iso_cov"]
    all_out = []
    cache = {}
    for i, r in enumerate(full, 1):
        key = (r["locus"], r["chrom"], r["cut_site"])
        if key not in cache:
            cache[key] = conc.evaluate_cut(r["locus"], r["chrom"], int(r["cut_site"]))
        ev = cache[key]
        row = dict(r)
        for k in extra:
            v = ev[k]
            row[k] = str(v).lower() if isinstance(v, bool) else v
        all_out.append(row)
        if i % 1000 == 0:
            print(f"  {i}/{len(full)} ({time.time()-t0:.1f}s)", flush=True)
    cols = list(full[0].keys()) + extra
    p_all = OUT / "isoform_all_candidates.tsv.gz"
    write_tsv_gz(p_all, all_out, cols)
    # pool118 annotated (join from all_out by locus/protospacer)
    idx = {(r["locus"], r["protospacer"]): r for r in all_out}
    pool_out = []
    for r in pool:
        a = idx.get((r["locus"], r["protospacer"]), {})
        row = dict(r)
        for k in extra:
            row[k] = a.get(k, "")
        pool_out.append(row)
    p_pool = OUT / "isoform_pool118.tsv"
    write_tsv(p_pool, pool_out, list(pool[0].keys()) + extra)
    n_conc = sum(1 for r in pool_out if str(r.get("rapdb_cds_concordant")).lower() == "true")
    n_ens_const = sum(1 for r in pool_out if str(r.get("ensembl_constitutive_cds")).lower() == "true")
    print(f"done all={len(all_out)} pool={len(pool_out)} pool_rapdb_ok={n_conc} pool_ens_const={n_ens_const} elapsed={time.time()-t0:.1f}s", flush=True)


if __name__ == "__main__":
    main()
