# -*- coding: utf-8 -*-
"""Exact genome-wide off-target check for a short list of candidate guides.

Uses the same scan_exact_until(cap=0.7) pre-check + scan_exact() full scan
as design_targets.exact_verify, so the reported off_max_cfd is the exact
value the selection pipeline would see (not the fast screen estimate).

Usage:
  python modules/crispr/exact_offtarget_check.py \
      --candidates-tsv candidates.tsv --out exact_offtarget.tsv
  candidates.tsv columns: protospacer, chrom, guide_start, strand
"""
import argparse
import csv
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
CRISPR_DIR = ROOT / "modules" / "crispr"
if str(CRISPR_DIR) not in sys.path:
    sys.path.insert(0, str(CRISPR_DIR))

from design_targets import GeneIndex, host_cds_count, host_region  # noqa: E402
from off_target import OffTargetIndex  # noqa: E402
from reference import (  # noqa: E402
    load_genome, load_locus_transcripts, load_transcripts,
)

MAX_MM = 4
CAP = 0.7


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--candidates-tsv", required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    with open(args.candidates_tsv, encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))

    tx_all = load_transcripts()
    by_locus = load_locus_transcripts(tx_all)
    gene_ix = GeneIndex(tx_all)
    chroms = sorted({t.chrom for t in tx_all.values()})
    genome = load_genome(chroms)
    index = OffTargetIndex(genome)

    out = []
    for i, r in enumerate(rows, 1):
        ps, chrom, gs = r["protospacer"], r["chrom"], int(r["guide_start"])
        exceeded, _ = index.scan_exact_until(ps, MAX_MM, cap=CAP,
                                             exclude=(chrom, gs))
        if exceeded:
            rec = {
                "protospacer": ps, "chrom": chrom, "guide_start": gs,
                "strand": r.get("strand", ""), "exceeded_cap07": "yes",
                "off_max_cfd_exact": "", "off_n_exact": "",
                "off_host_cds_exact": "", "top_hit": "",
            }
        else:
            hits = [h for h in index.scan_exact(ps, MAX_MM)
                    if not (h["mismatches"] == 0 and h["chrom"] == chrom
                            and abs(h["guide_start"] - gs) < 20)]
            top = hits[0] if hits else None
            rec = {
                "protospacer": ps, "chrom": chrom, "guide_start": gs,
                "strand": r.get("strand", ""), "exceeded_cap07": "no",
                "off_max_cfd_exact": top["cfd"] if top else 0.0,
                "off_n_exact": len(hits),
                "off_host_cds_exact": host_cds_count(hits, gene_ix, by_locus),
                "top_hit": (f"{top['chrom']}:{top['guide_start']}{top['strand']}"
                            f" mm{top['mismatches']} cfd{top['cfd']} "
                            f"{host_region(by_locus, gene_ix.host(top['chrom'], top['guide_start']), top['guide_start']) if gene_ix.host(top['chrom'], top['guide_start']) else 'intergenic'}"
                            if top else ""),
            }
        out.append(rec)
        print(f"[exact] {i}/{len(rows)} {ps} -> {rec['exceeded_cap07']} "
              f"max={rec['off_max_cfd_exact']} n={rec['off_n_exact']}",
              flush=True)

    cols = ["protospacer", "chrom", "guide_start", "strand",
            "exceeded_cap07", "off_max_cfd_exact", "off_n_exact",
            "off_host_cds_exact", "top_hit"]
    with open(args.out, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t")
        w.writeheader()
        w.writerows(out)
    print(f"[exact] done -> {args.out}")


if __name__ == "__main__":
    main()
