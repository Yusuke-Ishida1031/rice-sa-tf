# -*- coding: utf-8 -*-
"""Full exact <=4mm off-target table for the LOC_Os11g02480 review candidate
AACAGCAGCTCAAAGATCGT (annotated with host locus/region/paralog class).

Output: results/09_crispr/phaseA_vfinal3/review_candidates/LOC_Os11g02480_AACAG/
        exact_offtargets_full.tsv
"""
import csv
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
CRISPR_DIR = ROOT / "modules" / "crispr"
if str(CRISPR_DIR) not in sys.path:
    sys.path.insert(0, str(CRISPR_DIR))

from design_targets import GeneIndex, host_region  # noqa: E402
from functional_review import clean, load_annotations, write_tsv  # noqa: E402
from off_target import OffTargetIndex  # noqa: E402
from reference import (  # noqa: E402
    load_genome, load_locus_transcripts, load_paralog_map, load_transcripts,
)

BASE = ROOT / "results" / "09_crispr"
OUT = BASE / "phaseA_vfinal3" / "review_candidates" / "LOC_Os11g02480_AACAG"
CAND = "AACAGCAGCTCAAAGATCGT"
SELF_CHROM, SELF_START = "Chr11", 760238
MAX_MM = 4


def main():
    tx = load_transcripts()
    by_locus = load_locus_transcripts(tx)
    gene_ix = GeneIndex(tx)
    genome = load_genome(sorted({t.chrom for t in tx.values()}))
    index = OffTargetIndex(genome)
    brief, rapmap, rapann, pfam, interpro, go = load_annotations()
    paralogs = load_paralog_map()
    fam_off = {h: cls for h, cls, _id in paralogs.get("LOC_Os11g02480", [])}
    ident_off = {h: _id for h, _cls, _id in paralogs.get("LOC_Os11g02480", [])}
    hits = index.scan_exact(CAND, MAX_MM)
    rows = []
    for h in hits:
        if (h["mismatches"] == 0 and h["chrom"] == SELF_CHROM
                and abs(h["guide_start"] - SELF_START) < 20):
            continue
        host = gene_ix.host(h["chrom"], h["guide_start"])
        rapids = sorted(rapmap.get(host, [])) if host else []
        rapdesc = clean(rapann[rapids[0]].get("Description", ""), 120) \
            if rapids and rapids[0] in rapann else ""
        rows.append({
            "candidate_protospacer": CAND,
            "off_chrom": h["chrom"], "off_guide_start": h["guide_start"],
            "off_guide_end": h["guide_end"], "off_strand": h["strand"],
            "off_pam": h["pam"], "off_protospacer": h["off_protospacer"],
            "mismatches": h["mismatches"],
            "mismatch_desc": h["mismatch_desc"], "cfd": h["cfd"],
            "host_locus": host,
            "host_region": host_region(by_locus, host, h["guide_start"]) if host else "intergenic",
            "host_paralog_class": fam_off.get(host, ""),
            "host_identity": ident_off.get(host, ""),
            "host_annotation": clean(brief.get(host, {}).get("annotation", ""), 100),
            "host_rap_description": rapdesc,
        })
    rows.sort(key=lambda r: (-float(r["cfd"]), int(r["mismatches"]),
                             r["off_chrom"], int(r["off_guide_start"])))
    write_tsv(OUT / "exact_offtargets_full.tsv", list(rows[0].keys()), rows)
    print(f"[aacag_exact_full] hits={len(rows)} -> {OUT / 'exact_offtargets_full.tsv'}")
    for r in rows[:8]:
        print(f"  cfd={r['cfd']} mm{r['mismatches']} {r['off_chrom']}:"
              f"{r['off_guide_start']}{r['off_strand']} {r['host_locus']} "
              f"{r['host_region']} {r['host_paralog_class']}")


if __name__ == "__main__":
    main()
