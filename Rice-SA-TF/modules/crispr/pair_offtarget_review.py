# -*- coding: utf-8 -*-
"""Combination-level off-target + deletion-design review for a 2-guide pair.

For the OsbZIP60 replacement decision: checks the retained g1 and the
proposed new g2 together (not just each guide separately):
  - exact genome-wide off-target sites of both guides (scan_exact)
  - shared off-target sites (same locus/position) and shared host genes
    (two cuts in one off-target gene could delete a segment)
  - bulge scan of both guides (scan_guide, ensemble)
  - cut sites, deleted interval, CDS offsets, Pfam domain overlap and
    reading-frame effect on the target gene
  - comparison with the baseline pair's deletion design

Outputs <out-dir>/<locus>_pair_*.tsv and <locus>_pair_review.txt.

Usage:
  python modules/crispr/pair_offtarget_review.py --locus LOC_Os07g44950 \
      --g1 GCCCTCAAGCAGCAATTGGG,Chr7,26810413,+,TGG \
      --g2 GGGAGAGCGCGCACCAGTCG,Chr7,26810282,+,CGG \
      --out-dir results/09_crispr/opt/vfinal_risk_audit
"""
import argparse
import csv
import sys
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
CRISPR_DIR = ROOT / "modules" / "crispr"
if str(CRISPR_DIR) not in sys.path:
    sys.path.insert(0, str(CRISPR_DIR))

from bulge_scan import scan_guide  # noqa: E402
from crispr_bulge_model import ensemble_probs  # noqa: E402
from design_targets import GeneIndex, cut_site, host_cds_count, host_region  # noqa: E402
from off_target import OffTargetIndex  # noqa: E402
from reference import (  # noqa: E402
    domain_genomic_interval, load_brief_annotation, load_genome,
    load_locus_transcripts, load_pfam, load_transcripts,
)

MAX_MM = 4


def parse_guide(s):
    ps, chrom, gs, strand, pam = s.split(",")
    return {"protospacer": ps, "chrom": chrom, "guide_start": int(gs),
            "strand": strand, "pam": pam}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--locus", required=True)
    ap.add_argument("--g1", required=True)
    ap.add_argument("--g2", required=True)
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--baseline-pair", default="",
                    help="optional 'g1_ps,gs1;g2_ps,gs2' baseline pair to "
                         "compare deletion design")
    args = ap.parse_args()

    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    guides = [("g1", parse_guide(args.g1)), ("g2", parse_guide(args.g2))]

    tx_all = load_transcripts()
    by_locus = load_locus_transcripts(tx_all)
    gene_ix = GeneIndex(tx_all)
    chroms = sorted({t.chrom for t in tx_all.values()})
    genome = load_genome(chroms)
    index = OffTargetIndex(genome)
    brief = load_brief_annotation()
    pfam = load_pfam()

    lines = [f"Pair review -- {args.locus}", "=" * 60]
    exact_by = {}
    bulge_by = {}
    all_exact_rows, all_bulge_rows = [], []
    for gid, g in guides:
        ps, chrom, gs = g["protospacer"], g["chrom"], g["guide_start"]
        hits = [h for h in index.scan_exact(ps, MAX_MM)
                if not (h["mismatches"] == 0 and h["chrom"] == chrom
                        and abs(h["guide_start"] - gs) < 20)]
        annotated = []
        for h in hits:
            host = gene_ix.host(h["chrom"], h["guide_start"])
            reg = host_region(by_locus, host, h["guide_start"]) if host else "intergenic"
            annotated.append((h, host, reg))
            all_exact_rows.append({
                "guide_id": gid, "protospacer": ps, "off_chrom": h["chrom"],
                "off_guide_start": h["guide_start"], "off_guide_end": h["guide_end"],
                "off_strand": h["strand"], "off_pam": h["pam"],
                "mismatches": h["mismatches"], "cfd": h["cfd"],
                "host_locus": host or "", "host_region": reg,
                "host_gene": brief.get(host, "") if host else "",
            })
        exact_by[gid] = annotated
        top = annotated[0] if annotated else None
        lines.append(f"[{gid}] {ps} {g['pam']} {chrom}:{gs}{g['strand']} "
                     f"cut={cut_site(gs, gs + 19, g['strand'])}")
        lines.append(f"  exact off-target: n={len(annotated)} "
                     f"max_cfd={top[0]['cfd'] if top else 0.0} "
                     f"host_cds={host_cds_count(hits, gene_ix, by_locus)}")
        for h, host, reg in annotated[:5]:
            lines.append(f"    {h['chrom']}:{h['guide_start']}{h['strand']} "
                         f"mm{h['mismatches']} cfd={h['cfd']} -> "
                         f"{host or 'intergenic'} {reg}")

        bhits, _ = scan_guide(index, args.locus, gid, ps, set(),
                              chrom, gs - 1, ensemble_probs)
        bann = []
        for h in bhits:
            host = gene_ix.host(h["off_chrom"], h["off_guide_start"])
            reg = host_region(by_locus, host, h["off_guide_start"]) if host else "intergenic"
            bann.append((h, host, reg))
            if h["bulge_prob"] >= 0.5:
                all_bulge_rows.append({
                    "guide_id": gid, "protospacer": ps,
                    "bulge_type": h["bulge_type"], "bulge_pos": h["bulge_pos"],
                    "mismatches": h["mismatches"], "cfd_bulge": h["cfd_bulge"],
                    "bulge_prob": h["bulge_prob"], "off_chrom": h["off_chrom"],
                    "off_guide_start": h["off_guide_start"],
                    "off_strand": h["off_strand"], "off_pam": h["off_pam"],
                    "host_locus": host or "", "host_region": reg,
                    "host_gene": brief.get(host, "") if host else "",
                })
        bulge_by[gid] = bann
        bmax = max((h["bulge_prob"] for h, _, _ in bann), default=0.0)
        bcds = max((h["bulge_prob"] for h, host, reg in bann
                    if reg == "CDS" and host != args.locus), default=0.0)
        lines.append(f"  bulge: n_hits={len(bann)} max_prob={bmax:.4f} "
                     f"max_cds_off={bcds:.4f} hits>=0.5={sum(1 for h,_,_ in bann if h['bulge_prob']>=0.5)}")

    # shared exact sites / hosts
    def site_key(h):
        return (h["chrom"], h["guide_start"], h["strand"])

    s1 = {site_key(h) for h, _, _ in exact_by["g1"]}
    s2 = {site_key(h) for h, _, _ in exact_by["g2"]}
    shared_sites = s1 & s2
    lines.append("")
    lines.append("shared exact off-target sites (same chrom/start/strand): "
                 f"{len(shared_sites)}")
    for k in sorted(shared_sites):
        lines.append(f"  {k}")

    hosts1 = {host for _, host, _ in exact_by["g1"] if host}
    hosts2 = {host for _, host, _ in exact_by["g2"] if host}
    shared_hosts = hosts1 & hosts2
    lines.append(f"shared host genes hit by both guides: {len(shared_hosts)}")
    for host in sorted(shared_hosts):
        h1 = [(h["chrom"], h["guide_start"], h["strand"], h["cfd"])
              for h, hh, _ in exact_by["g1"] if hh == host]
        h2 = [(h["chrom"], h["guide_start"], h["strand"], h["cfd"])
              for h, hh, _ in exact_by["g2"] if hh == host]
        # minimal distance between any g1 and g2 hit on same chrom
        mind = None
        for c1, p1, _s1, _c in h1:
            for c2, p2, _s2, _c in h2:
                if c1 == c2:
                    d = abs(p1 - p2)
                    mind = d if mind is None else min(mind, d)
        lines.append(f"  {host} ({brief.get(host,'')[:40]}): "
                     f"g1={h1[:3]} g2={h2[:3]} min_dist={mind}")

    # bulge shared hosts (prob>=0.5)
    bh1 = {host for h, host, _ in bulge_by["g1"] if host and h["bulge_prob"] >= 0.5}
    bh2 = {host for h, host, _ in bulge_by["g2"] if host and h["bulge_prob"] >= 0.5}
    lines.append(f"shared bulge hosts (prob>=0.5): {len(bh1 & bh2)}")

    # check old g2 bulge site Chr6:195322 in either exact/bulge set
    for gid in ("g1", "g2"):
        hit = [h for h, _, _ in exact_by[gid]
               if h["chrom"] == "Chr6" and abs(h["guide_start"] - 195322) < 30]
        lines.append(f"Chr6:195322 neighborhood in {gid} exact off-targets: {len(hit)}")

    # gene structure / deletion design
    tx = by_locus.get(args.locus, [])
    lines.append("")
    lines.append("target gene structure / deletion design")
    for t in tx:
        lines.append(f"  isoform {t.isoform} strand={t.strand} exons={t.exons} "
                     f"CDS={t.cds}")
    t0 = tx[0]
    cuts = {}
    for gid, g in guides:
        gs = g["guide_start"]
        c = cut_site(gs, gs + 19, g["strand"])
        cuts[gid] = c
        lines.append(f"  {gid} cut={c} region={t0.region_of_genomic(c)} "
                     f"cds_offset={t0.cds_offset_of_genomic(c)}")
    d = abs(cuts["g1"] - cuts["g2"])
    lo, hi = min(cuts.values()), max(cuts.values())
    lines.append(f"  deletion interval: {lo}-{hi} ({d} bp) "
                 f"in_CDS={t0.region_of_genomic(lo) == 'CDS' and t0.region_of_genomic(hi) == 'CDS'} "
                 f"frame_shift={'yes' if d % 3 else 'no'} (mod3={d % 3})")
    for acc, ps, pe in pfam.get(t0.isoform, []):
        g1_, g2_ = domain_genomic_interval(t0, acc, ps, pe)
        ov = max(0, min(hi, g2_) - max(lo, g1_) + 1)
        lines.append(f"  Pfam {acc} aa{ps}-{pe} genomic {min(g1_,g2_)}-{max(g1_,g2_)} "
                     f"overlap_with_deletion={ov} bp")
    if args.baseline_pair:
        # format: "ps,gs,strand;ps,gs,strand"
        bparts = args.baseline_pair.split(";")
        bcuts = []
        for p in bparts:
            ps, gs, st = p.split(",")
            gs = int(gs)
            bcuts.append((ps, cut_site(gs, gs + 19, st)))
        bd = abs(bcuts[0][1] - bcuts[1][1])
        blo, bhi = min(c for _, c in bcuts), max(c for _, c in bcuts)
        lines.append(f"  baseline pair: {bcuts} deletion {blo}-{bhi} ({bd} bp) "
                     f"mod3={bd % 3}")
        for acc, ps_, pe_ in pfam.get(t0.isoform, []):
            g1_, g2_ = domain_genomic_interval(t0, acc, ps_, pe_)
            ov = max(0, min(bhi, max(g1_, g2_)) - max(blo, min(g1_, g2_)) + 1)
            lines.append(f"  baseline Pfam {acc} overlap_with_deletion={ov} bp")

    # write outputs
    with open(out_dir / f"{args.locus}_pair_exact_hits.tsv", "w",
              newline="", encoding="utf-8") as fh:
        cols = ["guide_id", "protospacer", "off_chrom", "off_guide_start",
                "off_guide_end", "off_strand", "off_pam", "mismatches", "cfd",
                "host_locus", "host_region", "host_gene"]
        w = csv.DictWriter(fh, cols, delimiter="\t")
        w.writeheader()
        w.writerows(all_exact_rows)
    with open(out_dir / f"{args.locus}_pair_bulge_hits.tsv", "w",
              newline="", encoding="utf-8") as fh:
        cols = ["guide_id", "protospacer", "bulge_type", "bulge_pos",
                "mismatches", "cfd_bulge", "bulge_prob", "off_chrom",
                "off_guide_start", "off_strand", "off_pam", "host_locus",
                "host_region", "host_gene"]
        w = csv.DictWriter(fh, cols, delimiter="\t")
        w.writeheader()
        w.writerows(all_bulge_rows)
    (out_dir / f"{args.locus}_pair_review.txt").write_text(
        "\n".join(lines) + "\n", encoding="utf-8")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
