# -*- coding: utf-8 -*-
"""Bulge risk audit for a selected guide set (iteration 4 layer).

Reporting layer only -- never re-selects guides, never touches the source
version directory. Reads bulge_off_targets.tsv / bulge_summary.tsv (and the
selected guides) from a version directory and writes an audit table with:

- guide-level risk: max bulge_prob, max CDS off-target bulge_prob, hit
  counts, provisional tier, top hit details;
- hit-level details for every hit above --prob-min: bulge type/position,
  mismatches, cfd_bulge, bulge_prob, off-target locus/position/PAM, host
  gene annotation + Pfam domains, whether the host is a candidate/homolog,
  whether the hit is in the target gene itself (self, not an off-target).

Provisional tiers (for manual review; NOT a validated exclusion threshold):
  high   : off-target bulge_prob >= 0.9 and host_region == CDS
  medium : (0.5 <= prob < 0.9 and CDS) or (prob >= 0.9 and non-CDS)
  low    : everything else
  self   : host_locus == the guide's own target gene (not an off-target)

Usage:
  python modules/crispr/bulge_risk_audit.py --dir results/09_crispr/opt/vfinal \
      --out-dir results/09_crispr/opt/vfinal_risk_audit --label vfinal
  python modules/crispr/bulge_risk_audit.py --dir results/09_crispr/opt/v4_bulge \
      --out-dir results/09_crispr/opt/vfinal_risk_audit/baseline --label baseline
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

from reference import OUT_DIR, load_brief_annotation, load_pfam, load_transcripts  # noqa: E402

HIGH_PROB = 0.9
MED_PROB = 0.5

GUIDE_COLS = [
    "candidate", "family", "symbol", "guide_no", "protospacer", "pam",
    "chrom", "guide_start", "strand", "deepspcas9", "off_max_cfd",
    "coverage", "mit_specificity",
    "max_prob", "max_prob_cds_off", "n_hits_ge05", "n_hits_ge09",
    "n_cds_hits_ge05", "self_cds_hit",
    "top_type", "top_pos", "top_mm", "top_prob", "top_cfd",
    "top_host", "top_host_gene", "top_host_region", "top_is_self",
    "tier",
]

HIT_COLS = [
    "candidate", "symbol", "guide_no", "protospacer",
    "bulge_type", "bulge_pos", "mismatches", "cfd_bulge", "bulge_prob",
    "off_chrom", "off_guide_start", "off_guide_end", "off_strand", "off_pam",
    "host_locus", "host_gene", "host_region", "host_pfam",
    "host_is_target", "host_in_candidates", "host_in_homologs", "tier",
]


def read_tsv(path):
    with open(path, encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def load_guides(version_dir):
    p = Path(version_dir) / "guides_selected.tsv"
    if p.exists():
        return read_tsv(p)
    # baseline pair (results/09_crispr + other_family phaseA)
    rows = read_tsv(OUT_DIR / "guides_selected.tsv")
    rows += read_tsv(OUT_DIR / "other_family_high_assoc" / "phaseA" /
                     "guides_selected.tsv")
    return rows


def load_bulge(version_dir):
    p = Path(version_dir) / "bulge_off_targets.tsv"
    if not p.exists():
        p = OUT_DIR / "opt" / "v4_bulge" / "bulge_off_targets.tsv"
    return read_tsv(p)


def load_locus_pfam():
    tx = load_transcripts()
    pf = load_pfam()
    out = defaultdict(set)
    for iso, hits in pf.items():
        loc = iso.split(".")[0]
        for acc, _s, _e in hits:
            out[loc].add(acc)
    return out, tx


def load_sets():
    cand = set()
    for p in (ROOT / "results" / "08_homology" / "candidate_homology_summary.tsv",
              OUT_DIR / "other_family_high_assoc" / "phaseA" /
              "candidates_input.tsv"):
        for r in read_tsv(p):
            v = r.get("candidate") or r.get("locus")
            if v:
                cand.add(v)
    hom = set()
    for p in (ROOT / "results" / "08_homology" / "homologs_per_TF.tsv",
              OUT_DIR / "other_family_high_assoc" / "homologs_per_TF.tsv"):
        for r in read_tsv(p):
            hom.add(r["homolog_locus"])
    return cand, hom


def tier_of(prob, region, is_self):
    if is_self:
        return "self"
    if prob >= HIGH_PROB and region == "CDS":
        return "high"
    if (MED_PROB <= prob < HIGH_PROB and region == "CDS") or \
            (prob >= HIGH_PROB and region != "CDS"):
        return "medium"
    return "low"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dir", required=True,
                    help="version dir with bulge_off_targets.tsv "
                         "(e.g. opt/vfinal or opt/v4_bulge)")
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--label", default="")
    ap.add_argument("--prob-min", type=float, default=MED_PROB)
    args = ap.parse_args()

    vdir = Path(args.dir)
    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    label = args.label or vdir.name

    guides = load_guides(vdir)
    bulge = load_bulge(vdir)
    brief = load_brief_annotation()
    locus_pfam, _tx = load_locus_pfam()
    cand_set, hom_set = load_sets()

    by_guide = defaultdict(list)
    for r in bulge:
        by_guide[(r["candidate"], r["guide_no"])].append(r)

    hit_rows = []
    guide_rows = []
    for g in guides:
        key = (g["candidate"], g["guide_no"])
        hits = by_guide.get(key, [])
        # annotate hits
        annotated = []
        for r in hits:
            prob = float(r["bulge_prob"])
            host = r.get("host_locus") or ""
            is_self = (host == g["candidate"])
            region = r.get("host_region") or "intergenic"
            tier = tier_of(prob, region, is_self)
            annotated.append({
                "candidate": g["candidate"], "symbol": g.get("symbol", ""),
                "guide_no": g["guide_no"], "protospacer": g["protospacer"],
                "bulge_type": r["bulge_type"], "bulge_pos": r["bulge_pos"],
                "mismatches": r["mismatches"], "cfd_bulge": r["cfd_bulge"],
                "bulge_prob": r["bulge_prob"], "off_chrom": r["off_chrom"],
                "off_guide_start": r["off_guide_start"],
                "off_guide_end": r["off_guide_end"],
                "off_strand": r["off_strand"], "off_pam": r["off_pam"],
                "host_locus": host,
                "host_gene": brief.get(host, "") if host else "",
                "host_region": region,
                "host_pfam": ",".join(sorted(locus_pfam.get(host, ()))) if host else "",
                "host_is_target": "yes" if is_self else "no",
                "host_in_candidates": "yes" if host in cand_set else "no",
                "host_in_homologs": "yes" if host in hom_set else "no",
                "tier": tier,
                "_prob": prob,
            })
        off_hits = [h for h in annotated if h["tier"] != "self"]
        cds_off = [h for h in off_hits if h["host_region"] == "CDS"]
        self_cds = [h for h in annotated
                    if h["tier"] == "self" and h["host_region"] == "CDS"]
        max_prob = max((h["_prob"] for h in annotated), default=0.0)
        max_prob_cds_off = max((h["_prob"] for h in cds_off), default=0.0)
        top = max(annotated, key=lambda h: h["_prob"]) if annotated else None
        tiers = [h["tier"] for h in off_hits]
        if "high" in tiers:
            g_tier = "high"
        elif "medium" in tiers:
            g_tier = "medium"
        else:
            g_tier = "low"
        guide_rows.append({
            "candidate": g["candidate"], "family": g.get("family", ""),
            "symbol": g.get("symbol", ""), "guide_no": g["guide_no"],
            "protospacer": g["protospacer"], "pam": g["pam"],
            "chrom": g.get("chrom", ""), "guide_start": g.get("guide_start", ""),
            "strand": g.get("strand", ""),
            "deepspcas9": g.get("deepspcas9", ""),
            "off_max_cfd": g.get("off_max_cfd", ""),
            "coverage": g.get("coverage", ""),
            "mit_specificity": g.get("mit_specificity", ""),
            "max_prob": round(max_prob, 4),
            "max_prob_cds_off": round(max_prob_cds_off, 4),
            "n_hits_ge05": sum(1 for h in annotated if h["_prob"] >= MED_PROB),
            "n_hits_ge09": sum(1 for h in annotated if h["_prob"] >= HIGH_PROB),
            "n_cds_hits_ge05": sum(1 for h in cds_off if h["_prob"] >= MED_PROB),
            "self_cds_hit": "yes" if self_cds else "no",
            "top_type": top["bulge_type"] if top else "",
            "top_pos": top["bulge_pos"] if top else "",
            "top_mm": top["mismatches"] if top else "",
            "top_prob": top["bulge_prob"] if top else "",
            "top_cfd": top["cfd_bulge"] if top else "",
            "top_host": top["host_locus"] if top else "",
            "top_host_gene": top["host_gene"] if top else "",
            "top_host_region": top["host_region"] if top else "",
            "top_is_self": top["host_is_target"] if top else "",
            "tier": g_tier,
        })
        for h in annotated:
            if h["_prob"] >= args.prob_min:
                h.pop("_prob", None)
                hit_rows.append(h)

    hit_rows.sort(key=lambda r: (-float(r["bulge_prob"]),
                                 r["candidate"], int(r["guide_no"])))
    with open(out_dir / "bulge_risk_guides.tsv", "w", newline="",
              encoding="utf-8") as fh:
        w = csv.DictWriter(fh, GUIDE_COLS, delimiter="\t")
        w.writeheader()
        w.writerows(guide_rows)
    with open(out_dir / "bulge_risk_hits.tsv", "w", newline="",
              encoding="utf-8") as fh:
        w = csv.DictWriter(fh, HIT_COLS, delimiter="\t")
        w.writeheader()
        w.writerows(hit_rows)

    # summary
    n_guides = len(guide_rows)
    tier_counts = defaultdict(int)
    for r in guide_rows:
        tier_counts[r["tier"]] += 1
    lines = []
    lines.append(f"Bulge risk audit -- {label}")
    lines.append(f"source dir: {vdir}")
    lines.append(f"guides: {n_guides}   hits (prob >= {args.prob_min}): "
                 f"{len(hit_rows)}")
    lines.append("")
    lines.append("provisional tier rules (manual review; NOT a validated "
                 "exclusion threshold):")
    lines.append(f"  high   : off-target bulge_prob >= {HIGH_PROB} and "
                 "host_region == CDS")
    lines.append(f"  medium : {MED_PROB} <= prob < {HIGH_PROB} and CDS, "
                 f"or prob >= {HIGH_PROB} and non-CDS")
    lines.append("  low    : all other hits")
    lines.append("  self   : host_locus == target gene (not an off-target)")
    lines.append("")
    lines.append(f"guide-level tier counts: high={tier_counts['high']} "
                 f"medium={tier_counts['medium']} low={tier_counts['low']}")
    lines.append("")
    lines.append("guides with tier high/medium:")
    for r in sorted(guide_rows,
                    key=lambda x: (-float(x["max_prob"]), x["candidate"])):
        if r["tier"] in ("high", "medium"):
            lines.append(
                f"  [{r['tier']}] {r['candidate']} g{r['guide_no']} "
                f"max={r['max_prob']} cds_off={r['max_prob_cds_off']} "
                f"top={r['top_type']} b{r['top_pos']} mm{r['top_mm']} "
                f"{r['top_host']} {r['top_host_region']} "
                f"({r['top_host_gene'][:40]})")
    lines.append("")
    lines.append("notes:")
    lines.append("- bulge_prob is a model prediction (CRISPR-Bulge 5-fold "
                 "GRU ensemble mean), not a measured cleavage rate.")
    lines.append("- host_region comes from the MSU r7 GFF3 annotation "
                 "(all.gff3); host_locus is the annotated gene at the hit.")
    lines.append("- the top-30 normal off-target view and this bulge scan "
                 "have different search spaces; see opt/v4_bulge/README.txt.")
    (out_dir / "audit_summary.txt").write_text("\n".join(lines) + "\n",
                                               encoding="utf-8")
    print(f"[audit {label}] guides={n_guides} hits>={args.prob_min}={len(hit_rows)} "
          f"tiers high={tier_counts['high']} medium={tier_counts['medium']} "
          f"low={tier_counts['low']}")
    print(f"[audit {label}] -> {out_dir}")


if __name__ == "__main__":
    main()
