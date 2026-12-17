# -*- coding: utf-8 -*-
"""Screen all candidate guides of one locus for bulge off-target risk.

Reads the candidate pool from a version's guides_all_scored.tsv.gz, keeps
candidates passing the basic selection filters (in_domain == yes,
coverage == 1.0, empty bad_mark, off_max_cfd_screen <= 0.6), computes
DeepSpCas9 (same 30mer rule as design_targets) and runs the bulge scan
(same scan_guide / CRISPR-Bulge ensemble as bulge_scan.py) for each.

Outputs (in --out-dir):
  <locus>_candidate_screen.tsv   one row per candidate
  <locus>_candidate_bulge_hits.tsv  hits with bulge_prob >= 0.5
  <locus>_screen_summary.txt

Usage:
  python modules/crispr/candidate_bulge_screen.py \
      --locus LOC_Os07g44950 \
      --all-scored results/09_crispr/opt/vfinal/guides_all_scored.tsv.gz \
      --out-dir results/09_crispr/opt/vfinal_risk_audit
"""
import argparse
import csv
import gzip
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
CRISPR_DIR = ROOT / "modules" / "crispr"
if str(CRISPR_DIR) not in sys.path:
    sys.path.insert(0, str(CRISPR_DIR))

from bulge_scan import scan_guide  # noqa: E402
from crispr_bulge_model import ensemble_probs  # noqa: E402
from design_targets import GeneIndex, host_region  # noqa: E402
from off_target import OffTargetIndex  # noqa: E402
from on_target_deep import deepspcas9_score  # noqa: E402
from reference import (  # noqa: E402
    load_brief_annotation, load_genome, load_locus_transcripts,
    load_transcripts, revcomp,
)

COLUMNS = [
    "locus", "family", "symbol", "protospacer", "pam", "chrom",
    "guide_start", "strand", "place_rank", "coverage", "in_domain",
    "bad_mark", "off_max_cfd_screen", "rs2", "deepspcas9",
    "bulge_max_prob", "bulge_max_prob_cds_off", "bulge_n_hits_ge05",
    "bulge_top_type", "bulge_top_pos", "bulge_top_mm", "bulge_top_prob",
    "bulge_top_cfd", "bulge_top_host", "bulge_top_region",
    "bulge_top_host_gene", "is_selected", "is_g1", "is_g2",
]


def ctx30(genome, chrom, guide_start, strand, protospacer, pam):
    g = genome[chrom]
    gs = int(guide_start)
    ge = gs + 19
    if strand == "+":
        up = g[gs - 5:gs - 1]
        dn = g[ge + 3:ge + 6]
    else:
        up = revcomp(g[ge:ge + 4])
        dn = revcomp(g[gs - 7:gs - 4])
    ctx = up + protospacer + pam + dn
    if len(ctx) != 30 or set(ctx.upper()) - set("ACGT"):
        return None
    return ctx


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--locus", required=True)
    ap.add_argument("--all-scored", required=True)
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--off-max", type=float, default=0.6)
    args = ap.parse_args()

    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    with gzip.open(args.all_scored, "rt", encoding="utf-8") as fh:
        all_rows = list(csv.DictReader(fh, delimiter="\t"))
    rows = [r for r in all_rows if r["locus"] == args.locus]
    pool = [r for r in rows
            if r["in_domain"] == "yes" and r["coverage"] == "1.0"
            and not r["bad_mark"]
            and float(r["off_max_cfd_screen"]) <= args.off_max]
    print(f"[screen] {args.locus}: total candidates={len(rows)} "
          f"pool={len(pool)}", flush=True)

    tx_all = load_transcripts()
    by_locus = load_locus_transcripts(tx_all)
    gene_ix = GeneIndex(tx_all)
    chroms = sorted({t.chrom for t in tx_all.values()})
    genome = load_genome(chroms)
    index = OffTargetIndex(genome)
    brief = load_brief_annotation()
    print(f"[screen] index: {len(index.index):,} sites", flush=True)

    out_rows, hit_rows = [], []
    for gi, r in enumerate(pool, 1):
        ps, pam = r["protospacer"], r["pam"]
        ctx = ctx30(genome, r["chrom"], r["guide_start"], r["strand"], ps, pam)
        deep = deepspcas9_score(ctx) if ctx else None
        hits, n_cand = scan_guide(
            index, args.locus, "", ps, set(),
            r["chrom"], int(r["guide_start"]) - 1, ensemble_probs)
        annotated = []
        for h in hits:
            host = gene_ix.host(h["off_chrom"], h["off_guide_start"])
            h["host_locus"] = host
            h["host_region"] = (host_region(by_locus, host,
                                            h["off_guide_start"])
                                if host else "intergenic")
            annotated.append(h)
        off = [h for h in annotated if h["host_locus"] != args.locus]
        cds_off = [h for h in off if h["host_region"] == "CDS"]
        max_prob = max((h["bulge_prob"] for h in annotated), default=0.0)
        max_cds = max((h["bulge_prob"] for h in cds_off), default=0.0)
        top = max(annotated, key=lambda h: h["bulge_prob"]) if annotated else None
        out_rows.append({
            "locus": args.locus, "family": r["family"], "symbol": r["symbol"],
            "protospacer": ps, "pam": pam, "chrom": r["chrom"],
            "guide_start": r["guide_start"], "strand": r["strand"],
            "place_rank": r["place_rank"], "coverage": r["coverage"],
            "in_domain": r["in_domain"], "bad_mark": r["bad_mark"],
            "off_max_cfd_screen": r["off_max_cfd_screen"],
            "rs2": r["rs2"],
            "deepspcas9": "" if deep is None else round(deep, 3),
            "bulge_max_prob": round(max_prob, 4),
            "bulge_max_prob_cds_off": round(max_cds, 4),
            "bulge_n_hits_ge05": sum(1 for h in annotated
                                     if h["bulge_prob"] >= 0.5),
            "bulge_top_type": top["bulge_type"] if top else "",
            "bulge_top_pos": top["bulge_pos"] if top else "",
            "bulge_top_mm": top["mismatches"] if top else "",
            "bulge_top_prob": top["bulge_prob"] if top else "",
            "bulge_top_cfd": top["cfd_bulge"] if top else "",
            "bulge_top_host": top["host_locus"] if top else "",
            "bulge_top_region": top["host_region"] if top else "",
            "bulge_top_host_gene": (brief.get(top["host_locus"], "")
                                    if top and top["host_locus"] else ""),
            "is_selected": r.get("selected", ""),
            "is_g1": "", "is_g2": "",
        })
        for h in annotated:
            if h["bulge_prob"] >= 0.5:
                hit_rows.append({
                    "locus": args.locus, "protospacer": ps,
                    "bulge_type": h["bulge_type"], "bulge_pos": h["bulge_pos"],
                    "mismatches": h["mismatches"],
                    "cfd_bulge": h["cfd_bulge"], "bulge_prob": h["bulge_prob"],
                    "off_chrom": h["off_chrom"],
                    "off_guide_start": h["off_guide_start"],
                    "off_strand": h["off_strand"], "off_pam": h["off_pam"],
                    "host_locus": h["host_locus"] or "",
                    "host_gene": brief.get(h["host_locus"], "")
                    if h["host_locus"] else "",
                    "host_region": h["host_region"],
                })
        print(f"[screen] {gi}/{len(pool)} {ps} deep={out_rows[-1]['deepspcas9']} "
              f"bulge_max={max_prob:.4f} cds_off={max_cds:.4f} "
              f"n>=0.5={out_rows[-1]['bulge_n_hits_ge05']}", flush=True)

    # sort by deepspcas9 desc
    out_rows.sort(key=lambda r: -float(r["deepspcas9"] or 0))
    with open(out_dir / f"{args.locus}_candidate_screen.tsv", "w",
              newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, COLUMNS, delimiter="\t")
        w.writeheader()
        w.writerows(out_rows)
    hit_cols = ["locus", "protospacer", "bulge_type", "bulge_pos", "mismatches",
                "cfd_bulge", "bulge_prob", "off_chrom", "off_guide_start",
                "off_strand", "off_pam", "host_locus", "host_gene",
                "host_region"]
    hit_rows.sort(key=lambda r: (-float(r["bulge_prob"]), r["protospacer"]))
    with open(out_dir / f"{args.locus}_candidate_bulge_hits.tsv", "w",
              newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, hit_cols, delimiter="\t")
        w.writeheader()
        w.writerows(hit_rows)

    lines = [f"Candidate bulge screen -- {args.locus}",
             f"all_scored: {args.all_scored}",
             f"pool filter: in_domain=yes, coverage=1.0, bad_mark empty, "
             f"off_max_cfd_screen <= {args.off_max}",
             f"candidates screened: {len(pool)}", ""]
    for r in out_rows:
        lines.append(
            f"{r['protospacer']} {r['pam']} {r['chrom']}:{r['guide_start']}"
            f"{r['strand']} deep={r['deepspcas9']} off={r['off_max_cfd_screen']} "
            f"bulge_max={r['bulge_max_prob']} cds_off={r['bulge_max_prob_cds_off']} "
            f"selected={r['is_selected']}")
    (out_dir / f"{args.locus}_screen_summary.txt").write_text(
        "\n".join(lines) + "\n", encoding="utf-8")
    print(f"[screen] done -> {out_dir}")


if __name__ == "__main__":
    main()
