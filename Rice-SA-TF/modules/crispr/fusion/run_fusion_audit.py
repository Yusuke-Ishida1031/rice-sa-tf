# -*- coding: utf-8 -*-
"""Run the vfinal3_revision1 fusion audit layer (read-only cross-checks).

Steps (all optional, never modify canonical gates or formal guide set):
  bcfd       wujiaqin bCFD bulge cross-audit on formal guides (needs genome)
  isoform    aleph31 RAP-DB 2026 / Ensembl 57 / PRJDB13649 concordance audit
  genotyping aleph31 NN Tm / hairpin / 3'-dimer QC on amplicon primers
  protocol   wujiaqin/wuhaoyu promoter-layout compatibility (2014 manual vs current)

Example (data stays in the local archive / results directory):
  python Rice-SA-TF/modules/crispr/fusion/run_fusion_audit.py \
      --rice-root "<archive>/Rice-SA-TF" \
      --guides-tsv "<archive>/results/09_crispr/daijunwei/phaseA_vfinal3_revision1/vfinal3_revision1_guides_formal.tsv" \
      --amplicon-tsv "<archive>/results/09_crispr/daijunwei/phaseB_vfinal3_revision1/amplicon_primers.tsv" \
      --out-dir "<archive>/results/09_crispr/daijunwei/fusion_audit_vfinal3_revision1" \
      --steps bcfd,isoform,genotyping,protocol --workers 8
"""
from __future__ import annotations

import argparse
import csv
import json
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

_HERE = Path(__file__).resolve().parent
_CRISPR_DIR = _HERE.parent
if str(_HERE) not in sys.path:
    sys.path.insert(0, str(_HERE))
if str(_CRISPR_DIR) not in sys.path:
    sys.path.insert(0, str(_CRISPR_DIR))


def read_tsv(path: Path):
    with open(path, encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def write_tsv(path: Path, rows, cols):
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t",
                           extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow(r)


def _default_first(candidates):
    for p in candidates:
        if p.is_file():
            return p
    return candidates[0]


def run_bcfd(args, guide_rows, out_dir: Path):
    from bcfd import BulgeScanner, audit_guides_bcfd, load_genome_fasta

    genome_path = Path(args.genome_fasta) if args.genome_fasta else (
        args.rice_root / "database" / "genome" / "all.chrs.con")
    if not genome_path.is_file():
        return {"status": "skipped", "reason": f"genome fasta missing: {genome_path}"}
    t0 = time.time()
    genome = load_genome_fasta(genome_path)
    scanner = BulgeScanner(genome=genome)
    rows = guide_rows[:args.limit] if args.limit else guide_rows

    def task(r):
        return audit_guides_bcfd([r], scanner)[0]

    workers = max(1, args.workers)
    if workers > 1 and len(rows) > 1:
        with ThreadPoolExecutor(max_workers=workers) as ex:
            detail = list(ex.map(task, rows))
    else:
        detail = [task(r) for r in rows]
    cols = [
        "candidate", "guide_no", "protospacer", "bcfd_max", "bcfd_n_gt06",
        "bcfd_verdict", "bcfd_total_hits", "bcfd_top_chrom", "bcfd_top_strand",
        "bcfd_top_site", "bcfd_top_pam", "bcfd_top_off_protospacer",
        "bcfd_top_type", "bcfd_top_size", "bcfd_top_pos",
        "bcfd_top_mismatches", "bcfd_top_mismatch_desc",
    ]
    out = out_dir / "bcfd_guide_audit.tsv"
    write_tsv(out, detail, cols)
    verdict = {}
    for r in detail:
        verdict[r["bcfd_verdict"]] = verdict.get(r["bcfd_verdict"], 0) + 1
    summary = {
        "status": "done",
        "n_guides": len(detail),
        "verdict_counts": verdict,
        "max_bcfd": max((r["bcfd_max"] for r in detail), default=0.0),
        "fail_threshold": 0.6,
        "watch_threshold": 0.5,
        "n_fail_gt06": sum(1 for r in detail if r["bcfd_max"] > 0.6),
        "n_watch": sum(1 for r in detail if 0.5 <= r["bcfd_max"] <= 0.6),
        "elapsed_s": round(time.time() - t0, 1),
        "output": str(out),
    }
    return summary


def run_isoform(args, guide_rows, out_dir: Path):
    from isoform import RiceIsoformConcordance, audit_guides_isoform

    root = args.rice_root
    paths = {
        "rap_msu_path": Path(args.rap_msu) if args.rap_msu else (
            root / "database" / "annotation" / "rapdb" / "RAP-MSU_2026-02-05.txt.gz"),
        "rap_gtf_path": Path(args.rap_gtf) if args.rap_gtf else (
            root / "database" / "annotation" / "rapdb"
            / "IRGSP-1.0_representative_transcript_exon_2026-02-05.gtf.gz"),
        "ensembl_gff3_path": Path(args.ensembl_gff) if args.ensembl_gff else (
            root / "database" / "annotation" / "Oryza_sativa.IRGSP-1.0.57.gff3.gz"),
        "expr_csv_path": Path(args.expr_csv) if args.expr_csv else (
            root / "database" / "expression" / "PRJDB13649" / "source"
            / "PRJDB13649_transcript_count_matrix.csv"),
    }
    missing = [k for k, v in paths.items() if not v.is_file()]
    if missing:
        return {"status": "skipped", "reason": f"annotation files missing: {missing}"}
    t0 = time.time()
    rows = guide_rows[:args.limit] if args.limit else guide_rows
    loci = sorted({r["candidate"] for r in rows})
    conc = RiceIsoformConcordance(target_loci=loci, **paths)
    detail = audit_guides_isoform(rows, conc)
    cols = [
        "candidate", "guide_no", "protospacer", "chrom", "cut_site",
        "candidate_in_domain", "rapdb_id", "rapdb_cds_concordant",
        "ensembl_n_isoforms", "ensembl_n_cds_hit", "ensembl_constitutive_cds",
        "expr_weighted_iso_cov",
    ]
    out = out_dir / "isoform_concordance_audit.tsv"
    write_tsv(out, detail, cols)
    disc = [r for r in detail if str(r["rapdb_cds_concordant"]).lower() != "true"]
    nonconst = [r for r in detail if str(r["ensembl_constitutive_cds"]).lower() != "true"]
    covs = [float(r["expr_weighted_iso_cov"]) for r in detail
            if str(r["expr_weighted_iso_cov"]) not in ("", "None")]
    summary = {
        "status": "done",
        "n_guides": len(detail),
        "n_rapdb_id_missing": sum(1 for r in detail if not r["rapdb_id"]),
        "n_rapdb_discordant": len(disc),
        "discordant_guides": [
            f"{r['candidate']} g{r['guide_no']} ({r['chrom']}:{r['cut_site']})"
            for r in disc
        ],
        "n_non_constitutive_ensembl": len(nonconst),
        "min_expr_weighted_iso_cov": min(covs) if covs else None,
        "n_iso_cov_lt_1": sum(1 for c in covs if c < 1.0),
        "elapsed_s": round(time.time() - t0, 1),
        "output": str(out),
    }
    return summary


def run_genotyping(args, amplicon_rows, out_dir: Path):
    from genotyping_qc import audit_amplicon_rows

    t0 = time.time()
    rows = amplicon_rows[:args.limit] if args.limit else amplicon_rows
    detail, summ = audit_amplicon_rows(rows)
    cols = list(detail[0].keys()) if detail else []
    out = out_dir / "genotyping_qc_details.tsv"
    write_tsv(out, detail, cols)
    summ_out = out_dir / "genotyping_qc_summary.tsv"
    summ_rows = [{"metric": k, "value": v} for k, v in summ.items()]
    write_tsv(summ_out, summ_rows, ["metric", "value"])
    return {
        "status": "done",
        **summ,
        "elapsed_s": round(time.time() - t0, 1),
        "output_details": str(out),
        "output_summary": str(summ_out),
    }


def run_protocol(args, guide_rows, out_dir: Path):
    from protocol_compat import compare_promoter_layouts, summarize_layout

    detail = compare_promoter_layouts(guide_rows)
    cols = [
        "candidate", "g1_protospacer", "g2_protospacer", "current_layout",
        "current_g1_rule", "current_g2_rule", "current_n_19nt", "manual_layout",
        "manual_g1_rule", "manual_g2_rule", "manual_n_19nt",
        "layout_changes_primer_rule",
    ]
    out = out_dir / "protocol_promoter_compare.tsv"
    write_tsv(out, detail, cols)
    summary = summarize_layout(detail)
    summary["output"] = str(out)
    return summary


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    default_root = _HERE.parents[2]  # Rice-SA-TF
    ap.add_argument("--rice-root", type=Path, default=default_root)
    ap.add_argument("--guides-tsv", type=Path, default=None)
    ap.add_argument("--amplicon-tsv", type=Path, default=None)
    ap.add_argument("--out-dir", type=Path, default=None)
    ap.add_argument("--steps", default="bcfd,isoform,genotyping,protocol")
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--limit", type=int, default=0)
    ap.add_argument("--genome-fasta", default=None)
    ap.add_argument("--rap-msu", default=None)
    ap.add_argument("--rap-gtf", default=None)
    ap.add_argument("--ensembl-gff", default=None)
    ap.add_argument("--expr-csv", default=None)
    args = ap.parse_args(argv)
    args.rice_root = Path(args.rice_root).resolve()
    if args.guides_tsv is None:
        args.guides_tsv = _default_first([
            args.rice_root / "results" / "09_crispr" / "daijunwei"
            / "phaseA_vfinal3_revision1" / "vfinal3_revision1_guides_formal.tsv",
            args.rice_root / "results" / "09_crispr" / "phaseA_vfinal3_revision1"
            / "vfinal3_revision1_guides_formal.tsv",
        ])
    if args.amplicon_tsv is None:
        args.amplicon_tsv = _default_first([
            args.rice_root / "results" / "09_crispr" / "daijunwei"
            / "phaseB_vfinal3_revision1" / "amplicon_primers.tsv",
            args.rice_root / "results" / "09_crispr" / "phaseB_vfinal3_revision1"
            / "amplicon_primers.tsv",
        ])
    if args.out_dir is None:
        args.out_dir = (args.rice_root / "results" / "09_crispr"
                        / "fusion_audit_vfinal3_revision1")
    args.out_dir = Path(args.out_dir)
    args.out_dir.mkdir(parents=True, exist_ok=True)

    steps = [s.strip().lower() for s in args.steps.split(",") if s.strip()]
    summary = {
        "schema": "vfinal3_revision1_fusion_audit_v1",
        "rice_root": str(args.rice_root),
        "guides_tsv": str(args.guides_tsv),
        "amplicon_tsv": str(args.amplicon_tsv),
        "steps": steps,
        "results": {},
    }
    guide_rows = None
    amplicon_rows = None
    if any(s in steps for s in ("bcfd", "isoform", "protocol")):
        if not Path(args.guides_tsv).is_file():
            print(f"[fusion] ERROR guides table missing: {args.guides_tsv}",
                  file=sys.stderr)
            return 2
        guide_rows = read_tsv(Path(args.guides_tsv))
    if "genotyping" in steps:
        if not Path(args.amplicon_tsv).is_file():
            print(f"[fusion] ERROR amplicon table missing: {args.amplicon_tsv}",
                  file=sys.stderr)
            return 2
        amplicon_rows = read_tsv(Path(args.amplicon_tsv))

    if "bcfd" in steps:
        print("[fusion] running bcfd ...", flush=True)
        summary["results"]["bcfd"] = run_bcfd(args, guide_rows, args.out_dir)
        print("[fusion] bcfd:", json.dumps(summary["results"]["bcfd"],
                                           ensure_ascii=False))
    if "isoform" in steps:
        print("[fusion] running isoform ...", flush=True)
        summary["results"]["isoform"] = run_isoform(args, guide_rows, args.out_dir)
        print("[fusion] isoform:", json.dumps(summary["results"]["isoform"],
                                              ensure_ascii=False))
    if "genotyping" in steps:
        print("[fusion] running genotyping_qc ...", flush=True)
        summary["results"]["genotyping"] = run_genotyping(
            args, amplicon_rows, args.out_dir)
        print("[fusion] genotyping:", json.dumps(
            summary["results"]["genotyping"], ensure_ascii=False))
    if "protocol" in steps:
        print("[fusion] running protocol compat ...", flush=True)
        summary["results"]["protocol"] = run_protocol(args, guide_rows, args.out_dir)
        print("[fusion] protocol:", json.dumps(
            summary["results"]["protocol"], ensure_ascii=False))
    out_summary = args.out_dir / "fusion_audit_summary.json"
    with open(out_summary, "w", encoding="utf-8") as fh:
        json.dump(summary, fh, ensure_ascii=False, indent=2)
    print(f"[fusion] summary -> {out_summary}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
