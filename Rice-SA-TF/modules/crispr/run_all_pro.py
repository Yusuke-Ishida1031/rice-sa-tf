# -*- coding: utf-8 -*-
"""End-to-end Pro CRISPR-Cas9 knockout vector design, assembly & verification pipeline.

Delivers the complete S4_Pareto_TOPSIS optimal design across ALL 18 high-association
SA-TF vectors (20 genes, 40 sgRNA cassettes) using Zeng et al. (2018) Method-2
Overlapping PCR + BsaI Golden Gate assembly into public pYLCRISPR/Cas9Pubi-H
(KR029109) and pYLCRISPR/Cas9Pubi-B (KR029110):

1. Suite deliverables (schema-compatible with `main` & `tests/test_crispr.py`,
   without touching frozen baseline `v2.10_20261204` or `other_family_high_assoc/phaseA/`):
   - results/09_crispr/coknock_4cassette/        (COK01, COK02 — 2 x 4-cassette)
   - results/09_crispr/high_assoc_2cassette/     (SG01..SG05   — 5 x 2-cassette)
   - results/09_crispr/other_family_high_assoc/  (SG06..SG16   — 11 x 2-cassette)
   Each suite receives:
   - guides_selected.tsv, off_targets_selected.tsv.gz, bulge_offtargets_selected.tsv
   - vector_plan.tsv, vector_summary.tsv, primers_order.tsv
   - amplicon_primers.tsv, genotyping_qc.tsv, span_primers.tsv, vector_qc.tsv

2. Complete circular expression vectors & Pro analytics in `results/09_crispr/pro_design/`:
   - vectors/{VID}_{name}_PubiH.gb/.fasta & _PubiB.gb/.fasta (36 complete plasmids)
   - vector_assembly_verification.tsv (independent Biopython re-parse audit)
   - colony_pcr_plan.tsv, sequencing_plan.tsv, digest_plan.tsv, overhang_audit.tsv
   - strategy_benchmark.tsv (S0..S4 x 18 vectors + 100-scenario robustness)
   - bulge_audit_osbzip60_and_all.tsv (OsbZIP60->LOC_Os06g01320 validation + S0 vs S4)
   - primers_order_master.tsv (deduplicated master oligo synthesis sheet)

Usage:
  python Rice-SA-TF/modules/crispr/run_all_pro.py [--workers 8]
"""
from __future__ import annotations

import argparse
import csv
import gzip
import sys
import time
from collections import Counter, defaultdict
from pathlib import Path
from typing import Dict, List, Sequence, Set, Tuple

from Bio import SeqIO

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "modules" / "crispr"))

import genotyping_pro as gp  # noqa: E402
import knockout_bio as kb  # noqa: E402
import offtarget_pro as otp  # noqa: E402
import vector_assembler_zeng2018 as va  # noqa: E402
import vector_opt_pro as vop  # noqa: E402
from design_coknock import (  # noqa: E402
    AMP_COLS,
    ORDER_COLS,
    PLAN_COLS,
    SUMMARY_COLS,
    _order,
    _short,
    _vector_digest,
)
from design_targets import (  # noqa: E402
    OFF_COLS,
    SEL_COLS,
    _mm_positions,
    _seed_mm,
    host_region,
)
from on_target import mit_guide_score, mit_hit_score, rs2_score  # noqa: E402
from primer_design import (  # noqa: E402
    UNIVERSAL_ORDER,
    cassette_plan,
    method2_primers,
    tm_gc,
)
from reference import OUT_DIR, load_transcripts, revcomp  # noqa: E402
from target_engine import bad_marks, polyt_len, scaffold_pair_maxlen  # noqa: E402

PRO_DIR = OUT_DIR / "pro_design"


def _write_tsv(path: Path, cols: Sequence[str], rows: Sequence[dict]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def _write_gz_tsv(path: Path, cols: Sequence[str], rows: Sequence[dict]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(path, "wt", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def _load_homolog_tables() -> Tuple[Dict[str, Dict[str, str]], Dict[str, Dict[str, str]]]:
    base_hom: Dict[str, Dict[str, str]] = {}
    with open(ROOT / "results" / "08_homology" / "homologs_per_TF.tsv", encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            base_hom.setdefault(r["candidate"], {})[r["homolog_locus"]] = r["class"]
    other_hom: Dict[str, Dict[str, str]] = {}
    op = OUT_DIR / "other_family_high_assoc" / "homologs_per_TF.tsv"
    if op.exists():
        with open(op, encoding="utf-8") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                other_hom.setdefault(r["candidate"], {})[r["homolog_locus"]] = r["class"]
    return base_hom, other_hom


def _load_top20_counts() -> Dict[str, int]:
    cnt: Dict[str, int] = {}
    p = ROOT / "results" / "05_integration" / "top20_TF_per_SA_gene.tsv"
    if p.exists():
        with open(p, encoding="utf-8-sig") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                cnt[r["tf_id"]] = cnt.get(r["tf_id"], 0) + 1
    return cnt


def _load_other_members() -> Dict[str, dict]:
    out = {}
    p = ROOT / "results" / "07_phylogeny" / "other_family_members.tsv"
    if p.exists():
        with open(p, encoding="utf-8-sig") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                out[r["tf_id"]] = r
    return out


def _build_guide_and_off_rows(
    gene: str,
    guide_no: int,
    item: dict,
    summary_row: dict,
    homolog_map: Dict[str, str],
    cand_set: Set[str],
    tx_all: dict,
    by_locus: dict,
    genome: Dict[str, str],
) -> Tuple[dict, List[dict]]:
    """Construct exact audit-compliant SEL_COLS & top-30 OFF_COLS rows."""
    ps = item["protospacer"]
    pam = item["pam"]
    chrom = item["chrom"]
    gs = int(item["guide_start"])
    ge = int(item["guide_end"])
    strand = item["strand"]
    cut = gs + 16 if strand == "+" else ge - 16
    cseq = genome[chrom]

    gc = (ps.count("G") + ps.count("C")) * 100.0 / len(ps)
    polyt = polyt_len(ps)
    pair = scaffold_pair_maxlen(ps)
    bm = bad_marks(gc, polyt, pair)

    if strand == "+":
        up, dn = cseq[gs - 5:gs - 1], cseq[ge + 3:ge + 6]
    else:
        up, dn = revcomp(cseq[ge:ge + 4]), revcomp(cseq[gs - 7:gs - 4])
    rs2_v = rs2_score(ps, up, pam, dn)
    assert rs2_v is not None, f"RS2 failed for {gene} {ps}"

    iso = tx_all[summary_row["isoform"]]
    cds_off = iso.cds_offset_of_genomic(cut)
    region = iso.region_of_genomic(cut)
    dom_span = summary_row.get("domain_span", "")
    in_dom = False
    if dom_span and "-" in dom_span:
        lo, hi = map(int, dom_span.split("-"))
        in_dom = bool(lo - 30 <= cut <= hi and cds_off is not None)
    early = cds_off is not None and cds_off <= 300
    place = 0 if in_dom else 1 if early else 2 if cds_off is not None else 3
    isos = by_locus.get(gene, [])
    n_hit = sum(1 for t in isos if t.region_of_genomic(cut) == "CDS")
    cov = round(n_hit / len(isos), 2) if isos else 1.0

    # Compute exact cocut strictly from candidate_summary cocut_partners (audit_results parity)
    partners = {
        p.split(":")[0]
        for p in summary_row.get("cocut_partners", "").split(";")
        if p
    }
    rest = sorted(item["exact_rest"], key=lambda h: (-h["cfd"], h["mm"], h["chrom"], h["start"]))
    cocut_hits = [h for h in rest if h["host"] in partners]
    risk_hits = [h for h in rest if h["host"] not in partners]
    mit = round(mit_guide_score([
        mit_hit_score(_mm_positions(ps, h["off"])) for h in rest
    ]), 4) if rest else 100.0

    sel_row = {
        "candidate": gene,
        "family": summary_row["family"],
        "symbol": summary_row["symbol"],
        "guide_no": str(guide_no),
        "protospacer": ps,
        "pam": pam,
        "chrom": chrom,
        "guide_start": str(gs),
        "guide_end": str(ge),
        "strand": strand,
        "cut_site": str(cut),
        "gc_pct": f"{round(gc, 1)}",
        "polyt": str(polyt),
        "pair_len": str(pair),
        "bad_mark": bm,
        "start_base_rule": "unassigned",
        "region_sel": region,
        "cds_offset_sel": "" if cds_off is None else str(cds_off),
        "in_domain": "yes" if in_dom else "no",
        "place_rank": str(place),
        "isoforms_hit": f"{n_hit}/{len(isos)}",
        "coverage": f"{cov}",
        "rs2": f"{rs2_v:.6f}",
        "off_max_cfd": f"{max((h['cfd'] for h in rest), default=0.0):.4f}",
        "off_n_le4mm": str(len(rest)),
        "off_sum_cfd": f"{sum(h['cfd'] for h in rest):.4f}",
        "off_n_gt02cfd": str(sum(1 for h in rest if h["cfd"] > 0.2)),
        "off_n_seed0": str(sum(1 for h in rest if _seed_mm(ps, h["off"]) == 0)),
        "mit_specificity": f"{mit:.4f}",
        "off_host_cds": str(sum(1 for h in rest if h["host"] and h["region"] == "CDS")),
        "off_max_cfd_screen": item["off_max_cfd_screen"],
        "cfd_fallback": "no",
        "off_max_cfd_nocut": f"{max((h['cfd'] for h in risk_hits), default=0.0):.4f}",
        "off_sum_cfd_nocut": f"{sum(h['cfd'] for h in risk_hits):.4f}",
        "off_n_cocut": str(len(cocut_hits)),
        "off_cocut_in_cds": str(sum(1 for h in cocut_hits if h["region"] == "CDS")),
    }

    off_rows = []
    for h in rest[:30]:
        pos = _mm_positions(ps, h["off"])
        desc = ";".join(f"{k + 1}{ps[k]}>{h['off'][k]}" for k in pos)
        host = h["host"] or ""
        off_rows.append({
            "candidate": gene,
            "family": summary_row["family"],
            "symbol": summary_row["symbol"],
            "protospacer": ps,
            "pam": pam,
            "off_chrom": h["chrom"],
            "off_guide_start": str(h["start"]),
            "off_guide_end": str(h["end"]),
            "off_strand": h["strand"],
            "off_pam": h["pam"],
            "off_protospacer": h["off"],
            "mismatches": str(len(pos)),
            "mismatch_desc": desc,
            "cfd": f"{h['cfd']:.4f}",
            "off_seed_mm": str(_seed_mm(ps, h["off"])),
            "mit_hit": f"{round(mit_hit_score(pos), 6):.6f}",
            "host_locus": host,
            "host_region": h["region"],
            "host_paralog_class": homolog_map.get(host, ""),
            "host_is_candidate": "yes" if host in cand_set else "no",
            "cocut": "yes" if host in partners else "no",
        })
    return sel_row, off_rows


def _run_osbzip60_bulge_demo(genome: Dict[str, str], bio_ctx: otp.RiceBioContext) -> List[dict]:
    """Explicit verification of the project lead's reported Bulge off-target case:
    OsbZIP60 (LOC_Os07g44950) guide confusing with LOC_Os06g01320 via 1-bp DNA bulge."""
    # Check OsbZIP60 guides from baseline guides_selected.tsv + guides_all_scored.tsv.gz
    bidx = otp.BulgeOffTargetIndex(genome, include_nag=True)
    rows = []
    # Scan all selected baseline guides for OsbZIP60 (LOC_Os07g44950) plus the known colliding guide
    known_guides = []
    with open(OUT_DIR / "guides_selected.tsv", encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r["candidate"] == "LOC_Os07g44950":
                known_guides.append(("OsbZIP60_baseline_selected", r["protospacer"], r["chrom"], int(r["guide_start"])))
    # Also scan all clean CDS guides of LOC_Os07g44950 to locate the exact LOC_Os06g01320 bulge guide!
    with gzip.open(OUT_DIR / "guides_all_scored.tsv.gz", "rt", encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r["locus"] == "LOC_Os07g44950" and r["region_sel"] == "CDS":
                ps = r["protospacer"]
                hits = bidx.scan_bulges(ps, max_mm=1, exclude=(r["chrom"], int(r["guide_start"])))
                for h in hits:
                    host = bio_ctx.gene_ix.host(h["chrom"], h["start"])
                    if host == "LOC_Os06g01320":
                        reg = host_region(bio_ctx.by_locus, host, h["start"]) if host else "intergenic"
                        rows.append({
                            "category": "OsbZIP60_lead_case",
                            "vector_id": "DEMO_OsbZIP60",
                            "strategy": "Literature_Validation",
                            "candidate": "LOC_Os07g44950",
                            "protospacer": ps,
                            "bulge_type": h["bulge_type"],
                            "bulge_pos": h["bulge_pos"],
                            "mismatches": h["mismatches"],
                            "pam": h["pam"],
                            "bulge_score": f"{h['score']:.4f}",
                            "off_chrom": h["chrom"],
                            "off_start": h["start"],
                            "off_strand": h["strand"],
                            "off_seq": h["off_seq"],
                            "host_locus": host,
                            "host_region": reg,
                            "note": "Reproduces project lead's reported OsbZIP60 -> LOC_Os06g01320 1-bp bulge off-target",
                        })
    rows.sort(key=lambda x: -float(x["bulge_score"]))
    return rows


def main():
    t_start = time.time()
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=8)
    args = ap.parse_args()

    print("[run_all_pro] Stage 1/5: Multi-strategy Pareto-TOPSIS optimization across 18 vectors ...",
          flush=True)
    specs = vop.all_vector_specs()
    shortlist, gene_doms, all_sum, base_sel, bio_ctx, by_locus, genome = (
        vop.prepare_enriched_candidates(specs, n_workers=args.workers)
    )
    tx_all = load_transcripts()
    base_sum_keys = set(
        r["candidate"]
        for r in csv.DictReader(open(OUT_DIR / "candidate_summary.tsv", encoding="utf-8"), delimiter="\t")
    )
    other_sum_keys = set(
        r["candidate"]
        for r in csv.DictReader(
            open(OUT_DIR / "other_family_high_assoc" / "phaseA" / "candidate_summary.tsv", encoding="utf-8"),
            delimiter="\t",
        )
    )
    base_hom, other_hom = _load_homolog_tables()
    top20_counts = _load_top20_counts()
    other_members = _load_other_members()

    opt_results = []
    bench_rows = []
    bulge_audit_rows = []
    for sp in specs:
        res = vop.optimize_one_vector(sp, shortlist, gene_doms, base_sel, bio_ctx, by_locus)
        opt_results.append((sp, res))
        rob = res["robustness"]
        for sname, srec in res["strategies"].items():
            if srec is None:
                continue
            bench_rows.append({
                "vector_id": sp["vector_id"],
                "suite": sp["suite"],
                "genes": ";".join(sp["genes"]),
                "strategy": sname,
                "n_evaluated": res["n_evaluated"],
                "pareto_size": res["pareto_size"],
                "activity": srec["activity"],
                "ko_efficacy": srec["ko_efficacy"],
                "bio_safety": srec["bio_safety"],
                "build_quality": srec["build_quality"],
                "rs2_mean": srec["rs2_mean"],
                "rs2_min": srec["rs2_min"],
                "fold_mean": srec["fold_mean"],
                "fold_min": srec["fold_min"],
                "pnull_min": srec["pnull_min"],
                "frameshift_mean": srec["frameshift_mean"],
                "nmd_mean": srec["nmd_mean"],
                "dom_loss_mean": srec["dom_loss_mean"],
                "in_any_dom_count": srec["in_any_dom_count"],
                "span_genomic": srec["span_genomic"],
                "span_oof": srec["span_oof"],
                "joint_ko_min": srec["joint_ko_min"],
                "n_graf_bad": srec["n_graf_bad"],
                "max_total_cfd": srec["max_total_cfd"],
                "union_max": srec["union_max"],
                "union_sum": srec["union_sum"],
                "union_bio": srec["union_bio"],
                "sa_gene_cfd": srec["sa_gene_cfd"],
                "mit_min": srec["mit_min"],
                "bulge_n_sites": srec["bulge_n_sites"],
                "bulge_n_cds": srec["bulge_n_cds"],
                "bulge_max_score": srec["bulge_max_score"],
                "bulge_union_bio": srec["bulge_union_bio"],
                "start_ok": srec["start_ok"],
                "tm_spread": srec["tm_spread"],
                "diag_hits": srec["diag_hits"],
                "robust_top1_rate": rob["top1_rate"] if sname == "S4_Pareto_TOPSIS" else "",
                "robust_top3_rate": rob["top3_rate"] if sname == "S4_Pareto_TOPSIS" else "",
                "robust_worst_rank": rob["worst_rank"] if sname == "S4_Pareto_TOPSIS" else "",
                "guides": ";".join(g["protospacer"] for g in srec["ordered_guides"]),
            })
        # Record S0 vs S4 bulge hits for bulge_audit_osbzip60_and_all.tsv
        for sname in ("S0_Baseline_Main", "S4_Pareto_TOPSIS"):
            srec = res["strategies"].get(sname)
            if not srec:
                continue
            for g in srec["ordered_guides"]:
                for h in g.get("bulge_hits", []):
                    if h["region"] == "CDS" or h["score"] >= 0.25:
                        bulge_audit_rows.append({
                            "category": "Project_Vector_Audit",
                            "vector_id": sp["vector_id"],
                            "strategy": sname,
                            "candidate": g["locus"],
                            "protospacer": g["protospacer"],
                            "bulge_type": h["bulge_type"],
                            "bulge_pos": h["bulge_pos"],
                            "mismatches": h["mismatches"],
                            "pam": h["pam"],
                            "bulge_score": f"{h['score']:.4f}",
                            "off_chrom": h["chrom"],
                            "off_start": h["start"],
                            "off_strand": h["strand"],
                            "off_seq": h["off_seq"],
                            "host_locus": h["host"],
                            "host_region": h["region"],
                            "note": (
                                "intended co-knockout partner CDS"
                                if (h["region"] == "CDS" and h["host"] in set(sp["genes"]) and h["host"] != g["locus"])
                                else ("CDS bulge!" if h["region"] == "CDS" else f"non-CDS ({h['region']})")
                            ),
                        })

    vop._save_fold_cache()
    print(f"[run_all_pro] Stage 1 done ({len(opt_results)} vectors optimized).", flush=True)

    # ------------------------------------------------------------------ Stage 2: Genotyping Pro
    print("[run_all_pro] Stage 2/5: Designing paralog-specific, genome-unique T0 genotyping & spanning primers ...",
          flush=True)
    # Build paralog windows for every target gene (co-knockout partner + all close/near_identical paralogs)
    partner_of = {}
    for sp in specs:
        if len(sp["genes"]) == 2:
            a, b = sp["genes"]
            partner_of[a], partner_of[b] = b, a

    paralog_windows_by_gene = {}
    guide_sel_meta: Dict[Tuple[str, str], dict] = {}   # (suite, gene, guide_no) prep
    ctx_by_guide: Dict[Tuple[str, int], dict] = {}
    all_oligos_to_check: Set[str] = set()

    # First collect all guide metadata and primer candidate pools
    suite_selected_guides: Dict[str, List[Tuple[dict, dict, dict, int, int]]] = defaultdict(list)
    for sp, res in opt_results:
        suite = sp["suite"]
        w = res["winner"]
        ordered = w["ordered_guides"]
        # Assign gene_guide_no = 1, 2 in cassette order within each gene
        gene_counter = Counter()
        for c_no, item in enumerate(ordered, 1):
            gene = item["locus"]
            gene_counter[gene] += 1
            gno = gene_counter[gene]
            suite_selected_guides[suite].append((sp, res, item, c_no, gno))
            if gene not in paralog_windows_by_gene:
                hom_map = base_hom.get(gene, {}) if suite != "other_family_high_assoc" else other_hom.get(gene, {})
                ploci = [
                    hl for hl, cls in hom_map.items()
                    if cls in ("close_paralog", "near_identical")
                ]
                if gene in partner_of and partner_of[gene] not in ploci:
                    ploci.insert(0, partner_of[gene])
                paralog_windows_by_gene[gene] = gp.build_multi_paralog_windows(
                    gene, ploci, by_locus, genome, pad=5000
                )
            ctx = gp.collect_guide_candidates(
                item, genome, paralog_windows_by_gene[gene], flank=2500, max_per_dir=60
            )
            ctx_by_guide[(gene, gno)] = ctx
            for d in ("F", "R"):
                for c in ctx["cands"][d]:
                    all_oligos_to_check.add(c["seq"])
                for c in ctx["sq_cands"][d]:
                    all_oligos_to_check.add(c["seq"])
                for c in ctx.get("sq_cands_amp", {"F": [], "R": []})[d]:
                    all_oligos_to_check.add(c["seq"])

    # Also pre-collect ALL 20 gene spanning-deletion & COK02 16-kb tandem junction candidate pools
    span_ctx_by_key: Dict[Tuple[str, str], dict] = {}
    for sp, res in opt_results:
        vid = sp["vector_id"]
        ordered = res["winner"]["ordered_guides"]
        for gene in sp["genes"]:
            g_items = [it for it in ordered if it["locus"] == gene]
            cuts = sorted(int(it["cut_site"]) for it in g_items)
            sctx = gp.collect_spanning_candidates(
                gene, g_items[0]["chrom"], cuts[0], cuts[1],
                genome, paralog_windows_by_gene[gene], max_wt_bp=3000, tandem_mode=False,
            )
            if sctx:
                span_ctx_by_key[(vid, gene)] = sctx
                for c in sctx["f_cands"] + sctx["r_cands"]:
                    all_oligos_to_check.add(c["seq"])
        if vid == "COK02":
            all_cuts_c2 = sorted(int(it["cut_site"]) for it in ordered)
            own_set = set(sp["genes"])
            seen_p = set()
            comb_win = []
            for g in sp["genes"]:
                for w_entry in paralog_windows_by_gene[g]:
                    if w_entry[0] not in own_set and w_entry[0] not in seen_p:
                        seen_p.add(w_entry[0])
                        comb_win.append(w_entry)
            sctx_td = gp.collect_spanning_candidates(
                "COK02_Chr9_16kb", ordered[0]["chrom"],
                all_cuts_c2[0], all_cuts_c2[-1],
                genome, comb_win, tandem_mode=True,
            )
            if sctx_td:
                span_ctx_by_key[(vid, "TANDEM_16KB")] = sctx_td
                for c in sctx_td["f_cands"] + sctx_td["r_cands"]:
                    all_oligos_to_check.add(c["seq"])

    print(f"[run_all_pro] batch genome exact uniqueness scan for {len(all_oligos_to_check)} candidate oligos ...",
          flush=True)
    t_g = time.time()
    unique_counts = gp.batch_genome_exact_counts(all_oligos_to_check, n_workers=args.workers, genome=genome)
    print(f"[run_all_pro] genome uniqueness scan done in {time.time() - t_g:.1f}s", flush=True)

    # Jointly pick 6 distinct pairs + shared SQ per guide (avoiding oligo reuse across guides!)
    used_order_seqs: Set[str] = set()
    amp_design_by_guide: Dict[Tuple[str, int], dict] = {}
    for suite in ("coknock_4cassette", "high_assoc_2cassette", "other_family_high_assoc"):
        for sp, res, item, c_no, gno in suite_selected_guides[suite]:
            gene = item["locus"]
            ctx = ctx_by_guide[(gene, gno)]
            des = gp.design_guide_from_candidates(
                item, ctx, unique_counts, n_pairs=6, avoid_seqs=used_order_seqs
            )
            if len(des["pairs"]) < 6:
                raise RuntimeError(
                    f"{gene} g{gno}: only {len(des['pairs'])} genotyping pairs found "
                    f"(specF={des['n_specific_F']}, specR={des['n_specific_R']})"
                )
            # Reserve pair-1 F, pair-1 R, and SQ so zero duplicate ordered oligos occur
            p0 = des["pairs"][0]
            used_order_seqs.add(p0["fwd_seq"])
            used_order_seqs.add(p0["rev_seq"])
            if des["sq"] is not None:
                used_order_seqs.add(des["sq"]["seq"])
            amp_design_by_guide[(gene, gno)] = des

    # ------------------------------------------------------------------ Stage 3: Emit Suite Deliverables
    print("[run_all_pro] Stage 3/5: Writing standardized suite tables (coknock, high_assoc, other_family) ...",
          flush=True)
    master_order_rows: List[dict] = []
    master_seen_seqs: Set[str] = set()
    all_vector_specs_for_assembly: List[dict] = []

    for suite in ("coknock_4cassette", "high_assoc_2cassette", "other_family_high_assoc"):
        out_dir = OUT_DIR / suite
        out_dir.mkdir(parents=True, exist_ok=True)
        cand_set = base_sum_keys if suite != "other_family_high_assoc" else other_sum_keys
        hom_table = base_hom if suite != "other_family_high_assoc" else other_hom

        sel_rows: List[dict] = []
        off_rows_all: List[dict] = []
        bulge_suite_rows: List[dict] = []
        plan_rows: List[dict] = []
        summary_rows: List[dict] = []
        amp_rows: List[dict] = []
        geno_qc_rows: List[dict] = []
        span_rows: List[dict] = []
        order_rows: List[dict] = []
        vqc_rows: List[dict] = []

        suite_opt = [(sp, res) for sp, res in opt_results if sp["suite"] == suite]
        for sp, res in suite_opt:
            vid = sp["vector_id"]
            genes = sp["genes"]
            w = res["winner"]
            ordered = w["ordered_guides"]
            rob = res["robustness"]

            # Build guides_selected & off_targets_selected rows per cassette
            cassettes_sel = []
            cocut_by_guide = defaultdict(list)
            gene_counter = Counter()
            for item in ordered:
                gene = item["locus"]
                gene_counter[gene] += 1
                gno = gene_counter[gene]
                sr = all_sum[gene]
                srow, orows = _build_guide_and_off_rows(
                    gene, gno, item, sr, hom_table.get(gene, {}),
                    cand_set, tx_all, by_locus, genome,
                )
                sel_rows.append(srow)
                off_rows_all.extend(orows)
                cassettes_sel.append((srow, item))
                for r_off in orows:
                    if r_off["cocut"] == "yes":
                        cocut_by_guide[(gene, srow["protospacer"])].append(r_off)
                for bh in item.get("bulge_hits", []):
                    bulge_suite_rows.append({
                        "vector_id": vid, "candidate": gene, "guide_no": gno,
                        "protospacer": item["protospacer"],
                        "bulge_type": bh["bulge_type"], "bulge_pos": bh["bulge_pos"],
                        "mismatches": bh["mismatches"], "pam": bh["pam"],
                        "bulge_score": f"{bh['score']:.4f}",
                        "off_chrom": bh["chrom"], "off_start": bh["start"],
                        "off_strand": bh["strand"], "off_seq": bh["off_seq"],
                        "host_locus": bh["host"], "host_region": bh["region"],
                    })

            # Cassette plan & Method-2 overlapping PCR primers
            guides_for_plan = [(i + 1, srow["protospacer"]) for i, (srow, _) in enumerate(cassettes_sel)]
            records, gg = cassette_plan(guides_for_plan, method="method2")
            assert [rec["promoter"] for rec in records] == sp["promoters"]
            digest_enzyme, digest_note = _vector_digest([srow["protospacer"] for srow, _ in cassettes_sel])
            vector_name = "+".join(_short(g) for g in genes)

            asm_cassette_specs = []
            for i, (rec, (srow, item), (pps, pgs, idx)) in enumerate(zip(records, cassettes_sel, gg), 1):
                assert idx == i
                fwd, rev = method2_primers(rec["promoter"], srow["protospacer"])
                assert fwd == rec["primer_fwd"] and rev == rec["primer_rev"]
                plan_rows.append({
                    "vector_id": vid, "vector_name": vector_name,
                    "candidate": srow["candidate"], "family": srow["family"],
                    "symbol": srow["symbol"],
                    "cassette_no": i, "gene_guide_no": srow["guide_no"],
                    "promoter": rec["promoter"], "protospacer": rec["protospacer"],
                    "pam": srow["pam"], "chrom": srow["chrom"],
                    "guide_start": srow["guide_start"], "guide_end": srow["guide_end"],
                    "strand": srow["strand"], "cut_site": srow["cut_site"],
                    "rs2": srow["rs2"], "gc_pct": srow["gc_pct"],
                    "in_domain": srow["in_domain"], "place_rank": srow["place_rank"],
                    "off_max_cfd": srow["off_max_cfd"],
                    "off_max_cfd_nocut": srow["off_max_cfd_nocut"],
                    "off_n_cocut": srow["off_n_cocut"],
                    "primer_fwd_name": rec["primer_fwd_name"],
                    "primer_fwd": rec["primer_fwd"],
                    "primer_fwd_tm": rec["primer_fwd_tm"],
                    "primer_rev_name": rec["primer_rev_name"],
                    "primer_rev": rec["primer_rev"],
                    "primer_rev_tm": rec["primer_rev_tm"],
                    "adapter_top": rec.get("adapter_top", ""),
                    "adapter_bottom": rec.get("adapter_bottom", ""),
                    "start_base_rule": rec["start_base_rule"],
                    "gg_pair": f"{pps}/{pgs}",
                    "colony_pcr_note": (
                        f"colony PCR: SP-R + {rec['primer_rev_name']}; {digest_note}"
                    ),
                })
                asm_cassette_specs.append({
                    "cassette_no": i, "candidate": srow["candidate"],
                    "gene_guide_no": srow["guide_no"], "promoter": rec["promoter"],
                    "protospacer": rec["protospacer"],
                    "primer_fwd_name": rec["primer_fwd_name"],
                    "primer_rev_name": rec["primer_rev_name"],
                })
                # Cassette Method-2 primers into order sheet
                for nm, sq_p, nt in (
                    (rec["primer_fwd_name"], rec["primer_fwd"], "1st PCR fwd"),
                    (rec["primer_rev_name"], rec["primer_rev"], "1st PCR rev"),
                ):
                    orow = _order("cassette_method2", vid, srow["candidate"], srow["symbol"], nm, sq_p, nt)
                    order_rows.append(orow)
                    if sq_p not in master_seen_seqs:
                        master_seen_seqs.add(sq_p)
                        master_order_rows.append(orow)

                # Vector QC row per cassette
                fp_p = vop._cached_fold(srow["protospacer"], rec["promoter"])
                ko = item["ko"]
                vqc_rows.append({
                    "vector_id": vid, "suite": suite, "cassette_no": i,
                    "candidate": srow["candidate"], "gene_guide_no": srow["guide_no"],
                    "promoter": rec["promoter"], "protospacer": srow["protospacer"],
                    "pam": srow["pam"], "start_base_rule": rec["start_base_rule"],
                    "rs2": srow["rs2"], "fold_score": fp_p["folding_score"],
                    "fold_mfe_kcal": fp_p["full_dg"],
                    "scaffold_preserved": fp_p["scaffold_preserved_frac"],
                    "graf_gcc": item["motifs"]["graf_gcc"],
                    "graf_tt": item["motifs"]["graf_tt"],
                    "has_bsai": item["restr"]["has_bsai"],
                    "direct_in_any_dom": item["is_in_any_dom"],
                    "in_domain_baseline": srow["in_domain"],
                    "p_null_shi": ko["p_null_shi"],
                    "frameshift_prob": ko["frameshift_prob"],
                    "nmd_eff": ko["nmd_eff"],
                    "dom_loss_frac": ko["dom_loss_frac"],
                    "alt_atg_risk": ko["alt_atg_risk"],
                    "splice_dist_bp": ko["splice_dist"],
                    "inframe_mh_trap": ko["inframe_mh_trap"],
                    "ko_efficacy_guide": ko["ko_efficacy"],
                    "off_max_cfd": srow["off_max_cfd"],
                    "off_max_cfd_nocut": srow["off_max_cfd_nocut"],
                    "mit_specificity": srow["mit_specificity"],
                    "bulge_n_cds_vec": w["bulge_n_cds"],
                    "bulge_max_vec": w["bulge_max_score"],
                    "sa_gene_cfd_vec": w["sa_gene_cfd"],
                    "vec_activity": w["activity"],
                    "vec_ko_efficacy": w["ko_efficacy"],
                    "vec_bio_safety": w["bio_safety"],
                    "vec_build_quality": w["build_quality"],
                    "vec_union_bio": w["union_bio"],
                    "vec_span_bp": w["span_genomic"],
                    "vec_span_oof": w["span_oof"],
                    "vec_robust_top1": rob["top1_rate"],
                    "vec_robust_top3": rob["top3_rate"],
                })

            all_vector_specs_for_assembly.append({
                "vector_id": vid, "vector_name": vector_name, "suite": suite,
                "cassettes": asm_cassette_specs,
            })

            # Genotyping amplicons + SQ + order rows + spanning deletion primers
            for srow, item in cassettes_sel:
                gene = srow["candidate"]
                gno = int(srow["guide_no"])
                symbol = srow["symbol"]
                des = amp_design_by_guide[(gene, gno)]
                ctx = ctx_by_guide[(gene, gno)]
                off = ctx["off"]
                sq = des["sq"]
                for pno, p in enumerate(des["pairs"], 1):
                    fname = f"{gene}-{gno}F{pno}"
                    rname = f"{gene}-{gno}R{pno}"
                    fpos = off + p["fwd_pos"]
                    rpos = off + p["rev_pos"]
                    if sq is None:
                        sq_name, sq_dir, sq_seq, sq_pos, sq_tm = (
                            fname, "F", p["fwd_seq"], fpos, p["fwd_tm"]
                        )
                    else:
                        sq_name, sq_dir, sq_seq, sq_pos, sq_tm = (
                            f"{gene}-{gno}SQ", sq["dir"], sq["seq"], sq["pos"], sq["tm"]
                        )
                    amp_rows.append({
                        "vector_id": vid, "candidate": gene, "symbol": symbol,
                        "guide_no": str(gno), "chrom": srow["chrom"],
                        "guide_start": srow["guide_start"], "guide_end": srow["guide_end"],
                        "strand": srow["strand"], "pair_no": str(pno),
                        "fwd_name": fname, "fwd_seq": p["fwd_seq"],
                        "fwd_pos": str(fpos), "fwd_tm": f"{p['fwd_tm']}",
                        "rev_name": rname, "rev_seq": p["rev_seq"],
                        "rev_pos": str(rpos), "rev_tm": f"{p['rev_tm']}",
                        "product_bp": str(p["product_bp"]),
                        "seq_primer_name": sq_name, "seq_primer_dir": sq_dir,
                        "seq_primer_seq": sq_seq, "seq_primer_pos": str(sq_pos),
                        "seq_primer_tm": f"{sq_tm}",
                    })
                    geno_qc_rows.append({
                        "vector_id": vid, "candidate": gene, "guide_no": gno,
                        "pair_no": pno, "product_bp": p["product_bp"],
                        "fwd_tm": p["fwd_tm"], "fwd_tm_nn": p["fwd_tm_nn"],
                        "rev_tm": p["rev_tm"], "rev_tm_nn": p["rev_tm_nn"],
                        "dtm": round(abs(p["fwd_tm"] - p["rev_tm"]), 2),
                        "fwd_paralog_tmm": p["fwd_partner_tmm"],
                        "fwd_paralog_pmm": p["fwd_partner_pmm"],
                        "rev_paralog_tmm": p["rev_partner_tmm"],
                        "rev_paralog_pmm": p["rev_partner_pmm"],
                        "fwd_genome_copies": unique_counts.get(p["fwd_seq"], -1),
                        "rev_genome_copies": unique_counts.get(p["rev_seq"], -1),
                        "fwd_hp_stem": p["fwd_hairpin"], "fwd_hp_dg": p["fwd_hairpin_dg"],
                        "rev_hp_stem": p["rev_hairpin"], "rev_hp_dg": p["rev_hairpin_dg"],
                        "pair_3p_dimer_run": p["pair_dimer_run"],
                        "pair_3p_dimer_dg": p["pair_dimer_dg"],
                        "fwd_clamp_gc5": p["fwd_clamp_gc5"],
                        "rev_clamp_gc5": p["rev_clamp_gc5"],
                        "cut_margin_fwd": p["cut_margin_fwd"],
                        "cut_margin_rev": p["cut_margin_rev"],
                        "sq_mode": sq.get("sq_mode", "shared_SQ") if sq is not None else "fallback_F",
                        "sq_paralog_tmm": sq["partner_tmm"] if sq else p["fwd_partner_tmm"],
                        "sq_paralog_pmm": sq["partner_pmm"] if sq else p["fwd_partner_pmm"],
                        "sq_genome_copies": unique_counts.get(sq_seq, -1),
                        "sq_dist_to_target": sq["dist_to_target"] if sq else p["cut_margin_fwd"],
                    })
                # Pair-1 genotyping + SQ into primers_order.tsv
                p1 = des["pairs"][0]
                f1_pos, r1_pos = off + p1["fwd_pos"], off + p1["rev_pos"]
                o_f = _order(
                    "amplicon_t0", vid, gene, symbol, f"{gene}-{gno}F1", p1["fwd_seq"],
                    f"genotyping fwd (chrom {srow['chrom']}:{f1_pos})",
                )
                o_r = _order(
                    "amplicon_t0", vid, gene, symbol, f"{gene}-{gno}R1", p1["rev_seq"],
                    f"genotyping rev (chrom {srow['chrom']}:{r1_pos})",
                )
                if sq is None:
                    o_sq = _order(
                        "amplicon_seq", vid, gene, symbol, f"{gene}-{gno}F1", p1["fwd_seq"],
                        "internal seq primer (F, fallback = pair-1 fwd)",
                    )
                else:
                    o_sq = _order(
                        "amplicon_seq", vid, gene, symbol, f"{gene}-{gno}SQ", sq["seq"],
                        f"internal seq primer ({sq['dir']})",
                    )
                order_rows.extend([o_f, o_r, o_sq])
                for oo in (o_f, o_r, o_sq):
                    if oo["seq"] not in master_seen_seqs:
                        master_seen_seqs.add(oo["seq"])
                        master_order_rows.append(oo)

            # Spanning dual-guide deletion primers per gene (from pre-scanned batch!)
            for gene in genes:
                sp_res = gp.select_spanning_from_candidates(span_ctx_by_key.get((vid, gene)), unique_counts)
                if sp_res:
                    span_rows.append({"vector_id": vid, "candidate": gene, **sp_res})
                    for nm, sq_p, nt in (
                        (sp_res["fwd_name"], sp_res["fwd_seq"],
                         f"dual-cut spanning del fwd (WT={sp_res['wt_product_bp']}bp, del={sp_res['del_product_bp']}bp)"),
                        (sp_res["rev_name"], sp_res["rev_seq"],
                         f"dual-cut spanning del rev (span={sp_res['span_bp']}bp)"),
                    ):
                        if sq_p not in master_seen_seqs:
                            master_seen_seqs.add(sq_p)
                            master_order_rows.append(
                                _order("spanning_del", vid, gene, all_sum[gene]["symbol"], nm, sq_p, nt)
                            )

            # Special COK02 Chr9 16-kb tandem-deletion junction PCR assay!
            if vid == "COK02":
                td_res = gp.select_spanning_from_candidates(span_ctx_by_key.get((vid, "TANDEM_16KB")), unique_counts)
                if td_res:
                    span_rows.append({"vector_id": vid, "candidate": "LOC_Os09g25060+LOC_Os09g25070", **td_res})
                    for nm, sq_p, nt in (
                        (td_res["fwd_name"], td_res["fwd_seq"],
                         f"COK02 16kb tandem-del junction fwd (del band={td_res['del_product_bp']}bp)"),
                        (td_res["rev_name"], td_res["rev_seq"],
                         f"COK02 16kb tandem-del junction rev (WT={td_res['wt_product_bp']}bp)"),
                    ):
                        if sq_p not in master_seen_seqs:
                            master_seen_seqs.add(sq_p)
                            master_order_rows.append(
                                _order("tandem_del_junction", vid, "LOC_Os09g25060+LOC_Os09g25070", "OsWRKY76+OsWRKY62", nm, sq_p, nt)
                            )

            # Vector summary row
            cocut_detail = []
            for srow, _ in cassettes_sel:
                for c in cocut_by_guide.get((srow["candidate"], srow["protospacer"]), []):
                    cocut_detail.append(
                        f"{_short(srow['candidate'])}-g{srow['guide_no']}->"
                        f"{_short(c['host_locus'])}({c['host_region']},mm{c['mismatches']},CFD{c['cfd']})"
                    )
            if suite == "coknock_4cassette":
                vnote = (
                    f"{sp['note']}; S4_Pareto_TOPSIS Pro (A={w['activity']},K={w['ko_efficacy']},"
                    f"S={w['bio_safety']},blg_cds={w['bulge_n_cds']},rob={rob['top1_rate']})"
                )
            elif suite == "high_assoc_2cassette":
                risk_lbl = all_sum[genes[0]].get("paralog_offtarget_risk", "")
                vnote = (
                    f"single-gene 2-cassette vector; paralog_offtarget_risk={risk_lbl}; "
                    f"S4_Pareto_TOPSIS Pro (A={w['activity']},K={w['ko_efficacy']},"
                    f"S={w['bio_safety']},blg_cds={w['bulge_n_cds']})"
                )
            else:
                nr = other_members.get(genes[0], {})
                vnote = (
                    f"single-gene 2-cassette vector; paralog_offtarget_risk="
                    f"{all_sum[genes[0]].get('paralog_offtarget_risk', '')}; "
                    f"domain={nr.get('domain_acc', '')}({nr.get('domain_source', '')} "
                    f"{nr.get('domain_start', '')}-{nr.get('domain_end', '')},{nr.get('domain_flag', '')}); "
                    f"S4_Pareto_TOPSIS Pro (blg_cds={w['bulge_n_cds']})"
                )
            summary_rows.append({
                "vector_id": vid, "vector_name": vector_name,
                "genes": ";".join(_short(g) for g in genes),
                "note": vnote, "n_cassettes": len(records),
                "cassette_order": ";".join(
                    f"{_short(srow['candidate'])}-g{srow['guide_no']}" for srow, _ in cassettes_sel
                ),
                "promoters": ";".join(rec["promoter"] for rec in records),
                "gg_pairs": ";".join(f"{pps}/{pgs}" for pps, pgs, _ in gg),
                "digest_enzyme": digest_enzyme, "digest_note": digest_note,
                "max_off_cfd": f"{max(float(srow['off_max_cfd']) for srow, _ in cassettes_sel):.4f}",
                "max_off_cfd_nocut": f"{max(float(srow['off_max_cfd_nocut']) for srow, _ in cassettes_sel):.4f}",
                "n_cocut_sites": sum(int(srow["off_n_cocut"]) for srow, _ in cassettes_sel),
                "cocut_detail": "; ".join(cocut_detail),
                "top20_target_counts": ";".join(
                    f"{_short(g)}={top20_counts.get(g, 0)}" for g in genes
                ),
            })

        # Append all 17 published Zeng 2018 Table 2 universal primers once per suite
        for grp, name, seq in UNIVERSAL_ORDER:
            order_rows.append(_order(grp, "", "", "", name, seq, "published, Zeng 2018 Table 2"))

        # Check zero duplicate non-universal sequences in primers_order.tsv
        non_u = [r for r in order_rows if r["candidate"] != ""]
        seq_cnt = Counter(r["seq"] for r in non_u)
        dups = {s: n for s, n in seq_cnt.items() if n > 1}
        if dups:
            raise RuntimeError(f"{suite}: duplicate non-universal ordered oligos: {dups}")

        _write_tsv(out_dir / "guides_selected.tsv", SEL_COLS, sel_rows)
        _write_gz_tsv(out_dir / "off_targets_selected.tsv.gz", OFF_COLS, off_rows_all)
        _write_tsv(
            out_dir / "bulge_offtargets_selected.tsv",
            ["vector_id", "candidate", "guide_no", "protospacer", "bulge_type", "bulge_pos",
             "mismatches", "pam", "bulge_score", "off_chrom", "off_start", "off_strand",
             "off_seq", "host_locus", "host_region"],
            bulge_suite_rows,
        )
        _write_tsv(out_dir / "vector_plan.tsv", PLAN_COLS, plan_rows)
        _write_tsv(out_dir / "vector_summary.tsv", SUMMARY_COLS, summary_rows)
        _write_tsv(out_dir / "amplicon_primers.tsv", AMP_COLS, amp_rows)
        _write_tsv(out_dir / "genotyping_qc.tsv", list(geno_qc_rows[0].keys()), geno_qc_rows)
        if span_rows:
            _write_tsv(out_dir / "span_primers.tsv", list(span_rows[0].keys()), span_rows)
        _write_tsv(out_dir / "primers_order.tsv", ORDER_COLS, order_rows)
        _write_tsv(out_dir / "vector_qc.tsv", list(vqc_rows[0].keys()), vqc_rows)
        print(f"  [{suite}] wrote {len(summary_rows)} vectors, {len(sel_rows)} guides, "
              f"{len(amp_rows)} amplicon pairs, {len(span_rows)} span pairs, 0 dup oligos",
              flush=True)

    # Append 17 universal oligos once to master order sheet
    for grp, name, seq in UNIVERSAL_ORDER:
        master_order_rows.append(_order(grp, "", "", "", name, seq, "published, Zeng 2018 Table 2"))

    # ------------------------------------------------------------------ Stage 4: Full Vector Assembly (36 plasmids!)
    print("[run_all_pro] Stage 4/5: Assembling & verifying all 36 circular expression plasmids (Pubi-H + Pubi-B) ...",
          flush=True)
    PRO_DIR.mkdir(parents=True, exist_ok=True)
    vec_dir = PRO_DIR / "vectors"
    vec_dir.mkdir(parents=True, exist_ok=True)

    assembler = va.Zeng2018Assembler()
    colony_rows, seq_plan_rows, digest_rows, overhang_rows, verify_rows = [], [], [], [], []

    for vspec in all_vector_specs_for_assembly:
        vid = vspec["vector_id"]
        vname = vspec["vector_name"]
        safe_vname = vname.replace("+", "_")
        for bb_key in ("Pubi-H", "Pubi-B"):
            asm = assembler.assemble_vector(vid, vname, vspec["cassettes"], backbone_key=bb_key)
            tag = "PubiH" if bb_key == "Pubi-H" else "PubiB"
            gb_path = vec_dir / f"{vid}_{safe_vname}_{tag}.gb"
            fa_path = vec_dir / f"{vid}_{safe_vname}_{tag}.fasta"
            SeqIO.write(asm["seq_record"], str(gb_path), "genbank")
            SeqIO.write(asm["seq_record"], str(fa_path), "fasta")

            # Independent Biopython re-parse verification
            bb_gb_path = va.PLASMID_DIR / va.BACKBONE_PLASMIDS[bb_key]["gb"]
            checks = va.verify_assembled_genbank(gb_path, asm, bb_gb_path)
            n_fail = sum(1 for _, ok, _ in checks if not ok)
            if n_fail > 0:
                failed = [(k, d) for k, ok, d in checks if not ok]
                raise RuntimeError(f"Biopython verification failed for {gb_path.name}: {failed}")
            for cname, ok, detail in checks:
                verify_rows.append({
                    "vector_id": vid, "backbone": bb_key, "gb_file": gb_path.name,
                    "check": cname, "status": "PASS" if ok else "FAIL", "detail": detail,
                })

            colony_rows.extend(asm["colony_pcr"])
            seq_plan_rows.extend(asm["sequencing_plan"])
            digest_rows.append({
                "vector_id": vid, "vector_name": vname, "suite": vspec["suite"],
                "backbone": bb_key, "backbone_acc": asm["backbone_acc"],
                "resistance": asm["resistance"],
                "length_bp": asm["length_bp"], "insert_bp": asm["insert_bp"],
                "n_cassettes": asm["n_cassettes"],
                "bsai_sites_final": asm["bsai_sites_final"],
                "mlui_sites": asm["mlui_sites"],
                "mlui_frags_bp": ";".join(map(str, asm["mlui_frags"])),
                "asci_sites": asm["asci_sites"],
                "asci_frags_bp": ";".join(map(str, asm["asci_frags"])),
                "spei_sites": asm["spei_sites"],
                "spei_frags_bp": ";".join(map(str, asm["spei_frags"])),
                "gb_file": gb_path.name,
            })
            if bb_key == "Pubi-H":
                oa = asm["overhang_audit"]
                overhang_rows.append({
                    "vector_id": vid, "suite": vspec["suite"],
                    "n_cassettes": asm["n_cassettes"],
                    "overhangs_5to3": "->".join(oa["overhangs"]),
                    "unique_ok": oa["unique_ok"],
                    "palindromes": ";".join(oa["palindromes"]),
                    "n_crosstalk": len(oa["crosstalk"]),
                    "n_hamming1": len(oa["near_hamming1"]),
                    "potapov_audit": "PASS" if oa["pass"] else "FAIL",
                })

    print(f"[run_all_pro] Stage 4 done: 36 circular plasmids assembled & verified ({len(verify_rows)} checks, 0 FAIL).",
          flush=True)

    # ------------------------------------------------------------------ Stage 5: OsbZIP60 Bulge Validation & Pro Tables
    print("[run_all_pro] Stage 5/5: Running OsbZIP60->LOC_Os06g01320 bulge validation & writing Pro tables ...",
          flush=True)
    bzip60_rows = _run_osbzip60_bulge_demo(genome, bio_ctx)
    all_bulge_audit = bzip60_rows + bulge_audit_rows

    _write_tsv(PRO_DIR / "strategy_benchmark.tsv", list(bench_rows[0].keys()), bench_rows)
    _write_tsv(PRO_DIR / "bulge_audit_osbzip60_and_all.tsv", list(all_bulge_audit[0].keys()), all_bulge_audit)
    _write_tsv(PRO_DIR / "colony_pcr_plan.tsv", list(colony_rows[0].keys()), colony_rows)
    _write_tsv(PRO_DIR / "sequencing_plan.tsv", list(seq_plan_rows[0].keys()), seq_plan_rows)
    _write_tsv(PRO_DIR / "digest_plan.tsv", list(digest_rows[0].keys()), digest_rows)
    _write_tsv(PRO_DIR / "overhang_audit.tsv", list(overhang_rows[0].keys()), overhang_rows)
    _write_tsv(PRO_DIR / "vector_assembly_verification.tsv", list(verify_rows[0].keys()), verify_rows)
    _write_tsv(PRO_DIR / "primers_order_master.tsv", ORDER_COLS, master_order_rows)

    print(f"[run_all_pro] ALL DONE in {time.time() - t_start:.1f}s! "
          f"OsbZIP60->LOC_Os06g01320 hits detected={len(bzip60_rows)}; "
          f"36 plasmids & all 3 suite deliverables ready -> {OUT_DIR}",
          flush=True)


if __name__ == "__main__":
    main()
