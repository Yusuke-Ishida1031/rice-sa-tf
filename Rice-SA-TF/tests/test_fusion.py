# -*- coding: utf-8 -*-
"""Tests for the fusion audit layer (wujiaqin bCFD + aleph31 isoform/QC)."""
import gzip
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
FUSION = ROOT / "modules" / "crispr" / "fusion"
CRISPR = ROOT / "modules" / "crispr"
for p in (str(FUSION), str(CRISPR)):
    if p not in sys.path:
        sys.path.insert(0, p)

import bcfd as fusion_bcfd            # noqa: E402
import genotyping_qc as fusion_qc     # noqa: E402
import isoform as fusion_iso          # noqa: E402
import protocol_compat as fusion_protocol  # noqa: E402


def _planted_bulge_genome():
    guide = "GTCGTCAAGAACCTCGACGA"
    site21 = guide[:10] + "A" + guide[10:]
    context = ("ACGT" * 60) + site21 + "GGG" + ("ACGT" * 60)
    return guide, {"Chr1": context}


def test_bcfd_planted_dna_bulge_is_detected():
    guide, genome = _planted_bulge_genome()
    scanner = fusion_bcfd.BulgeScanner(genome=genome)
    hits = scanner.scan_guide(guide, target={"chrom": "Chr1", "start": 1, "end": 23})
    assert hits, "planted DNA bulge should be found"
    top = hits[0]
    assert top["bulge_type"] == "DNA" and int(top["bulge_size"]) == 1
    assert top["bcfd"] > 0.0
    row = {
        "candidate": "LOC_TEST", "guide_no": "1", "protospacer": guide,
        "chrom": "Chr1", "guide_start": 1, "guide_end": 20, "strand": "+",
    }
    detail = fusion_bcfd.audit_guides_bcfd([row], scanner)[0]
    assert detail["bcfd_max"] == top["bcfd"]
    assert detail["bcfd_verdict"] in ("pass", "watch", "fail_bulge_gate")


def test_bcfd_region_bruteforce_matches_synthetic_hit():
    guide, genome = _planted_bulge_genome()
    scanner = fusion_bcfd.BulgeScanner(genome=genome)
    hits = fusion_bcfd.scan_region_bruteforce(
        scanner, guide, "Chr1", 1, len(genome["Chr1"]), flank=0, max_mm=4)
    assert hits, "regional brute-force scan should find the planted bulge"
    assert any(h["bulge_type"] == "DNA" and int(h["bulge_size"]) == 1
               and h["bcfd"] > 0.0 for h in hits)
    # planted DNA 1-bp bulge site is around position 60*4 + 10 (1-based)
    planted = [h for h in hits
               if h["site_start"] <= 60 * 4 + 10 <= h["site_end"] + 2]
    assert planted, "planted site should be reported in the region scan"


def test_bcfd_invalid_guide_is_flagged_not_passed():
    scanner = fusion_bcfd.BulgeScanner(genome={"Chr1": "ACGT" * 100})
    row = {
        "candidate": "LOC_TEST", "guide_no": "1", "protospacer": "NNNN",
        "chrom": "Chr1", "guide_start": 1, "guide_end": 20, "strand": "+",
    }
    assert fusion_bcfd.audit_guides_bcfd([row], scanner)[0]["bcfd_verdict"] == "invalid_guide"


def test_isoform_concordance_synthetic(tmp_path):
    rap_msu = tmp_path / "RAP-MSU.txt.gz"
    with gzip.open(rap_msu, "wt", encoding="utf-8") as fh:
        fh.write("Os01t0001000\tLOC_Os01g00010\n")
    gtf = tmp_path / "rap.gtf.gz"
    with gzip.open(gtf, "wt", encoding="utf-8") as fh:
        fh.write(
            'Chr1\tRAP-DB\texon\t1001\t1500\t.\t+\t.\t'
            'gene_id "Os01t0001000"; transcript_id "Os01t0001000-01";\n')
    gff = tmp_path / "ens.gff3.gz"
    with gzip.open(gff, "wt", encoding="utf-8") as fh:
        fh.write(
            "Chr1\tEnsembl\tmRNA\t1001\t1500\t.\t+\t.\t"
            "ID=transcript:Os01t0001000-01;Parent=gene:Os01t0001000;"
            "Ensembl_canonical=yes\n")
        fh.write(
            "Chr1\tEnsembl\tCDS\t1001\t1500\t.\t+\t0\t"
            "Parent=transcript:Os01t0001000-01\n")
    expr = tmp_path / "expr.csv"
    expr.write_text("transcript_id,s1,s2\ntranscript:Os01t0001000-01,10,20\n",
                    encoding="utf-8")
    conc = fusion_iso.RiceIsoformConcordance(
        target_loci=["LOC_Os01g00010"],
        rap_msu_path=rap_msu, rap_gtf_path=gtf,
        ensembl_gff3_path=gff, expr_csv_path=expr,
    )
    inside = conc.evaluate_cut("LOC_Os01g00010", "Chr1", 1200)
    assert inside["rapdb_id"] == "Os01t0001000"
    assert inside["rapdb_cds_concordant"] is True
    assert inside["ensembl_n_isoforms"] == 1
    assert inside["ensembl_n_cds_hit"] == 1
    assert inside["ensembl_constitutive_cds"] is True
    assert inside["expr_weighted_iso_cov"] == 1.0
    outside = conc.evaluate_cut("LOC_Os01g00010", "Chr1", 500)
    assert outside["rapdb_cds_concordant"] is False
    assert outside["ensembl_constitutive_cds"] is False
    assert outside["expr_weighted_iso_cov"] == 0.0
    rows = [{
        "candidate": "LOC_Os01g00010", "guide_no": "1",
        "protospacer": "ACGT" * 5, "chrom": "Chr1", "cut_site": "1200",
        "in_domain": "yes",
    }]
    detail = fusion_iso.audit_guides_isoform(rows, conc)[0]
    assert detail["rapdb_cds_concordant"] == "true"


def test_thermo_qc_functions():
    seq = "GTCGTCAAGAACCTCGACGA"
    tm = fusion_qc.dna_nn_tm(seq)
    assert 50.0 < tm < 70.0
    assert abs(tm - fusion_qc.dna_nn_tm(fusion_qc._revcomp(seq))) < 0.05
    hairpin = "GCGCGCTTTTTGCGCGC"
    stem, dg = fusion_qc.dna_antiparallel_hairpin(hairpin)
    assert stem >= 5 and dg < 0.0
    run, ddg = fusion_qc.dna_3p_dimer("A" * 20, "T" * 20)
    assert run >= 15 and ddg < 0.0


def test_genotyping_audit_flags_bad_pair():
    rows = [
        {
            "candidate": "LOC_TEST", "guide_no": "1", "pair_no": "1",
            "fwd_name": "F1", "fwd_seq": "A" * 20,
            "rev_name": "R1", "rev_seq": "T" * 20,
            "seq_primer_name": "SQ1", "seq_primer_seq": "ACGTACGTACGTACGTACGT",
        },
        {
            "candidate": "LOC_TEST", "guide_no": "1", "pair_no": "2",
            "fwd_name": "F2", "fwd_seq": "GTCGTCAAGAACCTCGACGA",
            "rev_name": "R2", "rev_seq": "ACGTTGCAAGTCAGTACGTAC",
            "seq_primer_name": "SQ2", "seq_primer_seq": "ACGTACGTACGTACGTACGT",
        },
    ]
    detail, summary = fusion_qc.audit_amplicon_rows(rows)
    assert summary["n_rows"] == 2
    assert detail[0]["qc_status"] == "flag" and "dimer" in detail[0]["flags"]
    assert summary["n_rows_with_flag"] >= 1
    assert "tm_nn" in detail[1] or "fwd_tm_nn" in detail[1]


def test_protocol_promoter_compare():
    rows = [
        {"candidate": "G1", "guide_no": "1", "protospacer": "G" + "A" * 19},
        {"candidate": "G1", "guide_no": "2", "protospacer": "G" + "C" * 19},
        {"candidate": "G2", "guide_no": "1", "protospacer": "A" + "T" * 19},
        {"candidate": "G2", "guide_no": "2", "protospacer": "C" + "T" * 19},
    ]
    cmp = fusion_protocol.compare_promoter_layouts(rows)
    by = {r["candidate"]: r for r in cmp}
    # G1: current U6a(G)+U6c(G)=ok/ok; 2014 U3(A)+U6a(G)=mismatch/ok -> changed
    assert by["G1"]["current_n_19nt"] == 2
    assert by["G1"]["manual_n_19nt"] == 1
    assert by["G1"]["layout_changes_primer_rule"] == "yes"
    # G2: current mismatch/mismatch; manual ok/mismatch -> changed
    assert by["G2"]["current_n_19nt"] == 0
    assert by["G2"]["manual_n_19nt"] == 1
    summ = fusion_protocol.summarize_layout(cmp)
    assert summ["n_genes"] == 2
    assert summ["current_total_19nt"] == 2
    assert summ["manual_total_19nt"] == 2
