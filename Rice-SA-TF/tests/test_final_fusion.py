# -*- coding: utf-8 -*-
"""Tests for the final fusion release additions:
- aleph31 R-loop thermo bulge second model (fusion/thermo_bulge.py)
- T0 spanning-deletion PCR plan (fusion/spanning_pcr.py)
- dual-model consensus merge (fusion/run_fusion_audit.py)
"""
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
FUSION = ROOT / "modules" / "crispr" / "fusion"
CRISPR = ROOT / "modules" / "crispr"
for p in (str(FUSION), str(CRISPR)):
    if p not in sys.path:
        sys.path.insert(0, p)

import thermo_bulge as tb  # noqa: E402
import spanning_pcr as sp  # noqa: E402
import run_fusion_audit as rfa  # noqa: E402


def test_thermo_bulge_synthetic_hit_and_audit():
    guide = "GTCGTCAAGAACCTCGACGA"
    # plant a 1-bp DNA bulge off-target: guide with extra A after position 10
    site = guide[:10] + "A" + guide[10:] + "AGG"
    genome = {"Chr1": "ACGT" * 50 + site + "ACGT" * 50}
    idx = tb.BulgeOffTargetIndex(genome=genome)
    hits = idx.scan_bulges(guide, max_mm=2, exclude=("Chr1", 1))
    assert hits, "planted DNA 1-bp bulge should be detected"
    top = hits[0]
    assert top["bulge_type"] == "DNA_1bp"
    assert top["bulge_size"] == 1
    assert 0.0 < top["bulge_score"] <= 1.0
    assert top["thermo_prob"] > 0.0

    rows = [{"candidate": "G1", "guide_no": "1", "protospacer": guide,
             "chrom": "Chr1", "guide_start": "1"}]
    out = tb.audit_guides_thermo_bulge(rows, idx)
    assert len(out) == 1
    r = out[0]
    assert r["thermo_n_hits"] >= 1
    assert r["thermo_max_bulge_score"] > 0.6
    assert r["thermo_verdict"] == "high_ge06"
    assert r["thermo_top_type"] == "DNA_1bp"


def test_thermo_bulge_on_target_excluded():
    guide = "GTCGTCAAGAACCTCGACGA"
    # exact on-target locus at position 201; excluded by guide_start
    genome = {"Chr1": "ACGT" * 50 + guide + "AGG" + "ACGT" * 50}
    idx = tb.BulgeOffTargetIndex(genome=genome)
    rows = [{"candidate": "G1", "guide_no": "1", "protospacer": guide,
             "chrom": "Chr1", "guide_start": "201"}]
    out = tb.audit_guides_thermo_bulge(rows, idx)
    # no off-target bulge should remain after excluding the on-target site
    assert out[0]["thermo_max_bulge_score"] < 0.25 or out[0]["thermo_n_hits"] == 0


def test_load_genome_fasta(tmp_path):
    p = tmp_path / "g.fa"
    p.write_text(">Chr1 desc\nACGTacgt\n>Chr2\nTTTT\n", encoding="utf-8")
    g = tb.load_genome_fasta(p)
    assert g == {"Chr1": "ACGTACGT", "Chr2": "TTTT"}
    g2 = tb.load_genome_fasta(p, chroms=["Chr2"])
    assert g2 == {"Chr2": "TTTT"}


def test_spanning_pcr_plan_prefers_same_guide_pair():
    guides = [
        {"candidate": "G1", "guide_no": "1", "cut_site": "1000",
         "chrom": "Chr1", "protospacer": "A" * 20, "pam": "TGG"},
        {"candidate": "G1", "guide_no": "2", "cut_site": "1300",
         "chrom": "Chr1", "protospacer": "C" * 20, "pam": "TGG"},
    ]
    amps = []
    # g1 pair spanning both cuts (F=850, R=1500 -> WT=671)
    amps.append({"candidate": "G1", "guide_no": "1", "pair_no": "1",
                 "fwd_name": "G1-1F1", "fwd_seq": "A" * 20, "fwd_pos": "850",
                 "rev_name": "G1-1R1", "rev_seq": "T" * 20, "rev_pos": "1500"})
    # guide 2 F primer is too close to the left cut (950 > 1000-80=920),
    # so only cross-guide F1+R2 or the validated same-guide pair F1+R1 exist;
    # the same-guide pair must win even though F1+R2 is shorter.
    amps.append({"candidate": "G1", "guide_no": "2", "pair_no": "2",
                 "fwd_name": "G1-2F2", "fwd_seq": "A" * 20, "fwd_pos": "950",
                 "rev_name": "G1-2R2", "rev_seq": "T" * 20, "rev_pos": "1450"})
    plan, summ = sp.build_spanning_deletion_plan(guides, amps)
    assert summ["n_genes"] == 1 and summ["n_ready"] == 1
    row = plan[0]
    assert row["status"] == "ready"
    assert row["same_guide_pair"] == "yes"
    assert row["fwd_name"] == "G1-1F1" and row["rev_name"] == "G1-1R1"
    assert row["wt_product_bp"] == 670
    assert row["expected_del_product_bp"] == 370
    assert row["assay_class"] == "standard_le3000bp"
    assert row["fwd_cut_margin_bp"] >= 80 and row["rev_cut_margin_bp"] >= 80


def test_build_consensus_rows():
    bcfd = [
        {"candidate": "G1", "guide_no": "1", "protospacer": "A" * 20,
         "bcfd_max": 0.8, "bcfd_verdict": "fail_bulge_gate"},
        {"candidate": "G2", "guide_no": "1", "protospacer": "C" * 20,
         "bcfd_max": 0.2, "bcfd_verdict": "pass"},
        {"candidate": "G3", "guide_no": "1", "protospacer": "G" * 20,
         "bcfd_max": 0.55, "bcfd_verdict": "watch"},
    ]
    thermo = [
        {"candidate": "G1", "guide_no": "1", "protospacer": "A" * 20,
         "thermo_max_bulge_score": 0.7, "thermo_verdict": "high_ge06"},
        {"candidate": "G2", "guide_no": "1", "protospacer": "C" * 20,
         "thermo_max_bulge_score": 0.3, "thermo_verdict": "watch_ge025"},
        {"candidate": "G3", "guide_no": "1", "protospacer": "G" * 20,
         "thermo_max_bulge_score": 0.1, "thermo_verdict": "pass"},
    ]
    iso = [
        {"candidate": "G1", "guide_no": "1", "rapdb_cds_concordant": "True",
         "ensembl_constitutive_cds": "True", "expr_weighted_iso_cov": "1.0"},
        {"candidate": "G2", "guide_no": "1", "rapdb_cds_concordant": "False",
         "ensembl_constitutive_cds": "False", "expr_weighted_iso_cov": "0.5"},
        {"candidate": "G3", "guide_no": "1", "rapdb_cds_concordant": "True",
         "ensembl_constitutive_cds": "True", "expr_weighted_iso_cov": "1.0"},
    ]
    rows = rfa.build_consensus_rows(bcfd, thermo, iso)
    by = {(r["candidate"], r["guide_no"]): r for r in rows}
    assert by[("G1", "1")]["dual_bulge_flag"] == "dual_high"
    assert by[("G1", "1")]["watchlist_tier"] == "T0_dual_bulge_high"
    assert by[("G2", "1")]["dual_bulge_flag"] == "thermo_watch_only"
    assert by[("G2", "1")]["watchlist_tier"] == "T1_rapdb_discordant"
    assert by[("G3", "1")]["dual_bulge_flag"] == "bcfd_watch_only"
    assert by[("G3", "1")]["watchlist_tier"] == "T2_single_bulge_watch"
