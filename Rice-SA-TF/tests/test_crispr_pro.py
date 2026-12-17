# -*- coding: utf-8 -*-
"""Comprehensive unit & integration tests for Pro CRISPR-Cas9 rice KO suite.

Covers:
1. `knockout_bio` (antiparallel DNA NN thermo, Turner-2004 RNA MFE sgRNA folding,
   Graf 2019 toxic motifs, BsaI/diagnostic restriction checks, Bae 2014 MMEJ
   frameshift & in-frame trap, plant NMD, Shi 2015 null-allele probability,
   ZF-HD multi-domain merging, dual-guide excision synergy).
2. `offtarget_pro` (synthetic 1-bp DNA & RNA bulge detection on +/- strands,
   NGG & NAG PAMs, pos 1/10/19/20, mm=0 vs mm=1 dedup priority, vector-level
   union risk probability & co-cut exclusion).
3. `vector_assembler_zeng2018` (Potapov 2018 overhang orthogonality audit,
   2-cassette & 4-cassette Method-2 Golden Gate assembly into Pubi-H/Pubi-B,
   internal BsaI rejection, independent Biopython GenBank verifier).
4. `genotyping_pro` (paralog 3'-mismatch specificity & min-cost flow matching).
5. Full delivered Pro outputs across all 18 vectors (40 guides, 36 circular .gb
   expression plasmids, bulge audit including OsbZIP60 -> LOC_Os06g01320).
"""
from __future__ import annotations

import csv
import sys
from collections import Counter
from pathlib import Path

import pytest
from Bio import SeqIO

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "modules" / "crispr"))

import genotyping_pro as gp  # noqa: E402
import knockout_bio as kb  # noqa: E402
import offtarget_pro as otp  # noqa: E402
import vector_assembler_zeng2018 as va  # noqa: E402
from constants import PRIMER_SP_L1, PRIMER_SP_R, SGRNA_SCAFFOLD_76  # noqa: E402
from reference import revcomp  # noqa: E402


# =============================================================================
# 1. knockout_bio tests
# =============================================================================

def test_antiparallel_hairpin_vs_parallel_non_hairpin():
    """True antiparallel inverted repeat folds strongly; direct tandem repeat does not."""
    stem_hp, dg_hp = kb.dna_antiparallel_hairpin("GCGCGCAAAAGCGCGC")
    assert stem_hp >= 6 and dg_hp < -5.0
    # Tandem repeat of a non-self-complementary motif should NOT form a 6-bp hairpin
    stem_tr, dg_tr = kb.dna_antiparallel_hairpin("CGAACGAAAACGAACG")
    assert stem_tr < 6 and dg_tr > -3.0


def test_dna_3p_dimer_detection():
    """Complementary 3' ends trigger strong 3'-anchored dimer penalty."""
    run_bad, dg_bad = kb.dna_3p_dimer("AAAAAAAAAAAAAAAAACGTACGT", "TTTTTTTTTTTTTTTTACGTACGT")
    assert run_bad >= 6 and dg_bad < -6.0
    run_ok, dg_ok = kb.dna_3p_dimer("GCATGCATGCATGCAATTTT", "CGATCGATCGATCGAATTTT")
    assert run_ok < 4


def test_turner2004_canonical_scaffold_mfe_fold():
    """Exact Turner-2004 MFE folding of 76-nt SpCas9 scaffold recovers canonical 3-stem structure."""
    mfe, pairs = kb.rna_fold_mfe(SGRNA_SCAFFOLD_76)
    assert -18.5 <= mfe <= -15.0
    assert len(pairs) == len(SGRNA_SCAFFOLD_76)
    n_bp = sum(1 for i, j in enumerate(pairs) if j > i)
    assert n_bp >= 18


def test_sgrna_folding_distinguishes_broken_vs_intact_scaffold():
    """Broken COK01 baseline spacer destroys scaffold; optimized spacer preserves it."""
    broken = kb.sgrna_folding_profile("TGTTGCACTGTCTTTGTAGC", None)
    intact = kb.sgrna_folding_profile("GCTTAAGCAGGAGCTACTAT", "OsU6b")
    assert broken["scaffold_preserved_frac"] < 0.25
    assert broken["folding_score"] < 0.50
    assert intact["scaffold_preserved_frac"] >= 0.90
    assert intact["folding_score"] >= 0.78


def test_graf_toxic_motifs_and_restriction_checks():
    """Graf 2019 toxic 3'-GCC / 3'-TT / endT and internal BsaI/MluI/SpeI detection."""
    m_gcc = kb.graf_and_rice_motifs("ACGTACGTACGTACGTAGCC")
    assert m_gcc["graf_gcc"] is True and m_gcc["motif_score"] < 0.80
    m_tt = kb.graf_and_rice_motifs("ACGTACGTACGTACGTATTT")
    assert m_tt["graf_tt"] is True and m_tt["end_t"] is True
    m_clean = kb.graf_and_rice_motifs("GCTTAAGCAGGAGCTACTAT")
    assert m_clean["graf_gcc"] is False and m_clean["graf_tt"] is False

    rc_bsai = kb.cassette_restriction_check("ACGTGGTCTCACGTACGTAC")
    assert rc_bsai["has_bsai"] is True
    rc_bsai_rc = kb.cassette_restriction_check("ACGTGAGACCACGTACGTAC")
    assert rc_bsai_rc["has_bsai"] is True
    rc_ok = kb.cassette_restriction_check("GCTTAAGCAGGAGCTACTAT", "OsU6b")
    assert rc_ok["has_bsai"] is False and rc_ok["has_mlui"] is False and rc_ok["has_spei"] is False


def test_mmej_frameshift_inframe_trap():
    """Direct 6-bp non-periodic microhomology separated by 6 bp triggers an in-frame MMEJ trap."""
    flank_trap = "TACGATCAGTCGTAGCATCGCTACGGCTACGATGCTAGCATCGTAGCTAG"
    # cut_idx=25 sits directly between the two GCTACG copies (pos 19..24 and 25..30 -> d=6)
    res_trap = kb.predict_frameshift(flank_trap, 25, "TCGTAGCATCGCTACGAGGC")
    assert res_trap["inframe_mh_trap"] is True
    assert res_trap["mmej_oof_ratio"] < 0.65

    # 7-bp separated repeat (extra 'A' between copies -> d=7 out-of-frame)
    flank_oof = "TACGATCAGTCGTAGCATCGCTACGAGCTACGATGCTAGCATCGTAGCTA"
    res_oof = kb.predict_frameshift(flank_oof, 26, "CGTAGCATCGCTACGATGGA")
    assert res_oof["inframe_mh_trap"] is False
    assert res_oof["frameshift_prob"] > res_trap["frameshift_prob"]


def test_dual_guide_synergy_oof_vs_inframe():
    """Out-of-frame dual-guide excision beats same-distance in-frame excision."""
    gd = {"dom_intervals": [(50, 300, "PF03106")], "cds_len": 900}
    g1 = {"cut_site": "1100", "act_score": 0.75, "ko": {"cds_offset": 100, "ko_efficacy": 0.85}}
    g2_oof = {"cut_site": "1161", "act_score": 0.75, "ko": {"cds_offset": 161, "ko_efficacy": 0.85}}  # 61 bp (OOF)
    g2_inf = {"cut_site": "1160", "act_score": 0.75, "ko": {"cds_offset": 160, "ko_efficacy": 0.85}}  # 60 bp (in-frame)
    s_oof = kb.dual_guide_synergy(g1, g2_oof, gd)
    s_inf = kb.dual_guide_synergy(g1, g2_inf, gd)
    assert s_oof["span_oof"] is True and s_inf["span_oof"] is False
    assert s_oof["synergy_score"] > s_inf["synergy_score"]


# =============================================================================
# 2. offtarget_pro (Bulge & Vector Union Risk) tests
# =============================================================================

def test_bulge_index_detects_dna_and_rna_bulges_both_strands_and_pams():
    """Synthetic 1-bp DNA & RNA bulges across distal/mid/proximal positions, +/- strands, NGG/NAG."""
    guide = "ACGTAGCTGATCGATCGTAG"  # 20 nt
    # Insert 1 extra 'T' at pos 10 (DNA bulge, 21 nt) on + strand with AGG PAM
    dna_b_mid = guide[:10] + "T" + guide[10:] + "AGG"
    # Insert 1 extra 'C' at pos 19 (PAM-proximal DNA bulge, 21 nt) on - strand with CGG PAM
    dna_b_prox = revcomp(guide[:19] + "C" + guide[19:] + "CGG")
    # Delete 1 base at pos 2 (distal RNA bulge, 19 nt) on + strand with AAG (NAG) PAM
    rna_b_dist = guide[:2] + guide[3:] + "AAG"
    # Delete 1 base at pos 18 (proximal RNA bulge, 19 nt) on - strand with TGG PAM
    rna_b_prox = revcomp(guide[:18] + guide[19:] + "TGG")

    pad = "ATATATATATATATATATAT"
    mini = {
        "c1": pad + dna_b_mid + pad + rna_b_dist + pad,
        "c2": pad + dna_b_prox + pad + rna_b_prox + pad,
    }
    bidx = otp.BulgeOffTargetIndex(mini, include_nag=True)
    hits = bidx.scan_bulges(guide, max_mm=1)

    types_found = {(h["chrom"], h["strand"], h["bulge_type"], h["mismatches"]) for h in hits}
    assert ("c1", "+", "DNA_1bp", 0) in types_found
    assert ("c1", "+", "RNA_1bp", 0) in types_found
    assert ("c2", "-", "DNA_1bp", 0) in types_found
    assert ("c2", "-", "RNA_1bp", 0) in types_found


def test_bulge_dedup_prefers_zero_mismatch_and_union_risk_math():
    """0-mm slipped bulge must beat 1-mm alternative alignment; union cleavage = 1 - prod(1-p)."""
    guide = "CCTGGCGGTGAGGTCGGCGA"
    # 1 extra G in the G-run (slipped 0-mm DNA bulge)
    slipped = "CCTGGCGGTGAGGTCGGGCGA" + "GGG"
    bidx = otp.BulgeOffTargetIndex({"c1": "ATATATATAT" + slipped + "ATATATATAT"}, include_nag=True)
    hits = bidx.scan_bulges(guide, max_mm=1)
    assert len(hits) == 1
    assert hits[0]["mismatches"] == 0 and hits[0]["bulge_type"] == "DNA_1bp"
    assert hits[0]["score"] >= 0.45

    # Vector union cleavage probability exactness: two guides hitting same site at p=0.4 and p=0.5
    class _DummyCtx:
        sa_synth_genes = {"LOC_SA1"}
        family_homologs = {"WRKY": {"LOC_PAR1"}}

    sk = ("Chr1", 100, 119, "+")
    g1 = {
        "mm_risk_sites": {
            sk: {"cfd": 0.4, "host": "LOC_SA1", "region": "CDS", "seed_mm": 0,
                 "bio_weight": 10.0, "bio_region": "CDS", "bio_host": "LOC_SA1"},
            ("Chr1", 200, 219, "+"): {"cfd": 0.5, "host": "COCUT_G", "region": "CDS",
                                      "seed_mm": 1, "bio_weight": 1.0, "bio_region": "CDS", "bio_host": "COCUT_G"},
        },
        "bulge_risk_sites": {},
    }
    g2 = {
        "mm_risk_sites": {
            sk: {"cfd": 0.5, "host": "LOC_SA1", "region": "CDS", "seed_mm": 1,
                 "bio_weight": 10.0, "bio_region": "CDS", "bio_host": "LOC_SA1"},
        },
        "bulge_risk_sites": {},
    }
    r = otp.compute_vector_offtarget_risk([g1, g2], {"WRKY"}, _DummyCtx(), cocut_hosts={"COCUT_G"})
    expected_u = 1.0 - (1.0 - 0.4) * (1.0 - 0.5)  # 0.70
    assert abs(r["union_max"] - expected_u) < 1e-6
    assert abs(r["sa_gene_cfd"] - expected_u) < 1e-6
    assert r["n_sites"] == 1  # COCUT_G excluded


# =============================================================================
# 3. vector_assembler_zeng2018 tests
# =============================================================================

def test_potapov_overhang_audit():
    ok = va.audit_golden_gate_overhangs(["ACCG", "CAGC", "GTTA", "CGAG"])
    assert ok["pass"] is True
    bad_pal = va.audit_golden_gate_overhangs(["ACCG", "ACGT", "CGAG"])
    assert bad_pal["pass"] is False and "ACGT" in bad_pal["palindromes"]
    bad_h1 = va.audit_golden_gate_overhangs(["ACCG", "ACCA", "CGAG"])
    assert bad_h1["pass"] is False and len(bad_h1["near_hamming1"]) >= 1


def test_zeng2018_assembler_rejects_internal_bsai_and_assembles_clean_vector(tmp_path):
    asm = va.Zeng2018Assembler()
    bad_c = asm.simulate_cassette("OsU6a", "ACGTGGTCTCACGTACGTAC", "B-R", "2")
    assert bad_c["feasible"] is False

    specs = [
        {"cassette_no": 1, "candidate": "TEST1", "gene_guide_no": 1, "promoter": "OsU6a",
         "protospacer": "GCAATCGTCCGGGAATTCGG", "primer_fwd_name": "gRT1", "primer_rev_name": "OsU6aT1"},
        {"cassette_no": 2, "candidate": "TEST1", "gene_guide_no": 2, "promoter": "OsU6c",
         "protospacer": "GGTCGTACTTGTGCGTGCAC", "primer_fwd_name": "gRT2", "primer_rev_name": "OsU6cT2"},
    ]
    res = asm.assemble_vector("TESTV", "Test2x", specs, backbone_key="Pubi-H")
    assert res["bsai_sites_final"] == 0
    assert res["overhang_audit"]["pass"] is True
    assert all(r["readable_le800bp"] == "PASS" for r in res["sequencing_plan"])
    gb_file = tmp_path / "test.gb"
    SeqIO.write(res["seq_record"], str(gb_file), "genbank")
    bb_gb = va.PLASMID_DIR / va.BACKBONE_PLASMIDS["Pubi-H"]["gb"]
    checks = va.verify_assembled_genbank(gb_file, res, bb_gb)
    assert all(ok for _, ok, _ in checks), [c for c in checks if not c[1]]


# =============================================================================
# 4. genotyping_pro tests
# =============================================================================

def test_genotyping_paralog_specificity_and_min_cost_matching():
    oligo = "GCTAGCTAGCTAGCTAGCTA"
    # Exact match in paralog window -> (0, 0), fails specificity
    win_exact = "TTTTTTTTTT" + oligo + "TTTTTTTTTT"
    tmm, pmm = gp.paralog_best(oligo, [("P1", win_exact, gp.build_seed_index(win_exact))])
    assert (tmm, pmm) == (0, 0) and not gp.passes_paralog_specificity(tmm, pmm)

    # 3 mismatches including 1 in 3' 8-nt -> passes specificity
    mut = "A" + oligo[1:5] + "A" + oligo[6:17] + "G" + oligo[18:]
    win_mut = "TTTTTTTTTT" + mut + "TTTTTTTTTT"
    tmm2, pmm2 = gp.paralog_best(oligo, [("P1", win_mut, gp.build_seed_index(win_mut))])
    assert tmm2 == 3 and pmm2 == 1 and gp.passes_paralog_specificity(tmm2, pmm2)

    # Min-cost flow matching chooses 2 disjoint low-cost edges
    edges = [
        (0, 0, 1.0, "e00"), (0, 1, 5.0, "e01"),
        (1, 0, 5.0, "e10"), (1, 1, 1.2, "e11"),
    ]
    cost, picked = gp._min_cost_matching(2, 2, edges, k=2)
    assert abs(cost - 2.2) < 1e-9
    assert [p for _, p in picked] == ["e00", "e11"]


def test_batch_genome_exact_counts_parity():
    """Vectorized 13-mer LUT exact counter must match naive scan across strands, copies & Ns."""
    o_uniq = "ACGTAGCTGATCGATCGTAG"
    o_dup = "CGTACGTACGTACGTTAGCA"
    o_pal = "ACGTACGTACGTACGTACGT"  # revcomp == self
    o_miss = "GGGGAAACCCCTTTAAAGGG"
    mini = {
        "c1": "NNNN" + o_uniq + "TTTT" + o_dup + "NNNN" + o_pal + "AAAA",
        "c2": "CCCC" + revcomp(o_dup) + "GGGG",
    }
    fast = gp.batch_genome_exact_counts([o_uniq, o_dup, o_pal, o_miss], genome=mini)
    assert fast[o_uniq] == 1
    assert fast[o_dup] == 2
    assert fast[o_pal] == 1
    assert fast[o_miss] == 0


# =============================================================================
# 5. End-to-End Integration Tests on Delivered Pro Outputs
# =============================================================================

def test_delivered_pro_suites_quality_and_zero_defects():
    out = ROOT / "results" / "09_crispr"
    pro = out / "pro_design"
    if not pro.exists():
        pytest.skip("pro_design outputs not generated yet")

    total_guides = 0
    for suite, exp_g in (
        ("coknock_4cassette", 8),
        ("high_assoc_2cassette", 10),
        ("other_family_high_assoc", 22),
    ):
        sdir = out / suite
        sel = list(csv.DictReader(open(sdir / "guides_selected.tsv", encoding="utf-8"), delimiter="\t"))
        assert len(sel) == exp_g
        total_guides += len(sel)

        # Every selected guide: clean bad_mark, CFD<=0.6, 0 Graf toxic, 0 BsaI
        for r in sel:
            assert r["bad_mark"] == ""
            assert float(r["off_max_cfd"]) <= 0.6 + 1e-9
            mot = kb.graf_and_rice_motifs(r["protospacer"])
            assert not mot["graf_gcc"] and not mot["graf_tt"], f"{suite}:{r['candidate']}"
            assert not kb.cassette_restriction_check(r["protospacer"])["has_bsai"]

        # 0 CDS 1-bp bulge hits across all selected guides
        vqc = list(csv.DictReader(open(sdir / "vector_qc.tsv", encoding="utf-8"), delimiter="\t"))
        assert len(vqc) == exp_g
        assert all(int(r["bulge_n_cds_vec"]) == 0 for r in vqc)
        assert all(float(r["fold_score"]) >= 0.58 for r in vqc)
        assert all(float(r["p_null_shi"]) >= 0.35 for r in vqc)

        # Zero duplicate non-universal ordered oligos & 6 distinct pairs per guide
        order = list(csv.DictReader(open(sdir / "primers_order.tsv", encoding="utf-8"), delimiter="\t"))
        non_u = [r["seq"] for r in order if r["candidate"] != ""]
        assert len(non_u) == len(set(non_u)), f"{suite} has duplicate ordered oligos"

        gqc = list(csv.DictReader(open(sdir / "genotyping_qc.tsv", encoding="utf-8"), delimiter="\t"))
        assert len(gqc) == exp_g * 6
        assert all(int(r["fwd_genome_copies"]) == 1 and int(r["rev_genome_copies"]) == 1 for r in gqc)
        assert all(int(r["sq_genome_copies"]) == 1 for r in gqc if r.get("sq_mode") == "shared_SQ")
        assert all(65 <= int(r["sq_dist_to_target"]) <= 700 for r in gqc)
        assert all(int(r["cut_margin_fwd"]) >= 80 and int(r["cut_margin_rev"]) >= 80 for r in gqc)
    assert total_guides == 40


def test_delivered_36_circular_plasmids_and_pro_tables():
    pro = ROOT / "results" / "09_crispr" / "pro_design"
    if not pro.exists():
        pytest.skip("pro_design outputs not generated yet")

    dig = list(csv.DictReader(open(pro / "digest_plan.tsv", encoding="utf-8"), delimiter="\t"))
    assert len(dig) == 36
    for r in dig:
        gbp = pro / "vectors" / r["gb_file"]
        assert gbp.exists()
        rec = SeqIO.read(str(gbp), "genbank")
        seq = str(rec.seq).upper()
        assert len(seq) == int(r["length_bp"])
        assert len(va._find_circular_sites(seq, "GGTCTC")) == 0
        assert len(va._find_circular_sites(seq, "GAGACC")) == 0
        assert len(va._find_all(seq, PRIMER_SP_L1)) == 1
        assert len(va._find_all(seq, revcomp(PRIMER_SP_R))) == 1

    ov = list(csv.DictReader(open(pro / "overhang_audit.tsv", encoding="utf-8"), delimiter="\t"))
    assert len(ov) == 18 and all(r["potapov_audit"] == "PASS" for r in ov)

    sp = list(csv.DictReader(open(pro / "sequencing_plan.tsv", encoding="utf-8"), delimiter="\t"))
    assert len(sp) == 80 and all(r["readable_le800bp"] == "PASS" for r in sp)

    ver = list(csv.DictReader(open(pro / "vector_assembly_verification.tsv", encoding="utf-8"), delimiter="\t"))
    assert len(ver) >= 360 and all(r["status"] == "PASS" for r in ver)

    bench = list(csv.DictReader(open(pro / "strategy_benchmark.tsv", encoding="utf-8"), delimiter="\t"))
    s4 = [r for r in bench if r["strategy"] == "S4_Pareto_TOPSIS"]
    assert len(s4) == 18
    assert all(float(r["robust_top3_rate"]) >= 0.80 for r in s4)

    blg = list(csv.DictReader(open(pro / "bulge_audit_osbzip60_and_all.tsv", encoding="utf-8"), delimiter="\t"))
    assert any(
        r["category"] == "OsbZIP60_lead_case" and r["host_locus"] == "LOC_Os06g01320"
        for r in blg
    )
    s4_cds_blg = [
        r for r in blg
        if r["strategy"] == "S4_Pareto_TOPSIS"
        and r["host_region"] == "CDS"
        and "intended co-knockout partner" not in r["note"]
    ]
    assert len(s4_cds_blg) == 0
