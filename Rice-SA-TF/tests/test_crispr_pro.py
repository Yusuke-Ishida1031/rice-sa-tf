# -*- coding: utf-8 -*-
"""Comprehensive unit & integration tests for Pro CRISPR-Cas9 rice KO suite (V2).

Covers:
1. `reference` (plus/minus multi-exon `spliced_pos_of_cds_offset` round-trip).
2. `knockout_bio` (DNA_NN4 Tm parity with Biopython + selfcomp, antiparallel DNA
   hairpin & full-length 3'-to-5' dimer, Sugimoto 1995 rA:dT vs rU:dA asymmetry
   & CRISPRoff net R-loop, Turner-2004 RNA MFE folding with 3'-UUUU tail and
   positive internal-loop costs, Graf 2019 toxic motifs & BsaI checks, strict
   cross-break Bae 2014 MMEJ + d=1 homopolymer + 16-dinucleotide +1 insertion,
   exact inter-base dual-guide excision synergy on +/- genes, plant NMD with
   native 3'-UTR + 3'-UTR EJC + readthrough + monocot +5 C inter-domain alt-ATG
   + WKRYGQK core motif, protein-space merged InterPro domains on LOC_Os09g24820.1,
   and RAP-DB 2026 / Ensembl 57 / PRJDB13649 `RiceIsoformConcordance`).
3. `offtarget_pro` (V2 `BulgeOffTargetIndex` exhaustive synthetic tiers:
   1-bp+2mm, RNA b=19, 2-bp+1mm, NGA PAM, PAM-keyed dedup, artificial bpos=1
   suppression, CRISPRoff/uCRISPR `score_rloop_bulge`; `RiceBioContext` V2
   cut_site vs guide_start, KAT1 overlapped 2-kb SA promoter, BEBT RAP-DB TSS,
   and PAM-unified `compute_vector_offtarget_risk`).
4. `vector_assembler_zeng2018` (Potapov 2018 overhang audit, 2-cassette assembly,
   internal BsaI rejection, independent Biopython GenBank verifier).
5. `genotyping_pro` (paralog 3'-mismatch specificity, min-cost flow matching,
   exact 13-mer genome copy counter, asymmetric spanning flank search &
   self-dimer rejection).
6. End-to-end integration tests on delivered Pro outputs (18 vectors, 40 guides,
   36 circular `.gb` plasmids, bulge audit).
"""
from __future__ import annotations

import csv
import random
import sys
from pathlib import Path

import numpy as np
import pytest
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqUtils import MeltingTemp as mt

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "modules" / "crispr"))

import genotyping_pro as gp  # noqa: E402
import knockout_bio as kb  # noqa: E402
import offtarget_pro as otp  # noqa: E402
import vector_assembler_zeng2018 as va  # noqa: E402
from constants import PRIMER_SP_L1, PRIMER_SP_R, SGRNA_SCAFFOLD_76  # noqa: E402
from reference import (  # noqa: E402
    Transcript,
    domain_genomic_interval,
    load_genome,
    load_locus_transcripts,
    load_pfam,
    load_transcripts,
    revcomp,
)


# =============================================================================
# Shared module-scoped fixtures (avoid repeated disk parses across tests)
# =============================================================================

@pytest.fixture(scope="module")
def rice_tx_and_ctx():
    tx_all = load_transcripts()
    by_locus = load_locus_transcripts(tx_all)
    bio_ctx = otp.RiceBioContext(tx_all, by_locus)
    return tx_all, by_locus, bio_ctx


@pytest.fixture(scope="module")
def rice_chr9_11():
    return load_genome(["Chr9", "Chr11"])


# =============================================================================
# 1. reference.py coordinate round-trip tests
# =============================================================================

def test_reference_spliced_pos_roundtrip_plus_and_minus_strands():
    """`cds_offset_of_genomic(spliced_pos_of_cds_offset(off)[0]) == off` on +/- multi-exon transcripts."""
    cds_segs = [(100, 129), (200, 244), (300, 329)]  # 30 + 45 + 30 = 105 bp

    for strand in ("+", "-"):
        t = Transcript(f"SYN_{strand}.1", f"SYN_{strand}", "Chr1", strand)
        t.exons = list(cds_segs)
        t.cds = list(cds_segs)
        t.finalize()
        assert t.spliced_len == 105

        mapped = []
        for off in range(1, t.spliced_len + 1):
            g1, g2 = t.spliced_pos_of_cds_offset(off)
            assert g1 == g2
            assert t.cds_offset_of_genomic(g1) == off
            mapped.append(g1)

        if strand == "+":
            assert mapped == sorted(mapped) and mapped[0] == 100 and mapped[-1] == 329
        else:
            assert mapped == sorted(mapped, reverse=True)
            assert mapped[0] == 329 and mapped[29] == 300 and mapped[30] == 244 and mapped[-1] == 100
            # Domain spanning exons 1..3 on minus strand (protein aa 5..30 -> CDS 13..90)
            lo, hi = domain_genomic_interval(t, "PF_TEST", 5, 30)
            assert lo < hi
            assert t.cds_offset_of_genomic(hi) == 13
            assert t.cds_offset_of_genomic(lo) == 90


# =============================================================================
# 2. knockout_bio tests (Round-1 updated + Round-2 V2 biophysics & biology)
# =============================================================================

def test_antiparallel_hairpin_vs_parallel_non_hairpin():
    """True antiparallel inverted repeat folds strongly (PCR salt-corrected); direct repeat does not."""
    stem_hp, dg_hp = kb.dna_antiparallel_hairpin("GCGCGCAAAAGCGCGC")
    assert stem_hp >= 6 and dg_hp < -4.0
    # Tandem repeat of a non-self-complementary motif should NOT form a 6-bp hairpin
    stem_tr, dg_tr = kb.dna_antiparallel_hairpin("CGAACGAAAACGAACG")
    assert stem_tr < 6 and dg_tr > -3.0


def test_dna_nn_tm_matches_biopython_and_palindromic_selfcomp():
    """`dna_nn_tm` matches Biopython Tm_NN(DNA_NN4, Na=50, Mg=1.5, dNTPs=0.2, saltcorr=5) within 0.1 C."""
    for s in ("GCTTAAGCAGGAGCTACTAT", "CATCCTGAAAGAAACTCCTA", "CGATCGATCGGTAGCTAGCTAC"):
        t_kb = kb.dna_nn_tm(s, ct_uM=0.25, na_mM=50.0, mg_mM=1.5, dntp_mM=0.2)
        t_bp = mt.Tm_NN(
            Seq(s), nn_table=mt.DNA_NN4, Na=50, Mg=1.5, dNTPs=0.2,
            dnac1=125, dnac2=125, saltcorr=5,
        )
        assert abs(t_kb - t_bp) <= 0.1, f"{s}: kb={t_kb} bp={t_bp}"

    # Palindromic self-complementary oligos use ln(ct) + symmetry entropy -1.4
    for pal in ("ACGTACGTACGTACGTACGT", "CATGCATGCATGCATGCATG"):
        assert pal == revcomp(pal)
        t_kb = kb.dna_nn_tm(pal, ct_uM=0.25, na_mM=50.0, mg_mM=1.5, dntp_mM=0.2)
        t_bp_sc = mt.Tm_NN(
            Seq(pal), nn_table=mt.DNA_NN4, Na=50, Mg=1.5, dNTPs=0.2,
            dnac1=250, dnac2=0, saltcorr=5, selfcomp=True,
        )
        t_bp_nonsc = mt.Tm_NN(
            Seq(pal), nn_table=mt.DNA_NN4, Na=50, Mg=1.5, dNTPs=0.2,
            dnac1=125, dnac2=125, saltcorr=5, selfcomp=False,
        )
        assert abs(t_kb - t_bp_sc) <= 0.1, f"{pal}: kb={t_kb} bp_sc={t_bp_sc}"
        assert abs(t_kb - t_bp_nonsc) > 0.5


def test_dna_3p_dimer_detection():
    """Complementary 3' ends trigger strong 3'-anchored dimer penalty."""
    run_bad, dg_bad = kb.dna_3p_dimer("AAAAAAAAAAAAAAAAACGTACGT", "TTTTTTTTTTTTTTTTACGTACGT")
    assert run_bad >= 6 and dg_bad < -6.0
    run_ok, dg_ok = kb.dna_3p_dimer("GCATGCATGCATGCAATTTT", "CGATCGATCGATCGAATTTT")
    assert run_ok < 4


def test_dna_3p_dimer_catches_full_length_3p_to_5p_dimer():
    """Full-length `dna_3p_dimer` catches 3'-to-5' complementarity well beyond the last 12 nt."""
    # a's 3'-terminal 8 nt ('CGATGCGA') is exact revcomp of b's 5'-terminal 8 nt ('TCGCATCG');
    # b's last 12 nt is pure 'A's with zero complementarity to a's last 12 nt.
    a = "AAAAAAAAAAAAAAAA" + "CGATGCGA"
    b = "TCGCATCG" + "AAAAAAAAAAAAAAAA"
    run_ab, dg_ab = kb.dna_3p_dimer(a, b)
    run_ba, dg_ba = kb.dna_3p_dimer(b, a)
    assert run_ab >= 8 and dg_ab < -7.0
    assert (run_ba, dg_ba) == (run_ab, dg_ab)

    # Control: replacing b's 5' anchor removes the 3'-anchored dimer
    b_clean = "CCCCCCCC" + "AAAAAAAAAAAAAAAA"
    run_ok, dg_ok = kb.dna_3p_dimer(a, b_clean)
    assert run_ok <= 2 and dg_ok >= -1.0


def test_sugimoto_rna_dna_asymmetry_and_crisproff_net_rloop():
    """Sugimoto 1995 rA:dT vs rU:dA asymmetry & Alkan 2018 CRISPRoff net R-loop energy."""
    prof_a = kb.rna_dna_hybrid_dg("A" * 20)   # rA:dT (-1.01 kcal/mol/step)
    prof_u = kb.rna_dna_hybrid_dg("T" * 20)   # rU:dA (-0.21 kcal/mol/step)
    assert abs(prof_a["dg_dna_open_20"] - prof_u["dg_dna_open_20"]) < 1e-6
    assert prof_a["dg_hybrid_20"] < prof_u["dg_hybrid_20"] - 10.0
    assert prof_a["dg_hybrid_seed8"] < prof_u["dg_hybrid_seed8"] - 4.0
    assert prof_a["dg_rloop_net"] < prof_u["dg_rloop_net"] - 10.0

    bal = kb.rna_dna_hybrid_dg("GCTTAAGCAGGAGCTACTAT")
    expected_net = bal["dg_hybrid_20"] - 0.81 * bal["dg_dna_open_20"]
    assert abs(bal["dg_rloop_net"] - expected_net) < 0.01
    assert bal["rloop_score"] > prof_u["rloop_score"] + 0.3


def test_turner2004_canonical_scaffold_mfe_fold():
    """Exact Turner-2004 MFE folding of 80-nt transcribed scaffold preserves G60-U76 terminator stem."""
    scaf80 = SGRNA_SCAFFOLD_76 + "UUUU"
    mfe, pairs = kb.rna_fold_mfe(scaf80)
    assert -17.0 <= mfe <= -14.5
    assert len(pairs) == len(scaf80) == 80
    n_bp = sum(1 for i, j in enumerate(pairs) if j > i)
    assert n_bp >= 18
    assert pairs[60] == 76 and pairs[76] == 60


def test_turner2004_internal_loop_positive_energy():
    """Turner-2004 internal loop costs are strictly positive (1x1 C-C > +1.0 kcal/mol)."""
    # 1x1 C-C internal loop closed by G-C pairs (p1=2, p2=2) and A-U pairs (p1=0, p2=3)
    dg_cc_gc = kb._int_dg(1, 1, 2, 2, rna="GCAAAACC", i=0, j=7, p=2, q=5)
    dg_cc_au = kb._int_dg(1, 1, 0, 3, rna="ACAAAACU", i=0, j=7, p=2, q=5)
    assert dg_cc_gc > 1.0
    assert dg_cc_au > dg_cc_gc + 1.0

    # 1x2 and 2x2 internal loops are also positive
    assert kb._int_dg(1, 2, 2, 2, rna="GCAAAAACC", i=0, j=8, p=2, q=5) > 0.0
    assert kb._int_dg(2, 2, 2, 2, rna="GCCAAAACCC", i=0, j=9, p=3, q=6) > 0.0

    # Full MFE: inserting a C-C 1x1 mismatch into a strong stem destabilizes MFE
    mfe_intact, _ = kb.rna_fold_mfe("GGGCGCUUCGGCGCCC")
    mfe_cc_mm, _ = kb.rna_fold_mfe("GGGCCGCUUCGGCGCCCC")
    assert mfe_cc_mm > mfe_intact


def test_sgrna_folding_distinguishes_broken_vs_intact_scaffold():
    """Scaffold-complementary spacer disrupts canonical scaffold & seed; clean spacer preserves it."""
    broken = kb.sgrna_folding_profile("TTTTCGTTGATAACGGACTA", None)
    intact = kb.sgrna_folding_profile("GCTTAAGCAGGAGCTACTAT", "OsU6b")
    assert broken["scaffold_preserved_frac"] <= 0.60
    assert broken["folding_score"] < 0.55
    assert broken["seed_unpaired_frac"] < 0.20
    assert intact["scaffold_preserved_frac"] >= 0.90
    assert intact["folding_score"] >= 0.75
    assert intact["terminator_stem_intact"] is True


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


def test_predict_frameshift_cross_break_homopolymer_and_dinuc_ins1():
    """Strict cross-break MH (no same-side matches), d=1 homopolymer del, and 16-dinuc +1 ins."""
    # 1) Illegal same-side 9-bp direct repeat purely left of cut_idx=30 (start=2, start+d=14 < 30)
    #    with no long repeat spanning the break -> must NOT trigger an in-frame trap!
    left_same_side = "AACGTTACGGCCCAACGTTACGGCCCTAGC"  # len 30; 'CGTTACGGCC' repeats at [2..12) and [14..24)
    right_distinct = "GTACGTATGATCAGTCTGACTAGTCGAATC"
    res_ss = kb.predict_frameshift(left_same_side + right_distinct, 30, "GTTACGGCCCTAGCGTACGT")
    assert res_ss["top_mh_len"] < 6
    assert res_ss["inframe_mh_trap"] is False

    # 2) d=1 homopolymer deletion when left[-1] == right[0] vs non-homopolymer
    flank_hom = "ATCGATCGTAGCTGATCGATG" + "GGGG" + "CGATCGTAGCTAGCTAGCTA"
    res_hom = kb.predict_frameshift(flank_hom, 23, "GCTGATCGATGGGGCGATCG")
    flank_non = "ATCGATCGTAGCTGATCGATG" + "GTCG" + "CGATCGTAGCTAGCTAGCTA"
    res_non = kb.predict_frameshift(flank_non, 23, "GCTGATCGATGGTCCGATCG")
    assert res_hom["homopolymer_d1"] is True
    assert res_non["homopolymer_d1"] is False

    # 3) 16-dinucleotide (-4, -3) SpCas9 +1 templated insertion: TA >> GG
    neutral_flank = "ATCGATCTGACGTACGCTAGTCAGTCGTAGCATCGACTAGCTGATCGTAC"
    ps_ta = "ACGTACGTACGTACGTTAGC"  # ps[16:18] == "TA"
    ps_gg = "ACGTACGTACGTACGTGGGC"  # ps[16:18] == "GG"
    r_ta = kb.predict_frameshift(neutral_flank, 25, ps_ta)
    r_gg = kb.predict_frameshift(neutral_flank, 25, ps_gg)
    assert r_ta["ins1_propensity"] > r_gg["ins1_propensity"] + 0.25
    assert r_ta["frameshift_prob"] > r_gg["frameshift_prob"]


def test_dual_guide_synergy_oof_vs_inframe():
    """Out-of-frame dual-guide excision beats same-distance in-frame excision."""
    gd = {"strand": "+", "dom_intervals": [(50, 300, "PF03106")], "cds_len": 900}
    g1 = {"cut_site": "1100", "strand": "+", "act_score": 0.75, "ko": {"cds_offset": 100, "ko_efficacy": 0.85}}
    g2_oof = {"cut_site": "1161", "strand": "+", "act_score": 0.75, "ko": {"cds_offset": 161, "ko_efficacy": 0.85}}
    g2_inf = {"cut_site": "1160", "strand": "+", "act_score": 0.75, "ko": {"cds_offset": 160, "ko_efficacy": 0.85}}
    s_oof = kb.dual_guide_synergy(g1, g2_oof, gd)
    s_inf = kb.dual_guide_synergy(g1, g2_inf, gd)
    assert s_oof["span_oof"] is True and s_inf["span_oof"] is False
    assert s_oof["synergy_score"] > s_inf["synergy_score"]


def test_dual_guide_synergy_exact_interbase_dsb_opposite_strands():
    """Exact 0-based inter-base DSB `span_cds_bp` & `span_oof` on opposite-strand pairs (+/- genes)."""
    # Plus-strand gene: g1(+) at cut=1100 (dsb_cds=100), g2(-) at cut=1161 (dsb_cds=160 -> 60 bp IN-FRAME!)
    gd_p = {"strand": "+", "dom_intervals": [(50, 300, "PF03106")], "cds_len": 900}
    g1_p = {"cut_site": "1100", "strand": "+", "act_score": 0.75, "ko": {"cds_offset": 100, "ko_efficacy": 0.85}}
    g2_m_inf = {"cut_site": "1161", "strand": "-", "act_score": 0.75, "ko": {"cds_offset": 161, "ko_efficacy": 0.85}}
    g2_m_oof = {"cut_site": "1162", "strand": "-", "act_score": 0.75, "ko": {"cds_offset": 162, "ko_efficacy": 0.85}}
    r_p_inf = kb.dual_guide_synergy(g1_p, g2_m_inf, gd_p)
    r_p_oof = kb.dual_guide_synergy(g1_p, g2_m_oof, gd_p)
    assert r_p_inf["span_genomic_bp"] == 60 and r_p_inf["span_cds_bp"] == 60 and r_p_inf["span_oof"] is False
    assert r_p_oof["span_genomic_bp"] == 61 and r_p_oof["span_cds_bp"] == 61 and r_p_oof["span_oof"] is True

    # Minus-strand gene: g1(-) same-strand cut=2000 (dsb_g=1999, dsb_cds=100),
    # g2(+) opposite-strand cut=1939 (dsb_g=1939, dsb_cds=160 -> 60 bp IN-FRAME!)
    gd_m = {"strand": "-", "dom_intervals": [(50, 300, "PF03106")], "cds_len": 900}
    g1_m = {"cut_site": "2000", "strand": "-", "act_score": 0.75, "ko": {"cds_offset": 100, "ko_efficacy": 0.85}}
    g2_p_inf = {"cut_site": "1939", "strand": "+", "act_score": 0.75, "ko": {"cds_offset": 161, "ko_efficacy": 0.85}}
    g2_p_oof = {"cut_site": "1938", "strand": "+", "act_score": 0.75, "ko": {"cds_offset": 162, "ko_efficacy": 0.85}}
    r_m_inf = kb.dual_guide_synergy(g1_m, g2_p_inf, gd_m)
    r_m_oof = kb.dual_guide_synergy(g1_m, g2_p_oof, gd_m)
    assert r_m_inf["span_genomic_bp"] == 60 and r_m_inf["span_cds_bp"] == 60 and r_m_inf["span_oof"] is False
    assert r_m_oof["span_genomic_bp"] == 61 and r_m_oof["span_cds_bp"] == 61 and r_m_oof["span_oof"] is True


def test_plant_nmd_3utr_ejc_readthrough_interdomain_atg_and_wkrygqk(rice_tx_and_ctx, rice_chr9_11):
    """Plant NMD (native 3'-UTR, 3'-UTR EJC intron, stop-readthrough), inter-domain monocot +5 C alt-ATG, WKRYGQK."""
    # (a) Native 3'-UTR length triggers long-3'-UTR NMD (>=350 nt) on a single-exon gene
    # 'TTAATTAGC' encodes L-I-S in frame 0, while yielding immediate TAG (+1) & TAA (-1) PTCs
    # around nt ~185 (~220 nt before stop < 350 nt without 3'-UTR; ~480 nt >= 350 nt with 3'-UTR)
    cds_nmd = "ATG" + "GCT" * 60 + "TTAATTAGC" * 10 + "GCT" * 44 + "TAA"  # 408 bp
    utr3_seq = "CAGTCAGTCA" * 26  # 260 bp
    chrom_seq = "A" * 100 + cds_nmd + utr3_seq + "A" * 100
    gdict = {"SynChr": chrom_seq}

    t_no_utr = Transcript("SYN_NOUTR.1", "SYN_NOUTR", "SynChr", "+")
    t_no_utr.exons = [(101, 100 + len(cds_nmd))]
    t_no_utr.cds = [(101, 100 + len(cds_nmd))]
    t_no_utr.finalize()
    gd_no = kb.analyze_gene_domains(t_no_utr, gdict, [], interpro_hits=[])
    ko_no = kb.knockout_consequence_profile(
        t_no_utr, {"SYN_NOUTR": [t_no_utr]}, gdict, gd_no, 100 + 180, chrom_seq[100 + 163:100 + 183], "+"
    )

    t_utr = Transcript("SYN_UTR.1", "SYN_UTR", "SynChr", "+")
    t_utr.exons = [(101, 100 + len(cds_nmd) + len(utr3_seq))]
    t_utr.cds = [(101, 100 + len(cds_nmd))]
    t_utr.three_utr = [(101 + len(cds_nmd), 100 + len(cds_nmd) + len(utr3_seq))]
    t_utr.finalize()
    gd_utr = kb.analyze_gene_domains(t_utr, gdict, [], interpro_hits=[])
    ko_utr = kb.knockout_consequence_profile(
        t_utr, {"SYN_UTR": [t_utr]}, gdict, gd_utr, 100 + 180, chrom_seq[100 + 163:100 + 183], "+"
    )
    assert ko_utr["native_3utr_len"] == len(utr3_seq)
    assert ko_no["nmd_eff"] < 0.40
    assert ko_utr["nmd_eff"] >= 0.70

    # (b) 3'-UTR EJC intron triggers EJC-dependent NMD (>= 0.85) even for a late-CDS PTC
    intron_pad = "C" * 120
    utr3_ex1 = "CAGTCAGTCA" * 10   # 100 bp before 3'-UTR intron
    utr3_ex2 = "GTCAGTCAGT" * 10   # 100 bp after 3'-UTR intron
    chrom_ejc = "A" * 100 + cds_nmd + utr3_ex1 + intron_pad + utr3_ex2 + "A" * 100
    gdict_ejc = {"SynChr": chrom_ejc}
    t_ejc = Transcript("SYN_EJC.1", "SYN_EJC", "SynChr", "+")
    e1_end = 100 + len(cds_nmd) + len(utr3_ex1)
    e2_start = e1_end + len(intron_pad) + 1
    e2_end = e2_start + len(utr3_ex2) - 1
    t_ejc.exons = [(101, e1_end), (e2_start, e2_end)]
    t_ejc.cds = [(101, 100 + len(cds_nmd))]
    t_ejc.three_utr = [(101 + len(cds_nmd), e1_end), (e2_start, e2_end)]
    t_ejc.finalize()
    gd_ejc = kb.analyze_gene_domains(t_ejc, gdict_ejc, [], interpro_hits=[])
    assert gd_ejc["last_ejc_cds"] == len(cds_nmd) + len(utr3_ex1)
    ko_ejc = kb.knockout_consequence_profile(
        t_ejc, {"SYN_EJC": [t_ejc]}, gdict_ejc, gd_ejc, 100 + 180, chrom_ejc[100 + 163:100 + 183], "+"
    )
    assert ko_ejc["nmd_eff"] >= 0.85

    # (c) Stop-readthrough: zero TAA/TAG/TGA in shifted frames preserves trunc_frac > 0.5
    cds_rt = "ATG" + "GCAGCC" * 60 + "TAA"  # 366 bp; shifted frames are CAG/CCG & AGC/CGC (no stop!)
    gdict_rt = {"SynChr": "A" * 100 + cds_rt + "A" * 100}
    t_rt = Transcript("SYN_RT.1", "SYN_RT", "SynChr", "+")
    t_rt.exons = [(101, 100 + len(cds_rt))]
    t_rt.cds = [(101, 100 + len(cds_rt))]
    t_rt.finalize()
    gd_rt = kb.analyze_gene_domains(t_rt, gdict_rt, [], interpro_hits=[])
    ko_rt = kb.knockout_consequence_profile(
        t_rt, {"SYN_RT": [t_rt]}, gdict_rt, gd_rt, 100 + 90, gdict_rt["SynChr"][100 + 73:100 + 93], "+"
    )
    assert ko_rt["stop_readthrough"] is True
    assert ko_rt["trunc_frac"] > 0.50

    # (d) Inter-domain alt_atg_risk between Domain 1 (aa 20..70) & Domain 2 (aa 120..180)
    #     with monocot +5 C ('ACCATGGCC') strictly > weak Kozak ('TTTATGTTT')
    base_codons = ["GCT"] * 200
    base_codons[0] = "ATG"
    base_codons[-1] = "TAA"
    # Monocot strong Kozak at codon 90 (-3 A via 'ACC', ATG, +4 G +5 C via 'GCC')
    c_mono = list(base_codons)
    c_mono[89], c_mono[90], c_mono[91] = "ACC", "ATG", "GCC"
    c_weak = list(base_codons)
    c_weak[89], c_weak[90], c_weak[91] = "TTT", "ATG", "TTT"
    dom_hits = [("DOM1", 20, 70), ("DOM2", 120, 180)]
    results_atg = []
    for tag, codons in (("mono", c_mono), ("weak", c_weak)):
        cds_s = "".join(codons)
        gd_map = {"SynChr": "A" * 100 + cds_s + "A" * 100}
        tx_a = Transcript(f"SYN_{tag}.1", f"SYN_{tag}", "SynChr", "+")
        tx_a.exons = [(101, 100 + len(cds_s))]
        tx_a.cds = [(101, 100 + len(cds_s))]
        tx_a.finalize()
        gda = kb.analyze_gene_domains(tx_a, gd_map, dom_hits, interpro_hits=[])
        # Cut inside Domain 1 (nt 120 = aa 40) -> inter-domain ATG at aa 91 can rescue Domain 2!
        koa = kb.knockout_consequence_profile(
            tx_a, {f"SYN_{tag}": [tx_a]}, gd_map, gda, 100 + 120, gd_map["SynChr"][100 + 103:100 + 123], "+"
        )
        results_atg.append(koa["alt_atg_risk"])
    assert results_atg[1] > 0.25
    assert results_atg[0] > results_atg[1] + 0.15

    # (e) WKRYGQK core motif detected on real LOC_Os11g45850.1
    tx_all, _by_loc, _ctx = rice_tx_and_ctx
    pfam = load_pfam()
    ipr = kb.load_all_interpro_domains(target_models=["LOC_Os11g45850.1"])
    gd11 = kb.analyze_gene_domains(
        tx_all["LOC_Os11g45850.1"], rice_chr9_11,
        pfam.get("LOC_Os11g45850.1", []),
        interpro_hits=ipr.get("LOC_Os11g45850.1", []),
    )
    motifs = [m[2] for m in gd11["wrky_motifs_cds"]]
    assert "WRKYGQK" in motifs and "WKRYGQK" in motifs


def test_interpro_merged_domains_loc_os09g24820(rice_tx_and_ctx, rice_chr9_11):
    """`load_all_interpro_domains` & protein-space merged domains on LOC_Os09g24820.1 (2 domains, 0 mirrors)."""
    tx_all, _by_loc, _ctx = rice_tx_and_ctx
    pfam = load_pfam()
    ipr = kb.load_all_interpro_domains(target_models=["LOC_Os09g24820.1"])
    hits = ipr.get("LOC_Os09g24820.1", [])
    accs = {acc for acc, _s, _e in hits}
    assert "PF04770" in accs
    assert "G3DSA:1.10.10.60" in accs or "TIGR01565" in accs

    gd9 = kb.analyze_gene_domains(
        tx_all["LOC_Os09g24820.1"], rice_chr9_11,
        pfam.get("LOC_Os09g24820.1", []),
        interpro_hits=hits,
    )
    assert len(gd9["merged_dom_spans"]) == 2
    assert len(gd9["dom_intervals"]) == 2
    assert gd9["merged_dom_spans"] == [(115, 282), (571, 810)]
    # Strictly non-overlapping, inside CDS, and zero phantom mirror domains
    assert all(1 <= d1 < d2 <= gd9["cds_len"] for d1, d2 in gd9["merged_dom_spans"])


def test_rice_isoform_concordance_rapdb_intron_and_expr_weighted_cov():
    """`RiceIsoformConcordance` catches LOC_Os09g24820 RAP-DB intron & LOC_Os05g25770 isoform -02."""
    conc = kb.RiceIsoformConcordance(target_loci=["LOC_Os09g24820", "LOC_Os05g25770"])

    # LOC_Os09g24820 Chr9:14813217 lies inside RAP-DB/Ensembl intron -> discordant!
    ev_intron = conc.evaluate_cut("LOC_Os09g24820", "Chr9", 14813217)
    assert ev_intron["rapdb_cds_concordant"] is False
    assert ev_intron["ensembl_n_cds_hit"] == 0

    # LOC_Os09g24820 Chr9:14813450 lies inside Os09t0414600-02 CDS -> concordant!
    ev_cds = conc.evaluate_cut("LOC_Os09g24820", "Chr9", 14813450)
    assert ev_cds["rapdb_cds_concordant"] is True
    assert ev_cds["ensembl_n_cds_hit"] >= 1

    # LOC_Os05g25770 Chr5:14992950 hits -01 exon 3, missing highly expressed isoform -02 -> cov < 1.0
    ev_partial = conc.evaluate_cut("LOC_Os05g25770", "Chr5", 14992950)
    assert ev_partial["ensembl_constitutive_cds"] is False
    assert 0.0 < ev_partial["expr_weighted_iso_cov"] < 0.85

    # LOC_Os05g25770 Chr5:14991850 hits constitutive exon 1 across all isoforms -> cov == 1.0
    ev_all = conc.evaluate_cut("LOC_Os05g25770", "Chr5", 14991850)
    assert ev_all["ensembl_constitutive_cds"] is True
    assert ev_all["expr_weighted_iso_cov"] == 1.0


# =============================================================================
# 3. offtarget_pro V2 (Bulge Index, CRISPRoff R-Loop & RiceBioContext V2) tests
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
    bidx = otp.BulgeOffTargetIndex(mini, include_nag=True, include_nga=True)
    hits = bidx.scan_bulges(guide, max_mm=1, include_2bp=False, include_nga=False)

    for h in hits:
        assert "pam_pos" in h and "cut_site" in h
        assert 0.0 <= h["thermo_prob"] <= 1.0
        assert h["bulge_score"] == h["score"] > 0.0

    types_found = {(h["chrom"], h["strand"], h["bulge_type"], h["mismatches"]) for h in hits}
    assert ("c1", "+", "DNA_1bp", 0) in types_found
    assert ("c1", "+", "RNA_1bp", 0) in types_found
    assert ("c2", "-", "DNA_1bp", 0) in types_found
    assert ("c2", "-", "RNA_1bp", 0) in types_found


def test_bulge_dedup_prefers_zero_mismatch_and_union_risk_math():
    """0-mm slipped bulge beats 1-mm alignment; union cleavage = 1 - prod(1-p)."""
    guide = "CCTGGCGGTGAGGTCGGCGA"
    # 1 extra G in the G-run (slipped 0-mm DNA bulge)
    slipped = "CCTGGCGGTGAGGTCGGGCGA" + "GGG"
    bidx = otp.BulgeOffTargetIndex({"c1": "ATATATATAT" + slipped + "ATATATATAT"}, include_nag=True, include_nga=False)
    hits = bidx.scan_bulges(guide, max_mm=1, include_2bp=False, include_nga=False)
    # Strict PAM-locus dedup: exactly 1 hit at the GGG NGG PAM (0-mm DNA_1bp beats 1-mm alternatives)
    assert len({(h["chrom"], h["pam_pos"], h["strand"]) for h in hits}) == len(hits)
    ngg_hits = [h for h in hits if h["pam_class"] == "NGG"]
    assert len(ngg_hits) == 1
    assert ngg_hits[0]["mismatches"] == 0 and ngg_hits[0]["bulge_type"] == "DNA_1bp"
    assert ngg_hits[0]["bulge_score"] >= 0.90
    assert ngg_hits[0]["thermo_prob"] >= 0.95

    # Vector union cleavage probability exactness: two guides hitting same site at p=0.4 and p=0.5
    class _DummyCtx:
        sa_synth_genes = {"LOC_SA1"}
        sa_synth_rap_ids = set()
        family_homologs = {"WRKY": {"LOC_PAR1"}}
        all_tfs = {}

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


def test_bulge_index_v2_exhaustive_tiers_dedup_and_thermo():
    """V2 `BulgeOffTargetIndex`: 1-bp+2mm, RNA b=19, 2-bp+1mm, NGA, PAM dedup, bpos=1 suppression, thermo."""
    guide = "GCTAGCTGATCGATGCATCG"  # 20 nt
    alt = {"A": "C", "C": "A", "G": "T", "T": "G"}

    def mutate(seq: str, positions) -> str:
        arr = list(seq)
        for p in positions:
            arr[p] = alt[arr[p]]
        return "".join(arr)

    # 1) 1-bp DNA bulge + 2 mismatches (both in proximal seed: pos 14 & 18!) on NGG
    site_1bp_2mm = mutate(guide, [14, 18])
    site_1bp_2mm = site_1bp_2mm[:11] + "T" + site_1bp_2mm[11:] + "AGG"

    # 2) 1-bp RNA bulge at b0=19 (PAM-adjacent bulge_pos == 20) on NGG
    site_rna_b19 = guide[:19] + "TGG"

    # 3) 2-bp DNA bulge + 1 mismatch on NGG
    site_2bp_dna = mutate(guide, [15])
    site_2bp_dna = site_2bp_dna[:8] + "AA" + site_2bp_dna[8:] + "CGG"

    # 4) 2-bp RNA bulge + 1 mismatch on NAG
    site_2bp_rna = mutate(guide, [16])
    site_2bp_rna = site_2bp_rna[:6] + site_2bp_rna[8:] + "AAG"

    # 5) 1-bp DNA bulge + 1 mismatch on NGA PAM (minus strand)
    site_nga = mutate(guide, [4])
    site_nga = revcomp(site_nga[:13] + "A" + site_nga[13:] + "TGA")

    # 6) Artificial bpos=1 DNA bulge: exact 20-nt has 1 mm at pos 0, preceded by guide[0]
    #    -> 21-nt = guide[0] + alt(guide[0]) + guide[1:] has exact20_mm=1 <= mm+1=1 -> MUST BE SUPPRESSED!
    site_art_b1 = guide[0] + alt[guide[0]] + guide[1:] + "AGG"

    pad = "ATATATATATATATATATATATAT"
    mini = {
        "c1": pad + site_1bp_2mm + pad + site_rna_b19 + pad + site_2bp_dna + pad,
        "c2": pad + site_2bp_rna + pad + site_nga + pad,
        "c_art": pad + site_art_b1 + pad,
    }
    bidx = otp.BulgeOffTargetIndex(mini, include_nag=True, include_nga=True)
    hits = bidx.scan_bulges(guide, max_mm=2, include_2bp=True, include_nga=True)

    # Strict PAM-keyed deduplication: every (chrom, pam_pos, strand) appears at most once
    pam_keys = [(h["chrom"], h["pam_pos"], h["strand"]) for h in hits]
    assert len(pam_keys) == len(set(pam_keys))

    # All 5 genuine tiers found
    assert any(
        h["chrom"] == "c1" and h["bulge_type"] == "DNA_1bp" and h["mismatches"] == 2
        for h in hits
    )
    assert any(
        h["chrom"] == "c1" and h["bulge_type"] == "RNA_1bp" and h["bulge_pos"] == 20 and h["mismatches"] == 0
        for h in hits
    )
    assert any(
        h["chrom"] == "c1" and h["bulge_type"] == "DNA_2bp" and h["mismatches"] == 1
        for h in hits
    )
    assert any(
        h["chrom"] == "c2" and h["bulge_type"] == "RNA_2bp" and h["pam_class"] == "NAG" and h["mismatches"] == 1
        for h in hits
    )
    assert any(
        h["chrom"] == "c2" and h["strand"] == "-" and h["bulge_type"] == "DNA_1bp"
        and h["pam_class"] == "NGA" and h["mismatches"] == 1
        for h in hits
    )

    # Artificial bpos=1 DNA bulge suppressed on c_art
    art_hits = [h for h in hits if h["chrom"] == "c_art" and h["bulge_type"] == "DNA_1bp" and h["bulge_pos"] == 1]
    assert len(art_hits) == 0

    # `score_rloop_bulge` on 75%-GC 0-mm slipped bulge (OsbZIP60 -> LOC_Os06g01320)
    g_arr = otp._encode_seq("CCTGGCGGTGAGGTCGGCGA")
    d_arr = otp._encode_seq("CCTGGCGGTGGAGGTCGGCGA")
    dg_rl, th_p, cfd_b, b_sc = otp.score_rloop_bulge(g_arr, d_arr, "DNA_1bp", 9, 9, "GG", run_len=2)
    assert dg_rl < -12.0
    assert th_p >= 0.95
    assert b_sc >= 0.90
    assert cfd_b > 0.50


def test_rice_bio_context_v2_cut_site_kat1_bebt_and_pam_unified_risk(rice_tx_and_ctx):
    """`RiceBioContext` V2 cut_site vs guide_start, KAT1 SA promoter, BEBT RAP-DB TSS, & PAM-unified risk."""
    _tx_all, _by_loc, bio_ctx = rice_tx_and_ctx

    # 1) cut_site vs guide_start on LOC_Os05g25770 exon 2 boundary (intron 14992582 -> CDS cut 14992598)
    w_gs, reg_gs, _ = bio_ctx.site_weight("Chr5", 14992582, cut_site=14992582)
    w_cut, reg_cut, h_cut = bio_ctx.site_weight("Chr5", 14992582, cut_site=14992598)
    assert reg_gs == "intron"
    assert reg_cut == "CDS" and h_cut == "LOC_Os05g25770"
    assert w_cut > w_gs * 5.0

    # 2) KAT1 (LOC_Os02g57260) overlapped 2-kb SA promoter inside LOC_Os02g57270 gene body
    assert "LOC_Os02g57270" in bio_ctx.all_hosts("Chr2", 35086500)
    w_kat, reg_kat, h_kat = bio_ctx.site_weight("Chr2", 35086500, cut_site=35086500)
    assert h_kat == "LOC_Os02g57260" and reg_kat == "promoter" and w_kat >= 50.0

    # 3) BEBT (LOC_Os10g35950) RAP-DB TSS (19214959 vs MSU7 19213622) protects Chr10:19214000
    assert "LOC_Os10g35950" in bio_ctx.promoter_genes("Chr10", 19214000)

    # 4) PAM-unified `compute_vector_offtarget_risk`: no double counting & bulge feeds `sa_gene_cfd`
    class _DummyCtx:
        sa_synth_genes = {"LOC_SA1", "LOC_SA2"}
        sa_synth_rap_ids = set()
        family_homologs = {"WRKY": {"LOC_PAR1"}}
        all_tfs = {}

    # Guide 1 hits same PAM (Chr1, pam_pos=120, +) via BOTH mm_risk_sites (0.3) and bulge_risk_sites (0.5)
    g1 = {
        "mm_risk_sites": {
            ("Chr1", 100, 119, "+"): {
                "cfd": 0.30, "host": "LOC_PAR1", "region": "CDS", "seed_mm": 1,
                "bio_weight": 5.0, "bio_region": "CDS", "bio_host": "LOC_PAR1",
            },
        },
        "bulge_risk_sites": {
            ("Chr1", 99, 119, "+", "DNA_1bp"): {
                "chrom": "Chr1", "start": 99, "end": 119, "strand": "+", "pam_pos": 120,
                "pam": "AGG", "pam_class": "NGG", "bulge_size": 1, "mismatches": 1,
                "bulge_score": 0.50, "thermo_prob": 0.48,
                "host": "LOC_PAR1", "region": "CDS",
                "bio_weight": 5.0, "bio_region": "CDS", "bio_host": "LOC_PAR1",
            },
        },
    }
    # Guide 2 hits LOC_SA2 ONLY via a 2-bp bulge (0 mm_risk_sites) + an NGA CDS bulge
    g2 = {
        "mm_risk_sites": {},
        "bulge_risk_sites": {
            ("Chr2", 500, 521, "+", "DNA_2bp"): {
                "chrom": "Chr2", "start": 500, "end": 521, "strand": "+", "pam_pos": 522,
                "pam": "TGG", "pam_class": "NGG", "bulge_size": 2, "mismatches": 0,
                "bulge_score": 0.42, "thermo_prob": 0.40,
                "host": "LOC_SA2", "region": "CDS",
                "bio_weight": 50.0, "bio_region": "CDS", "bio_host": "LOC_SA2",
            },
            ("Chr3", 700, 720, "+", "DNA_1bp"): {
                "chrom": "Chr3", "start": 700, "end": 720, "strand": "+", "pam_pos": 721,
                "pam": "TGA", "pam_class": "NGA", "bulge_size": 1, "mismatches": 1,
                "bulge_score": 0.08, "thermo_prob": 0.05,
                "host": "LOC_OTHER", "region": "CDS",
                "bio_weight": 5.0, "bio_region": "CDS", "bio_host": "LOC_OTHER",
            },
        },
    }
    res = otp.compute_vector_offtarget_risk([g1, g2], {"WRKY"}, _DummyCtx(), cocut_hosts=set())
    # Unified bio = 0.50*5.0 (max, NOT 0.30*5+0.50*5!) + 0.42*50.0 + 0.08*5.0 = 2.5 + 21.0 + 0.4 = 23.9
    assert abs(res["unified_union_bio"] - 23.9) < 1e-4
    # Bulge-only SA hit feeds `sa_gene_cfd`
    assert abs(res["sa_gene_cfd"] - 0.42) < 1e-4
    # Granular CDS tier counts
    assert res["bulge_1bp_1mm_cds"] == 1
    assert res["bulge_2bp_cds"] == 1
    assert res["bulge_nga_cds"] == 1


# =============================================================================
# 4. vector_assembler_zeng2018 tests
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
# 5. genotyping_pro tests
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


def test_spanning_candidates_asymmetric_flank_and_self_dimer_rejection():
    """Asymmetric spanning search beyond 650 bp when one flank is paralog-identical + self-dimer rejection."""
    rng = random.Random(20260205)
    bases = "ACGT"
    cseq = "".join(rng.choice(bases) for _ in range(4500))
    cut_left, cut_right = 2000, 2300  # span = 300 bp

    # Paralog shares 100% identity with left flank [1100..2000) (900 bp upstream of cut_left!)
    # forcing collect_spanning_candidates to search asymmetrically beyond 650 bp upstream
    par_win = cseq[1099:2000]
    par_windows = [("PAR1", par_win, gp.build_seed_index(par_win))]

    sctx = gp.collect_spanning_candidates(
        "SYN_ASYM", "c1", cut_left, cut_right, {"c1": cseq}, par_windows, max_wt_bp=3000
    )
    assert sctx is not None
    assert len(sctx["f_cands"]) > 0 and len(sctx["r_cands"]) > 0
    oligos = [c["seq"] for c in sctx["f_cands"] + sctx["r_cands"]]
    counts = gp.batch_genome_exact_counts(oligos, genome={"c1": cseq})
    sel = gp.select_spanning_from_candidates(sctx, counts)
    assert sel is not None
    assert sel["wt_product_bp"] <= 3000
    assert sel["cut_margin_fwd"] >= 900  # proves asymmetric search > 650 bp succeeded!
    assert sel["cut_margin_rev"] >= 80
    assert cseq[sel["fwd_pos"] - 1:sel["fwd_pos"] - 1 + len(sel["fwd_seq"])] == sel["fwd_seq"]
    assert revcomp(cseq[sel["rev_pos"] - 1:sel["rev_pos"] - 1 + len(sel["rev_seq"])]) == sel["rev_seq"]

    # Self-dimer rejection in _oligo_thermo_ok and select_spanning_from_candidates
    bad_sd = "CATGTCAGTCATCGCGTACGCG"  # strong 8-bp palindromic 3' end ('CGTACGCG' / 'CGCGTACG')
    ok_bad, _hs, _hdg, sd_run, sd_dg = gp._oligo_thermo_ok(bad_sd)
    assert ok_bad is False and sd_run >= 4 and sd_dg <= -4.5

    good_f = "CATCCTGAAAGAAACTCCTA"
    good_r = "GTTTATACACCTCTTCACAG"
    assert gp._oligo_thermo_ok(good_f)[0] is True
    assert gp._oligo_thermo_ok(good_r)[0] is True

    syn_sctx = {
        "label": "SYN_SD", "chrom": "c1", "cut_left": 1000, "cut_right": 1200,
        "span": 200, "lo_g": 500, "max_wt_bp": 3000, "tandem_mode": False,
        "f_cands": [
            {"pos": 350, "len": len(bad_sd), "seq": bad_sd, "tm": 60.0, "tm_nn": 55.0,
             "tmm": 8, "pmm": 4, "hp_stem": 2, "hp_dg": 0.0, "sd_run": sd_run, "sd_dg": sd_dg},
            {"pos": 300, "len": len(good_f), "seq": good_f, "tm": 60.0, "tm_nn": 55.0,
             "tmm": 8, "pmm": 4, "hp_stem": 2, "hp_dg": 0.0, "sd_run": 1, "sd_dg": 0.0},
        ],
        "r_cands": [
            {"pos": 200, "len": len(good_r), "seq": good_r, "tm": 60.0, "tm_nn": 55.0,
             "tmm": 8, "pmm": 4, "hp_stem": 2, "hp_dg": 0.0, "sd_run": 1, "sd_dg": 0.0},
        ],
    }
    picked = gp.select_spanning_from_candidates(syn_sctx, {bad_sd: 1, good_f: 1, good_r: 1})
    assert picked is not None
    assert picked["fwd_seq"] == good_f


def test_genotyping_skips_self_overlapping_msu7_duplicate(rice_tx_and_ctx):
    """`build_multi_paralog_windows` skips self-overlapping duplicate locus (`LOC_Os12g37410` for `LOC_Os12g37415`)."""
    _tx_all, by_locus, _bio_ctx = rice_tx_and_ctx
    g12 = load_genome(["Chr12", "Chr5"])
    wins = gp.build_multi_paralog_windows(
        "LOC_Os12g37415", ["LOC_Os12g37410", "LOC_Os05g03860"], by_locus, g12, pad=5000
    )
    loci = [w[0] for w in wins]
    assert "LOC_Os12g37410" not in loci
    assert "LOC_Os05g03860" in loci


# =============================================================================
# 6. End-to-End Integration Tests on Delivered Pro Outputs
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
        ("top3_remaining_2cassette", 54),
    ):
        sdir = out / suite
        sel = list(csv.DictReader(open(sdir / "guides_selected.tsv", encoding="utf-8"), delimiter="\t"))
        assert len(sel) == exp_g
        total_guides += len(sel)

        # Every selected guide: clean bad_mark, CFD gate, 0 Graf toxic, 0 BsaI
        for r in sel:
            assert r["bad_mark"] == ""
            cfd_col = "off_max_cfd_nocut" if suite == "coknock_4cassette" else "off_max_cfd"
            assert float(r[cfd_col]) <= 0.6 + 1e-9
            mot = kb.graf_and_rice_motifs(r["protospacer"])
            assert not mot["graf_gcc"] and not mot["graf_tt"], f"{suite}:{r['candidate']}"
            assert not kb.cassette_restriction_check(r["protospacer"])["has_bsai"]

        # 0 unintended 1-bp <=1mm NGG/NAG CDS bulge hits across all selected guides
        vqc = list(csv.DictReader(open(sdir / "vector_qc.tsv", encoding="utf-8"), delimiter="\t"))
        assert len(vqc) == exp_g
        blg_col = "bulge_1bp_1mm_cds_vec" if "bulge_1bp_1mm_cds_vec" in vqc[0] else "bulge_n_cds_vec"
        assert all(int(r[blg_col]) == 0 for r in vqc)
        assert all(float(r["fold_score"]) >= 0.58 for r in vqc)
        if suite != "top3_remaining_2cassette":
            assert all(float(r["p_null_shi"]) >= 0.35 for r in vqc)
        else:
            # In whole-domain dual-cut flanking pairs (SG32, SG41), the 3' post-domain
            # cut has low standalone p_null_shi while its partner cuts upstream/in-domain
            # with high p_null_shi and the pair produces an out-of-frame deletion.
            by_vec = {}
            for r in vqc:
                by_vec.setdefault(r["vector_id"], []).append(r)
            for vid, rows in by_vec.items():
                assert any(float(r["p_null_shi"]) >= 0.35 for r in rows), f"{vid} lacks high p_null guide"
                if any(float(r["p_null_shi"]) < 0.35 for r in rows):
                    assert all(r["vec_span_oof"] == "yes" for r in rows), f"{vid} low p_null without oof span"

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
    assert total_guides == 94


def test_delivered_90_circular_plasmids_and_pro_tables():
    pro = ROOT / "results" / "09_crispr" / "pro_design"
    if not pro.exists():
        pytest.skip("pro_design outputs not generated yet")

    dig = list(csv.DictReader(open(pro / "digest_plan.tsv", encoding="utf-8"), delimiter="\t"))
    assert len(dig) == 90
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
    assert len(ov) == 45 and all(r["potapov_audit"] == "PASS" for r in ov)

    sp = list(csv.DictReader(open(pro / "sequencing_plan.tsv", encoding="utf-8"), delimiter="\t"))
    assert len(sp) == 188 and all(r["readable_le800bp"] == "PASS" for r in sp)

    ver = list(csv.DictReader(open(pro / "vector_assembly_verification.tsv", encoding="utf-8"), delimiter="\t"))
    assert len(ver) >= 900 and all(r["status"] == "PASS" for r in ver)

    bench = list(csv.DictReader(open(pro / "strategy_benchmark.tsv", encoding="utf-8"), delimiter="\t"))
    s4 = [r for r in bench if r["strategy"] == "S4_Pareto_TOPSIS"]
    assert len(s4) == 45
    assert all(float(r["robust_top3_rate"]) >= 0.80 for r in s4)

    blg = list(csv.DictReader(open(pro / "bulge_audit_osbzip60_and_all.tsv", encoding="utf-8"), delimiter="\t"))
    assert any(
        r["category"] == "OsbZIP60_lead_case" and r["host_locus"] == "LOC_Os06g01320"
        for r in blg
    )
    s4_cds_blg = []
    for r in blg:
        if r["strategy"] != "S4_Pareto_TOPSIS":
            continue
        if r["host_region"] != "CDS" or "intended co-knockout partner" in r["note"]:
            continue
        bsz = int(r["bulge_size"]) if r.get("bulge_size") else (2 if r["bulge_type"].endswith("2bp") else 1)
        mm = int(r["mismatches"])
        pcls = r.get("pam_class") or {"GG": "NGG", "AG": "NAG", "GA": "NGA"}.get(r["pam"][1:], r["pam"])
        if bsz == 1 and mm <= 1 and pcls in ("NGG", "NAG"):
            s4_cds_blg.append(r)
    assert len(s4_cds_blg) == 0


def test_delivered_45_snapgene_pubih_plasmids():
    sg_dir = ROOT / "results" / "09_crispr" / "pro_design" / "snapgene_PubiH"
    if not sg_dir.exists():
        pytest.skip("snapgene_PubiH outputs not generated yet")

    dig = list(csv.DictReader(open(sg_dir / "digest_plan_sg_pubih.tsv", encoding="utf-8"), delimiter="\t"))
    assert len(dig) == 45
    assert len(list((sg_dir / "vectors").glob("*.gb"))) == 45
    assert len(list((sg_dir / "vectors").glob("*.fasta"))) == 45

    for r in dig:
        gbp = sg_dir / "vectors" / r["gb_file"]
        rec = SeqIO.read(str(gbp), "genbank")
        seq = str(rec.seq).upper()
        assert len(seq) == int(r["length_bp"])
        assert len(va._find_circular_sites(seq, "GGTCTC")) == 0
        assert len(va._find_circular_sites(seq, "GAGACC")) == 0
        assert len(va._find_circular_sites(seq, "GGCGCGCC")) == 2
        assert len(va._find_all(seq, PRIMER_SP_L1)) == 1
        assert len(va._find_all(seq, revcomp(PRIMER_SP_R))) == 1
        assert seq.count("N") == 1  # single ambiguous base preserved verbatim from input .dna

    ov = list(csv.DictReader(open(sg_dir / "overhang_audit_sg_pubih.tsv", encoding="utf-8"), delimiter="\t"))
    assert len(ov) == 45 and all(r["potapov_audit"] == "PASS" for r in ov)

    sp = list(csv.DictReader(open(sg_dir / "sequencing_plan_sg_pubih.tsv", encoding="utf-8"), delimiter="\t"))
    assert len(sp) == 94 and all(r["readable_le800bp"] == "PASS" for r in sp)

    ver = list(csv.DictReader(open(sg_dir / "vector_assembly_verification_sg_pubih.tsv", encoding="utf-8"), delimiter="\t"))
    assert len(ver) == 679 and all(r["status"] == "PASS" for r in ver)
