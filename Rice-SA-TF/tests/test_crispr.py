# -*- coding: utf-8 -*-
"""Tests for modules/crispr (Phase A/B of the CRISPR KO design toolkit).

Reference anchors:
- CFD golden value taken from a real CRISPR-GE job on the official example
  sequence (Xie 2017 toolkit; Doench 2016 weights);
- primer structures anchored to the published primerDesign-V behavior
  (Zeng DC et al. 2018 protocol; universal oligos are Table 2 of that paper);
- the Phase-A run outputs are re-validated structurally.
"""
import csv
import sys
from collections import Counter
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "modules" / "crispr"))

from cfd import cfd_score                      # noqa: E402
from constants import (                        # noqa: E402
    METHOD2_PREFIX17, METHOD2_SCAFFOLD17, METHOD1_TAIL4, METHOD1_ANTI_TAIL,
    PROMOTER_START_BASE, SGRNA_SCAFFOLD_76, golden_gate_pairings,
)
from reference import revcomp                  # noqa: E402
from target_engine import (                    # noqa: E402
    enumerate_targets, score_target, bad_marks, polyt_len,
    scaffold_pair_maxlen,
)
from primer_design import (                    # noqa: E402
    method1_adapter, method2_primers, tm_gc, cassette_plan,
)
from off_target import OffTargetIndex          # noqa: E402
from iterate_wrky_coknock import ordered, primer_audit, products, read_rows  # noqa: E402
from on_target import (                        # noqa: E402
    rs2_score, rs2_score_30mer, mit_hit_score, mit_guide_score, MIT_W,
    _tm_staluc, featurize, N_FEAT,
)


def test_wrky_primer_products_both_orientations():
    fwd = {("Chr1", 10, "+", 20), ("Chr2", 100, "-", 20)}
    rev = {("Chr1", 110, "-", 22), ("Chr2", 1, "+", 22), ("Chr1", 5000, "-", 22)}
    assert products(fwd, rev, 22) == {("Chr1", 10, 131, "+"), ("Chr2", 1, 119, "-")}


def test_wrky_primer_screen_rejects_partner_with_one_mismatch_each():
    fwd, reverse_target = "ATGCCTGA", "CGATCAGG"
    target = fwd + "N" * 30 + reverse_target
    partner = "TTGCCTGA" + "N" * 30 + "CGATCAGA"
    row = dict(candidate="test", chrom="Chr1", fwd_pos="1", product_bp=str(len(target)),
               fwd_seq=fwd, rev_seq=revcomp(reverse_target))
    primer_audit({"Chr1": target, "Chr2": partner}, [row], {"test": ("Chr2", 0, partner)})
    assert row["exact_products"] == row["expected_product"] == 1
    assert row["partner_products_le1mm_per_primer"] == 1
    assert row["passes"] == 0


def test_wrky_order_finds_full_start_base_match_and_preserves_identity():
    guides = [{"protospacer": x * 20} for x in "GGGA"]
    best = ordered(guides)
    assert [g["protospacer"][0] for g in best] == list("GGAG")
    assert sorted(map(id, best)) == sorted(map(id, guides))


def test_wrky_iteration_preserves_pair_and_risk_limits():
    base = ROOT / "results" / "09_crispr" / "coknock_4cassette"
    out = base / "iteration1"
    if not (out / "variant_comparison.tsv").exists():
        pytest.skip("WRKY iteration has not been generated")
    original = read_rows(base / "vector_plan.tsv")
    plan = read_rows(out / "vector_plan.tsv")
    variants = read_rows(out / "variant_comparison.tsv")
    assays = read_rows(out / "recommended_assays.tsv")
    for vid in ("COK01", "COK02"):
        baseline = next(v for v in variants if v["vector_id"] == vid and v["variant"] == "BASE")
        winner, = [v for v in variants if v["vector_id"] == vid and v["recommended"] == "1"]
        rows = [r for r in plan if r["vector_id"] == vid]
        assert [int(r["cassette"]) for r in rows] == [1, 2, 3, 4]
        assert Counter(r["candidate"] for r in rows) == Counter(
            r["candidate"] for r in original if r["vector_id"] == vid)
        assert all(r["variant"] == winner["variant"] for r in rows)
        assert ";".join(r["cut_site"] for r in rows) == winner["cut_sites"]
        for metric in ("max_cfd", "max_residual_cfd"):
            assert float(winner[metric]) <= float(baseline[metric])
        for metric in ("qualified_assays", "domain_guides", "matched_starts"):
            assert int(winner[metric]) >= int(baseline[metric])
        checked = [a for a in assays if a["vector_id"] == vid]
        assert len(checked) == int(winner["qualified_assays"])
        for assay in checked:
            assert assay["passes"] == "1"
            assert assay["assayed_cut_site"] == rows[int(assay["cassette"]) - 1]["cut_site"]


# ------------------------------------------------------------------- RS2
def test_rs2_tm_doctest():
    """SantaLucia NN3 Tm must preserve the Biopython Tm_staluc doctest."""
    assert abs(_tm_staluc("CAGTCAGTACGTACGTGTACTGCCGTA") - 59.87) < 5e-3


def test_rs2_feature_layout():
    """Structural checks: width 627, one-hot block sums, GC count, pi counts."""
    m30 = "GGGCCGCTGTTGCAGGTGGCGGGTAGGATC"
    v = featurize(m30)
    assert len(v) == N_FEAT == 627
    assert sum(v[1:465]) == 29              # pd2: one one-hot per window
    assert sum(v[465:585]) == 30            # pd1: one one-hot per position
    assert sum(v[610:626]) == 1             # NGGX one-hot
    assert v[0] == 14.0                     # GC count of the 20nt protospacer
    assert v[586:590] == [sum(1 for c in m30 if c == b) for b in "ATCG"]
    assert abs(v[606] - _tm_staluc(m30)) < 1e-9


def test_rs2_golden_values():
    """Anchors from the official Azimuth regression set
    (azimuth/tests/1000guides.csv); agreement to float noise (~1e-12)."""
    cases = [
        ("AAAAAAACCTGATCAGAGTTTTGGAGGTGG", 0.504385779),
        ("AAAAAAAATGTGTTTCTAGGTTACTGGTTG", 0.294337064),
        ("AAAAAAATGTTTTATAAAAATCTCTGGTGG", 0.438855557),
    ]
    for m30, expected in cases:
        assert abs(rs2_score_30mer(m30) - expected) < 1e-6


def test_rs2_requires_ngg_and_context():
    ps = "AAAAAACCTGATCAGAGTTT"
    assert rs2_score(ps, "AAAA", "AGG", "GAT") is not None
    assert rs2_score(ps, "AAAA", "TCC", "GAT") is None    # non-NGG PAM
    assert rs2_score(ps, "AAA", "AGG", "GAT") is None     # short upstream
    assert rs2_score(ps, "AAAA", "AGG", "GA") is None     # short downstream


def test_rs2_score_range_over_regression_set():
    """RS2 scores of the official regression set stay in (0, 1) and track the
    published predictions with Pearson r > 0.99 (residual deviation is
    confined to the 4 Tm columns, see on_target.py docstring)."""
    out = ROOT / "tests" / "data" / "azimuth_1000guides.csv"
    rows = list(csv.DictReader(open(out, encoding="utf-8")))
    xs, ys = [], []
    for r in rows:
        xs.append(rs2_score_30mer(r["guide"]))
        ys.append(float(r["truth nopos"]))
    n = len(xs)
    mx, my = sum(xs) / n, sum(ys) / n
    cov = sum((a - mx) * (b - my) for a, b in zip(xs, ys))
    vx = sum((a - mx) ** 2 for a in xs) ** 0.5
    vy = sum((b - my) ** 2 for b in ys) ** 0.5
    assert vx * vy > 0 and cov / (vx * vy) > 0.99
    assert all(0.0 < x < 1.0 for x in xs)


# ------------------------------------------------------------------- MIT
def test_mit_single_distal_mismatch():
    """1 mismatch at the PAM-distal end: W=0 -> (1)*1/5*1 = 0.2."""
    assert abs(mit_hit_score([0]) - 0.2) < 1e-12


def test_mit_two_extreme_mismatches():
    """Positions 0 and 19 (0-based): prod=(1-0)*(1-0.583); d_mean=19 -> the
    distance term saturates at 1; dampening 1/4."""
    expected = (1.0 - MIT_W[19]) * 1.0 / (((19.0 - 19.0) / 19.0) * 4.0 + 1.0) * 0.25
    assert abs(mit_hit_score([0, 19]) - expected) < 1e-12


def test_mit_neighbor_penalty():
    """Same mismatch count, smaller mean pairwise distance -> lower score."""
    assert mit_hit_score([2, 3]) < mit_hit_score([2, 19])


def test_mit_aggregate():
    assert mit_guide_score([]) == 100.0
    assert abs(mit_guide_score([0.2]) - 100.0 * 100.0 / 100.2) < 1e-9
    assert mit_guide_score([0.5, 0.5]) < mit_guide_score([0.5])


# ------------------------------------------------------------------- CFD
def test_cfd_golden_value():
    """Guide 0 of the official CRISPR-GE example job: reported CFD for one
    2-mismatch off-target (chr06:26485723, minus strand) = 0.28506787..."""
    g = load_genome1()
    off = revcomp(g[26485723 - 1:26485723 - 1 + 23])[:20]
    s = cfd_score("AGCAAGGGGGGGTTGCTTTG", off, "CGG")
    assert abs(s - 0.28506787324681204) < 1e-6


def load_genome1():
    sys.path.insert(0, str(ROOT / "modules" / "crispr"))
    from reference import load_genome
    return load_genome(["Chr6"])["Chr6"]


def test_cfd_perfect_match_ngg():
    assert cfd_score("ACGTACGTACGTACGTACGT", "ACGTACGTACGTACGTACGT", "AGG") == 1.0
    # NAG PAM carries its published weight, not zero
    assert 0 < cfd_score("ACGTACGTACGTACGTACGT", "ACGTACGTACGTACGTACGT", "AAG") < 1.0


# ------------------------------------------------------------- enumeration
def test_enumeration_both_strands():
    seq = "ACCGCAAAGCAACCCCCCCTTGCTTTTTGTACTCTTCCATCTCACAATCTCTCTATCTCTCTCTCTCTTCCTTACGCGGCAAAACACACCGTCGTCCATGG"
    for t in enumerate_targets(seq):
        s0 = t["guide_start"] - 1 - 0
        if t["strand"] == "+":
            assert seq[s0:s0 + 20] == t["protospacer"]
            assert seq[s0 + 20:s0 + 23] == t["pam"] and t["pam"][1:] == "GG"
        else:
            p0 = t["pam_start"] - 1
            assert seq[p0:p0 + 2] == "CC"
            assert revcomp(seq[p0 + 3:p0 + 23]) == t["protospacer"]


def test_bad_marks_tiers():
    assert bad_marks(50, 4, 0) == "!"
    assert bad_marks(50, 5, 0) == "!"
    assert bad_marks(50, 6, 0) == "!!!"
    assert bad_marks(18, 0, 0) == "!!"
    assert bad_marks(23, 0, 0) == "!"
    assert bad_marks(85, 0, 0) == "!"
    assert bad_marks(50, 0, 8) == "!"
    assert bad_marks(50, 0, 9) == "!!"
    assert bad_marks(50, 6, 9) == "!!!"   # cap
    assert bad_marks(50, 0, 0) == ""


def test_polyt_and_pairing():
    assert polyt_len("ATTTTTG") == 5
    assert "GAAAAAGTGG" in SGRNA_SCAFFOLD_76
    assert scaffold_pair_maxlen(revcomp("GAAAAAGTGG")) >= 9


# ---------------------------------------------------------------- primers
WEB_EXAMPLE = "GGAGAGAGATACAAGCGAAG"   # CRISPR-GE primerDesign-V demo target


def test_method1_adapter_regular():
    """OsU6a + G-start target: matches the published web behavior
    (tail4 + target[1:] / AAAC + RC(target)[:19])."""
    top, bottom = method1_adapter("OsU6a", WEB_EXAMPLE)
    assert top == "GCCG" + WEB_EXAMPLE[1:]
    assert bottom == "AAAC" + revcomp(WEB_EXAMPLE)[:19]


def test_method1_adapter_irregular():
    """A-start target on OsU6a keeps its first base (irregular branch)."""
    tgt = "AGAGAGAGATACAAGCGAAG"
    top, bottom = method1_adapter("OsU6a", tgt)
    assert top == "GCCG" + tgt
    assert bottom == "AAAC" + revcomp(tgt)


def test_method2_primers_regular():
    fwd, rev = method2_primers("OsU6a", WEB_EXAMPLE)
    assert fwd == WEB_EXAMPLE[1:] + METHOD2_SCAFFOLD17
    assert rev == revcomp(WEB_EXAMPLE)[:19] + METHOD2_PREFIX17["OsU6a"]
    assert METHOD2_SCAFFOLD17 == SGRNA_SCAFFOLD_76[:17]


def test_method2_primers_u3_start_base():
    """OsU3 expects an A-start target; G-start targets are irregular."""
    assert PROMOTER_START_BASE["OsU3"] == "A"
    tgt = "GGAGAGAGATACAAGCGAAG"
    fwd, rev = method2_primers("OsU3", tgt)
    assert fwd == tgt + METHOD2_SCAFFOLD17
    assert rev == revcomp(tgt) + METHOD2_PREFIX17["OsU3"]


def test_tm_formula():
    """The displayed Tm follows 81.5 + 16.6*log10(0.5) + 41*GC - 600/len."""
    tm, gc = tm_gc("ACGTACGTACGTACGTACGT")
    assert gc == 50.0
    assert abs(tm - (81.5 + 16.6 * -0.30103 + 41 * 0.5 - 30)) < 0.1


def test_golden_gate_pairings():
    assert len(golden_gate_pairings(1)) == 1
    assert golden_gate_pairings(1)[0] == ("B-R", "B-L", 1)
    assert golden_gate_pairings(2) == [("B-R", "2", 1), ("2", "B-L", 2)]
    assert golden_gate_pairings(8)[-1] == ("8", "B-L", 8)
    with pytest.raises(ValueError):
        golden_gate_pairings(9)


def test_cassette_plan_promoter_rotation():
    guides = [(1, WEB_EXAMPLE), (2, WEB_EXAMPLE), (3, WEB_EXAMPLE)]
    records, gg = cassette_plan(guides, method="method2")
    assert [r["promoter"] for r in records] == ["OsU6a", "OsU6c", "OsU3"]
    assert len(gg) == 3 and gg[0][0] == "B-R" and gg[2][1] == "B-L"


# ---------------------------------------------------- mini off-target index
def test_mini_index_hits_both_strands():
    mini = {
        "c1": "ACGT" * 3 + "ACCGGCAAAGCAACCCCCCCTGGGTTTACGT" + "TTGC" * 4,
        "c2": "GCGC" * 2 + revcomp("ACCGGCAAAGCAACCCCCCCTGGG") + "ATAT",
    }
    idx = OffTargetIndex(mini)
    hits = idx.search("ACCGGCAAAGCAACCCCCCC")
    assert any(h["chrom"] == "c1" and h["strand"] == "+" and h["mismatches"] == 0
               for h in hits)
    assert any(h["chrom"] == "c2" and h["strand"] == "-" and h["mismatches"] == 0
               for h in hits)


def test_exact_scan_is_superset_of_screen():
    """scan_exact() must find every screened site plus seed-only mismatches."""
    guide = "ACGTACGTACGTACGTACGT"
    variant = list(guide)
    for i in (17, 15, 12):                      # three mismatches inside the seed
        variant[i] = "A" if variant[i] != "A" else "C"
    variant = "".join(variant)
    backbone = "TTGGCCAA" * 40
    mini = {"c1": backbone[:100] + guide + "AGG" + backbone + "CC",
            "c2": backbone[:100] + variant + "AGG" + backbone + "GT"}
    idx = OffTargetIndex(mini)
    screen = {(h["chrom"], h["guide_start"], h["strand"])
              for h in idx.search(guide, max_results=1000)}
    exact = {(h["chrom"], h["guide_start"], h["strand"])
             for h in idx.scan_exact(guide)}
    assert screen <= exact
    assert ("c1", 101, "+") in exact            # on-target
    assert ("c2", 101, "+") in exact            # 3 seed mismatches, missed by screen
    assert ("c2", 101, "+") not in screen


# --------------------------------------------------- Phase A/B outputs
def test_phase_a_outputs_consistent():
    out = ROOT / "results" / "09_crispr"
    sel = list(csv.DictReader(open(out / "guides_selected.tsv", encoding="utf-8"),
                              delimiter="\t"))
    summ = list(csv.DictReader(open(out / "candidate_summary.tsv", encoding="utf-8"),
                               delimiter="\t"))
    assert len(summ) == 36
    assert sum(int(r["n_selected"]) for r in summ) == len(sel)
    # every guide: PAM NGG, no bad tier above single '!', CFD <= 0.7
    for r in sel:
        assert r["pam"][1:] == "GG" and len(r["protospacer"]) == 20
        assert r["bad_mark"] in ("", "!")
        assert float(r["off_max_cfd"]) <= 0.7
        assert r["in_domain"] in ("yes", "no")
        assert r["start_base_rule"] in ("ok", "mismatch", "unassigned")
        # RS2 / MIT aggregates present and in range
        assert 0.0 < float(r["rs2"]) < 1.0
        assert 0.0 < float(r["mit_specificity"]) <= 100.0
        assert int(r["off_n_seed0"]) <= int(r["off_n_le4mm"])
        assert int(r["off_n_gt02cfd"]) <= int(r["off_n_le4mm"])
        assert float(r["off_sum_cfd"]) >= float(r["off_max_cfd"]) - 1e-9
        # 冗余共切口径：共切位点（预期双敲）不进残余风险聚合
        assert int(r["off_n_cocut"]) <= int(r["off_n_le4mm"])
        assert int(r["off_cocut_in_cds"]) <= int(r["off_n_cocut"])
        assert float(r["off_max_cfd_nocut"]) <= float(r["off_max_cfd"]) + 1e-9
        assert float(r["off_sum_cfd_nocut"]) <= float(r["off_sum_cfd"]) + 1e-9
        if int(r["off_n_cocut"]) == 0:
            assert float(r["off_max_cfd_nocut"]) == float(r["off_max_cfd"])
            assert float(r["off_sum_cfd_nocut"]) == float(r["off_sum_cfd"])
    # 已拍板的冗余双敲对：互切必须被登记为共切，而不是残余风险
    by_gene = {}
    for r in sel:
        by_gene.setdefault(r["candidate"], {})[int(r["guide_no"])] = r
    partners = {s["candidate"]: {p.split(":")[0]
                                 for p in s["cocut_partners"].split(";") if p}
                for s in summ}
    for g in ("LOC_Os11g02520", "LOC_Os12g02440", "LOC_Os03g20310"):
        assert g in partners and partners[g], g
        assert sum(int(x["off_n_cocut"]) for x in by_gene[g].values()) >= 1, g
    assert "LOC_Os12g02440" in partners["LOC_Os11g02520"]
    assert "LOC_Os11g02520" in partners["LOC_Os12g02440"]
    assert "LOC_Os07g48820" in partners["LOC_Os03g20310"]


def test_build_plan_primer_reconstruction():
    """Rebuild each cassette primer from its protospacer and promoter and
    compare with the emitted plan (in-silico virtual-PCR reconstruction)."""
    out = ROOT / "results" / "09_crispr"
    plan = list(csv.DictReader(open(out / "build_plan.tsv", encoding="utf-8"),
                               delimiter="\t"))
    assert len(plan) == 72
    for row in plan:
        ps, prom = row["protospacer"], row["promoter"]
        fwd, rev = method2_primers(prom, ps)
        assert row["primer_fwd"] == fwd
        assert row["primer_rev"] == rev
        assert row["primer_fwd"][-17:] == METHOD2_SCAFFOLD17
        # promoter prefixes are 16-17 nt in the published system
        pref = METHOD2_PREFIX17[prom]
        assert row["primer_rev"][-len(pref):] == pref
        # overlapping-PCR feasibility: the target part of gRT and the target
        # part of U#-T# must be perfect reverse complements (>=19 nt overlap)
        t_f = fwd[:-len(METHOD2_SCAFFOLD17)]
        t_r = rev[:-len(pref)]
        assert revcomp(t_f) == t_r and len(t_f) >= 19
        assert row["gg_pair"].startswith(("B-R/", "2/", "3/"))


def test_coknock_4cassette_outputs_consistent():
    """Four-cassette co-knockout vector design: 2 gene pairs x 4 cassettes."""
    out = ROOT / "results" / "09_crispr" / "coknock_4cassette"
    if not (out / "vector_plan.tsv").exists():
        pytest.skip("vector results absent on this branch (expected on main)")
    plan = list(csv.DictReader(open(out / "vector_plan.tsv", encoding="utf-8"),
                               delimiter="\t"))
    assert len(plan) == 8
    vectors = {}
    for row in plan:
        vectors.setdefault(row["vector_id"], []).append(row)
    assert len(vectors) == 2
    for vid, rows in vectors.items():
        rows.sort(key=lambda r: int(r["cassette_no"]))
        # 4 cassettes, 2 guides per gene, promoters distinct, GG pairing n=4
        assert [r["cassette_no"] for r in rows] == ["1", "2", "3", "4"]
        genes = [r["candidate"] for r in rows]
        assert genes[0] == genes[1] and genes[2] == genes[3] and genes[0] != genes[2]
        assert [r["promoter"] for r in rows] == ["OsU6a", "OsU6c", "OsU3", "OsU6b"]
        assert [r["gg_pair"] for r in rows] == ["B-R/2", "2/3", "3/4", "4/B-L"]
        for row in rows:
            fwd, rev = method2_primers(row["promoter"], row["protospacer"])
            assert row["primer_fwd"] == fwd and row["primer_rev"] == rev
            exp = "ok" if row["protospacer"][0] == PROMOTER_START_BASE[row["promoter"]] else "mismatch"
            assert row["start_base_rule"] == exp


def test_high_assoc_2cassette_outputs_consistent():
    """Single-gene 2-cassette vectors for the remaining high-association TFs."""
    out = ROOT / "results" / "09_crispr" / "high_assoc_2cassette"
    if not (out / "vector_plan.tsv").exists():
        pytest.skip("vector results absent on this branch (expected on main)")
    plan = list(csv.DictReader(open(out / "vector_plan.tsv", encoding="utf-8"),
                               delimiter="\t"))
    assert len(plan) == 10
    vectors = {}
    for row in plan:
        vectors.setdefault(row["vector_id"], []).append(row)
    assert len(vectors) == 5
    for vid, rows in vectors.items():
        rows.sort(key=lambda r: int(r["cassette_no"]))
        assert [r["cassette_no"] for r in rows] == ["1", "2"]
        assert len({r["candidate"] for r in rows}) == 1
        assert [r["promoter"] for r in rows] == ["OsU6a", "OsU6c"]
        assert [r["gg_pair"] for r in rows] == ["B-R/2", "2/B-L"]
        for row in rows:
            fwd, rev = method2_primers(row["promoter"], row["protospacer"])
            assert row["primer_fwd"] == fwd and row["primer_rev"] == rev


def test_other_family_high_assoc_outputs_consistent():
    """11 other-family >=3-target TFs: phase A + 2-cassette vectors."""
    out = ROOT / "results" / "09_crispr" / "other_family_high_assoc"
    if not (out / "vector_plan.tsv").exists():
        pytest.skip("vector results absent on this branch (expected on main)")
    sel = list(csv.DictReader(open(out / "phaseA" / "guides_selected.tsv",
                                   encoding="utf-8"), delimiter="\t"))
    plan = list(csv.DictReader(open(out / "vector_plan.tsv", encoding="utf-8"),
                               delimiter="\t"))
    assert len(plan) == 22
    assert len({r["candidate"] for r in sel}) == 11
    assert all(r["in_domain"] == "yes" for r in sel if r["candidate"] != "LOC_Os02g45054")
    assert all(float(r["off_max_cfd"]) <= 0.6 for r in sel)
    vectors = {}
    for row in plan:
        vectors.setdefault(row["vector_id"], []).append(row)
    assert len(vectors) == 11
    for vid, rows in vectors.items():
        rows.sort(key=lambda r: int(r["cassette_no"]))
        assert [r["cassette_no"] for r in rows] == ["1", "2"]
        assert len({r["candidate"] for r in rows}) == 1
        assert [r["promoter"] for r in rows] == ["OsU6a", "OsU6c"]
        assert [r["gg_pair"] for r in rows] == ["B-R/2", "2/B-L"]
        for row in rows:
            fwd, rev = method2_primers(row["promoter"], row["protospacer"])
            assert row["primer_fwd"] == fwd and row["primer_rev"] == rev
