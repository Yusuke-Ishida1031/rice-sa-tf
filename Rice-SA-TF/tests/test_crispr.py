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
from on_target import (                        # noqa: E402
    rs2_score, rs2_score_30mer, mit_hit_score, mit_guide_score, MIT_W,
    _tm_staluc, featurize, N_FEAT,
)
from design_targets import selection_sort_key  # noqa: E402
from bsai_filter import (                      # noqa: E402
    BSAI_FWD, BSAI_REV, check_candidate, find_sites, spacer_of,
)


# ------------------------------------------------- iteration ranking keys
def _t(place, cov, rs2, off, cut=0, bad="", gc=60.0, off_sum=None):
    return {"place_rank": place, "coverage": cov, "rs2": rs2,
            "deepspcas9": rs2, "off_max_cfd": off,
            "off_sum_cfd": off_sum if off_sum is not None else off,
            "bad_mark": bad, "gc_pct": gc, "cut_site": cut}


def test_selection_sort_key_legacy():
    """cov_mode=off reproduces the v2.10 lexicographic order exactly:
    coverage is NOT a key, on-target score dominates within a tier."""
    partial_better = _t(0, 0.33, 0.9, 0.1)
    full_worse = _t(0, 1.0, 0.7, 0.3)
    assert selection_sort_key(partial_better, "off") < \
        selection_sort_key(full_worse, "off")   # rs2 dominates, coverage ignored
    # same tier, same on-target: fewer off-targets win
    lo_off = _t(0, 1.0, 0.7, 0.1)
    hi_off = _t(0, 1.0, 0.7, 0.3)
    assert selection_sort_key(lo_off, "off") < selection_sort_key(hi_off, "off")
    # identical tuples for off/prefer when coverage is full
    full = _t(0, 1.0, 0.7, 0.3)
    assert selection_sort_key(full, "off") == selection_sort_key(full, "prefer")


def test_selection_sort_key_cov_prefer():
    """cov_mode=prefer ranks full-isoform-coverage guides first within a tier
    even when the partial one has a better on-target score."""
    partial_better = _t(0, 0.67, 0.9, 0.1)
    full_worse = _t(0, 1.0, 0.5, 0.4)
    assert selection_sort_key(full_worse, "prefer") < \
        selection_sort_key(partial_better, "prefer")
    # coverage never overrides placement tier
    early_partial = _t(1, 1.0, 0.9, 0.1)
    domain_partial = _t(0, 0.5, 0.5, 0.5)
    assert selection_sort_key(domain_partial, "prefer") < \
        selection_sort_key(early_partial, "prefer")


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
    if not (ROOT / "database" / "genome" / "all.chrs.con").exists():
        pytest.skip("local genome database absent (data are not stored on main)")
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
    if not (out / "guides_selected.tsv").exists():
        pytest.skip("local results absent on data-free main")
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
    if not (out / "build_plan.tsv").exists():
        pytest.skip("local results absent on data-free main")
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


# ------------------------------------------------- iteration 3: CRISOT
def test_crisot_anchors_and_v3_outputs():
    """Iteration 3 (#3 aggregation upgrade): CRISOT-Score/Spec.

    Requires the official clone (work/crisot/CRISOT, github.com/bm2-lab/CRISOT;
    CC BY-NC 2.0 -- parameter pkl not redistributed). Anchors from the
    official README/example outputs must reproduce exactly."""
    from crisot_score import (DEFAULT_CRISOT_DIR, OPT, load_crisot,
                              ANCHOR_ON_EQ_OFF, ANCHOR_PAIR2)
    if not (Path(DEFAULT_CRISOT_DIR) / "crisot_modules.py").exists():
        pytest.skip("CRISOT clone absent (git clone bm2-lab/CRISOT to "
                    "work/crisot/CRISOT; external, not in repo)")
    c = load_crisot(DEFAULT_CRISOT_DIR)  # runs the 3-anchor self-check
    assert abs(float(c.single_score_("GAGTCCGAGCAGAAGAAGAANGG",
                                     "GAGTCCGAGCAGAAGAAGAANGG"))
               - ANCHOR_ON_EQ_OFF) < 1e-12
    assert abs(float(c.single_score_("GAGTCCGAGCAGAAGAAGAANGG",
                                     "GAGTCCGAGGAGAAGACGAAGGG"))
               - ANCHOR_PAIR2) < 1e-12

    out = OPT
    if not (out / "crisot_guide_spec.tsv").exists():
        pytest.skip("v3 outputs not generated yet (run crisot_score.py)")
    guides = list(csv.DictReader(open(out / "crisot_guide_spec.tsv",
                                      encoding="utf-8"), delimiter="\t"))
    scored = list(csv.DictReader(open(out / "crisot_offtarget_scores.tsv",
                                      encoding="utf-8"), delimiter="\t"))
    cmp = list(csv.DictReader(open(out / "comparison_vs_mit.tsv",
                                   encoding="utf-8"), delimiter="\t"))
    assert len(guides) == 94 and len(cmp) == 94
    assert sum(int(r["n_off_ngg"]) for r in guides) == len(scored) == 1503
    assert all(int(r["n_off_ngg"]) <= int(r["n_off_total"]) <= 30
               for r in guides)
    assert all(0.0 < float(r["crisot_spec"]) <= 1.0 for r in guides)
    assert all(float(r["crisot_poff"]) >= 0.0 for r in guides)
    gm = {(r["candidate"], r["guide_no"]): r["crisot_spec"] for r in guides}
    cm = {(r["candidate"], r["guide_no"]): r["crisot_spec"] for r in cmp}
    assert gm == cm
    # scored rows must be exactly the NGG off-target rows of the source tables
    import gzip
    g23 = {(r["candidate"], r["guide_no"]): r["protospacer"] + r["pam"]
           for r in guides}
    src = []
    for p in (ROOT / "results" / "09_crispr" / "off_targets_selected.tsv.gz",
              ROOT / "results" / "09_crispr" / "other_family_high_assoc"
              / "phaseA" / "off_targets_selected.tsv.gz"):
        with gzip.open(p, "rt", encoding="utf-8") as fh:
            src.extend(csv.DictReader(fh, delimiter="\t"))
    expect = {(r["candidate"], r["protospacer"] + r["pam"], r["off_chrom"],
               r["off_guide_start"], r["off_protospacer"] + r["off_pam"])
              for r in src if r["off_pam"].endswith("GG")}
    got = {(r["candidate"], g23[(r["candidate"], r["guide_no"])],
            r["off_chrom"], r["off_guide_start"], r["off_23nt"])
           for r in scored}
    assert got == expect


# --------------------------------------------------- Iteration 4: bulge scan
def _bulge_tokens_ref(g_str, t_str):
    """Independent notebook-convention tokenizer (golden check for
    crispr_bulge_model.tokenize_pair; token = 5*g+t over ACGT-, N->diagonal)."""
    alpha = "ACGT-"
    idx = {c: i for i, c in enumerate(alpha)}
    out = []
    for gc, tc in zip(g_str.rjust(24, "-"), t_str.rjust(24, "-")):
        if gc == "N":
            c = 4 if tc == "-" else idx[tc]
            out.append(5 * c + c)
        else:
            a = 4 if gc == "-" else idx[gc]
            b = 4 if tc == "-" else idx[tc]
            out.append(5 * a + b)
    return out


def test_bulge_token_mapping():
    from crispr_bulge_model import tokenize_pair
    # content tokens sit at the tail (leading '-' pads fill to 24):
    # plain pair, DNA bulge (guide gap), RNA bulge (off gap), N diagonal
    assert tokenize_pair("AA" + "NGG", "AT" + "TGG").tolist()[-5:] == \
        [0, 3, 18, 12, 12]           # (N, T) -> diagonal T
    assert tokenize_pair("A-" + "NGG", "AA" + "TGG").tolist()[-5:] == \
        [0, 20, 18, 12, 12]          # ("-", A) = DNA bulge; (N,T) diagonal
    assert tokenize_pair("AA" + "NGG", "A-" + "TGG").tolist()[-5:] == \
        [0, 4, 18, 12, 12]           # (A, "-") = RNA bulge; (N,T) diagonal
    ref = _bulge_tokens_ref("ACGTACGTACGTACGTACGTNGG",
                            "ACGTACGTACGTACGTACGTAGG")
    got = tokenize_pair("ACGTACGTACGTACGTACGTNGG",
                        "ACGTACGTACGTACGTACGTAGG").tolist()
    assert got == ref
    assert len(got) == 24 and got[-1] == 5 * 2 + 2  # (G, G) PAM pair at tail
    # 23-char RNA strings left-pad both sides to 24 (Padding_type.GAP)
    g23 = "ACGTACGTACGTACGTACGTNGG"
    t23 = "CGTACG-TACGTACGTACGTAGG"
    pad_ref = _bulge_tokens_ref(g23.rjust(24, "-"), t23.rjust(24, "-"))
    assert tokenize_pair(g23, t23).tolist() == pad_ref


def test_bulge_scan_planted_sites():
    from crispr_bulge_model import ensemble_probs, tokenize_pair
    from bulge_scan import scan_guide

    g = GUIDE_B = "ATGCGTACGTTAGCCAGTCA"
    flank = "ATATATAT" * 12
    dna_b, rna_b = 9, 11
    w21 = g[:dna_b] + "A" + g[dna_b:]                 # extra base at slot 9
    w21_mm = w21[:12] + ("C" if w21[12] != "C" else "G") \
        + w21[13:17] + ("G" if w21[17] != "G" else "T") + w21[18:]
    g_rna_del = g[:rna_b] + g[rna_b + 1:]             # genomic = guide minus base 11
    chrom = (flank + g + "AGG" + flank                # on-target
             + w21 + "AGG" + flank                    # DNA bulge (mm 0)
             + w21_mm + "AGG" + flank                 # DNA bulge (2 seed mm)
             + "A" + g_rna_del + "AGG" + flank)       # RNA bulge (mm 0)
    idx = OffTargetIndex({"c1": chrom})
    i_ont = len(flank)
    i_dna = i_ont + 23 + len(flank)
    i_dna2 = i_dna + 24 + len(flank)
    i_rna = i_dna2 + 24 + len(flank)

    hits, n_cand = scan_guide(idx, "LOC_TEST", 1, GUIDE_B, set(),
                              "c1", i_ont, ensemble_probs)
    # on-target frame never reported
    assert all(h["off_guide_start"] != i_ont + 1 for h in hits)
    # planted DNA bulge (exact): frame starts at w21[1], PAM AGG. Both the
    # perfect alignment (b=9, mm=0) and a shifted one (b=8, mm=1) stay under
    # the 4mm cap; dedup keeps the model's best-scoring alignment, so assert
    # consistency instead of a specific b.
    dna = [h for h in hits if h["bulge_type"] == "DNA"
           and h["off_guide_start"] == i_dna + 2]
    assert len(dna) == 1
    d0 = dna[0]
    assert d0["off_pam"] == "AGG"
    assert d0["bulge_pos"] in (dna_b - 1, dna_b)
    assert (d0["mismatches"] == 0) == (d0["cfd_bulge"] == 1.0)
    assert (d0["mismatches"] == 0) == (d0["bulge_pos"] == dna_b)
    assert 0.0 <= d0["bulge_prob"] <= 1.0
    # planted DNA bulge with 2 seed-region mismatches: recalled via <=2mm
    # expansion of the bulge-shifted seed query (several b alignments can
    # stay under the 4mm cap; dedup keeps the best -- assert recall only)
    dna2 = [h for h in hits if h["bulge_type"] == "DNA"
            and h["off_guide_start"] == i_dna2 + 2]
    assert len(dna2) >= 1
    assert all(h["mismatches"] <= 4 for h in dna2)
    # planted RNA bulge: genomic = guide minus base 11; frame at 'A' prefix
    rna = [h for h in hits if h["bulge_type"] == "RNA"
           and h["off_guide_start"] == i_rna + 1]
    assert len(rna) == 1
    r0 = rna[0]
    assert r0["off_pam"] == "AGG"
    # mm=0 alignment is unique to the true bulge slot (b=11); dedup keeps
    # the model's best row, so assert the perfect alignment when it wins
    assert r0["bulge_pos"] in (rna_b - 1, rna_b)
    assert (r0["mismatches"] == 0) == (r0["cfd_bulge"] == 1.0)
    assert 0.0 <= r0["bulge_prob"] <= 1.0
    # golden token check on the planted DNA hit, notebook convention:
    # guide side 21 slots (gap at b) + NGG, off side 21 real bases + AGG
    g_str = g[:dna_b] + "-" + g[dna_b:] + "NGG"
    t_str = w21 + "AGG"
    assert len(g_str) == len(t_str) == 24
    expect = _bulge_tokens_ref(g_str, t_str)
    got = tokenize_pair(g_str, t_str).tolist()
    assert got == expect
    # cfd_bulge continuity column is consistent with the reported
    # alignment (mm=0 -> PAM-only CFD=1.0; shifted alignments score <1)


# --------------------------------------------------- safety gate / pareto report
def test_safety_gate_tiers_and_consequence():
    from reference import Transcript
    from safety_gate import classify_hit, hit_consequence

    # self / cocut are never hard-excluded
    assert classify_hit(0.9999, "CDS", "early_CDS", 0.9999, is_self=True) == "self"
    assert classify_hit(0.9999, "CDS", "early_CDS", 0.9999, is_cocut=True) == "cocut"
    # high-confidence + high-consequence CDS hit -> hard_exclude
    assert classify_hit(0.9998, "CDS", "early_CDS", 0.9995) == "hard_exclude"
    assert classify_hit(0.95, "CDS", "pfam_domain", 0.90) == "hard_exclude"
    # late CDS (outside domain) is manual review, not hard-excluded
    assert classify_hit(0.9998, "CDS", "CDS_other", 0.9995) == "manual_review"
    # low fold agreement downgrades high prob to manual review
    assert classify_hit(0.9998, "CDS", "early_CDS", 0.60) == "manual_review"
    # medium prob CDS -> manual review
    assert classify_hit(0.75, "CDS", "pfam_domain", 0.70) == "manual_review"
    # high prob non-CDS -> manual review
    assert classify_hit(0.99, "intergenic", "intergenic", 0.99) == "manual_review"
    # below thresholds -> low
    assert classify_hit(0.40, "CDS", "early_CDS", 0.40) == "low"

    t = Transcript("FAKE.1", "FAKE", "Chr1", "+")
    t.exons = [(101, 500)]
    t.cds = [(101, 500)]
    t.five_utr = []
    t.three_utr = []
    t.finalize()
    by_locus = {"FAKE": [t]}
    pfam = {"FAKE.1": [("PF00001", 1, 20)]}   # cds offsets 1-60 -> 101-160
    cons, off, dom = hit_consequence("FAKE", 130, by_locus, pfam)
    assert (cons, off, dom) == ("pfam_domain", 30, "PF00001")
    cons, off, dom = hit_consequence("FAKE", 250, by_locus, pfam)
    assert cons == "early_CDS" and off == 150 and dom == ""
    cons, off, dom = hit_consequence("FAKE", 450, by_locus, pfam)
    assert cons == "CDS_other" and off == 350
    assert hit_consequence("", 130, by_locus, pfam)[0] == "intergenic"
    assert hit_consequence("FAKE", 600, by_locus, pfam)[0] == "downstream"


def test_ensemble_probs_folds_consistent():
    from crispr_bulge_model import ensemble_probs, ensemble_probs_folds, tokenize_pair
    tok = tokenize_pair("ACGTACGTACGTACGTACGTNGG", "ACGTACGTACGTACGTACGTAGG")
    folds = ensemble_probs_folds(tok[None, :])
    assert folds.shape == (5, 1)
    assert abs(float(folds.mean()) - float(ensemble_probs(tok[None, :])[0])) < 1e-6


def test_pareto_report_metrics():
    from pareto_report import compute_metrics
    rows = [
        {"deepspcas9": "60.0", "off_max_cfd": "0.20", "coverage": "1.0",
         "cfd_fallback": "no"},
        {"deepspcas9": "40.0", "off_max_cfd": "0.65", "coverage": "0.5",
         "cfd_fallback": "yes"},
    ]
    cfg = {"guides": rows, "bulge": Path("no_such_bulge.tsv"),
           "crisot": Path("no_such_crisot.tsv")}
    m = compute_metrics(cfg)
    assert m["n_guides"] == 2
    assert m["deepspcas9_mean"] == 50.0
    assert m["deepspcas9_min"] == 40.0
    assert m["off_max_cfd_violations_gt06"] == 1
    assert m["cfd_fallback_yes"] == 1
    assert m["full_coverage_slots"] == 1
    assert m["coverage_mean"] == 0.75
    assert m["high_risk_bulge_guides"] is None
    assert m["gate_hard_exclude_candidates"] is None


def test_pareto_report_gate_stats(tmp_path):
    from pareto_report import compute_metrics
    d = tmp_path
    with open(d / "bulge_gate_decisions.tsv", "w", encoding="utf-8",
              newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["locus", "protospacer", "gate"])
        w.writerow(["G1", "AAA", "excluded"])
        w.writerow(["G1", "CCC", "review"])
        w.writerow(["G1", "GGG", "pass"])
        w.writerow(["G2", "TTT", "pass"])
    with open(d / "gate_slot_summary.tsv", "w", encoding="utf-8",
              newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["locus", "slots_unfilled_due_to_hold"])
        w.writerow(["G1", "1"])
        w.writerow(["G2", "0"])
    cfg = {"guides": [{"deepspcas9": "50.0", "off_max_cfd": "0.1",
                       "coverage": "1.0", "cfd_fallback": "no"}],
           "bulge": Path("no_such_bulge.tsv"),
           "crisot": Path("no_such_crisot.tsv"),
           "dir": d}
    m = compute_metrics(cfg)
    assert m["gate_hard_exclude_candidates"] == 1
    assert m["gate_manual_review_candidates"] == 1
    assert m["gate_pass_candidates"] == 2
    assert m["gate_unfilled_slots_due_to_hold"] == 1


def test_phaseB_vfinal2_outputs():
    """vfinal2 Phase B regeneration: 94 guides, 47 genes, OsbZIP60 new g2,
    old g2 absent from Phase B design files, audit report has no FAIL."""
    base = ROOT / "results" / "09_crispr" / "phaseB_vfinal2"
    if not (base / "build_plan.tsv").exists():
        pytest.skip("vfinal2 Phase B outputs not generated")
    plan = list(csv.DictReader(open(base / "build_plan.tsv", encoding="utf-8"),
                               delimiter="\t"))
    amp = list(csv.DictReader(open(base / "amplicon_primers.tsv",
                                   encoding="utf-8"), delimiter="\t"))
    order = list(csv.DictReader(open(base / "primers_order.tsv",
                                     encoding="utf-8"), delimiter="\t"))
    assert len(plan) == 94 and len({r["candidate"] for r in plan}) == 47
    assert len(order) == 487
    by_guide = {}
    for r in amp:
        by_guide.setdefault((r["candidate"], r["guide_no"]), 0)
        by_guide[(r["candidate"], r["guide_no"])] += 1
    assert len(by_guide) == 94 and all(n >= 1 for n in by_guide.values())
    osb = [r for r in plan if r["candidate"] == "LOC_Os07g44950"]
    assert len(osb) == 2
    assert {r["protospacer"] for r in osb} == {
        "GCCCTCAAGCAGCAATTGGG", "GGGAGAGCGCGCACCAGTCG"}
    txt = "\n".join((base / f).read_text(encoding="utf-8") for f in
                    ("build_plan.tsv", "primers_order.tsv",
                     "amplicon_primers.tsv"))
    assert "CCTGGCGGTGAGGTCGGCGA" not in txt
    audit = ROOT / "results" / "09_crispr" / "phaseB_vfinal2_audit" / \
        "audit_summary.tsv"
    if audit.exists():
        rows = list(csv.DictReader(open(audit, encoding="utf-8"),
                                   delimiter="\t"))
        assert all(r["status"] != "FAIL" for r in rows)


def test_transcript_coordinate_strand_and_cross_exon():
    """Strand-aware CDS offset <-> genomic mapping, domain intervals, and
    deletions with two cut points in different exons (plus and minus)."""
    from reference import (
        Transcript, cds_offsets_between_cuts, cds_offsets_in_genomic_interval,
        domain_genomic_interval,
    )

    def make(strand):
        t = Transcript(f"T_{strand}.1", f"T_{strand}", "Chr1", strand)
        t.exons = [(101, 200), (301, 400)]
        t.cds = [(101, 200), (301, 400)]
        t.five_utr = []
        t.three_utr = []
        t.finalize()
        return t

    # plus strand: offsets increase with genomic coordinate
    p = make("+")
    assert p.cds_offset_of_genomic(101) == 1
    assert p.cds_offset_of_genomic(200) == 100
    assert p.cds_offset_of_genomic(301) == 101
    assert p.cds_offset_of_genomic(400) == 200
    assert p.spliced_pos_of_cds_offset(1) == (101, 101)
    assert p.spliced_pos_of_cds_offset(100) == (200, 200)
    assert p.spliced_pos_of_cds_offset(101) == (301, 301)
    assert p.spliced_pos_of_cds_offset(200) == (400, 400)
    # domain aa1-10 -> CDS offsets 1..30 -> genomic 101..130
    assert domain_genomic_interval(p, "PF", 1, 10) == (101, 130)
    # domain aa34-66 -> offsets 100..198 crosses the exon junction
    assert domain_genomic_interval(p, "PF", 34, 66) == (200, 398)
    # cross-exon deletion between cut1=150 (exon1) and cut2=350 (exon2):
    # deleted bases 151..200 (offsets 51..100) + 301..350 (offsets 101..150)
    assert cds_offsets_in_genomic_interval(p, 151, 350) == list(range(51, 151))
    assert cds_offsets_between_cuts(p, 150, 350) == list(range(51, 151))
    # pure intron interval contains no CDS offsets
    assert cds_offsets_in_genomic_interval(p, 201, 300) == []

    # minus strand: transcript 5' end is the higher genomic coordinate
    m = make("-")
    assert m.cds_offset_of_genomic(400) == 1
    assert m.cds_offset_of_genomic(301) == 100
    assert m.cds_offset_of_genomic(200) == 101
    assert m.cds_offset_of_genomic(101) == 200
    assert m.spliced_pos_of_cds_offset(1) == (400, 400)
    assert m.spliced_pos_of_cds_offset(100) == (301, 301)
    assert m.spliced_pos_of_cds_offset(101) == (200, 200)
    assert m.spliced_pos_of_cds_offset(200) == (101, 101)
    # domain aa1-10 -> offsets 1..30 -> genomic 371..400
    assert domain_genomic_interval(m, "PF", 1, 10) == (371, 400)
    # domain aa34-66 -> offsets 100..198 -> 301..103 (spans intron)
    assert domain_genomic_interval(m, "PF", 34, 66) == (103, 301)
    # round-trip consistency at domain boundaries
    for t in (p, m):
        for off in (1, 30, 100, 101, 150, 198, 200):
            pos = t.spliced_pos_of_cds_offset(off)[0]
            assert t.cds_offset_of_genomic(pos) == off
    # cross-exon deletion on minus gives the same CDS offset set (51..150)
    assert cds_offsets_between_cuts(m, 150, 350) == list(range(51, 151))
    assert cds_offsets_in_genomic_interval(m, 201, 300) == []


def test_functional_review_outputs():
    base = ROOT / "results" / "09_crispr" / "phaseB_vfinal2_review"
    if not (base / "inframe_deletion_review.tsv").exists():
        pytest.skip("functional review outputs not generated")
    inf = list(csv.DictReader(open(base / "inframe_deletion_review.tsv",
                                   encoding="utf-8"), delimiter="\t"))
    pf = list(csv.DictReader(open(base / "pfam_uncovered_review.tsv",
                                  encoding="utf-8"), delimiter="\t"))
    assert len(inf) == 15 and len(pf) == 5
    assert all(r["baseline_version"].startswith("vfinal2")
               for r in inf + pf)
    assert set(r["candidate"] for r in pf) == {
        "LOC_Os02g45054", "LOC_Os05g50310", "LOC_Os08g34010",
        "LOC_Os09g24820", "LOC_Os12g10630"}
    overlap = {r["candidate"] for r in inf} & {r["candidate"] for r in pf}
    assert overlap == {"LOC_Os02g45054", "LOC_Os09g24820", "LOC_Os12g10630"}
    amp = list(csv.DictReader(open(base / "LOC_Os08g43090_amplicon_review.tsv",
                                   encoding="utf-8"), delimiter="\t"))
    assert len(amp) >= 4
    assert any(r["row_type"] == "existing_pair" for r in amp)
    assert any(r["row_type"].startswith("candidate") for r in amp)
    assert (base / "recipient_genotype_validation_checklist.txt").exists()
    assert (base / "functional_review_summary.txt").exists()
    assert (base / "README.txt").exists()


def test_phaseB_vfinal2_revision_outputs():
    base = ROOT / "results" / "09_crispr" / "phaseB_vfinal2_revision"
    if not (base / "amplicon_primers.tsv").exists():
        pytest.skip("Phase B revision outputs not generated")
    amp = list(csv.DictReader(open(base / "amplicon_primers.tsv",
                                   encoding="utf-8"), delimiter="\t"))
    order = list(csv.DictReader(open(base / "primers_order.tsv",
                                     encoding="utf-8"), delimiter="\t"))
    assert len(amp) == 555 and len(order) == 489
    p3 = [r for r in amp if r["candidate"] == "LOC_Os08g43090"
          and r["guide_no"] == "2" and r["pair_no"] == "3"]
    assert len(p3) == 1
    assert p3[0]["fwd_seq"] == "TTTTATTTTCGAGCTCCCCT"
    assert p3[0]["rev_seq"] == "AATGTACCTCATCTTACGCT"
    assert p3[0]["product_bp"] == "1245"
    # frozen package unchanged
    frozen = ROOT / "results" / "09_crispr" / "phaseB_vfinal2"
    famp = list(csv.DictReader(open(frozen / "amplicon_primers.tsv",
                                    encoding="utf-8"), delimiter="\t"))
    forder = list(csv.DictReader(open(frozen / "primers_order.tsv",
                                      encoding="utf-8"), delimiter="\t"))
    assert len(famp) == 554 and len(forder) == 487
    audit = ROOT / "results" / "09_crispr" / "phaseB_vfinal2_revision_audit" / \
        "audit_summary.tsv"
    if audit.exists():
        rows = list(csv.DictReader(open(audit, encoding="utf-8"),
                                   delimiter="\t"))
        assert all(r["status"] != "FAIL" for r in rows)


def test_functional_review_corrected_outputs():
    base = ROOT / "results" / "09_crispr" / "phaseB_vfinal2_review_corrected"
    if not (base / "pfam_uncovered_review.tsv").exists():
        pytest.skip("corrected functional review outputs not generated")
    inf = list(csv.DictReader(open(base / "inframe_deletion_review.tsv",
                                   encoding="utf-8"), delimiter="\t"))
    pf = list(csv.DictReader(open(base / "pfam_uncovered_review.tsv",
                                  encoding="utf-8"), delimiter="\t"))
    p5 = list(csv.DictReader(open(base / "pfam5_correction.tsv",
                                  encoding="utf-8"), delimiter="\t"))
    assert len(inf) == 15 and len(pf) == 8 and len(p5) == 5
    assert sum(1 for r in inf if r["cds_frame_preserved"] == "no") == 4
    assert set(r["candidate"] for r in pf) == {
        "LOC_Os02g45054", "LOC_Os03g08460", "LOC_Os03g08470",
        "LOC_Os03g08490", "LOC_Os05g50310", "LOC_Os07g42510",
        "LOC_Os11g02480", "LOC_Os12g10630"}
    assert sum(1 for r in pf if r["interpro_affected"] == "yes") == 3
    assert len(list(csv.DictReader(open(
        base / "recipient_validation_targets.tsv", encoding="utf-8"),
        delimiter="\t"))) == 94
    assert len(list(csv.DictReader(open(
        base / "recipient_primer_binding_targets.tsv", encoding="utf-8"),
        delimiter="\t"))) == 1204
    assert len(list(csv.DictReader(open(
        base / "recipient_dual_guide_intervals.tsv", encoding="utf-8"),
        delimiter="\t"))) == 47


def test_phaseA_domain_fix_audit_outputs():
    base = ROOT / "results" / "09_crispr" / "phaseA_domain_fix_audit"
    if not (base / "phaseA_bug_impact_summary.txt").exists():
        pytest.skip("Phase A domain-fix audit outputs not generated")
    rec = list(csv.DictReader(open(base / "phaseA_domain_recalculation.tsv",
                                   encoding="utf-8"), delimiter="\t"))
    neg = list(csv.DictReader(open(base / "phaseA_negative_strand_impact.tsv",
                                   encoding="utf-8"), delimiter="\t"))
    diff = list(csv.DictReader(open(base / "phaseA_selection_diff.tsv",
                                    encoding="utf-8"), delimiter="\t"))
    assert len(rec) > 0 and len(neg) > 0 and len(diff) == 94
    assert all(r["strand"] == "-" for r in neg)
    assert all(r["baseline_version"].startswith("vfinal2") for r in rec)
    assert any(r["in_domain_changed"] == "yes" for r in rec)
    assert any(r["place_rank_changed"] == "yes" for r in rec)


def test_changed_slot_review_outputs():
    base = ROOT / "results" / "09_crispr" / "phaseA_changed_slot_review"
    if not (base / "changed_slots_biological_review.tsv").exists():
        pytest.skip("changed-slot biological review not generated")
    changed = list(csv.DictReader(open(
        base / "changed_slots_biological_review.tsv", encoding="utf-8"),
        delimiter="\t"))
    non_dom = list(csv.DictReader(open(
        base / "non_domain_selection_review.tsv", encoding="utf-8"),
        delimiter="\t"))
    assert len(changed) == 28 and len(non_dom) == 7
    assert all(r["baseline_version"].startswith("vfinal2") for r in changed)
    assert all(r["baseline_version"].startswith("vfinal2") for r in non_dom)
    assert any(r["new_domain_edge_status"] == "strict_inside" for r in changed)
    assert any(r["new_domain_edge_status"] == "within_30bp_window" for r in changed)
    assert all(r["why_non_domain"] for r in non_dom)


def test_vfinal3_status_outputs():
    base = ROOT / "results" / "09_crispr" / "phaseA_vfinal3"
    if not (base / "vfinal3_gene_status.tsv").exists():
        pytest.skip("vfinal3 status outputs not generated")
    genes = list(csv.DictReader(open(base / "vfinal3_gene_status.tsv",
                                     encoding="utf-8"), delimiter="\t"))
    slots = list(csv.DictReader(open(base / "vfinal3_slot_status.tsv",
                                     encoding="utf-8"), delimiter="\t"))
    formal = list(csv.DictReader(open(base / "vfinal3_guides_formal.tsv",
                                      encoding="utf-8"), delimiter="\t"))
    assert len(genes) == 47 and len(slots) == 94
    gmap = {r["locus"]: r for r in genes}
    assert gmap["LOC_Os02g45054"]["gene_status"] == "no_valid_design"
    assert gmap["LOC_Os11g02480"]["gene_status"] == "review_required"
    for loc in ("LOC_Os01g53040", "LOC_Os03g08460",
                "LOC_Os03g20310", "LOC_Os09g24820"):
        assert gmap[loc]["gene_status"] == "review_required"
    smap = {(r["locus"], r["guide_no"]): r for r in slots}
    for k in (("LOC_Os01g53040", "2"), ("LOC_Os03g08460", "1"),
              ("LOC_Os03g20310", "2"), ("LOC_Os09g24820", "2"),
              ("LOC_Os11g02480", "1"), ("LOC_Os11g02480", "2")):
        assert smap[k]["slot_status"] == "review_required"
    for k in (("LOC_Os02g03960", "2"), ("LOC_Os11g02520", "2"),
              ("LOC_Os12g02440", "2")):
        assert smap[k]["slot_status"] == "conditional"
    assert all(r["design_status"] in ("approved", "conditional") for r in formal)
    assert all(r["recipient_validation_status"] ==
               "recipient_validation_pending" for r in slots)
    assert len(formal) == 82 and len({r["candidate"] for r in formal}) == 41
    formal_loci = {r["candidate"] for r in formal}
    assert "LOC_Os02g45054" not in formal_loci
    assert "LOC_Os11g02480" not in formal_loci
    for loc in ("LOC_Os01g53040", "LOC_Os03g08460",
                "LOC_Os03g20310", "LOC_Os09g24820"):
        assert loc not in formal_loci
    for loc in ("LOC_Os02g03960", "LOC_Os11g02520", "LOC_Os12g02440"):
        assert loc in formal_loci
    assert all(r["recipient_validation_status"] ==
               "recipient_validation_pending" for r in genes)
    assert all(r["gene_status"] in ("approved", "conditional",
                                    "review_required", "no_valid_design")
               for r in genes)
    assert (base / "boundary_window_review.tsv").exists()
    assert (base / "boundary_window_alternatives_summary.tsv").exists()
    assert (base / "LOC_Os11g02480_candidate_review.tsv").exists()
    assert (base / "LOC_Os11g02480_candidate_risk_summary.txt").exists()
    assert (base / "LOC_Os11g02480_candidate_risk_review.tsv").exists()
    assert (base / "LOC_Os11g02480_in_domain_pair_check.txt").exists()
    assert (base / "LOC_Os02g45054_alternatives_review.tsv").exists()
    assert (base / "special_gene_review_summary.txt").exists()
    # 02g45054: every in_domain=yes candidate must exceed the 0.7 screen cap
    alt02 = list(csv.DictReader(open(
        base / "LOC_Os02g45054_alternatives_review.tsv", encoding="utf-8"),
        delimiter="\t"))
    flag02 = [r for r in alt02 if r["in_domain_flag"] == "yes"]
    assert len(flag02) == 16
    assert all(float(r["off_max_cfd_screen"]) > 0.7 for r in flag02)
    # 11g02480: no valid strict in-domain candidate under constraints
    alt11 = list(csv.DictReader(open(
        base / "LOC_Os11g02480_alternatives_review.tsv", encoding="utf-8"),
        delimiter="\t"))
    assert all(r["valid_in_domain_candidate_under_constraints"] == "no"
               for r in alt11)
    # AACAG candidate remains hold; genome match verified
    cand = list(csv.DictReader(open(
        base / "LOC_Os11g02480_candidate_review.tsv", encoding="utf-8"),
        delimiter="\t"))[0]
    assert cand["protospacer"] == "AACAGCAGCTCAAAGATCGT"
    assert cand["genome_protospacer_match"] == "yes"
    assert cand["genome_pam_match"] == "yes"
    assert cand["bulge_gate"] == "review"


def test_vfinal3_phaseB_and_review_outputs():
    base = ROOT / "results" / "09_crispr" / "phaseB_vfinal3"
    if not (base / "build_plan.tsv").exists():
        pytest.skip("vfinal3 Phase B outputs not generated")
    plan = list(csv.DictReader(open(base / "build_plan.tsv", encoding="utf-8"),
                               delimiter="\t"))
    assert len(plan) == 82 and len({r["candidate"] for r in plan}) == 41
    audit = ROOT / "results" / "09_crispr" / "phaseB_vfinal3_audit" / \
        "audit_summary.tsv"
    if audit.exists():
        rows = list(csv.DictReader(open(audit, encoding="utf-8"),
                                   delimiter="\t"))
        assert all(r["status"] != "FAIL" for r in rows)
    rev = ROOT / "results" / "09_crispr" / "phaseB_vfinal3_review"
    if (rev / "vfinal3_vs_vfinal2_slot_changes.tsv").exists():
        sc = list(csv.DictReader(open(
            rev / "vfinal3_vs_vfinal2_slot_changes.tsv", encoding="utf-8"),
            delimiter="\t"))
        assert len(sc) == 94
        assert (rev / "recipient_validation_targets.tsv").exists()
        assert (rev / "VFINAL3_SUMMARY.txt").exists()


def test_frozen_history_unchanged():
    import subprocess
    top = subprocess.run(
        ["git", "-C", str(ROOT), "rev-parse", "--show-toplevel"],
        capture_output=True, text=True)
    if top.returncode != 0:
        pytest.skip("git metadata not available")
    frozen = [
        "results/09_crispr/opt/vfinal",
        "results/09_crispr/opt/vfinal2",
        "results/09_crispr/opt/vfinal2_domainfix_check",
        "results/09_crispr/phaseB_vfinal2",
        "results/09_crispr/phaseB_vfinal2_audit",
        "results/09_crispr/phaseB_vfinal2_review",
        "results/09_crispr/phaseB_vfinal2_review_corrected",
        "results/09_crispr/phaseB_vfinal2_revision",
        "results/09_crispr/phaseB_vfinal2_revision_audit",
        "results/09_crispr/phaseA_domain_fix_audit",
        "results/09_crispr/phaseA_changed_slot_review",
    ]
    res = subprocess.run(
        ["git", "-C", str(ROOT), "status", "--porcelain", "--", *frozen],
        capture_output=True, text=True)
    assert res.returncode == 0, res.stderr
    assert res.stdout.strip() == "", res.stdout


def test_vfinal3_provenance_and_correspondence():
    import hashlib
    base = ROOT / "results" / "09_crispr"
    pa = base / "phaseA_vfinal3"
    man = pa / "file_manifest.tsv"
    if not man.exists():
        pytest.skip("vfinal3 provenance manifest not generated")
    rows = list(csv.DictReader(open(man, encoding="utf-8"), delimiter="\t"))
    assert len(rows) > 20
    for r in rows:
        p = ROOT / r["file"]
        assert p.exists(), r["file"]
        if str(r["file"]).replace("\\", "/").startswith("results/"):
            # delivered result files must be byte-identical to the recorded
            # manifest (historical freeze); module scripts may keep evolving
            # in later revisions (vfinal3_revision1), so only their presence
            # is asserted here
            assert hashlib.md5(p.read_bytes()).hexdigest() == r["md5"], r["file"]
    assert (pa / "version_info.txt").exists()
    assert (pa / "LOC_Os11g02480_candidate_risk_summary.txt").exists()
    assert (pa / "LOC_Os11g02480_candidate_risk_review.tsv").exists()
    assert (pa / "LOC_Os02g45054_alternatives_review.tsv").exists()
    formal = list(csv.DictReader(open(
        pa / "formal_guides" / "guides_selected.tsv", encoding="utf-8"),
        delimiter="\t"))
    plan = list(csv.DictReader(open(
        base / "phaseB_vfinal3" / "build_plan.tsv", encoding="utf-8"),
        delimiter="\t"))
    amp = list(csv.DictReader(open(
        base / "phaseB_vfinal3" / "amplicon_primers.tsv", encoding="utf-8"),
        delimiter="\t"))
    fkeys = {(r["candidate"], r["guide_no"]) for r in formal}
    pkeys = {(r["candidate"], r["cassette_no"]) for r in plan}
    akeys = {(r["candidate"], r["guide_no"]) for r in amp}
    assert fkeys == pkeys and akeys <= fkeys
    rev = base / "phaseB_vfinal3_review"
    assert len(list(csv.DictReader(open(
        rev / "recipient_validation_targets.tsv", encoding="utf-8"),
        delimiter="\t"))) == len(formal)
    assert len(list(csv.DictReader(open(
        rev / "recipient_dual_guide_intervals.tsv", encoding="utf-8"),
        delimiter="\t"))) == 41
    assert len(list(csv.DictReader(open(
        rev / "pair_deletion_cds_review_vfinal3.tsv", encoding="utf-8"),
        delimiter="\t"))) == 41


def test_vfinal3_inclusion_reconciliation():
    pa = ROOT / "results" / "09_crispr" / "phaseA_vfinal3"
    rec_p = pa / "vfinal3_formal_inclusion_reconciliation.tsv"
    if not rec_p.exists():
        pytest.skip("vfinal3 inclusion reconciliation not generated")
    rows = list(csv.DictReader(open(rec_p, encoding="utf-8"), delimiter="\t"))
    checks = list(csv.DictReader(open(
        pa / "vfinal3_inclusion_reconciliation_checks.tsv", encoding="utf-8"),
        delimiter="\t"))
    assert len(rows) == 47
    required = {"gene_id", "g1_status", "g2_status", "gene_status",
                "formal_included", "exclusion_reason", "phaseB_guide_count"}
    assert required <= set(rows[0].keys())
    formal = [r for r in rows if r["formal_included"] == "yes"]
    excl = [r for r in rows if r["formal_included"] == "no"]
    assert len(formal) == 41 and len(excl) == 6
    assert sum(int(r["phaseB_guide_count"]) for r in rows) == 82
    assert all(int(r["phaseB_guide_count"]) == 2 for r in formal)
    assert all(int(r["phaseB_guide_count"]) == 0 for r in excl)
    assert all(r["exclusion_reason"] for r in excl)
    assert all(not r["exclusion_reason"] for r in formal)
    boundary = {"LOC_Os01g53040", "LOC_Os03g08460",
                "LOC_Os03g20310", "LOC_Os09g24820"}
    assert boundary <= {r["gene_id"] for r in excl}
    assert all(int(r["phaseB_guide_count"]) == 0 for r in rows
               if r["gene_id"] in boundary)
    assert len(checks) == 8 and all(c["status"] == "PASS" for c in checks)
    g09 = next(r for r in rows if r["gene_id"] == "LOC_Os09g25070")
    assert g09["formal_included"] == "yes"
    assert "BsaI" in g09["construct_compatibility_note"]


def test_vfinal3_manual_review_outputs():
    pa = ROOT / "results" / "09_crispr" / "phaseA_vfinal3"
    mr = pa / "manual_review"
    if not (mr / "manual_review_decisions.tsv").exists():
        pytest.skip("vfinal3 manual review outputs not generated")
    dec = list(csv.DictReader(open(mr / "manual_review_decisions.tsv",
                                   encoding="utf-8"), delimiter="\t"))
    dmap = {r["item_id"]: r for r in dec}
    assert dmap["boundary_LOC_Os03g20310_g2"]["recommended_decision"] == \
        "decided_keep_review_required"
    for item in ("boundary_LOC_Os01g53040_g2", "boundary_LOC_Os03g08460_g1",
                 "boundary_LOC_Os09g24820_g2"):
        assert dmap[item]["decision_status"] == "recommended_pending_user_approval"
    b = {(r["locus"], r["slot_guide_no"]): r for r in csv.DictReader(open(
        mr / "boundary_slot_decision_package.tsv", encoding="utf-8"),
        delimiter="\t")}
    assert len(b) == 4
    assert b[("LOC_Os03g20310", "2")]["decision"] == "decided_keep_review_required"
    assert b[("LOC_Os03g20310", "2")]["recommended_candidate"] == ""
    for k in (("LOC_Os01g53040", "2"), ("LOC_Os03g08460", "1"),
              ("LOC_Os09g24820", "2")):
        assert b[k]["decision"] == "recommend_replace_pending_user_approval"
        assert b[k]["n_passing_all_checks"] != "0"
    ver = list(csv.DictReader(open(
        mr / "alternatives_exact_verification.tsv", encoding="utf-8"),
        delimiter="\t"))
    assert len(ver) >= 20
    for r in ver:
        assert r["passes_all_checks"] in ("yes", "no")
        if r["passes_all_checks"] == "yes":
            assert float(r["off_max_cfd_exact"]) <= 0.6
            assert r["bulge_gate"] == "pass"
            assert int(r["cut_spacing_to_partner_bp"]) >= 50
            assert abs(float(r["coverage"]) - 1.0) < 1e-9
    prop = list(csv.DictReader(open(
        mr / "conditional_window_replacement_proposal.tsv", encoding="utf-8"),
        delimiter="\t"))
    assert len(prop) == 2
    for r in prop:
        assert r["passes_all_checks"] == "yes"
        assert r["proposed_bulge_gate"] == "pass"
        assert float(r["proposed_off_max_cfd_exact"]) <= 0.6
        assert int(r["proposed_spacing_bp"]) >= 50
        assert abs(float(r["proposed_coverage"]) - 1.0) < 1e-9
        assert "GGTCTC" not in r["proposed_protospacer"]
        assert "GAGACC" not in r["proposed_protospacer"]
    para = list(csv.DictReader(open(
        mr / "LOC_Os11g02480_paralog_cocut_assessment.tsv", encoding="utf-8"),
        delimiter="\t"))[0]
    assert para["paralog_locus"] == "LOC_Os12g02420"
    assert para["is_cocut_partner"] == "no"
    assert abs(float(para["paralog_identity"]) - 0.969) < 1e-6
    assert float(para["exact_top_hit_cfd"]) <= 0.6
    assert para["bulge_top_prob"] == "0.9999"
    assert dmap["LOC_Os11g02480_g1_g2_AACAG"]["recommended_decision"] == \
        "keep_review_required_do_not_accept_AACAG"
    assert dmap["LOC_Os02g45054"]["recommended_decision"] == "keep_no_valid_design"
    # formal vfinal3 outputs were not auto-changed by the manual review package
    genes = list(csv.DictReader(open(
        pa / "vfinal3_gene_status.tsv", encoding="utf-8"), delimiter="\t"))
    assert sum(1 for r in genes if r["phaseB_included"] == "yes") == 41
    formal = list(csv.DictReader(open(
        pa / "formal_guides" / "guides_selected.tsv", encoding="utf-8"),
        delimiter="\t"))
    assert len(formal) == 82
    assert any(r["candidate"] == "LOC_Os09g25070" and r["guide_no"] == "2"
               and r["protospacer"] == "AGGCGGAGACCGTGAAGGAT" for r in formal)


def test_vfinal3_vector_compat_and_bsai_blocker():
    pa = ROOT / "results" / "09_crispr" / "phaseA_vfinal3"
    vc = pa / "vector_protocol_compatibility_checks.tsv"
    if not vc.exists():
        pytest.skip("vector compatibility checks not generated")
    checks = {r["check_id"]: r for r in csv.DictReader(open(
        vc, encoding="utf-8"), delimiter="\t")}
    assert checks["VEC-01"]["status"] == "FAIL"
    assert "LOC_Os09g25070 g2" in checks["VEC-01"]["detail"]
    for cid in ("VEC-02", "VEC-03", "VEC-04", "VEC-05", "VEC-06", "VEC-07"):
        assert checks[cid]["status"] == "PASS"
    audit = {r["scope"]: r for r in csv.DictReader(open(
        pa / "construct_compat_audit.tsv", encoding="utf-8"), delimiter="\t")}
    assert audit["vfinal3_formal_82"]["n_with_internal_bsai"] == "1"
    assert "LOC_Os09g25070 g2" in audit["vfinal3_formal_82"]["hits"]
    assert audit["vfinal2_selected_94"]["n_with_internal_bsai"] == "0"
    prop = list(csv.DictReader(open(
        pa / "LOC_Os09g25070_g2_replacement_proposal.tsv", encoding="utf-8"),
        delimiter="\t"))
    assert len(prop) >= 5
    rec = [r for r in prop if r["recommended"] == "yes"]
    assert len(rec) == 1
    r0 = rec[0]
    assert r0["passes_all_checks"] == "yes"
    assert r0["candidate_bsai_free"] == "yes"
    assert float(r0["candidate_off_max_cfd_exact"]) <= 0.6
    assert r0["candidate_bulge_gate"] == "pass"
    assert int(r0["candidate_spacing_to_partner_bp"]) >= 50
    assert abs(float(r0["candidate_coverage"]) - 1.0) < 1e-9
    mr = pa / "manual_review"
    dec = {r["item_id"]: r for r in csv.DictReader(open(
        mr / "manual_review_decisions.tsv", encoding="utf-8"), delimiter="\t")}
    assert dec["construct_BsaI_LOC_Os09g25070_g2"]["decision_status"] == \
        "blocking_issue_pending_user_approval"
    prev = mr / "proposed_phaseB_preview" / "build_plan.tsv"
    assert prev.exists()
    assert len(list(csv.DictReader(open(prev, encoding="utf-8"),
                                   delimiter="\t"))) == 82


# =====================================================================
# vfinal3_revision1: internal BsaI hard filter (P0) + pinned replacements
# =====================================================================
APPROVED_REPLACEMENTS = {
    ("LOC_Os09g25070", "2"): "CCATTGGTACCCATCCTTCA",
    ("LOC_Os01g53040", "2"): "TCAAAGGCTCACCCTTTCCA",
    ("LOC_Os03g08460", "1"): "TGAGCCTCGCGCCCTTGCCG",
    ("LOC_Os09g24820", "2"): "TGGTGCCGCGACATCGGCGT",
    ("LOC_Os07g40570", "2"): "CTGGATAGACCTACTGATGA",
    ("LOC_Os08g43090", "2"): "TGTCAACTGTGCTGAGAGTG",
}
R1_BASE = ROOT / "results" / "09_crispr"
R1_OPT = R1_BASE / "opt" / "vfinal3_revision1"
R1_PA = R1_BASE / "phaseA_vfinal3_revision1"
R1_PB = R1_BASE / "phaseB_vfinal3_revision1"
R1_AUDIT = R1_BASE / "phaseB_vfinal3_revision1_audit"
R1_REVIEW = R1_BASE / "phaseB_vfinal3_revision1_review"


# ------------------------------------------------- BsaI filter unit tests
def test_bsai_site_detection_both_directions():
    assert BSAI_REV == revcomp(BSAI_FWD)
    sites = find_sites("AGGTCTCGGCGGCGGCGGC")
    assert [(p, d) for p, d, _m in sites] == [(1, "fwd")]
    sites = find_sites("TTGAGACCGGCGGCGGCGGC")
    assert [(p, d) for p, d, _m in sites] == [(2, "rev")]
    # overlapping duplicates are all reported
    assert [p for p, _d, _m in find_sites("GGTCTCGGTCTCGGCGGCGG")] == [0, 6]


def test_bsai_spacer_rules_19_20nt():
    # U6 promoters want G at +1: rule ok -> 19-nt expressed spacer ps[1:]
    assert spacer_of("OsU6a", "GAAAGGTTTCCCTCGACGGA") == "AAAGGTTTCCCTCGACGGA"
    assert len(spacer_of("OsU6a", "GAAAGGTTTCCCTCGACGGA")) == 19
    # mismatch -> full 20-nt protospacer is the expressed spacer
    assert spacer_of("OsU6a", "CAAAGGTTTCCCTCGACGGA") == "CAAAGGTTTCCCTCGACGGA"
    assert len(spacer_of("OsU6a", "CAAAGGTTTCCCTCGACGGA")) == 20
    # U3 wants A
    assert spacer_of("OsU3", "AAAAGGTTTCCCTCGACGGA") == "AAAGGTTTCCCTCGACGGA"
    assert spacer_of("OsU3", "GAAAGGTTTCCCTCGACGGA") == "GAAAGGTTTCCCTCGACGGA"


def test_bsai_site_in_19nt_expressed_spacer_detected():
    # rule-ok under U6 (starts G); the 19-nt expressed spacer carries GGTCTC
    ps = "GGGTCTCGGCGGCGGCGGC"
    res = check_candidate(ps)
    assert res["excluded"] is True
    assert res["hit"] == "fwd"
    assert res["ps_n_sites"] == 1
    assert "spacer19" in res["regions_hit"]


def test_bsai_protospacer_vs_expressed_spacer_inconsistency():
    # rule-ok: the promoter supplies ps[0] (G); the 19-nt expressed spacer
    # alone is site-free but the transcript/construct still carries the site
    ps = "GGTCTCGGCGGCGGCGGCG"
    res = check_candidate(ps)
    assert res["excluded"] is True
    # the 19-nt expressed spacer alone carries only the 5-nt motif GTCTC
    # (the 6th base is promoter-supplied), but the full protospacer still
    # contains the site -> excluded; junction/cassette regions built from
    # the 20-nt spacer variant (OsU3 mismatch rule) and the OsU6c promoter
    # junction carry the site as well
    assert res["ps_n_sites"] == 1
    assert "junction_OsU6c" in res["regions_hit"]
    assert "cassette_OsU3" in res["regions_hit"]
    assert "junction_OsU3" in res["regions_hit"]


def test_bsai_reverse_complement_site_detected():
    ps = "TTGAGACCTTCCGGCGGCGG"
    res = check_candidate(ps)
    assert res["excluded"] is True
    assert res["hit"] == "rev"
    assert res["ps_rev_n"] == 1 and res["ps_fwd_n"] == 0


def test_bsai_clean_candidate_and_approved_replacements():
    for _k, ps in APPROVED_REPLACEMENTS.items():
        res = check_candidate(ps)
        assert res["excluded"] is False, (_k, ps, res["desc"])
        assert res["hit"] == "none"
        assert res["ps_n_sites"] == 0
    # cassette regions are always evaluated for a clean candidate
    res = check_candidate("CCATTGGTACCCATCCTTCA")
    assert res["regions_hit"] == ""
    assert "cassette_OsU6a" not in res["regions_hit"]


def test_bsai_multiple_sites_and_mixed_directions():
    res = check_candidate("GGTCTCGGTCTCGGCGGCGG")
    assert res["hit"] == "multi" and res["ps_n_sites"] == 2
    res = check_candidate("GGTCTCGGCGGCGAGACCGG")
    assert res["hit"] == "multi"
    assert res["ps_fwd_n"] == 1 and res["ps_rev_n"] == 1


def test_bsai_vector_constants_site_free():
    from constants import SGRNA_TERMINATOR
    assert find_sites(SGRNA_SCAFFOLD_76 + SGRNA_TERMINATOR) == []
    from constants import METHOD2_PREFIX17
    for prom, pre in METHOD2_PREFIX17.items():
        assert find_sites(pre) == [], prom


def test_bsai_cassette_string_check_normal_candidate():
    # a clean candidate: full cassette (spacer + scaffold + terminator) has
    # no site in any region
    ps = "CCATTGGTACCCATCCTTCA"
    for name, seq in [("protospacer20", ps)]:
        assert find_sites(seq) == []
    res = check_candidate(ps)
    assert res["excluded"] is False
    assert res["n_regions_hit"] == 0


# ------------------------------------------ revision1 artifact integration
def _read_tsv(p):
    with open(p, encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _require(p):
    if not p.exists():
        pytest.skip(f"local result artifact absent on data-free main: {p}")


def test_vfinal3_revision1_bsai_phaseA_outputs():
    import gzip
    all_path = R1_OPT / "guides_all_scored.tsv.gz"
    _require(all_path)
    with gzip.open(all_path, "rt", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    sel = [r for r in rows if r.get("selected") == "yes"]
    # no selected candidate may carry an internal BsaI site
    for r in sel:
        assert r.get("bsai_n_sites") == "0", (r["locus"], r["protospacer"])
        assert r.get("bsai_hit") == "none"
    # every BsaI-flagged candidate stays out of the selection
    bad = [r for r in rows
           if int(r.get("bsai_n_sites") or 0) > 0 and r.get("selected") == "yes"]
    assert not bad
    # eliminated rows carry a traceable reason
    for r in rows:
        if int(r.get("bsai_n_sites") or 0) > 0:
            assert r.get("bsai_desc"), (r["locus"], r["protospacer"])
            assert r.get("bsai_hit") in ("fwd", "rev", "multi", "other_region")
    audit_p = R1_PA / "vfinal3_revision1_bsaI_filter_audit.tsv"
    _require(audit_p)
    audit = _read_tsv(audit_p)
    assert audit, "BsaI filter audit must not be empty"


def test_vfinal3_revision1_pin_validation_and_formal():
    pin_p = R1_OPT / "pin_validation.tsv"
    _require(pin_p)
    pins = _read_tsv(pin_p)
    by_slot = {(r["locus"], r["slot_guide_no"]): r for r in pins}
    assert set(by_slot) == set(APPROVED_REPLACEMENTS)
    for k, ps in APPROVED_REPLACEMENTS.items():
        r = by_slot[k]
        assert r["pin_status"] == "ok", (k, r["failure_reason"])
        assert r["resolved_protospacer"] == ps
        assert r["bulge_gate"] == "pass"
        assert float(r["off_max_cfd_exact"]) <= 0.6
        assert r["bsai_n_sites"] == "0"
        # in_domain here is the Phase A +/-30bp enumeration flag, not the
        # strict-domain verdict; strict-domain status is asserted in
        # test_vfinal3_revision1_status_machine from the slot ledger
        assert r["in_domain"] in ("yes", "no")
    formal_p = R1_PA / "vfinal3_revision1_guides_formal.tsv"
    _require(formal_p)
    formal = _read_tsv(formal_p)
    fkeys = {(r["candidate"], r["guide_no"]): r["protospacer"]
             for r in formal}
    for k, ps in APPROVED_REPLACEMENTS.items():
        assert fkeys.get(k) == ps, k


def test_vfinal3_revision1_status_machine():
    slot_p = R1_PA / "vfinal3_revision1_slot_status.tsv"
    gene_p = R1_PA / "vfinal3_revision1_gene_status.tsv"
    _require(slot_p)
    _require(gene_p)
    slots = _read_tsv(slot_p)
    genes = _read_tsv(gene_p)
    assert len(genes) == 47
    by_slot = {(r["locus"], r["guide_no"]): r for r in slots}
    assert len(by_slot) == 94
    # manual holds inherited unchanged
    assert by_slot[("LOC_Os03g20310", "2")]["slot_status"] == "review_required"
    assert by_slot[("LOC_Os11g02480", "1")]["slot_status"] == "review_required"
    assert by_slot[("LOC_Os11g02480", "2")]["slot_status"] == "review_required"
    assert by_slot[("LOC_Os02g45054", "1")]["slot_status"] == "no_valid_design"
    assert by_slot[("LOC_Os02g45054", "2")]["slot_status"] == "no_valid_design"
    # 3 previously boundary-review slots become approved via pinned in-domain guides
    for k in (("LOC_Os01g53040", "2"), ("LOC_Os03g08460", "1"),
              ("LOC_Os09g24820", "2")):
        assert by_slot[k]["slot_status"] == "approved", (k, by_slot[k]["status_reason"])
        assert by_slot[k]["domain_edge_status"] == "strict_inside"
    # 07g40570 g2: user-approved replacement recomputed as strict inside the
    # first WRKY domain of OsWRKY88 (selected_domain_ranges merges both
    # PF03106 ranges; aa170, dist_aa=0) -> approved, like the other pins
    for k in (("LOC_Os07g40570", "2"), ("LOC_Os08g43090", "2"),
              ("LOC_Os09g25070", "2")):
        assert by_slot[k]["slot_status"] == "approved", \
            (k, by_slot[k]["status_reason"])
        assert by_slot[k]["domain_edge_status"] == "strict_inside"
        assert by_slot[k]["pinned_replacement"] == "yes"
    # approved replacements verified
    for k, ps in APPROVED_REPLACEMENTS.items():
        assert by_slot[k]["protospacer"] == ps
    # no review_required/no_valid_design guide in the formal set
    formal = _read_tsv(R1_PA / "vfinal3_revision1_guides_formal.tsv")
    st = {(r["locus"], r["guide_no"]): r["slot_status"] for r in slots}
    for r in formal:
        assert st[(r["candidate"], r["guide_no"])] in ("approved", "conditional")
    # gene-level: all 47 rows; formal genes = both slots approved/conditional
    n_formal = sum(1 for g in genes if g["phaseB_included"] == "yes")
    assert n_formal == len({r["candidate"] for r in formal})
    # recipient validation stays pending everywhere
    for r in slots + genes:
        assert r["recipient_validation_status"] == "recipient_validation_pending"


def test_vfinal3_revision1_phaseB_correspondence():
    plan_p = R1_PB / "build_plan.tsv"
    _require(plan_p)
    plan = _read_tsv(plan_p)
    amp = _read_tsv(R1_PB / "amplicon_primers.tsv")
    order = _read_tsv(R1_PB / "primers_order.tsv")
    formal = _read_tsv(R1_PA / "vfinal3_revision1_guides_formal.tsv")
    fkeys = {(r["candidate"], r["guide_no"]): r["protospacer"] for r in formal}
    pkeys = {(r["candidate"], r["cassette_no"]): r["protospacer"] for r in plan}
    assert fkeys == pkeys
    assert len(fkeys) == len(formal)
    akeys = {(r["candidate"], r["guide_no"]) for r in amp}
    assert akeys == set(fkeys)
    # formal guides must be BsaI-free in every final cassette (audit side)
    assert not [r for r in plan
                if "GGTCTC" in r["protospacer"] or "GAGACC" in r["protospacer"]]
    # old BsaI-carrying guide must be gone from every Phase B design file
    old_bad = "AGGCGGAGACCGTGAAGGAT"
    for f in ("build_plan.tsv", "primers_order.tsv", "amplicon_primers.tsv"):
        assert old_bad not in (R1_PB / f).read_text(encoding="utf-8"), f


def test_vfinal3_revision1_reconciliation():
    rec_p = R1_PA / "vfinal3_revision1_formal_inclusion_reconciliation.tsv"
    chk_p = R1_PA / "vfinal3_revision1_inclusion_reconciliation_checks.tsv"
    _require(rec_p)
    _require(chk_p)
    rows = _read_tsv(rec_p)
    checks = _read_tsv(chk_p)
    assert len(rows) == 47
    assert len({r["gene_id"] for r in rows}) == 47
    for r in rows:
        assert r["g1_status"] and r["g2_status"] and r["gene_status"]
        if r["formal_included"] == "no":
            assert r["exclusion_reason"]
    assert all(c["status"] == "PASS" for c in checks), \
        [c for c in checks if c["status"] != "PASS"]


def test_vfinal3_revision1_vector_compat():
    vc_p = R1_PA / "vector_protocol_compatibility_checks.tsv"
    _require(vc_p)
    checks = {r["check_id"]: r for r in _read_tsv(vc_p)}
    assert checks["VEC-01"]["status"] == "PASS"
    for cid in ("VEC-02", "VEC-03", "VEC-04", "VEC-05", "VEC-07"):
        assert checks[cid]["status"] == "PASS", cid
    # protocol-level confirmations stay pending, never claimed verified
    review_txt = (R1_PA / "vector_protocol_compatibility_review.txt").read_text(
        encoding="utf-8")
    assert "protocol_confirmation_pending" in review_txt


def test_vfinal3_revision1_no_unexpected_changes():
    ch_p = R1_PA / "vfinal3_revision1_vs_vfinal3_changes.tsv"
    _require(ch_p)
    rows = _read_tsv(ch_p)
    changed = [r for r in rows if r.get("changed") == "yes"]
    allowed = {k for k in APPROVED_REPLACEMENTS}
    unexpected = [r for r in changed
                  if (r["locus"], r["guide_no"]) not in allowed]
    assert not unexpected, [(r["locus"], r["guide_no"]) for r in unexpected]
    for r in changed:
        assert r["new_protospacer"] == APPROVED_REPLACEMENTS[
            (r["locus"], r["guide_no"])]
        assert r["change_reason"].startswith("approved_replacement")


def test_vfinal3_revision1_frozen_history_unchanged():
    import hashlib
    import json
    bl_p = R1_PA / "frozen_baseline_md5.json"
    _require(bl_p)
    bl = json.loads(bl_p.read_text(encoding="utf-8"))
    assert bl["n_files"] == len(bl["files"]) and bl["n_files"] >= 140
    bad = []
    for rel, md5 in bl["files"].items():
        p = ROOT / rel
        if not p.exists() or hashlib.md5(p.read_bytes()).hexdigest() != md5:
            bad.append(rel)
    assert not bad, f"frozen history changed: {bad[:10]}"


def test_vfinal3_revision1_provenance_manifest():
    import hashlib
    man_p = R1_PA / "file_manifest.tsv"
    _require(man_p)
    rows = _read_tsv(man_p)
    assert len(rows) > 20
    for r in rows:
        p = ROOT / r["file"]
        assert p.exists(), r["file"]
        assert hashlib.md5(p.read_bytes()).hexdigest() == r["md5"], r["file"]
    assert (R1_PA / "version_info.txt").exists()
    # manifest must not include itself
    assert not any(r["file"].endswith("file_manifest.tsv") for r in rows)


def test_vfinal3_revision1_recipient_pending_labels():
    for p in (R1_PA / "vfinal3_revision1_slot_status.tsv",
              R1_PA / "vfinal3_revision1_gene_status.tsv",
              R1_REVIEW / "recipient_validation_targets.tsv"):
        _require(p)
        for r in _read_tsv(p):
            assert r.get("recipient_validation_status", "") == \
                "recipient_validation_pending", p
    # the pending label must never be rewritten into a pass
    for p in (R1_PA / "vfinal3_revision1_slot_status.tsv",
              R1_PA / "vfinal3_revision1_gene_status.tsv"):
        txt = p.read_text(encoding="utf-8")
        assert "recipient_validation_pass" not in txt
        assert "recipient_validation_verified" not in txt


def test_vfinal3_revision1_phaseB_audit_all_pass():
    sum_p = R1_AUDIT / "audit_summary.tsv"
    _require(sum_p)
    rows = _read_tsv(sum_p)
    failed = [r for r in rows if r["status"] == "FAIL"]
    assert not failed, [(r["check_id"], r["description"]) for r in failed]
    bsa = [r for r in rows if r["check_id"] == "PB-BSAI1"]
    assert bsa and bsa[0]["status"] == "PASS"
