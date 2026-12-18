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
import gzip
import sys
from itertools import permutations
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
        assert len(set(genes)) == 2
        assert sorted(genes.count(g) for g in set(genes)) == [2, 2]
        for gene in set(genes):
            assert {r["gene_guide_no"] for r in rows if r["candidate"] == gene} == {"1", "2"}
        assert [r["promoter"] for r in rows] == [
            "OsU3", "OsU6a", "OsU6b", "OsU6c"]  # 使用说明 4.4：4 靶点排列
        assert [r["gg_pair"] for r in rows] == ["B-R/2", "2/3", "3/4", "4/B-L"]
        for row in rows:
            fwd, rev = method2_primers(row["promoter"], row["protospacer"])
            assert row["primer_fwd"] == fwd and row["primer_rev"] == rev
            exp = "ok" if row["protospacer"][0] == PROMOTER_START_BASE[row["promoter"]] else "mismatch"
            assert row["start_base_rule"] == exp


def test_coknock_layout_enumerates_24_with_deterministic_tiebreak():
    from design_coknock import optimize_cassette_layout

    cassettes = [
        {"candidate": "G1", "guide_no": "1", "protospacer": "C" + "A" * 19},
        {"candidate": "G2", "guide_no": "1", "protospacer": "C" * 20},
        {"candidate": "G2", "guide_no": "2", "protospacer": "C" + "G" * 19},
        {"candidate": "G1", "guide_no": "2", "protospacer": "C" + "T" * 19},
    ]
    ordered, records, gg, rows, best = optimize_cassette_layout(cassettes, "TEST")
    expected_orders = {";".join(str(i + 1) for i in p) for p in permutations(range(4))}
    assert len(rows) == 24
    assert {r["source_index_order"] for r in rows} == expected_orders
    assert {r["candidate_no"] for r in rows} == set(range(1, 25))
    assert [r["layout_rank"] for r in rows] == list(range(1, 25))
    assert sum(r["selected"] == "yes" for r in rows) == 1

    # Two adjacent-block layouts tie on all biological/displacement objectives.
    # The lexicographically smaller source-index order must always win.
    assert best["source_index_order"] == "1;4;2;3"
    tied = next(r for r in rows if r["source_index_order"] == "1;4;3;2")
    for key in ("n_start_base_mismatches", "gene_blocks_adjacent", "total_displacement"):
        assert best[key] == tied[key]
    assert best["n_start_base_mismatches"] == 4
    assert best["gene_blocks_adjacent"] == "yes"
    assert best["total_displacement"] == 4
    assert optimize_cassette_layout(cassettes, "TEST")[3] == rows

    source = [int(i) - 1 for i in best["source_index_order"].split(";")]
    assert ordered == [cassettes[i] for i in source]
    assert {(r["candidate"], r["guide_no"], r["protospacer"]) for r in ordered} == {
        (r["candidate"], r["guide_no"], r["protospacer"]) for r in cassettes}
    assert [r["promoter"] for r in records] == ["OsU3", "OsU6a", "OsU6b", "OsU6c"]
    assert [(a, b) for a, b, _ in gg] == [("B-R", "2"), ("2", "3"),
                                          ("3", "4"), ("4", "B-L")]
    for rec, meta in zip(records, ordered):
        fwd, rev = method2_primers(rec["promoter"], meta["protospacer"])
        assert rec["primer_fwd"] == fwd and rec["primer_rev"] == rev


def test_coknock_layout_candidates_match_final_plan():
    from design_coknock import LAYOUT_ALGORITHM

    out = ROOT / "results" / "09_crispr" / "coknock_4cassette"
    path = out / "layout_candidates.tsv"
    if not path.exists():
        pytest.skip("optimized co-knockout layout results absent on this branch")
    layouts = list(csv.DictReader(open(path, encoding="utf-8"), delimiter="\t"))
    plan = list(csv.DictReader(open(out / "vector_plan.tsv", encoding="utf-8"),
                               delimiter="\t"))
    summaries = {r["vector_id"]: r for r in csv.DictReader(
        open(out / "vector_summary.tsv", encoding="utf-8"), delimiter="\t")}
    assert len(layouts) == 48
    expected_matches = {"COK01": 1, "COK02": 2}
    for vid in ("COK01", "COK02"):
        rows = [r for r in layouts if r["vector_id"] == vid]
        assert len(rows) == 24
        assert len({r["source_index_order"] for r in rows}) == 24

        def objective(r):
            source = tuple(int(i) for i in r["source_index_order"].split(";"))
            return (int(r["n_start_base_mismatches"]),
                    int(r["gene_blocks_adjacent"] == "no"),
                    int(r["total_displacement"]), source)

        assert rows == sorted(rows, key=objective)
        selected = [r for r in rows if r["selected"] == "yes"]
        assert len(selected) == 1
        best = selected[0]
        assert objective(best) == min(objective(r) for r in rows)
        assert int(best["n_start_base_matches"]) == expected_matches[vid]

        final = sorted((r for r in plan if r["vector_id"] == vid),
                       key=lambda r: int(r["cassette_no"]))
        final_order = ";".join(
            f"{r['candidate'].replace('LOC_Os', 'Os')}-g{r['gene_guide_no']}" for r in final)
        assert best["cassette_order"] == final_order
        assert best["start_base_rules"] == ";".join(r["start_base_rule"] for r in final)
        summary = summaries[vid]
        assert summary["layout_algorithm"] == LAYOUT_ALGORITHM
        assert int(summary["n_layout_candidates"]) == 24
        assert int(summary["n_start_base_matches"]) == expected_matches[vid]
        assert int(summary["n_start_base_mismatches"]) == 4 - expected_matches[vid]
        assert [r["promoter"] for r in final] == ["OsU3", "OsU6a", "OsU6b", "OsU6c"]


def test_coknock_build_protocol_matches_plan():
    """构建手册须按 pYLCRISPR/Cas9-MH/B 使用说明给出可操作步骤。"""
    from constants import CASSETTE_AMPLICON_BP, PRIMER_PGS, PRIMER_PPS

    out = ROOT / "results" / "09_crispr" / "coknock_4cassette"
    path = out / "vector_build_protocol.md"
    if not path.exists():
        pytest.skip("co-knockout protocol absent on this branch")
    text = path.read_text(encoding="utf-8")
    for vid in ("COK01", "COK02"):
        assert f"# {vid}（" in text
    for key in ("OsU3—OsU6a—OsU6b—OsU6c", "边切边连", "BsaI", "35 U",
                "DH10B", "AscI", "U6c", "PAGE"):
        assert key in text
    assert PRIMER_PPS["B-R"] in text and PRIMER_PGS["B-L"] in text
    assert "564/534" in text and "629/599" in text and "515/485" in text
    before, after = CASSETTE_AMPLICON_BP["OsU6c"]
    assert f"{before}/{after}" in text
    plan = list(csv.DictReader(open(out / "vector_plan.tsv", encoding="utf-8"),
                               delimiter="\t"))
    for row in plan:
        assert row["primer_fwd"] in text and row["primer_rev"] in text


def test_coknock_joint_selection_uses_residual_not_total_cfd():
    """Intended partner co-cut (total CFD=1) is not residual off-target risk."""
    from optimize_coknock import choose_vector_guides

    def guide(gene, ps, cut, rs2, residual):
        return {"candidate": gene, "locus": gene, "protospacer": ps,
                "pam": "NGG", "cut_site": cut, "rs2": rs2,
                "place_rank": 0, "off_max_cfd": 1.0,
                "off_max_cfd_nocut": residual,
                "off_sum_cfd_nocut": residual}

    g1, g2 = "LOC_Os12g02440", "LOC_Os11g02520"
    by_gene = {
        g1: [guide(g1, "A" * 20, 100, 0.80, 0.20),
             guide(g1, "C" * 20, 300, 0.70, 0.20),
             guide(g1, "G" * 20, 500, 0.99, 0.90)],
        g2: [guide(g2, "T" * 20, 1000, 0.75, 0.10),
             guide(g2, "AC" * 10, 1200, 0.65, 0.10),
             guide(g2, "GT" * 10, 1400, 0.99, 0.80)],
    }
    selected = choose_vector_guides(by_gene, [g1, g2])
    assert len(selected) == 4
    assert {r["protospacer"] for r in selected} == {"A" * 20, "C" * 20, "T" * 20, "AC" * 10}
    assert max(r["off_max_cfd_nocut"] for r in selected) <= 0.6
    assert all(r["off_max_cfd"] == 1.0 for r in selected)
    assert {r["guide_no"] for r in selected} == {1, 2}


def test_coknock_exact_filter_only_excludes_precise_on_target():
    """A nearby 0-mm duplicate is residual risk, not the intended on-target."""
    from optimize_coknock import evaluate_exact

    class EmptyGeneIndex:
        def host(self, chrom, pos):
            return ""

    target = {"locus": "G", "chrom": "Chr1", "guide_start": "100",
              "guide_end": "119", "strand": "+", "protospacer": "A" * 20,
              "pam": "AGG", "rs2": "0.5", "gc_pct": "0",
              "off_max_cfd_screen": "1"}
    self_hit = {"chrom": "Chr1", "guide_start": 100, "guide_end": 119,
                "strand": "+", "mismatches": 0, "off_protospacer": "A" * 20,
                "cfd": 1.0}
    nearby = dict(self_hit, guide_start=101, guide_end=120)
    evaluated = evaluate_exact(target, [self_hit, nearby], set(), EmptyGeneIndex(), {})
    assert evaluated["off_n_le4mm"] == 1
    assert evaluated["off_max_cfd_nocut"] == 1.0


def test_coknock_partner_map_is_symmetric():
    from optimize_coknock import co_cut_partners
    genes = ["G1", "G2"]
    partners = co_cut_partners(genes, {"G1": [("G2", "close_paralog", 0.96)]})
    assert partners["G1"] == {"G2"}
    assert partners["G2"] == {"G1"}


def test_coknock_amplicon_lookup_checks_guide_coordinates():
    from design_coknock import _guide_amplicons
    meta = {"candidate": "G", "guide_no": "1", "chrom": "Chr1",
            "guide_start": "100", "guide_end": "119", "strand": "+"}
    good = dict(meta, pair_no="1")
    key = ("G", "1")
    assert _guide_amplicons(meta, {key: [good]}) == [good]
    with pytest.raises(SystemExit):
        _guide_amplicons(dict(meta, guide_start="101"), {key: [good]})


def test_coknock_optimized_selection_and_primers_consistent():
    """Optimized guides pass residual cap and have newly built T0 primers."""
    out = ROOT / "results" / "09_crispr" / "coknock_4cassette"
    opt = out / "optimization"
    if not (opt / "guides_optimized.tsv").exists():
        pytest.skip("optimized co-knockout results absent on this branch")
    guides = list(csv.DictReader(open(opt / "guides_optimized.tsv", encoding="utf-8"),
                                 delimiter="\t"))
    assert len(guides) == 8
    for row in guides:
        assert float(row["off_max_cfd_nocut"]) <= 0.6
        assert float(row["coverage"]) == 1.0
    per_gene = {}
    for row in guides:
        per_gene.setdefault(row["candidate"], []).append(row)
    assert len(per_gene) == 4
    for rows in per_gene.values():
        assert len(rows) == 2
        assert {int(r["guide_no"]) for r in rows} == {1, 2}
        assert abs(int(rows[0]["cut_site"]) - int(rows[1]["cut_site"])) >= 50

    with gzip.open(opt / "off_targets_optimized.tsv.gz", "rt", encoding="utf-8") as fh:
        off_rows = list(csv.DictReader(fh, delimiter="\t"))
    assert len(off_rows) == sum(int(r["off_n_le4mm"]) for r in guides)
    for row in off_rows:
        if float(row["cfd"]) > 0.6:
            assert row["cocut"] == "yes"

    summaries = list(csv.DictReader(open(opt / "optimization_summary.tsv", encoding="utf-8"),
                                    delimiter="\t"))
    indexed = {(r["vector_id"], r["design"]): r for r in summaries}
    improvements = []
    for vid in ("COK01", "COK02"):
        base, optimized = indexed[(vid, "baseline")], indexed[(vid, "optimized")]
        assert int(optimized["n_guides"]) == 4
        assert int(optimized["n_domain_guides"]) >= int(base["n_domain_guides"])
        if optimized["n_domain_guides"] == base["n_domain_guides"]:
            assert float(optimized["min_rs2"]) >= float(base["min_rs2"])
        assert float(optimized["max_residual_cfd"]) <= 0.6
        improvements.append(float(optimized["min_rs2"]) - float(base["min_rs2"]))
    assert max(improvements) > 0

    amplicons = list(csv.DictReader(open(opt / "amplicon_primers.tsv", encoding="utf-8"),
                                    delimiter="\t"))
    amp_keys = {(r["candidate"], r["guide_no"], r["guide_start"], r["guide_end"])
                for r in amplicons}
    for row in guides:
        assert (row["candidate"], row["guide_no"], row["guide_start"], row["guide_end"]) in amp_keys

    guide_by_id = {(r["candidate"], r["guide_no"]): r for r in guides}
    plan = list(csv.DictReader(open(out / "vector_plan.tsv", encoding="utf-8"),
                               delimiter="\t"))
    assert len(plan) == 8
    for row in plan:
        source = guide_by_id[(row["candidate"], row["gene_guide_no"])]
        for key in ("protospacer", "pam", "chrom", "guide_start", "guide_end",
                    "strand", "cut_site", "rs2", "off_max_cfd",
                    "off_max_cfd_nocut", "off_sum_cfd_nocut"):
            assert row[key] == source[key]
    final_summaries = {r["vector_id"]: r for r in csv.DictReader(
        open(out / "vector_summary.tsv", encoding="utf-8"), delimiter="\t")}
    for vid in ("COK01", "COK02"):
        rows = [r for r in plan if r["vector_id"] == vid]
        summary = final_summaries[vid]
        assert abs(float(summary["sum_off_cfd_nocut"])
                   - sum(float(r["off_sum_cfd_nocut"]) for r in rows)) < 1e-4
        assert abs(float(summary["min_rs2"])
                   - min(float(r["rs2"]) for r in rows)) < 1e-6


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


# --------------------------------------------------------------- 09 runner
def test_crispr_runner_stage_order_and_scripts():
    """09 阶段的依赖顺序固定，且每个阶段脚本都存在。"""
    from runner import STAGES, select_stages

    assert [s[0] for s in STAGES] == [
        "phase_a", "phase_b", "high_assoc", "other_family",
        "coknock_optimize", "coknock_design", "audit",
    ]
    for _name, script, _label in STAGES:
        assert (ROOT / "modules" / "crispr" / script).is_file(), script

    assert select_stages() == STAGES
    started = select_stages(from_stage="coknock_optimize")
    assert [s[0] for s in started] == ["coknock_optimize", "coknock_design", "audit"]
    assert [s[0] for s in select_stages(only_stage="audit")] == ["audit"]
    with pytest.raises(ValueError):
        select_stages(only_stage="nope")


def test_crispr_runner_reports_existing_inputs():
    from runner import check_inputs

    missing = check_inputs()
    assert isinstance(missing, list)
    assert missing == []


def test_cocut_partner_counts_skip_zero_hits():
    """计数为 0 的对称伙伴不是共切证据，不应写入 cocut_partners。"""
    from design_targets import partner_cocut_counts

    selected = [{"cocut_by_host": {"A": 2}}, {"cocut_by_host": {"A": 1, "B": 0}}]
    assert partner_cocut_counts(selected, {"A", "B"}) == [("A", 3)]
    assert partner_cocut_counts([{"cocut_by_host": {}}], {"A", "B"}) == []


def test_candidate_summary_has_no_zero_count_cocut_partners():
    out = ROOT / "results" / "09_crispr" / "candidate_summary.tsv"
    if not out.exists():
        pytest.skip("Phase A results absent on this branch")
    for row in csv.DictReader(open(out, encoding="utf-8"), delimiter="\t"):
        for part in filter(None, row["cocut_partners"].split(";")):
            assert not part.endswith(":0"), part


def test_run_pipeline_crispr_module_is_explicit():
    """模块 7 接入主入口，但默认流程不自动跑（依赖 07/08 独立脚本产物）。"""
    if str(ROOT) not in sys.path:
        sys.path.insert(0, str(ROOT))
    from run_pipeline import MODULES, _parse_modules

    assert MODULES[7][1] == "modules.crispr.runner"
    assert 7 not in _parse_modules(None, None)
    assert _parse_modules("7", None) == [7]
    assert _parse_modules(None, 7) == [7]
