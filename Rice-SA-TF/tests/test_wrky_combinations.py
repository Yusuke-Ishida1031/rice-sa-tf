"""Independent checks for the second WRKY design iteration."""
import sys
from collections import Counter
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "modules" / "crispr"))

from compare_wrky_combinations import order_guides, slot_failures  # noqa: E402
from constants import PROMOTER_CYCLE, golden_gate_pairings  # noqa: E402
from design_coknock import PAIRS  # noqa: E402
from iterate_wrky_coknock import read_rows  # noqa: E402
from primer_design import method2_primers  # noqa: E402
from reference import load_genome, revcomp  # noqa: E402


def example(spacer, **kw):
    return dict(candidate="fixture", chrom="chr", guide_start="1", strand="+",
                protospacer=spacer, place_rank="1", coverage="1", in_domain="yes",
                rs2=0.460252, exact_max_cfd=0.5, residual_cfd=0.1404) | kw


def test_slot_checks_residual_even_if_exact_cfd_improves():
    old = example("A" * 20)
    new = example("G" * 20, exact_max_cfd=0.156, residual_cfd=0.156, rs2=0.452018)
    assert slot_failures(old, new) == ("residual_cfd",)
    assert slot_failures(old, new | {"residual_cfd": 0.12}) == ()


def test_order_excludes_internal_bsai_and_places_a_guide_at_osu3():
    guides = [example(x) for x in ("G" * 20, "GC" * 10, "GT" * 10, "A" * 20)]
    assert order_guides(guides)[2]["protospacer"] == "A" * 20
    assert order_guides(guides[:3] + [example("GAGACC" + "A" * 14)]) is None


def test_iteration2_vector_and_assay_coordinates():
    out = ROOT / "results" / "09_crispr" / "coknock_4cassette" / "iteration2"
    if not (out / "vector_plan.tsv").exists():
        pytest.skip("WRKY iteration 2 has not been generated")
    plan = read_rows(out / "vector_plan.tsv")
    assays = read_rows(out / "recommended_assays.tsv")
    comparisons = read_rows(out / "combination_comparison.tsv")
    rescans = read_rows(out / "evaluated_guides.tsv")
    deltas = read_rows(out / "guide_deltas.tsv")
    assert len(plan) == len(assays) == len(deltas) == 8
    genome = load_genome({p["chrom"] for p in plan})

    for pair in PAIRS:
        vid = pair["vector_id"]
        winner, = [r for r in comparisons if r["vector_id"] == vid and r["recommended"] == "1"]
        cassettes = [p for p in plan if p["vector_id"] == vid]
        assert winner["failures"] == "none"
        assert Counter(p["candidate"] for p in cassettes) == dict.fromkeys(pair["genes"], 2)
        assert [p["promoter"] for p in cassettes] == PROMOTER_CYCLE
        assert [p["gg_pair"] for p in cassettes] == [f"{a}/{b}" for a, b, _ in golden_gate_pairings(4)]
        for d in (d for d in deltas if d["vector_id"] == vid):
            for column in ("residual_cfd", "exact_max_cfd"):
                assert float(d[f"new_{column}"]) <= float(d[f"old_{column}"])
        for p in cassettes:
            assert p["variant"] == winner["variant"]
            g, = [r for r in rescans if r["candidate"] == p["candidate"]
                  and r["protospacer"] == p["protospacer"] and r["cut_site"] == p["cut_site"]]
            seq = genome[p["chrom"]]
            start, end = int(g["guide_start"]), int(g["guide_end"])
            ds = seq[start - 1:end]
            protospacer, pam = (ds, seq[end:end + 3]) if g["strand"] == "+" else (
                revcomp(ds), revcomp(seq[start - 4:start - 1]))
            assert (protospacer, pam) == (p["protospacer"], p["pam"])
            assert method2_primers(p["promoter"], protospacer) == (p["primer_fwd"], p["primer_rev"])

            a, = [r for r in assays if r["vector_id"] == vid and r["cassette"] == p["cassette"]]
            assert a["assayed_cut_site"] == p["cut_site"] and a["candidate"] == p["candidate"]
            assert a["exact_products"] == "1" and a["partner_products_le1mm_per_primer"] == "0"
            fpos, rpos = int(a["fwd_pos"]), int(a["rev_pos"])
            fwd, rev = a["fwd_seq"], a["rev_seq"]
            assert fpos + len(fwd) <= int(p["cut_site"]) < rpos
            assert seq[fpos - 1:fpos - 1 + len(fwd)] == fwd
            assert revcomp(seq[rpos - 1:rpos - 1 + len(rev)]) == rev
            assert rpos + len(rev) - fpos == int(a["product_bp"])
