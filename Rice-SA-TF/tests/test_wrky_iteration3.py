"""Regression and cross-table checks for the WRKY read-only design audit."""
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "modules" / "crispr"))

from audit_wrky_assays import bindings, boundary, pair_products, simulate_deletion  # noqa: E402
from audit_wrky_offtargets import summarize  # noqa: E402
from iterate_wrky_coknock import read_rows  # noqa: E402
from reference import revcomp  # noqa: E402


def test_both_orientations_and_one_mismatch_at_three_prime():
    primer = "TCGCCGTTACTGGACCTAAC"
    changed = primer[:-1] + "A"
    seq = "N" + primer + "N" + revcomp(changed) + "N" + "A" + changed[1:] + "N"
    hits = bindings(seq, primer)
    assert hits[1, 21, "+"] == (0, 0)
    assert hits[22, 42, "-"] == (1, 1)
    assert (43, 63, "+") not in hits


def test_products_require_inward_facing_nonoverlapping_binding_sites():
    fwd = {(0, 20, "+"): (0, 0), (100, 120, "-"): (0, 0)}
    rev = {(25, 45, "-"): (1, 0), (50, 70, "+"): (0, 0), (10, 30, "-"): (0, 0)}
    assert list(pair_products(fwd, rev)) == [
        ((0, 45, "+"), (0, 0), (1, 0)),
        ((50, 120, "-"), (0, 0), (0, 0)),
    ]


def test_between_cut_model_converts_strand_labels_and_detects_primer_overlap():
    seq = "ACGT" + "C" * 10 + "GTTA"
    row = dict(fwd_seq="ACGT", rev_seq=revcomp("GTTA"), fwd_pos="1", rev_pos="15", product_bp="18")
    a, b = boundary({"cut_site": "5", "strand": "+"}), boundary({"cut_site": "13", "strand": "-"})
    assert simulate_deletion(seq, row, (a, b)) == (7, 11, "predicted_size_shift")
    assert simulate_deletion(seq, row, (3, b)) == (9, "", "not_spanning_both_cuts")


def test_shared_high_gene_requires_distinct_source_guides():
    base = dict(host_gene="gene", chrom="Chr1", hit_cut=100, strand="+", cut_in_host_cds=1)
    hits = [
        dict(base, source_cut="1", cfd=0.2, classification="residual"),
        dict(base, source_cut="1", cfd=0.3, classification="residual", hit_cut=102),
        dict(base, source_cut="2", cfd=0.5, classification="partner"),
    ]
    assert summarize(hits)["shared_high_gene_count"] == 0
    result = summarize(hits + [dict(base, source_cut="2", cfd=0.4, classification="residual")])
    assert result["shared_high_gene_count"] == result["shared_high_site_count"] == 1
    assert result["residual_cfd_sum"] == 0.9
    assert result["unique_residual_sites"] == 2


def test_iteration3_tables_match_offtarget_and_amplicon_records():
    out = ROOT / "results" / "09_crispr" / "coknock_4cassette" / "iteration3"
    if not all((out / f).exists() for f in ("offtarget_design_comparison.tsv", "assay_comparison.tsv")):
        pytest.skip("Iteration 3 audit outputs not generated yet")
    hits = read_rows(out / "offtarget_hits.tsv")
    for h in hits:
        h.update(cfd=float(h["cfd"]), cut_in_host_cds=int(h["cut_in_host_cds"]))
    comparisons = read_rows(out / "offtarget_design_comparison.tsv")
    assert len(comparisons) == 5
    for r in comparisons:
        sources = set(r["source_cuts"].split(";"))
        assert len(sources) == 4
        assert all(r[k] == str(v) for k, v in summarize([h for h in hits if h["source_cut"] in sources]).items())
    products = read_rows(out / "assay_genome_products.tsv")
    assays = read_rows(out / "assay_comparison.tsv")
    assert len(assays) == 5
    primary = [a for a in assays if a["review_status"] == "primary"]
    assert len(primary) == len({a["candidate"] for a in primary}) == 4
    assert sum(a["review_status"] == "backup" for a in assays) == 1
    for a in assays:
        matched = [p for p in products if (p["fwd_name"], p["rev_name"]) == (a["fwd_name"], a["rev_name"])]
        assert sum(int(p["intended"]) for p in matched) == 1
        assert len(matched) == int(a["extra_products_le1mm"]) + 1
        if a["deletion_state"] == "predicted_size_shift":
            assert int(a["simulated_deletion_product_bp"]) == int(a["intended_product_bp"]) - int(a["exact_intercut_deletion_bp"])
        if a["review_status"] in ("primary", "backup"):
            assert a["extra_products_le1mm"] == "0" and a["deletion_state"] == "predicted_size_shift"
