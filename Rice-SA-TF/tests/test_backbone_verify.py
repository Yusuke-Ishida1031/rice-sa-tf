# -*- coding: utf-8 -*-
"""Tests for fusion/backbone_verify.py (SnapGene parser + backbone audit)."""
import json
import os
import random
import struct
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
FUSION = ROOT / "modules" / "crispr" / "fusion"
CRISPR = ROOT / "modules" / "crispr"
for p in (str(FUSION), str(CRISPR)):
    if p not in sys.path:
        sys.path.insert(0, p)

import backbone_verify as bv  # noqa: E402


def _packet(ptype, payload):
    if isinstance(payload, str):
        payload = payload.encode("utf-8")
    return bytes([ptype]) + struct.pack(">I", len(payload)) + payload


def _make_snapgene(sequence, features_xml=None, primers_xml=None, notes_xml=None):
    header = b"SnapGene\x00\x01\x00\x0f\x00\x11"
    dna = b"\x1f" + sequence.encode("ascii")
    body = _packet(0, dna)
    if features_xml is not None:
        body += _packet(10, features_xml)
    if primers_xml is not None:
        body += _packet(5, primers_xml)
    if notes_xml is not None:
        body += _packet(6, notes_xml)
    return bytes([0x09]) + struct.pack(">I", len(header)) + header + body


def _synthetic_backbone(snp_in_suffix=False):
    # B-L (GAGACC) at 0-based 627, B-R (GGTCTC) at 0-based 1304 -> d=677,
    # stuffer = d + 12 = 689 bp; overhangs CTCG (B-L top) / CGGT (B-R top).
    prefix = bv.PRIMER_SP_L1 + "AT" * 300   # left flank includes SP-L1 site
    filler = ("AT" * 336)[:671]
    suffix = bv.revcomp(bv.PRIMER_SP_R) + "GC" * 300
    if snp_in_suffix:
        # SNP ~300 bp into the suffix (outside the +/-200 bp interface window)
        idx = 300
        suffix = (suffix[:idx] + ("T" if suffix[idx] != "T" else "A")
                  + suffix[idx + 1:])
    return (prefix + "CTCG" + "A" + "GAGACC" + filler + "GGTCTC" + "A"
            + "CGGT" + suffix)


def _synthetic_build_plan():
    plan = [
        {"candidate": "LOC_TEST", "cassette_no": "1", "promoter": "OsU6a",
         "gg_pair": "B-R/2", "protospacer": "G" + "A" * 19, "pam": "TGG"},
        {"candidate": "LOC_TEST", "cassette_no": "2", "promoter": "OsU6c",
         "gg_pair": "2/B-L", "protospacer": "A" + "C" * 19, "pam": "AGG"},
    ]
    formal = [
        {"candidate": "LOC_TEST", "guide_no": "1",
         "protospacer": "G" + "A" * 19, "pam": "TGG"},
        {"candidate": "LOC_TEST", "guide_no": "2",
         "protospacer": "A" + "C" * 19, "pam": "AGG"},
    ]
    return plan, formal


def test_parse_snapgene_dna_roundtrip(tmp_path):
    seq = "ACGT" * 30
    features_xml = (
        '<?xml version="1.0"?><Features nextValidID="2">'
        '<Feature recentID="0" name="testCDS" directionality="1" type="CDS">'
        '<Segment range="1-60" color="#993366" type="standard"/></Feature>'
        '<Feature recentID="1" name="testProm" type="promoter">'
        '<Segment range="70-80" type="standard"/>'
        '<Segment range="85-95" type="standard"/></Feature></Features>'
    )
    primers_xml = (
        '<?xml version="1.0"?><Primers nextValidID="1">'
        '<Primer recentID="0" name="P1" sequence="ACGTACGT">'
        '<BindingSite location="1-8" boundStrand="0"/></Primer></Primers>'
    )
    notes_xml = (
        '<Notes><UUID>abc-123</UUID><Type>Synthetic</Type>'
        '<ConfirmedExperimentally>0</ConfirmedExperimentally>'
        '<Created UTC="1:2:3">2021.3.23</Created></Notes>'
    )
    p = tmp_path / "synthetic.dna"
    p.write_bytes(_make_snapgene(seq, features_xml, primers_xml, notes_xml))
    parsed = bv.parse_snapgene_dna(p)
    assert parsed["format"] == "snapgene_dna"
    assert parsed["sequence"] == seq
    assert parsed["length_bp"] == 120
    assert parsed["notes"]["ConfirmedExperimentally"]["value"] == "0"
    assert parsed["notes"]["Type"]["value"] == "Synthetic"
    assert len(parsed["features"]) == 2
    prom = [f for f in parsed["features"] if f["name"] == "testProm"][0]
    assert prom["segments"] == [(70, 80), (85, 95)]
    assert parsed["primers"][0]["name"] == "P1"
    assert parsed["primers"][0]["sequence"] == "ACGTACGT"


def test_compare_circular_sequences_rotation_and_edits():
    rng = random.Random(7)
    ref = "".join(rng.choice("ACGT") for _ in range(500))
    obs_linear = list(ref)
    obs_linear[100] = "A" if obs_linear[100] != "A" else "C"
    obs_linear[400] = "N"
    del obs_linear[200]
    obs_linear[300:300] = list("GGG")
    obs = "".join(obs_linear)
    shift = 137
    obs_rot = obs[shift:] + obs[:shift]
    res = bv.compare_circular_sequences(ref, obs_rot)
    assert res["rotation_offset0"] == (len(obs) - shift) % len(obs)
    s = res["summary"]
    assert s["length_delta_bp"] == 2
    assert s["n_substitution_events"] == 2
    assert s["n_insertion_events"] == 1
    assert s["n_deletion_events"] == 1
    assert s["n_inserted_bp"] == 3
    assert s["n_deleted_bp"] == 1
    assert s["n_substituted_bp"] == 2
    assert s["obs_ambiguous_bases"] == 1
    assert 0 < s["identity_pct"] < 100
    for v in res["variants"]:
        assert 1 <= v["obs_pos_1based"] <= len(obs)
        assert 1 <= v["ref_pos_1based"] <= len(ref)


def test_diff_sequences_identical_is_zero_edit():
    rng = random.Random(11)
    seq = "".join(rng.choice("ACGT") for _ in range(600))
    variants, summ = bv.diff_sequences(seq, seq)
    assert variants == []
    assert summ["n_edit_events"] == 0
    assert summ["identity_pct"] == 100.0
    assert summ["base_identity_pct"] == 100.0


def test_scan_bsai_interface_valid_and_invalid():
    seq = _synthetic_backbone()
    iface = bv.scan_bsai_interface(seq)
    assert iface["valid_single_pair"] is True
    assert iface["n_GAGACC_sites"] == 1 and iface["n_GGTCTC_sites"] == 1
    assert iface["stuffer_len_bp"] == 689
    assert iface["vector_B_L_bottom_5prime"] == "CGAG"
    assert iface["vector_B_R_top_5prime"] == "CGGT"
    assert iface["interface_status"] == "VALID_PYL_BSAI_INTERFACE"
    # add an extra BsaI site in the filler -> invalid interface
    bad = seq[:200] + "GGTCTC" + seq[206:]
    bad_iface = bv.scan_bsai_interface(bad)
    assert bad_iface["valid_single_pair"] is False
    assert bad_iface["total_bsai_sites"] == 3
    assert bad_iface["interface_status"] == "INVALID_BSAI_INTERFACE"


def test_check_build_plan_and_primers():
    seq = _synthetic_backbone()
    iface = bv.scan_bsai_interface(seq)
    plan, formal = _synthetic_build_plan()
    rows, summ = bv.check_build_plan(iface, plan, formal_rows=formal)
    assert summ["n_genes"] == 1 and summ["n_cassettes"] == 2
    assert summ["n_compatible"] == 1
    assert summ["formal_guides_checked"] == 2
    assert summ["status"] == "ALL_CONSTRUCTS_COMPATIBLE"
    # wrong promoter pairing should fail
    bad_plan = [dict(r) for r in plan]
    bad_plan[1]["promoter"] = "OsU6a"
    _, bad_summ = bv.check_build_plan(iface, bad_plan, formal_rows=formal)
    assert bad_summ["n_incompatible"] == 1
    assert bad_summ["status"] == "COMPATIBILITY_ISSUES"
    # primer sites: SP-L1 plus strand and SP-R reverse-complement
    primers = {r["primer_name"]: r for r in bv.check_primer_bindings(seq)}
    assert primers["SP-L1"]["binding_status"] == "found"
    assert primers["SP-L1"]["plus_positions_1based"]
    assert primers["SP-R"]["binding_status"] == "found"
    assert primers["SP-R"]["minus_positions_1based"]
    # circular wrap-around motif detection
    assert bv.circular_find("AAACCCGGGTTT", "TTTAAA") == [10]


def test_audit_backbone_identical_and_discrepancy(tmp_path):
    ref_seq = _synthetic_backbone()
    seq = _synthetic_backbone()
    parsed = {
        "format": "snapgene_dna", "path": "synthetic.dna", "sha256": "x",
        "file_size_bytes": 0, "sequence": seq, "length_bp": len(seq),
        "gc_pct": 0.0, "features": [], "primers": [], "notes": {},
    }
    res = bv.audit_backbone(parsed, reference_seq=ref_seq)
    assert res["overall_status"] == "IDENTICAL_TO_REFERENCE"
    assert res["comparison"]["n_edit_events"] == 0
    assert res["interface_vs_reference"]["cloning_module_identical"] is True
    # SNP outside the cloning module -> interface identical, discrepancy flagged
    seq2 = _synthetic_backbone(snp_in_suffix=True)
    parsed2 = dict(parsed, sequence=seq2, length_bp=len(seq2))
    res2 = bv.audit_backbone(parsed2, reference_seq=ref_seq)
    assert res2["overall_status"] == (
        "CLONING_INTERFACE_IDENTICAL_DISCREPANCIES_OUTSIDE_INTERFACE")
    assert res2["comparison"]["n_substitution_events"] == 1
    assert res2["variants_in_cloning_module"] == 0
    summary_path, report_path = bv.write_report(res2, tmp_path)
    assert summary_path.is_file() and report_path.is_file()
    data = json.loads(summary_path.read_text(encoding="utf-8"))
    assert data["overall_status"] == res2["overall_status"]
    assert "backbone_sequence_variants.tsv" in [
        p.name for p in tmp_path.iterdir()]


def test_actual_backbone_integration_if_available():
    """Optional local integration test against the lab-provided .dna map."""
    dna_path = os.environ.get("RICE_SA_BACKBONE_DNA", "")
    archive = Path(os.environ.get(
        "RICE_SA_ARCHIVE",
        r"<archive>/Rice-SA-TF"))
    ref = (archive / "results" / "sensitivity_v1.1"
           / "wp3_backbone_provenance" / "reference_backbone.fasta")
    if not dna_path or not Path(dna_path).is_file() or not ref.is_file():
        pytest.skip("lab-provided backbone .dna / reference archive not available")
    observed = bv.load_sequence_file(dna_path)
    result = bv.audit_backbone(
        observed, reference_seq=bv.parse_fasta_file(ref)["sequence"])
    assert result["interface"]["valid_single_pair"] is True
    assert result["interface_vs_reference"]["cloning_module_identical"] is True
    assert result["comparison"]["n_edit_events"] > 0
    assert result["project_primers_preserved"] is True
