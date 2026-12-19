# -*- coding: utf-8 -*-
"""Tests for fusion/vector_assembler.py (aleph31 Zeng 2018 assembler adapted)."""
import os
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
FUSION = ROOT / "modules" / "crispr" / "fusion"
CRISPR = ROOT / "modules" / "crispr"
for p in (str(FUSION), str(CRISPR)):
    if p not in sys.path:
        sys.path.insert(0, p)

import vector_assembler as va  # noqa: E402
from constants import (  # noqa: E402
    METHOD2_PREFIX17, PRIMER_GR_R, PRIMER_SP_L1, PRIMER_SP_R, PRIMER_U_F,
    SGRNA_SCAFFOLD_76, SGRNA_TERMINATOR,
)
from reference import revcomp  # noqa: E402


def _promoter_template(promoter):
    pref_rc = revcomp(METHOD2_PREFIX17[promoter])
    parts = [
        PRIMER_U_F,
        "GCAGCAAAGG",        # U-F 3' downstream context used by Pps primers
        "ACGT" * 15,
        pref_rc,
        "TTTT",
        SGRNA_SCAFFOLD_76,
        SGRNA_TERMINATOR,
        "CAAGAGCTTGGA",      # Pgs 3' annealing context after the 7T tract
        revcomp(PRIMER_GR_R),
    ]
    return "".join(parts)


def _synthetic_backbone():
    # circular backbone with exactly one BsaI B-L (GAGACC) and one B-R (GGTCTC),
    # 689 bp stuffer, CTCG / CGGT overhangs, two AscI sites (for digest check),
    # SP-L1 and SP-R primer binding sites.
    prefix = ("AT" * 40 + "GGCGCGCC" + "AT" * 30 + PRIMER_SP_L1
              + "AT" * 30 + "GGCGCGCC" + "AT" * 40)
    filler = ("AT" * 336)[:671]
    suffix = revcomp(PRIMER_SP_R) + "GC" * 40
    return (prefix + "CTCG" + "A" + "GAGACC" + filler + "GGTCTC" + "A"
            + "CGGT" + suffix)


def _write_plasmid_dir(tmp_path):
    d = tmp_path / "plasmids"
    d.mkdir()
    for p in ("OsU3", "OsU6a", "OsU6b", "OsU6c"):
        seq = _promoter_template(p)
        fn = va.PROMOTER_PLASMIDS[p]
        (d / fn).write_text(">synth\n" + seq + "\n", encoding="utf-8")
    return d


def test_audit_golden_gate_overhangs():
    ok = va.audit_golden_gate_overhangs(["ACCG", "CTGA", "CGAG"])
    assert ok["pass"] is True
    assert ok["n_junctions"] == 3
    # duplicate / palindromic overhang must fail
    bad = va.audit_golden_gate_overhangs(["ACCG", "ACCG", "CTGA"])
    assert bad["pass"] is False
    pal = va.audit_golden_gate_overhangs(["ACGT"])
    assert pal["pass"] is False


def test_digest_circular():
    seq = "AAAA" + "GGCGCGCC" + "TTT" + "GGCGCGCC" + "CC"
    frags = va._digest_circular(seq, "GGCGCGCC")
    assert len(frags) == 2
    assert sum(frags) == len(seq)


def test_custom_backbone_assembly_and_verify(tmp_path):
    plasmid_dir = _write_plasmid_dir(tmp_path)
    bb_seq = _synthetic_backbone()
    bb_fa = tmp_path / "backbone.fasta"
    bb_fa.write_text(">synthetic_backbone\n" + bb_seq + "\n", encoding="utf-8")

    assembler = va.Zeng2018Assembler(
        plasmid_dir=plasmid_dir, custom_backbone_dna=bb_fa,
        custom_backbone_key="Pubi-H")
    assert assembler.bb_seqs["Pubi-H"] == bb_seq.upper()

    specs = [
        {"cassette_no": 1, "candidate": "G1", "gene_guide_no": 1,
         "promoter": "OsU6a", "protospacer": "G" + "A" * 19,
         "primer_fwd_name": "gRT1", "primer_rev_name": "OsU6aT1"},
        {"cassette_no": 2, "candidate": "G1", "gene_guide_no": 2,
         "promoter": "OsU6c", "protospacer": "A" + "C" * 19,
         "primer_fwd_name": "gRT2", "primer_rev_name": "OsU6cT2"},
    ]
    asm = assembler.assemble_vector("G1", "G1", specs, backbone_key="Pubi-H")
    assert asm["n_cassettes"] == 2
    assert asm["bsai_sites_final"] == 0
    assert asm["overhang_audit"]["pass"] is True
    assert asm["length_bp"] == len(bb_seq) - 693 + asm["insert_bp"]
    # all 15 independent verification checks must pass
    gb_path = tmp_path / "G1.gb"
    fa_path = tmp_path / "G1.fasta"
    from Bio import SeqIO
    SeqIO.write(asm["seq_record"], str(gb_path), "genbank")
    SeqIO.write(asm["seq_record"], str(fa_path), "fasta")
    checks = va.verify_assembled_genbank(
        gb_path, asm, assembler.bb_gbs["Pubi-H"])
    fails = [(k, d) for k, ok, d in checks if not ok]
    assert not fails, fails
    assert any(k == "zero_bsai" and ok for k, ok, _ in checks)


def test_build_genbank_record_and_specs():
    parsed = {
        "sequence": "ACGT" * 100,
        "path": "X:/some/path/test_backbone.dna",
        "features": [
            {"name": "Cas9", "type": "CDS", "strand": "+",
             "start": 11, "end": 100, "note": "test cds"},
            {"name": "HygR", "type": "CDS", "strand": "-",
             "start": 201, "end": 290, "note": ""},
            {"name": "LB", "type": "misc_feature", "strand": ".",
             "start": 1, "end": 20, "note": ""},
        ],
    }
    rec = va.build_genbank_record(parsed, key="Pubi-H")
    assert len(rec.seq) == 400
    assert len(rec.features) == 3
    cas9 = [f for f in rec.features if f.qualifiers["label"] == ["Cas9"]][0]
    assert int(cas9.location.start) == 10 and int(cas9.location.end) == 100
    assert cas9.qualifiers["product"] == ["Cas9"]

    plan = [
        {"candidate": "G1", "cassette_no": "1", "promoter": "OsU6a",
         "protospacer": "GAAA", "pam": "TGG", "primer_fwd_name": "gRT1",
         "primer_rev_name": "OsU6aT1"},
        {"candidate": "G1", "cassette_no": "2", "promoter": "OsU6c",
         "protospacer": "ACCC", "pam": "AGG", "primer_fwd_name": "gRT2",
         "primer_rev_name": "OsU6cT2"},
    ]
    formal = [
        {"candidate": "G1", "guide_no": "1", "protospacer": "GAAA", "pam": "TGG"},
        {"candidate": "G1", "guide_no": "2", "protospacer": "ACCC", "pam": "AGG"},
    ]
    specs, checked, mismatches = va.specs_from_build_plan(plan, formal)
    assert len(specs) == 1 and len(specs[0]["cassettes"]) == 2
    assert checked == 2 and mismatches == []
    formal[0]["pam"] = "CGG"
    _, _, mismatches2 = va.specs_from_build_plan(plan, formal)
    assert mismatches2 == ["G1 g1"]


def test_actual_backbone_assembly_integration_if_available(tmp_path):
    """Optional local integration run on the lab-provided .dna map."""
    dna_path = os.environ.get("RICE_SA_BACKBONE_DNA", "")
    archive = Path(os.environ.get(
        "RICE_SA_ARCHIVE",
        r"<archive>"))
    plasmid_dir = archive / "MVP代码归档" / "crispr_aleph31" / "data" / "plasmids"
    if not dna_path or not Path(dna_path).is_file() or not plasmid_dir.is_dir():
        pytest.skip("lab backbone .dna or promoter template archive not available")
    assembler = va.Zeng2018Assembler(
        plasmid_dir=plasmid_dir, custom_backbone_dna=Path(dna_path),
        custom_backbone_key="Pubi-H")
    assert len(assembler.bb_seqs["Pubi-H"]) == 17619
    specs = [
        {"cassette_no": 1, "candidate": "LOC_Os01g07120", "gene_guide_no": 1,
         "promoter": "OsU6a", "protospacer": "GAGATCCGTGAACCAAACCG",
         "primer_fwd_name": "gRT1", "primer_rev_name": "OsU6aT1"},
        {"cassette_no": 2, "candidate": "LOC_Os01g07120", "gene_guide_no": 2,
         "promoter": "OsU6c", "protospacer": "ATGTCCGTTGCCTGACACCG",
         "primer_fwd_name": "gRT2", "primer_rev_name": "OsU6cT2"},
    ]
    asm = assembler.assemble_vector(
        "LOC_Os01g07120", "LOC_Os01g07120", specs, backbone_key="Pubi-H")
    assert asm["length_bp"] == 18438
    assert asm["bsai_sites_final"] == 0
    assert asm["overhang_audit"]["pass"] is True
    gb_path = tmp_path / "LOC_Os01g07120.gb"
    from Bio import SeqIO
    SeqIO.write(asm["seq_record"], str(gb_path), "genbank")
    checks = va.verify_assembled_genbank(
        gb_path, asm, assembler.bb_gbs["Pubi-H"])
    fails = [(k, d) for k, ok, d in checks if not ok]
    assert not fails, fails
