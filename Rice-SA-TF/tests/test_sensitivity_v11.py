# -*- coding: utf-8 -*-
"""Unit tests for sensitivity_v1.1 (code-only; data-dependent tests skip when
the local archive results are absent)."""
from __future__ import annotations

import json
import os
import sys
from pathlib import Path

import numpy as np
import pytest

REPO = Path(__file__).resolve().parents[2]
CRISPR = REPO / "Rice-SA-TF" / "modules" / "crispr"
V11 = CRISPR / "sensitivity_v11"
for p in (str(V11), str(CRISPR)):
    if p not in sys.path:
        sys.path.insert(0, p)

_DEFAULT_ARCH = REPO.parent / "local_archive" / "Rice-SA-TF"
ARCH = Path(os.environ.get("SENS_ARCHIVE", str(_DEFAULT_ARCH)))
V11_OUT = ARCH / "results" / "sensitivity_v1.1"


def _require(path: Path):
    if not path.exists():
        pytest.skip(f"local archive output not available: {path}")


def test_bcfd_compress_popcount_roundtrip():
    from bcfd_fast import _compress_even, _popc
    rng = np.random.default_rng(7)
    for _ in range(200):
        m = int(rng.integers(0, 1 << 20))
        spread = 0
        for i in range(20):
            if (m >> i) & 1:
                spread |= 1 << (2 * i)
        assert int(_compress_even(np.int64(spread))) == m
        assert int(_popc(np.int64(m))) == bin(m).count("1")


def test_bcfd_round4_matches_python_round():
    from bcfd_fast import _round4
    vals = [0.0, 1.0, 0.59281234, 0.6789456, 0.49999, 0.12345, 0.99994, 0.00004]
    for v in vals:
        assert abs(float(_round4(np.float64(v))) - round(v, 4)) < 1e-12


def test_bsai_digest_fragment_positions():
    from run_wp3_backbone_provenance import bsaI_digest_fragment
    s = "AAAAGGTCTCTACCGTTTTTTTTTTTTGAGACCGGGG"
    plus, minus = bsaI_digest_fragment(s)
    assert plus == [4]
    assert minus == [27]
    # plus site i=4: right-fragment top overhang starts at i+7=11 -> ACCG
    assert s[11:15] == "ACCG"
    # minus site i=27: 4-nt overhang on right-fragment top = s[22:26]
    assert s[22:26] == "TTTT" or len(s[22:26]) == 4


def test_pYL_reference_backbone_freeze_if_available():
    wp3 = V11_OUT / "wp3_backbone_provenance"
    gb = wp3 / "reference_backbone.gb"
    if not gb.exists():
        pytest.skip("WP3 reference backbone not generated locally")
    from Bio import SeqIO
    rec = SeqIO.read(str(gb), "genbank")
    seq = str(rec.seq).upper()
    assert len(seq) == 16419
    assert seq.count("GGTCTC") == 1 and seq.count("GAGACC") == 1
    meta = json.loads((wp3 / "reference_backbone_metadata.json").read_text(encoding="utf-8"))
    assert meta["reference_title"] == "REFERENCE_BACKBONE"
    assert meta["actual_lab_status"] == "ACTUAL_LAB_BACKBONE_NOT_CONFIRMED"
    assert meta["length_bp"] == 16419


def test_wp3_guide_compatibility_if_available():
    wp3 = V11_OUT / "wp3_backbone_provenance"
    p = wp3 / "guide_vector_compatibility.csv"
    if not p.exists():
        pytest.skip("WP3 guide compatibility table not generated locally")
    import pandas as pd
    g = pd.read_csv(p, dtype=str, keep_default_na=False)
    assert len(g) == 88
    assert (g["compatibility_status"] == "compatible").all()
    assert (g["internal_BsaI_sites_core"].astype(int) == 0).all()
    assert (g["promoter_matches_pYLsgRNA_GenBank"] == "yes").all()


def test_wp1_full_coverage_if_available():
    wp1 = V11_OUT / "wp1_bcfd_full_coverage"
    p = wp1 / "bcfd_full_results.csv"
    if not p.exists():
        pytest.skip("WP1 outputs not generated locally")
    import pandas as pd
    df = pd.read_csv(p, dtype=str, keep_default_na=False)
    assert len(df) == 7936
    assert df["candidate_uid"].nunique() == 7936
    assert (df["compute_status"] == "computed").all()
    fa = pd.read_csv(wp1 / "bcfd_formal88_audit.csv", dtype=str, keep_default_na=False)
    assert len(fa) == 88
    vc = fa["bcfd_class"].value_counts().to_dict()
    assert vc.get("fail_bulge_gate", 0) == 12
    assert vc.get("watch", 0) == 30


def test_wp2_reproducibility_if_available():
    wp2 = V11_OUT / "wp2_baseline_reproduction"
    p = wp2 / "baseline_independent_rerun_manifest.json"
    if not p.exists():
        pytest.skip("WP2 outputs not generated locally")
    man = json.loads(p.read_text(encoding="utf-8"))
    if not man.get("reproducibility_status"):
        pytest.skip("WP2 comparison not finished yet")
    assert man.get("reproducibility_status") in (
        "BASELINE_REPRODUCIBLE", "BASELINE_REPRODUCIBLE_WITH_TOLERANCE")
    assert man.get("frozen_code_commit") == "e73f731"
