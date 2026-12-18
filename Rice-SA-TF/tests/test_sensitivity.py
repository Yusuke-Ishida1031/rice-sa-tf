# -*- coding: utf-8 -*-
"""Unit tests for sensitivity_v1 analysis helpers (no external data required)."""
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "modules" / "crispr" / "sensitivity"))
import sensitivity_core as sc  # noqa: E402


def _row(locus, protospacer, cut_site, deep=70.0, bcfd=0.4, cfd=0.3):
    return {
        "locus": locus, "protospacer": protospacer, "chrom": "3",
        "cut_site": cut_site, "deepspcas9": deep, "bcfd_max": bcfd,
        "off_max_cfd_exact": cfd, "selected_bool": True,
    }


def test_choose_pair_enforces_min_spacing():
    df = pd.DataFrame([
        _row("G1", "A", 1000, deep=90),
        _row("G1", "B", 1020, deep=89),
        _row("G1", "C", 1200, deep=80),
    ])
    chosen = sc.choose_gene_pair(df, lambda r: (float(r["deepspcas9"]),))
    assert len(chosen) == 2
    protos = sorted([str(r["protospacer"]) for r in chosen])
    # A-B spacing 20 < 50 must not be chosen; A-C (200 bp) is the best feasible pair
    assert protos == ["A", "C"]


def test_choose_pair_fallback_single_when_no_pair():
    df = pd.DataFrame([
        _row("G1", "A", 1000, deep=90),
        _row("G1", "B", 1020, deep=89),
    ])
    chosen = sc.choose_gene_pair(df, lambda r: (float(r["deepspcas9"]),))
    assert len(chosen) == 1


def test_select_all_statuses():
    rows = []
    for g, protos in [("G1", [("A", 1000, 80), ("B", 1200, 70), ("C", 1020, 60)]),
                      ("G2", [("D", 2000, 50), ("E", 2200, 40)]),
                      ("G3", [("F", 3000, 30)])]:
        for p, c, d in protos:
            r = _row(g, p, c, deep=d)
            rows.append(r)
    df = pd.DataFrame(rows)
    sel, st = sc.select_all(df, elig_mask=df["locus"].ne(""), genes=["G1", "G2", "G3"])
    assert st == {"G1": "full", "G2": "full", "G3": "partial"}
    assert len(sel) == 5


def test_norm_chrom():
    assert sc.AnnotationClassifier._norm_chrom("chr03") == "3"
    assert sc.AnnotationClassifier._norm_chrom("Chr1") == "1"
    assert sc.AnnotationClassifier._norm_chrom("7") == "7"
