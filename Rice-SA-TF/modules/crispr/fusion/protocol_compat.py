# -*- coding: utf-8 -*-
"""Promoter-layout compatibility comparison (2014 manual vs current pipeline).

Inspired by wujiaqin's MVP ``pyl_docx_vectors.py`` and wuhaoyu's
``design_coknock.py`` (2014 monocot pYLCRISPR/Cas9-MH/B manual): for a
2-cassette vector the 2014 manual recommends ``OsU3-—OsU6a`` while the current
vfinal3_revision1 pipeline uses the Zeng 2018 / CRISPR-GE convention
``OsU6a—OsU6c``.  Whether a guide needs a 19-nt or 20-nt spacer depends on
whether its first base matches the promoter transcription-start base
(OsU3 -> A, OsU6a/OsU6b/OsU6c -> G).

This module reports, for every formal 2-guide gene, how many primer/spacer
rules would change if the lab confirms the 2014 manual promoter layout.  It is
an informational compatibility audit and does not alter any primer plan.
"""
from __future__ import annotations

import sys
from pathlib import Path

_HERE = Path(__file__).resolve().parent
_CRISPR_DIR = _HERE.parent
if str(_CRISPR_DIR) not in sys.path:
    sys.path.insert(0, str(_CRISPR_DIR))

from constants import PROMOTER_CYCLE, PROMOTER_START_BASE  # noqa: E402

CURRENT_2CASSETTE = list(PROMOTER_CYCLE[:2])      # current: OsU6a, OsU6c
MANUAL_2014_2CASSETTE = ["OsU3", "OsU6a"]         # 2014 monocot manual for 2 targets


def _rule(promoter, protospacer):
    return "ok" if str(protospacer)[0] == PROMOTER_START_BASE.get(promoter, "") else "mismatch"


def compare_promoter_layouts(formal_rows,
                             current=CURRENT_2CASSETTE,
                             manual=MANUAL_2014_2CASSETTE):
    """One row per gene comparing current vs 2014-manual 2-cassette promoter rule."""
    by_gene = {}
    for r in formal_rows:
        cand = str(r.get("candidate", ""))
        try:
            gno = int(r.get("guide_no", 0))
        except (TypeError, ValueError):
            gno = 0
        by_gene.setdefault(cand, {})[gno] = str(r.get("protospacer", "")).upper()
    out = []
    for cand in sorted(by_gene):
        gs = by_gene[cand]
        g1, g2 = gs.get(1, ""), gs.get(2, "")
        cur_rules = [_rule(current[0], g1), _rule(current[1], g2)]
        man_rules = [_rule(manual[0], g1), _rule(manual[1], g2)]
        out.append({
            "candidate": cand,
            "g1_protospacer": g1,
            "g2_protospacer": g2,
            "current_layout": "-".join(current),
            "current_g1_rule": cur_rules[0],
            "current_g2_rule": cur_rules[1],
            "current_n_19nt": sum(1 for x in cur_rules if x == "ok"),
            "manual_layout": "-".join(manual),
            "manual_g1_rule": man_rules[0],
            "manual_g2_rule": man_rules[1],
            "manual_n_19nt": sum(1 for x in man_rules if x == "ok"),
            "layout_changes_primer_rule": "yes" if cur_rules != man_rules else "no",
        })
    return out


def summarize_layout(compare_rows):
    n = len(compare_rows)
    changed = sum(1 for r in compare_rows if r["layout_changes_primer_rule"] == "yes")
    return {
        "n_genes": n,
        "n_primer_rule_changed_if_manual_2014": changed,
        "current_promoters": "-".join(CURRENT_2CASSETTE),
        "manual_2014_promoters": "-".join(MANUAL_2014_2CASSETTE),
        "current_total_19nt": sum(r["current_n_19nt"] for r in compare_rows),
        "manual_total_19nt": sum(r["manual_n_19nt"] for r in compare_rows),
        "note": ("informational only; laboratory must confirm actual pYL plasmid version "
                 "and promoter layout before ordering"),
    }
