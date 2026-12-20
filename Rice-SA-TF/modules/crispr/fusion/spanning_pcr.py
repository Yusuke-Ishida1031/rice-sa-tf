# -*- coding: utf-8 -*-
"""Read-only T0 spanning-deletion PCR plan from existing Phase B amplicon primers.

Inspired by aleph31's ``genotyping_pro`` dual-cut spanning-deletion assay
concept, but deliberately reuses the already-designed, already-QC'd Phase B
``amplicon_primers.tsv`` primer pairs instead of designing new oligos.  For
each 2-guide gene it selects an F primer upstream of the left cut and an R
primer downstream of the right cut (>=80 bp cut margin), computes the WT and
expected deletion-junction amplicon sizes, and prefers an already-paired
same-guide F/R pair when available.

Read-only delivery layer: does not alter formal guides, primers or orders.
"""
from __future__ import annotations

from collections import defaultdict
from typing import Dict, List, Sequence

DEFAULT_MAX_WT_BP = 5000
DEFAULT_MIN_CUT_MARGIN = 80
DEFAULT_MIN_PRODUCT = 250
STANDARD_MAX_BP = 3000


def _product_bp(fwd: dict, rev: dict) -> int:
    """WT amplicon length from Phase B primer coordinates (1-based)."""
    return int(rev["rev_pos"]) - int(fwd["fwd_pos"]) + len(str(rev["rev_seq"]))


def build_spanning_deletion_plan(
    guide_rows: Sequence[dict],
    amplicon_rows: Sequence[dict],
    max_wt_bp: int = DEFAULT_MAX_WT_BP,
    min_cut_margin: int = DEFAULT_MIN_CUT_MARGIN,
    min_product: int = DEFAULT_MIN_PRODUCT,
) -> tuple[List[dict], Dict[str, object]]:
    """Return (plan_rows, summary) for all genes in ``guide_rows``.

    Each output row describes one spanning F/R pair (or status=no_pair_found)
    with ``wt_product_bp``, ``expected_del_product_bp`` and assay_class.
    """
    cuts_by_gene: Dict[str, List[int]] = defaultdict(list)
    chrom_by_gene: Dict[str, str] = {}
    for r in guide_rows:
        gene = str(r["candidate"])
        cuts_by_gene[gene].append(int(float(r["cut_site"])))
        chrom_by_gene.setdefault(gene, str(r.get("chrom", "")))

    amps_by_gene: Dict[str, List[dict]] = defaultdict(list)
    for r in amplicon_rows:
        amps_by_gene[str(r["candidate"])].append(r)

    plan: List[dict] = []
    n_ready = n_standard = n_extended = n_missing = 0
    for gene in sorted(cuts_by_gene):
        cuts = sorted(cuts_by_gene[gene])
        left_cut, right_cut = cuts[0], cuts[-1]
        cut_span = right_cut - left_cut
        rows = amps_by_gene.get(gene, [])
        f_cands = [r for r in rows
                   if int(r["fwd_pos"]) <= left_cut - min_cut_margin]
        r_cands = [r for r in rows
                   if int(r["rev_pos"]) >= right_cut + min_cut_margin]
        best = None
        for f in f_cands:
            for rv in r_cands:
                wt = _product_bp(f, rv)
                if wt < min_product or wt > max_wt_bp:
                    continue
                del_prod = wt - cut_span
                if del_prod < 100:
                    continue
                same_pair = str(f.get("guide_no", "")) == str(rv.get("guide_no", ""))
                # Prefer same-guide validated pairs, then shorter WT product,
                # then balanced cut margins.
                f_margin = left_cut - int(f["fwd_pos"])
                r_margin = int(rv["rev_pos"]) - right_cut
                key = (0 if same_pair else 1, wt, -min(f_margin, r_margin))
                if best is None or key < best[0]:
                    best = (key, f, rv, wt, del_prod, same_pair, f_margin, r_margin)
        if best is None:
            n_missing += 1
            plan.append({
                "candidate": gene, "chrom": chrom_by_gene.get(gene, ""),
                "left_cut": left_cut, "right_cut": right_cut,
                "cut_span_bp": cut_span,
                "fwd_name": "", "fwd_seq": "", "fwd_pos": "",
                "fwd_guide_no": "", "rev_name": "", "rev_seq": "",
                "rev_pos": "", "rev_guide_no": "",
                "same_guide_pair": "", "wt_product_bp": "",
                "expected_del_product_bp": "", "fwd_cut_margin_bp": "",
                "rev_cut_margin_bp": "",
                "assay_class": "no_pair_found", "status": "no_pair_found",
            })
            continue
        _k, f, rv, wt, del_prod, same_pair, f_margin, r_margin = best
        cls = "standard_le3000bp" if wt <= STANDARD_MAX_BP else "extended_3001_5000bp"
        if cls == "standard_le3000bp":
            n_standard += 1
        else:
            n_extended += 1
        n_ready += 1
        plan.append({
            "candidate": gene, "chrom": chrom_by_gene.get(gene, ""),
            "left_cut": left_cut, "right_cut": right_cut,
            "cut_span_bp": cut_span,
            "fwd_name": f.get("fwd_name", ""),
            "fwd_seq": f.get("fwd_seq", ""),
            "fwd_pos": f.get("fwd_pos", ""),
            "fwd_guide_no": f.get("guide_no", ""),
            "rev_name": rv.get("rev_name", ""),
            "rev_seq": rv.get("rev_seq", ""),
            "rev_pos": rv.get("rev_pos", ""),
            "rev_guide_no": rv.get("guide_no", ""),
            "same_guide_pair": "yes" if same_pair else "no",
            "wt_product_bp": wt,
            "expected_del_product_bp": del_prod,
            "fwd_cut_margin_bp": f_margin,
            "rev_cut_margin_bp": r_margin,
            "assay_class": cls,
            "status": "ready",
        })
    summary = {
        "n_genes": len(cuts_by_gene),
        "n_ready": n_ready,
        "n_standard_le3000bp": n_standard,
        "n_extended_3001_5000bp": n_extended,
        "n_no_pair_found": n_missing,
        "max_wt_bp": max_wt_bp,
        "min_cut_margin_bp": min_cut_margin,
    }
    return plan, summary


PLAN_COLS = [
    "candidate", "chrom", "left_cut", "right_cut", "cut_span_bp",
    "fwd_name", "fwd_seq", "fwd_pos", "fwd_guide_no",
    "rev_name", "rev_seq", "rev_pos", "rev_guide_no",
    "same_guide_pair", "wt_product_bp", "expected_del_product_bp",
    "fwd_cut_margin_bp", "rev_cut_margin_bp", "assay_class", "status",
]
