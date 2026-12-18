# -*- coding: utf-8 -*-
"""Two-stage safety gate for guide selection (vfinal2 preparation).

Stage 1 (hard safety screen) runs BEFORE activity ranking:
  - existing standard off-target cap (off_max_cfd_exact <= 0.6, 0.7 fallback)
  - bulge off-target gate:
      * hard_exclude : high-confidence + high-consequence CDS off-target
      * manual_review: risk exists but consequence / model confidence unclear
                       (held for human review, NOT auto-selected and NOT
                       silently discarded)
      * pass         : low risk, eligible for activity ranking
      * self / cocut : hit in the target gene itself or in an intended
                       redundancy co-cut partner (reported separately)

Default thresholds are provisional initial cut-offs, NOT validated biological
safety thresholds (see vfinal_risk_audit/README.txt):
  hard_prob = 0.9   (ensemble mean)
  fold_min  = 0.8   (all 5 folds must be >= this for "high confidence")
  med_prob  = 0.5   (any CDS hit at/above this is at least manual review)
  early_cds = 300   (CDS offset <= 300 nt: near N-terminus, likely truncation)

Site-level consequence (host gene):
  pfam_domain : cut overlaps a Pfam domain of the host isoform
  early_CDS   : cut in CDS at cds_offset <= early_cds
  CDS_other   : other CDS position
  non-CDS     : 5'UTR / 3'UTR / intron / intergenic
"""
from pathlib import Path

from reference import domain_genomic_interval

EARLY_CDS_OFFSET = 300
HARD_PROB = 0.9
MED_PROB = 0.5
FOLD_MIN = 0.8


def hit_consequence(host, cut, by_locus, pfam, early_cds=EARLY_CDS_OFFSET):
    """Return (consequence, cds_offset, pfam_acc) for a cut in host gene."""
    if not host:
        return "intergenic", None, ""
    order = {"pfam_domain": 3, "early_CDS": 2, "CDS_other": 1}
    best = None
    best_off = None
    best_dom = ""
    for t in by_locus.get(host, []):
        reg = t.region_of_genomic(cut)
        if reg != "CDS":
            if best is None:
                best = reg
            continue
        off = t.cds_offset_of_genomic(cut)
        dom = ""
        for acc, ps, pe in pfam.get(t.isoform, []):
            lo, hi = domain_genomic_interval(t, acc, ps, pe)
            if min(lo, hi) - 3 <= cut <= max(lo, hi) + 3:
                dom = acc
                break
        if dom:
            cand = "pfam_domain"
        elif off is not None and off <= early_cds:
            cand = "early_CDS"
        else:
            cand = "CDS_other"
        cur = order.get(best, 0) if best else 0
        if order[cand] > cur:
            best, best_off, best_dom = cand, off, dom
    return (best or "non_CDS"), best_off, best_dom


def classify_hit(prob, region, consequence, fold_min=None,
                 is_self=False, is_cocut=False,
                 hard_prob=HARD_PROB, med_prob=MED_PROB, fold_thr=FOLD_MIN):
    """Provisional hit-level tier: self / cocut / hard_exclude /
    manual_review / low."""
    if is_self:
        return "self"
    if is_cocut:
        return "cocut"
    high_conf = prob >= hard_prob and (fold_min is None or fold_min >= fold_thr)
    if region == "CDS" and high_conf and consequence in ("pfam_domain", "early_CDS"):
        return "hard_exclude"
    if (region == "CDS" and prob >= med_prob) or \
            (region != "CDS" and prob >= hard_prob):
        return "manual_review"
    return "low"


def evaluate_bulge_gate(index, locus, guide, chrom, guide_start, strand,
                        gene_ix, by_locus, pfam, cocut_partners=frozenset(),
                        hard_prob=HARD_PROB, med_prob=MED_PROB,
                        fold_min=FOLD_MIN, early_cds=EARLY_CDS_OFFSET):
    """Evaluate one candidate guide against the bulge safety gate.

    Returns dict: gate (pass/review/excluded), max_prob, max_prob_off,
    max_cds_off, n_hits_ge05_off, risk_hits (hard_exclude/manual_review),
    top_hits (top 20 hits by prob, with consequence/fold details).
    """
    from bulge_scan import scan_guide
    from crispr_bulge_model import ensemble_probs

    hits, n_cand = scan_guide(index, locus, "", guide, set(),
                              chrom, int(guide_start) - 1, ensemble_probs)
    risk_hits = []
    all_details = []
    max_all = 0.0
    max_off = 0.0
    max_cds = 0.0
    n_ge05_off = 0
    for h in hits:
        prob = float(h["bulge_prob"])
        fmin = h.get("fold_min")
        fmin = float(fmin) if fmin is not None else prob
        fmax = h.get("fold_max")
        fmax = float(fmax) if fmax is not None else prob
        host = gene_ix.host(h["off_chrom"], h["off_guide_start"])
        region = host_region_of(by_locus, host, h["off_guide_start"])
        is_self = (host == locus)
        is_cocut = (host in cocut_partners) and not is_self
        cut = (h["off_guide_start"] + 16 if h["off_strand"] == "+"
               else h["off_guide_end"] - 16)
        # consequence only matters for at least medium-probability hits
        if prob >= med_prob:
            cons, cds_off, dom = hit_consequence(host, cut, by_locus, pfam,
                                                 early_cds=early_cds)
        else:
            cons, cds_off, dom = "", None, ""
        tier = classify_hit(prob, region, cons, fmin, is_self=is_self,
                            is_cocut=is_cocut, hard_prob=hard_prob,
                            med_prob=med_prob, fold_thr=fold_min)
        max_all = max(max_all, prob)
        if not is_self and not is_cocut:
            max_off = max(max_off, prob)
            if prob >= med_prob:
                n_ge05_off += 1
            if region == "CDS":
                max_cds = max(max_cds, prob)
        d = {
            "tier": tier, "prob": prob, "fold_min": fmin, "fold_max": fmax,
            "bulge_type": h["bulge_type"], "bulge_pos": h["bulge_pos"],
            "mismatches": h["mismatches"], "cfd_bulge": h["cfd_bulge"],
            "off_chrom": h["off_chrom"],
            "off_guide_start": h["off_guide_start"],
            "off_guide_end": h["off_guide_end"],
            "off_strand": h["off_strand"], "off_pam": h["off_pam"],
            "host_locus": host or "", "host_region": region,
            "consequence": cons, "cds_offset": cds_off, "pfam": dom,
            "is_self": is_self, "is_cocut": is_cocut, "_cut": cut,
        }
        all_details.append(d)
        if tier in ("hard_exclude", "manual_review"):
            risk_hits.append(d)
    risk_hits.sort(key=lambda r: -r["prob"])
    top_hits = sorted(all_details, key=lambda r: -r["prob"])[:20]
    for d in top_hits:
        if not d["consequence"] and d["host_locus"]:
            cons, cds_off, dom = hit_consequence(
                d["host_locus"], d["_cut"], by_locus, pfam, early_cds=early_cds)
            d["consequence"], d["cds_offset"], d["pfam"] = cons, cds_off, dom
    for d in all_details:
        d.pop("_cut", None)
    if any(r["tier"] == "hard_exclude" for r in risk_hits):
        gate = "excluded"
    elif risk_hits:
        gate = "review"
    else:
        gate = "pass"
    return {
        "gate": gate,
        "max_prob": round(max_all, 4),
        "max_prob_off": round(max_off, 4),
        "max_cds_off": round(max_cds, 4),
        "n_hits_ge05_off": n_ge05_off,
        "risk_hits": risk_hits,
        "top_hits": top_hits,
        "n_candidates": n_cand,
    }


def host_region_of(by_locus, host, pos):
    if not host:
        return "intergenic"
    from design_targets import host_region
    return host_region(by_locus, host, pos)


def gate_reason(result):
    """One-line human-readable reason for a gate decision."""
    if result["gate"] == "pass":
        return "low risk (no hard_exclude/manual_review hits)"
    hits = result["risk_hits"]
    top = hits[0]
    return (f"{result['gate']}: {top['tier']} {top['bulge_type']} "
            f"b{top['bulge_pos']} mm{top['mismatches']} "
            f"prob={top['prob']} fold_min={top['fold_min']} "
            f"{top['host_locus']} {top['host_region']} {top['consequence']}")
