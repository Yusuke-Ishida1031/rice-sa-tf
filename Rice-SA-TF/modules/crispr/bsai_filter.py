# -*- coding: utf-8 -*-
"""Internal BsaI-site hard filter for gRNA expression cassettes
(vfinal3_revision1 P0 fix).

BsaI recognition site: GGTCTC (top strand) == GAGACC (bottom strand = reverse
complement of GGTCTC).  The pYLCRISPR/Cas9-MH/B Golden Gate assembly cuts at
BsaI sites, so a BsaI site inside the final expressed/assembled target
sequence destroys the construct.  vfinal3_revision1 promotes this check to a
Phase A hard filter: any candidate whose protospacer, expressed spacer (19-nt
rule-ok / 20-nt mismatch variant, per the project spacer rule in
primer_design.method1_adapter / vfinal3_inclusion_reconciliation) or assembled
expression cassette contains GGTCTC or GAGACC is excluded from the selectable
pool.

Checked regions per candidate:
- protospacer20   full 20-nt protospacer (superset of both spacer variants
                  and of the transcribed guide);
- spacer19        ps[1:] -- expressed spacer when start_base_rule == "ok"
                  (promoter supplies ps[0] as the +1 transcript base);
- spacer20        full ps -- expressed spacer when start_base_rule != "ok";
- per promoter P in PROMOTER_CYCLE (cassette order is decided in Phase B, so
  the candidate must be clean under every promoter assignment):
  - junction_P    METHOD2_PREFIX17[P][-5:] + spacer(P): BsaI sites forming
                  across the promoter|spacer boundary;
  - cassette_P    spacer(P) + SGRNA_SCAFFOLD_76 + SGRNA_TERMINATOR:
                  spacer-internal sites and spacer|scaffold /
                  scaffold|terminator boundary sites.

Sites lying entirely inside the promoter prefix or inside the scaffold /
terminator are vector constants (verified site-free) and are not candidate
properties; the junction/cassette strings therefore only flag sites that
involve candidate-derived sequence.  The promoter|spacer junction check is a
conservative completeness guard: under the current spacer rule a junction
site always coincides with a protospacer-level site, but the check keeps the
filter correct if the construct rules ever change.
"""
from constants import (
    METHOD2_PREFIX17, PROMOTER_CYCLE, PROMOTER_START_BASE,
    SGRNA_SCAFFOLD_76, SGRNA_TERMINATOR,
)

BSAI_FWD = "GGTCTC"
BSAI_REV = "GAGACC"            # reverse complement of GGTCTC
_COMP = {"A": "T", "C": "G", "G": "C", "T": "A", "N": "N"}


def revcomp(seq):
    return "".join(_COMP.get(c, "N") for c in reversed(seq))


assert revcomp(BSAI_FWD) == BSAI_REV


def find_sites(seq):
    """All BsaI occurrences (both directions) in `seq`.

    Returns [(pos0, direction, match)] with direction "fwd" (GGTCTC) or
    "rev" (GAGACC).  Overlapping occurrences are all reported.
    """
    out = []
    for i in range(0, max(0, len(seq) - 5)):
        w = seq[i:i + 6]
        if w == BSAI_FWD:
            out.append((i, "fwd", w))
        elif w == BSAI_REV:
            out.append((i, "rev", w))
    return out


def spacer_of(promoter, protospacer):
    """Expressed spacer per the project construct rule: 19-nt ps[1:] when the
    protospacer's first base matches the promoter transcription start base
    (U3 -> A, U6 -> G), else the full 20-nt protospacer."""
    want = PROMOTER_START_BASE.get(promoter, "")
    return protospacer[1:] if protospacer[:1] == want and want else protospacer


def region_sequences(protospacer):
    """Ordered [(region_name, seq)] strings checked for internal BsaI sites."""
    ps = protospacer
    regions = [("protospacer20", ps), ("spacer19", ps[1:]), ("spacer20", ps)]
    for prom in PROMOTER_CYCLE:
        sp = spacer_of(prom, ps)
        regions.append((f"junction_{prom}", METHOD2_PREFIX17[prom][-5:] + sp))
        regions.append((f"cassette_{prom}",
                        sp + SGRNA_SCAFFOLD_76 + SGRNA_TERMINATOR))
    return regions


def check_candidate(protospacer):
    """Full BsaI audit of one candidate protospacer.

    Returns dict:
      ps_n_sites   total BsaI sites inside the 20-nt protospacer
      ps_fwd_n     GGTCTC occurrences in the protospacer
      ps_rev_n     GAGACC occurrences in the protospacer
      hit          none | fwd | rev | multi | other_region
                   (other_region = clean protospacer but a junction/cassette
                   region carries a site; excluded either way)
      n_regions_hit number of checked regions containing >= 1 site
      regions_hit  comma-separated region names
      desc         human-readable, traceable elimination reason
      excluded     True when the candidate must not enter the formal pool
    """
    ps = protospacer
    ps_sites = find_sites(ps)
    ps_fwd_n = sum(1 for _p, d, _m in ps_sites if d == "fwd")
    ps_rev_n = sum(1 for _p, d, _m in ps_sites if d == "rev")
    regions_hit, other_hit = [], False
    detail = []
    for name, seq in region_sequences(ps):
        sites = find_sites(seq)
        if not sites:
            continue
        regions_hit.append(name)
        if not name.startswith("protospacer"):
            other_hit = True
        detail.append(f"{name}:" + ",".join(
            f"{d}@{p}({m})" for p, d, m in sites))
    if ps_fwd_n + ps_rev_n >= 2:
        hit = "multi"
    elif ps_fwd_n:
        hit = "fwd"
    elif ps_rev_n:
        hit = "rev"
    elif other_hit:
        hit = "other_region"
    else:
        hit = "none"
    if ps_sites:
        desc = "protospacer20:" + ",".join(
            f"{d}@{p}({m})" for p, d, m in ps_sites)
    elif other_hit:
        desc = "protospacer clean; BsaI site formed with adjacent cassette sequence"
    else:
        desc = ""
    if regions_hit:
        desc += ("; " if desc else "") + "regions_hit=" + ",".join(regions_hit)
    return {
        "ps_n_sites": len(ps_sites),
        "ps_fwd_n": ps_fwd_n,
        "ps_rev_n": ps_rev_n,
        "hit": hit,
        "n_regions_hit": len(regions_hit),
        "regions_hit": ",".join(regions_hit),
        "desc": desc,
        "excluded": bool(regions_hit),
    }
