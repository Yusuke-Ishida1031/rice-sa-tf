# -*- coding: utf-8 -*-
"""sgRNA target enumeration and scoring for the pYLCRISPR/Cas9 system.

Design rules follow Zeng DC et al. 2018 (Sci Sin Vitae protocol) and the
published behavior of the CRISPR-GE targetDesign tool (Xie X et al. 2017):

- SpCas9: 20 nt protospacer + NGG PAM, both strands;
- bad-site marks (same tiers as CRISPR-GE):
    poly-T  in protospacer: 4-5 x T -> "!", >5 -> "!!!"
    GC: <=20 -> "!!", 20<GC<=25 -> "!", GC>=80 -> "!"
    pairing with the sgRNA scaffold: longest contiguous antisense match of
        exactly 8 nt -> "!", >=9 nt -> "!!"
- off-target risk: Doench 2016 CFD, sites with max score > 0.6 are
  discouraged (CRISPR-GE web tooltip), > 0.7 additionally flagged;
- beyond CRISPR-GE: Pfam-domain-aware placement score and isoform-coverage
  checks so the KO breaks the DNA-binding domain of every isoform.

All coordinates are 1-based inclusive on the chromosome strand of the gene.
"""
from constants import SGRNA_PAIR_REFS, PROMOTER_START_BASE
from reference import revcomp

PAM = "NGG"
GUIDE_LEN = 20


# ------------------------------------------------------------------ helpers
def longest_common(a, b):
    """Longest common substring length of a and b (linear-time via DP is
    unnecessary here: strings <= ~100 nt, use a suffix-set walk)."""
    best, m = 0, len(b)
    for i in range(len(a)):
        for k in range(min(len(a) - i, m), best, -1):
            if a[i:i + k] in b:
                best = k
                break
        if best >= len(a) - i:
            break
    return best


def scaffold_pair_maxlen(protospacer):
    """Longest contiguous antisense pairing between the protospacer and any
    sgRNA reference sequence (>=1); mirrors the CRISPR-GE check."""
    best = 0
    for ref in SGRNA_PAIR_REFS:
        # protospacer pairs the scaffold when its reverse complement occurs
        # in the scaffold (or itself occurs in the scaffold RC - identical)
        best = max(best, longest_common(revcomp(protospacer), ref))
    return best


def polyt_len(seq):
    best, cur = 0, 0
    for ch in seq:
        cur = cur + 1 if ch == "T" else 0
        best = max(best, cur)
    return best


def bad_marks(gc_pct, polyt, pair_len):
    """CRISPR-GE bad-site markers ('', '!', '!!', '!!!')."""
    s = ""
    if polyt == 4 or polyt == 5:
        s += "!"
    elif polyt > 5:
        s += "!!!"
    if gc_pct <= 20:
        s += "!!"
    elif gc_pct <= 25:
        s += "!"
    elif gc_pct >= 80:
        s += "!"
    if pair_len == 8:
        s += "!"
    elif pair_len >= 9:
        s += "!!"
    return "!!!" if len(s) > 3 else (s or "")


# ------------------------------------------------------------- enumeration
def enumerate_targets(seq, offset=0):
    """Yield candidate targets on both strands of a genomic substring.

    seq:   uppercase genomic sequence (region of interest)
    offset: 0-based genomic coordinate of seq[0]; use 0 for standalone
            fragments (then guide_start == index + 1)
    yields dicts with genomic coordinates and protospacer/PAM strings.
    """
    n = len(seq)
    comp = revcomp(seq)
    for i in range(n - GUIDE_LEN - 3 + 1):
        # forward strand: guide at seq[i:i+20], PAM seq[i+20:i+23] = N G G
        pam_f = seq[i + 20:i + 23]
        if len(pam_f) == 3 and pam_f[1] == "G" and pam_f[2] == "G":
            yield {
                "strand": "+",
                "pam_start": offset + i + 20 + 1,
                "guide_start": offset + i + 1,
                "guide_end": offset + i + 20,
                "protospacer": seq[i:i + 20],
                "pam": pam_f,
            }
        # reverse strand: PAM CCN at seq[i:i+3], guide = RC(seq[i+3:i+23])
        pam_r_pos = seq[i:i + 3]
        if len(pam_r_pos) == 3 and pam_r_pos[0] == "C" and pam_r_pos[1] == "C":
            guide = revcomp(seq[i + 3:i + 23])
            yield {
                "strand": "-",
                "pam_start": offset + i + 1,
                "guide_start": offset + i + 4,    # 1-based guide 5' end
                "guide_end": offset + i + 23,     # 1-based guide 3' end
                "protospacer": guide,
                "pam": revcomp(pam_r_pos),
            }


def score_target(t):
    """Attach GC / polyT / scaffold pairing / bad marks to a target dict."""
    ps = t["protospacer"]
    gc = (ps.count("G") + ps.count("C")) * 100.0 / len(ps)
    polyt = polyt_len(ps)
    pair = scaffold_pair_maxlen(ps)
    t["gc_pct"] = round(gc, 1)
    t["polyt"] = polyt
    t["pair_len"] = pair
    t["bad_mark"] = bad_marks(gc, polyt, pair)
    t["start_base_rule"] = "unassigned"
    promoter = t.get("promoter")
    if promoter:
        want = PROMOTER_START_BASE.get(promoter, "")
        t["start_base_rule"] = "ok" if ps[0] == want else "mismatch"
    return t
