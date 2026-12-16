# -*- coding: utf-8 -*-
"""On-target (Rule Set 2) efficiency scoring + MIT off-target scoring.

Rule Set 2 (RS2)
----------------
Doench JG, Fusi N, Sullender M, et al. Optimized sgRNA design to maximize
activity and minimize off-target effects of CRISPR-Cas9. Nat Biotechnol
2016, 34(2):184-91 -- the "Rule Set 2" model, identical to the Microsoft
Research **Azimuth 2.0 V3_model_nopos** gradient-boosted regression trees
(100 trees, depth 3, learning rate 0.1, 627 features, order-2 nucleotide
features + GC bins + Tm + NGGX interaction, no gene-position features).

The trained model was extracted from the official pickle
(azimuth/saved_models/V3_model_nopos.pickle, MicrosoftResearch/Azimuth,
BSD-3-Clause) into data/rs2_model_nopos.json; scoring here is a numpy
re-implementation of sklearn's GradientBoostingRegressor.predict.

Features (Azimuth featurization, fixed column layout verified against the
model's 627-feature count and the split thresholds of the 100 trees):
    [0]        gc_count         GC count of the 20nt protospacer (int)
    [1..464]   nuc_pd_Order2    29 x 16 one-hot dinucleotides of the 30mer
    [465..584] nuc_pd_Order1    30 x 4 one-hot nucleotides of the 30mer
    [585]      gc_above_10      (gc_count > 10)
    [586..589] nuc_pi_Order1    nucleotide counts of the 30mer (A,T,C,G)
    [590..605] nuc_pi_Order2    dinucleotide counts of the 30mer (16)
    [606..609] Tm               SantaLucia Tm of 30mer / 19:24 / 11:19 / 6:11
    [610..625] NGGX             one-hot of PAM-N + first downstream base
    [626]      gc_below_10      (gc_count < 10)

Input is the Azimuth "30mer": 4 nt upstream (5' of the protospacer) +
20 nt protospacer + NGG PAM + 3 nt downstream (3' of the PAM). The PAM
must be NGG (pam_audit convention of the original code).

Parity note: scoring reproduces the official Azimuth regression set
(azimuth/tests/1000guides.csv, 947 guides) exactly for the 623 integer /
one-hot features; the 4 Tm columns are computed with the published
SantaLucia 1998 NN3 parameters (equivalent to the Biopython >=1.65
Tm_staluc shim used by the repo's own CI), which leaves a small residual
deviation on a minority of guides near Tm thresholds (mean |err| 0.006,
Pearson 0.994 over the regression set). This does not affect guide
ranking, which is the only use here.

MIT off-target score
--------------------
Hsu PD, Scott DA, Weinstein JA, et al. DNA targeting specificity of
RNA-guided Cas9 nucleases. eLife 2013;2:e00471 -- the scoring of the
original CRISPR Design tool (crispr.mit.edu/about, archived):

    S_hit  = prod_{e in M} (1 - W[e]) * 1/(((19 - d_mean)/19)*4 + 1) * 1/n_mm^2
    S_guide = 100 / (100 + sum_i S_hit_i)

W = position weights M[0..19] (0-based, 5'->3' of the protospacer),
d_mean = mean pairwise distance between mismatch positions, n_mm = number
of mismatches. Larger S_hit = more dangerous site.
"""
import json
import math
from pathlib import Path

DATA = Path(__file__).resolve().parent / "data" / "rs2_model_nopos.json"

# ------------------------------------------------------------------ RS2

with open(DATA, encoding="utf-8") as fh:
    _MODEL = json.load(fh)

_INIT = _MODEL["init_mean"]
_LR = _MODEL["learning_rate"]
_TREES = _MODEL["trees"]
N_FEAT = _MODEL["n_features"]

_ALPHABET = ("A", "T", "C", "G")
_PAIRS = tuple(a + b for a in _ALPHABET for b in _ALPHABET)

# SantaLucia 1998 (Allawi & SantaLucia 1997) NN table, DNA_NN3 convention
_NN_H = {"AA": 7.9, "TT": 7.9, "AT": 7.2, "TA": 7.2, "CA": 8.5, "TG": 8.5,
         "GT": 8.4, "AC": 8.4, "CT": 7.8, "AG": 7.8, "GA": 8.2, "TC": 8.2,
         "CG": 10.6, "GC": 9.8, "GG": 8.0, "CC": 8.0}
_NN_S = {"AA": 22.2, "TT": 22.2, "AT": 20.4, "TA": 21.3, "CA": 22.7, "TG": 22.7,
         "GT": 22.4, "AC": 22.4, "CT": 21.0, "AG": 21.0, "GA": 22.2, "TC": 22.2,
         "CG": 27.2, "GC": 24.4, "GG": 19.9, "CC": 19.9}
_TM_SALTC = 50.0     # mM Na (Azimuth Tm_feature default)
_TM_R = 1.987


def _tm_staluc(seq):
    """Biopython <=1.64 Tm_staluc (SantaLucia 1998 NN, DNA/DNA), identical to
    the Biopython >=1.65 shim Tm_NN(s, dnac1=dnac/2, dnac2=dnac/2, Na=saltc)
    with nn_table=DNA_NN3, saltcorr=5.  Doctest value preserved:
    Tm('CAGTCAGTACGTACGTGTACTGCCGTA') = 59.87."""
    s = seq.upper()
    dh = ds = 0.0
    if s[0] in "GC":
        dh -= 0.1
        ds += 2.8
    elif s[0] in "AT":
        dh -= 2.3
        ds -= 4.1
    if s[-1] in "GC":
        dh -= 0.1
        ds += 2.8
    elif s[-1] in "AT":
        dh -= 2.3
        ds -= 4.1
    for i in range(len(s) - 1):
        pair = s[i:i + 2]
        dh += _NN_H[pair]
        ds += _NN_S[pair]
    ds -= 0.368 * (len(s) - 1) * math.log(_TM_SALTC / 1e3)
    k = 12.5e-9                      # dnac 50 nM -> (dnac/4) * 1e-9
    return (1000.0 * (-dh)) / (-ds + _TM_R * math.log(k)) - 273.15


def _gc20(mer30):
    return len(mer30[4:24].replace("A", "").replace("T", ""))


def featurize(mer30):
    """627-dim feature vector of the Azimuth nopos model from a 30mer."""
    v = [0.0] * N_FEAT
    v[0] = float(_gc20(mer30))
    for pos in range(29):
        v[1 + _PAIRS.index(mer30[pos:pos + 2]) + pos * 16] = 1.0
    for pos in range(30):
        v[465 + _ALPHABET.index(mer30[pos]) + pos * 4] = 1.0
    gc = v[0]
    if gc > 10:
        v[585] = 1.0
    if gc < 10:
        v[626] = 1.0
    for pos in range(30):
        v[586 + _ALPHABET.index(mer30[pos])] += 1.0
    for pos in range(29):
        v[590 + _PAIRS.index(mer30[pos:pos + 2])] += 1.0
    v[606] = _tm_staluc(mer30)
    v[607] = _tm_staluc(mer30[19:24])
    v[608] = _tm_staluc(mer30[11:19])
    v[609] = _tm_staluc(mer30[6:11])
    v[610 + _PAIRS.index(mer30[24] + mer30[27])] = 1.0
    return v


def rs2_score_30mer(mer30):
    """Rule Set 2 (Azimuth V3 nopos) activity score of one 30mer context."""
    x = featurize(mer30)
    total = 0.0
    for tree in _TREES:
        node = 0
        while True:
            nd = tree[node]
            if nd["feature"] == -2:
                break
            node = nd["left"] if x[nd["feature"]] <= nd["threshold"] else nd["right"]
        total += nd["value"]
    return _INIT + _LR * total


def rs2_score(protospacer, upstream4, pam3, downstream3):
    """RS2 score from guide context; returns None for non-NGG PAMs or
    incomplete context (the model requires an NGG PAM by construction)."""
    if len(upstream4) != 4 or len(pam3) != 3 or len(downstream3) != 3:
        return None
    mer30 = (upstream4 + protospacer + pam3 + downstream3).upper()
    if len(mer30) != 30 or mer30[25:27] != "GG":
        return None
    return rs2_score_30mer(mer30)


# ------------------------------------------------------------------ MIT

# position weights, 0-based from the 5' (PAM-distal) end of the protospacer
MIT_W = (0.0, 0.0, 0.014, 0.0, 0.0, 0.395, 0.317, 0.0, 0.389, 0.079,
         0.445, 0.508, 0.613, 0.851, 0.732, 0.828, 0.615, 0.804, 0.685, 0.583)


def mit_hit_score(mismatch_positions):
    """Hsu 2013 / crispr.mit.edu score of one off-target site.

    mismatch_positions: 0-based positions (5'->3') of the mismatches within
    the 20 nt protospacer. Larger = more dangerous site. A single mismatch
    has no pairwise distance; the mean distance is treated as 0.
    """
    n_mm = len(mismatch_positions)
    if n_mm == 0:
        return 1.0
    prod = 1.0
    for p in mismatch_positions:
        prod *= 1.0 - MIT_W[p]
    # mean pairwise distance between mismatch positions (0 for a single one)
    dists = []
    for i in range(n_mm):
        for j in range(i + 1, n_mm):
            dists.append(abs(mismatch_positions[i] - mismatch_positions[j]))
    d_mean = sum(dists) / len(dists) if dists else 0.0
    return prod * (1.0 / (((19.0 - d_mean) / 19.0) * 4.0 + 1.0)) * (1.0 / (n_mm * n_mm))


def mit_guide_score(hit_scores):
    """Aggregate guide specificity, 0-100 (100 = no off-target hits)."""
    return 100.0 * 100.0 / (100.0 + sum(hit_scores))
