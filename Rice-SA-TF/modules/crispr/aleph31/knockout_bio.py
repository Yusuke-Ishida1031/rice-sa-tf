# -*- coding: utf-8 -*-
"""Next-generation CRISPR-Cas9 knockout biophysics & rice biology engine (V2).

Integrates peer-reviewed methods from 1995-2025 CRISPR and plant/rice literature:
1. True antiparallel DNA nearest-neighbor thermodynamics (SantaLucia 1998;
   SantaLucia & Hicks 2004 DNA_NN4; von Ahsen 2001 / SantaLucia 1998 salt
   correction for Tm, PCR-strength hairpin stems, full-length 3'-anchored
   dimers, and DNA:DNA duplex opening energy).
2. Sugimoto et al. (1995 Biochemistry 34:11211-11216) 16-dinucleotide RNA:DNA
   hybrid nearest-neighbor thermodynamics & Alkan et al. (2018 CRISPRoff) /
   Xiang et al. (2021 CRISPRon) net R-loop free energy model.
3. Exact Zuker-style Turner 2004 RNA MFE secondary structure folding (with G-U
   wobble pairs, authentic GNRA/UNCG/CUUG tetraloops, Turner-2004 internal
   loop AU/GU penalties & 1x1/1x2/2x2 mismatch costs, Turner-2004 multibranch
   parameters a=9.3/b=0.0/c=-0.9, and Pol III 3'-UUUU terminator tail).
4. Rule Set 3 (DeWeirdt et al. 2022 Nat Commun) WT-tracrRNA (GTTTT) junction
   scoring, exact Graf et al. (2019 Cell Reports) TT/GCC motifs without
   hierarchical double-stacking, local nucleosome-avoidance / bendability, and
   R-loop balance.
5. Repair-outcome & frameshift prediction combining strict cross-break Bae et
   al. (2014 Nat Methods) MMEJ + d=1 homopolymer deletion + 16-dinucleotide
   (-4, -3) SpCas9 +1 templated insertion kinetics (Shen 2018; Allen 2019
   FORECasT; Chen 2019 Lindel; Molla & Yang 2020 rice callus kinetics).
6. Protein-space merged domains (all.pfam + all.interpro), multi-family core
   DNA-contact motifs, plant NMD with native 3'-UTR length + 3'-UTR introns +
   stop-readthrough handling (Kalyna 2012; Shaul 2015), pre-domain & inter-
   domain monocot Kozak (ATGGC) alt-ATG escape analysis, exact 0-based
   inter-base dual-guide excision synergy, and RAP-DB 2026 / Ensembl 57 /
   PRJDB13649 isoform concordance (`RiceIsoformConcordance`).
"""
from __future__ import annotations

import csv
import gzip
import math
import re
from functools import lru_cache
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Sequence, Set, Tuple

import numpy as np

from constants import (
    DIAG_SITES,
    METHOD2_PREFIX17,
    PROMOTER_START_BASE,
    SGRNA_SCAFFOLD_76,
    SGRNA_TERMINATOR,
)
from reference import ROOT, Transcript, revcomp

INTERPRO = ROOT / "database" / "annotation" / "all.interpro"
RAP_MSU_DEFAULT = ROOT / "database" / "annotation" / "rapdb" / "RAP-MSU_2026-02-05.txt.gz"
RAP_GTF_DEFAULT = (
    ROOT / "database" / "annotation" / "rapdb"
    / "IRGSP-1.0_representative_transcript_exon_2026-02-05.gtf.gz"
)
ENSEMBL_GFF3_DEFAULT = ROOT / "database" / "annotation" / "Oryza_sativa.IRGSP-1.0.57.gff3.gz"
PRJDB13649_CSV_DEFAULT = (
    ROOT / "database" / "expression" / "PRJDB13649" / "source"
    / "PRJDB13649_transcript_count_matrix.csv"
)

# =============================================================================
# 1. DNA Nearest-Neighbor Thermodynamics (SantaLucia 1998 / 2004 DNA_NN4)
# =============================================================================

# SantaLucia & Hicks (2004, Annu Rev Biophys Biomol Struct 33:415-440; DNA_NN4)
# (dH kcal/mol, dS cal/(mol*K)) at 1 M NaCl
_DNA_NN: Dict[str, Tuple[float, float]] = {
    "AA": (-7.6, -21.3), "TT": (-7.6, -21.3),
    "AT": (-7.2, -20.4), "TA": (-7.2, -21.3),
    "CA": (-8.5, -22.7), "TG": (-8.5, -22.7),
    "GT": (-8.4, -22.4), "AC": (-8.4, -22.4),
    "CT": (-7.8, -21.0), "AG": (-7.8, -21.0),
    "GA": (-8.2, -22.2), "TC": (-8.2, -22.2),
    "CG": (-10.6, -27.2),
    "GC": (-9.8, -24.4),
    "GG": (-8.0, -19.9), "CC": (-8.0, -19.9),
}
_R_GAS = 1.987e-3  # kcal / (mol K)
_T37 = 310.15      # 37 deg C in K

# Standard PCR monovalent-equivalent Na+ (50 mM Na+, 1.5 mM Mg2+, 0.2 mM dNTPs)
# von Ahsen et al. (2001): [Na_eq] = 50 + 120 * sqrt(1.5 - 0.2) = 186.82 mM (~0.187 M)
_PCR_NA_EQ = (50.0 + 120.0 * math.sqrt(max(0.0, 1.5 - 0.2))) * 1e-3

# SantaLucia & Hicks 2004 DNA hairpin loop initiation dG_37 (kcal/mol)
_DNA_HAIRPIN_LOOP = {
    3: 5.4, 4: 5.6, 5: 5.7, 6: 5.4, 7: 6.0, 8: 5.5, 9: 6.4, 10: 6.5,
}
_COMP = {"A": "T", "T": "A", "C": "G", "G": "C"}


def _dna_hairpin_loop_dg(loop_len: int) -> float:
    if loop_len < 3:
        return 99.0
    if loop_len in _DNA_HAIRPIN_LOOP:
        return _DNA_HAIRPIN_LOOP[loop_len]
    return 6.5 + 2.44 * _R_GAS * _T37 * math.log(loop_len / 10.0)


def dna_nn_tm(seq: str, ct_uM: float = 0.25, na_mM: float = 50.0,
              mg_mM: float = 1.5, dntp_mM: float = 0.2) -> float:
    """Nearest-neighbor Tm (deg C) in standard PCR buffer using SantaLucia &
    Hicks (2004, DNA_NN4) enthalpy/entropy with exact SantaLucia (1998)
    entropic salt correction and von Ahsen (2001) free-Mg2+ monovalent
    equivalent (`dS += 0.368 * (N - 1) * ln(na_eq)`).

    Properly handles self-complementary (palindromic) oligos using `ln(ct)`
    and symmetry entropy penalty `-1.4 cal/(mol*K)` instead of `ln(ct / 4)`.
    Matches Biopython `Tm_NN(..., nn_table=DNA_NN4, Na=50, Mg=1.5, dNTPs=0.2)`
    within <= 0.01 C at matching oligo concentration (and <= 1.0 C vs Owczarzy
    2008 across 20-35 nt primers).
    """
    s = seq.upper()
    n = len(s)
    if n < 2:
        return 0.0
    dH = 0.2
    dS = -5.7
    for i in range(n - 1):
        pair = s[i:i + 2]
        if pair not in _DNA_NN:
            return 0.0
        h, ent = _DNA_NN[pair]
        dH += h
        dS += ent
    for base in (s[0], s[-1]):
        if base in "AT":
            dH += 2.2
            dS += 6.9
    is_selfcomp = (s == revcomp(s))
    if is_selfcomp:
        dS -= 1.4
    ct = max(ct_uM, 1e-6) * 1e-6
    k_conc = ct if is_selfcomp else (ct / 4.0)
    free_mg = max(0.0, mg_mM - dntp_mM)
    na_eq_mM = max(1e-6, na_mM + 120.0 * math.sqrt(free_mg))
    na_eq = na_eq_mM * 1e-3
    # SantaLucia (1998 PNAS 95:1460-1465) entropic salt correction
    dS += 0.368 * (n - 1) * math.log(na_eq)
    tm = (dH * 1000.0) / (dS + 1.987 * math.log(k_conc)) - 273.15
    return round(tm, 2)


def _dna_stem_dg(strand53: str, na_eq: float = _PCR_NA_EQ) -> float:
    """dG_37 (kcal/mol) of a perfectly matched antiparallel DNA stem of >=2 bp,
    salt-corrected to PCR ionic strength (`na_eq ~ 0.187 M` by default) via
    SantaLucia (1998) `dS += 0.368 * (n - 1) * ln(na_eq)`."""
    n = len(strand53)
    if n < 2:
        return 0.0
    dH = 0.0
    dS = 0.0
    for i in range(n - 1):
        pair = strand53[i:i + 2]
        h, ent = _DNA_NN.get(pair, (0.0, 0.0))
        dH += h
        dS += ent
    # terminal AT penalties
    if strand53[0] in "AT":
        dH += 2.2
        dS += 6.9
    if strand53[-1] in "AT":
        dH += 2.2
        dS += 6.9
    if na_eq > 0.0 and na_eq != 1.0:
        dS += 0.368 * (n - 1) * math.log(na_eq)
    return dH - _T37 * (dS / 1000.0)


def dna_duplex_dg(seq: str, na_eq: float = 1.0) -> float:
    """SantaLucia & Hicks (2004, DNA_NN4) intermolecular DNA:DNA duplex free
    energy dG_37 (kcal/mol) at 37 C (default 1 M NaCl for consistency with
    Sugimoto 1995 RNA:DNA hybrids and Alkan 2018 CRISPRoff R-loop opening)."""
    s = seq.upper()
    n = len(s)
    if n < 2:
        return 0.0
    dH = 0.2
    dS = -5.7
    for i in range(n - 1):
        pair = s[i:i + 2]
        if pair not in _DNA_NN:
            return 0.0
        h, ent = _DNA_NN[pair]
        dH += h
        dS += ent
    for base in (s[0], s[-1]):
        if base in "AT":
            dH += 2.2
            dS += 6.9
    if s == revcomp(s):
        dS -= 1.4
    if na_eq > 0.0 and na_eq != 1.0:
        dS += 0.368 * (n - 1) * math.log(na_eq)
    return round(dH - _T37 * (dS / 1000.0), 4)


@lru_cache(maxsize=200000)
def dna_antiparallel_hairpin(seq: str, min_loop: int = 3) -> Tuple[int, float]:
    """True antiparallel DNA hairpin (max_stem_bp, min_dG_kcal_at_37C).

    Pairs 5'->3' positions (i, i+1, ..., i+k-1) against 3'->5' positions
    (j, j-1, ..., j-k+1) with loop length (j - k + 1) - (i + k - 1) - 1 >= min_loop.
    Uses PCR-strength salt-corrected `_dna_stem_dg`.
    """
    s = seq.upper()
    n = len(s)
    best_stem = 0
    best_dg = 0.0
    for i in range(n):
        for j in range(i + min_loop + 1, n):
            # only start at maximal outer boundary (avoid redundant sub-stems)
            if i > 0 and j + 1 < n and _COMP.get(s[i - 1]) == s[j + 1]:
                continue
            k = 0
            while (i + k) + min_loop < (j - k) and _COMP.get(s[i + k]) == s[j - k]:
                k += 1
            if k >= 2:
                if k > best_stem:
                    best_stem = k
                # check loop energies for stem lengths 2..k
                for m in range(2, k + 1):
                    loop_len = (j - m + 1) - (i + m - 1) - 1
                    if loop_len < min_loop:
                        break
                    dg = _dna_stem_dg(s[i:i + m]) + _dna_hairpin_loop_dg(loop_len)
                    if dg < best_dg:
                        best_dg = dg
    return best_stem, round(best_dg, 2)


def dna_3p_dimer(a: str, b: str, window: int = 10) -> Tuple[int, float]:
    """True antiparallel 3'-anchored DNA dimer (max_3p_run, min_3p_dG_kcal).

    Aligns FULL 5'->3' strand `a` against FULL 3'<-5' strand `b` (`b[::-1]`)
    without truncating either oligo, detecting 3'-to-5' heterodimers and
    homodimers across the entire primer length whenever a contiguous
    Watson-Crick duplex run reaches within 1 nt of the 3' end of `a` OR `b`.
    `window` is retained in the signature for backward compatibility.
    """
    _ = window  # retained for backward compatibility; full-length alignment used
    ta = a.upper()
    tb = b.upper()
    rb = tb[::-1]  # rb[0] is 3' terminal base of b; rb[1] is 1 nt from 3' end
    na, nb = len(ta), len(rb)
    if na == 0 or nb == 0:
        return 0, 0.0
    best_run = 0
    best_dg = 0.0
    for off in range(-na + 1, nb):
        i = max(0, -off)
        lim = min(na, nb - off)
        while i < lim:
            if _COMP.get(ta[i]) != rb[i + off]:
                i += 1
                continue
            start_i = i
            while i < lim and _COMP.get(ta[i]) == rb[i + off]:
                i += 1
            run_len = i - start_i
            # Run reaches within 1 nt of 3' end of a (index na-1 or na-2)
            # OR within 1 nt of 3' end of b (rb index 0 or 1).
            involves_a3p = (i >= na - 1)
            involves_b3p = (start_i + off <= 1)
            if involves_a3p or involves_b3p:
                if run_len > best_run:
                    best_run = run_len
                if run_len >= 2:
                    # Intermolecular initiation dG_37 = +1.96 kcal/mol (SantaLucia 1998)
                    dg = 1.96 + _dna_stem_dg(ta[start_i:i])
                    if dg < best_dg:
                        best_dg = dg
    return best_run, round(best_dg, 2)


# =============================================================================
# 1b. Sugimoto (1995) RNA:DNA Hybrid & CRISPRon/CRISPRoff Net R-Loop Energy
# =============================================================================

# Sugimoto et al. (1995, Biochemistry 34:11211-11216, Table 2) at 1 M NaCl, 37 C.
# Keyed by 5'->3' RNA dinucleotide (rX1rX2 paired against 3'->5' target DNA dY1dY2).
# Values are (dH kcal/mol, dS cal/(mol*K)).
_RNA_DNA_NN: Dict[str, Tuple[float, float]] = {
    "AA": (-7.8, -21.9),   # rAA/dTT: dG37 = -1.01
    "AC": (-5.9, -12.3),   # rAC/dTG: dG37 = -2.09
    "AG": (-9.1, -23.5),   # rAG/dTC: dG37 = -1.81
    "AU": (-8.3, -23.9),   # rAU/dTA: dG37 = -0.89
    "CA": (-9.0, -26.1),   # rCA/dGT: dG37 = -0.91
    "CC": (-9.3, -23.2),   # rCC/dGG: dG37 = -2.10
    "CG": (-16.3, -47.1),  # rCG/dGC: dG37 = -1.69
    "CU": (-7.0, -19.7),   # rCU/dGA: dG37 = -0.89
    "GA": (-5.5, -13.5),   # rGA/dCT: dG37 = -1.31
    "GC": (-8.0, -17.1),   # rGC/dCG: dG37 = -2.70
    "GG": (-12.8, -31.9),  # rGG/dCC: dG37 = -2.91
    "GU": (-7.8, -21.6),   # rGU/dCA: dG37 = -1.10
    "UA": (-7.8, -23.2),   # rUA/dAT: dG37 = -0.60
    "UC": (-8.6, -22.9),   # rUC/dAG: dG37 = -1.50
    "UG": (-10.4, -28.4),  # rUG/dAC: dG37 = -1.59
    "UU": (-11.5, -36.4),  # rUU/dAA: dG37 = -0.21
}
# Sugimoto (1995) initiation: dH = +1.9 kcal/mol, dS = -3.9 cal/(mol*K) -> dG37 = +3.11 kcal/mol
_RNA_DNA_INIT_DH = 1.9
_RNA_DNA_INIT_DS = -3.9


def _sugimoto_rna_dna_dg(rna53: str) -> float:
    """Sugimoto (1995) RNA:DNA hybrid duplex free energy dG_37 (kcal/mol)."""
    r = rna53.upper().replace("T", "U")
    if len(r) < 2:
        return 0.0
    dH = _RNA_DNA_INIT_DH
    dS = _RNA_DNA_INIT_DS
    for i in range(len(r) - 1):
        pair = r[i:i + 2]
        if pair not in _RNA_DNA_NN:
            return 0.0
        h, ent = _RNA_DNA_NN[pair]
        dH += h
        dS += ent
    return dH - _T37 * (dS / 1000.0)


@lru_cache(maxsize=65536)
def rna_dna_hybrid_dg(protospacer: str) -> dict:
    """Sugimoto (1995) RNA:DNA hybrid & Alkan (2018) CRISPRoff net R-loop profile.

    Computes:
    - `dg_hybrid_20`: RNA(protospacer 5'->3', T->U) : DNA(target 3'->5') hybrid dG_37
    - `dg_hybrid_seed8`: PAM-proximal 8-nt seed RNA:DNA hybrid dG_37
    - `dg_dna_open_20`: SantaLucia (2004) DNA:DNA target duplex dG_37 (negative)
    - `dg_rloop_net`: `dg_hybrid_20 - 0.81 * dg_dna_open_20` (Alkan 2018 weighting)
    - `rloop_score`: normalized score in [0, 1] peaking at optimal intermediate
      R-loop stability with strong seed zippering while penalizing ultra-weak
      U/AT-rich hybrids and excessively sticky slow-release extremes.
    """
    ps = protospacer.upper()
    seed8 = ps[-8:] if len(ps) >= 8 else ps
    dg_h20 = _sugimoto_rna_dna_dg(ps)
    dg_s8 = _sugimoto_rna_dna_dg(seed8)
    dg_d20 = dna_duplex_dg(ps, na_eq=1.0)
    dg_net = dg_h20 - 0.81 * dg_d20

    # Optimal intermediate net R-loop energy: [-9.5, -3.0] kcal/mol
    if -9.5 <= dg_net <= -3.0:
        s_net = 1.0
    elif dg_net > -3.0:
        s_net = max(0.0, 1.0 - (dg_net - (-3.0)) / 8.0)
    else:
        s_net = max(0.10, 1.0 - (-9.5 - dg_net) / 14.0)

    # Strong PAM-proximal seed hybridization: [-11.5, -6.5] kcal/mol (Corsi 2022)
    if -11.5 <= dg_s8 <= -6.5:
        s_seed = 1.0
    elif dg_s8 > -6.5:
        s_seed = max(0.0, 1.0 - (dg_s8 - (-6.5)) / 6.0)
    else:
        s_seed = max(0.20, 1.0 - (-11.5 - dg_s8) / 8.0)

    # Total 20-bp RNA:DNA hybrid balance: [-33.0, -21.0] kcal/mol
    if -33.0 <= dg_h20 <= -21.0:
        s_hyb = 1.0
    elif dg_h20 > -21.0:
        s_hyb = max(0.0, 1.0 - (dg_h20 - (-21.0)) / 14.0)
    else:
        s_hyb = max(0.15, 1.0 - (-33.0 - dg_h20) / 18.0)

    rloop_score = 0.45 * s_net + 0.35 * s_seed + 0.20 * s_hyb
    return {
        "dg_hybrid_20": round(dg_h20, 3),
        "dg_hybrid_seed8": round(dg_s8, 3),
        "dg_dna_open_20": round(dg_d20, 3),
        "dg_rloop_net": round(dg_net, 3),
        "rloop_score": round(min(1.0, max(0.0, rloop_score)), 4),
    }


# =============================================================================
# 2. Exact RNA MFE Folding (Turner 2004 NN Stacking + G-U Wobbles)
# =============================================================================

# Base-pair encoding: 0=AU, 1=CG, 2=GC, 3=UA, 4=GU, 5=UG
_RNA_PAIR_ID = {
    ("A", "U"): 0, ("C", "G"): 1, ("G", "C"): 2,
    ("U", "A"): 3, ("G", "U"): 4, ("U", "G"): 5,
}

# Turner 2004 37C stacking energies (kcal/mol) for outer pair p1 closing inner pair p2
# Indexed [p1][p2] where p in (AU, CG, GC, UA, GU, UG).
# Reference: Mathews et al. 2004 PNAS / Turner & Mathews 2010 NAR NNDB.
_RNA_STACK = np.array([
    # inner:  AU     CG     GC     UA     GU     UG
    [-0.93, -2.24, -2.08, -1.10, -0.55, -1.36],  # outer AU
    [-2.11, -3.26, -2.36, -2.08, -1.41, -2.11],  # outer CG
    [-2.35, -3.42, -3.26, -2.24, -1.53, -2.51],  # outer GC
    [-1.33, -2.35, -2.11, -0.93, -1.00, -1.27],  # outer UA
    [-1.27, -2.51, -2.11, -1.36, -0.50,  1.29],  # outer GU
    [-1.00, -1.53, -1.41, -0.55,  0.30, -0.50],  # outer UG
], dtype=np.float64)

# Terminal AU/GU penalty at helix ends (Turner 2004)
_RNA_TERM_AUGU = 0.50
# Internal loop AU/GU closing penalty (Turner 2004: +0.7 kcal/mol per AU/GU closure)
_RNA_INT_AUGU = 0.70

# Hairpin loop initiation dG_37 (Turner 2004) for loop lengths 3..15
_RNA_HP_INIT = {
    3: 5.4, 4: 5.6, 5: 5.7, 6: 5.4, 7: 6.0, 8: 5.5, 9: 6.4,
    10: 6.5, 11: 6.6, 12: 6.7, 13: 6.8, 14: 6.9, 15: 6.9,
}
# Authentic Turner 2004 NNDB special tetraloop bonuses (closing pair + 4-nt loop)
# (GNRA, UNCG, CUUG families from Mathews et al. 2004 / Turner & Mathews 2010 tloop.dat)
_RNA_TETRALOOP: Dict[str, float] = {
    # GNRA family
    "GGGGAC": -3.0, "GGUGAC": -3.0, "CGAAAG": -3.0, "GGAGAC": -3.0,
    "CGCAAG": -3.0, "GGAAAC": -3.0, "CGGAAG": -3.0, "CGUGAG": -3.0,
    "CGAAGG": -2.5, "GGCAAC": -2.5, "CGCGAG": -2.5, "UGAGAG": -2.5,
    "CGAGAG": -2.0, "CGUAAG": -2.0, "UGAAAG": -2.0,
    "GGAAGC": -1.5, "GGGAAC": -1.5, "UGAAAA": -1.5, "AGCAAU": -1.5,
    "AGUAAU": -1.5, "CGGGAG": -1.5, "AGUGAU": -1.5, "GGCGAC": -1.5,
    "GGGAGC": -1.5, "GUGAAC": -1.5, "UGGAAA": -1.5,
    # UNCG family
    "CUUCGG": -3.0, "CUACGG": -2.5, "GUUCGC": -2.5, "CUAACG": -2.0,
    # CUUG family
    "GCUUGC": -2.5,
}
# Bulge loop initiation dG_37 (Turner 2004)
_RNA_BULGE_INIT = {1: 3.8, 2: 2.8, 3: 3.2, 4: 3.6, 5: 4.0, 6: 4.4}
# Internal loop initiation dG_37 (Turner 2004 loop.dat for sizes >= 4)
_RNA_INT_INIT = {4: 1.1, 5: 2.0, 6: 2.0, 7: 2.1, 8: 2.3}


def _hp_dg(loop_len: int, outer_pid: int, rna: str = "", i: int = 0, j: int = 0) -> float:
    if loop_len < 3:
        return 1e6
    if loop_len <= 15:
        base = _RNA_HP_INIT[loop_len]
    else:
        base = 6.9 + 1.079 * math.log(loop_len / 15.0)
    # Turner 2004 hairpin terminal mismatch & special tetraloop bonus
    if loop_len >= 4:
        if rna:
            m1, m2 = rna[i + 1], rna[j - 1]
            if (m1, m2) in (("G", "A"), ("A", "G"), ("U", "U")):
                base += -1.1 if outer_pid in (1, 2) else -0.8
            elif m1 in "AG" and m2 in "AG":
                base += -0.9 if outer_pid in (1, 2) else -0.5
            else:
                base += -0.6 if outer_pid in (1, 2) else -0.1
        else:
            base -= 0.7 if outer_pid in (1, 2) else 0.1
        if loop_len == 4 and rna:
            hex_seq = rna[i:j + 1]
            if hex_seq in _RNA_TETRALOOP:
                base += _RNA_TETRALOOP[hex_seq]
    elif outer_pid in (0, 3, 4, 5):
        base += _RNA_TERM_AUGU
    return base


def _bulge_dg(blen: int, p1: int, p2: int) -> float:
    init = _RNA_BULGE_INIT.get(blen, 4.4 + 1.079 * math.log(blen / 6.0))
    if blen == 1:
        # 1-nt bulge allows coaxially stacked closing pairs (Turner 2004)
        return init + float(_RNA_STACK[p1, p2])
    pen = (_RNA_TERM_AUGU if p1 in (0, 3, 4, 5) else 0.0) + (
        _RNA_TERM_AUGU if p2 in (0, 3, 4, 5) else 0.0
    )
    return init + pen


def _int_dg(
    l1: int,
    l2: int,
    p1: int,
    p2: int,
    rna: str = "",
    i: int = 0,
    j: int = 0,
    p: int = 0,
    q: int = 0,
) -> float:
    """Turner-2004 internal loop free energy (kcal/mol) with +0.7 kcal/mol
    AU/GU closing penalties and positive 1x1, 1x2, and 2x2 mismatch costs."""
    au_pen = (
        (_RNA_INT_AUGU if p1 in (0, 3, 4, 5) else 0.0)
        + (_RNA_INT_AUGU if p2 in (0, 3, 4, 5) else 0.0)
    )
    # 1x1 internal loop (Turner 2004 int11)
    if l1 == 1 and l2 == 1:
        if rna:
            m1, m2 = rna[i + 1], rna[j - 1]
            if m1 == "C" and m2 == "C":
                base = 1.9   # strongly destabilizing C-C mismatch
            elif (m1, m2) in (("G", "A"), ("A", "G"), ("U", "U")):
                base = 0.6
            elif m1 == "G" and m2 == "G":
                base = 0.5
            else:
                base = 1.4
        else:
            base = 1.4
        return base + au_pen

    # 1x2 / 2x1 internal loop (Turner 2004 int21)
    if (l1 == 1 and l2 == 2) or (l1 == 2 and l2 == 1):
        base = 2.1
        if rna:
            m_out = (rna[i + 1], rna[j - 1])
            m_in = (rna[p - 1], rna[q + 1])
            if m_out in (("G", "A"), ("A", "G"), ("U", "U")) or m_in in (("G", "A"), ("A", "G"), ("U", "U")):
                base -= 0.5
            elif m_out == ("C", "C") or m_in == ("C", "C"):
                base += 0.4
        return base + au_pen

    # 2x2 internal loop (Turner 2004 int22)
    if l1 == 2 and l2 == 2:
        base = 1.5
        if rna:
            for ma, mb in ((rna[i + 1], rna[j - 1]), (rna[p - 1], rna[q + 1])):
                if (ma, mb) in (("G", "A"), ("A", "G"), ("U", "U")):
                    base -= 0.6
                elif ma == "C" and mb == "C":
                    base += 0.5
        return base + au_pen

    # 1xN (N >= 3) and larger internal loops (Turner 2004 loop.dat + Ninio asymmetry)
    tot = l1 + l2
    init = _RNA_INT_INIT.get(tot, 2.3 + 1.079 * math.log(tot / 8.0))
    asym = min(3.0, 0.6 * abs(l1 - l2))
    mm = 0.0
    # Turner 2004 tstacki1n gives 0.0 bonus for 1xN; only >=2x2 loops get GA/UU mismatch bonus
    if l1 >= 2 and l2 >= 2 and rna:
        for ma, mb in ((rna[i + 1], rna[j - 1]), (rna[p - 1], rna[q + 1])):
            if (ma, mb) in (("G", "A"), ("A", "G"), ("U", "U")):
                mm -= 0.7
    return init + asym + au_pen + mm


@lru_cache(maxsize=65536)
def rna_fold_mfe(seq: str) -> Tuple[float, Tuple[int, ...]]:
    """Exact Zuker-style Turner-2004 RNA MFE folding with traceback.

    Returns (mfe_kcal_mol, pair_table) where pair_table[i] == j if i pairs
    with j, or -1 if unpaired. Supports Watson-Crick and G-U wobble pairs,
    hairpin loops (len >= 3), bulges, internal loops (max total <= 8), and
    Turner-2004 multibranch loops (a=9.3, b=0.0, c=-0.9).
    """
    rna = seq.upper().replace("T", "U")
    n = len(rna)
    if n < 5:
        return 0.0, tuple([-1] * n)
    INF = 1e9
    pid = np.full((n, n), -1, dtype=np.int8)
    for i in range(n):
        bi = rna[i]
        for j in range(i + 4, n):
            p = _RNA_PAIR_ID.get((bi, rna[j]), -1)
            if p >= 0:
                pid[i, j] = p

    V = np.full((n, n), INF, dtype=np.float64)
    W = np.zeros((n, n), dtype=np.float64)
    WM = np.full((n, n), INF, dtype=np.float64)
    # Turner 2004 linear multibranch parameters (Mathews et al. 2004 PNAS)
    ML_A = 9.3
    ML_B = 0.0
    ML_C = -0.9

    V_tr = np.zeros((n, n, 3), dtype=np.int16)
    W_tr = np.zeros((n, n), dtype=np.int16)
    WM_tr = np.zeros((n, n), dtype=np.int16)

    for span in range(4, n):
        for i in range(n - span):
            j = i + span
            p_ij = int(pid[i, j])
            if p_ij >= 0:
                # 1) Hairpin
                best_v = _hp_dg(j - i - 1, p_ij, rna, i, j)
                tr_mode, tr_a, tr_b = 0, 0, 0

                # 2) Stack
                p_in = int(pid[i + 1, j - 1])
                if p_in >= 0 and V[i + 1, j - 1] < INF:
                    cand = float(_RNA_STACK[p_ij, p_in]) + V[i + 1, j - 1]
                    if cand < best_v:
                        best_v = cand
                        tr_mode, tr_a, tr_b = 1, i + 1, j - 1

                # 3) Bulge / Internal loop (up to total unpaired 8 nt)
                max_p = min(j - 5, i + 7)
                for p in range(i + 1, max_p + 1):
                    l1 = p - i - 1
                    min_q = max(p + 4, j - 1 - (8 - l1))
                    for q in range(min_q, j):
                        l2 = j - q - 1
                        if l1 == 0 and l2 == 0:
                            continue
                        p_pq = int(pid[p, q])
                        if p_pq < 0 or V[p, q] >= INF:
                            continue
                        if l1 == 0:
                            ld = _bulge_dg(l2, p_ij, p_pq)
                        elif l2 == 0:
                            ld = _bulge_dg(l1, p_ij, p_pq)
                        else:
                            ld = _int_dg(l1, l2, p_ij, p_pq, rna, i, j, p, q)
                        cand = ld + V[p, q]
                        if cand < best_v:
                            best_v = cand
                            tr_mode, tr_a, tr_b = 2, p, q

                # 4) Multibranch loop closed by (i, j) with >=2 branch helices
                if j - i >= 10:
                    splits = WM[i + 1, i + 1:j - 1] + WM[i + 2:j, j - 1]
                    k_rel = int(np.argmin(splits))
                    ml_val = float(splits[k_rel])
                    if ml_val < INF * 0.5:
                        pen = _RNA_TERM_AUGU if p_ij in (0, 3, 4, 5) else 0.0
                        cand = ML_A + ML_C + pen + ml_val
                        if cand < best_v:
                            best_v = cand
                            tr_mode, tr_a, tr_b = 3, i + 1 + k_rel, 0

                V[i, j] = best_v
                V_tr[i, j, 0] = tr_mode
                V_tr[i, j, 1] = tr_a
                V_tr[i, j, 2] = tr_b

            # Fill WM[i, j]
            best_wm = INF
            wm_choice = -2
            if p_ij >= 0 and V[i, j] < INF:
                pen = _RNA_TERM_AUGU if p_ij in (0, 3, 4, 5) else 0.0
                cand = V[i, j] + ML_C + pen
                if cand < best_wm:
                    best_wm = cand
                    wm_choice = -1
            if WM[i + 1, j] + ML_B < best_wm:
                best_wm = WM[i + 1, j] + ML_B
                wm_choice = -2
            if WM[i, j - 1] + ML_B < best_wm:
                best_wm = WM[i, j - 1] + ML_B
                wm_choice = -3
            if j - i >= 8:
                ms = WM[i, i:j] + WM[i + 1:j + 1, j]
                k_rel = int(np.argmin(ms))
                if ms[k_rel] < best_wm:
                    best_wm = float(ms[k_rel])
                    wm_choice = i + k_rel
            WM[i, j] = best_wm
            WM_tr[i, j] = wm_choice

            # Fill W[i, j]
            best_w = 0.0
            w_choice = -4
            if p_ij >= 0 and V[i, j] < INF:
                pen = _RNA_TERM_AUGU if p_ij in (0, 3, 4, 5) else 0.0
                cand = V[i, j] + pen
                if cand < best_w:
                    best_w = cand
                    w_choice = -1
            if W[i + 1, j] < best_w:
                best_w = W[i + 1, j]
                w_choice = -2
            if W[i, j - 1] < best_w:
                best_w = W[i, j - 1]
                w_choice = -3
            if j - i >= 8:
                ws = W[i, i:j] + W[i + 1:j + 1, j]
                k_rel = int(np.argmin(ws))
                if ws[k_rel] < best_w:
                    best_w = float(ws[k_rel])
                    w_choice = i + k_rel
            W[i, j] = best_w
            W_tr[i, j] = w_choice

    pairs = [-1] * n

    def trace_v(i: int, j: int) -> None:
        pairs[i] = j
        pairs[j] = i
        mode = int(V_tr[i, j, 0])
        a = int(V_tr[i, j, 1])
        b = int(V_tr[i, j, 2])
        if mode == 1 or mode == 2:
            trace_v(a, b)
        elif mode == 3:
            trace_wm(i + 1, a)
            trace_wm(a + 1, j - 1)

    def trace_wm(i: int, j: int) -> None:
        if j - i < 4:
            return
        ch = int(WM_tr[i, j])
        if ch == -1:
            trace_v(i, j)
        elif ch == -2:
            trace_wm(i + 1, j)
        elif ch == -3:
            trace_wm(i, j - 1)
        elif ch >= 0:
            trace_wm(i, ch)
            trace_wm(ch + 1, j)

    def trace_w(i: int, j: int) -> None:
        if j - i < 4:
            return
        ch = int(W_tr[i, j])
        if ch == -1:
            trace_v(i, j)
        elif ch == -2:
            trace_w(i + 1, j)
        elif ch == -3:
            trace_w(i, j - 1)
        elif ch >= 0:
            trace_w(i, ch)
            trace_w(ch + 1, j)

    trace_w(0, n - 1)
    return round(float(W[0, n - 1]), 2), tuple(pairs)


# Precompute the canonical Pol-III-transcribed pYL scaffold reference MFE fold
# (76-nt scaffold + 3' Pol III "UUUU" tail so the 7-bp terminator stem-loop G60-U76 forms)
_SGRNA_POL3_TAIL = "UUUU"
_SCAFFOLD_TX = SGRNA_SCAFFOLD_76 + _SGRNA_POL3_TAIL
_SCAFFOLD_MFE_DG, _SCAFFOLD_REF_PAIRS = rna_fold_mfe(_SCAFFOLD_TX)
_SCAFFOLD_REF_BP_SET = frozenset(
    (i, j) for i, j in enumerate(_SCAFFOLD_REF_PAIRS) if j > i
)


def _spacer_scaffold_max_stem_gu(spacer: str, scaffold: str = SGRNA_SCAFFOLD_76) -> int:
    """Longest contiguous antiparallel RNA stem (including G-U wobbles)
    between spacer (5'->3') and scaffold (3'<-5')."""
    sp = spacer.upper().replace("T", "U")
    sc = scaffold.upper().replace("T", "U")[::-1]
    n, m = len(sp), len(sc)
    best = 0
    for i in range(n):
        for j in range(m):
            k = 0
            while i + k < n and j + k < m and (sp[i + k], sc[j + k]) in _RNA_PAIR_ID:
                k += 1
            if k > best:
                best = k
    return best


@lru_cache(maxsize=65536)
def sgrna_folding_profile(protospacer: str, promoter: Optional[str] = None) -> dict:
    """Full RNA secondary-structure profile of a pYL sgRNA (Liang 2016; Thyme 2016).

    Accounts for both the exact transcribed 5' Pol III +1 base (A for OsU3, G
    for OsU6a/b/c when mismatched) and the 3' Pol III `"UUUU"` terminator tail
    (`SGRNA_SCAFFOLD_76 + "UUUU"`) so the canonical 7-bp terminator stem-loop
    (`G60-U76`) is preserved. Works cleanly with promoter in
    `"OsU6a"/"OsU6c"/"OsU3"/"OsU6b"` AND `promoter=None`.
    """
    ps = protospacer.upper()
    if promoter and promoter in PROMOTER_START_BASE:
        sb = PROMOTER_START_BASE[promoter]
        tx_spacer = ps if ps[0] == sb else (sb + ps)
    else:
        tx_spacer = ps
    sp_len = len(tx_spacer)
    spacer_dg, _sp_pairs = rna_fold_mfe(tx_spacer)
    full_dg, full_pairs = rna_fold_mfe(tx_spacer + _SCAFFOLD_TX)

    # 1) Canonical scaffold structural preservation (incl. 7-bp G60-U76 terminator stem)
    preserved = sum(
        1 for i, j in _SCAFFOLD_REF_BP_SET
        if full_pairs[sp_len + i] == sp_len + j
    )
    scaffold_preserved_frac = (
        preserved / len(_SCAFFOLD_REF_BP_SET) if _SCAFFOLD_REF_BP_SET else 1.0
    )

    # 2) Spacer-scaffold interactions in MFE structure
    spacer_scaf_bp = sum(1 for i in range(sp_len) if full_pairs[i] >= sp_len)
    spacer_self_bp = sum(1 for i in range(sp_len) if 0 <= full_pairs[i] < sp_len) // 2

    # 3) PAM-proximal 8-nt seed accessibility in full sgRNA MFE (Corsi 2022)
    seed_start = max(0, sp_len - 8)
    seed_unpaired = sum(1 for i in range(seed_start, sp_len) if full_pairs[i] == -1)
    seed_unpaired_frac = seed_unpaired / (sp_len - seed_start)

    # 4) Max contiguous antiparallel spacer-scaffold stem (incl. G-U wobbles)
    scaf_max_stem_gu = _spacer_scaffold_max_stem_gu(tx_spacer)
    spacer_hp_stem, _ = dna_antiparallel_hairpin(tx_spacer)

    # Composite folding score in [0, 1]
    s_scaf = scaffold_preserved_frac
    s_dg = 1.0 if spacer_dg >= -1.5 else max(0.0, 1.0 + (spacer_dg + 1.5) / 5.0)
    s_sp_scaf = 1.0 if spacer_scaf_bp <= 6 else max(0.0, 1.0 - (spacer_scaf_bp - 6) / 10.0)
    s_seed = 0.5 + 0.5 * seed_unpaired_frac
    s_gu = 1.0 if scaf_max_stem_gu <= 6 else max(0.0, 1.0 - (scaf_max_stem_gu - 6) * 0.25)
    fold_score = (0.35 * s_scaf + 0.20 * s_dg + 0.20 * s_sp_scaf
                  + 0.15 * s_seed + 0.10 * s_gu)

    return {
        "tx_spacer": tx_spacer,
        "spacer_dg": spacer_dg,
        "full_dg": full_dg,
        "scaffold_preserved_frac": round(scaffold_preserved_frac, 4),
        "scaffold_intact": scaffold_preserved_frac >= 0.85,
        "terminator_stem_intact": (full_pairs[sp_len + 60] == sp_len + 76),
        "spacer_scaffold_bp": spacer_scaf_bp,
        "spacer_self_bp": spacer_self_bp,
        "spacer_hp_stem": spacer_hp_stem,
        "scaf_max_stem_gu": scaf_max_stem_gu,
        "seed_unpaired_frac": round(seed_unpaired_frac, 4),
        "folding_score": round(fold_score, 4),
    }


# Convenience alias
fold_sgrna = sgrna_folding_profile


# =============================================================================
# 3. Rule Set 3 / Graf 2019 Motifs, Restriction Checks & Rice Activity Model
# =============================================================================

_GRAF_TT_RE = re.compile(r"[CT]TT|TT[CT]")
_WW_DINUCS = frozenset({"AA", "TT", "TA"})


def _nucleosome_access_score(window_seq: str) -> float:
    """Lightweight local nucleosome-avoidance / DNA bendability score in [0.2, 1.0].

    Penalizes:
    1) Rigid poly-A / poly-T homopolymer tracts (>=5 bp) that stiffen the duplex;
    2) Excess 10-bp helical-repeat WW (AA/TT/TA) dinucleotide phasing (Segal 2006)
       associated with strong rotational nucleosome positioning;
    3) Extreme local GC (>75% or <25%) in the flanking window.
    """
    w = window_seq.upper()
    L = len(w)
    if L < 8:
        return 1.0
    score = 1.0

    # 1) Rigid poly-A / poly-T tract penalty
    max_at_run = 0
    for m in re.finditer(r"A+|T+", w):
        ln = m.end() - m.start()
        if ln > max_at_run:
            max_at_run = ln
    if max_at_run >= 5:
        score -= min(0.35, 0.10 * (max_at_run - 4))

    # 2) 10-bp helical-repeat AA/TT/TA phasing excess (when window >= 20 bp)
    if L >= 20:
        n_di = L - 1
        ww_flags = [w[i:i + 2] in _WW_DINUCS for i in range(n_di)]
        p_ww = sum(ww_flags) / n_di
        n_pairs = n_di - 10
        if n_pairs > 0:
            co = sum(1 for i in range(n_pairs) if ww_flags[i] and ww_flags[i + 10]) / n_pairs
            excess = co - (p_ww * p_ww)
            if excess > 0.12:
                score -= min(0.25, (excess - 0.12) * 1.2)

    # 3) Extreme window GC penalty
    gc_win = 100.0 * (w.count("G") + w.count("C")) / L
    if gc_win > 75.0:
        score -= min(0.25, (gc_win - 75.0) / 50.0)
    elif gc_win < 25.0:
        score -= min(0.20, (25.0 - gc_win) / 50.0)

    return round(min(1.0, max(0.20, score)), 4)


def graf_and_rice_motifs(protospacer: str, context_seq: Optional[str] = None) -> dict:
    """Detect Graf et al. (2019) / Rule Set 3 (DeWeirdt 2022) toxic motifs,
    WT-tracrRNA (`GTTTT`) junction effects, local nucleosome accessibility,
    Sugimoto R-loop thermodynamics, and rice-specific sequence features."""
    ps = protospacer.upper()
    tail4 = ps[-4:]
    # Graf 2019 exact TT-motif rule: [CT]TT or TT[CT] in last 4 nt, OR terminal
    # TT immediately preceding the WT GTTTT scaffold (avoids flagging ATTG/GTTA).
    graf_tt = bool(_GRAF_TT_RE.search(tail4)) or tail4.endswith("TT")
    graf_gcc = ("GCC" in tail4)
    end_t = (ps[-1] == "T")          # precedes scaffold GTTTT -> TGTTTT
    polyg = ("GGGG" in ps)
    polyt4 = ("TTTT" in ps)

    # PAM-proximal 8-nt seed GC (Corsi 2022 R-loop zippering)
    seed8 = ps[-8:]
    seed_gc = 100.0 * (seed8.count("G") + seed8.count("C")) / max(1, len(seed8))
    gc = 100.0 * (ps.count("G") + ps.count("C")) / max(1, len(ps))

    # Hierarchical Pol III termination penalty (NO double/triple stacking
    # across polyt4, graf_tt, and end_t!)
    if polyt4:
        term_pen = 0.45   # canonical Pol III terminator
    elif graf_tt:
        term_pen = 0.28   # Graf 2019 Pol III premature termination TT-motif
    elif end_t:
        term_pen = 0.10   # single terminal T preceding pYL GTTTT scaffold
    else:
        term_pen = 0.0

    # Independent non-termination toxic motifs
    pen = term_pen
    if graf_gcc:
        pen += 0.45       # severe 5-10x cleavage drop in Graf 2019
    if polyg:
        pen += 0.25       # G-quadruplex / sgRNA aggregation
    motif_score = max(0.0, 1.0 - pen)

    # Rule Set 3 WT-tracrRNA (GTTTT) spacer-scaffold junction score (DeWeirdt 2022)
    pos20_s = {"G": 1.00, "C": 0.86, "A": 0.80, "T": 0.45}.get(ps[-1], 0.70)
    pos19_s = {"G": 1.00, "A": 0.94, "C": 0.84, "T": 0.68}.get(ps[-2], 0.80)
    junc2 = ps[-2:]
    if junc2 in ("GG", "AG", "CG"):
        rs3_tracr_bonus = 0.06
    elif junc2 in ("TT", "CT", "TC"):
        rs3_tracr_bonus = -0.15
    elif junc2 == "CC":
        rs3_tracr_bonus = -0.08
    else:
        rs3_tracr_bonus = 0.0
    rs3_tracr_score = min(1.0, max(0.0, 0.65 * pos20_s + 0.35 * pos19_s + rs3_tracr_bonus))

    # Sugimoto (1995) / CRISPRoff R-loop thermodynamics
    rloop = rna_dna_hybrid_dg(ps)

    # Local nucleosome-avoidance / DNA bendability (40-bp flanking context if given)
    nuc_access_score = _nucleosome_access_score(context_seq if context_seq else ps)

    # Rice GC & position preference score in [0, 1]
    if 45.0 <= gc <= 65.0:
        gc_s = 1.0
    elif 40.0 <= gc <= 70.0:
        gc_s = 0.90
    elif gc < 40.0:
        gc_s = max(0.0, 0.90 - (40.0 - gc) / 25.0)
    else:
        gc_s = max(0.0, 0.90 - (gc - 70.0) / 25.0)

    if 37.5 <= seed_gc <= 75.0:
        seed_gc_s = 1.0
    elif seed_gc < 37.5:
        seed_gc_s = max(0.2, 1.0 - (37.5 - seed_gc) / 37.5)
    else:
        seed_gc_s = max(0.4, 1.0 - (seed_gc - 75.0) / 50.0)

    rice_seq_score = (
        0.30 * gc_s
        + 0.15 * seed_gc_s
        + 0.25 * rloop["rloop_score"]
        + 0.20 * rs3_tracr_score
        + 0.10 * nuc_access_score
    )

    return {
        "graf_tt": graf_tt,
        "graf_gcc": graf_gcc,
        "end_t": end_t,
        "polyg": polyg,
        "polyt4": polyt4,
        "seed_gc_pct": round(seed_gc, 1),
        "motif_score": round(motif_score, 4),
        "rice_seq_score": round(min(1.0, max(0.0, rice_seq_score)), 4),
        # V2 biophysical additions
        "dg_hybrid_20": rloop["dg_hybrid_20"],
        "dg_hybrid_seed8": rloop["dg_hybrid_seed8"],
        "dg_dna_open_20": rloop["dg_dna_open_20"],
        "dg_rloop_net": rloop["dg_rloop_net"],
        "rloop_score": rloop["rloop_score"],
        "rs3_tracr_score": round(rs3_tracr_score, 4),
        "rs3_tracr_bonus": round(rs3_tracr_bonus, 3),
        "nuc_access_score": nuc_access_score,
    }


def cassette_restriction_check(protospacer: str, promoter: Optional[str] = None) -> dict:
    """Check for internal BsaI / AscI / MluI / SpeI sites inside the cassette
    (including across promoter-protospacer and protospacer-scaffold junctions).

    Internal BsaI (`GGTCTC` / `GAGACC`) is a HARD FAILURE for one-pot Golden
    Gate cut-ligation into pYLCRISPR/Cas9 vectors!
    """
    ps = protospacer.upper()
    proms = [promoter] if promoter else ["OsU6a", "OsU6c", "OsU3", "OsU6b"]
    bsai_proms, asci_proms, mlui_proms, spei_proms = [], [], [], []
    for pr in proms:
        pref_top = revcomp(METHOD2_PREFIX17[pr])
        tgt = ps[1:] if ps[0] == PROMOTER_START_BASE[pr] else ps
        body = pref_top + tgt + SGRNA_SCAFFOLD_76 + SGRNA_TERMINATOR
        if "GGTCTC" in body or "GAGACC" in body:
            bsai_proms.append(pr)
        if "GGCGCGCC" in body:
            asci_proms.append(pr)
        if DIAG_SITES["MluI"] in body:
            mlui_proms.append(pr)
        if DIAG_SITES["SpeI"] in body:
            spei_proms.append(pr)
    return {
        "has_bsai": bool(bsai_proms),
        "has_asci": bool(asci_proms),
        "has_mlui": bool(mlui_proms),
        "has_spei": bool(spei_proms),
        "bsai_promoters": bsai_proms,
        "mlui_promoters": mlui_proms,
        "spei_promoters": spei_proms,
    }


# =============================================================================
# 4. Repair Outcomes: MMEJ Out-of-Frame (Bae 2014) + SpCas9 +1 Insertion
# =============================================================================

# 16-dinucleotide (-4, -3) templated +1 insertion propensity table
# (Allen 2019 FORECasT; Chen 2019 Lindel; Molla & Yang 2020 rice callus kinetics):
# Strong +1 insertion when b_m4 in "AT" and b_m3 != "G"; strongly suppressed when b_m4 == "G".
_INS1_DINUC_RATE: Dict[str, float] = {
    "TT": 0.56, "TA": 0.54, "TC": 0.48, "TG": 0.30,
    "AT": 0.50, "AA": 0.48, "AC": 0.42, "AG": 0.26,
    "CT": 0.28, "CA": 0.26, "CC": 0.20, "CG": 0.14,
    "GT": 0.12, "GA": 0.11, "GC": 0.09, "GG": 0.06,
}


@lru_cache(maxsize=65536)
def predict_frameshift(flank_seq: str, cut_idx: int, protospacer: str) -> dict:
    """Predict frameshift probability and MMEJ in-frame trap risk at cut_site.

    `flank_seq`: genomic sequence in 5'->3' orientation of the guide strand,
    where the blunt Cas9 DSB occurs immediately between `flank_seq[cut_idx - 1]`
    and `flank_seq[cut_idx]` (i.e. `left = flank_seq[:cut_idx]`, `right = flank_seq[cut_idx:]`).

    Combines:
    1) Strict cross-break Bae et al. (2014 Nat Methods) MMEJ scoring for d in [2, 30]:
       Left copy `[start, start+m)` lies strictly left of break (`start + m <= cut_idx`)
       AND right copy `[start+d, start+d+m)` lies strictly right of break
       (`start + d >= cut_idx`), guaranteeing zero illegal same-side matches and `m <= d`.
    2) Homopolymer 1-bp deletion (`d = 1`, 100% frameshift) when `left[-1] == right[0]`.
    3) 16-dinucleotide `(-4, -3)` SpCas9 +1 templated insertion model
       (Allen 2019 FORECasT; Chen 2019 Lindel; Molla & Yang 2020 rice kinetics).
    """
    s = flank_seq.upper()
    L = len(s)
    ps = protospacer.upper()
    left_lim = max(0, cut_idx - 30)
    right_lim = min(L, cut_idx + 30)

    # Enumerate valid cross-break microhomologies for deletion lengths d in [2, 30].
    # Any index k in [max(left_lim, cut_idx - d), min(cut_idx, right_lim - d))
    # satisfies k < cut_idx (left of break) AND k + d >= cut_idx (right of break),
    # so every maximal contiguous match [start, end) in this domain automatically
    # satisfies start + m <= cut_idx <= start + d (and therefore m <= d).
    mh_by_del: Dict[Tuple[int, int], Tuple[int, str]] = {}
    for d in range(2, 31):
        scan_lo = max(left_lim, cut_idx - d)
        scan_hi = min(cut_idx, right_lim - d)
        i = scan_lo
        while i < scan_hi:
            if s[i] == s[i + d]:
                start = i
                while i < scan_hi and s[i] == s[i + d]:
                    i += 1
                m = i - start
                if m >= 2:
                    # Strictly cross-break: left=[start, start+m), right=[start+d, start+d+m)
                    dist_l = cut_idx - (start + m)
                    dist_r = (start + d) - cut_idx
                    if dist_l <= 15 and dist_r <= 15:
                        mh_str = s[start:start + m]
                        key = (start, d)
                        prev = mh_by_del.get(key)
                        if prev is None or m > prev[0]:
                            mh_by_del[key] = (m, mh_str)
            else:
                i += 1

    total_mh = 0.0
    oof_mh = 0.0
    top_score = 0.0
    top_del_len = 0
    top_mh_len = 0

    # d=1 homopolymer 1-bp deletion when left_seq[-1] == right_seq[0] (100% frameshift!)
    homopolymer_d1 = bool(1 <= cut_idx < L and s[cut_idx - 1] == s[cut_idx])
    if homopolymer_d1:
        b = s[cut_idx - 1]
        # Measure contiguous homopolymer run spanning the cut
        hl = cut_idx - 1
        while hl > 0 and s[hl - 1] == b:
            hl -= 1
        hr = cut_idx
        while hr + 1 < L and s[hr + 1] == b:
            hr += 1
        h_run = hr - hl + 1
        gc_b = 1 if b in ("G", "C") else 0
        pat_d1 = float(1 + gc_b) * (1.0 + 0.5 * min(max(0, h_run - 2), 3))
        sc_d1 = pat_d1 * math.exp(-1.0 / 20.0)
        total_mh += sc_d1
        oof_mh += sc_d1  # 1 % 3 != 0 -> 100% frameshift
        if sc_d1 > top_score:
            top_score = sc_d1
            top_del_len = 1
            top_mh_len = 1

    for (_st, d), (m, mh_str) in mh_by_del.items():
        gc_cnt = mh_str.count("G") + mh_str.count("C")
        pat = float(m + gc_cnt)
        # Bae 2014 exact exponential length-decay weighting
        sc = pat * math.exp(-d / 20.0)
        total_mh += sc
        if d % 3 != 0:
            oof_mh += sc
        if sc > top_score:
            top_score = sc
            top_del_len = d
            top_mh_len = m

    mmej_oof_ratio = (oof_mh / total_mh) if total_mh > 1e-9 else (2.0 / 3.0)
    top_mh_share = (top_score / total_mh) if total_mh > 1e-9 else 0.0
    dom_mmej_inframe = bool(top_del_len > 0 and (top_del_len % 3 == 0))
    inframe_mh_trap = bool(
        top_mh_len >= 3 and 3 <= top_del_len <= 18
        and dom_mmej_inframe and top_mh_share >= 0.18
    )

    # 16-dinucleotide (-4, -3) SpCas9 +1 templated insertion propensity
    dinuc = ps[16:18] if len(ps) >= 18 else ps[-4:-2]
    ins1_base = _INS1_DINUC_RATE.get(dinuc, 0.22)
    # Strong nearby microhomology competes with +1 insertion
    mh_comp = min(0.35, total_mh / 80.0)
    w_ins1 = max(0.05, ins1_base * (1.0 - 0.5 * mh_comp))
    w_mh = (1.0 - w_ins1) * min(0.75, 0.25 + total_mh / 40.0)
    w_rand = max(0.0, 1.0 - w_ins1 - w_mh)

    fs_prob = w_ins1 * 1.0 + w_mh * mmej_oof_ratio + w_rand * (2.0 / 3.0)
    if inframe_mh_trap:
        fs_prob = max(0.35, fs_prob - 0.12)

    return {
        "mmej_oof_ratio": round(mmej_oof_ratio, 4),
        "mmej_total_score": round(total_mh, 2),
        "top_mh_del_len": top_del_len,
        "top_mh_len": top_mh_len,
        "top_mh_share": round(top_mh_share, 3),
        "dom_mmej_del": top_del_len,
        "dom_mmej_inframe": dom_mmej_inframe,
        "homopolymer_d1": homopolymer_d1,
        "inframe_mh_trap": inframe_mh_trap,
        "ins1_propensity": round(w_ins1, 4),
        "frameshift_prob": round(min(0.98, max(0.0, fs_prob)), 4),
    }


# =============================================================================
# 5. Protein-Space Domains, Multi-Family Motifs, Plant NMD, Alt-ATG & Synergy
# =============================================================================

_CODON_TABLE = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L",
    "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
    "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W",
    "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}

# Multi-family conserved DNA-contact motifs (protein coordinates)
CORE_MOTIF_PATTERNS: Dict[str, str] = {
    "WRKY": r"W[RK][RK]Y[A-Z]{2}[KR]",
    "AP2_YRG": r"YRG",
    "AP2_RAYD": r"RAYD",
    "bHLH": r"[HE].{2}R.{2}R",
    "NAC": r"WKATG.DK",
    "HSF": r"SF[VI]RQLN[MT]YG",
    "C2H2": r"C.{2,4}C.{12}H.{3,5}H",
    "Homeodomain": r"WF[QK]N",
}

# Family-to-domain accession map so short motifs (e.g. YRG, [HE].{2}R.{2}R)
# are anchored to matching TF domains when domain annotations are present.
_MOTIF_FAMILY_DOMAINS: Dict[str, Set[str]] = {
    "WRKY": {"PF03106", "SM00774", "PS50811", "G3DSA:2.20.25.80"},
    "AP2_YRG": {"PF00847", "SM00380", "PS51032", "G3DSA:3.30.730.10", "SSF54171"},
    "AP2_RAYD": {"PF00847", "SM00380", "PS51032", "G3DSA:3.30.730.10", "SSF54171"},
    "bHLH": {"PF00010", "SM00353", "PS50888", "SSF47459", "G3DSA:4.10.280.10"},
    "NAC": {"PF02365", "PS51005", "SSF101941"},
    "HSF": {"PF00447", "SM00415", "PS00434", "SSF46785", "G3DSA:1.10.10.10"},
    "C2H2": {"PF00096", "PF12171", "SM00355", "PS00028", "PS50157", "SSF57667"},
    "Homeodomain": {
        "PF00046", "SM00389", "PS50071", "TIGR01565",
        "G3DSA:1.10.10.60", "SSF46689",
    },
}
_ALL_KNOWN_TF_DOMAINS: Set[str] = {
    acc for accs in _MOTIF_FAMILY_DOMAINS.values() for acc in accs
} | {
    "PF04770", "TIGR01566", "PF00170", "PF07716", "PF07777", "PF12498",
    "SM00338", "PS50217", "PS00036", "G3DSA:1.20.5.170",
}

_INTERPRO_ALLOWED_METHODS = frozenset({
    "HMMPfam", "HMMSmart", "HMMTigr", "ProfileScan",
    "PatternScan", "superfamily", "Gene3D",
})
_INTERPRO_EVALUE_METHODS = frozenset({
    "HMMPfam", "HMMSmart", "HMMTigr", "superfamily", "Gene3D",
})
_INTERPRO_PRIORITY_ACCS = frozenset({
    "SM00355", "SM00338", "SM00353", "SM00380", "SM00389", "SM00415", "SM00774",
    "TIGR01565", "TIGR01566",
    "G3DSA:1.10.10.60", "G3DSA:1.10.10.10", "G3DSA:2.20.25.80",
    "G3DSA:3.30.730.10", "G3DSA:4.10.280.10",
    "PS51005", "PS50811", "PS51032", "PS50217", "PS50888", "PS50157", "PS50071",
    "PS00028", "PS00036", "PS00434",
    "PF03106", "PF04770", "PF00847", "PF00170", "PF07716", "PF07777", "PF12498",
    "PF00010", "PF02365", "PF00447", "PF00096", "PF00046", "PF12171",
    "SSF57667", "SSF101941", "SSF46689", "SSF46785", "SSF47459", "SSF54171",
})
_INTERPRO_PRIORITY_IPRS = frozenset({
    "IPR003441", "IPR003657", "IPR006455", "IPR006456", "IPR012287",
    "IPR015880", "IPR007087", "IPR001471", "IPR004827", "IPR001092",
    "IPR000232", "IPR001356", "IPR011616", "IPR011598", "IPR011991",
    "IPR009057", "IPR016177", "IPR022755",
})

# Lazy process-wide cache of all.interpro (populated on demand if analyze_gene_domains
# is called on real rice isoforms without explicit interpro_hits).
_CACHED_INTERPRO: Optional[Dict[str, List[Tuple[str, int, int]]]] = None


def load_all_interpro_domains(
    interpro_path: Path = INTERPRO,
    target_models: Optional[Iterable[str]] = None,
) -> Dict[str, List[Tuple[str, int, int]]]:
    """Parse MSU7 `all.interpro` across HMMPfam, HMMSmart, HMMTigr, ProfileScan,
    PatternScan, superfamily, and Gene3D directly in 1-based protein coordinates.

    Filters to significant TF / functional domain hits:
    - HMM/superfamily/Gene3D: E-value <= 1e-2 (captures `SM00355` even when
      `method_desc == 'no description'`, `TIGR01565`, `G3DSA:1.10.10.60`,
      `SSF57667`, etc., while excluding weak random hits like E=140).
    - ProfileScan: PROSITE normalized score >= 8.0 (`PS51005`/`IPR003441`, etc.).
    - PatternScan: valid non-N/A `ipr_acc` or priority accession (`PS00028`,
      `PS00036`, `PS00434`, etc.).

    `target_models` may contain exact isoform IDs (e.g. `LOC_Os09g24820.1`)
    and/or locus IDs (`LOC_Os09g24820`). Returns `{model: [(acc, p_start, p_end)]}`.
    """
    p = Path(interpro_path)
    if not p.is_file():
        return {}

    want_exact: Optional[Set[str]] = None
    want_loci: Optional[Set[str]] = None
    if target_models is not None:
        want_exact = set()
        want_loci = set()
        for m in target_models:
            if "." in m:
                want_exact.add(m)
            else:
                want_loci.add(m)

    out: Dict[str, List[Tuple[str, int, int]]] = {}
    seen: Dict[str, Set[Tuple[str, int, int]]] = {}

    with open(p, encoding="utf-8") as fh:
        header = fh.readline()
        if not header:
            return {}
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 9:
                continue
            model = f[0]
            if model == "model":
                continue
            if want_exact is not None:
                if model not in want_exact and model.split(".", 1)[0] not in want_loci:
                    continue
            method = f[1]
            if method not in _INTERPRO_ALLOWED_METHODS:
                continue
            acc = f[2].split(".")[0] if f[2].startswith("PF") else f[2]
            ev_s = f[6]
            ipr_acc = f[7]

            # Significance check per method (NEVER reject based on method_desc == "no description")
            if method in _INTERPRO_EVALUE_METHODS:
                if ev_s in ("", "N/A", "."):
                    if acc not in _INTERPRO_PRIORITY_ACCS and ipr_acc not in _INTERPRO_PRIORITY_IPRS:
                        continue
                else:
                    try:
                        ev = float(ev_s)
                    except ValueError:
                        continue
                    if ev > 0.01:
                        continue
            elif method == "ProfileScan":
                if ev_s not in ("", "N/A", "."):
                    try:
                        sc = float(ev_s)
                    except ValueError:
                        continue
                    if sc < 8.0:
                        continue
            elif method == "PatternScan":
                if acc not in _INTERPRO_PRIORITY_ACCS and ipr_acc in ("", "N/A", "."):
                    continue

            try:
                p_start = int(f[4])
                p_end = int(f[5])
            except ValueError:
                continue
            if p_start <= 0 or p_end < p_start:
                continue

            item = (acc, p_start, p_end)
            s_set = seen.setdefault(model, set())
            if item not in s_set:
                s_set.add(item)
                out.setdefault(model, []).append(item)

    return out


def _get_cached_interpro_hits(isoform: str) -> List[Tuple[str, int, int]]:
    global _CACHED_INTERPRO
    if not isoform.startswith("LOC_Os") or not INTERPRO.is_file():
        return []
    if _CACHED_INTERPRO is None:
        _CACHED_INTERPRO = load_all_interpro_domains(INTERPRO)
    return _CACHED_INTERPRO.get(isoform, [])


def _merge_intervals(intervals: Sequence[Tuple[int, int]]) -> List[Tuple[int, int]]:
    """Merge overlapping or adjacent 1-based inclusive intervals `[(s, e), ...]`."""
    pts = sorted((int(a), int(b)) for a, b in intervals if a <= b)
    if not pts:
        return []
    merged: List[Tuple[int, int]] = [pts[0]]
    for s, e in pts[1:]:
        ps, pe = merged[-1]
        if s <= pe + 1:
            merged[-1] = (ps, max(pe, e))
        else:
            merged.append((s, e))
    return merged


def _merge_labeled_intervals(
    labeled: Sequence[Tuple[int, int, str]],
) -> List[Tuple[int, int, str]]:
    """Merge overlapping or adjacent `(s, e, acc)` intervals, combining unique labels."""
    pts = sorted(
        ((int(a), int(b), str(lbl)) for a, b, lbl in labeled if a <= b),
        key=lambda x: (x[0], x[1]),
    )
    if not pts:
        return []
    out: List[Tuple[int, int, List[str]]] = [[pts[0][0], pts[0][1], [pts[0][2]]]]  # type: ignore[list-item]
    for s, e, lbl in pts[1:]:
        cur = out[-1]
        if s <= cur[1] + 1:
            if e > cur[1]:
                cur[1] = e
            if lbl not in cur[2]:
                cur[2].append(lbl)
        else:
            out.append([s, e, [lbl]])  # type: ignore[list-item]
    return [(s, e, "+".join(lbls[:4])) for s, e, lbls in out]


def extract_spliced_cds(t: Transcript, genome: Dict[str, str]) -> str:
    """Extract 5'->3' spliced CDS nucleotide sequence for a transcript."""
    cseq = genome[t.chrom]
    segs = t.cds if t.strand == "+" else list(reversed(t.cds))
    parts = []
    for s, e in segs:
        frag = cseq[s - 1:e]
        parts.append(frag if t.strand == "+" else revcomp(frag))
    return "".join(parts).upper()


def extract_spliced_3utr(t: Transcript, genome: Dict[str, str]) -> str:
    """Extract 5'->3' spliced 3'-UTR nucleotide sequence for a transcript."""
    if not t.three_utr or t.chrom not in genome:
        return ""
    cseq = genome[t.chrom]
    segs = t.three_utr if t.strand == "+" else list(reversed(t.three_utr))
    parts = []
    for s, e in segs:
        frag = cseq[s - 1:e]
        parts.append(frag if t.strand == "+" else revcomp(frag))
    return "".join(parts).upper()


def translate_cds(cds: str) -> str:
    aa = []
    for i in range(0, len(cds) - 2, 3):
        c = _CODON_TABLE.get(cds[i:i + 3], "X")
        if c == "*":
            break
        aa.append(c)
    return "".join(aa)


def _scan_ptc(seq: str, start_nt: int) -> Tuple[int, bool]:
    """Return `(ptc_1based_nt, hit_stop)` searching in-frame codons >= `start_nt`."""
    c0 = (max(0, start_nt - 1) // 3) * 3
    for i in range(c0, len(seq) - 2, 3):
        if seq[i:i + 3] in ("TAA", "TAG", "TGA"):
            return i + 1, True
    return len(seq) + 1, False


def _find_ptc_nt(mut_cds: str, start_nt: int) -> int:
    """1-based nt position of first in-frame stop codon in `mut_cds` >= `start_nt`.

    Returns `len(mut_cds) + 1` when the frameshift reads past the native stop
    codon without encountering an in-CDS stop (stop-readthrough), distinguishing
    readthrough cleanly from an in-CDS stop codon.
    """
    pos, _hit = _scan_ptc(mut_cds, start_nt)
    return pos


def true_splice_boundary_dist(by_locus: Dict[str, List[Transcript]],
                              locus: str, cut_pos: int) -> int:
    """Minimum distance (bp) from `cut_pos` to an actual internal intron-exon
    splice junction across all isoforms of `locus`.

    Outer 5'/3' ends of a single-exon gene (or outer transcript start/end
    without an adjacent intron) are NOT splice sites and return 9999.
    """
    dists = []
    for t in by_locus.get(locus, []):
        exons = t.exons  # already sorted ascending by genomic start
        n_ex = len(exons)
        if n_ex <= 1:
            continue
        for idx, (s, e) in enumerate(exons):
            if s <= cut_pos <= e:
                if idx > 0:
                    dists.append(cut_pos - s)  # intron on left
                if idx < n_ex - 1:
                    dists.append(e - cut_pos)  # intron on right
    return min(dists) if dists else 9999


def analyze_gene_domains(
    t: Transcript,
    genome: Dict[str, str],
    pfam_hits: Sequence[Tuple[str, int, int]],
    primary_domain_span: Optional[Tuple[int, int]] = None,
    interpro_hits: Optional[Sequence[Tuple[str, int, int]]] = None,
) -> dict:
    """Build complete protein/CDS-space merged domain & multi-family core-motif map.

    Strictly builds domains in protein -> CDS coordinates from `all.pfam` +
    `all.interpro` (never round-tripping through genomic `domain_span` when
    protein-space hits exist) and merges overlapping CDS intervals via
    `_merge_intervals` so domain lengths are never double-counted.

    If `interpro_hits is None` for a real rice isoform (`LOC_Os*`), lazily
    queries `all.interpro`; unit tests with synthetic transcripts omit disk I/O
    and may optionally fall back to `primary_domain_span` only when both
    `pfam_hits` and `interpro_hits` are empty.
    """
    cds = extract_spliced_cds(t, genome)
    utr3_seq = extract_spliced_3utr(t, genome)
    prot = translate_cds(cds)
    cds_len = len(cds)

    ipr_hits: Sequence[Tuple[str, int, int]]
    if interpro_hits is not None:
        ipr_hits = interpro_hits
    else:
        ipr_hits = _get_cached_interpro_hits(t.isoform)

    # Combine all.pfam + all.interpro strictly in protein -> CDS coordinates
    raw_dom_intervals: List[Tuple[int, int, str]] = []
    seen_raw: Set[Tuple[int, int, str]] = set()
    for acc, p_start, p_end in list(pfam_hits) + list(ipr_hits):
        c1 = max(1, (int(p_start) - 1) * 3 + 1)
        c2 = min(cds_len, int(p_end) * 3)
        if c1 <= c2:
            key = (c1, c2, str(acc))
            if key not in seen_raw:
                seen_raw.add(key)
                raw_dom_intervals.append(key)

    # Clean optional fallback ONLY when no protein-space hits were supplied
    if not raw_dom_intervals and primary_domain_span:
        lo, hi = primary_domain_span
        o1 = t.cds_offset_of_genomic(lo)
        o2 = t.cds_offset_of_genomic(hi)
        if o1 is not None and o2 is not None:
            raw_dom_intervals.append((min(o1, o2), max(o1, o2), "PRIMARY"))
        else:
            hits = []
            for s, e, c1, c2 in t.cds_chain():
                ov_s, ov_e = max(s, lo), min(e, hi)
                if ov_s <= ov_e:
                    if t.strand == "+":
                        hits.append((c1 + (ov_s - s), c1 + (ov_e - s)))
                    else:
                        hits.append((c2 - (ov_e - s), c2 - (ov_s - s)))
            if hits:
                raw_dom_intervals.append(
                    (min(a for a, _ in hits), max(b for _, b in hits), "PRIMARY")
                )

    raw_dom_intervals.sort()
    # Merge overlapping CDS domain intervals so multi-method hits (Pfam + SMART +
    # Gene3D + ProfileScan + TIGR) never double-count domain base pairs!
    dom_intervals = _merge_labeled_intervals(raw_dom_intervals)
    merged_dom_spans = _merge_intervals([(d1, d2) for d1, d2, _ in raw_dom_intervals])

    # Multi-family core DNA-contact motifs (WRKYGQK / WKRYGQK, AP2 YRG/RAYD,
    # bHLH, NAC, HSF, C2H2, Homeodomain)
    raw_accs = {acc for _, _, acc in raw_dom_intervals}
    has_known_tf_dom = bool(raw_accs & _ALL_KNOWN_TF_DOMAINS)

    wrky_motifs_cds: List[Tuple[int, int, str]] = []
    core_motifs_cds: List[Tuple[int, int, str, str]] = []
    for fam_tag, pat in CORE_MOTIF_PATTERNS.items():
        allowed_accs = _MOTIF_FAMILY_DOMAINS[fam_tag]
        for m in re.finditer(pat, prot):
            mc1 = m.start() * 3 + 1
            mc2 = m.end() * 3
            mseq = m.group(0)
            # Anchor short motifs to matching TF domains when known TF domains are annotated
            if has_known_tf_dom:
                in_matching = any(
                    (acc in allowed_accs) and not (mc2 < d1 or mc1 > d2)
                    for d1, d2, acc in raw_dom_intervals
                )
                if not in_matching:
                    continue
            elif raw_dom_intervals:
                # Generic/synthetic domain annotations: require overlap with any domain
                if not any(not (mc2 < d1 or mc1 > d2) for d1, d2, _ in raw_dom_intervals):
                    continue
            core_motifs_cds.append((mc1, mc2, mseq, fam_tag))
            if fam_tag == "WRKY":
                wrky_motifs_cds.append((mc1, mc2, mseq))
    wrky_motifs_cds.sort()
    core_motifs_cds.sort()

    # Exon-exon junctions in 1-based post-ATG mRNA coordinates (CDS + 3'-UTR introns!)
    chain = t.cds_chain()
    five_utr_len = sum(e - s + 1 for s, e in t.five_utr)
    native_3utr_len = sum(e - s + 1 for s, e in t.three_utr)
    if t.exons:
        ex_segs = t.exons if t.strand == "+" else list(reversed(t.exons))
        ejcs_all: List[int] = []
        cum = 0
        for s, e in ex_segs[:-1]:
            cum += (e - s + 1)
            pos_from_atg = cum - five_utr_len
            if pos_from_atg > 0:
                ejcs_all.append(pos_from_atg)
    else:
        ejcs_all = [c2 for (_s, _e, _c1, c2) in chain[:-1]]

    exon_info = []
    for idx, (s, e, c1, c2) in enumerate(chain):
        elen = c2 - c1 + 1
        is_internal = (0 < idx < len(chain) - 1)
        overlaps_dom = any(not (c2 < d1 or c1 > d2) for d1, d2 in merged_dom_spans)
        exon_info.append({
            "idx": idx, "g_start": s, "g_end": e,
            "c1": c1, "c2": c2, "len": elen,
            "symmetric": (elen % 3 == 0),
            "internal": is_internal,
            "has_domain": overlaps_dom,
        })

    return {
        "strand": t.strand,
        "cds": cds,
        "utr3_seq": utr3_seq,
        "prot": prot,
        "cds_len": cds_len,
        "native_3utr_len": native_3utr_len,
        "n_cds_exons": len(chain),
        "n_total_exons": len(t.exons) if t.exons else len(chain),
        "dom_intervals": dom_intervals,
        "raw_dom_intervals": raw_dom_intervals,
        "merged_dom_spans": merged_dom_spans,
        "wrky_motifs_cds": wrky_motifs_cds,
        "core_motifs_cds": core_motifs_cds,
        "ejc_cds_positions": ejcs_all,
        "last_ejc_cds": ejcs_all[-1] if ejcs_all else 0,
        "exon_info": exon_info,
    }


def _kozak_score_monocot(cds: str, pos0: int) -> float:
    """Plant/monocot Kozak strength for an in-frame ATG at 0-based `pos0`.

    Evaluates canonical `-3 A/G`, `+4 G`, and monocot-enriched `+5 C` (`ATGGC`).
    """
    n = len(cds)
    kozak_m3 = (pos0 >= 3 and cds[pos0 - 3] in ("A", "G"))
    kozak_p4 = (pos0 + 3 < n and cds[pos0 + 3] == "G")
    kozak_p5 = (pos0 + 4 < n and cds[pos0 + 4] == "C")
    score = 0.40
    if kozak_m3:
        score += 0.22
    if kozak_p4:
        score += 0.18
    if kozak_p4 and kozak_p5:
        score += 0.12   # monocot ATGGC consensus bonus
    elif kozak_p5:
        score += 0.05
    return min(0.95, score)


def knockout_consequence_profile(
    t: Transcript,
    by_locus: Dict[str, List[Transcript]],
    genome: Dict[str, str],
    gene_dom: dict,
    cut_pos: int,
    protospacer: str,
    strand: str,
) -> dict:
    """Comprehensive knockout-efficacy & escape-resistance profile for 1 guide."""
    # 1) Extract +/-30 bp genomic flank around cut_pos on the guide strand
    cseq = genome[t.chrom]
    clen = len(cseq)
    if strand == "+":
        lo = max(0, cut_pos - 30)
        hi = min(clen, cut_pos + 30)
        flank = cseq[lo:hi]
        c_idx = cut_pos - lo
    else:
        lo = max(0, cut_pos - 31)
        hi = min(clen, cut_pos + 29)
        flank = revcomp(cseq[lo:hi])
        c_idx = hi - cut_pos + 1
    fs = predict_frameshift(flank, c_idx, protospacer)

    # 2) Exact 0-based inter-base break coordinates & +1/-1 frameshift PTC simulation
    cds = gene_dom["cds"]
    utr3_seq = gene_dom.get("utr3_seq")
    if utr3_seq is None:
        utr3_seq = extract_spliced_3utr(t, genome)
    cds_len = gene_dom["cds_len"]
    native_3utr_len = gene_dom.get(
        "native_3utr_len", sum(e - s + 1 for s, e in t.three_utr)
    )
    cds_off = t.cds_offset_of_genomic(cut_pos)
    if cds_off is None:
        cds_off = cds_len

    dsb_genomic = cut_pos if strand == "+" else (cut_pos - 1)
    dsb_cds = cds_off if (strand == t.strand) else max(0, cds_off - 1)
    dsb_cds = min(cds_len, max(0, dsb_cds))

    # +1 templated insertion and -1 deletion at the exact inter-base break dsb_cds
    ins_base = (
        cds[dsb_cds - 1:dsb_cds]
        if (strand == t.strand and dsb_cds > 0)
        else (cds[dsb_cds:dsb_cds + 1] or "A")
    )
    mut_p1 = cds[:dsb_cds] + ins_base + cds[dsb_cds:]
    if dsb_cds > 0 and strand == t.strand:
        mut_m1 = cds[:dsb_cds - 1] + cds[dsb_cds:]
    elif dsb_cds < cds_len:
        mut_m1 = cds[:dsb_cds] + cds[dsb_cds + 1:]
    else:
        mut_m1 = cds[:max(0, dsb_cds - 1)] + cds[dsb_cds:]

    scan_start = max(1, dsb_cds)
    ptc_p1, hit_p1 = _scan_ptc(mut_p1, scan_start)
    ptc_m1, hit_m1 = _scan_ptc(mut_m1, scan_start)
    stop_readthrough = (not hit_p1) or (not hit_m1)

    # Downstream mutated/truncated wild-type fraction: if frameshift reads past
    # native stop without an in-CDS stop, all wild-type sequence downstream of
    # the break is frame-corrupted (NOT trunc_frac = 0.0!).
    mutated_frac = max(0.0, 1.0 - dsb_cds / max(1, cds_len))
    tf_p1 = max(0.0, 1.0 - ptc_p1 / max(1, cds_len)) if hit_p1 else mutated_frac
    tf_m1 = max(0.0, 1.0 - ptc_m1 / max(1, cds_len)) if hit_m1 else mutated_frac
    trunc_frac = 0.5 * (tf_p1 + tf_m1)
    ptc_nt = int(round(0.5 * (min(ptc_p1, len(mut_p1)) + min(ptc_m1, len(mut_m1)))))

    # 3) Plant NMD efficiency (55-nt last-EJC incl. 3'-UTR introns + >=350-nt
    # faux 3'-UTR length including native_3utr_len; Kalyna 2012; Shaul 2015)
    ejcs_wt = gene_dom.get("ejc_cds_positions", [])
    nmd_vals = []
    for ptc, hit_cds, mlen, mut_cds_i, delta in (
        (ptc_p1, hit_p1, len(mut_p1), mut_p1, +1),
        (ptc_m1, hit_m1, len(mut_m1), mut_m1, -1),
    ):
        # Shift all EJCs downstream of the indel break by delta (+1 or -1 nt)
        mut_ejcs = [e + delta if e >= dsb_cds else e for e in ejcs_wt]
        last_ejc_mut = mut_ejcs[-1] if mut_ejcs else 0

        if hit_cds:
            eff_ptc = ptc
            dist_stop = max(0, mlen - eff_ptc) + native_3utr_len
            if mut_ejcs and eff_ptc <= last_ejc_mut - 55:
                v = 0.85 if eff_ptc < 120 else 1.0
            elif dist_stop >= 350:
                v = 0.72
            else:
                v = 0.25
        else:
            # Stop-readthrough into 3' UTR: check for 3'-UTR stop codon / EJC / NSD
            if utr3_seq:
                eff_ptc, hit_utr = _scan_ptc(mut_cds_i + utr3_seq, scan_start)
                if hit_utr:
                    dist_stop = max(0, (mlen + native_3utr_len) - eff_ptc)
                    if mut_ejcs and eff_ptc <= last_ejc_mut - 55:
                        v = 0.90
                    elif dist_stop >= 350:
                        v = 0.72
                    else:
                        v = 0.25
                else:
                    # Non-stop decay (no stop codon before poly-A)
                    v = 0.65
            else:
                v = 0.35
        nmd_vals.append(v)
    nmd_eff = sum(nmd_vals) / len(nmd_vals)

    # 4) Merged protein-space domain & multi-family core-motif destruction
    raw_doms = gene_dom.get("dom_intervals", [])
    merged_spans = gene_dom.get("merged_dom_spans")
    if merged_spans is None:
        merged_spans = _merge_intervals([(d1, d2) for d1, d2, _ in raw_doms])

    if merged_spans:
        total_dom_bp = sum(d2 - d1 + 1 for d1, d2 in merged_spans)
        lost_dom_bp = sum(
            max(0, d2 - max(d1, cds_off) + 1) for d1, d2 in merged_spans
        )
        dom_loss_frac = min(1.0, lost_dom_bp / max(1, total_dom_bp))
        direct_in_any_dom = any(d1 - 30 <= cds_off <= d2 for d1, d2 in merged_spans)
        first_dom_start = merged_spans[0][0]
        last_dom_end = merged_spans[-1][1]
    else:
        total_dom_bp = 0
        dom_loss_frac = trunc_frac
        direct_in_any_dom = False
        first_dom_start = cds_len
        last_dom_end = cds_len

    wrky_motifs = gene_dom.get("wrky_motifs_cds", [])
    wrky_motif_disrupted = (
        all(cds_off <= m_end for _m1, m_end, _ in wrky_motifs)
        if wrky_motifs else None
    )
    core_motifs = gene_dom.get("core_motifs_cds", [])
    if core_motifs:
        core_motif_hit_frac = (
            sum(1 for _m1, m_end, _, _ in core_motifs if cds_off <= m_end)
            / len(core_motifs)
        )
        core_motif_disrupted: Optional[bool] = (core_motif_hit_frac >= 1.0)
    else:
        core_motif_hit_frac = 1.0
        core_motif_disrupted = None

    # 5) Downstream in-frame ATG re-initiation escape risk (Smits 2019; Tuladhar 2019)
    # Scans BOTH before Domain 1 AND between Domain k and Domain k+1 (e.g. ZF-HD
    # dimerization vs Homeodomain, or Group-I WRKY1 vs WRKY2!) using monocot Kozak
    # consensus (incl. +5 C ATGGC bonus). Tracks `post_domain_cut` separately
    # without silently conflating it into `alt_atg_risk`.
    alt_atg_risk = 0.0
    if merged_spans:
        # 5a) Pre-Domain-1 in-frame ATGs (rescues ALL downstream domains)
        if cds_off < first_dom_start:
            start_c = ((cds_off + 2) // 3) * 3
            for pos0 in range(start_c, max(start_c, first_dom_start - 2), 3):
                if cds[pos0:pos0 + 3] == "ATG":
                    r = _kozak_score_monocot(cds, pos0)
                    if r > alt_atg_risk:
                        alt_atg_risk = r
        # 5b) Inter-domain in-frame ATGs between Domain k and Domain k+1
        if len(merged_spans) >= 2:
            for k in range(len(merged_spans) - 1):
                dom_next_start = merged_spans[k + 1][0]
                if cds_off < dom_next_start:
                    scan_lo_nt = max(cds_off, first_dom_start)
                    start_c = ((scan_lo_nt + 2) // 3) * 3
                    down_bp = sum(d2 - d1 + 1 for d1, d2 in merged_spans[k + 1:])
                    dom_weight = min(0.90, max(0.55, down_bp / max(1, total_dom_bp) + 0.30))
                    for pos0 in range(start_c, max(start_c, dom_next_start - 2), 3):
                        if cds[pos0:pos0 + 3] == "ATG":
                            r = _kozak_score_monocot(cds, pos0) * dom_weight
                            if r > alt_atg_risk:
                                alt_atg_risk = r

    post_domain_cut = bool(merged_spans and cds_off > last_dom_end)

    # 6) Exon-skipping symmetry & true internal splice-site safety
    splice_dist = true_splice_boundary_dist(by_locus, t.locus, cut_pos)
    splice_safety = 1.0 if splice_dist >= 25 else max(0.2, splice_dist / 25.0)
    exon_skip_risk = 0.0
    for ex in gene_dom["exon_info"]:
        if ex["c1"] <= cds_off <= ex["c2"]:
            if ex["internal"] and ex["symmetric"] and not ex["has_domain"]:
                exon_skip_risk = 0.55
            elif ex["internal"] and ex["symmetric"] and ex["has_domain"]:
                exon_skip_risk = 0.10  # skipping still deletes DNA-binding domain
            break

    # 7) Isoform coverage (all annotated isoforms in all.gff3)
    isos = by_locus.get(t.locus, [t])
    iso_cds_cov = sum(1 for iso in isos if iso.region_of_genomic(cut_pos) == "CDS") / len(isos)

    # 8) Shi et al. (2015 Nat Biotechnol) true null-allele probability
    if merged_spans:
        in_strict_dom = any(d1 <= cds_off <= d2 for d1, d2 in merged_spans)
        in_core_motif = any(m1 - 6 <= cds_off <= m2 + 6 for m1, m2, _, _ in core_motifs)
        if in_core_motif:
            p_inframe_lof = 0.88
        elif in_strict_dom:
            p_inframe_lof = 0.72
        elif direct_in_any_dom:
            p_inframe_lof = 0.45
        elif cds_off < first_dom_start:
            p_inframe_lof = 0.08
        else:
            p_inframe_lof = 0.05
        dom_ablation_if_fs = max(
            dom_loss_frac,
            0.92 if (in_strict_dom and cds_off <= last_dom_end - 24) else dom_loss_frac,
        )
        p_null_shi = (
            fs["frameshift_prob"] * dom_ablation_if_fs
            + (1.0 - fs["frameshift_prob"]) * p_inframe_lof
        )
    else:
        in_strict_dom = False
        in_core_motif = any(m1 - 6 <= cds_off <= m2 + 6 for m1, m2, _, _ in core_motifs)
        p_inframe_lof = 0.80 if in_core_motif else 0.15
        p_null_shi = (
            fs["frameshift_prob"] * max(trunc_frac, 0.5)
            + (1.0 - fs["frameshift_prob"]) * p_inframe_lof
        )

    # 9) Composite knockout efficacy score in [0, 1]
    escape_risk_eff = max(alt_atg_risk, 0.85 if post_domain_cut else 0.0)
    anti_escape = (
        0.45 * (1.0 - escape_risk_eff)
        + 0.30 * (1.0 - exon_skip_risk)
        + 0.25 * splice_safety
    )
    ko_efficacy = (
        0.44 * p_null_shi
        + 0.16 * fs["frameshift_prob"]
        + 0.20 * anti_escape
        + 0.12 * nmd_eff
        + 0.08 * iso_cds_cov
    )

    # Wire multi-family core_motif_disrupted & wrky_motif_disrupted into ko_efficacy
    if wrky_motif_disrupted is False:
        wrky_hit_frac = (
            sum(1 for _m1, m_end, _ in wrky_motifs if cds_off <= m_end)
            / max(1, len(wrky_motifs))
        )
        ko_efficacy -= 0.06 + 0.06 * (1.0 - wrky_hit_frac)
    elif core_motif_disrupted is False:
        ko_efficacy -= 0.08 * (1.0 - core_motif_hit_frac)
    elif core_motif_disrupted is True and (in_core_motif or dom_loss_frac >= 0.5):
        ko_efficacy += 0.03

    return {
        **fs,
        "cds_offset": cds_off,
        "dsb_genomic": dsb_genomic,
        "dsb_cds": dsb_cds,
        "guide_strand": strand,
        "gene_strand": t.strand,
        "cds_rel_pos": round(cds_off / max(1, cds_len), 4),
        "ptc_nt": ptc_nt,
        "stop_readthrough": stop_readthrough,
        "trunc_frac": round(trunc_frac, 4),
        "native_3utr_len": native_3utr_len,
        "nmd_eff": round(nmd_eff, 4),
        "dom_loss_frac": round(dom_loss_frac, 4),
        "direct_in_any_dom": direct_in_any_dom,
        "in_strict_dom": in_strict_dom,
        "p_inframe_lof": round(p_inframe_lof, 3),
        "p_null_shi": round(min(1.0, max(0.0, p_null_shi)), 4),
        "wrky_motif_disrupted": wrky_motif_disrupted,
        "core_motif_disrupted": core_motif_disrupted,
        "core_motif_hit_frac": round(core_motif_hit_frac, 4),
        "alt_atg_risk": round(alt_atg_risk, 3),
        "post_domain_cut": post_domain_cut,
        "exon_skip_risk": round(exon_skip_risk, 3),
        "splice_dist": splice_dist,
        "splice_safety": round(splice_safety, 4),
        "iso_cds_cov": round(iso_cds_cov, 4),
        "ko_efficacy": round(min(1.0, max(0.0, ko_efficacy)), 4),
    }


def dual_guide_synergy(g1: dict, g2: dict, gene_dom: dict) -> dict:
    """Evaluate paired dual-sgRNA synergy for two guides cutting the same gene.

    Uses exact 0-based inter-base DSB break coordinates:
      `dsb_g   = cut_site if g_strand == "+" else cut_site - 1`
      `dsb_cds = cds_off  if (g_strand == gene_strand) else (cds_off - 1)`
    so `span_genomic_bp = abs(dsb_g2 - dsb_g1)`, `span_cds_bp = abs(dsb_cds2 - dsb_cds1)`,
    and `span_oof = (span_cds_bp % 3 != 0)` are exact for both same-strand and
    opposite-strand guide pairs. Uses merged non-overlapping domain intervals
    for `excised_dom`.
    """
    c1, c2 = int(g1["cut_site"]), int(g2["cut_site"])
    o1, o2 = int(g1["ko"]["cds_offset"]), int(g2["ko"]["cds_offset"])

    s1 = g1.get("strand") or g1["ko"].get("guide_strand") or "+"
    s2 = g2.get("strand") or g2["ko"].get("guide_strand") or "+"
    gene_strand = gene_dom.get("strand") or g1["ko"].get("gene_strand") or g2["ko"].get("gene_strand")
    if gene_strand is None:
        if c1 != c2 and o1 != o2:
            gene_strand = "+" if (c2 - c1) * (o2 - o1) > 0 else "-"
        else:
            gene_strand = "+"

    dsb_g1 = c1 if s1 == "+" else (c1 - 1)
    dsb_g2 = c2 if s2 == "+" else (c2 - 1)
    span_genomic = abs(dsb_g2 - dsb_g1)

    dsb_cds1 = o1 if (s1 == gene_strand) else (o1 - 1)
    dsb_cds2 = o2 if (s2 == gene_strand) else (o2 - 1)
    lo_dsb, hi_dsb = min(dsb_cds1, dsb_cds2), max(dsb_cds1, dsb_cds2)
    span_cds = hi_dsb - lo_dsb
    span_oof = (span_cds % 3 != 0)

    # Fraction of merged DNA-binding domain(s) physically excised between DSBs
    # Excised 1-based inclusive CDS bases are [lo_dsb + 1, hi_dsb].
    merged_spans = gene_dom.get("merged_dom_spans")
    if merged_spans is None:
        merged_spans = _merge_intervals(
            [(d1, d2) for d1, d2, _ in gene_dom.get("dom_intervals", [])]
        )
    if merged_spans:
        total_dom = sum(d2 - d1 + 1 for d1, d2 in merged_spans)
        if span_cds > 0:
            excised_dom = sum(
                max(0, min(d2, hi_dsb) - max(d1, lo_dsb + 1) + 1)
                for d1, d2 in merged_spans
            )
        else:
            excised_dom = 0
        span_dom_frac = min(1.0, excised_dom / max(1, total_dom))
    else:
        span_dom_frac = min(1.0, span_cds / max(1, gene_dom["cds_len"]))

    # Spacing efficiency score for rice dual-cut deletion + gel-shift detectability
    if span_genomic < 50:
        spacing_score = 0.0
    elif 100 <= span_genomic <= 600:
        spacing_score = 1.0
    elif 50 <= span_genomic < 100:
        spacing_score = 0.70 + 0.30 * (span_genomic - 50) / 50.0
    elif 600 < span_genomic <= 1500:
        spacing_score = 1.0 - 0.18 * (span_genomic - 600) / 900.0
    elif 1500 < span_genomic <= 3000:
        spacing_score = 0.82 - 0.22 * (span_genomic - 1500) / 1500.0
    else:
        spacing_score = max(0.35, 0.60 - (span_genomic - 3000) / 10000.0)

    # Frame/domain safety of a clean dual-cut excision
    if span_oof:
        excision_ko_score = 1.0
    elif span_dom_frac >= 0.35 or span_cds >= 180:
        excision_ko_score = 0.88
    else:
        excision_ko_score = 0.45

    p1 = g1["act_score"] * g1["ko"]["ko_efficacy"]
    p2 = g2["act_score"] * g2["ko"]["ko_efficacy"]
    joint_ko_prob = 1.0 - (1.0 - p1) * (1.0 - p2)

    synergy_score = (
        0.45 * joint_ko_prob
        + 0.30 * excision_ko_score
        + 0.25 * spacing_score
    )
    return {
        "span_genomic_bp": span_genomic,
        "span_cds_bp": span_cds,
        "span_oof": span_oof,
        "span_dom_frac": round(span_dom_frac, 4),
        "spacing_score": round(spacing_score, 4),
        "excision_ko_score": round(excision_ko_score, 4),
        "joint_ko_prob": round(joint_ko_prob, 4),
        "synergy_score": round(synergy_score, 4),
    }


# =============================================================================
# 6. RiceIsoformConcordance (RAP-DB 2026-02-05 + Ensembl 57 + PRJDB13649)
# =============================================================================

def _norm_chrom(chrom: str) -> str:
    """Normalize rice chromosome identifiers ('Chr09', 'chr09', 'Chr9', '9') -> '9'."""
    c = chrom.strip()
    if c.lower().startswith("chr"):
        c = c[3:]
    c = c.lstrip("0") or c
    return c


class RiceIsoformConcordance:
    """Fast multi-annotation isoform concordance & expression-weighted CDS model.

    Cross-validates MSU7 guide cut sites against:
    - RAP-DB 2026-02-05 MSU->RAP map (`RAP-MSU_2026-02-05.txt.gz`)
    - RAP-DB 2026-02-05 representative transcript exons
      (`IRGSP-1.0_representative_transcript_exon_2026-02-05.gtf.gz`)
    - Ensembl Plants 57 IRGSP-1.0 CDS models (`Oryza_sativa.IRGSP-1.0.57.gff3.gz`)
    - PRJDB13649 isoform-level RNA-seq counts (`PRJDB13649_transcript_count_matrix.csv`)

    Pass `target_loci` (MSU locus IDs and/or RAP gene IDs) to filter during
    streaming ingestion for < 1 s startup.
    """

    def __init__(
        self,
        target_loci: Optional[Iterable[str]] = None,
        rap_msu_path: Path = RAP_MSU_DEFAULT,
        rap_gtf_path: Path = RAP_GTF_DEFAULT,
        ensembl_gff3_path: Path = ENSEMBL_GFF3_DEFAULT,
        expr_csv_path: Path = PRJDB13649_CSV_DEFAULT,
    ) -> None:
        self.msu_to_rap: Dict[str, List[str]] = {}
        # rap_gene_id -> {transcript_id: (norm_chrom, [(start, end), ...])}
        self.rap_gtf_exons: Dict[str, Dict[str, Tuple[str, List[Tuple[int, int]]]]] = {}
        self.ens_cds: Dict[str, Dict[str, Tuple[str, List[Tuple[int, int]]]]] = {}
        self.ens_canonical: Dict[str, str] = {}
        self.tx_mean_expr: Dict[str, float] = {}

        want_msu: Optional[Set[str]] = None
        want_rap: Optional[Set[str]] = None
        if target_loci is not None:
            want_msu = set()
            want_rap = set()
            for loc in target_loci:
                loc = loc.strip()
                if loc.startswith("LOC_"):
                    want_msu.add(loc.split(".", 1)[0])
                elif loc:
                    want_rap.add(loc.split(".", 1)[0])

        # 1) Load RAP-MSU mapping
        rap_msu_p = Path(rap_msu_path)
        if rap_msu_p.is_file():
            tmp_map: Dict[str, Set[str]] = {}
            with gzip.open(rap_msu_p, "rt", encoding="utf-8") as fh:
                for line in fh:
                    parts = line.rstrip("\n").split("\t")
                    if len(parts) < 2 or parts[1] == "None":
                        continue
                    rap_id = parts[0].strip()
                    for raw_m in parts[1].split(","):
                        msu_loc = raw_m.strip().split(".", 1)[0]
                        if not msu_loc:
                            continue
                        if want_msu is not None and msu_loc not in want_msu and rap_id not in want_rap:
                            continue
                        tmp_map.setdefault(msu_loc, set()).add(rap_id)
            for k, v in tmp_map.items():
                self.msu_to_rap[k] = sorted(v)

        target_raps: Optional[Set[str]] = None
        if want_rap is not None:
            target_raps = set(want_rap)
            for rlist in self.msu_to_rap.values():
                target_raps.update(rlist)

        # 2) Load RAP-DB 2026-02-05 representative transcript exons
        rap_gtf_p = Path(rap_gtf_path)
        if rap_gtf_p.is_file() and (target_raps is None or target_raps):
            with gzip.open(rap_gtf_p, "rt", encoding="utf-8") as fh:
                for line in fh:
                    if "\texon\t" not in line:
                        continue
                    parts = line.split("\t")
                    if len(parts) < 9:
                        continue
                    attr = parts[8]
                    gi = attr.find('gene_id "')
                    if gi < 0:
                        continue
                    ge = attr.find('"', gi + 9)
                    gid = attr[gi + 9:ge]
                    if target_raps is not None and gid not in target_raps:
                        continue
                    ti = attr.find('transcript_id "')
                    if ti < 0:
                        continue
                    te = attr.find('"', ti + 15)
                    tid = attr[ti + 15:te]
                    ch = _norm_chrom(parts[0])
                    s, e = int(parts[3]), int(parts[4])
                    g_dict = self.rap_gtf_exons.setdefault(gid, {})
                    if tid not in g_dict:
                        g_dict[tid] = (ch, [(s, e)])
                    else:
                        g_dict[tid][1].append((s, e))

        # 3) Load Ensembl 57 CDS annotations (filtered strictly to target_raps)
        ens_tx_to_gene: Dict[str, str] = {}
        ens_p = Path(ensembl_gff3_path)
        if ens_p.is_file() and (target_raps is None or target_raps):
            with gzip.open(ens_p, "rt", encoding="utf-8") as fh:
                for line in fh:
                    if not line or line[0] == "#":
                        continue
                    parts = line.split("\t")
                    if len(parts) < 9:
                        continue
                    kind = parts[2]
                    if kind == "mRNA":
                        attr = parts[8]
                        pi = attr.find("Parent=gene:")
                        if pi < 0:
                            continue
                        pe = attr.find(";", pi + 12)
                        gid = attr[pi + 12:pe] if pe >= 0 else attr[pi + 12:].strip()
                        if target_raps is not None and gid not in target_raps:
                            continue
                        ii = attr.find("ID=transcript:")
                        if ii < 0:
                            continue
                        ie = attr.find(";", ii + 14)
                        tid = attr[ii + 14:ie] if ie >= 0 else attr[ii + 14:].strip()
                        ens_tx_to_gene[tid] = gid
                        if "Ensembl_canonical" in attr:
                            self.ens_canonical[gid] = tid
                    elif kind == "CDS":
                        attr = parts[8]
                        pi = attr.find("Parent=transcript:")
                        if pi < 0:
                            continue
                        pe = attr.find(";", pi + 18)
                        tid = attr[pi + 18:pe] if pe >= 0 else attr[pi + 18:].strip()
                        gid = ens_tx_to_gene.get(tid)
                        if gid is None:
                            continue
                        ch = _norm_chrom(parts[0])
                        s, e = int(parts[3]), int(parts[4])
                        g_dict = self.ens_cds.setdefault(gid, {})
                        if tid not in g_dict:
                            g_dict[tid] = (ch, [(s, e)])
                        else:
                            g_dict[tid][1].append((s, e))

        # 4) Load PRJDB13649 isoform-level mean counts for target transcripts
        expr_p = Path(expr_csv_path)
        if expr_p.is_file() and (target_raps is None or ens_tx_to_gene):
            with open(expr_p, encoding="utf-8") as fh:
                fh.readline()  # skip header
                for line in fh:
                    c = line.find(",")
                    if c < 0:
                        continue
                    raw_tid = line[:c].strip()
                    tid = raw_tid[11:] if raw_tid.startswith("transcript:") else raw_tid
                    if target_raps is not None and tid not in ens_tx_to_gene:
                        continue
                    vals = [float(x) for x in line[c + 1:].strip().split(",") if x]
                    if vals:
                        self.tx_mean_expr[tid] = sum(vals) / len(vals)

    def evaluate_cut(self, msu_locus: str, chrom: str, cut_site: int) -> dict:
        """Evaluate RAP-DB 2026 / Ensembl 57 CDS concordance and PRJDB13649
        expression-weighted isoform coverage for a guide cut at `(chrom, cut_site)`."""
        locus_key = msu_locus.split(".", 1)[0]
        rap_ids = self.msu_to_rap.get(locus_key, [])
        if not rap_ids and not locus_key.startswith("LOC_"):
            rap_ids = [locus_key]

        if not rap_ids:
            return {
                "rapdb_id": "",
                "rapdb_cds_concordant": True,
                "ensembl_n_isoforms": 0,
                "ensembl_n_cds_hit": 0,
                "ensembl_constitutive_cds": True,
                "expr_weighted_iso_cov": 1.0,
            }

        n_chr = _norm_chrom(chrom)
        pos = int(cut_site)

        # Pick primary rapdb_id (highest total expression, then Ensembl CDS bp)
        def _rap_rank(rid: str) -> Tuple[float, int, str]:
            ens_txs = self.ens_cds.get(rid, {})
            tot_e = sum(self.tx_mean_expr.get(tid, 0.0) for tid in ens_txs)
            tot_bp = sum(e - s + 1 for (_ch, segs) in ens_txs.values() for s, e in segs)
            return (tot_e, tot_bp, rid)

        primary_rap = max(rap_ids, key=_rap_rank)

        # Gather all transcripts across mapped RAP-DB gene(s) on matching chrom
        rap_gtf_tx: Dict[str, List[Tuple[int, int]]] = {}
        ens_cds_tx: Dict[str, List[Tuple[int, int]]] = {}
        for rid in rap_ids:
            for tid, (ch, segs) in self.rap_gtf_exons.get(rid, {}).items():
                if ch == n_chr:
                    rap_gtf_tx[tid] = segs
            for tid, (ch, segs) in self.ens_cds.get(rid, {}).items():
                if ch == n_chr:
                    ens_cds_tx[tid] = segs

        # Ensembl 57 isoform CDS hits & expression-weighted coverage
        ens_n = len(ens_cds_tx)
        hit_cds: Dict[str, bool] = {
            tid: any(s <= pos <= e for s, e in segs)
            for tid, segs in ens_cds_tx.items()
        }
        ens_hit = sum(1 for v in hit_cds.values() if v)
        ens_constitutive = (ens_hit == ens_n) if ens_n > 0 else True

        if ens_n > 0:
            total_w = sum(self.tx_mean_expr.get(tid, 0.0) for tid in ens_cds_tx)
            if total_w > 0.0:
                hit_w = sum(
                    self.tx_mean_expr.get(tid, 0.0)
                    for tid, is_hit in hit_cds.items()
                    if is_hit
                )
                expr_cov = hit_w / total_w
            else:
                expr_cov = ens_hit / ens_n
        else:
            expr_cov = 1.0

        # RAP-DB 2026-02-05 + Ensembl 57 representative CDS concordance:
        # - For transcripts present in both RAP-DB 2026 GTF and Ensembl 57 CDS,
        #   require cut to lie inside BOTH the Ensembl CDS and 2026 RAP-DB exon
        #   (catches both intronic cuts like LOC_Os09g24820:14813217 and UTR cuts).
        # - For newly added 2026-02-05 RAP-DB transcripts absent from 2022 Ensembl 57
        #   (e.g. LOC_Os11g45850 Os11t0685600-01/-02), accept cuts inside their exons.
        # - If no RAP-DB / Ensembl CDS exists for this locus, default to True.
        if not rap_gtf_tx and not ens_cds_tx:
            rapdb_concordant = True
        else:
            in_shared_rap_cds = any(
                hit_cds[tid] and any(s <= pos <= e for s, e in rap_gtf_tx[tid])
                for tid in ens_cds_tx
                if tid in rap_gtf_tx
            )
            in_new_rap2026_tx = any(
                any(s <= pos <= e for s, e in segs)
                for tid, segs in rap_gtf_tx.items()
                if tid not in ens_cds_tx
            )
            in_ens_only_cds = (not rap_gtf_tx) and any(hit_cds.values())
            rapdb_concordant = bool(
                in_shared_rap_cds or in_new_rap2026_tx or in_ens_only_cds
            )

        return {
            "rapdb_id": primary_rap,
            "rapdb_cds_concordant": rapdb_concordant,
            "ensembl_n_isoforms": ens_n,
            "ensembl_n_cds_hit": ens_hit,
            "ensembl_constitutive_cds": ens_constitutive,
            "expr_weighted_iso_cov": round(expr_cov, 4),
        }
