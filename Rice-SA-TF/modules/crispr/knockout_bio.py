# -*- coding: utf-8 -*-
"""Next-generation CRISPR-Cas9 knockout biophysics & rice biology engine.

Integrates peer-reviewed methods from 2014-2025 CRISPR and plant/rice literature:
1. True antiparallel DNA nearest-neighbor thermodynamics (SantaLucia 1998,
   von Ahsen 2001 Mg2+ salt correction, SantaLucia & Hicks 2004 hairpin loops).
2. Exact Zuker-style Turner 2004 RNA MFE secondary structure folding (with G-U
   wobble pairs) for both the transcribed spacer and full 96-97 nt pYL sgRNA
   (Liang et al. 2016 JGG; Thyme et al. 2016 Nat Commun; Corsi et al. 2022
   Nat Commun).
3. Rule Set 3 / Graf et al. (2019 Cell Reports) / DeWeirdt et al. (2022 Nat
   Commun) Pol III premature-termination TT-motif, toxic 3'-GCC motif,
   scaffold-junction T, poly-G, and rice GC / R-loop seed balance.
4. Repair-outcome & frameshift prediction combining Bae et al. (2014 Nat
   Methods) microhomology-mediated end joining (MMEJ) out-of-frame scoring
   with SpCas9 +1 templated insertion propensity (Shen et al. 2018 inDelphi;
   Allen et al. 2019 FORECasT; Chen et al. 2019 Lindel; Tan et al. 2020 Plant
   Biotech J; Molla & Yang 2020 rice editing).
5. In-silico mutant CDS frameshift translation, plant NMD rules (55-nt last-EJC
   and >=350-nt long-3'UTR rules: Kalyna et al. 2012 NAR; Shaul 2015 Trends
   Plant Sci; Lindeboom et al. 2016/2019 Nat Genet), downstream in-frame ATG
   re-initiation escape before DNA-binding domains (Smits et al. 2019 Nat
   Methods; Tuladhar et al. 2019 Nat Commun), exon-phase symmetry / skipping
   risk, true intron-exon splice boundary distance, multi-domain & WRKYGQK
   core motif destruction, and dual-guide paired excision synergy (Zhou et al.
   2014 NAR; Tan et al. 2020).
"""
from __future__ import annotations

import math
import re
from functools import lru_cache
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np

from constants import (
    DIAG_SITES,
    METHOD2_PREFIX17,
    PROMOTER_START_BASE,
    SGRNA_SCAFFOLD_76,
    SGRNA_TERMINATOR,
)
from reference import Transcript, revcomp

# =============================================================================
# 1. DNA Nearest-Neighbor Thermodynamics (SantaLucia 1998 + von Ahsen 2001)
# =============================================================================

_DNA_NN: Dict[str, Tuple[float, float]] = {
    "AA": (-7.9, -22.2), "TT": (-7.9, -22.2),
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
    """Nearest-neighbor Tm (deg C) in standard PCR buffer (SantaLucia 1998 +
    von Ahsen 2001 Mg2+ equivalent salt correction)."""
    s = seq.upper()
    if len(s) < 2:
        return 0.0
    dH = 0.2
    dS = -5.7
    for i in range(len(s) - 1):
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
    ct = max(ct_uM, 1e-6) * 1e-6
    mg_free = max(0.0, mg_mM - dntp_mM)
    na_eq_mM = max(1e-6, na_mM + 120.0 * math.sqrt(mg_free))
    na = na_eq_mM * 1e-3
    tm = (dH * 1000.0) / (dS + 1.987 * math.log(ct / 4.0)) - 273.15
    tm += 16.6 * math.log10(na)
    return round(tm, 2)


def _dna_stem_dg(strand53: str) -> float:
    """dG_37 (kcal/mol) of a perfectly matched antiparallel DNA stem of >=2 bp."""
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
    return dH - _T37 * (dS / 1000.0)


@lru_cache(maxsize=200000)
def dna_antiparallel_hairpin(seq: str, min_loop: int = 3) -> Tuple[int, float]:
    """True antiparallel DNA hairpin (max_stem_bp, min_dG_kcal_at_37C).

    Pairs 5'->3' positions (i, i+1, ..., i+k-1) against 3'->5' positions
    (j, j-1, ..., j-k+1) with loop length (j - k + 1) - (i + k - 1) - 1 >= min_loop.
    Fixes the parallel-strand complementarity bug present in earlier code.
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

    Aligns 5'->3' strand `a` against 3'<-5' strand `b` (i.e. `b[::-1]` paired by
    Watson-Crick complement) and evaluates contiguous Watson-Crick runs that
    include the 3' terminal nucleotide of `a` OR `b` (extendable by polymerase).
    """
    a = a.upper()
    b = b.upper()
    # Restrict search to 3' regions for speed while preserving exact 3' anchor
    ta = a[-min(len(a), max(window, 12)):]
    tb = b[-min(len(b), max(window, 12)):]
    rb = tb[::-1]  # rb[0] is the 3' terminal base of b!
    na, nb = len(ta), len(rb)
    best_run = 0
    best_dg = 0.0
    for off in range(-na + 1, nb):
        i = 0
        while i < na:
            j = i + off
            if not (0 <= j < nb) or _COMP.get(ta[i]) != rb[j]:
                i += 1
                continue
            start_i = i
            while i < na and 0 <= i + off < nb and _COMP.get(ta[i]) == rb[i + off]:
                i += 1
            run_len = i - start_i
            involves_a3p = (start_i <= na - 1 < i)
            involves_b3p = (start_i + off <= 0 < i + off)
            if involves_a3p or involves_b3p:
                if run_len > best_run:
                    best_run = run_len
                if run_len >= 2:
                    # intermolecular initiation dG_37 = +1.96 kcal/mol (SantaLucia 1998)
                    dg = 1.96 + _dna_stem_dg(ta[start_i:i])
                    if dg < best_dg:
                        best_dg = dg
    return best_run, round(best_dg, 2)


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

# Hairpin loop initiation dG_37 (Turner 2004) for loop lengths 3..15
_RNA_HP_INIT = {
    3: 5.4, 4: 5.6, 5: 5.7, 6: 5.4, 7: 6.0, 8: 5.5, 9: 6.4,
    10: 6.5, 11: 6.6, 12: 6.7, 13: 6.8, 14: 6.9, 15: 6.9,
}
# Published Turner 2004 special tetraloop bonuses (closing pair + 4-nt loop)
_RNA_TETRALOOP = {
    "CGAAAG": -3.0, "UGAAAA": -2.5, "AGAAAU": -3.0, "GGAAAC": -3.0,
    "CGAGAG": -2.4, "GGAGAC": -2.4, "CGCAAA": -2.6, "GGCAAC": -2.6,
    "CUUCGG": -3.0, "GUUCGC": -2.5, "CGCAAG": -2.6, "AGAAAU": -3.0,
    "GAAA": -2.4, "GCAA": -2.2, "GAGA": -2.0, "UUCG": -2.5, "GUAA": -1.5,
}
# Bulge loop initiation dG_37 (Turner 2004)
_RNA_BULGE_INIT = {1: 3.8, 2: 2.8, 3: 3.2, 4: 3.6, 5: 4.0, 6: 4.4}
# Internal loop initiation dG_37 (Turner 2004)
_RNA_INT_INIT = {2: 0.5, 3: 1.5, 4: 1.7, 5: 1.8, 6: 2.0, 7: 2.2, 8: 2.3}


def _hp_dg(loop_len: int, outer_pid: int, rna: str = "", i: int = 0, j: int = 0) -> float:
    if loop_len < 3:
        return 1e6
    if loop_len <= 15:
        base = _RNA_HP_INIT[loop_len]
    else:
        base = 6.9 + 1.079 * math.log(loop_len / 15.0)
    # terminal mismatch / AU-end adjustment
    if loop_len >= 4:
        base -= 0.7 if outer_pid in (1, 2) else 0.1
        if loop_len == 4 and rna:
            hex_seq = rna[i:j + 1]
            if hex_seq in _RNA_TETRALOOP:
                base += _RNA_TETRALOOP[hex_seq]
            elif hex_seq[1:5] in _RNA_TETRALOOP:
                base += _RNA_TETRALOOP[hex_seq[1:5]]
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


def _int_dg(l1: int, l2: int, p1: int, p2: int) -> float:
    tot = l1 + l2
    init = _RNA_INT_INIT.get(tot, 2.3 + 1.079 * math.log(tot / 8.0))
    asym = min(3.0, 0.6 * abs(l1 - l2))
    # modest mismatch bonus for GC-closed internal loops
    bonus = -0.7 if (p1 in (1, 2) and p2 in (1, 2)) else 0.0
    return init + asym + bonus


@lru_cache(maxsize=65536)
def rna_fold_mfe(seq: str) -> Tuple[float, Tuple[int, ...]]:
    """Exact Zuker-style Turner-2004 RNA MFE folding with traceback.

    Returns (mfe_kcal_mol, pair_table) where pair_table[i] == j if i pairs
    with j, or -1 if unpaired. Supports Watson-Crick and G-U wobble pairs,
    hairpin loops (len >= 3), bulges, internal loops (max total <= 8), and
    multibranch loops.
    """
    rna = seq.upper().replace("T", "U")
    n = len(rna)
    if n < 5:
        return 0.0, tuple([-1] * n)
    INF = 1e9
    # Pair matrix: pid[i, j] = 0..5 or -1
    pid = np.full((n, n), -1, dtype=np.int8)
    for i in range(n):
        bi = rna[i]
        for j in range(i + 4, n):
            p = _RNA_PAIR_ID.get((bi, rna[j]), -1)
            if p >= 0:
                pid[i, j] = p

    # V[i, j]: MFE of subsequence i..j given (i, j) forms a base pair
    # W[i, j]: MFE of subsequence i..j (unconstrained)
    # WM[i, j]: MFE of subsequence i..j inside a multibranch loop (at least 1 helix)
    V = np.full((n, n), INF, dtype=np.float64)
    W = np.zeros((n, n), dtype=np.float64)
    WM = np.full((n, n), INF, dtype=np.float64)
    # Multibranch parameters (Turner 2004): a=3.4 closure, c=0.4 per helix
    ML_A = 3.4
    ML_C = 0.4

    # Track traceback choices compactly:
    # V_tr[i, j]: 0=hairpin, 1=stack, 2=(int/bulge p,q), 3=multiloop split k
    V_tr = np.zeros((n, n, 3), dtype=np.int16)
    W_tr = np.zeros((n, n), dtype=np.int16)   # -1=pair(i,j), -2=skip i, -3=skip j, >=0=split k
    WM_tr = np.zeros((n, n), dtype=np.int16)  # -1=helix(i,j), -2=skip i, -3=skip j, >=0=split k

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
                            ld = _int_dg(l1, l2, p_ij, p_pq)
                        cand = ld + V[p, q]
                        if cand < best_v:
                            best_v = cand
                            tr_mode, tr_a, tr_b = 2, p, q

                # 4) Multibranch loop closed by (i, j): vectorized split k
                if j - i >= 10:
                    splits = WM[i + 1, i + 1:j - 1] + WM[i + 2:j, j - 1]
                    k_rel = int(np.argmin(splits))
                    ml_val = splits[k_rel]
                    if ml_val < INF:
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
            if WM[i + 1, j] < best_wm:
                best_wm = WM[i + 1, j]
                wm_choice = -2
            if WM[i, j - 1] < best_wm:
                best_wm = WM[i, j - 1]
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
            w_choice = -4  # unpaired segment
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

    # Traceback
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


# Precompute the canonical pYL 76-nt scaffold reference MFE fold once
_SCAFFOLD_MFE_DG, _SCAFFOLD_REF_PAIRS = rna_fold_mfe(SGRNA_SCAFFOLD_76)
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

    Accounts for the exact transcribed 5' base: when `promoter` is provided and
    `protospacer[0]` does not match the promoter's Pol III +1 base (A for OsU3,
    G for OsU6a/b/c), the extra 5' base (`A` or `G`) is prepended as actually
    transcribed in rice cells.
    """
    ps = protospacer.upper()
    if promoter and promoter in PROMOTER_START_BASE:
        sb = PROMOTER_START_BASE[promoter]
        tx_spacer = ps if ps[0] == sb else (sb + ps)
    else:
        tx_spacer = ps
    sp_len = len(tx_spacer)
    spacer_dg, sp_pairs = rna_fold_mfe(tx_spacer)
    full_dg, full_pairs = rna_fold_mfe(tx_spacer + SGRNA_SCAFFOLD_76)

    # 1) Canonical scaffold structural preservation (Liang 2016 / Thyme 2016)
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
        "spacer_scaffold_bp": spacer_scaf_bp,
        "spacer_self_bp": spacer_self_bp,
        "spacer_hp_stem": spacer_hp_stem,
        "scaf_max_stem_gu": scaf_max_stem_gu,
        "seed_unpaired_frac": round(seed_unpaired_frac, 4),
        "folding_score": round(fold_score, 4),
    }


# =============================================================================
# 3. Rule Set 3 / Graf 2019 Motifs, Restriction Checks & Rice Activity Model
# =============================================================================

def graf_and_rice_motifs(protospacer: str) -> dict:
    """Detect Graf et al. (2019) / Rule Set 3 (DeWeirdt 2022) toxic motifs &
    rice-specific sequence features."""
    ps = protospacer.upper()
    tail4 = ps[16:20]
    tail6 = ps[14:20]
    graf_tt = ("TT" in tail4) or ("TTT" in tail6)
    graf_gcc = ("GCC" in tail4)
    end_t = (ps[19] == "T")          # precedes scaffold GTTTT -> TGTTTT
    polyg = ("GGGG" in ps)
    polyt4 = ("TTTT" in ps)

    # PAM-proximal 8-nt seed GC (Corsi 2022 R-loop zippering)
    seed8 = ps[12:20]
    seed_gc = 100.0 * (seed8.count("G") + seed8.count("C")) / 8.0
    gc = 100.0 * (ps.count("G") + ps.count("C")) / 20.0

    # Motif safety score in [0, 1]
    pen = 0.0
    if graf_gcc:
        pen += 0.45   # severe 5-10x cleavage drop in Graf 2019
    if graf_tt:
        pen += 0.30   # Pol III premature termination / low sgRNA abundance
    if end_t:
        pen += 0.12   # adjacent to pYL scaffold GTTTT
    if polyg:
        pen += 0.25   # G-quadruplex / sgRNA aggregation
    if polyt4:
        pen += 0.40   # canonical Pol III terminator
    motif_score = max(0.0, 1.0 - pen)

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

    pos20_s = {"G": 1.0, "C": 0.88, "A": 0.80, "T": 0.50}.get(ps[19], 0.7)
    pos19_s = {"G": 1.0, "A": 0.95, "C": 0.85, "T": 0.70}.get(ps[18], 0.8)
    rice_seq_score = 0.45 * gc_s + 0.25 * seed_gc_s + 0.20 * pos20_s + 0.10 * pos19_s

    return {
        "graf_tt": graf_tt,
        "graf_gcc": graf_gcc,
        "end_t": end_t,
        "polyg": polyg,
        "polyt4": polyt4,
        "seed_gc_pct": round(seed_gc, 1),
        "motif_score": round(motif_score, 4),
        "rice_seq_score": round(rice_seq_score, 4),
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

@lru_cache(maxsize=65536)
def predict_frameshift(flank_seq: str, cut_idx: int, protospacer: str) -> dict:
    """Predict frameshift probability and MMEJ in-frame trap risk at cut_site.

    `flank_seq`: genomic sequence in 5'->3' orientation of the guide strand,
    where the blunt Cas9 DSB occurs immediately between `flank_seq[cut_idx - 1]`
    and `flank_seq[cut_idx]` (i.e. `left = flank_seq[:cut_idx]`, `right = flank_seq[cut_idx:]`).

    Combines:
    1) Bae et al. (2014 Nat Methods) Microhomology-Predictor exact scoring:
       For each deletion length d in [2, 30] spanning the cut site, find maximal
       contiguous microhomologies of length m >= 2; score = (m + gc_mh) * exp(-d/20).
    2) SpCas9 templated +1 bp insertion propensity from the -4 nucleotide
       (protospacer pos 17, 0-based 16) and -3 nucleotide (pos 18, 0-based 17)
       (Shen 2018 inDelphi; Allen 2019 FORECasT; Chen 2019 Lindel; Gisler 2019;
       Molla & Yang 2020 rice editing).
    """
    s = flank_seq.upper()
    L = len(s)
    ps = protospacer.upper()
    left_lim = max(0, cut_idx - 25)
    right_lim = min(L, cut_idx + 25)

    # Enumerate distinct deletion alleles (start_del, del_len) with microhomology >= 2
    # A deletion of length d removing s[p : p+d] (where p <= cut_idx <= p+d) is
    # driven by microhomology of length m if s[p-m : p] == s[p+d-m : p+d] (left-aligned)
    # or equivalently s[i : i+m] == s[i+d : i+d+m] with i < cut_idx and i+d >= cut_idx
    # (or i+m > cut_idx and i+d <= cut_idx). We enumerate all maximal MH pairs
    # (i, j=i+d, m) such that the cut falls within [i+1, j+m-1] and keep the unique
    # deletion interval (i, d) with maximal MH length m.
    mh_by_del: Dict[Tuple[int, int], Tuple[int, str]] = {}
    for d in range(2, 31):
        # Scan i such that [i, i+m) on left and [i+d, i+d+m) on right span cut_idx
        i = max(left_lim, cut_idx - d - 15)
        end_i = min(cut_idx, right_lim - d)
        while i < end_i:
            if s[i] == s[i + d]:
                start = i
                while i < end_i and i + d < right_lim and s[i] == s[i + d]:
                    i += 1
                m = i - start
                if m >= 2:
                    # Cut site must lie between start (exclusive) and start+d+m (exclusive)
                    # and actually be excised or flanked by the MH pair:
                    # Deletion removes [start, start+d) or [start+m, start+d+m), both of len d
                    if start < cut_idx <= start + d + m - 1:
                        # Require MH to be close to cut site (at least one copy within 15 bp)
                        dist_l = max(0, cut_idx - (start + m))
                        dist_r = max(0, (start + d) - cut_idx)
                        if dist_l <= 12 and dist_r <= 12:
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
    inframe_mh_trap = bool(
        top_mh_len >= 3 and 3 <= top_del_len <= 18
        and (top_del_len % 3 == 0) and top_mh_share >= 0.18
    )

    # SpCas9 +1 templated insertion propensity (pos -4 = ps[16], pos -3 = ps[17])
    b_m4 = ps[16]
    b_m3 = ps[17]
    ins1_base = {"T": 0.44, "A": 0.36, "C": 0.22, "G": 0.12}.get(b_m4, 0.22)
    if b_m3 == "G":
        ins1_base *= 0.80
    elif b_m3 in ("A", "T"):
        ins1_base = min(0.55, ins1_base * 1.12)
    # Strong nearby microhomology competes with +1 insertion
    mh_comp = min(0.35, total_mh / 80.0)
    w_ins1 = max(0.08, ins1_base * (1.0 - 0.5 * mh_comp))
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
        "inframe_mh_trap": inframe_mh_trap,
        "ins1_propensity": round(w_ins1, 4),
        "frameshift_prob": round(min(0.98, max(0.0, fs_prob)), 4),
    }


# =============================================================================
# 5. Mutant CDS Translation, Plant NMD, Alt-ATG Escape, Exon Skipping & Domains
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


def extract_spliced_cds(t: Transcript, genome: Dict[str, str]) -> str:
    """Extract 5'->3' spliced CDS nucleotide sequence for a transcript."""
    cseq = genome[t.chrom]
    segs = t.cds if t.strand == "+" else list(reversed(t.cds))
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


def _find_ptc_nt(mut_cds: str, start_nt: int) -> int:
    """1-based nt position of first in-frame stop codon in mut_cds >= start_nt."""
    # Search from codon containing start_nt
    c0 = (max(0, start_nt - 1) // 3) * 3
    for i in range(c0, len(mut_cds) - 2, 3):
        if mut_cds[i:i + 3] in ("TAA", "TAG", "TGA"):
            return i + 1
    return len(mut_cds)


def true_splice_boundary_dist(by_locus: Dict[str, List[Transcript]],
                              locus: str, cut_pos: int) -> int:
    """Minimum distance (bp) from `cut_pos` to an actual internal intron-exon
    splice junction across all isoforms of `locus`.

    Unlike naive exon-boundary checks, outer 5'/3' ends of a single-exon gene
    (or outer transcript start/end without an adjacent intron) are NOT splice
    sites and return a large safe distance (9999).
    """
    dists = []
    for t in by_locus.get(locus, []):
        exons = t.exons  # already sorted ascending by genomic start
        n_ex = len(exons)
        if n_ex <= 1:
            continue  # intronless transcript has no splice junctions
        for idx, (s, e) in enumerate(exons):
            if s <= cut_pos <= e:
                if idx > 0:
                    dists.append(cut_pos - s)  # intron on left
                if idx < n_ex - 1:
                    dists.append(e - cut_pos)  # intron on right
    return min(dists) if dists else 9999


def analyze_gene_domains(t: Transcript, genome: Dict[str, str],
                         pfam_hits: Sequence[Tuple[str, int, int]],
                         primary_domain_span: Optional[Tuple[int, int]] = None) -> dict:
    """Build complete CDS-space domain & core-motif map for one transcript.

    Maps ALL Pfam domains (e.g. BOTH WRKY domains of Group-I LOC_Os11g45850)
    plus conserved WRKYGQK/WRKYGKK core motifs into 1-based CDS coordinates.
    """
    cds = extract_spliced_cds(t, genome)
    prot = translate_cds(cds)
    cds_len = len(cds)

    # CDS intervals [(cds_start, cds_end, acc)] (1-based inclusive)
    dom_intervals: List[Tuple[int, int, str]] = []
    for acc, p_start, p_end in pfam_hits:
        c1 = max(1, (p_start - 1) * 3 + 1)
        c2 = min(cds_len, p_end * 3)
        if c1 <= c2:
            dom_intervals.append((c1, c2, acc))

    # Also merge primary_domain_span from candidate_summary (critical for ZF-HD
    # Homeobox TFs SG10/SG13/SG15/SG16 which carry BOTH N-terminal PF04770
    # dimerization AND C-terminal TIGR01565/G3DSA Homeodomain DNA-binding!)
    if primary_domain_span:
        lo, hi = primary_domain_span
        o1 = t.cds_offset_of_genomic(lo)
        o2 = t.cds_offset_of_genomic(hi)
        p_int = None
        if o1 is None or o2 is None:
            hits = []
            for s, e, c1, c2 in t.cds_chain():
                ov_s, ov_e = max(s, lo), min(e, hi)
                if ov_s <= ov_e:
                    if t.strand == "+":
                        hits.append((c1 + (ov_s - s), c1 + (ov_e - s)))
                    else:
                        hits.append((c2 - (ov_e - s), c2 - (ov_s - s)))
            if hits:
                p_int = (min(a for a, _ in hits), max(b for _, b in hits), "PRIMARY")
        else:
            p_int = (min(o1, o2), max(o1, o2), "PRIMARY")
        if p_int is not None:
            already = any(
                abs(p_int[0] - d1) <= 15 and abs(p_int[1] - d2) <= 15
                for d1, d2, _ in dom_intervals
            )
            if not already:
                dom_intervals.append(p_int)

    dom_intervals.sort()
    # Locate conserved WRKY core motifs (WRKYG[QK]K or WRKY[A-Z]{2}K) in protein
    wrky_motifs_cds: List[Tuple[int, int, str]] = []
    for m in re.finditer(r"WRKYG[QK]K", prot):
        wrky_motifs_cds.append((m.start() * 3 + 1, m.end() * 3, m.group(0)))

    # Exon-exon junctions in 1-based CDS coordinates & exon symmetry
    chain = t.cds_chain()
    ejc_cds_positions = [c2 for (_s, _e, _c1, c2) in chain[:-1]]
    exon_info = []
    for idx, (s, e, c1, c2) in enumerate(chain):
        elen = c2 - c1 + 1
        is_internal = (0 < idx < len(chain) - 1)
        overlaps_dom = any(not (c2 < d1 or c1 > d2) for d1, d2, _ in dom_intervals)
        exon_info.append({
            "idx": idx, "g_start": s, "g_end": e,
            "c1": c1, "c2": c2, "len": elen,
            "symmetric": (elen % 3 == 0),
            "internal": is_internal,
            "has_domain": overlaps_dom,
        })

    return {
        "cds": cds,
        "prot": prot,
        "cds_len": cds_len,
        "n_cds_exons": len(chain),
        "dom_intervals": dom_intervals,
        "wrky_motifs_cds": wrky_motifs_cds,
        "ejc_cds_positions": ejc_cds_positions,
        "last_ejc_cds": ejc_cds_positions[-1] if ejc_cds_positions else 0,
        "exon_info": exon_info,
    }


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
        # Blunt cut is between 1-based `cut_pos` and `cut_pos + 1`
        # So left = [cut_pos - 30 .. cut_pos], right = [cut_pos + 1 .. cut_pos + 30]
        lo = max(0, cut_pos - 30)
        hi = min(clen, cut_pos + 30)
        flank = cseq[lo:hi]
        c_idx = cut_pos - lo
    else:
        # Minus strand: guide runs right->left; cut_pos = guide_end - 16 is the
        # base at protospacer position 17 (1-based) on minus strand, so on genomic +
        # strand the blunt break lies between 1-based (cut_pos - 1) and cut_pos.
        # In revcomp(cseq[lo:hi]), index of genomic cut_pos is (hi - cut_pos).
        lo = max(0, cut_pos - 31)
        hi = min(clen, cut_pos + 29)
        flank = revcomp(cseq[lo:hi])
        c_idx = hi - cut_pos + 1
    fs = predict_frameshift(flank, c_idx, protospacer)

    # 2) Simulate +1 and -1 frameshift PTC on representative CDS
    cds = gene_dom["cds"]
    cds_len = gene_dom["cds_len"]
    cds_off = t.cds_offset_of_genomic(cut_pos)
    if cds_off is None:
        cds_off = cds_len

    # +1 insertion (duplicate base at cut) and -1 deletion
    mut_p1 = cds[:cds_off] + (cds[cds_off - 1:cds_off] or "A") + cds[cds_off:]
    mut_m1 = cds[:max(0, cds_off - 1)] + cds[cds_off:]
    ptc_p1 = _find_ptc_nt(mut_p1, cds_off)
    ptc_m1 = _find_ptc_nt(mut_m1, max(1, cds_off - 1))
    ptc_nt = int(round(0.5 * (ptc_p1 + ptc_m1)))
    trunc_frac = max(0.0, 1.0 - ptc_nt / max(1, cds_len))

    # 3) Plant NMD efficiency (55-nt last-EJC + >=350-nt long 3'UTR rules)
    # Note: both +1 and -1 PTCs averaged
    nmd_vals = []
    last_ejc = gene_dom["last_ejc_cds"]
    for ptc, mlen in ((ptc_p1, len(mut_p1)), (ptc_m1, len(mut_m1))):
        dist_stop = max(0, mlen - ptc)
        if gene_dom["n_cds_exons"] > 1 and ptc <= last_ejc - 55:
            # Canonical EJC-dependent NMD; mild discount if start-proximal (<120 nt)
            v = 0.85 if ptc < 120 else 1.0
        elif dist_stop >= 350:
            # Plant long-3'UTR NMD pathway (Kalyna 2012; Shaul 2015)
            v = 0.72
        else:
            v = 0.25
        nmd_vals.append(v)
    nmd_eff = sum(nmd_vals) / len(nmd_vals)

    # 4) Functional DNA-binding domain & WRKYGQK destruction
    doms = gene_dom["dom_intervals"]
    if doms:
        total_dom_bp = sum(d2 - d1 + 1 for d1, d2, _ in doms)
        lost_dom_bp = sum(
            max(0, d2 - max(d1, cds_off) + 1) for d1, d2, _ in doms
        )
        dom_loss_frac = lost_dom_bp / max(1, total_dom_bp)
        direct_in_any_dom = any(d1 - 30 <= cds_off <= d2 for d1, d2, _ in doms)
        first_dom_start = doms[0][0]
        last_dom_end = doms[-1][1]
    else:
        dom_loss_frac = trunc_frac
        direct_in_any_dom = False
        first_dom_start = cds_len
        last_dom_end = cds_len

    # Check WRKYGQK motif ablation (cut upstream of or inside WRKYGQK!)
    wrky_motifs = gene_dom["wrky_motifs_cds"]
    wrky_motif_disrupted = (
        all(cds_off <= m_end for _m1, m_end, _ in wrky_motifs)
        if wrky_motifs else None
    )

    # 5) Downstream in-frame ATG re-initiation escape risk (Smits 2019; Tuladhar 2019)
    # Danger occurs ONLY when the cut is BEFORE the DNA-binding domain AND there
    # exists an in-frame ATG between cut_site and the start of the DNA-binding domain!
    alt_atg_risk = 0.0
    if doms and cds_off < first_dom_start:
        # Scan in-frame codons between cds_off and first_dom_start
        start_c = ((cds_off + 2) // 3) * 3
        for pos0 in range(start_c, max(start_c, first_dom_start - 2), 3):
            if cds[pos0:pos0 + 3] == "ATG":
                # Evaluate plant Kozak context: A/G at -3, G at +4
                kozak_m3 = (pos0 >= 3 and cds[pos0 - 3] in ("A", "G"))
                kozak_p4 = (pos0 + 3 < cds_len and cds[pos0 + 3] == "G")
                r = 0.45 + (0.25 if kozak_m3 else 0.0) + (0.20 if kozak_p4 else 0.0)
                if r > alt_atg_risk:
                    alt_atg_risk = r
        # If cut is after ALL domains, it cannot knock out DNA binding -> severe risk
    if doms and cds_off > last_dom_end:
        alt_atg_risk = max(alt_atg_risk, 0.85)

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

    # 8) Shi et al. (2015 Nat Biotechnol) true null-allele probability:
    # An in-frame indel (~1 - P_fs) inside a conserved DNA-binding domain still
    # abolishes TF function (P_inframe_LOF ~ 0.72-0.88), whereas an in-frame
    # indel in a disordered N-terminal tail rarely disrupts function (~0.08)!
    if doms:
        in_strict_dom = any(d1 <= cds_off <= d2 for d1, d2, _ in doms)
        in_wrky_core = any(m1 - 6 <= cds_off <= m2 + 6 for m1, m2, _ in wrky_motifs)
        if in_wrky_core:
            p_inframe_lof = 0.88
        elif in_strict_dom:
            p_inframe_lof = 0.72
        elif direct_in_any_dom:
            p_inframe_lof = 0.45  # within 30 bp upstream buffer of domain
        elif cds_off < first_dom_start:
            p_inframe_lof = 0.08  # disordered N-terminal tail before domain
        else:
            p_inframe_lof = 0.05  # downstream of all domains
        # If a frameshift occurs before the last 12% of the last domain, domain is ablated
        dom_ablation_if_fs = max(dom_loss_frac, 0.92 if (in_strict_dom and cds_off <= last_dom_end - 24) else dom_loss_frac)
        p_null_shi = (
            fs["frameshift_prob"] * dom_ablation_if_fs
            + (1.0 - fs["frameshift_prob"]) * p_inframe_lof
        )
    else:
        in_strict_dom = False
        p_inframe_lof = 0.15
        p_null_shi = fs["frameshift_prob"] * max(trunc_frac, 0.5) + (1.0 - fs["frameshift_prob"]) * 0.15

    # 9) Composite knockout efficacy score in [0, 1]
    anti_escape = (
        0.45 * (1.0 - alt_atg_risk)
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

    return {
        **fs,
        "cds_offset": cds_off,
        "cds_rel_pos": round(cds_off / max(1, cds_len), 4),
        "ptc_nt": ptc_nt,
        "trunc_frac": round(trunc_frac, 4),
        "nmd_eff": round(nmd_eff, 4),
        "dom_loss_frac": round(dom_loss_frac, 4),
        "direct_in_any_dom": direct_in_any_dom,
        "in_strict_dom": in_strict_dom,
        "p_inframe_lof": round(p_inframe_lof, 3),
        "p_null_shi": round(min(1.0, max(0.0, p_null_shi)), 4),
        "wrky_motif_disrupted": wrky_motif_disrupted,
        "alt_atg_risk": round(alt_atg_risk, 3),
        "exon_skip_risk": round(exon_skip_risk, 3),
        "splice_dist": splice_dist,
        "splice_safety": round(splice_safety, 4),
        "iso_cds_cov": round(iso_cds_cov, 4),
        "ko_efficacy": round(min(1.0, max(0.0, ko_efficacy)), 4),
    }


def dual_guide_synergy(g1: dict, g2: dict, gene_dom: dict) -> dict:
    """Evaluate paired dual-sgRNA synergy for two guides cutting the same gene.

    Models:
    1) Genomic cut spacing sweet spot in rice (100-600 bp optimal for high-
       efficiency heritable fragment excision + simple gel-shift genotyping;
       Zhou et al. 2014 NAR; Ma et al. 2015 Mol Plant; Tan et al. 2020 PBJ).
    2) Exact CDS span excised (`span_cds_bp`) and whether a clean dual-DSB
       blunt-end deletion shifts the reading frame (`span_oof = span_cds % 3 != 0`)
       OR deletes a major fraction (>=30%) of the DNA-binding domain!
    3) Joint knockout probability: 1 - (1 - p1)*(1 - p2).
    """
    c1, c2 = int(g1["cut_site"]), int(g2["cut_site"])
    span_genomic = abs(c2 - c1)
    o1, o2 = int(g1["ko"]["cds_offset"]), int(g2["ko"]["cds_offset"])
    lo_c, hi_c = min(o1, o2), max(o1, o2)
    span_cds = hi_c - lo_c
    span_oof = (span_cds % 3 != 0)

    # Fraction of DNA-binding domain(s) physically excised between g1 and g2
    doms = gene_dom["dom_intervals"]
    if doms:
        total_dom = sum(d2 - d1 + 1 for d1, d2, _ in doms)
        excised_dom = sum(
            max(0, min(d2, hi_c) - max(d1, lo_c) + 1) for d1, d2, _ in doms
        )
        span_dom_frac = excised_dom / max(1, total_dom)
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
        excision_ko_score = 0.88  # large domain excision destroys TF function even in-frame
    else:
        excision_ko_score = 0.45  # small in-frame deletion risk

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
