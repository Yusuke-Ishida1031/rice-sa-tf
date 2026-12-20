# -*- coding: utf-8 -*-
"""aleph31 CRISPRoff/uCRISPR R-loop thermodynamic bulge audit (read-only).

Adapted into main's fusion layer from aleph31 Pro V2 ``offtarget_pro.py``
(source branch ``aleph31_pro @ 2630951a``, author Aleph31).  The
``score_rloop_bulge`` thermodynamic ensemble and the 100%-complete
``BulgeOffTargetIndex`` (NGG+NAG+NGA; 1-bp bulge <=2 mm; contiguous 2-bp
bulge <=1 mm; NGA 1-bp <=1 mm) are kept verbatim.  This wrapper adds a
read-only per-guide audit (``audit_guides_thermo_bulge``) and CLI; it never
changes canonical CRISPR-Bulge gates or the formal guide set.

Model summary
-------------
- Sugimoto (1995) RNA:DNA nearest-neighbour hybrid free energy;
- SantaLucia (1998) DNA:DNA target-opening free energy;
- positional Cas9 R-loop mismatch and bulge steric penalties;
- matched homopolymer/repeat slippage degeneracy -RT ln(L_run);
- PAM energy/licensing Boltzmann cleavage occupancy ``thermo_prob``;
- calibrated ensemble ``bulge_score = max(cfd_bulge, 0.85*thermo_prob + 0.15*cfd_bulge)``.

Audit thresholds are deliberately reported as signals only:
  high  : max bulge_score >= 0.60
  watch : 0.25 <= max bulge_score < 0.60
  pass  : max bulge_score < 0.25
(0.25 is the "severe/borderline" level used in aleph31's own report; this
is NOT a validated exclusion threshold.)
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import re
import sys
import time
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Set, Tuple

import numpy as np

_HERE = Path(__file__).resolve().parent
_CRISPR_DIR = _HERE.parent
for _p in (str(_HERE), str(_CRISPR_DIR)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

from cfd import _MM as CFD_MM  # noqa: E402
from cfd import _PAM as CFD_PAM  # noqa: E402
# ---------------------------------------------------------------------------
# Sequence encoding & uint32 CSR bit layout
# ---------------------------------------------------------------------------
_BASE_IDX = {"A": 0, "C": 1, "G": 2, "T": 3}
_DECODE = np.array(list("ACGT"), dtype="U1")
_COMP_STR = {"A": "T", "T": "A", "C": "G", "G": "C"}

# Packed uint32 site layout:
#   chr_idx (5 bits, 0..31) << 27 | minus (1 bit) << 26 | pam_pos0 (26 bits)
# pam_pos0 is the 0-based leftmost coordinate of the 3-nt PAM on the + strand:
#   + strand: PAM = arr[pam_pos0 : pam_pos0 + 3] (NGG / NAG / NGA)
#   - strand: PAM = arr[pam_pos0 : pam_pos0 + 3] (CCN / CTN / TCN = RC(NGG/NAG/NGA))
_B_MINUS = np.uint32(26)
_B_CHR = np.uint32(27)
_M_POS = np.uint32((1 << 26) - 1)
_M_CHR = np.uint32(0x1F)
_N_BUCKETS = 1 << 20  # 4^10 = 1,048,576 10-mer buckets

# ---------------------------------------------------------------------------
# Empirical CFD-Bulge Weights (Lin 2014 NAR; Tsai 2015; Lin 2020 CRISPR-Net)
# Indexed by 0-based position 0..19 along the 20-nt protospacer
# (0 = PAM-distal pos 1, 19 = PAM-proximal pos 20).
# ---------------------------------------------------------------------------
_DNA_BULGE_W = (
    0.80, 0.78, 0.74, 0.68, 0.60, 0.54, 0.50, 0.46, 0.44, 0.44,
    0.44, 0.46, 0.50, 0.56, 0.64, 0.72, 0.80, 0.88, 0.92, 0.84,
)
_RNA_BULGE_W = (
    0.82, 0.80, 0.75, 0.68, 0.60, 0.52, 0.48, 0.44, 0.42, 0.42,
    0.42, 0.44, 0.48, 0.54, 0.62, 0.72, 0.82, 0.90, 0.94, 0.84,
)
_BULGE_2BP_SCALE = 0.42   # 2-bp bulge empirical attenuation vs 1-bp bulge
_BULGE_MM_DAMP = 0.70     # extra penalty per substitution mismatch alongside a bulge

# ---------------------------------------------------------------------------
# CRISPRoff / uCRISPR R-Loop Thermodynamic Parameters (37 C, 1 M NaCl)
# ---------------------------------------------------------------------------
_RT_37 = 0.0019872041 * 310.15  # 0.61632 kcal/mol at 310.15 K (37 C)

# Sugimoto et al. (1995) Biochemistry 34:11211-11216, Table 2:
# r(5'-XY-3') / d(3'-X'Y'-5') RNA:DNA nearest-neighbor dG_37 (kcal/mol);
# keys use 'T' for 'U' on the 5'->3' guide/protospacer strand.
_SUGIMOTO_1995_DG = {
    "AA": -1.0, "AC": -2.1, "AG": -1.8, "AT": -0.9,
    "CA": -0.9, "CC": -2.1, "CG": -1.7, "CT": -0.9,
    "GA": -1.3, "GC": -2.7, "GG": -2.9, "GT": -1.1,
    "TA": -0.6, "TC": -1.5, "TG": -1.6, "TT": -0.2,
}
_SUGIMOTO_INIT_DG = 3.1

# SantaLucia (1998) PNAS 95:1460-1465 unified DNA:DNA NN dG_37 (kcal/mol)
_SANTALUCIA_1998_DG = {
    "AA": -1.00, "TT": -1.00, "AT": -0.88, "TA": -0.58,
    "CA": -1.45, "TG": -1.45, "GT": -1.44, "AC": -1.44,
    "CT": -1.28, "AG": -1.28, "GA": -1.30, "TC": -1.30,
    "CG": -2.17, "GC": -2.24, "GG": -1.84, "CC": -1.84,
}
_SANTALUCIA_INIT_DG = 2.0

# Fast 4x4 numeric lookup tables (A=0, C=1, G=2, T=3) for NN energy steps
_SUG_MAT = np.zeros((4, 4), dtype=np.float64)
_SL_MAT = np.zeros((4, 4), dtype=np.float64)
for _b1, _i1 in _BASE_IDX.items():
    for _b2, _i2 in _BASE_IDX.items():
        _SUG_MAT[_i1, _i2] = _SUGIMOTO_1995_DG[_b1 + _b2]
        _SL_MAT[_i1, _i2] = _SANTALUCIA_1998_DG[_b1 + _b2]

# Positional Cas9 R-loop mismatch barrier (0=PAM-distal .. 19=PAM-proximal, kcal/mol)
# Captures 3'->5' R-loop nucleation & strong seed sensitivity (Boyle 2017; uCRISPR 2019).
_POS_MM_PEN = (
    0.20, 0.25, 0.35, 0.45, 0.60, 0.75, 0.90, 1.05, 1.25, 1.45,
    1.65, 1.85, 2.10, 2.30, 2.50, 2.60, 2.65, 2.55, 2.40, 2.00,
)

# Positional Cas9 bulge steric profile (0=PAM-distal .. 19=PAM-proximal, kcal/mol)
# Bimodal: tolerant at frayable distal end (0-3) & flexible HNH/REC2 proximal
# pocket (15-19), stricter in rigid REC3 mid-channel (6-12) (Lin 2014 NAR).
_POS_BULGE_PEN = (
    0.15, 0.25, 0.35, 0.50, 0.70, 0.95, 1.25, 1.45, 1.60, 1.65,
    1.65, 1.55, 1.35, 1.10, 0.85, 0.55, 0.35, 0.20, 0.15, 0.50,
)

# PAM recognition energy & pre-binding licensing factor (Alkan 2018; Doench 2016)
_PAM_DG = {"GG": 0.0, "AG": 1.4, "GA": 2.2}
_PAM_LICENSE = {"GG": 1.0, "AG": 0.45, "GA": 0.15}
_PAM_CLASS = {"GG": "NGG", "AG": "NAG", "GA": "NGA"}

_ALPHA_DNA_OPEN = 0.45      # Cas9 cleft DNA-unwinding attenuation factor
_DG_CLEAVE_THRESH = -8.2    # R-loop cleavage midpoint dG_B (kcal/mol)
_T_EFF_CLEAVE = 1.10 * _RT_37

# ---------------------------------------------------------------------------
# Rice biological region weights V2 (calibrated to biological consequence)
# ---------------------------------------------------------------------------
REGION_BIO_WEIGHT = {
    "CDS": 5.0,
    "splice_site": 4.5,
    "splice": 4.5,
    "five_prime_UTR": 2.5,
    "ncRNA_high": 2.5,
    "promoter": 1.8,
    "ncRNA": 1.8,
    "three_prime_UTR": 1.5,
    "upstream": 1.4,
    "downstream": 0.8,
    "intron": 0.4,
    "intergenic": 0.10,
    "transposon": 0.08,
}

_REGION_PRIORITY = {
    "CDS": 6,
    "splice_site": 5,
    "five_prime_UTR": 4,
    "ncRNA_high": 4,
    "promoter": 3,
    "ncRNA": 3,
    "three_prime_UTR": 2,
    "intron": 1,
    "upstream": 1,
    "downstream": 1,
    "intergenic": 0,
    "transposon": 0,
}

_HIGH_NCRNA_BIOTYPES = frozenset({
    "pre_miRNA", "miRNA", "tRNA", "rRNA", "snRNA", "snoRNA",
    "SRP_RNA", "RNase_MRP_RNA",
})

_TE_REGEX = re.compile(
    r"transposon|transposase|gag-pol|copia|gypsy|mudr|retrotransposon|en/spm|helitron",
    re.IGNORECASE,
)

# Pre-build fast numeric CFD mismatch lookup table: (pos0, g_code, d_code) -> float
_CFD_MM_TABLE = np.ones((20, 4, 4), dtype=np.float64)
for _pos0 in range(20):
    for _gb, _gi in _BASE_IDX.items():
        _gl = "U" if _gb == "T" else _gb
        for _db, _di in _BASE_IDX.items():
            if _gi == _di:
                _CFD_MM_TABLE[_pos0, _gi, _di] = 1.0
            else:
                _CFD_MM_TABLE[_pos0, _gi, _di] = float(
                    CFD_MM.get(f"r{_gl}:d{_COMP_STR[_db]},{_pos0 + 1}", 0.0)
                )


def _encode_seq(seq: str) -> np.ndarray:
    arr = np.frombuffer(seq.encode("ascii"), dtype=np.uint8)
    out = np.full(len(arr), 4, dtype=np.uint8)
    for ch, v in _BASE_IDX.items():
        out[arr == ord(ch)] = v
    return out


def _cfd_mm_weight(pos0: int, guide_base: str, off_base: str) -> float:
    if guide_base == off_base:
        return 1.0
    gl = "U" if guide_base == "T" else guide_base
    return float(CFD_MM.get(f"r{gl}:d{_COMP_STR[off_base]},{pos0 + 1}", 0.0))


def _seed10_code_tuple(bases: Sequence[int]) -> int:
    c = 0
    for b in bases:
        c = (c << 2) | int(b)
    return c


def _prefix_suffix_mm(
    a_pref: np.ndarray,
    b_pref: np.ndarray,
    a_suff: np.ndarray,
    b_suff: np.ndarray,
    b_start: int,
    b_end: int,
) -> np.ndarray:
    """Compute exact mismatch counts for all bulge positions b in [b_start, b_end)
    simultaneously in O(M * L) without copying per-position slices.

    a_pref, a_suff have shape (M, L); b_pref, b_suff have shape (L,).
    For each position b:
      mm[:, b - b_start] = sum(a_pref[:, :b] != b_pref[:b])
                         + sum(a_suff[:, b:] != b_suff[b:])
    """
    m, ell = a_pref.shape
    mp = (a_pref != b_pref[None, :]).astype(np.int16)
    ms = (a_suff != b_suff[None, :]).astype(np.int16)

    pref_c = np.zeros((m, ell + 1), dtype=np.int16)
    np.cumsum(mp, axis=1, out=pref_c[:, 1:])

    suff_c = np.zeros((m, ell + 1), dtype=np.int16)
    suff_c[:, :ell] = np.cumsum(ms[:, ::-1], axis=1)[:, ::-1]

    return pref_c[:, b_start:b_end] + suff_c[:, b_start:b_end]


def _compute_run_len_rna(g: np.ndarray, dna: np.ndarray, b0: int, bsize: int) -> int:
    """True matched slippage degeneracy L_run >= 1 for an RNA bulge of size
    `bsize` at 0-based guide indices [b0 .. b0 + bsize - 1].

    Shifting left by 1 keeps the aligned RNA:DNA sequence identical iff
    g[b0 - j] == g[b0 - j + bsize] AND g[b0 - j] matches dna[b0 - j].
    """
    n_left = 0
    j = 1
    while b0 - j >= 0:
        idx = b0 - j
        if g[idx] == g[idx + bsize] and g[idx] == dna[idx]:
            n_left += 1
            j += 1
        else:
            break
    n_right = 0
    j = 0
    dna_len = len(dna)
    while b0 + bsize + j < 20 and b0 + j < dna_len:
        if g[b0 + bsize + j] == g[b0 + j] and g[b0 + bsize + j] == dna[b0 + j]:
            n_right += 1
            j += 1
        else:
            break
    return 1 + n_left + n_right


def _compute_run_len_dna(g: np.ndarray, dna: np.ndarray, b0: int, bsize: int) -> int:
    """True matched slippage degeneracy L_run >= 1 for a DNA bulge of size
    `bsize` at 0-based target DNA indices [b0 .. b0 + bsize - 1] in dna21/dna22.
    """
    n_left = 0
    j = 1
    while b0 - j >= 0:
        idx = b0 - j
        if dna[idx] == dna[idx + bsize] and dna[idx] == g[idx]:
            n_left += 1
            j += 1
        else:
            break
    n_right = 0
    j = 0
    dna_len = len(dna)
    while b0 + bsize + j < dna_len and b0 + j < 20:
        if dna[b0 + bsize + j] == dna[b0 + j] and dna[b0 + bsize + j] == g[b0 + j]:
            n_right += 1
            j += 1
        else:
            break
    return 1 + n_left + n_right


def score_rloop_bulge(
    g: np.ndarray,
    dna_full: np.ndarray,
    bulge_type: str,
    b0: int,
    bulge_pos1: int,
    pam2: str,
    run_len: int,
) -> Tuple[float, float, float, float]:
    """Compute (dg_rloop, thermo_prob, cfd_bulge, bulge_score) for one hit.

    Parameters
    ----------
    g          : uint8[20] guide bases (0..3)
    dna_full   : uint8[18|19|21|22] target protospacer bases (0..3)
    bulge_type : 'RNA_1bp', 'DNA_1bp', 'RNA_2bp', or 'DNA_2bp'
    b0         : 0-based bulge start index (in `g` for RNA, in `dna_full` for DNA)
    bulge_pos1 : unified 1-based bulge position (1..20)
    pam2       : last two bases of PAM ('GG', 'AG', 'GA')
    run_len    : homopolymer/repeat slippage degeneracy L_run >= 1
    """
    is_rna = bulge_type.startswith("RNA")
    bsz = 1 if bulge_type.endswith("1bp") else 2

    if is_rna:
        aln_g = np.concatenate((g[:b0], g[b0 + bsz:]))
        aln_d = dna_full
        bw = _RNA_BULGE_W[min(19, b0)] * (1.0 if bsz == 1 else _BULGE_2BP_SCALE)
    else:
        aln_g = g
        aln_d = np.concatenate((dna_full[:b0], dna_full[b0 + bsz:]))
        bw = _DNA_BULGE_W[min(19, max(0, b0 - 1))] * (1.0 if bsz == 1 else _BULGE_2BP_SCALE)

    # Moderated empirical slippage boost scaled by log(L_run)
    if run_len >= 2:
        bw = min(0.96, bw * (1.0 + 0.42 * math.log(run_len)))

    pam_w = float(CFD_PAM.get(pam2, 0.0))
    ell = len(aln_g)
    matched = (aln_g == aln_d)

    # 1. Empirical CFD-bulge mismatch product & mismatch list
    mm_w = 1.0
    dg_mm = 0.0
    for i in range(ell):
        if not matched[i]:
            if is_rna:
                gp = i if i < b0 else i + bsz
            else:
                gp = i
            if gp > 19:
                gp = 19
            gi = int(aln_g[i])
            di = int(aln_d[i])
            mm_w *= _CFD_MM_TABLE[gp, gi, di] * _BULGE_MM_DAMP
            # Wobble pairs: rG:dT (g=G(2), d=A(0)) or rU:dG (g=T(3), d=G(2))
            wobble = (gi == 2 and di == 0) or (gi == 3 and di == 2)
            dg_mm += _POS_MM_PEN[gp] * (0.45 if wobble else 1.0)

    cfd_bulge = round(bw * pam_w * mm_w, 4)

    # 2. Sugimoto (1995) RNA:DNA hybrid energy over intact Watson-Crick stacks
    dg_h = _SUGIMOTO_INIT_DG
    for i in range(ell - 1):
        step = _SUG_MAT[aln_g[i], aln_g[i + 1]]
        if matched[i] and matched[i + 1]:
            if i == b0 - 1:
                if bsz == 1:
                    dg_h += step * (0.55 if run_len >= 2 else 0.25)
            else:
                dg_h += step
        else:
            gp_i = (i if i < b0 else i + bsz) if is_rna else i
            if gp_i < 3:
                dg_h += step * 0.35

    # 3. Bulge loop free energy (Turner initiation + Cas9 steric profile - RT ln L_run)
    g_idx = min(19, max(0, bulge_pos1 - 1))
    if bsz == 1:
        dg_bulge = (
            2.8
            + _POS_BULGE_PEN[g_idx]
            - _RT_37 * math.log(max(1, run_len))
            - (0.55 if run_len >= 2 else 0.0)
        )
    else:
        dg_bulge = (
            4.6
            + 1.15 * _POS_BULGE_PEN[g_idx]
            - _RT_37 * math.log(max(1, run_len))
            - (0.35 if run_len >= 2 else 0.0)
        )

    # 4. SantaLucia (1998) target DNA:DNA opening energy
    dg_o = _SANTALUCIA_INIT_DG + float(
        _SL_MAT[dna_full[:-1], dna_full[1:]].sum()
    )
    dg_open = -_ALPHA_DNA_OPEN * dg_o

    # 5. PAM energy + licensing + Boltzmann cleavage occupancy
    dg_pam = _PAM_DG.get(pam2, 5.0)
    dg_rloop = dg_h + dg_open + dg_mm + dg_bulge + dg_pam
    x = (dg_rloop - _DG_CLEAVE_THRESH) / _T_EFF_CLEAVE
    if x > 60.0:
        p_boltz = 0.0
    elif x < -60.0:
        p_boltz = 1.0
    else:
        p_boltz = 1.0 / (1.0 + math.exp(x))

    thermo_prob = round(_PAM_LICENSE.get(pam2, 0.0) * p_boltz, 4)
    bulge_score = round(max(cfd_bulge, 0.85 * thermo_prob + 0.15 * cfd_bulge), 4)
    return round(dg_rloop, 3), thermo_prob, cfd_bulge, bulge_score


# =============================================================================
# BulgeOffTargetIndex V2: Dual Split-Seed uint32 CSR Index (NGG + NAG + NGA)
# =============================================================================

class BulgeOffTargetIndex:
    """100%-complete dual split-seed CSR bulge index across NGG + NAG + NGA PAMs.

    Maintains two compact `uint32` CSR tables (~1.03 GB total for 12 rice chrs):
    - `prox_offsets` / `prox_sites`: indexed by 10-nt PAM-proximal `dna21[11:21]`
    - `dist_offsets` / `dist_sites`: indexed by 10-nt PAM-distal   `dna21[1:11]`

    Supports 100%-complete pigeonhole scanning of:
    - 1-bp DNA/RNA bulges with <= 2 mismatches on NGG + NAG;
    - Contiguous 2-bp DNA/RNA bulges with <= 1 mismatch on NGG + NAG;
    - 1-bp DNA/RNA bulges with <= 1 mismatch on NGA PAMs.
    """

    def __init__(
        self,
        genome: Dict[str, str],
        include_nag: bool = True,
        include_nga: bool = True,
    ):
        self.genome = genome
        self.chr_names = sorted(genome)
        if len(self.chr_names) > 32:
            raise ValueError("BulgeOffTargetIndex uint32 layout supports at most 32 chromosomes")
        self.include_nag = include_nag
        self.include_nga = include_nga
        self._build()

    @staticmethod
    def _valid_window(arr: np.ndarray, w: int) -> np.ndarray:
        """Boolean array of length len(arr) - w + 1; True iff arr[i:i+w] is N-free."""
        is_n = (arr > 3).astype(np.int32)
        csum = np.empty(len(arr) + 1, dtype=np.int32)
        csum[0] = 0
        np.cumsum(is_n, out=csum[1:])
        return (csum[w:] - csum[:-w]) == 0

    @staticmethod
    def _valid24(arr: np.ndarray) -> np.ndarray:
        """Backward-compatible helper for 24-nt N-free window validity."""
        return BulgeOffTargetIndex._valid_window(arr, 24)

    def _pam_positions(self, arr: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
        """Return (f_pam0, r_pam0): 0-based PAM positions on + and - strands
        having a valid N-free 21-nt footprint (dna18 + 3-nt PAM) and matching
        enabled PAM classes (NGG, optional NAG, optional NGA)."""
        n = len(arr)
        if n < 21:
            empty = np.empty(0, dtype=np.int64)
            return empty, empty
        v21 = self._valid_window(arr, 21)

        # + strand: pam_pos0 = k + 18 for k in 0..n-21
        p1 = arr[19:n - 1]
        p2 = arr[20:n]
        f_mask = (p1 == 2) & (p2 == 2)  # NGG
        if self.include_nag:
            f_mask |= (p1 == 0) & (p2 == 2)  # NAG
        if self.include_nga:
            f_mask |= (p1 == 2) & (p2 == 0)  # NGA
        f_pam0 = np.nonzero(v21 & f_mask)[0] + 18

        # - strand: pam_pos0 = k for k in 0..n-21 (PAM on + is CCN / CTN / TCN)
        q0 = arr[:n - 20]
        q1 = arr[1:n - 19]
        r_mask = (q0 == 1) & (q1 == 1)  # CCN = RC(NGG)
        if self.include_nag:
            r_mask |= (q0 == 1) & (q1 == 3)  # CTN = RC(NAG)
        if self.include_nga:
            r_mask |= (q0 == 3) & (q1 == 1)  # TCN = RC(NGA)
        r_pam0 = np.nonzero(v21 & r_mask)[0]
        return f_pam0, r_pam0

    @staticmethod
    def _rolling_10mer(arr: np.ndarray, minus: bool) -> np.ndarray:
        """Compute rolling 20-bit 10-mer hash array (uint32[n-9]) sequentially.
        For minus=False: c10[i] = code(arr[i : i+10]).
        For minus=True : c10[i] = code(RC(arr[i : i+10])).
        Only queried at N-free positions so masking with `& 3` is exact."""
        n = len(arr)
        if n < 10:
            return np.empty(0, dtype=np.uint32)
        a32 = (arr & np.uint8(3)).astype(np.uint32)
        if not minus:
            c10 = a32[:n - 9].copy()
            for k in range(1, 10):
                c10 <<= np.uint32(2)
                c10 |= a32[k:n - 9 + k]
            return c10
        rc32 = np.uint32(3) - a32
        del a32
        c10 = rc32[9:].copy()
        for k in range(8, -1, -1):
            c10 <<= np.uint32(2)
            c10 |= rc32[k:n - 9 + k]
        return c10

    @staticmethod
    def _filter_dist_valid(arr: np.ndarray, pam0: np.ndarray, minus: bool) -> np.ndarray:
        """Subset of `pam0` (already valid21) whose distal 10-mer (dna20[0:10])
        is in-bounds and N-free (i.e. valid23)."""
        if pam0.size == 0:
            return pam0
        if not minus:
            inb = pam0 >= 20
            sub = pam0[inb]
            if sub.size == 0:
                return sub
            ok = (arr[sub - 20] < 4) & (arr[sub - 19] < 4)
            return sub[ok]
        n = len(arr)
        inb = pam0 + 23 <= n
        sub = pam0[inb]
        if sub.size == 0:
            return sub
        ok = (arr[sub + 21] < 4) & (arr[sub + 22] < 4)
        return sub[ok]

    @staticmethod
    def _pack_u32(pam0: np.ndarray, ci: int, minus: bool) -> np.ndarray:
        if pam0.size == 0:
            return np.empty(0, dtype=np.uint32)
        prefix = (np.uint32(ci) << _B_CHR) | (np.uint32(1 if minus else 0) << _B_MINUS)
        return prefix | pam0.astype(np.uint32)

    @staticmethod
    def _scatter_csr(
        seeds: np.ndarray,
        sites: np.ndarray,
        dst_sites: np.ndarray,
        cursor: np.ndarray,
    ) -> None:
        if seeds.size == 0:
            return
        order = np.argsort(seeds, kind="quicksort")
        s_ord = seeds[order]
        v_ord = sites[order]
        del order
        c_loc = np.bincount(s_ord, minlength=_N_BUCKETS).astype(np.uint32)
        starts = np.empty(_N_BUCKETS, dtype=np.uint32)
        starts[0] = 0
        np.cumsum(c_loc[:-1], out=starts[1:])
        within = np.arange(s_ord.size, dtype=np.uint32) - starts[s_ord]
        dst_idx = cursor[s_ord] + within
        dst_sites[dst_idx] = v_ord
        cursor += c_loc

    def _build(self) -> None:
        self.coded: Dict[str, np.ndarray] = {}
        prox_counts = np.zeros(_N_BUCKETS, dtype=np.uint32)
        dist_counts = np.zeros(_N_BUCKETS, dtype=np.uint32)

        # Pass 1: encode chromosomes and count bucket sizes (low peak RAM)
        for ci, cname in enumerate(self.chr_names):
            arr = _encode_seq(self.genome[cname])
            if len(arr) >= (1 << 26):
                raise ValueError(f"Chromosome {cname} exceeds 26-bit uint32 position limit")
            self.coded[cname] = arr
            f_pam0, r_pam0 = self._pam_positions(arr)
            for pam0, is_minus in ((f_pam0, False), (r_pam0, True)):
                if pam0.size == 0:
                    continue
                c10 = self._rolling_10mer(arr, minus=is_minus)
                ps = c10[pam0 + 3] if is_minus else c10[pam0 - 10]
                prox_counts += np.bincount(ps, minlength=_N_BUCKETS).astype(np.uint32)
                del ps
                d_pam0 = self._filter_dist_valid(arr, pam0, minus=is_minus)
                if d_pam0.size:
                    ds = c10[d_pam0 + 13] if is_minus else c10[d_pam0 - 20]
                    dist_counts += np.bincount(ds, minlength=_N_BUCKETS).astype(np.uint32)
                    del ds
                del c10

        self.prox_offsets = np.empty(_N_BUCKETS + 1, dtype=np.uint32)
        self.prox_offsets[0] = 0
        np.cumsum(prox_counts, out=self.prox_offsets[1:])
        self.prox_sites = np.empty(int(self.prox_offsets[-1]), dtype=np.uint32)

        self.dist_offsets = np.empty(_N_BUCKETS + 1, dtype=np.uint32)
        self.dist_offsets[0] = 0
        np.cumsum(dist_counts, out=self.dist_offsets[1:])
        self.dist_sites = np.empty(int(self.dist_offsets[-1]), dtype=np.uint32)

        # Pass 2: scatter per-chromosome into CSR tables using fast introsort
        prox_cur = self.prox_offsets[:-1].copy()
        dist_cur = self.dist_offsets[:-1].copy()
        for ci, cname in enumerate(self.chr_names):
            arr = self.coded[cname]
            f_pam0, r_pam0 = self._pam_positions(arr)
            for pam0, is_minus in ((f_pam0, False), (r_pam0, True)):
                if pam0.size == 0:
                    continue
                c10 = self._rolling_10mer(arr, minus=is_minus)
                ps = c10[pam0 + 3] if is_minus else c10[pam0 - 10]
                p_packed = self._pack_u32(pam0, ci, minus=is_minus)
                self._scatter_csr(ps, p_packed, self.prox_sites, prox_cur)
                del ps, p_packed

                d_pam0 = self._filter_dist_valid(arr, pam0, minus=is_minus)
                if d_pam0.size:
                    ds = c10[d_pam0 + 13] if is_minus else c10[d_pam0 - 20]
                    d_packed = self._pack_u32(d_pam0, ci, minus=is_minus)
                    self._scatter_csr(ds, d_packed, self.dist_sites, dist_cur)
                    del ds, d_packed
                del c10

        # Backward-compatible attribute so `len(bidx.index)` works seamlessly
        self.index = self.prox_sites
        self.n_sites = int(self.prox_sites.size)
        self.index_bytes = int(
            self.prox_offsets.nbytes
            + self.prox_sites.nbytes
            + self.dist_offsets.nbytes
            + self.dist_sites.nbytes
        )

    @staticmethod
    def _add_1mm_keys(target: Set[int], seq10: List[int]) -> None:
        target.add(_seed10_code_tuple(seq10))
        for i in range(10):
            orig = seq10[i]
            for alt in range(4):
                if alt != orig:
                    seq10[i] = alt
                    target.add(_seed10_code_tuple(seq10))
            seq10[i] = orig

    @classmethod
    def _query_dual_keys(
        cls, g: Sequence[int], max_mm: int = 2, include_2bp: bool = True
    ) -> Tuple[np.ndarray, np.ndarray]:
        """Generate provably 100%-complete (prox_keys, dist_keys) for pigeonhole
        dual split-seed retrieval.

        Covers 100% of:
        - 1-bp RNA bulge (b in 1..19, incl. PAM-adjacent b=19 / pos 20) + <= max_mm;
        - 1-bp DNA bulge (b in 1..20) + <= max_mm;
        - Contiguous 2-bp RNA bulge (b in 1..18) + <= 1 mm (when include_2bp);
        - Contiguous 2-bp DNA bulge (b in 1..20) + <= 1 mm (when include_2bp).
        """
        g_list = [int(x) for x in g]
        prox: Set[int] = set()
        dist: Set[int] = set()

        # --- Proximal 10-mer keys (P = dna21[11:21] = dna20[10:20]) ---
        # 1) Exact g[10:20] (+ 1-mm variants when max_mm >= 2 or include_2bp)
        seed_p = list(g_list[10:20])
        if max_mm >= 2 or include_2bp:
            cls._add_1mm_keys(prox, seed_p)
        else:
            prox.add(_seed10_code_tuple(seed_p))

        # 2) 1-bp RNA bulge in proximal half (b in 10..19, incl. PAM-adjacent b=19!)
        for b in range(10, 20):
            prox.add(_seed10_code_tuple(g_list[9:b] + g_list[b + 1:20]))

        # 3) 1-bp DNA bulge in proximal half (b in 11..20, 0 prox mm)
        for b in range(11, 21):
            pref = g_list[11:b]
            suff = g_list[b:20]
            for x in range(4):
                prox.add(_seed10_code_tuple(pref + [x] + suff))

        # --- Distal 10-mer keys (D = dna21[1:11] = dna20[0:10]) ---
        # 4) Exact g[1:11] (+ 1-mm variants when max_mm >= 2): catches ALL prox DNA
        #    1-bp bulges (b in 11..20) with up to 2 mm (incl. 2 seed mm or 1+1 mm)!
        seed_d1 = list(g_list[1:11])
        if max_mm >= 2:
            cls._add_1mm_keys(dist, seed_d1)
        else:
            dist.add(_seed10_code_tuple(seed_d1))

        # 5) 1-bp DNA bulge in distal half (b in 1..10, 0 distal mm): catches
        #    distal DNA bulge + 2 proximal mm (when max_mm >= 2) or +1 prox mm
        for b in range(1, 11):
            pref = g_list[1:b]
            suff = g_list[b:10]
            for x in range(4):
                dist.add(_seed10_code_tuple(pref + [x] + suff))

        # 6) 1-bp RNA bulge in proximal half (b in 9..19, incl. b=19!):
        #    pat19[0:9] = g[0:9], so D = [x] + s where dist(s, g[0:9]) <= (1 if max_mm>=2 else 0)
        g09 = list(g_list[0:9])
        for x in range(4):
            dist.add(_seed10_code_tuple([x] + g09))
        if max_mm >= 2:
            for i in range(9):
                orig = g09[i]
                for alt in range(4):
                    if alt != orig:
                        g09[i] = alt
                        for x in range(4):
                            dist.add(_seed10_code_tuple([x] + g09))
                g09[i] = orig

        # 7) 1-bp RNA bulge in distal half (b in 1..8, 0 distal mm):
        #    catches distal RNA bulge + 2 proximal mm (or +1 prox mm when max_mm==1)
        for b in range(1, 9):
            s9 = g_list[0:b] + g_list[b + 1:10]
            for x in range(4):
                dist.add(_seed10_code_tuple([x] + s9))

        # --- Additional keys for contiguous 2-bp DNA/RNA bulge + <= 1 mm ---
        if include_2bp:
            # 8) 2-bp RNA bulge in proximal half (b in 9..18):
            #    m_R == 0 -> P = g[8:b] + g[b+2:20] (10 prox keys)
            for b in range(9, 19):
                prox.add(_seed10_code_tuple(g_list[8:b] + g_list[b + 2:20]))
            #    m_R == 1 -> m_L == 0 -> D = [x, y] + g[0:8] (16 dist keys)
            g08 = g_list[0:8]
            for x in range(4):
                for y in range(4):
                    dist.add(_seed10_code_tuple([x, y] + g08))

            # 9) 2-bp DNA bulge straddling boundary (b == 11):
            #    m_D == 0 -> D = g[2:11] + [x] (4 dist keys); m_P == 0 covered by (3)!
            g2_11 = g_list[2:11]
            for x in range(4):
                dist.add(_seed10_code_tuple(g2_11 + [x]))

            # 10) 2-bp DNA bulge inside proximal half (b in 12..20):
            #     m_D <= 1 -> D in {g[2:12]} U 1mm(g[2:12]) (31 dist keys)
            cls._add_1mm_keys(dist, list(g_list[2:12]))

        return (
            np.fromiter(sorted(prox), dtype=np.uint32, count=len(prox)),
            np.fromiter(sorted(dist), dtype=np.uint32, count=len(dist)),
        )

    @staticmethod
    def _query_seed_keys(g: Sequence[int]) -> np.ndarray:
        """Backward-compatible helper returning proximal keys."""
        pkeys, _ = BulgeOffTargetIndex._query_dual_keys(g, max_mm=2, include_2bp=True)
        return pkeys.astype(np.uint64)

    def _extract_dna22(
        self, arr: np.ndarray, pp: np.ndarray, is_minus: bool
    ) -> Tuple[np.ndarray, np.ndarray]:
        """Extract dna22 (M, 22) and pam_arr (M, 3) safely for sorted pam0 `pp`."""
        n = len(arr)
        m = pp.size
        if not is_minus:
            pam_arr = arr[pp[:, None] + np.array([0, 1, 2], dtype=np.int64)]
            if pp[0] >= 22:
                offs = np.arange(-22, 0, dtype=np.int64)
                dna22 = arr[pp[:, None] + offs]
            else:
                idx = pp[:, None] + np.arange(-22, 0, dtype=np.int64)
                oob = idx < 0
                dna22 = arr[np.where(oob, 0, idx)]
                dna22[oob] = 4
            return dna22, pam_arr

        # - strand: PAM on + is arr[pp:pp+3] -> RC is 3 - arr[pp + [2, 1, 0]]
        pam_arr = np.uint8(3) - arr[pp[:, None] + np.array([2, 1, 0], dtype=np.int64)]
        if pp[-1] + 25 <= n:
            offs = np.arange(24, 2, -1, dtype=np.int64)
            raw = arr[pp[:, None] + offs]
            dna22 = np.where(raw < 4, np.uint8(3) - raw, np.uint8(4))
        else:
            idx = pp[:, None] + np.arange(24, 2, -1, dtype=np.int64)
            oob = idx >= n
            raw = arr[np.where(oob, 0, idx)]
            dna22 = np.where((~oob) & (raw < 4), np.uint8(3) - raw, np.uint8(4))
        return dna22, pam_arr

    def scan_bulges(
        self,
        guide: str,
        max_mm: int = 2,
        exclude: Optional[Tuple[str, int]] = None,
        include_2bp: bool = True,
        include_nga: bool = True,
    ) -> List[dict]:
        """Scan genome-wide for 1-bp (<=max_mm) and 2-bp (<=1 mm) DNA/RNA bulge
        off-targets across NGG, NAG, and NGA (1-bp <=1 mm) PAMs.

        Parameters
        ----------
        guide       : 20-nt uppercase ACGT protospacer
        max_mm      : max substitution mismatches for NGG/NAG 1-bp bulges (default 2)
        exclude     : (chrom, guide_start_1based) of on-target locus to skip
        include_2bp : include contiguous 2-bp DNA/RNA bulges (<=1 mm, NGG+NAG)
        include_nga : include NGA PAM 1-bp DNA/RNA bulges (<=1 mm)

        Returns hits deduplicated strictly per PAM locus `(chrom, pam_pos, strand)`
        and sorted by descending `bulge_score`.
        """
        guide = guide.upper()
        if len(guide) != 20 or set(guide) - set("ACGT"):
            raise ValueError("guide must be 20 nt ACGT")
        g = np.array([_BASE_IDX[c] for c in guide], dtype=np.uint8)

        pkeys, dkeys = self._query_dual_keys(g, max_mm=max_mm, include_2bp=include_2bp)
        poff = self.prox_offsets
        psites = self.prox_sites
        doff = self.dist_offsets
        dsites = self.dist_sites

        cand_blocks = []
        for k in pkeys:
            lo = int(poff[k])
            hi = int(poff[k + 1])
            if hi > lo:
                cand_blocks.append(psites[lo:hi])
        for k in dkeys:
            lo = int(doff[k])
            hi = int(doff[k + 1])
            if hi > lo:
                cand_blocks.append(dsites[lo:hi])
        if not cand_blocks:
            return []

        # Unique & sorted by (ci << 27 | minus << 26 | pam_pos0)
        packed = np.unique(np.concatenate(cand_blocks))
        if packed.size == 0:
            return []

        # Split contiguous (ci, is_minus) groups directly from high 6 bits!
        group_ids = packed >> _B_MINUS
        splits = np.flatnonzero(group_ids[1:] != group_ids[:-1]) + 1
        starts = np.concatenate(([0], splits))
        ends = np.concatenate((splits, [packed.size]))

        ex_chr, ex_gs = exclude if exclude else (None, None)
        hits_by_loc: Dict[Tuple[str, int, str], dict] = {}
        req_dna1_ex = np.zeros((1, 20), dtype=np.int16)
        req_dna1_ex[0, 0] = 1  # suppress artificial bpos=1 DNA bulge if exact20_mm <= mm+1
        max_mm_2bp = min(1, max_mm)
        max_mm_nga = min(1, max_mm)

        def _consider_hit(
            cname: str,
            pam_pos: int,
            st: str,
            gs: int,
            ge: int,
            cut_site: int,
            pam_s: str,
            pam2: str,
            bt: str,
            b0: int,
            bpos1: int,
            bsz: int,
            cand_mm: int,
            dna_full: np.ndarray,
            run_len: int,
        ) -> None:
            if ex_chr == cname and abs(gs - ex_gs) < 22:
                return
            dg_rl, th_p, cfd_b, sc = score_rloop_bulge(
                g, dna_full, bt, b0, bpos1, pam2, run_len
            )
            if sc <= 0.0:
                return
            loc_key = (cname, pam_pos, st)
            rank_new = (-sc, bsz + cand_mm, bsz, cand_mm, -th_p, bpos1)
            prev = hits_by_loc.get(loc_key)
            if prev is not None:
                rank_old = (
                    -prev["bulge_score"],
                    prev["bulge_size"] + prev["mismatches"],
                    prev["bulge_size"],
                    prev["mismatches"],
                    -prev["thermo_prob"],
                    prev["bulge_pos"],
                )
                if rank_new >= rank_old:
                    return
            hits_by_loc[loc_key] = {
                "chrom": cname,
                "start": gs,
                "end": ge,
                "strand": st,
                "pam": pam_s,
                "pam_pos": pam_pos,
                "pam_class": _PAM_CLASS.get(pam2, "N" + pam2),
                "cut_site": cut_site,
                "bulge_type": bt,
                "bulge_size": bsz,
                "bulge_pos": bpos1,
                "slipped": run_len >= 2,
                "run_len": run_len,
                "mismatches": cand_mm,
                "off_seq": "".join(_DECODE[dna_full]),
                "dg_rloop": dg_rl,
                "thermo_prob": th_p,
                "cfd_bulge": cfd_b,
                "bulge_score": sc,
                "score": sc,
            }

        for s_i, e_i in zip(starts, ends):
            gid = int(group_ids[s_i])
            ci = gid >> 1
            is_minus = bool(gid & 1)
            cname = self.chr_names[ci]
            arr = self.coded[cname]
            st = "-" if is_minus else "+"

            pp = (packed[s_i:e_i] & _M_POS).astype(np.int64)
            dna22, pam_arr = self._extract_dna22(arr, pp, is_minus)

            p1 = pam_arr[:, 1]
            p2 = pam_arr[:, 2]
            is_nga = (p1 == 2) & (p2 == 0)
            if not include_nga and np.any(is_nga):
                keep = ~is_nga
                if not np.any(keep):
                    continue
                pp = pp[keep]
                dna22 = dna22[keep]
                pam_arr = pam_arr[keep]
                is_nga = is_nga[keep]

            dna21 = dna22[:, 1:]
            dna20 = dna22[:, 2:]
            dna19 = dna22[:, 3:]
            dna18 = dna22[:, 4:]

            # Separate N-free validity masks per bulge footprint length
            v18 = np.all(dna18 < 4, axis=1)                # valid21 (2-bp RNA)
            v19 = v18 & (dna19[:, 0] < 4)                  # valid22 (1-bp RNA)
            v21 = v19 & (dna21[:, 0] < 4) & (dna21[:, 1] < 4)  # valid24 (1-bp DNA)
            v22 = v21 & (dna22[:, 0] < 4)                  # valid25 (2-bp DNA)

            exact20_mm = (dna20 != g[None, :]).sum(axis=1, dtype=np.int16)
            row_max_1bp = np.where(is_nga, max_mm_nga, max_mm).astype(np.int16)

            # --- A) 1-bp RNA bulge (b0 in 1..19 -> 1-based bulge_pos 2..20, incl. PAM-adjacent!) ---
            mm_rna1 = _prefix_suffix_mm(dna19, g[:19], dna19, g[1:], 1, 20)
            good_r1 = v19[:, None] & (mm_rna1 <= row_max_1bp[:, None]) & (exact20_mm[:, None] > mm_rna1)
            r_idx, b_col = np.nonzero(good_r1)
            for idx, bc in zip(r_idx, b_col):
                idx = int(idx)
                b0 = int(bc) + 1  # 1..19
                p0 = int(pp[idx])
                pam_pos = p0 + 1
                if not is_minus:
                    gs, ge, cut = pam_pos - 19, pam_pos - 1, pam_pos - 4
                else:
                    gs, ge, cut = pam_pos + 3, pam_pos + 21, pam_pos + 6
                pam_s = "".join(_DECODE[pam_arr[idx]])
                pam2 = pam_s[1:]
                row19 = dna19[idx]
                rl = _compute_run_len_rna(g, row19, b0, 1)
                _consider_hit(
                    cname, pam_pos, st, gs, ge, cut, pam_s, pam2,
                    "RNA_1bp", b0, b0 + 1, 1, int(mm_rna1[idx, bc]), row19, rl,
                )

            # --- B) 1-bp DNA bulge (b0 in 1..20 -> 1-based bulge_pos 1..20) ---
            mm_dna1 = _prefix_suffix_mm(dna21[:, :20], g, dna20, g, 1, 21)
            good_d1 = (
                v21[:, None]
                & (mm_dna1 <= row_max_1bp[:, None])
                & (exact20_mm[:, None] > mm_dna1 + req_dna1_ex)
            )
            r_idx, b_col = np.nonzero(good_d1)
            for idx, bc in zip(r_idx, b_col):
                idx = int(idx)
                b0 = int(bc) + 1  # 1..20
                p0 = int(pp[idx])
                pam_pos = p0 + 1
                if not is_minus:
                    gs, ge, cut = pam_pos - 21, pam_pos - 1, pam_pos - 4
                else:
                    gs, ge, cut = pam_pos + 3, pam_pos + 23, pam_pos + 6
                pam_s = "".join(_DECODE[pam_arr[idx]])
                pam2 = pam_s[1:]
                row21 = dna21[idx]
                rl = _compute_run_len_dna(g, row21, b0, 1)
                _consider_hit(
                    cname, pam_pos, st, gs, ge, cut, pam_s, pam2,
                    "DNA_1bp", b0, b0, 1, int(mm_dna1[idx, bc]), row21, rl,
                )

            # --- C & D) Contiguous 2-bp DNA/RNA bulge (<= 1 mm, NGG + NAG only) ---
            if include_2bp and max_mm_2bp >= 0:
                not_nga = ~is_nga
                if np.any(not_nga):
                    # C) 2-bp RNA bulge (b0 in 1..18 -> 1-based bulge_pos 2..19)
                    mm_rna2 = _prefix_suffix_mm(dna18, g[:18], dna18, g[2:], 1, 19)
                    good_r2 = (
                        (not_nga & v18)[:, None]
                        & (mm_rna2 <= max_mm_2bp)
                        & (exact20_mm[:, None] > mm_rna2 + 1)
                    )
                    r_idx, b_col = np.nonzero(good_r2)
                    for idx, bc in zip(r_idx, b_col):
                        idx = int(idx)
                        b0 = int(bc) + 1  # 1..18
                        p0 = int(pp[idx])
                        pam_pos = p0 + 1
                        if not is_minus:
                            gs, ge, cut = pam_pos - 18, pam_pos - 1, pam_pos - 4
                        else:
                            gs, ge, cut = pam_pos + 3, pam_pos + 20, pam_pos + 6
                        pam_s = "".join(_DECODE[pam_arr[idx]])
                        pam2 = pam_s[1:]
                        row18 = dna18[idx]
                        rl = _compute_run_len_rna(g, row18, b0, 2)
                        _consider_hit(
                            cname, pam_pos, st, gs, ge, cut, pam_s, pam2,
                            "RNA_2bp", b0, b0 + 1, 2, int(mm_rna2[idx, bc]), row18, rl,
                        )

                    # D) 2-bp DNA bulge (b0 in 1..20 -> 1-based bulge_pos 1..20)
                    mm_dna2 = _prefix_suffix_mm(dna22[:, :20], g, dna20, g, 1, 21)
                    good_d2 = (
                        (not_nga & v22)[:, None]
                        & (mm_dna2 <= max_mm_2bp)
                        & (exact20_mm[:, None] > mm_dna2 + 1)
                    )
                    r_idx, b_col = np.nonzero(good_d2)
                    for idx, bc in zip(r_idx, b_col):
                        idx = int(idx)
                        b0 = int(bc) + 1  # 1..20
                        p0 = int(pp[idx])
                        pam_pos = p0 + 1
                        if not is_minus:
                            gs, ge, cut = pam_pos - 22, pam_pos - 1, pam_pos - 4
                        else:
                            gs, ge, cut = pam_pos + 3, pam_pos + 24, pam_pos + 6
                        pam_s = "".join(_DECODE[pam_arr[idx]])
                        pam2 = pam_s[1:]
                        row22 = dna22[idx]
                        rl = _compute_run_len_dna(g, row22, b0, 2)
                        _consider_hit(
                            cname, pam_pos, st, gs, ge, cut, pam_s, pam2,
                            "DNA_2bp", b0, b0, 2, int(mm_dna2[idx, bc]), row22, rl,
                        )

        out = sorted(
            hits_by_loc.values(),
            key=lambda d: (-d["bulge_score"], -d["thermo_prob"], d["chrom"], d["pam_pos"]),
        )
        return out

# =============================================================================
# Read-only audit wrapper
# =============================================================================
THERMO_HIGH_THRESHOLD = 0.60
THERMO_WATCH_THRESHOLD = 0.25


def load_genome_fasta(path, chroms=None) -> Dict[str, str]:
    """Load a FASTA genome into ``{contig_name: uppercase sequence}``."""
    wanted = set(chroms) if chroms else None
    out: Dict[str, str] = {}
    name = None
    buf: List[str] = []
    with open(path, encoding="ascii", errors="ignore") as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if name is not None and (wanted is None or name in wanted):
                    out[name] = "".join(buf).upper()
                name = line[1:].split()[0]
                buf = []
            elif wanted is None or name in wanted:
                buf.append(line)
    if name is not None and (wanted is None or name in wanted):
        out[name] = "".join(buf).upper()
    return out


def _thermo_verdict(max_score: float) -> str:
    if max_score >= THERMO_HIGH_THRESHOLD:
        return "high_ge06"
    if max_score >= THERMO_WATCH_THRESHOLD:
        return "watch_ge025"
    return "pass"


def audit_guides_thermo_bulge(guide_rows: Sequence[dict], scanner,
                              max_mm: int = 2, include_2bp: bool = True,
                              include_nga: bool = True) -> List[dict]:
    """Scan each formal guide with the aleph31 R-loop bulge model.

    ``guide_rows`` needs candidate, guide_no, protospacer, chrom and
    guide_start (1-based; used to exclude the on-target locus).  Returns one
    summary row per guide; no files are modified.
    """
    out: List[dict] = []
    for r in guide_rows:
        guide = str(r.get("protospacer", "")).upper()
        chrom = str(r.get("chrom", "") or "")
        try:
            gs = int(float(r.get("guide_start", 0) or 0))
        except Exception:
            gs = 0
        exclude = (chrom, gs) if chrom and gs else None
        t0 = time.time()
        hits = scanner.scan_bulges(
            guide, max_mm=max_mm, exclude=exclude,
            include_2bp=include_2bp, include_nga=include_nga)
        max_score = max((h["bulge_score"] for h in hits), default=0.0)
        max_thermo = max((h["thermo_prob"] for h in hits), default=0.0)
        max_cfd = max((h["cfd_bulge"] for h in hits), default=0.0)
        top = hits[0] if hits else {}
        n_1bp_1mm = sum(1 for h in hits
                        if h["bulge_size"] == 1 and h["mismatches"] <= 1)
        n_1bp_2mm = sum(1 for h in hits
                        if h["bulge_size"] == 1 and h["mismatches"] == 2)
        n_2bp = sum(1 for h in hits if h["bulge_size"] == 2)
        n_nga = sum(1 for h in hits if h.get("pam_class") == "NGA")
        out.append({
            "candidate": r.get("candidate", ""),
            "guide_no": r.get("guide_no", ""),
            "protospacer": guide,
            "thermo_max_bulge_score": round(float(max_score), 4),
            "thermo_max_thermo_prob": round(float(max_thermo), 4),
            "thermo_max_cfd_bulge": round(float(max_cfd), 4),
            "thermo_verdict": _thermo_verdict(float(max_score)),
            "thermo_n_hits": len(hits),
            "thermo_n_1bp_le1mm": n_1bp_1mm,
            "thermo_n_1bp_2mm": n_1bp_2mm,
            "thermo_n_2bp": n_2bp,
            "thermo_n_nga": n_nga,
            "thermo_n_ge025": sum(1 for h in hits if h["bulge_score"] >= THERMO_WATCH_THRESHOLD),
            "thermo_n_ge060": sum(1 for h in hits if h["bulge_score"] >= THERMO_HIGH_THRESHOLD),
            "thermo_top_chrom": top.get("chrom", ""),
            "thermo_top_strand": top.get("strand", ""),
            "thermo_top_start": top.get("start", ""),
            "thermo_top_end": top.get("end", ""),
            "thermo_top_pam": top.get("pam", ""),
            "thermo_top_pam_class": top.get("pam_class", ""),
            "thermo_top_type": top.get("bulge_type", ""),
            "thermo_top_size": top.get("bulge_size", ""),
            "thermo_top_pos": top.get("bulge_pos", ""),
            "thermo_top_mismatches": top.get("mismatches", ""),
            "thermo_top_off_seq": top.get("off_seq", ""),
            "thermo_top_dg_rloop": top.get("dg_rloop", ""),
            "thermo_top_thermo_prob": top.get("thermo_prob", ""),
            "thermo_top_cfd_bulge": top.get("cfd_bulge", ""),
            "thermo_top_bulge_score": top.get("bulge_score", ""),
            "thermo_elapsed_s": round(time.time() - t0, 2),
        })
    return out


THERMO_AUDIT_COLS = [
    "candidate", "guide_no", "protospacer", "thermo_max_bulge_score",
    "thermo_max_thermo_prob", "thermo_max_cfd_bulge", "thermo_verdict",
    "thermo_n_hits", "thermo_n_1bp_le1mm", "thermo_n_1bp_2mm",
    "thermo_n_2bp", "thermo_n_nga", "thermo_n_ge025", "thermo_n_ge060",
    "thermo_top_chrom", "thermo_top_strand", "thermo_top_start",
    "thermo_top_end", "thermo_top_pam", "thermo_top_pam_class",
    "thermo_top_type", "thermo_top_size", "thermo_top_pos",
    "thermo_top_mismatches", "thermo_top_off_seq", "thermo_top_dg_rloop",
    "thermo_top_thermo_prob", "thermo_top_cfd_bulge",
    "thermo_top_bulge_score", "thermo_elapsed_s",
]


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--rice-root", type=Path,
                    default=_HERE.parents[2])
    ap.add_argument("--guides-tsv", type=Path, required=True)
    ap.add_argument("--out-dir", type=Path, required=True)
    ap.add_argument("--genome-fasta", default=None)
    ap.add_argument("--max-mm", type=int, default=2)
    ap.add_argument("--limit", type=int, default=0)
    args = ap.parse_args(argv)
    genome_path = (Path(args.genome_fasta) if args.genome_fasta else
                   Path(args.rice_root) / "database" / "genome" / "all.chrs.con")
    if not genome_path.is_file():
        print(f"[thermo_bulge] ERROR genome fasta missing: {genome_path}", file=sys.stderr)
        return 2
    with open(args.guides_tsv, encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    if args.limit:
        rows = rows[:args.limit]
    t0 = time.time()
    genome = load_genome_fasta(genome_path)
    scanner = BulgeOffTargetIndex(genome=genome)
    detail = audit_guides_thermo_bulge(rows, scanner, max_mm=args.max_mm)
    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    out = out_dir / "thermo_bulge_guide_audit.tsv"
    with open(out, "w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=THERMO_AUDIT_COLS, delimiter="\t",
                           extrasaction="ignore")
        w.writeheader()
        w.writerows(detail)
    verdict_counts: Dict[str, int] = {}
    for r in detail:
        verdict_counts[r["thermo_verdict"]] = verdict_counts.get(r["thermo_verdict"], 0) + 1
    summary = {
        "status": "done",
        "n_guides": len(detail),
        "verdict_counts": verdict_counts,
        "max_bulge_score": max((r["thermo_max_bulge_score"] for r in detail), default=0.0),
        "high_threshold": THERMO_HIGH_THRESHOLD,
        "watch_threshold": THERMO_WATCH_THRESHOLD,
        "n_high_ge060": sum(1 for r in detail if r["thermo_verdict"] == "high_ge06"),
        "n_watch_ge025": sum(1 for r in detail if r["thermo_verdict"] == "watch_ge025"),
        "elapsed_s": round(time.time() - t0, 1),
        "output": str(out),
    }
    (out_dir / "thermo_bulge_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8")
    print(json.dumps(summary, ensure_ascii=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
