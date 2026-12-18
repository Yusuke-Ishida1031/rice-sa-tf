# -*- coding: utf-8 -*-
"""Next-generation CRISPR-Cas9 off-target engine V2:
100%-complete dual split-seed CSR bulge index + CRISPRoff/uCRISPR R-loop
thermodynamics + RiceBioContext V2 + PAM-unified vector off-target risk.

Implements:
1. `BulgeOffTargetIndex` V2:
   - Compact `uint32` Dual Split-Seed CSR index (Proximal 10-mer `dna21[11:21]`
     + Distal 10-mer `dna21[1:11]`) across canonical `NGG` and non-canonical
     `NAG` / `NGA` PAMs (~128M rice sites, ~1.03 GB total CSR RAM).
   - Separate per-alignment N-free validity masks (`valid21`/`valid22`/`valid24`/
     `valid25`) so valid sites near `NNN` gaps or chromosome ends are never dropped.
   - 100%-complete pigeonhole dual-seed scanning for:
     (i)   1-bp DNA/RNA bulge + <= 2 mismatches on NGG + NAG (including
           PAM-adjacent RNA bulge pos 20 and all seed-bulge + seed-mismatch
           combinations);
     (ii)  Contiguous 2-bp DNA/RNA bulge + <= 1 mismatch on NGG + NAG;
     (iii) Non-canonical NGA PAM (CFD_PAM = 0.0694) 1-bp DNA/RNA bulge + <= 1 mm.
   - Strict PAM-locus deduplication `(chrom, pam_pos, strand)`, unified 1-based
     `bulge_pos` (1..20), artificial `bpos=1` DNA-bulge suppression, and true
     RNA:DNA matched homopolymer/repeat slippage run-length `L_run`.
2. CRISPRoff / uCRISPR R-Loop Thermodynamic Off-Target Scoring:
   - Sugimoto et al. (1995) RNA:DNA nearest-neighbor free energy + SantaLucia
     (1998) DNA:DNA duplex opening energy + positional Cas9 R-loop mismatch and
     bulge loop penalties (`size=1` vs `size=2`) + `-RT ln(L_run)` slippage
     degeneracy + PAM licensing/energy (Alkan et al. 2018; Zhang et al. 2019).
   - Calibrated ensemble combining empirical CFD-bulge (`cfd_bulge`) and
     Boltzmann cleavage occupancy (`thermo_prob`).
3. `RiceBioContext` V2:
   - Cut-site-anchored multi-gene & multi-isoform MSU7 lookup (worst-case
     region & splice junction +-5 bp across ALL isoforms of ALL overlapping
     loci).
   - Ensembl Plants v57 / RAP-DB CDS exons, 3,180 ncRNA_gene biotypes
     (`ncRNA_high` vs `ncRNA`), and union MSU7 + RAP-DB TSSs mapped via
     `RAP-MSU_2026-02-05.txt.gz`.
   - Both-strand 2-kb promoter protection ALWAYS evaluated alongside gene-body
     hits (`max(gene_body, promoter)`), guarding overlapped SA biosynthesis
     promoters (e.g. KAT1 under LOC_Os02g57270) and RAP-DB TSS shifts (BEBT).
   - 4-cohort rice expression (max-CPM + breadth), 7,554 genome-wide DE genes
     (FDR <= 0.05), pathogen/SA DE sets, all 1,565 genome-wide rice TFs, and
     expanded transposon regex.
4. `compute_vector_offtarget_risk`:
   - PAM-keyed `(chrom, pam_pos, strand)` unification across exact mismatch and
     bulge hits (zero double-counting), feeding both into `sa_gene_cfd`,
     `paralog_sum`, and `unified_union_bio`, plus granular bulge CDS tier counts.
"""
from __future__ import annotations

import csv
import gzip
import math
import re
from bisect import bisect_left, bisect_right
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Sequence, Set, Tuple

import numpy as np

from cfd import _MM as CFD_MM
from cfd import _PAM as CFD_PAM
from design_targets import GeneIndex, host_region
from reference import (
    ROOT,
    load_brief_annotation,
    load_locus_transcripts,
    load_transcripts,
    revcomp,
)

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
# Fast Interval Index Helper for Multi-Gene / Ensembl CDS / ncRNA Lookups
# =============================================================================

class _IntervalIndex:
    """Sorted interval index with prefix max-end for O(log N + k) all-overlap lookup."""

    def __init__(self, by_chr: Dict[str, List[Tuple[int, int, object]]]):
        self.data: Dict[str, Tuple[List[int], List[Tuple[int, int, object]], List[int]]] = {}
        for chrom, spans in by_chr.items():
            if not spans:
                continue
            spans.sort(key=lambda x: (x[0], x[1]))
            starts = [x[0] for x in spans]
            maxend = []
            best = -1
            for _s, e, _val in spans:
                if e > best:
                    best = e
                maxend.append(best)
            self.data[chrom] = (starts, spans, maxend)

    def query(self, chrom: str, pos: int) -> List[object]:
        entry = self.data.get(chrom)
        if entry is None:
            return []
        starts, spans, maxend = entry
        i = bisect_right(starts, pos) - 1
        out = []
        while i >= 0:
            if maxend[i] < pos:
                break
            s, e, val = spans[i]
            if s <= pos <= e:
                out.append(val)
            i -= 1
        return out


# =============================================================================
# Rice Biological & SA-Pathway Risk Context V2
# =============================================================================

class RiceBioContext:
    """Loaded once per run; scores biological consequence of any genomic site.

    Integrates:
    - All MSU7 genes & isoforms (multi-gene overlaps + worst-case isoform region
      + +-5 bp splice junctions across all isoforms);
    - Ensembl Plants v57 / RAP-DB CDS exons, 3,180 ncRNA_gene biotypes, and
      union MSU7 + RAP-DB TSSs (mapped via RAP-MSU_2026-02-05.txt.gz);
    - Both-strand 2-kb promoters ALWAYS evaluated even inside gene bodies;
    - 9 SA biosynthesis target genes (x10), same-family paralogs/TFs (x2.5),
      106 SA candidate TFs (x1.8), and all 1,565 genome-wide rice TFs (x1.4);
    - 4-cohort genome-wide RNA-seq expression (max-CPM + cohort breadth),
      7,554 significant DE genes (FDR <= 0.05), SA-DE & pathogen-DE sets;
    - Expanded TE regex down-weighting (`transposon = 0.08`).
    """

    def __init__(self, tx_all=None, by_locus=None):
        self.tx_all = tx_all if tx_all is not None else load_transcripts()
        self.by_locus = (
            by_locus if by_locus is not None else load_locus_transcripts(self.tx_all)
        )
        self.gene_ix = GeneIndex(self.tx_all)
        self.brief = load_brief_annotation()

        # 1) Expanded transposon / retrotransposon detection (full untrimmed brief text)
        self.transposons: Set[str] = {
            loc for loc, ann in self.brief.items()
            if _TE_REGEX.search(ann)
        }
        brief_path = ROOT / "database" / "annotation" / "all.locus_brief_info.7.0"
        if brief_path.exists():
            with open(brief_path, encoding="utf-8") as fh:
                for r in csv.DictReader(fh, delimiter="\t"):
                    ann = r.get("annotation", "")
                    if ann and _TE_REGEX.search(ann):
                        self.transposons.add(r["locus"])

        # 2) RAP-DB <-> MSU7 ID mapping (RAP-MSU_2026-02-05.txt.gz)
        self.rap_to_msu: Dict[str, List[str]] = {}
        self.msu_to_rap: Dict[str, List[str]] = {}
        rap_map_path = ROOT / "database" / "annotation" / "rapdb" / "RAP-MSU_2026-02-05.txt.gz"
        if rap_map_path.exists():
            with gzip.open(rap_map_path, "rt", encoding="utf-8") as fh:
                for line in fh:
                    parts = line.rstrip("\n").split("\t")
                    if len(parts) < 2 or parts[1] == "None":
                        continue
                    rap = parts[0]
                    msus: List[str] = []
                    for tok in parts[1].split(","):
                        loc = tok.split(".")[0]
                        if loc and loc not in msus:
                            msus.append(loc)
                    if msus:
                        self.rap_to_msu[rap] = msus
                        for loc in msus:
                            self.msu_to_rap.setdefault(loc, []).append(rap)

        # 3) The 9 core SA biosynthesis genes (CRITICAL: must NEVER be off-targeted!)
        self.sa_synth_genes: Set[str] = set()
        self.sa_synth_rap_ids: Set[str] = set()
        sa_coord = ROOT / "results" / "01_gene_information" / "gene_coordinates.tsv"
        if sa_coord.exists():
            with open(sa_coord, encoding="utf-8-sig") as fh:
                for r in csv.DictReader(fh, delimiter="\t"):
                    gid = r.get("gene_id") or r.get("locus") or ""
                    if gid:
                        self.sa_synth_genes.add(gid)
                        for rap in self.msu_to_rap.get(gid, ()):
                            self.sa_synth_rap_ids.add(rap)
                    ens_id = r.get("ensembl_gene_id", "")
                    if ens_id:
                        self.sa_synth_rap_ids.add(ens_id)

        # 4) Genome-wide expression (4 RNA-seq cohorts + summary tables) & DE sets
        self.expr_cpm: Dict[str, float] = {}
        self.expr_cohorts: Dict[str, int] = {}
        self.sa_de_genes: Set[str] = set()
        self.de_genes: Set[str] = set()
        self.pathogen_de_genes: Set[str] = set()

        # 4a) SA RNA-seq summary
        p_sa = ROOT / "results" / "04_expression" / "sa_rnaseq.tsv"
        if p_sa.exists():
            with open(p_sa, encoding="utf-8-sig") as fh:
                for r in csv.DictReader(fh, delimiter="\t"):
                    gid = r.get("gene_id", "")
                    if not gid:
                        continue
                    try:
                        v = float(r["base_mean_cpm"])
                        if v > self.expr_cpm.get(gid, 0.0):
                            self.expr_cpm[gid] = v
                    except (ValueError, KeyError):
                        pass
                    if str(r.get("significant", "")).lower() == "true":
                        self.sa_de_genes.add(gid)

        # 4b) Genome-wide differential expression meta-analysis (7,554 genes FDR <= 0.05)
        p_de = ROOT / "results" / "04_expression" / "differential_expression.tsv"
        if p_de.exists():
            with open(p_de, encoding="utf-8-sig") as fh:
                for r in csv.DictReader(fh, delimiter="\t"):
                    gid = r.get("gene_id", "")
                    if not gid:
                        continue
                    try:
                        v = float(r.get("base_mean_cpm", 0.0))
                        if v > self.expr_cpm.get(gid, 0.0):
                            self.expr_cpm[gid] = v
                    except ValueError:
                        pass
                    try:
                        if float(r.get("fdr", 1.0)) <= 0.05:
                            self.de_genes.add(gid)
                    except ValueError:
                        pass

        # 4c) Pathogen-responsive (blast & Xoo) DE genes
        for rel, col in (
            ("results/04_expression/pathogen_response_blast.tsv", "sig"),
            ("results/04_expression/pathogen_response_xoo.tsv", "direction"),
        ):
            pp = ROOT / rel
            if pp.exists():
                with open(pp, encoding="utf-8-sig") as fh:
                    for r in csv.DictReader(fh, delimiter="\t"):
                        val = str(r.get(col, "")).lower()
                        if val in ("up", "down", "true"):
                            gid = r.get("gene_id", "")
                            if gid:
                                self.pathogen_de_genes.add(gid)

        # 4d) 4-cohort genome-wide raw count matrices -> per-gene max-CPM & breadth
        self._load_expression_cohorts()

        # 5) All 106 SA-associated candidate TFs
        self.sa_tfs: Set[str] = set()
        p_tf = ROOT / "results" / "05_integration" / "top20_TF_per_SA_gene.tsv"
        if p_tf.exists():
            with open(p_tf, encoding="utf-8-sig") as fh:
                for r in csv.DictReader(fh, delimiter="\t"):
                    if r.get("tf_id"):
                        self.sa_tfs.add(r["tf_id"])

        # 6) Full 1,565 genome-wide rice TFs & family labels
        self.all_tfs: Dict[str, str] = {}
        self.tf_by_family: Dict[str, Set[str]] = {}
        p_all_tf = ROOT / "database" / "TF" / "rice_TF_families.tsv"
        if p_all_tf.exists():
            with open(p_all_tf, encoding="utf-8-sig") as fh:
                for r in csv.DictReader(fh, delimiter="\t"):
                    gid = r.get("gene_id", "")
                    fam = r.get("tf_family", "")
                    if gid and fam:
                        self.all_tfs[gid] = fam
                        self.tf_by_family.setdefault(fam, set()).add(gid)

        # 7) Family-aware homolog / paralog sets (ALL 8 candidate TF families + full TF families)
        self.family_homologs: Dict[str, Set[str]] = {
            fam: set(loci) for fam, loci in self.tf_by_family.items()
        }
        self.candidate_homologs: Dict[str, Dict[str, str]] = {}
        for rel in (
            "results/08_homology/homologs_per_TF.tsv",
            "results/09_crispr/other_family_high_assoc/homologs_per_TF.tsv",
        ):
            hp = ROOT / rel
            if hp.exists():
                with open(hp, encoding="utf-8-sig") as fh:
                    for r in csv.DictReader(fh, delimiter="\t"):
                        cand = r["candidate"]
                        fam = r["family"]
                        hl = r["homolog_locus"]
                        self.family_homologs.setdefault(fam, set()).add(hl)
                        self.family_homologs[fam].add(cand)
                        self.candidate_homologs.setdefault(cand, {})[hl] = r["class"]

        # 8) Multi-gene MSU7 span index (returns ALL overlapping MSU7 loci, not just first!)
        msu_spans: Dict[str, List[Tuple[int, int, str]]] = {}
        tss_p_sets: Dict[str, Set[Tuple[int, str]]] = {}
        tss_m_sets: Dict[str, Set[Tuple[int, str]]] = {}
        for locus, rows in self.by_locus.items():
            chrom = None
            lo = None
            hi = None
            for t in rows:
                if not t.exons:
                    continue
                chrom = t.chrom
                s0 = t.exons[0][0]
                e0 = t.exons[-1][1]
                lo = s0 if lo is None or s0 < lo else lo
                hi = e0 if hi is None or e0 > hi else hi
                if t.strand == "+":
                    tss_p_sets.setdefault(t.chrom, set()).add((s0, locus))
                elif t.strand == "-":
                    tss_m_sets.setdefault(t.chrom, set()).add((e0, locus))
            if chrom is not None and lo is not None and hi is not None:
                msu_spans.setdefault(chrom, []).append((lo, hi, locus))
        self.msu_ix = _IntervalIndex(msu_spans)

        # 9) Ensembl Plants v57 / RAP-DB CDS exons, 3,180 ncRNAs, and RAP-DB TSSs
        self.ens_cds_ix, self.ens_ncrna_ix, self.ncrna_biotype = self._load_ensembl_v57(
            tss_p_sets, tss_m_sets
        )

        # Finalize sorted union TSS lists (MSU7 + RAP-DB)
        self.tss_p: Dict[str, List[Tuple[int, str]]] = {
            c: sorted(vals) for c, vals in tss_p_sets.items()
        }
        self.tss_m: Dict[str, List[Tuple[int, str]]] = {
            c: sorted(vals) for c, vals in tss_m_sets.items()
        }

    def _load_expression_cohorts(self) -> None:
        cohorts = (
            ("database/expression/PRJNA882606/gene_counts.tsv", 1, False),
            ("database/expression/PRJNA523846/gene_counts.tsv", 1, False),
            ("database/expression/PRJDB13649/gene_counts.tsv", 1, False),
            ("database/expression/E-GEOD-67588/E-GEOD-67588-raw-counts.tsv", 2, True),
        )
        for rel, skip_cols, is_rap in cohorts:
            p = ROOT / rel
            if not p.exists():
                continue
            gids: List[str] = []
            rows: List[List[float]] = []
            with open(p, encoding="utf-8-sig") as fh:
                _hdr = fh.readline()
                for line in fh:
                    parts = line.rstrip("\n").split("\t")
                    if len(parts) <= skip_cols:
                        continue
                    try:
                        vals = [float(x) for x in parts[skip_cols:]]
                    except ValueError:
                        continue
                    gids.append(parts[0])
                    rows.append(vals)
            if not rows:
                continue
            mat = np.asarray(rows, dtype=np.float64)
            col_sums = mat.sum(axis=0)
            col_sums[col_sums <= 0.0] = 1.0
            cpm = (mat / col_sums[None, :]) * 1e6
            max_c = cpm.max(axis=1)
            detected = (cpm >= 1.0).any(axis=1)
            for gid, mc, det in zip(gids, max_c, detected):
                if mc <= 0.0:
                    continue
                mc_f = float(mc)
                targets = [gid]
                if is_rap:
                    mapped = self.rap_to_msu.get(gid)
                    if mapped:
                        targets.extend(mapped)
                for loc in targets:
                    if mc_f > self.expr_cpm.get(loc, 0.0):
                        self.expr_cpm[loc] = mc_f
                    if det:
                        self.expr_cohorts[loc] = self.expr_cohorts.get(loc, 0) + 1

    def _load_ensembl_v57(
        self,
        tss_p_sets: Dict[str, Set[Tuple[int, str]]],
        tss_m_sets: Dict[str, Set[Tuple[int, str]]],
    ) -> Tuple[_IntervalIndex, _IntervalIndex, Dict[str, str]]:
        gff_path = ROOT / "database" / "annotation" / "Oryza_sativa.IRGSP-1.0.57.gff3.gz"
        cds_by_chr: Dict[str, List[Tuple[int, int, str]]] = {}
        nc_by_chr: Dict[str, List[Tuple[int, int, Tuple[str, str]]]] = {}
        ncrna_biotype: Dict[str, str] = {}
        if not gff_path.exists():
            return _IntervalIndex({}), _IntervalIndex({}), ncrna_biotype

        valid_chrs = {str(i): f"Chr{i}" for i in range(1, 13)}
        tx_to_gene: Dict[str, str] = {}
        cds_seen: Dict[str, Set[Tuple[int, int, str]]] = {}

        with gzip.open(gff_path, "rt", encoding="utf-8") as fh:
            for line in fh:
                if not line or line[0] == "#":
                    continue
                f = line.split("\t")
                if len(f) < 9:
                    continue
                ch = valid_chrs.get(f[0])
                if ch is None:
                    continue
                kind = f[2]
                if kind == "gene":
                    attrs = f[8]
                    i1 = attrs.find("ID=gene:")
                    if i1 >= 0:
                        j1 = attrs.find(";", i1)
                        gid = attrs[i1 + 8:j1] if j1 >= 0 else attrs[i1 + 8:].rstrip()
                        st = f[6]
                        targets = self.rap_to_msu.get(gid, [gid])
                        if st == "+":
                            s = int(f[3])
                            dest = tss_p_sets.setdefault(ch, set())
                            for loc in targets:
                                dest.add((s, loc))
                        elif st == "-":
                            e = int(f[4])
                            dest = tss_m_sets.setdefault(ch, set())
                            for loc in targets:
                                dest.add((e, loc))
                elif kind == "mRNA":
                    attrs = f[8]
                    i1 = attrs.find("ID=transcript:")
                    i2 = attrs.find("Parent=gene:")
                    if i1 >= 0 and i2 >= 0:
                        j1 = attrs.find(";", i1)
                        j2 = attrs.find(";", i2)
                        tid = attrs[i1 + 14:j1] if j1 >= 0 else attrs[i1 + 14:].rstrip()
                        gid = attrs[i2 + 12:j2] if j2 >= 0 else attrs[i2 + 12:].rstrip()
                        tx_to_gene[tid] = gid
                        st = f[6]
                        targets = self.rap_to_msu.get(gid, [gid])
                        if st == "+":
                            s = int(f[3])
                            dest = tss_p_sets.setdefault(ch, set())
                            for loc in targets:
                                dest.add((s, loc))
                        elif st == "-":
                            e = int(f[4])
                            dest = tss_m_sets.setdefault(ch, set())
                            for loc in targets:
                                dest.add((e, loc))
                elif kind == "CDS":
                    attrs = f[8]
                    i2 = attrs.find("Parent=transcript:")
                    if i2 >= 0:
                        j2 = attrs.find(";", i2)
                        tid = attrs[i2 + 18:j2] if j2 >= 0 else attrs[i2 + 18:].rstrip()
                        gid = tx_to_gene.get(tid, "")
                        if gid:
                            s, e = int(f[3]), int(f[4])
                            # Prefer mapped MSU7 locus if 1-to-1/available, else RAP-DB ID
                            targets = self.rap_to_msu.get(gid, [gid])
                            seen_c = cds_seen.setdefault(ch, set())
                            for loc in targets:
                                key = (s, e, loc)
                                if key not in seen_c:
                                    seen_c.add(key)
                                    cds_by_chr.setdefault(ch, []).append(key)
                elif kind == "ncRNA_gene":
                    attrs = f[8]
                    i1 = attrs.find("ID=gene:")
                    if i1 >= 0:
                        j1 = attrs.find(";", i1)
                        gid = attrs[i1 + 8:j1] if j1 >= 0 else attrs[i1 + 8:].rstrip()
                        ib = attrs.find("biotype=")
                        if ib >= 0:
                            jb = attrs.find(";", ib)
                            bt = attrs[ib + 8:jb] if jb >= 0 else attrs[ib + 8:].rstrip()
                        else:
                            bt = "ncRNA"
                        ncrna_biotype[gid] = bt
                        nc_by_chr.setdefault(ch, []).append((int(f[3]), int(f[4]), (gid, bt)))

        return _IntervalIndex(cds_by_chr), _IntervalIndex(nc_by_chr), ncrna_biotype

    def all_hosts(self, chrom: str, pos: int) -> List[str]:
        """Return ALL overlapping MSU7 gene loci at `(chrom, pos)`."""
        return self.msu_ix.query(chrom, pos)

    def promoter_genes(self, chrom: str, pos: int, window: int = 2000) -> List[str]:
        """Return ALL genes on BOTH strands whose `window`-bp promoter covers `pos`
        using the union of MSU7 + Ensembl/RAP-DB TSSs."""
        seen: Set[str] = set()
        out: List[str] = []
        arr_p = self.tss_p.get(chrom)
        if arr_p:
            i = bisect_left(arr_p, (pos + 1, ""))
            n = len(arr_p)
            limit = pos + window
            while i < n and arr_p[i][0] <= limit:
                loc = arr_p[i][1]
                if loc not in seen:
                    seen.add(loc)
                    out.append(loc)
                i += 1
        arr_m = self.tss_m.get(chrom)
        if arr_m:
            i = bisect_right(arr_m, (pos - 1, "\uffff")) - 1
            limit = pos - window
            while i >= 0 and arr_m[i][0] >= limit:
                loc = arr_m[i][1]
                if loc not in seen:
                    seen.add(loc)
                    out.append(loc)
                i -= 1
        return out

    def promoter_gene(self, chrom: str, pos: int) -> str:
        """Backward-compatible single promoter lookup (prioritizing SA genes & TFs)."""
        genes = self.promoter_genes(chrom, pos)
        if not genes:
            return ""
        for g in genes:
            if g in self.sa_synth_genes:
                return g
        for g in genes:
            if g in self.sa_tfs or g in self.all_tfs:
                return g
        return genes[0]

    def _is_near_splice(self, host: str, pos: int, tol: int = 5) -> bool:
        for t in self.by_locus.get(host, []):
            ex = t.exons
            if len(ex) <= 1:
                continue
            for idx, (s, e) in enumerate(ex):
                if idx > 0 and abs(pos - s) <= tol:
                    return True
                if idx < len(ex) - 1 and abs(pos - e) <= tol:
                    return True
        return False

    def _worst_msu_region(self, host: str, pos: int) -> str:
        """Worst-case region across ALL isoforms of `host` at `pos`, including
        +-5 bp splice junctions across all multi-exon isoforms."""
        best_reg = "intergenic"
        best_pri = -1
        for t in self.by_locus.get(host, []):
            if not t.exons:
                continue
            reg = t.region_of_genomic(pos)
            pri = _REGION_PRIORITY.get(reg, 0)
            if pri > best_pri:
                best_pri = pri
                best_reg = reg
        if best_reg != "CDS" and self._is_near_splice(host, pos, tol=5):
            if _REGION_PRIORITY["splice_site"] > best_pri:
                best_reg = "splice_site"
        return best_reg

    def _score_gene_region(self, gene: str, region: str, target_family: str) -> float:
        if gene and gene in self.transposons:
            return REGION_BIO_WEIGHT["transposon"]
        rw = REGION_BIO_WEIGHT.get(region, REGION_BIO_WEIGHT["intergenic"])

        # Expression / open-chromatin accessibility factor
        cpm = self.expr_cpm.get(gene, 0.0)
        cohorts = self.expr_cohorts.get(gene, 0)
        if cpm == 0.0 and gene in self.msu_to_rap:
            for rap in self.msu_to_rap[gene]:
                c_r = self.expr_cpm.get(rap, 0.0)
                if c_r > cpm:
                    cpm = c_r
                cohorts = max(cohorts, self.expr_cohorts.get(rap, 0))
        ef = 1.0 + min(math.log2(1.0 + cpm) / 8.0, 1.0)
        if cohorts > 0:
            ef *= 1.0 + 0.05 * min(4, cohorts)
        if gene in self.sa_de_genes:
            ef *= 1.25
        if gene in self.pathogen_de_genes or gene in self.de_genes:
            ef *= 1.25

        # Pathway / TF regulatory confounding factor
        if gene in self.sa_synth_genes or gene in self.sa_synth_rap_ids:
            pw = 10.0  # catastrophic: SA biosynthesis target gene!
        elif target_family and (
            gene in self.family_homologs.get(target_family, ())
            or self.all_tfs.get(gene) == target_family
        ):
            pw = 2.5   # same-family paralog / TF confounding
        elif gene in self.sa_tfs:
            pw = 1.8   # another SA-pathway candidate TF
        elif gene in self.all_tfs:
            pw = 1.4   # genome-wide rice TF regulatory hub (1,565 TFs)
        else:
            pw = 1.0

        return round(rw * ef * pw, 4)

    def site_weight(
        self,
        chrom: str,
        pos: int,
        host: str = "",
        region: str = "",
        target_family: str = "",
        strand: Optional[str] = None,
        cut_site: Optional[int] = None,
    ) -> Tuple[float, str, str]:
        """Biological consequence weight w_s for a residual off-target site.

        Uses `cut_site` when provided (falling back to `pos`) for ALL lookups:
        - ALL overlapping MSU7 genes & ALL isoforms (worst-case region + +-5 bp splice);
        - Ensembl/RAP-DB CDS exons & 3,180 ncRNA_gene biotypes;
        - ALL overlapping 2-kb promoters on BOTH + and - strands (MSU7 + RAP-DB TSSs),
          ALWAYS checked even when inside a gene body (`max(gene_body, promoter)`).
        """
        eff_pos = int(cut_site) if cut_site is not None else int(pos)

        best_w = REGION_BIO_WEIGHT["intergenic"]
        best_reg = "intergenic"
        best_host = ""

        def _update(w: float, reg: str, g: str) -> None:
            nonlocal best_w, best_reg, best_host
            if w > best_w or (w == best_w and _REGION_PRIORITY.get(reg, 0) > _REGION_PRIORITY.get(best_reg, 0)):
                best_w, best_reg, best_host = w, reg, g

        # 1) All overlapping MSU7 genes (multi-gene + multi-isoform worst-case)
        msu_hosts = self.all_hosts(chrom, eff_pos)
        seen_msu: Set[str] = set()
        for loc in msu_hosts:
            seen_msu.add(loc)
            if loc in self.transposons:
                if not best_host:
                    best_w = REGION_BIO_WEIGHT["transposon"]
                    best_reg = "transposon"
                    best_host = loc
                continue
            reg = self._worst_msu_region(loc, eff_pos)
            w = self._score_gene_region(loc, reg, target_family)
            _update(w, reg, loc)

        # Preserve caller-supplied host/region only when cut_site was not shifted
        # and caller passed an explicit locus not found in the coordinate index
        # (e.g. synthetic unit tests).
        if host and host not in seen_msu and cut_site is None:
            if host in self.transposons:
                if not best_host:
                    best_w = REGION_BIO_WEIGHT["transposon"]
                    best_reg = "transposon"
                    best_host = host
            else:
                if host in self.by_locus:
                    reg = self._worst_msu_region(host, eff_pos)
                    if reg == "intergenic" and region:
                        reg = region
                else:
                    reg = region or "intergenic"
                w = self._score_gene_region(host, reg, target_family)
                _update(w, reg, host)

        # 2) Ensembl Plants v57 / RAP-DB CDS exons
        for ens_loc in self.ens_cds_ix.query(chrom, eff_pos):
            w = self._score_gene_region(ens_loc, "CDS", target_family)
            _update(w, "CDS", ens_loc)

        # 3) Ensembl Plants v57 ncRNA_gene loci (3,180 ncRNAs)
        for nc_gid, bt in self.ens_ncrna_ix.query(chrom, eff_pos):
            nc_reg = "ncRNA_high" if bt in _HIGH_NCRNA_BIOTYPES else "ncRNA"
            w = self._score_gene_region(nc_gid, nc_reg, target_family)
            _update(w, nc_reg, nc_gid)

        # 4) ALWAYS check 2-kb promoters on BOTH + and - strands (MSU7 + RAP-DB TSSs)
        for pg in self.promoter_genes(chrom, eff_pos, window=2000):
            if pg in self.transposons:
                continue
            w = self._score_gene_region(pg, "promoter", target_family)
            _update(w, "promoter", pg)

        return round(best_w, 4), best_reg, best_host


# =============================================================================
# PAM-Unified Vector-Level Off-Target Risk (Exact Mismatch + Bulge)
# =============================================================================

def _derive_mm_pam_pos(sk: Tuple, info: dict) -> Tuple[str, int, str]:
    """Extract canonical `(chrom, pam_pos_1based, strand)` from an mm_risk_sites entry."""
    if "pam_pos" in info:
        return (str(sk[0]), int(info["pam_pos"]), str(sk[-1]))
    chrom, start, end, strand = sk[0], int(sk[1]), int(sk[2]), str(sk[3])
    pam_pos = end + 1 if strand == "+" else start - 3
    return (str(chrom), pam_pos, strand)


def _derive_bulge_pam_pos(bk: Tuple, binfo: dict) -> Tuple[str, int, str]:
    """Extract canonical `(chrom, pam_pos_1based, strand)` from a bulge_risk_sites entry."""
    if "pam_pos" in binfo:
        return (str(binfo.get("chrom", bk[0])), int(binfo["pam_pos"]), str(binfo.get("strand", bk[-1])))
    chrom = str(binfo.get("chrom", bk[0]))
    strand = str(binfo.get("strand", bk[-1]))
    if strand == "+":
        pam_pos = int(binfo["end"]) + 1
    else:
        pam_pos = int(binfo["start"]) - 3
    return (chrom, pam_pos, strand)


def _is_cds_info(info: dict) -> bool:
    if info.get("bio_region") == "CDS":
        return True
    return bool(info.get("host") and info.get("region") == "CDS")


def _is_paralog_host(bio_host: str, target_families: Set[str], bio_ctx: RiceBioContext) -> bool:
    if not bio_host:
        return False
    for f in target_families:
        if bio_host in bio_ctx.family_homologs.get(f, ()):
            return True
        if bio_ctx.all_tfs.get(bio_host) == f:
            return True
    return False


def _bulge_tier(info: dict) -> str:
    """Classify a bulge hit into one of 4 mutually exclusive tiers."""
    pam_cls = info.get("pam_class")
    if not pam_cls:
        pam_s = str(info.get("pam", ""))
        pam_cls = _PAM_CLASS.get(pam_s[1:], "NGG") if len(pam_s) >= 3 else "NGG"
    if pam_cls == "NGA":
        return "nga"
    bsz = info.get("bulge_size")
    if bsz is None:
        bt = str(info.get("bulge_type", ""))
        bsz = 2 if bt.endswith("2bp") else 1
    if int(bsz) >= 2:
        return "2bp"
    if int(info.get("mismatches", 0)) >= 2:
        return "1bp_2mm"
    return "1bp_1mm"


def compute_vector_offtarget_risk(
    guides: Sequence[dict],
    target_families: Set[str],
    bio_ctx: RiceBioContext,
    cocut_hosts: Set[str],
) -> dict:
    """Compute vector-level off-target risk unified by PAM locus `(chrom, pam_pos, strand)`.

    - Exact mismatch and bulge hits sharing the same PAM locus `(chrom, pam_pos, strand)`
      are unified per guide (`p_guide_locus = max(p_mm, p_bulge)`) before combining
      independently across guides, eliminating double counting in `unified_union_bio`,
      `sa_gene_cfd`, and `paralog_sum`.
    - Both mismatch AND bulge hits feed into `sa_gene_cfd` and `paralog_sum`.
    - Preserves all legacy summary keys while adding granular bulge metrics.
    """
    mm_sites: Dict[Tuple[str, int, str], List[dict]] = {}
    bulge_sites: Dict[Tuple[str, int, str], List[dict]] = {}
    # unified_by_pam[pam_key][guide_idx] = (max_p_for_guide, [infos...])
    unified_by_pam: Dict[Tuple[str, int, str], Dict[int, float]] = {}
    unified_infos: Dict[Tuple[str, int, str], List[dict]] = {}

    for gi, g in enumerate(guides):
        for sk, info in g.get("mm_risk_sites", {}).items():
            bio_host = info.get("bio_host", info.get("host", ""))
            # Never silence an SA biosynthesis gene hit via cocut exclusion
            if (
                info.get("host", "") in cocut_hosts
                and bio_host not in bio_ctx.sa_synth_genes
                and (not bio_host or bio_host in cocut_hosts)
            ):
                continue
            pk = _derive_mm_pam_pos(sk, info)
            mm_sites.setdefault(pk, []).append(info)
            p_mm = min(float(info.get("cfd", 0.0)), 1.0)
            gmap = unified_by_pam.setdefault(pk, {})
            if p_mm > gmap.get(gi, 0.0):
                gmap[gi] = p_mm
            unified_infos.setdefault(pk, []).append(info)

        for bk, binfo in g.get("bulge_risk_sites", {}).items():
            bio_host = binfo.get("bio_host", binfo.get("host", ""))
            if (
                binfo.get("host", "") in cocut_hosts
                and bio_host not in bio_ctx.sa_synth_genes
                and (not bio_host or bio_host in cocut_hosts)
            ):
                continue
            pk = _derive_bulge_pam_pos(bk, binfo)
            bulge_sites.setdefault(pk, []).append(binfo)
            p_b = min(float(binfo.get("bulge_score", binfo.get("score", 0.0))), 1.0)
            gmap = unified_by_pam.setdefault(pk, {})
            if p_b > gmap.get(gi, 0.0):
                gmap[gi] = p_b
            unified_infos.setdefault(pk, []).append(binfo)

    # 1) Exact mismatch aggregates (keyed by PAM locus)
    union_sum = union_cds = union_max = union_cds_max = 0.0
    union_bio = union_bio_max = 0.0
    seed0_sum = 0.0
    n_gt02 = 0
    for infos in mm_sites.values():
        p_none = 1.0
        for info in infos:
            p_none *= 1.0 - min(float(info.get("cfd", 0.0)), 1.0)
        u = 1.0 - p_none
        union_sum += u
        if u > union_max:
            union_max = u
        if any(_is_cds_info(i) for i in infos):
            union_cds += u
            if u > union_cds_max:
                union_cds_max = u
        bw = max(float(i.get("bio_weight", 0.10)) for i in infos)
        union_bio += u * bw
        if u * bw > union_bio_max:
            union_bio_max = u * bw
        if u > 0.2:
            n_gt02 += 1
        if any(i.get("seed_mm", 99) == 0 for i in infos):
            seed0_sum += u

    # 2) Bulge aggregates + granular CDS tier breakdown (keyed by PAM locus)
    b_sum = b_cds = b_max = b_bio = b_cds_max = b_max_thermo = 0.0
    b_n_cds = 0
    b_1bp_1mm_cds = 0
    b_1bp_2mm_cds = 0
    b_2bp_cds = 0
    b_nga_cds = 0

    for infos in bulge_sites.values():
        p_none = 1.0
        best_info = infos[0]
        best_sc = -1.0
        for info in infos:
            sc = min(float(info.get("bulge_score", info.get("score", 0.0))), 1.0)
            p_none *= 1.0 - sc
            th = float(info.get("thermo_prob", 0.0))
            if th > b_max_thermo:
                b_max_thermo = th
            if sc > best_sc:
                best_sc = sc
                best_info = info
        u = 1.0 - p_none
        b_sum += u
        if u > b_max:
            b_max = u
        if any(_is_cds_info(i) for i in infos):
            b_cds += u
            b_n_cds += 1
            if u > b_cds_max:
                b_cds_max = u
            tier = _bulge_tier(best_info)
            if tier == "1bp_1mm":
                b_1bp_1mm_cds += 1
            elif tier == "1bp_2mm":
                b_1bp_2mm_cds += 1
            elif tier == "2bp":
                b_2bp_cds += 1
            else:
                b_nga_cds += 1
        bw = max(float(i.get("bio_weight", 0.10)) for i in infos)
        b_bio += u * bw

    # 3) PAM-unified risk across BOTH exact mismatch & bulge hits
    unified_union_bio = 0.0
    sa_gene_cfd = 0.0
    paralog_sum = 0.0
    for pk, gmap in unified_by_pam.items():
        p_none = 1.0
        for p_g in gmap.values():
            p_none *= 1.0 - min(p_g, 1.0)
        u_loc = 1.0 - p_none
        infos = unified_infos[pk]
        bw_loc = max(float(i.get("bio_weight", 0.10)) for i in infos)
        unified_union_bio += u_loc * bw_loc

        if any(
            (i.get("bio_host", "") in bio_ctx.sa_synth_genes)
            or (i.get("bio_host", "") in bio_ctx.sa_synth_rap_ids)
            for i in infos
        ):
            if u_loc > sa_gene_cfd:
                sa_gene_cfd = u_loc

        if any(_is_paralog_host(i.get("bio_host", ""), target_families, bio_ctx) for i in infos):
            paralog_sum += u_loc

    return {
        "union_sum": round(union_sum, 4),
        "union_cds": round(union_cds, 4),
        "union_max": round(union_max, 4),
        "union_cds_max": round(union_cds_max, 4),
        "union_bio": round(union_bio, 4),
        "union_bio_max": round(union_bio_max, 4),
        "n_gt02": n_gt02,
        "seed0_sum": round(seed0_sum, 4),
        "n_sites": len(mm_sites),
        "sa_gene_cfd": round(sa_gene_cfd, 4),
        "paralog_sum": round(paralog_sum, 4),
        "bulge_n_sites": len(bulge_sites),
        "bulge_n_cds": b_n_cds,
        "bulge_union_sum": round(b_sum, 4),
        "bulge_union_cds": round(b_cds, 4),
        "bulge_union_bio": round(b_bio, 4),
        "bulge_max_score": round(b_max, 4),
        "bulge_cds_max": round(b_cds_max, 4),
        "bulge_1bp_1mm_cds": b_1bp_1mm_cds,
        "bulge_1bp_2mm_cds": b_1bp_2mm_cds,
        "bulge_2bp_cds": b_2bp_cds,
        "bulge_nga_cds": b_nga_cds,
        "bulge_max_thermo": round(b_max_thermo, 4),
        "unified_union_bio": round(unified_union_bio, 4),
    }
