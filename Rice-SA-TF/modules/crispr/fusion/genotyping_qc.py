# -*- coding: utf-8 -*-
"""Thermodynamic QC for T0 genotyping / sequencing primers.

Adapted for the vfinal3_revision1 fusion audit layer from aleph31's MVP
(``knockout_bio.py`` DNA nearest-neighbor block and ``genotyping_pro.py``
``_oligo_thermo_ok`` thresholds, source branch ``aleph31_pro @ df574ca``):

- SantaLucia & Hicks (2004, DNA_NN4) nearest-neighbor Tm with SantaLucia (1998)
  entropic salt correction and von Ahsen (2001) Mg2+/dNTP monovalent-equivalent
  correction; matches Biopython ``Tm_NN(DNA_NN4, Na=50, Mg=1.5, dNTPs=0.2)``.
- Full-length antiparallel DNA hairpin and 3'-anchored hetero/self dimer checks
  (no 12-nt truncation).

This module only reports QC flags on the existing Phase B amplicon/sequencing
primers; it does not redesign primers or relax any canonical gate.
"""
from __future__ import annotations

import math
from functools import lru_cache
from typing import Dict, List, Tuple

# SantaLucia & Hicks (2004, DNA_NN4) (dH kcal/mol, dS cal/(mol*K)) at 1 M NaCl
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
_PCR_NA_EQ = (50.0 + 120.0 * math.sqrt(max(0.0, 1.5 - 0.2))) * 1e-3
_DNA_HAIRPIN_LOOP = {
    3: 5.4, 4: 5.6, 5: 5.7, 6: 5.4, 7: 6.0, 8: 5.5, 9: 6.4, 10: 6.5,
}
_COMP = {"A": "T", "T": "A", "C": "G", "G": "C"}


def _revcomp(seq: str) -> str:
    return "".join(_COMP.get(c, "N") for c in reversed(seq.upper()))


def _dna_hairpin_loop_dg(loop_len: int) -> float:
    if loop_len < 3:
        return 99.0
    if loop_len in _DNA_HAIRPIN_LOOP:
        return _DNA_HAIRPIN_LOOP[loop_len]
    return 6.5 + 2.44 * _R_GAS * _T37 * math.log(loop_len / 10.0)


def dna_nn_tm(seq: str, ct_uM: float = 0.25, na_mM: float = 50.0,
              mg_mM: float = 1.5, dntp_mM: float = 0.2) -> float:
    """Nearest-neighbor Tm (deg C) in standard PCR buffer (DNA_NN4)."""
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
    is_selfcomp = (s == _revcomp(s))
    if is_selfcomp:
        dS -= 1.4
    ct = max(ct_uM, 1e-6) * 1e-6
    k_conc = ct if is_selfcomp else (ct / 4.0)
    free_mg = max(0.0, mg_mM - dntp_mM)
    na_eq_mM = max(1e-6, na_mM + 120.0 * math.sqrt(free_mg))
    na_eq = na_eq_mM * 1e-3
    dS += 0.368 * (n - 1) * math.log(na_eq)
    tm = (dH * 1000.0) / (dS + 1.987 * math.log(k_conc)) - 273.15
    return round(tm, 2)


def _dna_stem_dg(strand53: str, na_eq: float = _PCR_NA_EQ) -> float:
    """dG_37 (kcal/mol) of a perfectly matched antiparallel DNA stem >=2 bp."""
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
    if strand53[0] in "AT":
        dH += 2.2
        dS += 6.9
    if strand53[-1] in "AT":
        dH += 2.2
        dS += 6.9
    if na_eq > 0.0 and na_eq != 1.0:
        dS += 0.368 * (n - 1) * math.log(na_eq)
    return dH - _T37 * (dS / 1000.0)


@lru_cache(maxsize=200000)
def dna_antiparallel_hairpin(seq: str, min_loop: int = 3) -> Tuple[int, float]:
    """True antiparallel DNA hairpin (max_stem_bp, min_dG_kcal_at_37C)."""
    s = seq.upper()
    n = len(s)
    best_stem = 0
    best_dg = 0.0
    for i in range(n):
        for j in range(i + min_loop + 1, n):
            if i > 0 and j + 1 < n and _COMP.get(s[i - 1]) == s[j + 1]:
                continue
            k = 0
            while (i + k) + min_loop < (j - k) and _COMP.get(s[i + k]) == s[j - k]:
                k += 1
            if k >= 2:
                if k > best_stem:
                    best_stem = k
                for m in range(2, k + 1):
                    loop_len = (j - m + 1) - (i + m - 1) - 1
                    if loop_len < min_loop:
                        break
                    dg = _dna_stem_dg(s[i:i + m]) + _dna_hairpin_loop_dg(loop_len)
                    if dg < best_dg:
                        best_dg = dg
    return best_stem, round(best_dg, 2)


def dna_3p_dimer(a: str, b: str, window: int = 10) -> Tuple[int, float]:
    """True antiparallel 3'-anchored DNA dimer (max_run, min_dG_kcal)."""
    _ = window
    ta = a.upper()
    tb = b.upper()
    rb = tb[::-1]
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
            involves_a3p = (i >= na - 1)
            involves_b3p = (start_i + off <= 1)
            if involves_a3p or involves_b3p:
                if run_len > best_run:
                    best_run = run_len
                if run_len >= 2:
                    dg = 1.96 + _dna_stem_dg(ta[start_i:i])
                    if dg < best_dg:
                        best_dg = dg
    return best_run, round(best_dg, 2)


def oligo_qc(seq: str, tm_range: Tuple[float, float] = (50.0, 68.0)) -> dict:
    """Basic Tm/hairpin/self-dimer QC for one oligo."""
    s = str(seq or "").upper()
    if not s or set(s) - set("ACGT"):
        return {
            "seq": s, "length": len(s), "gc_pct": 0.0, "tm_nn": 0.0,
            "hairpin_stem": 0, "hairpin_dg": 0.0,
            "self_dimer_run": 0, "self_dimer_dg": 0.0,
            "tm_out_of_range": True,
        }
    gc = round(100.0 * sum(1 for c in s if c in "GC") / len(s), 1)
    tm = dna_nn_tm(s)
    hs, hdg = dna_antiparallel_hairpin(s)
    run, rdg = dna_3p_dimer(s, s)
    return {
        "seq": s, "length": len(s), "gc_pct": gc, "tm_nn": tm,
        "hairpin_stem": hs, "hairpin_dg": hdg,
        "self_dimer_run": run, "self_dimer_dg": rdg,
        "tm_out_of_range": not (tm_range[0] <= tm <= tm_range[1]),
    }


def audit_amplicon_rows(rows, tm_range: Tuple[float, float] = (50.0, 68.0),
                        max_dtm_nn: float = 4.0):
    """Audit canonical ``amplicon_primers.tsv`` rows for primer QC.

    Uses aleph31's ``_oligo_thermo_ok`` thresholds:
      hairpin risk when stem > 6 AND dG < -3.8
      self/hetero dimer risk when 3'-anchored run >= 4 AND dG <= -4.5
    plus |Tm_fwd - Tm_rev| <= 4.0 C (NN Tm at PCR salt).
    Returns (detail_rows, summary_dict); flags are audit signals only.
    """
    details = []
    n_rows = 0
    n_with_flag = 0
    n_dimer = 0
    n_hairpin = 0
    n_tm = 0
    n_dtm = 0
    for r in rows:
        n_rows += 1
        fwd = str(r.get("fwd_seq", "") or "").upper()
        rev = str(r.get("rev_seq", "") or "").upper()
        sq = str(r.get("seq_primer_seq", "") or "").upper()
        fq = oligo_qc(fwd, tm_range)
        rq = oligo_qc(rev, tm_range)
        sqq = oligo_qc(sq, tm_range) if sq else None
        het_run, het_dg = dna_3p_dimer(fwd, rev) if fwd and rev else (0, 0.0)
        flags: List[str] = []
        if fq["tm_out_of_range"]:
            flags.append("fwd_tm")
            n_tm += 1
        if rq["tm_out_of_range"]:
            flags.append("rev_tm")
            n_tm += 1
        if sqq and sqq["tm_out_of_range"]:
            flags.append("sq_tm")
            n_tm += 1
        if abs(fq["tm_nn"] - rq["tm_nn"]) > max_dtm_nn:
            flags.append("dtm_nn")
            n_dtm += 1
        if (fq["hairpin_stem"] > 6 and fq["hairpin_dg"] < -3.8) or (
                rq["hairpin_stem"] > 6 and rq["hairpin_dg"] < -3.8) or (
                sqq and sqq["hairpin_stem"] > 6 and sqq["hairpin_dg"] < -3.8):
            flags.append("hairpin")
            n_hairpin += 1
        if (fq["self_dimer_run"] >= 4 and fq["self_dimer_dg"] <= -4.5) or (
                rq["self_dimer_run"] >= 4 and rq["self_dimer_dg"] <= -4.5) or (
                sqq and sqq["self_dimer_run"] >= 4 and sqq["self_dimer_dg"] <= -4.5) or (
                het_run >= 4 and het_dg <= -4.5):
            flags.append("dimer")
            n_dimer += 1
        if flags:
            n_with_flag += 1
        details.append({
            "candidate": r.get("candidate", ""),
            "guide_no": r.get("guide_no", ""),
            "pair_no": r.get("pair_no", ""),
            "fwd_name": r.get("fwd_name", ""),
            "fwd_seq": fwd,
            "fwd_tm_nn": fq["tm_nn"],
            "fwd_gc_pct": fq["gc_pct"],
            "fwd_hairpin_stem": fq["hairpin_stem"],
            "fwd_hairpin_dg": fq["hairpin_dg"],
            "fwd_self_dimer_run": fq["self_dimer_run"],
            "fwd_self_dimer_dg": fq["self_dimer_dg"],
            "rev_name": r.get("rev_name", ""),
            "rev_seq": rev,
            "rev_tm_nn": rq["tm_nn"],
            "rev_gc_pct": rq["gc_pct"],
            "rev_hairpin_stem": rq["hairpin_stem"],
            "rev_hairpin_dg": rq["hairpin_dg"],
            "rev_self_dimer_run": rq["self_dimer_run"],
            "rev_self_dimer_dg": rq["self_dimer_dg"],
            "pair_hetero_dimer_run": het_run,
            "pair_hetero_dimer_dg": het_dg,
            "sq_name": r.get("seq_primer_name", "") if sq else "",
            "sq_tm_nn": sqq["tm_nn"] if sqq else "",
            "sq_hairpin_stem": sqq["hairpin_stem"] if sqq else "",
            "sq_hairpin_dg": sqq["hairpin_dg"] if sqq else "",
            "sq_self_dimer_run": sqq["self_dimer_run"] if sqq else "",
            "sq_self_dimer_dg": sqq["self_dimer_dg"] if sqq else "",
            "dtm_nn": round(abs(fq["tm_nn"] - rq["tm_nn"]), 2),
            "flags": ";".join(flags) if flags else "none",
            "qc_status": "flag" if flags else "pass",
        })
    summary = {
        "n_rows": n_rows,
        "n_rows_with_flag": n_with_flag,
        "n_tm_flag": n_tm,
        "n_dtm_flag": n_dtm,
        "n_hairpin_flag": n_hairpin,
        "n_dimer_flag": n_dimer,
        "tm_range": f"{tm_range[0]}-{tm_range[1]}",
        "max_dtm_nn": max_dtm_nn,
    }
    return details, summary
