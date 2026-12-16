# -*- coding: utf-8 -*-
"""CFD off-target scoring (Cutting Frequency Determination).

Reference
---------
Doench JG, Fusi N, Sullender M, et al. Optimized sgRNA design to maximize
activity and minimize off-target effects of CRISPR-Cas9. Nat Biotechnol
2016, 34(2):184-91.

The mismatch and PAM weight tables are the published supplemental weights
(Doench 2016, sgRNA Design Rules); the scoring algorithm follows the
reference implementation semantics:

- guide (wt) and off-target (off) sequences are 20 nt protospacers WITHOUT
  the PAM, both written 5'->3' on the protospacer strand;
- T is converted to U in both sequences, and the off-target base in the
  weight-table key is expressed as its Watson-Crick complement
  ('r{guide base}:d{complement of off-target base},position'), positions 1-20;
- the CFD score is the product of per-mismatch weights times the PAM weight
  (keyed by the last two PAM bases, 16 combinations).

Data file: data/cfd_data.json (mm + pam tables).
"""
import json
from pathlib import Path

DATA = Path(__file__).resolve().parent / "data" / "cfd_data.json"
_COMP = {"A": "T", "C": "G", "G": "C", "T": "A", "U": "A"}


def load_weights():
    with open(DATA, encoding="utf-8") as fh:
        d = json.load(fh)
    return d["mm"], d["pam"]


_MM, _PAM = load_weights()


def cfd_score(guide: str, off: str, pam: str = "AGG") -> float:
    """CFD score of one guide / off-target pair (protospacer sequences only)."""
    if len(guide) != len(off):
        raise ValueError("guide and off-target lengths differ")
    pam2 = pam[-2:].upper()
    score = _PAM.get(pam2, 0.0)
    if score == 0.0:
        return 0.0
    wt = guide.upper().replace("T", "U")
    ot = off.upper().replace("T", "U")
    for i, (w, s) in enumerate(zip(wt, ot)):
        if w != s:
            key = "r" + w + ":d" + _COMP[s] + "," + str(i + 1)
            w_mm = _MM.get(key)
            if w_mm is None:
                return 0.0
            score *= w_mm
    return score
