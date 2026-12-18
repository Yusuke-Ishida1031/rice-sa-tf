# -*- coding: utf-8 -*-
"""Bulge-aware genome-wide off-target scan + bulge-extended CFD (bCFD).

Background
----------
The original off-target pipeline (off_target.py) only enumerates
substitution off-targets (20 nt protospacer + NGG, <=4 mismatches).  Cas9
also tolerates single/double nucleotide bulges: an unpaired base in the
guide RNA (RNA bulge) or in the genomic target (DNA bulge) while the rest
of the protospacer pairs (Cas-OFFinder model, Bae et al. 2014
Bioinformatics 30:1473).  This module adds that search space and a
bulge-aware score.

Two models are implemented
--------------------------
1. Exhaustive bulge enumeration (Cas-OFFinder style):
   canonical NGG PAM only, both strands, whole genome;
   - RNA bulge of size b (b = 1, 2): guide RNA has b extra contiguous
     bases, genomic protospacer length 20 - b;
   - DNA bulge of size b (b = 1, 2): genomic target has b extra contiguous
     bases, protospacer length 20 + b;
   aligned mismatches <= max_mm (default 4).  DNA-bulge skips at the extreme
   5' end (j = 0) are excluded because they merely re-describe ordinary
   20-nt protospacers with the same PAM.  Alignment positions where the
   skipped base is identical to its neighbour can yield several equivalent
   skipped positions for one site; the best alignment per (site, class) is
   kept (highest bCFD, then fewest mismatches, then smallest skip index).

2. Bulge-extended CFD (bCFD):
   bCFD = CFD PAM weight * product of CFD mismatch weights over aligned
   pairs (guide position 1..20) * product of bulge pseudo-weights.
   Bulge pseudo-weight at guide position k (0-based) is the mean of the
   three CFD mismatch weights of the guide base at that position
   (Doench 2016 table in data/cfd_data.json).  RNA bulge: every skipped
   guide base j contributes bulge_w[j, guide[j]].  DNA bulge: skipped
   genomic base t (0..b-1) at skip start j contributes the weight at guide
   position min(j + t, 19).  This is a transparent extension of CFD, not a
   calibrated cleavage probability; it lies on the same 0-1 scale as CFD
   (1 = perfect on-target) and is compared against the same 0.6 hard gate.

Search implementation
---------------------
For one strand the scan enumerates canonical NGG PAM sites once per guide
(0-based PAM start q; 25-bp footprint q-22..q+2 must be N-free).  Each
block gathers the 22 upstream bases S22 = arr[q-22:q] and builds five
diagonal mismatch matrices D0..D4 (guide position i against S22[i+off]).
Every bulge class is then a prefix+suffix sum combination of those
diagonals:
    DNA b=2: P0[:, j] + S2[:, j]       j = 1..20
    DNA b=1: P1[:, j] + S2[:, j]       j = 1..20
    RNA b=1: P3[:, j] + S2[:, j + 1]   j = 0..19
    RNA b=2: P4[:, j] + S2[:, j + 2]   j = 0..18
This shares the PAM-site enumeration and the base comparisons across all
four classes (about 10x less work than scanning the classes separately).

Self locus: hits whose genomic footprint (protospacer + PAM) overlaps the
intended on-target footprint on the same chromosome are discarded.
"""
import numpy as np

from off_target import _cfd_tables
from reference import load_genome

MAX_MM = 4
MAX_BULGE = 2
BLOCK = 1 << 19               # PAM sites per vectorized block

_BASE_IDX = {"A": 0, "C": 1, "G": 2, "T": 3}
_ENC = np.full(256, 4, dtype=np.uint8)
for _ch, _v in _BASE_IDX.items():
    _ENC[ord(_ch)] = _v
_COMP_CODE = np.array([3, 2, 1, 0, 4], dtype=np.uint8)   # N stays 4
_DEC = "ACGTN"


def encode(seq):
    return _ENC[np.frombuffer(seq.encode("ascii"), dtype=np.uint8)]


def decode(codes):
    return "".join(_DEC[int(c)] for c in codes)


def _bulge_table(mmw):
    """bulge_w[k, g] = mean CFD mismatch weight over the 3 other bases."""
    t = np.zeros((20, 4), dtype=float)
    for k in range(20):
        for g in range(4):
            t[k, g] = sum(float(mmw[k, g, o]) for o in range(4) if o != g) / 3.0
    return t


class BulgeScanner:
    """Preloaded genome + vectorized bulge scan engine."""

    def __init__(self, genome=None, max_mm=MAX_MM, max_bulge=MAX_BULGE,
                 block=BLOCK):
        self.genome = genome if genome is not None else load_genome()
        self.chr_names = sorted(self.genome)
        self.max_mm = max_mm
        self.max_bulge = max_bulge
        self.block = block
        self.mmw, self.pamw = _cfd_tables()
        self.bulge_w = _bulge_table(self.mmw)
        self.coded = {}
        self.rc_coded = {}
        for cname in self.chr_names:
            arr = encode(self.genome[cname])
            self.coded[cname] = arr
            self.rc_coded[cname] = _COMP_CODE[arr[::-1]]
        self._valid25 = {}

    def valid25(self, cname):
        """valid25[p]: 25-bp window p..p+24 has no N."""
        if cname not in self._valid25:
            arr = self.coded[cname]
            is_n = (arr > 3).astype(np.int32)
            cs = np.concatenate((np.zeros(1, dtype=np.int32), np.cumsum(is_n)))
            self._valid25[cname] = (cs[25:] - cs[:-25]) == 0
        return self._valid25[cname]

    def _pref(self, D):
        P = np.zeros((D.shape[0], D.shape[1] + 1), dtype=np.int8)
        P[:, 1:] = np.cumsum(D, axis=1, dtype=np.int8)
        return P

    def _suff(self, D):
        S = np.zeros((D.shape[0], D.shape[1] + 1), dtype=np.int8)
        S[:, :-1] = np.cumsum(D[:, ::-1], axis=1, dtype=np.int8)[:, ::-1]
        return S

    def _score_hit(self, g, site, btype, b, j, pam_last2):
        """Scalar bCFD + mismatch list for one bulge alignment."""
        score = float(self.pamw[pam_last2[0], pam_last2[1]])
        if score == 0.0:
            return 0.0, 0, ""
        mm_cnt = 0
        desc = []
        if btype == "RNA":
            pairs = [(i, i) for i in range(j)] + \
                    [(i, i - b) for i in range(j + b, 20)]
        else:
            pairs = [(i, i) for i in range(j)] + \
                    [(i, i + b) for i in range(j, 20)]
        for i, s in pairs:
            gi, o = int(g[i]), int(site[s])
            if gi != o:
                score *= float(self.mmw[i, gi, o])
                mm_cnt += 1
                desc.append(f"{i + 1}{_DEC[gi]}>{_DEC[o]}")
        if btype == "RNA":
            bks = list(range(j, j + b))
        else:
            bks = [min(j + t, 19) for t in range(b)]
        for k in bks:
            score *= float(self.bulge_w[k, int(g[k])])
        return score, mm_cnt, ";".join(desc)

    def _scan_orientation(self, arr, valid25, g, max_mm, max_bulge,
                          cname, minus, target):
        """All bulge hits on one strand orientation (arr is plus or revcomp)."""
        n = len(arr)
        N25 = n - 25 + 1
        if N25 <= 0:
            return []
        # p25 -> q = p25 + 22 ; PAM at q..q+2 with q+1,q+2 == G
        mask = (valid25[:N25] &
                (arr[23:23 + N25] == 2) & (arr[24:24 + N25] == 2))
        q_all = np.nonzero(mask)[0].astype(np.int64) + 22
        if q_all.size == 0:
            return []
        g8 = np.asarray(g, dtype=np.uint8)
        hits = []
        for c0 in range(0, q_all.size, self.block):
            qb = q_all[c0:c0 + self.block]
            nb = qb.size
            mat = np.empty((nb, 22), dtype=np.uint8)
            for off in range(22):
                mat[:, off] = arr[qb - 22 + off]
            D1 = mat[:, 1:21] != g8[None, :]
            D2 = mat[:, 2:22] != g8[None, :]
            D3 = mat[:, 3:22] != g8[None, :19]
            P1 = self._pref(D1)
            P3 = self._pref(D3)
            S2 = self._suff(D2)
            specs = [
                ("DNA", 1, 21, P1[:, 1:21] + S2[:, 1:21], 1, 1),
                ("RNA", 1, 19, P3[:, :20] + S2[:, 1:21], 0, 3),
            ]
            if max_bulge >= 2:
                D0 = mat[:, 0:20] != g8[None, :]
                D4 = mat[:, 4:22] != g8[None, :18]
                P0 = self._pref(D0)
                P4 = self._pref(D4)
                specs.append(("DNA", 2, 22, P0[:, 1:21] + S2[:, 1:21],
                              1, 0))
                specs.append(("RNA", 2, 18, P4[:, :19] + S2[:, 2:21],
                              0, 4))
            for btype, b, L, mm, joff, sbase in specs:
                rows, cols = np.nonzero(mm <= max_mm)
                if rows.size == 0:
                    continue
                bounds = np.flatnonzero(np.diff(rows)) + 1
                starts = np.concatenate(([0], bounds))
                ends = np.concatenate((bounds, [rows.size]))
                for s0, s1 in zip(starts, ends):
                    r = int(rows[s0])
                    q = int(qb[r])
                    if minus:
                        site_start = n - q + 1
                        site_end = n - q + L
                        strand = "-"
                    else:
                        site_start = q - L + 1
                        site_end = q
                        strand = "+"
                    if target and cname == target["chrom"]:
                        if strand == "+":
                            lo, hi = site_start, site_end + 3
                        else:
                            lo, hi = site_start - 3, site_end
                        if lo <= target["end"] and target["start"] <= hi:
                            continue
                    site = mat[r, sbase:sbase + L]
                    best = None
                    for t in range(s0, s1):
                        j = int(cols[t]) + joff
                        bcfd, mmc, desc = self._score_hit(
                            g, site, btype, b, j, (2, 2))
                        key = (round(bcfd, 4), -mmc, -j)
                        if best is None or key > best[0]:
                            best = (key, j, bcfd, mmc, desc)
                    _k, j, bcfd, mmc, desc = best
                    if btype == "RNA":
                        bbase = decode(g[j:j + b])
                    else:
                        bbase = decode(site[j:j + b])
                    pam_codes = arr[q:q + 3]
                    hits.append({
                        "chrom": cname,
                        "site_start": site_start,
                        "site_end": site_end,
                        "strand": strand,
                        "pam": decode(pam_codes),
                        "off_protospacer": decode(site),
                        "bulge_type": btype,
                        "bulge_size": b,
                        "bulge_pos": j + 1,
                        "bulge_base": bbase,
                        "mismatches": mmc,
                        "mismatch_desc": desc,
                        "bcfd": round(float(bcfd), 4),
                        "total_edits": mmc + b,
                    })
        return hits

    # ------------------------------------------------------------ public
    def scan_guide(self, guide, target=None, max_mm=None, max_bulge=None):
        """All bulge off-targets of one 20 nt guide, sorted by bCFD desc.

        target: optional dict(chrom, start, end) with the 1-based genomic
        interval (protospacer + PAM) of the intended on-target; any hit
        whose footprint overlaps it is dropped.
        """
        if max_mm is None:
            max_mm = self.max_mm
        if max_bulge is None:
            max_bulge = self.max_bulge
        if len(guide) != 20 or set(guide) - set("ACGT"):
            raise ValueError("guide must be a 20 nt ACGT sequence")
        g = np.array([_BASE_IDX[c] for c in guide], dtype=np.uint8)
        hits = []
        for cname in self.chr_names:
            v25 = self.valid25(cname)
            for minus in (False, True):
                arr = self.rc_coded[cname] if minus else self.coded[cname]
                # valid25 is indexed on the plus strand; the revcomp array
                # mirrors it, so the mask is reversed for the minus strand
                hits.extend(self._scan_orientation(
                    arr, v25[::-1] if minus else v25, g, max_mm, max_bulge,
                    cname, minus, target))
        hits.sort(key=lambda d: (-d["bcfd"], d["total_edits"],
                                 d["mismatches"]))
        return hits
