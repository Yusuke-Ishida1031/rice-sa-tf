# -*- coding: utf-8 -*-
"""Bulge-aware genome-wide off-target scan + bulge-extended CFD (bCFD).

Adapted for the vfinal3_revision1 fusion audit layer from wujiaqin's MVP
(``bulge_off_target.py``, source branch ``wujiaqin @ 58cf53a``).  The scoring
and vectorized scan implementation are kept verbatim; this wrapper adds
``load_genome_fasta`` and ``audit_guides_bcfd`` so the scorer can be applied
as an independent cross-audit on the canonical formal guide table.

Model (unchanged from wujiaqin's MVP)
-------------------------------------
1. Exhaustive bulge enumeration (Cas-OFFinder style):
   canonical NGG PAM only, both strands, whole genome;
   - RNA bulge of size b (b = 1, 2): guide RNA has b extra contiguous bases,
     genomic protospacer length 20 - b;
   - DNA bulge of size b (b = 1, 2): genomic target has b extra contiguous
     bases, protospacer length 20 + b;
   aligned mismatches <= max_mm (default 4).  DNA-bulge skips at the extreme
   5' end (j = 0) are excluded because they merely re-describe ordinary
   20-nt protospacers with the same PAM.
2. bCFD = CFD PAM weight * product of CFD mismatch weights over aligned pairs
   * product of bulge pseudo-weights (mean of the three CFD mismatch weights
   at that guide position).  It is a transparent extension of Doench 2016 CFD
   on the same 0-1 scale; it is NOT an experimentally calibrated cleavage
   probability and is used here only as an independent audit/flag, not as a
   replacement for the canonical CRISPR-Bulge gate.
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

_HERE = Path(__file__).resolve().parent
_CRISPR_DIR = _HERE.parent
for _p in (str(_HERE), str(_CRISPR_DIR)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

from off_target import _cfd_tables  # noqa: E402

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


def load_genome_fasta(path, chroms=None):
    """Load a FASTA genome into ``{contig_name: uppercase sequence}``."""
    wanted = set(chroms) if chroms else None
    out, name, buf = {}, None, []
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
        if genome is None:
            from reference import load_genome
            genome = load_genome()
        self.genome = genome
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


# --------------------------------------------------------------------------
# Fusion adapter on the canonical formal-guid table
# --------------------------------------------------------------------------
def _target_interval(row):
    """1-based protospacer+PAM interval for the intended on-target."""
    gs, ge = int(row["guide_start"]), int(row["guide_end"])
    if row["strand"] == "+":
        return {"chrom": row["chrom"], "start": gs, "end": ge + 3}
    return {"chrom": row["chrom"], "start": gs - 3, "end": ge}


def audit_guides_bcfd(rows, scanner, fail_threshold=0.6, watch_threshold=0.5):
    """Run wujiaqin's bCFD scan as an independent cross-audit on guide rows.

    ``rows`` is an iterable of dicts with at least: candidate, guide_no,
    protospacer, chrom, guide_start, guide_end, strand.
    Returns one dict per guide; verdict: fail_bulge_gate if max bCFD > 0.6,
    watch if >= 0.5 else pass.  Nothing here modifies the canonical gates.
    """
    out = []
    for r in rows:
        ps = str(r.get("protospacer", "")).strip().upper()
        base = {
            "candidate": r.get("candidate", ""),
            "guide_no": r.get("guide_no", ""),
            "protospacer": ps,
            "bcfd_max": 0.0,
            "bcfd_n_gt06": 0,
            "bcfd_verdict": "pass",
            "bcfd_top_chrom": "",
            "bcfd_top_strand": "",
            "bcfd_top_site": "",
            "bcfd_top_pam": "",
            "bcfd_top_off_protospacer": "",
            "bcfd_top_type": "",
            "bcfd_top_size": "",
            "bcfd_top_pos": "",
            "bcfd_top_mismatches": "",
            "bcfd_top_mismatch_desc": "",
            "bcfd_total_hits": 0,
        }
        if len(ps) != 20 or set(ps) - set("ACGT"):
            base["bcfd_verdict"] = "invalid_guide"
            out.append(base)
            continue
        try:
            target = _target_interval(r)
            hits = scanner.scan_guide(ps, target=target)
        except Exception as exc:  # noqa: BLE001 - fail -> manual review, never pass
            base["bcfd_verdict"] = f"scan_error:{type(exc).__name__}"
            out.append(base)
            continue
        base["bcfd_total_hits"] = len(hits)
        if hits:
            top = hits[0]
            base.update({
                "bcfd_max": round(float(top["bcfd"]), 4),
                "bcfd_n_gt06": sum(1 for h in hits
                                   if float(h["bcfd"]) > fail_threshold),
                "bcfd_top_chrom": top["chrom"],
                "bcfd_top_strand": top["strand"],
                "bcfd_top_site": f"{top['chrom']}:{top['site_start']}-{top['site_end']}",
                "bcfd_top_pam": top["pam"],
                "bcfd_top_off_protospacer": top["off_protospacer"],
                "bcfd_top_type": top["bulge_type"],
                "bcfd_top_size": top["bulge_size"],
                "bcfd_top_pos": top["bulge_pos"],
                "bcfd_top_mismatches": top["mismatches"],
                "bcfd_top_mismatch_desc": top["mismatch_desc"],
            })
        m = base["bcfd_max"]
        if m > fail_threshold:
            base["bcfd_verdict"] = "fail_bulge_gate"
        elif m >= watch_threshold:
            base["bcfd_verdict"] = "watch"
        else:
            base["bcfd_verdict"] = "pass"
        out.append(base)
    return out


def scan_region_bruteforce(scanner, guide, chrom, lo, hi, flank=2000,
                           max_mm=8):
    """Regional brute-force bulge cross-check (from wujiaqin's bulge_audit.py,
    author May-597).

    Independently enumerates every canonical NGG PAM in [lo-flank, hi+flank]
    on both strands for one guide (RNA/DNA bulge 1-2 nt) and keeps the best
    alignment per bulge class/site.  Useful as a no-index regional control for
    the whole-genome vectorized bCFD scanner.
    """
    g = [_BASE_IDX[c] for c in guide]
    arr = scanner.coded[chrom]
    n = len(arr)
    a = max(0, lo - 1 - flank)          # 0-based inclusive
    b = min(n, hi + flank)              # 0-based exclusive
    sub_plus = arr[a:b]
    sub_minus = scanner.rc_coded[chrom][n - b:n - a]
    out = []
    for seq, minus in ((sub_plus, False), (sub_minus, True)):
        m = len(seq)
        for btype in ("RNA", "DNA"):
            for bsz in (1, 2):
                L = 20 - bsz if btype == "RNA" else 20 + bsz
                js = range(0, 21 - bsz) if btype == "RNA" else range(1, 21)
                for p in range(0, m - L - 2):
                    if seq[p + L + 1] != 2 or seq[p + L + 2] != 2:
                        continue
                    site = seq[p:p + L]
                    best = None
                    for j in js:
                        if btype == "RNA":
                            pairs = [(i, i) for i in range(j)] + \
                                    [(i, i - bsz) for i in range(j + bsz, 20)]
                        else:
                            pairs = [(i, i) for i in range(j)] + \
                                    [(i, i + bsz) for i in range(j, 20)]
                        mm = sum(int(site[s]) != g[i] for i, s in pairs)
                        if mm > max_mm:
                            continue
                        scv, mmc, desc = scanner._score_hit(
                            g, site, btype, bsz, j, (2, 2))
                        key = (round(scv, 4), -mmc, -j)
                        if best is None or key > best[0]:
                            best = (key, j, scv, mmc, desc)
                    if best is None:
                        continue
                    _k, j, scv, mmc, desc = best
                    if minus:
                        # rc index p -> plus 1-based site_start
                        site_start = n - (n - b) - p - L + 1
                        site_end = n - (n - b) - p
                        strand = "-"
                    else:
                        site_start = a + p + 1
                        site_end = a + p + L
                        strand = "+"
                    out.append({
                        "bulge_type": btype, "bulge_size": bsz,
                        "bulge_pos": j + 1,
                        "bulge_base": decode(
                            g[j:j + bsz] if btype == "RNA"
                            else site[j:j + bsz]),
                        "mismatches": mmc, "mismatch_desc": desc,
                        "chrom": chrom, "site_start": site_start,
                        "site_end": site_end, "strand": strand,
                        "pam": decode(seq[p + L:p + L + 3]),
                        "off_protospacer": decode(site),
                        "bcfd": round(float(scv), 4),
                    })
    out.sort(key=lambda d: (-d["bcfd"], d["mismatches"]))
    return out
