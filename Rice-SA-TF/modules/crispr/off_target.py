# -*- coding: utf-8 -*-
"""Genome-wide off-target search with a numpy seed index + CFD scoring.

Approach (standard seed-and-extend; the CRISPR-GE toolkit scores off-targets
with the same published CFD weights, Xie 2017 / Doench 2016):
1. enumerate every NGG (forward) / CCN (reverse) PAM site with no N inside
   the 23 nt footprint;
2. index each site by the PAM-proximal 12 nt seed (protospacer positions
   9-20) packed as uint32, site ordinal packed as uint64 -> one sorted array
   for the whole genome;
3. per query guide, enumerate all seed variants with <=2 mismatches
   (1 + 36 + 594 = 631 keys), pull candidate blocks by binary search, then
   verify the full 20 nt alignment (mismatches <= max_mismatches) and score
   with CFD.

Two modes are provided deliberately:

- search(): fast seed-index screen used for every candidate target. It only
  returns sites with <=2 mismatches in the 12 nt PAM-proximal seed, so it can
  miss rare sites carrying 3-4 seed mismatches (their product of CFD weights
  is usually small, but is not guaranteed to be).
- scan_exact(): brute-force scan of EVERY 23-mer position on both strands
  (full-PAM mode, same convention as the CRISPR-GE web tool: the Doench
  2016 PAM weight multiplies the CFD score, so sites whose PAM dinucleotide
  has weight 0 end up with CFD 0 and are dropped). No seed pruning. Slower
  (~10 s per guide) but complete for the mismatch cut-off and therefore
  used for the guides that are actually reported/ordered.
"""
from itertools import combinations, product

import numpy as np

from cfd import cfd_score
from reference import revcomp

SEED_LEN = 12          # PAM-proximal seed (protospacer positions 9..20)
MAX_SEED_MM = 2
# packed layout (uint64): seed(24) << 33 | chr_idx(6) << 27 | minus(1) << 26 | pos(26)
# pos < 2^26 covers all rice chromosomes (Chr1 = 43.3 Mb < 67.1 Mb)
_BITS_POS = 26
_BIT_MINUS = 26
_BITS_CHR = 27
_BITS_SEED = 33
_MASK_POS = (1 << _BITS_POS) - 1
_MASK_LOW = (1 << (_BITS_CHR - 1)) - 1
_MASK_CHR = 0x3F

_BASE_IDX = {"A": 0, "C": 1, "G": 2, "T": 3}


def _seed_code(bases):
    code = 0
    for b in bases:
        code = (code << 2) | int(b)
    return code


def _mismatches(guide, off):
    """(count, '3A>G;17T>C' description) between two 20 nt protospacers."""
    desc = []
    cnt = 0
    for i, (a, b) in enumerate(zip(guide, off)):
        if a != b:
            cnt += 1
            desc.append(f"{i + 1}{a}>{b}")
    return cnt, ";".join(desc)


class OffTargetIndex:
    """Sorted packed (seed<<32 | ordinal) index over all PAM sites."""

    def __init__(self, genome):
        self.genome = genome
        self.chr_names = sorted(genome)
        self._build()

    # ------------------------------------------------------------- build
    @staticmethod
    def _encode(seq):
        arr = np.frombuffer(seq.encode("ascii"), dtype=np.uint8)
        out = np.full(len(arr), 4, dtype=np.uint8)
        for ch, v in _BASE_IDX.items():
            out[arr == ord(ch)] = v
        return out

    @staticmethod
    def _valid_mask(arr):
        """valid[i]: no N inside footprint i..i+22 (length n-22)."""
        is_n = (arr > 3).astype(np.int64)
        csum = np.concatenate(([0], np.cumsum(is_n)))
        return (csum[23:] - csum[:-23]) == 0

    def _build(self):
        packed = []
        self.coded = {}   # kept for scan_exact()
        self.valid = {}   # N-free footprint mask per chromosome (reused by scan_exact)
        for ci, cname in enumerate(self.chr_names):
            seq = self.genome[cname]
            arr = self._encode(seq)
            n = len(arr)
            valid = self._valid_mask(arr)
            self.valid[cname] = valid
            # forward NGG: guide at p..p+19, PAM p+20..p+22 = N G G
            f = np.nonzero(valid & (arr[21:n - 1] == 2) & (arr[22:n] == 2))[0]
            packed.append(self._pack(arr, f, ci, minus=False))
            # reverse CCN: PAM q..q+2 = C C N, guide = RC(seq[q+3:q+23])
            r = np.nonzero(valid & (arr[:n - 22] == 1) & (arr[1:n - 21] == 1))[0]
            packed.append(self._pack(arr, r, ci, minus=True))
            self.coded[cname] = arr
        self.index = np.sort(np.concatenate(packed))

    def _seed_codes(self, arr, pos, minus):
        """PAM-proximal seed (protospacer[8:20]) codes for site positions.

        forward: seed bases sit at pos+8..pos+19
        reverse: seed base j (= comp(seq[pos+14-j])) sits at pos+14..pos+3
        """
        offsets = range(8, 20) if not minus else range(14, 2, -1)
        codes = np.zeros(len(pos), dtype=np.uint64)
        for off in offsets:
            b = arr[pos + off].astype(np.uint64)
            codes = (codes << 2) | ((3 - b) if minus else b)
        return codes

    def _pack(self, arr, pos, ci, minus):
        seeds = self._seed_codes(arr, pos, minus)
        m = np.uint64(1 if minus else 0)
        ordinal = ((np.full(len(pos), ci, dtype=np.uint64) << np.uint64(1)) | m) << np.uint64(_BITS_POS)
        ordinal |= pos.astype(np.uint64)
        return (seeds << np.uint64(_BITS_SEED)) | ordinal

    # ------------------------------------------------------------- query
    def search(self, guide, max_mismatches=4, max_results=50):
        """Off-target sites of one 20 nt guide, sorted by CFD (desc).

        The on-target (0-mismatch) site is returned as well when present in
        the genome; callers filter it out using its coordinates.

        CFD scoring is vectorized (same weight tables / multiplication order
        as cfd.cfd_score, python round for parity) — scalar-identical but
        ~100x faster on repeat-rich guides with tens of thousands of
        candidate sites."""
        if len(guide) != 20 or set(guide) - set("ACGT"):
            raise ValueError("guide must be a 20 nt ACGT sequence")
        seed = tuple(_BASE_IDX[c] for c in guide[8:20])
        variants = np.unique(np.fromiter(
            (c for c in _iter_seed_variants(seed)), dtype=np.uint64))
        cand_blocks = []
        shift = np.uint64(_BITS_SEED)
        one = np.uint64(1)
        for v in variants:
            lo = np.searchsorted(self.index, v << shift, side="left")
            hi = np.searchsorted(self.index, (v + one) << shift, side="left")
            if hi > lo:
                cand_blocks.append(self.index[lo:hi])
        if not cand_blocks:
            return []
        low_mask = np.uint64((1 << _BITS_SEED) - 1)
        ordinals = np.unique(np.concatenate(cand_blocks) & low_mask)
        # decode candidates (vectorized where possible)
        ci_arr = (ordinals >> np.uint64(_BITS_CHR)).astype(np.int64)
        minus_arr = ((ordinals >> np.uint64(_BIT_MINUS)) & one).astype(bool)
        pos_arr = (ordinals & np.uint64(_MASK_POS)).astype(np.int64)
        g = np.array([_BASE_IDX[c] for c in guide], dtype=np.uint8)
        mmw, pamw = _cfd_tables()
        rows_20 = np.arange(20)
        rows_3 = np.arange(3)
        out = []
        for ci in np.unique(ci_arr):
            cname = self.chr_names[ci]
            seq = self.genome[cname]
            arr = self.coded[cname]
            sel = np.nonzero(ci_arr == ci)[0]
            p = pos_arr[sel]
            mi = minus_arr[sel]
            # plus-strand candidates
            ip = sel[~mi]
            if ip.size:
                pp = p[~mi]
                off_mat = arr[pp[:, None] + rows_20]
                pam_mat = arr[pp[:, None] + (20 + rows_3)]
                mm_cnt = (off_mat != g[None, :]).sum(axis=1)
                cfd = self._cfd_vec(g, off_mat, pam_mat[:, 1], pam_mat[:, 2], mmw, pamw)
                for j in range(ip.size):
                    if mm_cnt[j] > max_mismatches:
                        continue
                    cfd_r = round(float(cfd[j]), 4)
                    if cfd_r == 0.0:
                        continue
                    off = _decode(off_mat[j])
                    cnt, desc = _mismatches(guide, off)
                    out.append({
                        "chrom": cname, "guide_start": int(pp[j]) + 1,
                        "guide_end": int(pp[j]) + 20, "strand": "+",
                        "pam": _decode(pam_mat[j]),
                        "off_protospacer": off, "mismatches": cnt,
                        "mismatch_desc": desc, "cfd": cfd_r,
                    })
            # minus-strand candidates
            im = sel[mi]
            if im.size:
                pm = p[mi]
                off_mat = 3 - arr[pm[:, None] + (22 - rows_20)]
                pam_mat = arr[pm[:, None] + rows_3]      # arr[p:p+3] = CCN
                mm_cnt = (off_mat != g[None, :]).sum(axis=1)
                cfd = self._cfd_vec(g, off_mat, 3 - pam_mat[:, 1], 3 - pam_mat[:, 0], mmw, pamw)
                for j in range(im.size):
                    if mm_cnt[j] > max_mismatches:
                        continue
                    cfd_r = round(float(cfd[j]), 4)
                    if cfd_r == 0.0:
                        continue
                    off = _decode(off_mat[j])
                    pam = revcomp(_decode(pam_mat[j]))
                    cnt, desc = _mismatches(guide, off)
                    out.append({
                        "chrom": cname, "guide_start": int(pm[j]) + 4,
                        "guide_end": int(pm[j]) + 23, "strand": "-",
                        "pam": pam, "off_protospacer": off,
                        "mismatches": cnt, "mismatch_desc": desc,
                        "cfd": cfd_r,
                    })
        out.sort(key=lambda d: -d["cfd"])
        return out[:max_results]

    @staticmethod
    def _cfd_vec(g, off_mat, pam2_a, pam2_b, mmw, pamw):
        """Vectorized CFD: identical multiplication order to cfd_score
        (PAM weight first, then per-position weights 5'->3')."""
        cfd = pamw[pam2_a, pam2_b].copy()
        for k in range(20):
            cfd = cfd * mmw[k, g[k], off_mat[:, k]]
        return cfd

    # ------------------------------------------------------- exact scan
    def _scan_exact_impl(self, guide, max_mismatches=4):
        """Full genome-wide scan engine behind scan_exact().

        Vectorized CFD scoring with the exact multiplication order of
        cfd_score() (PAM weight first, then per-position weights 0..19) and
        python-semantics rounding, so the scores are bit-identical to the
        scalar implementation."""
        if len(guide) != 20 or set(guide) - set("ACGT"):
            raise ValueError("guide must be a 20 nt ACGT sequence")
        g = np.array([_BASE_IDX[c] for c in guide], dtype=np.uint8)
        mmw, pamw = _cfd_tables()
        out = []
        rows_20 = np.arange(20)
        for cname in self.chr_names:
            arr = self.coded[cname]
            n = len(arr)
            N = n - 22                       # positions 0..n-23 (footprint 23)
            valid = self.valid[cname]
            for minus in (False, True):
                if not minus:
                    # plus strand: guide = arr[p:p+20], PAM = arr[p+20:p+23]
                    mm = np.zeros(N, dtype=np.int16)
                    for k in range(20):
                        mm += (arr[k:k + N] != g[k])
                    pos = np.nonzero(valid & (mm <= max_mismatches))[0]
                else:
                    # minus strand: PAM = arr[p:p+3], guide[k] = comp(arr[p+22-k])
                    mm = np.zeros(N, dtype=np.int16)
                    for k in range(20):
                        mm += (arr[22 - k:42 - k + N - 20] != (3 - g[k]))
                    pos = np.nonzero(valid & (mm <= max_mismatches))[0]
                if pos.size == 0:
                    continue
                if not minus:
                    off_mat = arr[pos[:, None] + rows_20]
                    p1 = arr[pos + 21]           # PAM dinucleotide codes
                    p2 = arr[pos + 22]
                else:
                    off_mat = 3 - arr[pos[:, None] + (22 - rows_20)]
                    p1 = 3 - arr[pos + 1]        # revcomp PAM: last two bases
                    p2 = 3 - arr[pos]
                cfd = pamw[p1, p2].copy()
                for k in range(20):
                    # mmw 对角（无错配）恒为 1.0，错配取 cfd_score 同款权重，
                    # 乘积顺序与标量实现逐位一致
                    cfd = cfd * mmw[k, g[k], off_mat[:, k]]
                # round 必须用 python 语义（scalar cfd_score 同款）：np.round
                # 的 *1e4 缩放在精确半分界（如 0.04375）上会给出不同结果
                cfd = np.array([round(float(x), 4) for x in cfd], dtype=float)
                nz = np.nonzero(cfd != 0.0)[0]
                for idx in nz:
                    p = int(pos[idx])
                    if not minus:
                        off = _decode(off_mat[idx])
                        pam = _decode(arr[p + 20:p + 23])
                        gs, ge, strand = p + 1, p + 20, "+"
                    else:
                        # off_mat already holds the per-position complement in
                        # 3'->5' genomic order == the minus-strand protospacer
                        off = _decode(off_mat[idx])
                        pam = revcomp(_decode(arr[p:p + 3]))
                        gs, ge, strand = p + 4, p + 23, "-"
                    cnt, desc = _mismatches(guide, off)
                    out.append({
                        "chrom": cname, "guide_start": gs,
                        "guide_end": ge, "strand": strand, "pam": pam,
                        "off_protospacer": off, "mismatches": cnt,
                        "mismatch_desc": desc, "cfd": float(cfd[idx]),
                    })
        out.sort(key=lambda d: -d["cfd"])
        return out

    def scan_exact(self, guide, max_mismatches=4):
        """Complete genome-wide off-target list, full-PAM (no seed pruning).

        Every 23-mer position on both strands is compared with the guide;
        the CFD score includes the Doench 2016 PAM weight, so non-NGG PAMs
        are reported with their reduced scores (weight-0 PAMs give CFD 0 and
        are dropped). This matches the CRISPR-GE web convention and is the
        authoritative mode for guides that are actually ordered.
        """
        return self._scan_exact_impl(guide, max_mismatches)

    def scan_exact_until(self, guide, max_mismatches=4, cap=0.6, exclude=None):
        """Cheap rejection check: does any site score above cap?

        Returns (exceeded, None). Vectorized blocks whose unrounded maximum
        cannot cross cap (<= cap) are skipped without rounding; blocks in
        (cap, cap + 5e-5] fall back to python rounding (round can move a
        value by at most 5e-5), and blocks above cap + 5e-5 reject
        immediately. exceeded=False means every site scores <= cap; callers
        wanting the full site list then run scan_exact().

        exclude: (chrom, guide_start_1based) of the intended on-target —
        the 0-mismatch site at the guide's own locus is exempt from the cap
        check (its CFD is 1.0 by definition), mirroring the on-target filter
        the caller applies to scan_exact() output. Non-NGG PAM sites never
        exceed CFD 0.259, so ignoring them here is safe for caps >= 0.6.
        """
        if len(guide) != 20 or set(guide) - set("ACGT"):
            raise ValueError("guide must be a 20 nt ACGT sequence")
        g = np.array([_BASE_IDX[c] for c in guide], dtype=np.uint8)
        mmw, pamw = _cfd_tables()
        rows_20 = np.arange(20)
        ex_chrom, ex_gs = exclude if exclude else (None, None)
        for cname in self.chr_names:
            arr = self.coded[cname]
            n = len(arr)
            N = n - 22
            valid = self.valid[cname]
            for minus in (False, True):
                if not minus:
                    mm = np.zeros(N, dtype=np.int16)
                    for k in range(20):
                        mm += (arr[k:k + N] != g[k])
                    pos = np.nonzero(valid & (mm <= max_mismatches))[0]
                else:
                    mm = np.zeros(N, dtype=np.int16)
                    for k in range(20):
                        mm += (arr[22 - k:42 - k + N - 20] != (3 - g[k]))
                    pos = np.nonzero(valid & (mm <= max_mismatches))[0]
                if pos.size == 0:
                    continue
                if not minus:
                    off_mat = arr[pos[:, None] + rows_20]
                    p1 = arr[pos + 21]
                    p2 = arr[pos + 22]
                else:
                    off_mat = 3 - arr[pos[:, None] + (22 - rows_20)]
                    p1 = 3 - arr[pos + 1]
                    p2 = 3 - arr[pos]
                cfd = pamw[p1, p2].copy()
                for k in range(20):
                    cfd = cfd * mmw[k, g[k], off_mat[:, k]]
                if ex_chrom == cname:
                    # exempt the on-target: 0-mismatch sites within one
                    # guide length of its own locus (caller's filter)
                    if not minus:
                        near = np.abs((pos + 1) - ex_gs) < 20
                    else:
                        near = np.abs((pos + 4) - ex_gs) < 20
                    cfd[near & (mm[pos] == 0)] = 0.0
                mx = float(cfd.max())
                if mx <= cap:
                    continue                     # rounding keeps <= cap
                if mx > cap + 5e-5:
                    return True, None            # rounding keeps > cap
                cfd = np.array([round(float(x), 4) for x in cfd], dtype=float)
                if cfd.size and cfd.max() > cap:
                    return True, None            # decided by exact rounding
        return False, None


_DECODE = np.array(list("ACGT"), dtype="U1")

_CFD_TABLES = None


def _cfd_tables():
    """Numpy lookup tables for vectorized CFD scoring.

    Built from the same weight tables as cfd.cfd_score; the multiplication
    order in the vectorized path mirrors cfd_score() (PAM weight first, then
    per-position weights in 5'->3' order), so rounded scores are identical.
    Missing mismatch keys carry weight 0.0 (cfd_score returns 0.0 there)."""
    global _CFD_TABLES
    if _CFD_TABLES is None:
        from cfd import _MM, _PAM
        letter = ("A", "C", "G", "U")           # guide base codes, T->U
        comp_code = (3, 2, 1, 0)                # A<->T, C<->G (code space)
        mmw = np.ones((20, 4, 4), dtype=float)   # match entries = 1.0
        for k in range(20):
            for gc_, gl in enumerate(letter):
                for oc_ in range(4):
                    if oc_ == gc_:
                        continue                  # no mismatch -> weight 1
                    key = f"r{gl}:d{'ACGT'[comp_code[oc_]]},{k + 1}"
                    mmw[k, gc_, oc_] = _MM.get(key, 0.0)
        pamw = np.zeros((4, 4), dtype=float)
        for c1 in range(4):
            for c2 in range(4):
                pamw[c1, c2] = _PAM.get("ACGT"[c1] + "ACGT"[c2], 0.0)
        _CFD_TABLES = (mmw, pamw)
    return _CFD_TABLES


def _decode(arr):
    return "".join(_DECODE[arr])


def _iter_seed_variants(seed):
    """Seed code + all <=2-mismatch substitution codes."""
    n = len(seed)
    yield _seed_code(seed)
    for mm in (1, 2):
        for pos in combinations(range(n), mm):
            for alts in product(range(4), repeat=mm):
                if any(alts[i] == seed[pos[i]] for i in range(mm)):
                    continue
                b = list(seed)
                for i, p in enumerate(pos):
                    b[p] = alts[i]
                yield _seed_code(b)
