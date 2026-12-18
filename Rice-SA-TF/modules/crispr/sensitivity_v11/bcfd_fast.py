# -*- coding: utf-8 -*-
"""Numba-accelerated, semantically identical re-implementation of the
wujiaqin BulgeScanner bCFD audit (``modules/crispr/fusion/bcfd.py``).

The reference numpy scanner takes ~38 s per 20 nt guide on the whole
IRGSP-1.0 genome; the full vfinal3_revision1 candidate pool (7,936 guides)
would need ~83 CPU hours.  This module implements the same four bulge
scenario families (DNA1, RNA1, DNA2, RNA2), the same alignment fractions,
the same CFD mismatch/bulge weights, the same per-(site, scenario) best-j
tie-break ``(round(bcfd,4), -mismatches, -j)``, the same global hit sort
``(-bcfd, total_edits, mismatches)`` with stable emission order
``(chromosome, strand, scenario, site_position)`` and the same
``>0.6 fail / >=0.5 watch / else pass`` verdict.

Every reused result is validated cell-by-cell against the frozen 118-row
result table before this engine is used for any previously uncomputed
candidate.
"""
from __future__ import annotations

import hashlib
import json
import time
from pathlib import Path

import numpy as np

try:
    from numba import njit, prange
except ImportError:  # pragma: no cover - bootstrap local pydeps
    import sys
    _REPO = Path(__file__).resolve().parents[4]
    _PYDEPS = str(_REPO.parent / "local_archive" / "pydeps_v11")
    if _PYDEPS not in sys.path:
        sys.path.insert(0, _PYDEPS)
    from numba import njit, prange

M40 = (1 << 40) - 1
EVEN = 0x555555555555
COMP_CODE = np.array([3, 2, 1, 0, 4], dtype=np.uint8)
DEC = "ACGTN"
BASE_IDX = {"A": 0, "C": 1, "G": 2, "T": 3}

# scenario index -> (bulge_type, bulge_size, L, sbase, family_shift2, valid_mask, jlo, jhi, suffix_offset)
SPECS = (
    ("DNA", 1, 21, 1, 2, (1 << 20) - 1, 1, 20, 0),
    ("RNA", 1, 19, 3, 6, (1 << 19) - 1, 0, 19, 1),
    ("DNA", 2, 22, 0, 0, (1 << 20) - 1, 1, 20, 0),
    ("RNA", 2, 18, 4, 8, (1 << 18) - 1, 0, 18, 2),
)
TOP_FIELDS = ("bcfd_top_chrom", "bcfd_top_strand", "bcfd_top_site",
              "bcfd_top_pam", "bcfd_top_off_protospacer", "bcfd_top_type",
              "bcfd_top_size", "bcfd_top_pos", "bcfd_top_mismatches",
              "bcfd_top_mismatch_desc")


def _encode_ascii(seq: str) -> np.ndarray:
    arr = np.frombuffer(seq.upper().encode("ascii"), dtype=np.uint8)
    out = np.full(arr.shape, 4, dtype=np.uint8)
    for ch, v in BASE_IDX.items():
        out[arr == ord(ch)] = v
    return out


def load_genome(fasta_path: str) -> dict:
    genome, name, buf = {}, None, []
    with open(fasta_path, encoding="ascii", errors="ignore") as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if name is not None:
                    genome[name] = "".join(buf).upper()
                name = line[1:].split()[0]
                buf = []
            else:
                buf.append(line)
    if name is not None:
        genome[name] = "".join(buf).upper()
    return genome


def sha256_file(path: str | Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _site_arrays_for_orientation(arr, valid25, minus, chrom_ord, ori):
    n = len(arr)
    if minus:
        work = COMP_CODE[arr[::-1]]
        v25 = valid25[::-1]
    else:
        work = arr
        v25 = valid25
    n25 = n - 25 + 1
    mask = (v25[:n25] &
            (work[23:23 + n25] == 2) & (work[24:24 + n25] == 2))
    p = np.nonzero(mask)[0].astype(np.int32)
    w = np.zeros(p.shape[0], dtype=np.uint64)
    if p.size:
        pl = p.astype(np.int64)
        for k in range(22):
            w |= work[pl + k].astype(np.uint64) << np.uint64(2 * k)
    co = np.full(p.shape[0], chrom_ord, dtype=np.uint8)
    oa = np.full(p.shape[0], ori, dtype=np.uint8)
    return w, p, co, oa


def build_site_index(fasta_path: str, cache_dir: str | Path | None = None,
                     rebuild: bool = False) -> dict:
    """Enumerate all valid NGG PAM windows (both strands) in scan order."""
    cache_dir = Path(cache_dir) if cache_dir else None
    sha = sha256_file(fasta_path)
    if cache_dir is not None and not rebuild:
        meta_p = cache_dir / "site_index_meta.json"
        if meta_p.is_file():
            meta = json.loads(meta_p.read_text(encoding="utf-8"))
            if meta.get("sha256_fasta") == sha:
                W = np.load(cache_dir / "site_W.npy")
                P = np.load(cache_dir / "site_p.npy")
                CO = np.load(cache_dir / "site_chrom_ord.npy")
                ORI = np.load(cache_dir / "site_ori.npy")
                return {"W": W, "P": P, "chrom_ord": CO, "ori": ORI,
                        "chroms": meta["chroms"],
                        "chrom_lengths": meta["chrom_lengths"],
                        "fasta": str(fasta_path), "sha256_fasta": sha,
                        "n_sites": int(W.shape[0]),
                        "built_at": meta.get("built_at", "")}
    t0 = time.time()
    genome = load_genome(fasta_path)
    chroms = sorted(genome)
    Ws, Ps, COs, ORIs = [], [], [], []
    for ci, cname in enumerate(chroms):
        arr = _encode_ascii(genome[cname])
        is_n = (arr > 3).astype(np.int64)
        cs = np.concatenate((np.zeros(1, dtype=np.int64), np.cumsum(is_n)))
        valid25 = (cs[25:] - cs[:-25]) == 0
        for ori in (0, 1):
            w, p, co, oa = _site_arrays_for_orientation(
                arr, valid25, minus=(ori == 1), chrom_ord=ci, ori=ori)
            Ws.append(w)
            Ps.append(p)
            COs.append(co)
            ORIs.append(oa)
    W = np.concatenate(Ws).astype(np.uint64)
    P = np.concatenate(Ps).astype(np.int32)
    CO = np.concatenate(COs).astype(np.uint8)
    ORI = np.concatenate(ORIs).astype(np.uint8)
    meta = {
        "chroms": chroms,
        "chrom_lengths": {c: len(genome[c]) for c in chroms},
        "fasta": str(fasta_path),
        "sha256_fasta": sha,
        "n_sites": int(W.shape[0]),
        "built_at": time.strftime("%Y-%m-%d %H:%M:%S"),
        "build_seconds": round(time.time() - t0, 2),
    }
    if cache_dir is not None:
        cache_dir.mkdir(parents=True, exist_ok=True)
        np.save(cache_dir / "site_W.npy", W)
        np.save(cache_dir / "site_p.npy", P)
        np.save(cache_dir / "site_chrom_ord.npy", CO)
        np.save(cache_dir / "site_ori.npy", ORI)
        (cache_dir / "site_index_meta.json").write_text(
            json.dumps(meta, ensure_ascii=False, indent=2), encoding="utf-8")
    return {"W": W, "P": P, "chrom_ord": CO, "ori": ORI,
            "chroms": chroms, "chrom_lengths": meta["chrom_lengths"],
            "fasta": str(fasta_path), "sha256_fasta": sha,
            "n_sites": int(W.shape[0]), "built_at": meta["built_at"]}


def _ctz16_table() -> np.ndarray:
    t = np.zeros(1 << 16, dtype=np.int32)
    for v in range(1, 1 << 16):
        t[v] = (v & -v).bit_length() - 1
    return t


# ---------------------------------------------------------------------------
# numba kernels
# ---------------------------------------------------------------------------
@njit(inline="always")
def _popc(x):
    x = x - ((x >> 1) & 0x55555555)
    x = (x & 0x33333333) + ((x >> 2) & 0x33333333)
    x = (x + (x >> 4)) & 0x0F0F0F0F
    x = x + (x >> 8)
    x = (x + (x >> 16)) & 0x3F
    return x


@njit(inline="always")
def _compress_even(x):
    x = x & 0x5555555555
    x = (x | (x >> 1)) & 0x3333333333
    x = (x | (x >> 2)) & 0x0F0F0F0F0F
    x = (x | (x >> 4)) & 0x00FF00FF00FF
    x = (x | (x >> 8)) & 0x0000FFFF0000FFFF
    x = (x | (x >> 16)) & 0x00000000FFFFFFFF
    return x


@njit(inline="always")
def _round4(x):
    y = x * 10000.0
    n = np.floor(y + 0.5)
    return n / 10000.0


@njit(inline="always")
def _score_hit(w, gcode, spec, j, mmw, bulge_w, pamw_gg):
    score = pamw_gg
    for i in range(20):
        paired = True
        off = 0
        if spec == 0:            # DNA bulge 1
            off = (1 + i) if i < j else (2 + i)
        elif spec == 1:          # RNA bulge 1
            if i < j:
                off = 3 + i
            elif i == j:
                paired = False
            else:
                off = 2 + i
        elif spec == 2:          # DNA bulge 2
            off = i if i < j else (2 + i)
        else:                    # RNA bulge 2
            if i < j:
                off = 4 + i
            elif i == j or i == j + 1:
                paired = False
            else:
                off = 2 + i
        if paired:
            gb = gcode[i]
            sb = (w >> (2 * off)) & 3
            if sb != gb:
                score = score * mmw[i, gb, sb]
    if spec == 0:
        k = j if j < 19 else 19
        score = score * bulge_w[k, gcode[k]]
    elif spec == 1:
        score = score * bulge_w[j, gcode[j]]
    elif spec == 2:
        k0 = j if j < 19 else 19
        k1 = j + 1 if j + 1 < 19 else 19
        score = score * bulge_w[k0, gcode[k0]]
        score = score * bulge_w[k1, gcode[k1]]
    else:
        score = score * bulge_w[j, gcode[j]]
        score = score * bulge_w[j + 1, gcode[j + 1]]
    return score


@njit(inline="always")
def _scenario_hit(w, G, m2, t2, pos_t, shift2, valid_mask, jlo, jhi, s):
    """True iff exists j in [jlo, jhi] with mismatches(j) <= 4."""
    if t2 > 4:
        jmin = pos_t + 1 - s
        if jmin < jlo:
            jmin = jlo
    else:
        jmin = jlo
    if jmin > jhi:
        return False
    x = ((w >> shift2) ^ G) & M40
    mp = _compress_even((x | (x >> 1)) & EVEN) & valid_mask
    totalp = _popc(mp)
    if totalp > 4 + 20 - jmin:
        return False
    j = jmin
    mask2_full = (1 << 20) - 1
    while j <= jhi:
        prefp = _popc(mp & ((1 << j) - 1))
        if prefp > 4:
            return False
        pref2 = _popc(m2 & (((1 << (j + s)) - 1) & mask2_full))
        if prefp + (t2 - pref2) <= 4:
            return True
        j += 1
    return False


@njit(inline="always")
def _count_mm(w, gcode, spec, j):
    mm = 0
    for i in range(20):
        paired = True
        off = 0
        if spec == 0:
            off = (1 + i) if i < j else (2 + i)
        elif spec == 1:
            if i < j:
                off = 3 + i
            elif i == j:
                paired = False
            else:
                off = 2 + i
        elif spec == 2:
            off = i if i < j else (2 + i)
        else:
            if i < j:
                off = 4 + i
            elif i == j or i == j + 1:
                paired = False
            else:
                off = 2 + i
        if paired:
            sb = (w >> (2 * off)) & 3
            if sb != gcode[i]:
                mm += 1
    return mm


@njit(inline="always")
def _spec_hits_exact(w, G, gcode, m2, t2, pos_t, spec, shift2, valid_mask,
                     jlo, jhi, s, mmw, bulge_w, pamw_gg):
    """Evaluate every valid j for one flagged (site, spec).

    Uses the same compressed mismatch masks as the existence test so the
    per-j mismatch check costs two popcounts instead of a 20-position loop.
    Returns (found, best_b4, best_mmc, best_j, total_edits).
    """
    if t2 > 4:
        jmin = pos_t + 1 - s
        if jmin < jlo:
            jmin = jlo
    else:
        jmin = jlo
    if jmin > jhi:
        return False, -1.0, 99, -1, 0
    x = ((w >> shift2) ^ G) & M40
    mp = _compress_even((x | (x >> 1)) & EVEN) & valid_mask
    found = False
    best_b4 = -1.0
    best_mmc = 99
    best_j = -1
    j = jmin
    while j <= jhi:
        prefp = _popc(mp & ((1 << j) - 1))
        if prefp > 4:
            break
        pref2 = _popc(m2 & ((1 << (j + s)) - 1))
        mm = prefp + (t2 - pref2)
        if mm <= 4:
            raw = _score_hit(w, gcode, spec, j, mmw, bulge_w, pamw_gg)
            b4 = _round4(raw)
            if (not found or b4 > best_b4 or
                    (b4 == best_b4 and (mm < best_mmc or
                                        (mm == best_mmc and j < best_j)))):
                found = True
                best_b4 = b4
                best_mmc = mm
                best_j = j
        j += 1
    bulge = 1 if (spec == 0 or spec == 1) else 2
    return found, best_b4, best_mmc, best_j, best_mmc + bulge


@njit(inline="always")
def _overlaps_target(CO_i, ORI_i, P_i, chrom_len, spec, target_co,
                     target_start, target_end):
    """Original scan_guide on-target exclusion footprint for one spec."""
    if target_co < 0 or CO_i != target_co:
        return False
    L = 0
    if spec == 0:
        L = 21
    elif spec == 1:
        L = 19
    elif spec == 2:
        L = 22
    else:
        L = 18
    q = P_i + 22
    if ORI_i == 0:
        site_start = q - L + 1
        site_end = q
        lo = site_start
        hi = site_end + 3
    else:
        site_start = chrom_len - q + 1
        site_end = chrom_len - q + L
        lo = site_start - 3
        hi = site_end
    return (lo <= target_end) and (target_start <= hi)


@njit(inline="always")
def _better(b4, te, mmc, co, ori, spec, idx,
            lb4, lte, lmmc, lco, lori, lspec, lidx):
    if b4 > lb4:
        return True
    if b4 < lb4:
        return False
    if te != lte:
        return te < lte
    if mmc != lmmc:
        return mmc < lmmc
    if co != lco:
        return co < lco
    if ori != lori:
        return ori < lori
    if spec != lspec:
        return spec < lspec
    return idx < lidx


@njit(parallel=True)
def _scan_one_kernel(W, CO, ORI, P, chrom_lens, G, gcode, mmw, bulge_w,
                     pamw_gg, ctz16, nt, target_co, target_start, target_end,
                     out):
    N = W.shape[0]
    loc_found = np.zeros(nt, dtype=np.int8)
    loc_hits = np.zeros(nt, dtype=np.int64)
    loc_ngt = np.zeros(nt, dtype=np.int64)
    loc_b4 = np.zeros(nt, dtype=np.float64)
    loc_te = np.zeros(nt, dtype=np.int64)
    loc_mmc = np.zeros(nt, dtype=np.int64)
    loc_j = np.zeros(nt, dtype=np.int64)
    loc_co = np.zeros(nt, dtype=np.int64)
    loc_ori = np.zeros(nt, dtype=np.int64)
    loc_spec = np.zeros(nt, dtype=np.int64)
    loc_idx = np.zeros(nt, dtype=np.int64)
    chunk = (N + nt - 1) // nt
    for tid in prange(nt):
        start = tid * chunk
        end = start + chunk
        if end > N:
            end = N
        hits = 0
        ngt = 0
        found = False
        b4 = 0.0
        te = 0
        mmc0 = 0
        j0 = 0
        co0 = 0
        ori0 = 0
        spec0 = 0
        idx0 = 0
        for idx in range(start, end):
            w = np.int64(W[idx])
            x2 = ((w >> 4) ^ G) & M40
            m2 = _compress_even((x2 | (x2 >> 1)) & EVEN)
            t2 = _popc(m2)
            if t2 > 4:
                t = t2 - 4
                mm = m2
                for _ in range(t - 1):
                    mm = mm & (mm - 1)
                b = mm & -mm
                lo = b & 0xFFFF
                if lo != 0:
                    pos_t = ctz16[lo]
                else:
                    pos_t = 16 + ctz16[(b >> 16) & 0xFFFF]
            else:
                pos_t = -1
            # ---- scenario 0: DNA bulge 1
            if (_scenario_hit(w, G, m2, t2, pos_t, 2, (1 << 20) - 1,
                              1, 20, 0) and
                    not _overlaps_target(CO[idx], ORI[idx], P[idx],
                                         chrom_lens[CO[idx]], 0,
                                         target_co, target_start, target_end)):
                hits += 1
                f, hb4, hmmc, hj, hte = _spec_hits_exact(
                    w, G, gcode, m2, t2, pos_t, 0, 2, (1 << 20) - 1,
                    1, 20, 0, mmw, bulge_w, pamw_gg)
                if f:
                    if hb4 > 0.6:
                        ngt += 1
                    co = CO[idx]
                    ori = ORI[idx]
                    if (not found) or _better(hb4, hte, hmmc, co, ori, 0, idx,
                                              b4, te, mmc0, co0, ori0,
                                              spec0, idx0):
                        found = True
                        b4 = hb4
                        te = hte
                        mmc0 = hmmc
                        j0 = hj
                        co0 = co
                        ori0 = ori
                        spec0 = 0
                        idx0 = idx
            # ---- scenario 1: RNA bulge 1
            if (_scenario_hit(w, G, m2, t2, pos_t, 6, (1 << 19) - 1,
                              0, 19, 1) and
                    not _overlaps_target(CO[idx], ORI[idx], P[idx],
                                         chrom_lens[CO[idx]], 1,
                                         target_co, target_start, target_end)):
                hits += 1
                f, hb4, hmmc, hj, hte = _spec_hits_exact(
                    w, G, gcode, m2, t2, pos_t, 1, 6, (1 << 19) - 1,
                    0, 19, 1, mmw, bulge_w, pamw_gg)
                if f:
                    if hb4 > 0.6:
                        ngt += 1
                    co = CO[idx]
                    ori = ORI[idx]
                    if (not found) or _better(hb4, hte, hmmc, co, ori, 1, idx,
                                              b4, te, mmc0, co0, ori0,
                                              spec0, idx0):
                        found = True
                        b4 = hb4
                        te = hte
                        mmc0 = hmmc
                        j0 = hj
                        co0 = co
                        ori0 = ori
                        spec0 = 1
                        idx0 = idx
            # ---- scenario 2: DNA bulge 2
            if (_scenario_hit(w, G, m2, t2, pos_t, 0, (1 << 20) - 1,
                              1, 20, 0) and
                    not _overlaps_target(CO[idx], ORI[idx], P[idx],
                                         chrom_lens[CO[idx]], 2,
                                         target_co, target_start, target_end)):
                hits += 1
                f, hb4, hmmc, hj, hte = _spec_hits_exact(
                    w, G, gcode, m2, t2, pos_t, 2, 0, (1 << 20) - 1,
                    1, 20, 0, mmw, bulge_w, pamw_gg)
                if f:
                    if hb4 > 0.6:
                        ngt += 1
                    co = CO[idx]
                    ori = ORI[idx]
                    if (not found) or _better(hb4, hte, hmmc, co, ori, 2, idx,
                                              b4, te, mmc0, co0, ori0,
                                              spec0, idx0):
                        found = True
                        b4 = hb4
                        te = hte
                        mmc0 = hmmc
                        j0 = hj
                        co0 = co
                        ori0 = ori
                        spec0 = 2
                        idx0 = idx
            # ---- scenario 3: RNA bulge 2
            if (_scenario_hit(w, G, m2, t2, pos_t, 8, (1 << 18) - 1,
                              0, 18, 2) and
                    not _overlaps_target(CO[idx], ORI[idx], P[idx],
                                         chrom_lens[CO[idx]], 3,
                                         target_co, target_start, target_end)):
                hits += 1
                f, hb4, hmmc, hj, hte = _spec_hits_exact(
                    w, G, gcode, m2, t2, pos_t, 3, 8, (1 << 18) - 1,
                    0, 18, 2, mmw, bulge_w, pamw_gg)
                if f:
                    if hb4 > 0.6:
                        ngt += 1
                    co = CO[idx]
                    ori = ORI[idx]
                    if (not found) or _better(hb4, hte, hmmc, co, ori, 3, idx,
                                              b4, te, mmc0, co0, ori0,
                                              spec0, idx0):
                        found = True
                        b4 = hb4
                        te = hte
                        mmc0 = hmmc
                        j0 = hj
                        co0 = co
                        ori0 = ori
                        spec0 = 3
                        idx0 = idx
        loc_found[tid] = 1 if found else 0
        loc_hits[tid] = hits
        loc_ngt[tid] = ngt
        loc_b4[tid] = b4
        loc_te[tid] = te
        loc_mmc[tid] = mmc0
        loc_j[tid] = j0
        loc_co[tid] = co0
        loc_ori[tid] = ori0
        loc_spec[tid] = spec0
        loc_idx[tid] = idx0
    found = False
    hits = 0
    ngt = 0
    b4 = 0.0
    te = 0
    mmc0 = 0
    j0 = 0
    co0 = 0
    ori0 = 0
    spec0 = 0
    idx0 = 0
    for tid in range(nt):
        hits += loc_hits[tid]
        ngt += loc_ngt[tid]
        if loc_found[tid] == 1:
            hb4 = loc_b4[tid]
            hte = loc_te[tid]
            hmmc = loc_mmc[tid]
            hj = loc_j[tid]
            co = loc_co[tid]
            ori = loc_ori[tid]
            sp = loc_spec[tid]
            ix = loc_idx[tid]
            if (not found) or _better(hb4, hte, hmmc, co, ori, sp, ix,
                                      b4, te, mmc0, co0, ori0, spec0, idx0):
                found = True
                b4 = hb4
                te = hte
                mmc0 = hmmc
                j0 = hj
                co0 = co
                ori0 = ori
                spec0 = sp
                idx0 = ix
    out[0] = hits
    out[1] = ngt
    out[2] = 1 if found else 0
    out[3] = b4
    out[4] = te
    out[5] = mmc0
    out[6] = j0
    out[7] = co0
    out[8] = ori0
    out[9] = spec0
    out[10] = idx0


# ---------------------------------------------------------------------------
# Python driver
# ---------------------------------------------------------------------------
class FastBCFDScanner:
    def __init__(self, site_index: dict, threads: int = 8):
        self.idx = site_index
        self.W = site_index["W"]
        self.CO = site_index["chrom_ord"]
        self.ORI = site_index["ori"]
        self.P = site_index["P"]
        self.chroms = site_index["chroms"]
        self.chrom_lengths = site_index["chrom_lengths"]
        self.threads = int(threads)
        self.ctz16 = _ctz16_table()
        import sys
        crispr_dir = Path(__file__).resolve().parents[1]
        if str(crispr_dir) not in sys.path:
            sys.path.insert(0, str(crispr_dir))
        from off_target import _cfd_tables
        self.mmw, self.pamw = _cfd_tables()
        self.mmw = np.ascontiguousarray(self.mmw, dtype=np.float64)
        self.pamw = np.ascontiguousarray(self.pamw, dtype=np.float64)
        self.bulge_w = np.zeros((20, 4), dtype=np.float64)
        for k in range(20):
            for g in range(4):
                self.bulge_w[k, g] = sum(
                    float(self.mmw[k, g, o]) for o in range(4) if o != g) / 3.0
        self.pamw_gg = float(self.pamw[2, 2])
        self._genome_cache = None
        self.chrom_lens = np.array(
            [self.chrom_lengths[c] for c in self.chroms], dtype=np.int64)
        self.chrom_to_ord = {c: i for i, c in enumerate(self.chroms)}

    def scan(self, protospacer: str, chrom: str, guide_start: int,
             guide_end: int, strand: str) -> dict:
        ps = str(protospacer).strip().upper()
        if len(ps) != 20 or set(ps) - set("ACGT"):
            res = {"bcfd_max": 0.0, "bcfd_n_gt06": 0,
                   "bcfd_verdict": "invalid_guide", "bcfd_total_hits": 0}
            res.update({k: "" for k in TOP_FIELDS})
            return res
        gcode = np.array([BASE_IDX[c] for c in ps], dtype=np.int64)
        G = np.int64(0)
        for i in range(20):
            G |= np.int64(int(gcode[i])) << np.int64(2 * i)
        target_co = self.chrom_to_ord.get(str(chrom), -1)
        if str(strand) == "+":
            t_start = int(guide_start)
            t_end = int(guide_end) + 3
        else:
            t_start = int(guide_start) - 3
            t_end = int(guide_end)
        out = np.zeros(11, dtype=np.float64)
        _scan_one_kernel(self.W, self.CO, self.ORI, self.P, self.chrom_lens,
                         G, gcode, self.mmw, self.bulge_w, self.pamw_gg,
                         self.ctz16, self.threads, target_co, t_start, t_end,
                         out)
        hits = int(out[0])
        ngt = int(out[1])
        found = int(out[2]) == 1
        b4 = float(out[3])
        mmc = int(out[5])
        jbest = int(out[6])
        spec = int(out[9])
        idx = int(out[10])
        res = {"bcfd_max": b4, "bcfd_n_gt06": ngt,
               "bcfd_total_hits": hits}
        if found:
            res.update(self._top_details(idx, spec, jbest, mmc, gcode))
            if b4 > 0.6:
                res["bcfd_verdict"] = "fail_bulge_gate"
            elif b4 >= 0.5:
                res["bcfd_verdict"] = "watch"
            else:
                res["bcfd_verdict"] = "pass"
        else:
            res["bcfd_verdict"] = "pass"
            res.update({k: "" for k in TOP_FIELDS})
        return res

    def _top_details(self, idx: int, spec: int, jbest: int, mmc: int,
                     gcode: np.ndarray) -> dict:
        btype, bsize, L, sbase = SPECS[spec][:4]
        w = int(self.W[idx])
        chrom = self.chroms[int(self.CO[idx])]
        ori = int(self.ORI[idx])
        p = int(self.P[idx])
        q = p + 22
        n = self.chrom_lengths[chrom]
        if ori == 0:
            strand = "+"
            site_start = q - L + 1
            site_end = q
        else:
            strand = "-"
            site_start = n - q + 1
            site_end = n - q + L
        bases = [(w >> (2 * (sbase + k))) & 3 for k in range(L)]
        off_ps = "".join(DEC[x] for x in bases)
        if self._genome_cache is None:
            self._genome_cache = load_genome(self.idx["fasta"])
        genome_seq = self._genome_cache[chrom]
        cmp = {"A": "T", "C": "G", "G": "C", "T": "A"}
        pam_codes = []
        for k in range(3):
            pos = q + k
            if ori == 0:
                ch = genome_seq[pos]
            else:
                ch = cmp[genome_seq[n - 1 - pos]]
            pam_codes.append(BASE_IDX[ch])
        pam = "".join(DEC[x] for x in pam_codes)
        desc = []
        for i in range(20):
            paired = True
            off = 0
            if spec == 0:
                off = (1 + i) if i < jbest else (2 + i)
            elif spec == 1:
                if i < jbest:
                    off = 3 + i
                elif i == jbest:
                    paired = False
                else:
                    off = 2 + i
            elif spec == 2:
                off = i if i < jbest else (2 + i)
            else:
                if i < jbest:
                    off = 4 + i
                elif i == jbest or i == jbest + 1:
                    paired = False
                else:
                    off = 2 + i
            if paired:
                sb = (w >> (2 * off)) & 3
                if sb != gcode[i]:
                    desc.append(f"{i + 1}{DEC[gcode[i]]}>{DEC[sb]}")
        return {
            "bcfd_top_chrom": chrom,
            "bcfd_top_strand": strand,
            "bcfd_top_site": f"{chrom}:{site_start}-{site_end}",
            "bcfd_top_pam": pam,
            "bcfd_top_off_protospacer": off_ps,
            "bcfd_top_type": btype,
            "bcfd_top_size": str(bsize),
            "bcfd_top_pos": str(jbest + 1),
            "bcfd_top_mismatches": str(mmc),
            "bcfd_top_mismatch_desc": ";".join(desc),
        }
