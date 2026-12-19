# -*- coding: utf-8 -*-
"""Next-generation T0 genotyping & spanning-deletion primer designer.

Extends genotyping optimization to ALL 18 vectors (20 genes, 40 guides) with:
1. True antiparallel DNA hairpin dG and 3'-anchored homo/heterodimer dG via
   SantaLucia (1998) nearest-neighbor thermodynamics (`knockout_bio`), fixing
   the parallel-strand hairpin bug from earlier iterations.
2. 3'-end paralog discrimination against ALL close/near-identical paralogs
   (both co-knockout partners AND same-family paralogs in `homologs_per_TF.tsv`).
3. Whole-genome exact single-copy uniqueness across all 12 rice chromosomes.
4. Min-cost flow selection of 6 distinct primer pairs per guide + jointly
   chosen internal Sanger sequencing primer (100-350 bp from cut, DSDecodeM-ready)
   with >=80 bp cut margin, |dTm| <= 3.5 C, and 3' GC clamp.
5. Spanning dual-guide deletion-detection primers (`span_primers.tsv`) for every
   gene with inter-cut distance <= 2500 bp, plus a 16-kb tandem-deletion junction
   PCR assay for Chr9 tandem pair COK02 (LOC_Os09g25060 / LOC_Os09g25070).
"""
from __future__ import annotations

from collections import deque
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
from typing import Dict, Iterable, List, Optional, Sequence, Set, Tuple

from knockout_bio import dna_3p_dimer, dna_antiparallel_hairpin, dna_nn_tm
from primer_design import _oligo_ok, _scan_primers, tm_gc
from reference import revcomp

MIN_PRODUCT = 250
MAX_PRODUCT = 3000


@lru_cache(maxsize=300000)
def _variants_2mm(seed: str) -> Tuple[str, ...]:
    """All 8-mers with <=2 mismatches to seed (1 + 24 + 252 = 277)."""
    res = {seed}
    one = []
    for i, ch in enumerate(seed):
        for alt in "ACGT":
            if alt != ch:
                v = seed[:i] + alt + seed[i + 1:]
                if v not in res:
                    res.add(v)
                    one.append(v)
    for v in one:
        for i, ch in enumerate(v):
            for alt in "ACGT":
                if alt != ch:
                    w = v[:i] + alt + v[i + 1:]
                    if w not in res:
                        res.add(w)
    return tuple(res)


def build_seed_index(window: str) -> Dict[str, List[int]]:
    idx: Dict[str, List[int]] = {}
    for i in range(len(window) - 7):
        idx.setdefault(window[i:i + 8], []).append(i)
    return idx


def build_multi_paralog_windows(
    gene: str,
    paralog_loci: Sequence[str],
    by_locus: dict,
    genome: Dict[str, str],
    pad: int = 5000,
) -> List[Tuple[str, str, Dict[str, List[int]]]]:
    """Build (locus, genomic_window, 8-mer_index) for all paralogs to discriminate against.

    Skips duplicate MSU7 annotations whose exon span physically overlaps `gene`
    itself (e.g. `LOC_Os12g37415` and `LOC_Os12g37410` share the exact same CDS
    at Chr12:22967916-22968353+), since self-DNA cannot be discriminated against.
    """
    g_isos = by_locus.get(gene, [])
    g_chrom = g_isos[0].chrom if g_isos else ""
    g_lo = min(e[0] for t in g_isos for e in t.exons) if g_isos else 0
    g_hi = max(e[1] for t in g_isos for e in t.exons) if g_isos else 0
    out = []
    seen = set()
    for ploc in paralog_loci:
        if not ploc or ploc == gene or ploc in seen:
            continue
        seen.add(ploc)
        isos = by_locus.get(ploc, [])
        if not isos:
            continue
        chrom = isos[0].chrom
        if chrom not in genome:
            continue
        p_lo = min(e[0] for t in isos for e in t.exons)
        p_hi = max(e[1] for t in isos for e in t.exons)
        if g_isos and chrom == g_chrom and p_lo <= g_hi and p_hi >= g_lo:
            continue
        lo = max(1, p_lo - pad)
        hi = min(len(genome[chrom]), p_hi + pad)
        win = genome[chrom][lo - 1:hi]
        out.append((ploc, win, build_seed_index(win)))
    return out


def paralog_best(oligo: str, windows: Sequence[Tuple[str, str, Dict[str, List[int]]]]) -> Tuple[int, int]:
    """Worst-case (min total mismatches, 3'-8nt mismatches) across all paralog windows."""
    if not windows:
        return (99, 99)
    L = len(oligo)
    best = (99, 99)
    targets = (oligo, revcomp(oligo))
    for _ploc, win, sidx in windows:
        wlen = len(win)
        for target in targets:
            seed = target[-8:]
            for sv in _variants_2mm(seed):
                smm = sum(1 for a, b in zip(seed, sv) if a != b)
                for pos in sidx.get(sv, ()):
                    a = pos - (L - 8)
                    if a < 0 or a + L > wlen:
                        continue
                    ref = win[a:a + L]
                    tmm = sum(1 for x, y in zip(target, ref) if x != y)
                    if (tmm, smm) < best:
                        best = (tmm, smm)
    return best


def passes_paralog_specificity(tmm: int, pmm: int) -> bool:
    """Require disrupted 3'-8nt anchor (>=1 mm) and >=3 total mm (or >=2 both in 3' 8nt)."""
    return pmm >= 1 and (tmm >= 3 or (tmm >= 2 and pmm >= 2))


def genome_exact_count(oligo: str, genome: Dict[str, str], cache: dict) -> int:
    if oligo in cache:
        return cache[oligo]
    rc = revcomp(oligo)
    n = 0
    for chrom in genome.values():
        for q in (oligo, rc):
            p = chrom.find(q)
            while p >= 0:
                n += 1
                if n >= 2:
                    cache[oligo] = n
                    return n
                p = chrom.find(q, p + 1)
    cache[oligo] = n
    return n


import numpy as np


_BASE2BIT = np.full(256, 4, dtype=np.uint8)
for _ch, _v in (("A", 0), ("C", 1), ("G", 2), ("T", 3), ("a", 0), ("c", 1), ("g", 2), ("t", 3)):
    _BASE2BIT[ord(_ch)] = _v


def _encode_kmer(s: str) -> int:
    code = 0
    for ch in s:
        code = (code << 2) | (0 if ch == "A" else 1 if ch == "C" else 2 if ch == "G" else 3)
    return code


def batch_genome_exact_counts(oligos: Iterable[str], n_workers: int = 12,
                              cache: Optional[dict] = None,
                              genome: Optional[Dict[str, str]] = None) -> Dict[str, int]:
    """Exact whole-genome copy-number count (both strands) for arbitrary oligo batches.

    Uses a 13-mer NumPy bit-encoded LUT (64 MB, 4^13 states) to pre-filter all
    12 rice chromosomes in ~4 seconds with 100% mathematical exactness (every
    candidate hit is verified by full substring equality).
    """
    cache = {} if cache is None else cache
    todo = sorted({o.upper() for o in oligos if o.upper() not in cache})
    if not todo:
        return cache
    if genome is None:
        from reference import load_genome, load_transcripts
        tx = load_transcripts()
        genome = load_genome(sorted({t.chrom for t in tx.values()}))

    K = 13
    # Fall back to direct scan if any oligo is shorter than K
    if any(len(o) < K for o in todo):
        for o in todo:
            genome_exact_count(o, genome, cache)
        return cache

    lut = np.zeros(1 << (2 * K), dtype=np.uint8)
    by_code: Dict[int, List[Tuple[str, str]]] = {}
    counts: Dict[str, int] = {o: 0 for o in todo}
    for o in todo:
        rc = revcomp(o)
        queries = (o,) if o == rc else (o, rc)
        for q in queries:
            c = _encode_kmer(q[:K])
            lut[c] = 1
            by_code.setdefault(c, []).append((q, o))

    mask = np.uint32((1 << (2 * K)) - 1)
    for chrom_seq in genome.values():
        n = len(chrom_seq)
        if n < K:
            continue
        arr = _BASE2BIT[np.frombuffer(chrom_seq.encode("ascii"), dtype=np.uint8)]
        # Build rolling 13-mer codes and validity mask (no N/ambiguous bases)
        valid = arr < 4
        codes = np.zeros(n - K + 1, dtype=np.uint32)
        vwin = np.ones(n - K + 1, dtype=np.bool_)
        for j in range(K):
            sl = slice(j, n - K + 1 + j)
            vwin &= valid[sl]
            codes = ((codes << np.uint32(2)) | arr[sl].astype(np.uint32)) & mask
        hit_pos = np.flatnonzero(vwin & (lut[codes] != 0))
        for pos in hit_pos.tolist():
            c = int(codes[pos])
            for q, orig in by_code[c]:
                if chrom_seq[pos:pos + len(q)] == q:
                    counts[orig] += 1

    cache.update(counts)
    return cache


def _clamp_pen(seq: str) -> float:
    """3'-terminal GC clamp preference: 1-2 G/C in last 5 nt, avoid GGGG/CCCC."""
    tail5 = seq[-5:]
    gc5 = sum(1 for c in tail5 if c in "GC")
    if "GGGG" in tail5 or "CCCC" in tail5:
        return 1.2
    if 1 <= gc5 <= 2:
        return 0.0
    if gc5 == 0:
        return 1.5
    if gc5 == 3:
        return 0.15
    return 0.5


def _spec_rank(tmm: int, pmm: int) -> float:
    return -min(tmm, 8) - 0.5 * min(pmm, 4)


def _oligo_thermo_ok(oligo: str) -> Tuple[bool, int, float, int, float]:
    """True antiparallel hairpin & 3' self-dimer QC (SantaLucia 1998)."""
    hp_stem, hp_dg = dna_antiparallel_hairpin(oligo)
    sd_run, sd_dg = dna_3p_dimer(oligo, oligo)
    ok = (hp_stem <= 6 and hp_dg >= -3.8 and not (sd_run >= 4 and sd_dg <= -4.5))
    return ok, hp_stem, hp_dg, sd_run, sd_dg


def _collect_oligos(
    seq: str,
    spans: Dict[str, Tuple[int, int]],
    paralog_windows: Sequence[Tuple[str, str, Dict[str, List[int]]]],
    max_per_dir: int = 55,
    min_sep: int = 5,
    strict_paralog: bool = True,
    prefer_subspan: Optional[Dict[str, Tuple[int, int]]] = None,
    min_in_subspan: int = 0,
) -> Dict[str, List[dict]]:
    out = {"F": [], "R": []}
    seen = set()
    for direction, (lo, hi) in spans.items():
        raw = []
        for s, ln, ol, _d in _scan_primers(seq, lo, hi, direction):
            oligo = ol if direction == "F" else revcomp(ol)
            if not _oligo_ok(oligo) or oligo in seen:
                continue
            ok_th, hp_stem, hp_dg, sd_run, sd_dg = _oligo_thermo_ok(oligo)
            if not ok_th:
                continue
            seen.add(oligo)
            tmm, pmm = paralog_best(oligo, paralog_windows)
            if strict_paralog and not passes_paralog_specificity(tmm, pmm):
                continue
            tm, _ = tm_gc(oligo)
            tm_nn = dna_nn_tm(oligo)
            q = (abs(tm - 60.0) + 0.2 * abs(ln - 21)
                 + 0.15 * _spec_rank(tmm, pmm)
                 + 0.25 * max(0.0, -hp_dg - 1.5)
                 + 0.25 * max(0.0, -sd_dg - 2.0)
                 + (0.8 if sd_dg <= -3.0 else 0.0)
                 + _clamp_pen(oligo))
            raw.append((q, s, ln, oligo, tm, tm_nn, tmm, pmm, hp_stem, hp_dg, sd_run, sd_dg))
        raw.sort(key=lambda x: x[0])
        kept = []
        sub = prefer_subspan.get(direction) if prefer_subspan else None
        if sub is not None and min_in_subspan > 0:
            sub_lo, sub_hi = sub
            sub_cap = min(min_in_subspan, max_per_dir)
            for (_q, s, ln, oligo, tm, tm_nn, tmm, pmm, hp_stem, hp_dg, sd_run, sd_dg) in raw:
                anchor = s if direction == "F" else (s + ln - 1)
                if not (sub_lo <= anchor <= sub_hi):
                    continue
                if any(abs(s - k["pos"]) < min_sep for k in kept):
                    continue
                kept.append({
                    "pos": s, "len": ln, "seq": oligo,
                    "tm": tm, "tm_nn": tm_nn, "tmm": tmm, "pmm": pmm,
                    "hp_stem": hp_stem, "hp_dg": hp_dg,
                    "sd_run": sd_run, "sd_dg": sd_dg,
                })
                if len(kept) >= sub_cap:
                    break
        for (_q, s, ln, oligo, tm, tm_nn, tmm, pmm, hp_stem, hp_dg, sd_run, sd_dg) in raw:
            if len(kept) >= max_per_dir:
                break
            if any(abs(s - k["pos"]) < min_sep for k in kept):
                continue
            kept.append({
                "pos": s, "len": ln, "seq": oligo,
                "tm": tm, "tm_nn": tm_nn, "tmm": tmm, "pmm": pmm,
                "hp_stem": hp_stem, "hp_dg": hp_dg,
                "sd_run": sd_run, "sd_dg": sd_dg,
            })
        out[direction] = kept
    return out


def collect_guide_candidates(
    guide_row: dict,
    genome: Dict[str, str],
    paralog_windows: Sequence[Tuple[str, str, Dict[str, List[int]]]],
    flank: int = 2500,
    max_per_dir: int = 55,
) -> dict:
    chrom = guide_row["chrom"]
    gs, ge = int(guide_row["guide_start"]), int(guide_row["guide_end"])
    start = max(0, gs - 1 - flank)
    end = min(len(genome[chrom]), ge + flank)
    seq = genome[chrom][start:end]
    off = start
    t_lo, t_hi = gs - off, ge - off
    spans = {
        "F": (max(1, t_lo - flank), max(1, t_lo - 120)),
        "R": (min(len(seq), t_hi + 120), min(len(seq), t_hi + flank)),
    }
    near_spans = {
        "F": (max(1, t_lo - 650), max(1, t_lo - 120)),
        "R": (min(len(seq), t_hi + 120), min(len(seq), t_hi + 650)),
    }
    cands = _collect_oligos(
        seq, spans, paralog_windows, max_per_dir=max_per_dir,
        prefer_subspan=near_spans, min_in_subspan=min(25, max_per_dir // 2),
    )
    # Fallback wider flank (3200 bp) if sparse due to high-GC / repeat / paralog flank
    if len(cands["F"]) < 12 or len(cands["R"]) < 12:
        flank2 = 3200
        start = max(0, gs - 1 - flank2)
        end = min(len(genome[chrom]), ge + flank2)
        seq = genome[chrom][start:end]
        off = start
        t_lo, t_hi = gs - off, ge - off
        spans = {
            "F": (max(1, t_lo - flank2), max(1, t_lo - 100)),
            "R": (min(len(seq), t_hi + 100), min(len(seq), t_hi + flank2)),
        }
        cands = _collect_oligos(seq, spans, paralog_windows, max_per_dir=max(80, max_per_dir), min_sep=3)
        flank = flank2

    # Collect Sanger-readable internal SQ candidates within [70, 650] bp of target
    sq_spans = {
        "F": (max(1, t_lo - 650), max(1, t_lo - 70)),
        "R": (min(len(seq), t_hi + 70), min(len(seq), t_hi + 650)),
    }
    sq_cands = _collect_oligos(seq, sq_spans, paralog_windows, max_per_dir=30, min_sep=3)
    if len(sq_cands["F"]) + len(sq_cands["R"]) < 4:
        sq_cands = _collect_oligos(seq, sq_spans, paralog_windows, max_per_dir=30, min_sep=1)
    # Amplicon-internal Sanger fallback (used ONLY if zero paralog-specific SQ exists
    # within 70..650 bp; valid because F & R PCR primers already isolate the single locus)
    sq_amp_spans = {
        "F": (max(1, t_lo - 500), max(1, t_lo - 90)),
        "R": (min(len(seq), t_hi + 90), min(len(seq), t_hi + 500)),
    }
    sq_cands_amp = (
        _collect_oligos(seq, sq_amp_spans, paralog_windows, max_per_dir=12, min_sep=5, strict_paralog=False)
        if len(sq_cands["F"]) + len(sq_cands["R"]) < 2
        else {"F": [], "R": []}
    )
    return {
        "flank": flank, "seq": seq, "off": off,
        "t_lo": t_lo, "t_hi": t_hi,
        "cands": cands, "sq_cands": sq_cands, "sq_cands_amp": sq_cands_amp,
    }


def _min_cost_matching(n_f: int, n_r: int, edges: list, k: int,
                       max_cap: int = 6, reuse_penalty: float = 2.0):
    src = 0
    f0 = 1
    r0 = 1 + n_f
    snk = r0 + n_r
    N = snk + 1
    graph: List[list] = [[] for _ in range(N)]

    def add(u, v, cap, cost, payload=None):
        graph[u].append([v, cap, cost, len(graph[v]), payload])
        graph[v].append([u, 0, -cost, len(graph[u]) - 1, None])

    for i in range(n_f):
        add(src, f0 + i, 1, 0.0)
        if max_cap > 1:
            add(src, f0 + i, max_cap - 1, reuse_penalty)
    for j in range(n_r):
        add(r0 + j, snk, 1, 0.0)
        if max_cap > 1:
            add(r0 + j, snk, max_cap - 1, reuse_penalty)
    for fi, ri, cost, payload in edges:
        add(f0 + fi, r0 + ri, 1, cost, payload)

    total_cost = 0.0
    flow = 0
    while flow < k:
        dist = [float("inf")] * N
        inq = [False] * N
        prevv = [-1] * N
        preve = [-1] * N
        dist[src] = 0.0
        dq = deque([src])
        inq[src] = True
        while dq:
            u = dq.popleft()
            inq[u] = False
            for ei, e in enumerate(graph[u]):
                v, cap, cost, _rev, _pl = e
                if cap > 0 and dist[v] > dist[u] + cost + 1e-12:
                    dist[v] = dist[u] + cost
                    prevv[v] = u
                    preve[v] = ei
                    if not inq[v]:
                        inq[v] = True
                        dq.append(v)
        if dist[snk] == float("inf"):
            return None
        v = snk
        while v != src:
            u = prevv[v]
            ei = preve[v]
            e = graph[u][ei]
            e[1] -= 1
            graph[v][e[3]][1] += 1
            v = u
        total_cost += dist[snk]
        flow += 1

    picked = []
    for i in range(n_f):
        for e in graph[f0 + i]:
            _v, cap, cost, _rev, payload = e
            if payload is not None and cap == 0:
                picked.append((cost, payload))
    picked.sort(key=lambda x: x[0])
    return total_cost, picked


def _sq_candidates(strand: str, ctx: dict, unique_counts: dict,
                   avoid_seqs: Optional[Set[str]],
                   amplicon_only: bool = False,
                   partner_primers: Optional[Sequence[str]] = None) -> List[dict]:
    t_lo, t_hi = ctx["t_lo"], ctx["t_hi"]
    preferred = "F" if strand == "+" else "R"
    sqc = ctx.get("sq_cands_amp" if amplicon_only else "sq_cands", {"F": [], "R": []})
    out = []
    for direction in ("F", "R"):
        for c in sqc[direction]:
            if not amplicon_only and unique_counts.get(c["seq"]) != 1:
                continue
            if avoid_seqs and c["seq"] in avoid_seqs:
                continue
            ok_th, hp_stem, hp_dg, sd_run, sd_dg = _oligo_thermo_ok(c["seq"])
            if not ok_th:
                continue
            partner_dim_pen = 0.0
            if partner_primers:
                worst_p_dg = 0.0
                bad_partner = False
                for pseq in partner_primers:
                    prun, pdg = dna_3p_dimer(c["seq"], pseq)
                    if (prun >= 4 and pdg <= -4.0) or (prun >= 6 and pdg <= -3.0):
                        bad_partner = True
                        break
                    if pdg < worst_p_dg:
                        worst_p_dg = pdg
                if bad_partner:
                    continue
                partner_dim_pen = (
                    0.30 * max(0.0, -worst_p_dg - 2.0)
                    + (1.5 if worst_p_dg <= -3.0 else 0.0)
                )
            pos, ln = c["pos"], c["len"]
            if direction == "F":
                if pos + ln - 1 >= t_lo:
                    continue
                dist = t_lo - (pos + ln - 1)
            else:
                if pos <= t_hi:
                    continue
                dist = pos - t_hi
            if dist < 65 or dist > 680:
                continue
            if 100 <= dist <= 320:
                dist_pen = 0.0
            elif dist < 100:
                dist_pen = (100 - dist) / 40.0 + 0.5
            else:
                dist_pen = (dist - 320) / 180.0
            orient_pen = 0.0 if direction == preferred else 1.8
            score = (abs(c["tm"] - 60.0) + dist_pen + orient_pen
                     + 0.15 * _spec_rank(c["tmm"], c["pmm"])
                     + _clamp_pen(c["seq"])
                     + 0.25 * max(0.0, -hp_dg - 1.5)
                     + 0.25 * max(0.0, -sd_dg - 2.0)
                     + (0.8 if sd_dg <= -3.0 else 0.0)
                     + partner_dim_pen)
            out.append((score, {
                "role": "seq", "dir": direction, "pos": pos, "len": ln,
                "seq": c["seq"], "tm": c["tm"], "tm_nn": c.get("tm_nn", dna_nn_tm(c["seq"])),
                "partner_tmm": c["tmm"], "partner_pmm": c["pmm"],
                "hp_stem": hp_stem, "hp_dg": hp_dg,
                "sd_run": sd_run, "sd_dg": sd_dg,
                "dist_to_target": dist,
                "sq_mode": "amplicon_internal_SQ" if amplicon_only else "shared_SQ",
            }))
    out.sort(key=lambda x: x[0])
    return [c for _s, c in out]


def design_guide_from_candidates(
    guide_row: dict,
    ctx: dict,
    unique_counts: dict,
    n_pairs: int = 6,
    avoid_seqs: Optional[Set[str]] = None,
) -> dict:
    """Jointly pick 6 distinct primer pairs + a shared internal Sanger primer."""
    cand = ctx["cands"]
    seen_f: Set[str] = set()
    F = []
    for c in cand["F"]:
        if unique_counts.get(c["seq"]) == 1 and c["seq"] not in seen_f:
            seen_f.add(c["seq"])
            F.append(c)
    seen_r: Set[str] = set()
    R = []
    for c in cand["R"]:
        if unique_counts.get(c["seq"]) == 1 and c["seq"] not in seen_r:
            seen_r.add(c["seq"])
            R.append(c)
    avoid = set(avoid_seqs or ())
    cut_rel = int(guide_row["cut_site"]) - ctx["off"]

    # Precompute self-dimer, hairpin, NN Tm, and GC clamp per unique candidate oligo
    f_meta = []
    for fc in F:
        ok_th, hp_stem, hp_dg, sd_run, sd_dg = _oligo_thermo_ok(fc["seq"])
        f_meta.append((
            ok_th, hp_stem, hp_dg, sd_run, sd_dg,
            fc.get("tm_nn", dna_nn_tm(fc["seq"])),
            _clamp_pen(fc["seq"]),
        ))
    r_meta = []
    for rc in R:
        ok_th, hp_stem, hp_dg, sd_run, sd_dg = _oligo_thermo_ok(rc["seq"])
        r_meta.append((
            ok_th, hp_stem, hp_dg, sd_run, sd_dg,
            rc.get("tm_nn", dna_nn_tm(rc["seq"])),
            _clamp_pen(rc["seq"]),
        ))

    def _build_edges(max_dtm: float, max_dtm_nn: Optional[float],
                     rej_dim_run: int, rej_dim_dg: float,
                     enforce_self_dimer: bool,
                     relax_tier: int) -> list:
        built = []
        for fi, fc in enumerate(F):
            f_ok, _f_hs, f_hp_dg, f_sd_run, f_sd_dg, f_tm_nn, cpf = f_meta[fi]
            if enforce_self_dimer and (not f_ok or (f_sd_run >= 4 and f_sd_dg <= -4.5)):
                continue
            for ri, rc in enumerate(R):
                r_ok, _r_hs, r_hp_dg, r_sd_run, r_sd_dg, r_tm_nn, cpr = r_meta[ri]
                if enforce_self_dimer and (not r_ok or (r_sd_run >= 4 and r_sd_dg <= -4.5)):
                    continue
                prod = rc["pos"] + rc["len"] - fc["pos"]
                if prod < MIN_PRODUCT or prod > MAX_PRODUCT:
                    continue
                m_f = cut_rel - fc["pos"]
                m_r = rc["pos"] + rc["len"] - 1 - cut_rel
                if m_f < 80 or m_r < 80:
                    continue
                dtm = abs(fc["tm"] - rc["tm"])
                if dtm > max_dtm:
                    continue
                dtm_nn = abs(f_tm_nn - r_tm_nn)
                if max_dtm_nn is not None and dtm_nn > max_dtm_nn:
                    continue
                dim_run, dim_dg = dna_3p_dimer(fc["seq"], rc["seq"])
                if (dim_run >= rej_dim_run and dim_dg <= rej_dim_dg) or (
                    relax_tier == 0 and dim_run >= 6 and dim_dg <= -3.0
                ):
                    continue
                # Ideal amplicon length window: 550-850 bp when feasible
                if 550 <= prod <= 850:
                    len_pen = abs(prod - 700) / 1500.0
                elif prod < 550:
                    len_pen = (550 - prod) / 300.0 + 0.10
                else:
                    len_pen = (prod - 850) / 400.0 + 0.10
                # Penalize any edge that only entered via a relaxed tier so strict pairs win Pair-1
                tier_pen = 0.0
                if relax_tier > 0:
                    violates_strict = (
                        dtm > 3.5 or dtm_nn > 4.0
                        or (dim_run >= 4 and dim_dg <= -4.0)
                        or (dim_run >= 6 and dim_dg <= -3.0)
                        or (not f_ok) or (not r_ok)
                        or (f_sd_run >= 4 and f_sd_dg <= -4.5)
                        or (r_sd_run >= 4 and r_sd_dg <= -4.5)
                    )
                    if violates_strict:
                        tier_pen = 15.0 if relax_tier == 1 else 40.0
                score = (
                    abs((fc["tm"] + rc["tm"]) / 2.0 - 60.0) * 1.5
                    + dtm * 0.8
                    + dtm_nn * 0.45
                    + len_pen
                    + abs(fc["len"] - 21) / 4.0 + abs(rc["len"] - 21) / 4.0
                    + 0.20 * ((10.0 + _spec_rank(fc["tmm"], fc["pmm"]))
                              + (10.0 + _spec_rank(rc["tmm"], rc["pmm"])))
                    + 0.30 * (max(0.0, -f_hp_dg - 1.5) + max(0.0, -r_hp_dg - 1.5))
                    + 0.35 * max(0.0, -dim_dg - 1.5)
                    + (2.5 if dim_dg <= -3.0 else 0.0)
                    + (1.5 if (dim_run >= 4 and dim_dg <= -2.5) else 0.0)
                    + 0.25 * (max(0.0, -f_sd_dg - 1.5) + max(0.0, -r_sd_dg - 1.5))
                    + (1.0 if f_sd_dg <= -3.0 else 0.0)
                    + (1.0 if r_sd_dg <= -3.0 else 0.0)
                    + cpf + cpr
                    + abs(m_f - m_r) / 1000.0
                    + tier_pen
                    + (250.0 if fc["seq"] in avoid else 0.0)
                    + (250.0 if rc["seq"] in avoid else 0.0)
                )
                payload = (fi, ri, fc, rc, prod, score, dim_run, dim_dg,
                           f_tm_nn, r_tm_nn, f_sd_dg, r_sd_dg)
                built.append((fi, ri, score, payload))
        return built

    def _match_with_sq(edge_list: list, sq_pools: Sequence[List[dict]]):
        if len(edge_list) < n_pairs:
            return None
        best_choice = None
        for sq_pool in sq_pools:
            for sq_rank, sq in enumerate(sq_pool[:25]):
                sq_start = sq["pos"]
                sq_end = sq["pos"] + sq["len"] - 1
                fit = [
                    e for e in edge_list
                    if e[3][2]["pos"] <= sq_start
                    and e[3][3]["pos"] + e[3][3]["len"] - 1 >= sq_end
                    and sq["seq"] not in (e[3][2]["seq"], e[3][3]["seq"])
                ]
                if len(fit) < n_pairs:
                    continue
                # Avoid strong 3' dimer between SQ and candidate F/R primers
                fit_f_ids = {e[0] for e in fit}
                fit_r_ids = {e[1] for e in fit}
                sq_f_dim = {fi: dna_3p_dimer(sq["seq"], F[fi]["seq"]) for fi in fit_f_ids}
                sq_r_dim = {ri: dna_3p_dimer(sq["seq"], R[ri]["seq"]) for ri in fit_r_ids}
                bad_f = {fi for fi, (dr, ddg) in sq_f_dim.items() if (dr >= 4 and ddg <= -4.0) or (dr >= 6 and ddg <= -3.0)}
                bad_r = {ri for ri, (dr, ddg) in sq_r_dim.items() if (dr >= 4 and ddg <= -4.0) or (dr >= 6 and ddg <= -3.0)}
                fit_clean = [e for e in fit if e[0] not in bad_f and e[1] not in bad_r]
                res = None
                if len(fit_clean) >= n_pairs:
                    fset = sorted({e[0] for e in fit_clean})
                    rset = sorted({e[1] for e in fit_clean})
                    fmap = {old: new for new, old in enumerate(fset)}
                    rmap = {old: new for new, old in enumerate(rset)}
                    remapped = [(fmap[e[0]], rmap[e[1]], e[2], e[3]) for e in fit_clean]
                    res = _min_cost_matching(len(fset), len(rset), remapped, n_pairs)
                if res is None:
                    fset = sorted(fit_f_ids)
                    rset = sorted(fit_r_ids)
                    fmap = {old: new for new, old in enumerate(fset)}
                    rmap = {old: new for new, old in enumerate(rset)}
                    remapped = [
                        (
                            fmap[e[0]], rmap[e[1]],
                            e[2] + (30.0 if (e[0] in bad_f or e[1] in bad_r) else 0.0),
                            e[3],
                        )
                        for e in fit
                    ]
                    res = _min_cost_matching(len(fset), len(rset), remapped, n_pairs)
                if res is None:
                    continue
                cost, picked_edges = res
                # Evaluate SQ dimer specifically against selected Pair-1 F/R
                p1_fi, p1_ri = picked_edges[0][1][0], picked_edges[0][1][1]
                df_run, df_dg = sq_f_dim[p1_fi]
                dr_run, dr_dg = sq_r_dim[p1_ri]
                worst_sq_p1_dg = min(df_dg, dr_dg)
                sq_p1_strong = (
                    (df_run >= 4 and df_dg <= -4.0) or (df_run >= 6 and df_dg <= -3.0)
                    or (dr_run >= 4 and dr_dg <= -4.0) or (dr_run >= 6 and dr_dg <= -3.0)
                )
                sq_dim_pen = (
                    (40.0 if sq_p1_strong else 0.0)
                    + (2.0 if worst_sq_p1_dg <= -3.0 else 0.0)
                    + 0.30 * max(0.0, -worst_sq_p1_dg - 2.0)
                )
                total = cost + 0.3 * sq_rank + sq_dim_pen
                sq_annotated = {**sq, "pair1_dimer_dg": round(worst_sq_p1_dg, 2)}
                if best_choice is None or total < best_choice[0]:
                    best_choice = (total, sq_annotated, picked_edges)
            if best_choice is not None:
                break
        return best_choice

    sq_cands = _sq_candidates(guide_row["strand"], ctx, unique_counts, avoid, amplicon_only=False)
    sq_cands_amp = _sq_candidates(guide_row["strand"], ctx, unique_counts, avoid, amplicon_only=True)
    sq_pools = (sq_cands, sq_cands_amp)

    # Tier 0 (strict): |dTm| <= 3.5, |dTm_nn| <= 4.0, no strong hetero/self-dimer
    edges_t0 = _build_edges(3.5, 4.0, 4, -4.0, True, relax_tier=0)
    chosen = _match_with_sq(edges_t0, sq_pools)

    # Tier 1 (graceful relaxation ONLY if < n_pairs strict pairs with SQ exist)
    edges_t1 = None
    if chosen is None:
        edges_t1 = _build_edges(4.5, 5.5, 4, -4.5, True, relax_tier=1)
        chosen = _match_with_sq(edges_t1, sq_pools)

    # Fallback without shared SQ (still preferring strict Tier 0 -> Tier 1 -> Tier 2)
    if chosen is None:
        tier_candidates = [edges_t0, edges_t1 if edges_t1 is not None else _build_edges(4.5, 5.5, 4, -4.5, True, relax_tier=1)]
        tier_candidates.append(_build_edges(5.5, None, 5, -6.0, False, relax_tier=2))
        for elist in tier_candidates:
            if len(elist) < n_pairs:
                continue
            fset = sorted({e[0] for e in elist})
            rset = sorted({e[1] for e in elist})
            fmap = {old: new for new, old in enumerate(fset)}
            rmap = {old: new for new, old in enumerate(rset)}
            remapped = [(fmap[e[0]], rmap[e[1]], e[2], e[3]) for e in elist]
            res = _min_cost_matching(len(fset), len(rset), remapped, n_pairs)
            if res is not None:
                chosen = (res[0], None, res[1])
                break

    if chosen is None:
        return {"pairs": [], "flank": ctx["flank"], "sq": None,
                "n_specific_F": len(F), "n_specific_R": len(R)}

    _cost, sq, picked_edges = chosen
    seen_pair_keys: Set[Tuple[str, str]] = set()
    picked_raw = []
    for _sc, payload in picked_edges:
        (_fi, _ri, fc, rc, prod, pscore, dim_run, dim_dg,
         f_tm_nn, r_tm_nn, f_sd_dg, r_sd_dg) = payload
        pkey = (fc["seq"], rc["seq"])
        if pkey in seen_pair_keys:
            continue
        seen_pair_keys.add(pkey)
        picked_raw.append((pscore, {
            "fwd_pos": fc["pos"], "fwd_len": fc["len"],
            "fwd_seq": fc["seq"], "fwd_tm": fc["tm"], "fwd_tm_nn": f_tm_nn,
            "rev_pos": rc["pos"], "rev_len": rc["len"],
            "rev_seq": rc["seq"], "rev_tm": rc["tm"], "rev_tm_nn": r_tm_nn,
            "product_bp": prod, "score": round(pscore, 2),
            "fwd_partner_tmm": fc["tmm"], "fwd_partner_pmm": fc["pmm"],
            "rev_partner_tmm": rc["tmm"], "rev_partner_pmm": rc["pmm"],
            "fwd_hairpin": fc["hp_stem"], "fwd_hairpin_dg": fc["hp_dg"],
            "rev_hairpin": rc["hp_stem"], "rev_hairpin_dg": rc["hp_dg"],
            "pair_dimer_run": dim_run, "pair_dimer_dg": dim_dg,
            "fwd_self_dimer_dg": f_sd_dg, "rev_self_dimer_dg": r_sd_dg,
            "fwd_clamp_gc5": sum(1 for c in fc["seq"][-5:] if c in "GC"),
            "rev_clamp_gc5": sum(1 for c in rc["seq"][-5:] if c in "GC"),
            "cut_margin_fwd": cut_rel - fc["pos"],
            "cut_margin_rev": rc["pos"] + rc["len"] - 1 - cut_rel,
        }))
    # Sort strictly by composite score so Pair-1 (index 0) always has the best composite score
    picked_raw.sort(key=lambda x: (x[0], abs(x[1]["product_bp"] - 700), -x[1]["pair_dimer_dg"]))
    picked = [rec for _sc, rec in picked_raw]
    assert len(picked) == len({(p["fwd_seq"], p["rev_seq"]) for p in picked}), (
        "Duplicate (fwd_seq, rev_seq) detected in selected genotyping pairs"
    )
    if sq is not None:
        sq = {**sq, "pos": ctx["off"] + sq["pos"]}
    return {
        "pairs": picked, "flank": ctx["flank"], "sq": sq,
        "n_specific_F": len(F), "n_specific_R": len(R),
    }


def collect_spanning_candidates(
    label: str,
    chrom: str,
    cut_left: int,
    cut_right: int,
    genome: Dict[str, str],
    paralog_windows: Sequence[Tuple[str, str, Dict[str, List[int]]]],
    max_wt_bp: int = 3000,
    tandem_mode: bool = False,
) -> Optional[dict]:
    """Collect paralog-specific F+R candidates flanking BOTH cut sites (for batch genome scan).

    Searches asymmetrically up to `max_flank = min(2200, max(650, max_wt_bp - span - 150))`
    on both sides so genes with asymmetric paralog divergence (e.g. COK01 LOC_Os11g02520)
    still yield <=3000 bp spanning deletion assays.
    """
    cseq = genome[chrom]
    clen = len(cseq)
    span = cut_right - cut_left
    if not tandem_mode and span > max_wt_bp - 300:
        return None
    max_flank = 650 if tandem_mode else min(2200, max(650, max_wt_bp - span - 150))
    lo_g = max(1, cut_left - max_flank)
    hi_g = min(clen, cut_right + max_flank)
    left_seq = cseq[lo_g - 1:cut_left]
    right_seq = cseq[cut_right - 1:hi_g]
    f_span = {"F": (1, max(1, len(left_seq) - 80))}
    r_span = {"R": (min(len(right_seq), 81), len(right_seq))}
    f_near = {"F": (max(1, len(left_seq) - 900), max(1, len(left_seq) - 80))} if (not tandem_mode and max_flank > 900) else None
    r_near = {"R": (min(len(right_seq), 81), min(len(right_seq), 901))} if (not tandem_mode and max_flank > 900) else None
    near_quota = 20 if (not tandem_mode and max_flank > 900) else 0
    f_cands = _collect_oligos(
        left_seq, f_span, paralog_windows, max_per_dir=60, min_sep=6,
        prefer_subspan=f_near, min_in_subspan=near_quota,
    )["F"]
    if len(f_cands) < 10:
        f_cands = _collect_oligos(
            left_seq, f_span, paralog_windows, max_per_dir=60, min_sep=4,
            prefer_subspan=f_near, min_in_subspan=near_quota,
        )["F"]
    r_cands = _collect_oligos(
        right_seq, r_span, paralog_windows, max_per_dir=60, min_sep=6,
        prefer_subspan=r_near, min_in_subspan=near_quota,
    )["R"]
    if len(r_cands) < 10:
        r_cands = _collect_oligos(
            right_seq, r_span, paralog_windows, max_per_dir=60, min_sep=4,
            prefer_subspan=r_near, min_in_subspan=near_quota,
        )["R"]

    widened_tandem = False
    if tandem_mode and not f_cands:
        lo_w = max(1, cut_left - 1500)
        left_w = cseq[lo_w - 1:cut_left]
        f_w = _collect_oligos(
            left_w, {"F": (1, max(1, len(left_w) - 80))}, paralog_windows,
            max_per_dir=60, min_sep=4,
        )["F"]
        if f_w:
            lo_g = lo_w
            f_cands = f_w
            widened_tandem = True
    if tandem_mode and not r_cands:
        hi_w = min(clen, cut_right + 1500)
        right_w = cseq[cut_right - 1:hi_w]
        r_w = _collect_oligos(
            right_w, {"R": (min(len(right_w), 81), len(right_w))}, paralog_windows,
            max_per_dir=60, min_sep=4,
        )["R"]
        if r_w:
            r_cands = r_w
            widened_tandem = True

    return {
        "label": label, "chrom": chrom, "cut_left": cut_left, "cut_right": cut_right,
        "span": span, "lo_g": lo_g, "max_wt_bp": max_wt_bp, "tandem_mode": tandem_mode,
        "widened_tandem": widened_tandem,
        "f_cands": f_cands, "r_cands": r_cands,
    }


def select_spanning_from_candidates(sctx: Optional[dict], unique_counts: dict) -> Optional[dict]:
    """Pick optimal genome-unique, paralog-specific spanning deletion F+R pair."""
    if not sctx:
        return None
    label = sctx["label"]
    chrom = sctx["chrom"]
    cut_left, cut_right, span = sctx["cut_left"], sctx["cut_right"], sctx["span"]
    lo_g = sctx["lo_g"]
    max_wt_bp, tandem_mode = sctx["max_wt_bp"], sctx["tandem_mode"]
    F = [c for c in sctx["f_cands"] if unique_counts.get(c["seq"]) == 1]
    R = [c for c in sctx["r_cands"] if unique_counts.get(c["seq"]) == 1]
    if not F or not R:
        return None

    # Precompute self-dimer, hairpin, NN Tm, and GC clamp (full-length dna_3p_dimer)
    f_info = []
    for fc in F:
        ok_th, _hs, hp_dg, sd_run, sd_dg = _oligo_thermo_ok(fc["seq"])
        f_info.append((
            ok_th, hp_dg, sd_run, sd_dg,
            fc.get("tm_nn", dna_nn_tm(fc["seq"])),
            _clamp_pen(fc["seq"]),
        ))
    r_info = []
    for rc in R:
        ok_th, _hs, hp_dg, sd_run, sd_dg = _oligo_thermo_ok(rc["seq"])
        r_info.append((
            ok_th, hp_dg, sd_run, sd_dg,
            rc.get("tm_nn", dna_nn_tm(rc["seq"])),
            _clamp_pen(rc["seq"]),
        ))

    def _search(max_dtm: float, max_dtm_nn: float,
                rej_dim_run: int, rej_dim_dg: float,
                enforce_self_dimer: bool) -> Optional[dict]:
        best = None
        for fi, fc in enumerate(F):
            f_ok, f_hp_dg, f_sd_run, f_sd_dg, f_tm_nn, cpf = f_info[fi]
            if enforce_self_dimer and (not f_ok or (f_sd_run >= 4 and f_sd_dg <= -4.5)):
                continue
            f_gpos = lo_g + fc["pos"] - 1
            cut_margin_fwd = cut_left - f_gpos
            if cut_margin_fwd < 80:
                continue
            for ri, rc in enumerate(R):
                r_ok, r_hp_dg, r_sd_run, r_sd_dg, r_tm_nn, cpr = r_info[ri]
                if enforce_self_dimer and (not r_ok or (r_sd_run >= 4 and r_sd_dg <= -4.5)):
                    continue
                r_gpos = cut_right + rc["pos"] - 1
                cut_margin_rev = (r_gpos + rc["len"] - 1) - cut_right
                if cut_margin_rev < 80:
                    continue
                wt_bp = r_gpos + rc["len"] - f_gpos
                del_bp = wt_bp - span
                if not tandem_mode and (wt_bp < 300 or wt_bp > max_wt_bp):
                    continue
                if tandem_mode:
                    max_del = 1800 if sctx.get("widened_tandem") else 1300
                    if not (350 <= del_bp <= max_del):
                        continue
                dtm = abs(fc["tm"] - rc["tm"])
                if dtm > max_dtm:
                    continue
                dtm_nn = abs(f_tm_nn - r_tm_nn)
                if dtm_nn > max_dtm_nn:
                    continue
                dr, ddg = dna_3p_dimer(fc["seq"], rc["seq"])
                if (dr >= rej_dim_run and ddg <= rej_dim_dg) or (
                    enforce_self_dimer and rej_dim_dg >= -4.0 and dr >= 6 and ddg <= -3.0
                ):
                    continue
                target_del = 700 if tandem_mode else min(900, max(350, wt_bp - span))
                sc = (
                    abs((fc["tm"] + rc["tm"]) / 2.0 - 60.0) * 1.5
                    + dtm * 0.8
                    + dtm_nn * 0.45
                    + abs(del_bp - target_del) / 300.0
                    + 0.15 * ((10.0 + _spec_rank(fc["tmm"], fc["pmm"]))
                              + (10.0 + _spec_rank(rc["tmm"], rc["pmm"])))
                    + 0.25 * (max(0.0, -f_hp_dg - 1.5) + max(0.0, -r_hp_dg - 1.5))
                    + 0.35 * max(0.0, -ddg - 1.5)
                    + (2.0 if ddg <= -3.0 else 0.0)
                    + 0.25 * (max(0.0, -f_sd_dg - 1.5) + max(0.0, -r_sd_dg - 1.5))
                    + (1.0 if f_sd_dg <= -3.0 else 0.0)
                    + (1.0 if r_sd_dg <= -3.0 else 0.0)
                    + cpf + cpr
                    + (0.5 if cut_margin_fwd < 120 else 0.0)
                    + (0.5 if cut_margin_rev < 120 else 0.0)
                )
                if best is None or sc < best[0]:
                    best = (sc, {
                        "label": label, "chrom": chrom,
                        "mode": "tandem_deletion_junction" if tandem_mode else "dual_cut_spanning",
                        "cut_left": cut_left, "cut_right": cut_right,
                        "span_bp": span,
                        "fwd_name": f"{label}-SPAN-F", "fwd_seq": fc["seq"],
                        "fwd_pos": f_gpos, "fwd_tm": fc["tm"], "fwd_tm_nn": f_tm_nn,
                        "rev_name": f"{label}-SPAN-R", "rev_seq": rc["seq"],
                        "rev_pos": r_gpos, "rev_tm": rc["tm"], "rev_tm_nn": r_tm_nn,
                        "wt_product_bp": wt_bp, "del_product_bp": del_bp,
                        "cut_margin_fwd": cut_margin_fwd,
                        "cut_margin_rev": cut_margin_rev,
                        "fwd_paralog_tmm": fc["tmm"], "fwd_paralog_pmm": fc["pmm"],
                        "rev_paralog_tmm": rc["tmm"], "rev_paralog_pmm": rc["pmm"],
                        "pair_dimer_dg": ddg,
                    })
        return best[1] if best else None

    # Strict pass first; relax dimer/Tm only if zero strict pairs exist
    res = _search(3.5, 4.0, 4, -4.0, True)
    if res is None:
        res = _search(4.0, 4.0, 4, -4.5, True)
    if res is None:
        res = _search(4.5, 5.5, 4, -4.5, False)
    return res


def design_spanning_deletion_primer(
    label: str,
    chrom: str,
    cut_left: int,
    cut_right: int,
    genome: Dict[str, str],
    paralog_windows: Sequence[Tuple[str, str, Dict[str, List[int]]]],
    unique_counts: dict,
    max_wt_bp: int = 3000,
    tandem_mode: bool = False,
) -> Optional[dict]:
    """Convenience wrapper: collect candidates, scan uniqueness if needed, select best pair."""
    sctx = collect_spanning_candidates(
        label, chrom, cut_left, cut_right, genome, paralog_windows, max_wt_bp, tandem_mode
    )
    if not sctx:
        return None
    new_oligos = [c["seq"] for c in sctx["f_cands"] + sctx["r_cands"] if c["seq"] not in unique_counts]
    if new_oligos:
        batch_genome_exact_counts(new_oligos, cache=unique_counts, genome=genome)
    return select_spanning_from_candidates(sctx, unique_counts)
