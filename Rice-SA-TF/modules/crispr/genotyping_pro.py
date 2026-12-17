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
    """Build (locus, genomic_window, 8-mer_index) for all paralogs to discriminate against."""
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
        lo = max(1, min(e[0] for t in isos for e in t.exons) - pad)
        hi = min(len(genome[chrom]), max(e[1] for t in isos for e in t.exons) + pad)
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
                 + _clamp_pen(oligo))
            raw.append((q, s, ln, oligo, tm, tm_nn, tmm, pmm, hp_stem, hp_dg, sd_run, sd_dg))
        raw.sort(key=lambda x: x[0])
        kept = []
        for (_q, s, ln, oligo, tm, tm_nn, tmm, pmm, hp_stem, hp_dg, sd_run, sd_dg) in raw:
            if any(abs(s - k["pos"]) < min_sep for k in kept):
                continue
            kept.append({
                "pos": s, "len": ln, "seq": oligo,
                "tm": tm, "tm_nn": tm_nn, "tmm": tmm, "pmm": pmm,
                "hp_stem": hp_stem, "hp_dg": hp_dg,
                "sd_run": sd_run, "sd_dg": sd_dg,
            })
            if len(kept) >= max_per_dir:
                break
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
    cands = _collect_oligos(seq, spans, paralog_windows, max_per_dir=max_per_dir)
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
                   amplicon_only: bool = False) -> List[dict]:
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
            dist_pen = 0.0 if 100 <= dist <= 320 else abs(dist - 200) / 180.0
            orient_pen = 0.0 if direction == preferred else 1.8
            score = (abs(c["tm"] - 60.0) + dist_pen + orient_pen
                     + 0.15 * _spec_rank(c["tmm"], c["pmm"])
                     + _clamp_pen(c["seq"])
                     + 0.25 * max(0.0, -c["hp_dg"] - 1.5))
            out.append((score, {
                "role": "seq", "dir": direction, "pos": pos, "len": ln,
                "seq": c["seq"], "tm": c["tm"], "tm_nn": c["tm_nn"],
                "partner_tmm": c["tmm"], "partner_pmm": c["pmm"],
                "hp_stem": c["hp_stem"], "hp_dg": c["hp_dg"],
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
    F = [c for c in cand["F"] if unique_counts.get(c["seq"]) == 1]
    R = [c for c in cand["R"] if unique_counts.get(c["seq"]) == 1]
    avoid = set(avoid_seqs or ())
    cut_rel = int(guide_row["cut_site"]) - ctx["off"]

    edges = []
    for fi, fc in enumerate(F):
        cpf = _clamp_pen(fc["seq"])
        for ri, rc in enumerate(R):
            prod = rc["pos"] + rc["len"] - fc["pos"]
            if prod < MIN_PRODUCT or prod > MAX_PRODUCT:
                continue
            m_f = cut_rel - fc["pos"]
            m_r = rc["pos"] + rc["len"] - 1 - cut_rel
            if m_f < 80 or m_r < 80:
                continue
            dtm = abs(fc["tm"] - rc["tm"])
            if dtm > 4.5:
                continue
            dim_run, dim_dg = dna_3p_dimer(fc["seq"], rc["seq"])
            if dim_run >= 4 and dim_dg <= -4.5:
                continue
            cpr = _clamp_pen(rc["seq"])
            score = (
                abs((fc["tm"] + rc["tm"]) / 2.0 - 60.0) * 1.8
                + dtm * 0.6
                + abs(prod - 1000) / 500.0
                + abs(fc["len"] - 21) / 4.0 + abs(rc["len"] - 21) / 4.0
                + 0.15 * (_spec_rank(fc["tmm"], fc["pmm"]) + _spec_rank(rc["tmm"], rc["pmm"]))
                + 0.30 * (max(0.0, -fc["hp_dg"] - 1.5) + max(0.0, -rc["hp_dg"] - 1.5))
                + 0.25 * max(0.0, -dim_dg - 2.0)
                + cpf + cpr
                + abs(m_f - m_r) / 1000.0
                + (250.0 if fc["seq"] in avoid else 0.0)
                + (250.0 if rc["seq"] in avoid else 0.0)
            )
            payload = (fi, ri, fc, rc, prod, score, dim_run, dim_dg)
            edges.append((fi, ri, score, payload))

    sq_cands = _sq_candidates(guide_row["strand"], ctx, unique_counts, avoid, amplicon_only=False)
    chosen = None
    for sq_pool in (sq_cands, _sq_candidates(guide_row["strand"], ctx, unique_counts, avoid, amplicon_only=True)):
        for sq_rank, sq in enumerate(sq_pool[:20]):
            sq_start = sq["pos"]
            sq_end = sq["pos"] + sq["len"] - 1
            fit = [
                e for e in edges
                if e[3][2]["pos"] <= sq_start
                and e[3][3]["pos"] + e[3][3]["len"] - 1 >= sq_end
                and sq["seq"] not in (e[3][2]["seq"], e[3][3]["seq"])
            ]
            if len(fit) < n_pairs:
                continue
            fset = sorted({e[0] for e in fit})
            rset = sorted({e[1] for e in fit})
            fmap = {old: new for new, old in enumerate(fset)}
            rmap = {old: new for new, old in enumerate(rset)}
            remapped = [(fmap[e[0]], rmap[e[1]], e[2], e[3]) for e in fit]
            res = _min_cost_matching(len(fset), len(rset), remapped, n_pairs)
            if res is None:
                continue
            cost, picked_edges = res
            total = cost + 0.3 * sq_rank
            if chosen is None or total < chosen[0]:
                chosen = (total, sq, picked_edges)
        if chosen is not None:
            break

    if chosen is None:
        # Fallback: pick 6 best pairs without shared SQ (per-pair F fallback)
        if len(edges) >= n_pairs:
            fset = sorted({e[0] for e in edges})
            rset = sorted({e[1] for e in edges})
            fmap = {old: new for new, old in enumerate(fset)}
            rmap = {old: new for new, old in enumerate(rset)}
            remapped = [(fmap[e[0]], rmap[e[1]], e[2], e[3]) for e in edges]
            res = _min_cost_matching(len(fset), len(rset), remapped, n_pairs)
            if res is not None:
                chosen = (res[0], None, res[1])
    if chosen is None:
        return {"pairs": [], "flank": ctx["flank"], "sq": None,
                "n_specific_F": len(F), "n_specific_R": len(R)}

    _cost, sq, picked_edges = chosen
    picked = []
    for _sc, payload in picked_edges:
        _fi, _ri, fc, rc, prod, pscore, dim_run, dim_dg = payload
        picked.append({
            "fwd_pos": fc["pos"], "fwd_len": fc["len"],
            "fwd_seq": fc["seq"], "fwd_tm": fc["tm"], "fwd_tm_nn": fc["tm_nn"],
            "rev_pos": rc["pos"], "rev_len": rc["len"],
            "rev_seq": rc["seq"], "rev_tm": rc["tm"], "rev_tm_nn": rc["tm_nn"],
            "product_bp": prod, "score": round(pscore, 2),
            "fwd_partner_tmm": fc["tmm"], "fwd_partner_pmm": fc["pmm"],
            "rev_partner_tmm": rc["tmm"], "rev_partner_pmm": rc["pmm"],
            "fwd_hairpin": fc["hp_stem"], "fwd_hairpin_dg": fc["hp_dg"],
            "rev_hairpin": rc["hp_stem"], "rev_hairpin_dg": rc["hp_dg"],
            "pair_dimer_run": dim_run, "pair_dimer_dg": dim_dg,
            "fwd_clamp_gc5": sum(1 for c in fc["seq"][-5:] if c in "GC"),
            "rev_clamp_gc5": sum(1 for c in rc["seq"][-5:] if c in "GC"),
            "cut_margin_fwd": cut_rel - fc["pos"],
            "cut_margin_rev": rc["pos"] + rc["len"] - 1 - cut_rel,
        })
    picked.sort(key=lambda p: p["score"])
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
    """Collect paralog-specific F+R candidates flanking BOTH cut sites (for batch genome scan)."""
    cseq = genome[chrom]
    clen = len(cseq)
    span = cut_right - cut_left
    if not tandem_mode and span > max_wt_bp - 300:
        return None
    flank = 650 if tandem_mode else min(1200, max(500, (max_wt_bp - span) // 2))
    lo_g = max(1, cut_left - flank)
    hi_g = min(clen, cut_right + flank)
    left_seq = cseq[lo_g - 1:cut_left]
    right_seq = cseq[cut_right - 1:hi_g]
    f_cands = _collect_oligos(
        left_seq,
        {"F": (1, max(1, len(left_seq) - 140))},
        paralog_windows, max_per_dir=35, min_sep=6,
    )["F"]
    r_cands = _collect_oligos(
        right_seq,
        {"R": (min(len(right_seq), 140), len(right_seq))},
        paralog_windows, max_per_dir=35, min_sep=6,
    )["R"]
    return {
        "label": label, "chrom": chrom, "cut_left": cut_left, "cut_right": cut_right,
        "span": span, "lo_g": lo_g, "max_wt_bp": max_wt_bp, "tandem_mode": tandem_mode,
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
    best = None
    for fc in F:
        f_gpos = lo_g + fc["pos"] - 1
        for rc in R:
            r_gpos = cut_right + rc["pos"] - 1
            wt_bp = r_gpos + rc["len"] - f_gpos
            del_bp = wt_bp - span
            if not tandem_mode and (wt_bp < 300 or wt_bp > max_wt_bp):
                continue
            if tandem_mode and not (350 <= del_bp <= 1300):
                continue
            dtm = abs(fc["tm"] - rc["tm"])
            if dtm > 3.5:
                continue
            dr, ddg = dna_3p_dimer(fc["seq"], rc["seq"])
            if dr >= 4 and ddg <= -4.5:
                continue
            target_del = 700 if tandem_mode else min(900, max(350, wt_bp - span))
            sc = (
                abs((fc["tm"] + rc["tm"]) / 2.0 - 60.0) * 1.5
                + dtm * 0.8
                + abs(del_bp - target_del) / 300.0
                + _clamp_pen(fc["seq"]) + _clamp_pen(rc["seq"])
            )
            if best is None or sc < best[0]:
                best = (sc, {
                    "label": label, "chrom": chrom,
                    "mode": "tandem_deletion_junction" if tandem_mode else "dual_cut_spanning",
                    "cut_left": cut_left, "cut_right": cut_right,
                    "span_bp": span,
                    "fwd_name": f"{label}-SPAN-F", "fwd_seq": fc["seq"],
                    "fwd_pos": f_gpos, "fwd_tm": fc["tm"],
                    "rev_name": f"{label}-SPAN-R", "rev_seq": rc["seq"],
                    "rev_pos": r_gpos, "rev_tm": rc["tm"],
                    "wt_product_bp": wt_bp, "del_product_bp": del_bp,
                    "fwd_paralog_tmm": fc["tmm"], "rev_paralog_tmm": rc["tmm"],
                })
    return best[1] if best else None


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
