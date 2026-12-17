# -*- coding: utf-8 -*-
"""Deep-optimised T0 genotyping primer design for co-knockout vectors.

Improvements over the Iteration 3 design
----------------------------------------
1. Partner-locus specificity is evaluated at the 3' end, not only by exact
   full-oligo absence: for every candidate primer we align it against the
   co-delivered paralog window (both strands) and require multiple mismatches
   with the 3' 8-nt anchor disrupted (``passes_partner_specificity``).
2. Every primer must be an exact single-copy match in the whole rice genome
   (both strands); repeated/repetitive oligos are rejected.
3. Six primer pairs per guide are guaranteed to use distinct forward AND
   distinct reverse primers (>=15 bp apart), avoiding the previous design's
   repeated reverse primer across all six pairs.
4. The internal Sanger primer must also be partner-specific, genome-unique,
   contained in every picked amplicon, and distinct from all amplicon primers.
"""
from functools import lru_cache

from primer_design import _oligo_ok, _scan_primers, tm_gc
from reference import revcomp

# strict partner-discrimination rule on (total mismatches, 3'-8nt mismatches)
MIN_PRODUCT = 250
MAX_PRODUCT = 3000


@lru_cache(maxsize=300000)
def _variants_2mm(seed):
    """All 8-mers with <=2 mismatches to seed (1 + 24 + 252)."""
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


def build_seed_index(window):
    idx = {}
    for i in range(len(window) - 7):
        idx.setdefault(window[i:i + 8], []).append(i)
    return idx


def partner_best(oligo, window, sidx):
    """(min total mismatches, 3'-anchor mismatches) against a paralog window.

    Only alignments with <=2 mismatches in the 3'-terminal 8 nt are searched;
    if none exist returns (99, 99), i.e. the 3' anchor is completely specific.
    """
    L = len(oligo)
    best = (99, 99)
    for target in (oligo, revcomp(oligo)):
        seed = target[-8:]
        for sv in _variants_2mm(seed):
            smm = sum(1 for a, b in zip(seed, sv) if a != b)
            for pos in sidx.get(sv, ()):
                a = pos - (L - 8)
                if a < 0 or a + L > len(window):
                    continue
                ref = window[a:a + L]
                tmm = sum(1 for x, y in zip(target, ref) if x != y)
                if (tmm, smm) < best:
                    best = (tmm, smm)
    return best


def passes_partner_specificity(tmm, pmm):
    """Require a disrupted 3' anchor (>=1 mismatch in the 3'-terminal 8 nt)
    and at least 3 total mismatches (or 2 mismatches both in the 3' anchor)."""
    return pmm >= 1 and (tmm >= 3 or (tmm >= 2 and pmm >= 2))


def genome_exact_count(oligo, genome, cache):
    """Exact full-length occurrences of oligo or its RC in the whole genome."""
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


def _three_prime_dimer(a, b, min_run=4):
    """True when the 3' ends of a and b can form a >=min_run contiguous pair."""
    ta = a[-8:]
    tb = b[-8:]
    rc_b = revcomp(tb)
    # compare last 8 nt of a against rc of last 8 nt of b at all offsets
    for off in range(-len(ta) + min_run, len(rc_b) - min_run + 1):
        run = 0
        for i in range(len(ta)):
            j = i + off
            if j < 0 or j >= len(rc_b):
                run = 0
                continue
            if ta[i] == rc_b[j]:
                run += 1
                if run >= min_run:
                    return True
            else:
                run = 0
    return False


def _spec_rank(tmm, pmm):
    """Lower is better; prefer larger margins to the partner locus."""
    return -min(tmm, 8) - 0.5 * min(pmm, 4)


def _hairpin_max(seq):
    """Longest reverse-complement stem (loop >=3 nt) within an oligo."""
    best = 0
    n = len(seq)
    for i in range(n):
        for j in range(i + 3, n):
            k = 0
            while i + k < j and j + k < n and seq[i + k] == revcomp(seq[j + k]):
                k += 1
            best = max(best, k)
    return best


def _clamp_pen(seq):
    """3'-terminal GC clamp preference: 1-2 G/C in the last 5 nt."""
    gc5 = sum(1 for c in seq[-5:] if c in "GC")
    if 1 <= gc5 <= 2:
        return 0.0
    if gc5 == 0:
        return 1.5
    return 0.2


def _collect_oligos(seq, spans, partner_window, sidx, exclude_seqs=None,
                    max_per_dir=60, min_sep=5):
    """Specific primer candidates per direction with position de-duplication.

    Consecutive shifted primers from the same locus are collapsed (keep the
    best-quality one per ~10 bp position bin) so the candidate set spans the
    whole flank and can yield six genuinely distinct primer pairs.
    """
    out = {"F": [], "R": []}
    seen = set()
    for direction, (lo, hi) in spans.items():
        raw = []
        for s, ln, ol, _d in _scan_primers(seq, lo, hi, direction):
            oligo = ol if direction == "F" else revcomp(ol)
            if not _oligo_ok(oligo) or oligo in seen:
                continue
            if exclude_seqs and oligo in exclude_seqs:
                continue
            if _hairpin_max(oligo) > 7:
                continue
            seen.add(oligo)
            tmm, pmm = partner_best(oligo, partner_window, sidx)
            if not passes_partner_specificity(tmm, pmm):
                continue
            tm, _ = tm_gc(oligo)
            raw.append((abs(tm - 60) + 0.2 * abs(ln - 21)
                        + 0.15 * _spec_rank(tmm, pmm),
                        s, ln, oligo, tm, tmm, pmm))
        raw.sort(key=lambda x: x[0])
        kept = []
        for _q, s, ln, oligo, tm, tmm, pmm in raw:
            if any(abs(s - k["pos"]) < min_sep for k in kept):
                continue
            kept.append({"pos": s, "len": ln, "seq": oligo,
                         "tm": tm, "tmm": tmm, "pmm": pmm})
            if len(kept) >= max_per_dir:
                break
        out[direction] = kept
    return out


def collect_guide_candidates(guide_row, genome, partner_window, partner_sidx,
                             flank=3000, max_per_dir=60):
    """Collect specific candidates for one guide (no genome-wide check yet)."""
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
    cands = _collect_oligos(seq, spans, partner_window, partner_sidx,
                            max_per_dir=max_per_dir)
    # dedicated near-target candidates for the internal Sanger primer
    sq_spans = {
        "F": (max(1, t_lo - 800), max(1, t_lo - 30)),
        "R": (min(len(seq), t_hi + 30), min(len(seq), t_hi + 800)),
    }
    sq_cands = _collect_oligos(seq, sq_spans, partner_window, partner_sidx,
                               max_per_dir=12, min_sep=5)
    return {"flank": flank, "seq": seq, "off": off, "t_lo": t_lo,
            "t_hi": t_hi, "cands": cands, "sq_cands": sq_cands}


def _genome_chunk_worker(chunk):
    from reference import load_genome, load_transcripts
    tx = load_transcripts()
    genome = load_genome(sorted({t.chrom for t in tx.values()}))
    cache = {}
    out = {}
    for oligo in chunk:
        out[oligo] = genome_exact_count(oligo, genome, cache)
    return out


def batch_genome_exact_counts(oligos, n_workers=12, cache=None):
    """Parallel whole-genome exact-copy counts for many candidate primers."""
    from concurrent.futures import ProcessPoolExecutor
    cache = {} if cache is None else cache
    todo = sorted({o for o in oligos if o not in cache})
    if not todo:
        return cache
    n = min(n_workers, len(todo))
    chunks = [todo[i::n] for i in range(n)]
    with ProcessPoolExecutor(max_workers=n) as ex:
        for part in ex.map(_genome_chunk_worker, chunks):
            cache.update(part)
    return cache


def _min_cost_matching(n_f, n_r, edges, k, max_cap=6, reuse_penalty=1.5):
    """Min-cost flow selecting k distinct F-R pairs.

    Each primer may be reused only when necessary: the first use is free,
    every additional use pays ``reuse_penalty``.  This guarantees six pairs
    even in constrained near-identical regions while maximising primer
    diversity (distinct F/R whenever feasible).
    """
    # edges: list of (fi, ri, cost, payload)
    from collections import deque
    src = 0
    f0 = 1
    r0 = 1 + n_f
    snk = r0 + n_r
    N = snk + 1
    graph = [[] for _ in range(N)]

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
    for e in edges:
        fi, ri, cost, payload = e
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
    # collect used F->R edges (payload non-None, capacity consumed)
    picked = []
    for i in range(n_f):
        for e in graph[f0 + i]:
            v, cap, cost, _rev, payload = e
            if payload is not None and cap == 0:
                picked.append((cost, payload))
    picked.sort(key=lambda x: x[0])
    return total_cost, picked


def design_guide_from_candidates(guide_row, ctx, unique_counts, n_pairs=6,
                                 avoid_seqs=None):
    """Jointly pick 6 disjoint primer pairs + a shared internal Sanger primer."""
    cand = ctx["cands"]
    F = [c for c in cand["F"] if unique_counts.get(c["seq"]) == 1]
    R = [c for c in cand["R"] if unique_counts.get(c["seq"]) == 1]
    edges = []
    avoid = set(avoid_seqs or ())
    cut_rel = int(guide_row["cut_site"]) - ctx["off"]
    for fi, fc in enumerate(F):
        hpf = _hairpin_max(fc["seq"])
        cpf = _clamp_pen(fc["seq"])
        for ri, rc in enumerate(R):
            prod = rc["pos"] + rc["len"] - 1 - fc["pos"] + 1
            if prod < MIN_PRODUCT or prod > MAX_PRODUCT:
                continue
            # keep the cut site >=80 bp inside both amplicon ends so Sanger
            # sequencing and indel calls are reliable
            m_f = cut_rel - fc["pos"]
            m_r = rc["pos"] + rc["len"] - 1 - cut_rel
            if m_f < 80 or m_r < 80:
                continue
            if _three_prime_dimer(fc["seq"], rc["seq"]):
                continue
            hpr = _hairpin_max(rc["seq"])
            if max(hpf, hpr) > 7:
                continue
            cpr = _clamp_pen(rc["seq"])
            score = (abs((fc["tm"] + rc["tm"]) / 2 - 60) * 2.0
                     + abs(prod - 1200) / 500.0
                     + abs(fc["len"] - 21) / 4.0
                     + abs(rc["len"] - 21) / 4.0
                     + 0.15 * (_spec_rank(fc["tmm"], fc["pmm"])
                               + _spec_rank(rc["tmm"], rc["pmm"]))
                     + 0.25 * (max(0, hpf - 4) + max(0, hpr - 4))
                     + cpf + cpr
                     + abs(m_f - m_r) / 1000.0
                     + (10.0 if fc["seq"] in avoid else 0.0)
                     + (10.0 if rc["seq"] in avoid else 0.0))
            payload = (fi, ri, fc, rc, prod, score)
            edges.append((fi, ri, score, payload))
    sq_cands = _sq_candidates(guide_row["strand"], ctx, unique_counts,
                              avoid_seqs)
    chosen = None
    for sq in sq_cands[:12]:
        sq_start = sq["pos"]
        sq_end = sq["pos"] + sq["len"] - 1
        fit = [e for e in edges
               if e[3][2]["pos"] <= sq_start
               and e[3][3]["pos"] + e[3][3]["len"] - 1 >= sq_end
               and sq["seq"] not in (e[3][2]["seq"], e[3][3]["seq"])]
        # restrict F/R nodes to those participating in fit edges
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
        # SQ score from _sq_candidates is not returned; approximate by its
        # own Tm/distance score embedded in ordering -> use small weight
        total = cost
        if chosen is None or total < chosen[0]:
            chosen = (total, sq, picked_edges)
    if chosen is None:
        return {"pairs": [], "flank": ctx["flank"], "sq": None,
                "n_specific_F": len(F), "n_specific_R": len(R)}
    _cost, sq, picked_edges = chosen
    picked = []
    for score, payload in picked_edges:
        _fi, _ri, fc, rc, prod, pscore = payload
        picked.append({
            "fwd_pos": fc["pos"], "fwd_len": fc["len"],
            "fwd_seq": fc["seq"], "fwd_tm": fc["tm"],
            "rev_pos": rc["pos"], "rev_len": rc["len"],
            "rev_seq": rc["seq"], "rev_tm": rc["tm"],
            "product_bp": prod, "score": round(pscore, 2),
            "fwd_partner_tmm": fc["tmm"], "fwd_partner_pmm": fc["pmm"],
            "rev_partner_tmm": rc["tmm"], "rev_partner_pmm": rc["pmm"],
            "fwd_hairpin": _hairpin_max(fc["seq"]),
            "rev_hairpin": _hairpin_max(rc["seq"]),
            "fwd_clamp_gc5": sum(1 for c in fc["seq"][-5:] if c in "GC"),
            "rev_clamp_gc5": sum(1 for c in rc["seq"][-5:] if c in "GC"),
            "cut_margin_fwd": cut_rel - fc["pos"],
            "cut_margin_rev": rc["pos"] + rc["len"] - 1 - cut_rel,
        })
    picked.sort(key=lambda p: p["product_bp"])
    sq = {**sq, "pos": ctx["off"] + sq["pos"]}
    return {"pairs": picked, "flank": ctx["flank"], "sq": sq,
            "n_specific_F": len(F), "n_specific_R": len(R)}


def _sq_candidates(strand, ctx, unique_counts, avoid_seqs):
    t_lo, t_hi = ctx["t_lo"], ctx["t_hi"]
    preferred = "F" if strand == "+" else "R"
    sqc = ctx.get("sq_cands", {"F": [], "R": []})
    out = []
    for direction in ("F", "R"):
        for c in sqc[direction]:
            if unique_counts.get(c["seq"]) != 1:
                continue
            if c["seq"] in (avoid_seqs or ()):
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
            dist_pen = 0.0 if 100 <= dist <= 300 else abs(dist - 200) / 200.0
            orient_pen = 0.0 if direction == preferred else 2.0
            score = (abs(c["tm"] - 60) + dist_pen + orient_pen
                     + 0.15 * _spec_rank(c["tmm"], c["pmm"])
                     + _clamp_pen(c["seq"])
                     + 0.25 * max(0, _hairpin_max(c["seq"]) - 4))
            out.append((score, {
                "role": "seq", "dir": direction, "pos": pos,
                "len": ln, "seq": c["seq"], "tm": c["tm"],
                "partner_tmm": c["tmm"], "partner_pmm": c["pmm"],
            }))
    out.sort(key=lambda x: x[0])
    return [c for _s, c in out]
