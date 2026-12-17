# -*- coding: utf-8 -*-
"""Phase B: oligo / primer generation and Golden-Gate assembly plan.

Primer construction reproduces the published behavior of the pYL system
(Zeng DC et al. 2018 protocol; primerDesign-V logic, Xie 2017):

- Method 2 (overlapping PCR): per guide two primers
    gR-T#  = target[1:20] + scaffold17   (regular, first base fits the
             promoter start base) else target + scaffold17
    U#-T#  = RC(target)[:19] + prefix17  (regular) else RC(target) + prefix17
- Method 1 (adapter ligation): per guide one annealed adapter
    top    = tail4 + target[1:20] (regular) else tail4 + target
    bottom = AAAC + RC(target)[:19]      (regular) else AAAC + RC(target)
- Golden Gate 2nd PCR: Table 3 pairing of the published Pps/Pgs primers.
- Amplicon / sequencing primers (primerDesign-A equivalent, self-implemented
  with standard primer rules): 120-600 bp flanks, product <= 3 kb, Tm by the
  same GC formula the toolkit reports, GC 40-60%, no long homopolymers,
  simple 3' self-complementarity check.

Tm formula: Tm = 81.5 + 16.6*log10(0.5) + 41*(GC/len) - 600/len
(the formula the CRISPR-GE web tool displays next to its primers).
"""
import math

from constants import (
    METHOD1_ANTI_TAIL, METHOD1_TAIL4, METHOD2_PREFIX17, METHOD2_SCAFFOLD17,
    PRIMER_CAS9_F, PRIMER_CAS9_R, PRIMER_GR_R, PRIMER_PB_L, PRIMER_PB_R,
    PRIMER_PGS, PRIMER_PPS, PRIMER_SP_L1, PRIMER_SP_L2, PRIMER_SP_R,
    PRIMER_U_F, PROMOTER_CYCLE, PROMOTER_START_BASE, golden_gate_pairings,
)
from reference import revcomp


def tm_gc(seq):
    """Tm and GC% of an oligo (CRISPR-GE web formula)."""
    seq = seq.upper()
    gc = sum(1 for c in seq if c in "GC")
    t = 81.5 + 16.6 * math.log10(0.5) + 41.0 * gc / len(seq) - 600.0 / len(seq)
    return round(t, 1), round(100.0 * gc / len(seq), 1)


def start_base_ok(promoter, protospacer):
    return protospacer[0] == PROMOTER_START_BASE.get(promoter, "")


# ------------------------------------------------------- cassette primers
def method2_primers(promoter, protospacer):
    """(gR-T#, U#-T#) for the overlapping-PCR cassette build."""
    rc = revcomp(protospacer)
    if start_base_ok(promoter, protospacer):
        fwd = protospacer[1:] + METHOD2_SCAFFOLD17
        rev = rc[:19] + METHOD2_PREFIX17[promoter]
    else:
        fwd = protospacer + METHOD2_SCAFFOLD17
        rev = rc + METHOD2_PREFIX17[promoter]
    return fwd, rev


def method1_adapter(promoter, protospacer):
    """(top, bottom) adapter oligos for the adapter-ligation cassette build."""
    rc = revcomp(protospacer)
    if start_base_ok(promoter, protospacer):
        top = METHOD1_TAIL4[promoter] + protospacer[1:]
        bottom = METHOD1_ANTI_TAIL + rc[:19]
    else:
        top = METHOD1_TAIL4[promoter] + protospacer
        bottom = METHOD1_ANTI_TAIL + rc
    return top, bottom


def assign_promoters(n_guides):
    """Round-robin promoter assignment for a multi-guide vector."""
    return [PROMOTER_CYCLE[i % len(PROMOTER_CYCLE)] for i in range(n_guides)]


def cassette_plan(guides, method="method2"):
    """Per-guide cassette records for one vector.

    guides: [(guide_no, protospacer)] in array order.
    Returns (records, gg_pairs): records carry primer names in the Zeng 2018
    convention; gg_pairs is the Table-3 pairing for the array size.
    """
    promoters = assign_promoters(len(guides))
    records = []
    for (no, ps), prom in zip(guides, promoters):
        g_fwd, g_rev = method2_primers(prom, ps)
        t_f, t_r = tm_gc(g_fwd), tm_gc(g_rev)
        rec = {
            "guide_no": no, "promoter": prom, "protospacer": ps,
            "primer_fwd_name": f"gRT{no}", "primer_fwd": g_fwd,
            "primer_fwd_tm": t_f[0],
            "primer_rev_name": f"{prom}T{no}", "primer_rev": g_rev,
            "primer_rev_tm": t_r[0],
            "adapter_top": "", "adapter_bottom": "",
            "start_base_rule": "ok" if start_base_ok(prom, ps) else "mismatch",
        }
        if method == "method1":
            top, bottom = method1_adapter(prom, ps)
            rec["adapter_top"] = top
            rec["adapter_bottom"] = bottom
            rec["adapter_top_tm"] = tm_gc(top)[0]
            rec["adapter_bottom_tm"] = tm_gc(bottom)[0]
        records.append(rec)
    gg_pairs = golden_gate_pairings(len(guides))
    return records, gg_pairs


# -------------------------------------------------- amplicon/seq primers
_HOMOPOLY = 5


def _oligo_ok(seq):
    """Standard primer sanity: GC 40-60, no 5-mer homopolymer, no 3' 4-nt
    self-complementarity, Tm in [57, 66]."""
    seq = seq.upper()
    gc = sum(1 for c in seq if c in "GC") / len(seq)
    if not 0.40 <= gc <= 0.60:
        return False
    tm, _ = tm_gc(seq)
    if not 57 <= tm <= 66:
        return False
    run, best = 1, 1
    for i in range(1, len(seq)):
        run = run + 1 if seq[i] == seq[i - 1] else 1
        best = max(best, run)
    if best >= _HOMOPOLY:
        return False
    tail = seq[-4:]
    for i in range(len(seq) - 4):
        window = seq[i:i + 4]
        if window == revcomp(tail):
            return False
    return True


def _in_windows(seq, windows):
    """True when an oligo (or its reverse complement) occurs exactly in any
    excluded genomic window (used to avoid primers shared with a paralog)."""
    if not windows:
        return False
    rc = revcomp(seq)
    return any(seq in w or rc in w for w in windows)


def _scan_primers(seq, lo, hi, direction="F", min_pos=0, max_pos=None):
    """Candidate primer oligos (20-24 nt) with 5' start inside [lo, hi]
    (1-based within seq, direction F expands rightwards, R leftwards)."""
    out = []
    n = len(seq)
    max_pos = n if max_pos is None else max_pos
    for start in range(lo, hi + 1):
        if start < 1:
            continue
        if direction == "F":
            if start + 23 > max_pos:
                continue
            for ln in (20, 22, 24):
                s = seq[start - 1:start - 1 + ln]
                if len(s) < ln:
                    continue
                out.append((start, ln, s, direction))
        else:
            if start - 24 + 1 < 1 or start > max_pos:
                continue
            for ln in (20, 22, 24):
                s = seq[start - ln:start]
                if len(s) < ln:
                    continue
                out.append((start - ln + 1, ln, s, direction))
        if start < min_pos:
            break
    return out


def design_amplicon(seq_region, left_span, right_span, n_pairs=6,
                    exclude_windows=None):
    """Primer pairs flanking the target window.

    seq_region: uppercase genomic fragment; coordinates 1-based within it.
    left_span / right_span: (lo, hi) allowed primer 3'-anchor positions.
    exclude_windows: optional genomic sequences (e.g. close-paralog locus) that
    a primer oligo must not match exactly, so the pair is locus-specific.
    Returns up to n_pairs dicts sorted by score (Tm closeness to 60 + product
    length closeness to 1200).
    """
    fwd_c = []
    for s, ln, ol, d in _scan_primers(seq_region, left_span[0], left_span[1], "F"):
        if _oligo_ok(ol) and not _in_windows(ol, exclude_windows):
            fwd_c.append((s, ln, ol))
    rev_c = []
    for s, ln, ol, d in _scan_primers(seq_region, right_span[0], right_span[1], "R"):
        # _scan_primers 的 R 候选是基因组合成片段（结合窗），实际反向引物寡核苷酸
        # 是其反向互补；质量过滤与输出都必须用真实 oligo（2026-11-25 审计修复）
        oligo = revcomp(ol)
        if _oligo_ok(oligo) and not _in_windows(oligo, exclude_windows):
            rev_c.append((s, ln, oligo))
    cands = []
    for fs, fl, fo in fwd_c:
        tfm, _ = tm_gc(fo)
        f_end = fs + fl - 1
        for rs, rl, ro in rev_c:
            prod = rs + rl - 1 - fs + 1
            if prod < 250 or prod > 3000:
                continue
            rtm, _ = tm_gc(ro)
            score = (abs((tfm + rtm) / 2 - 60) * 2.0
                     + abs(prod - 1200) / 500.0
                     + abs(fl - 21) / 4.0 + abs(rl - 21) / 4.0)
            cands.append((score, {
                "fwd_pos": fs, "fwd_len": fl, "fwd_seq": fo, "fwd_tm": tfm,
                "rev_pos": rs, "rev_len": rl, "rev_seq": ro, "rev_tm": rtm,
                "product_bp": prod,
            }))
    cands.sort(key=lambda x: x[0])
    picked, used = [], []
    for score, rec in cands:
        if any(abs(rec["fwd_pos"] - p) < 15 for p, _ in used):
            continue
        used.append((rec["fwd_pos"], rec["product_bp"]))
        rec["score"] = round(score, 2)
        picked.append(rec)
        if len(picked) >= n_pairs:
            break
    return picked


def design_seq_primer(seq_region, target_start, target_end, strand,
                      lo=100, hi=300, min_left=0, max_right=None,
                      exclude_windows=None, avoid_seqs=None):
    """One internal Sanger primer reading through the target site.

    Prefers a forward primer upstream of the target (reads on the same strand
    as the guide for + guides); falls back to a reverse primer downstream.
    min_left / max_right: optional containment bounds (1-based within
    seq_region) -- the primer binding window must lie fully inside the
    amplicons it will sequence (max fwd 5' start .. min amplicon right edge).
    Returns dict or None.
    """
    n = len(seq_region)
    max_right = n if max_right is None else max_right

    def _fwd_ok(start, ln):
        return (start >= min_left and start + ln - 1 < target_start
                and start + ln - 1 <= max_right)

    def _rev_ok(pos, ln):
        return (pos >= min_left and pos + ln - 1 <= max_right
                and pos > target_end)

    if strand == "+":
        for start in range(max(1, target_start - hi, min_left),
                           max(1, target_start - lo) + 1):
            for ln in (20, 22, 24):
                if not _fwd_ok(start, ln):
                    continue
                ol = seq_region[start - 1:start - 1 + ln]
                if (len(ol) == ln and _oligo_ok(ol)
                        and not _in_windows(ol, exclude_windows)
                        and ol not in (avoid_seqs or set())):
                    return {"role": "seq", "dir": "F", "pos": start,
                            "len": ln, "seq": ol, "tm": tm_gc(ol)[0]}
        for end in range(min(n, target_end + lo), min(n, target_end + hi, max_right) + 1):
            for ln in (20, 22, 24):
                pos = end - ln + 1
                if not _rev_ok(pos, ln):
                    continue
                # R 方向候选是结合窗；真实寡核苷酸为其反向互补（2026-11-25 修复）
                ol = revcomp(seq_region[end - ln:end])
                if (len(ol) == ln and _oligo_ok(ol)
                        and not _in_windows(ol, exclude_windows)
                        and ol not in (avoid_seqs or set())):
                    return {"role": "seq", "dir": "R", "pos": pos,
                            "len": ln, "seq": ol, "tm": tm_gc(ol)[0]}
    else:
        # guide on minus strand: a downstream reverse primer reads it 5'->3'
        for end in range(min(n, target_end + lo), min(n, target_end + hi, max_right) + 1):
            for ln in (20, 22, 24):
                pos = end - ln + 1
                if not _rev_ok(pos, ln):
                    continue
                ol = revcomp(seq_region[end - ln:end])
                if (len(ol) == ln and _oligo_ok(ol)
                        and not _in_windows(ol, exclude_windows)
                        and ol not in (avoid_seqs or set())):
                    return {"role": "seq", "dir": "R", "pos": pos,
                            "len": ln, "seq": ol, "tm": tm_gc(ol)[0]}
        for start in range(max(1, target_start - hi, min_left),
                           max(1, target_start - lo) + 1):
            for ln in (20, 22, 24):
                if not _fwd_ok(start, ln):
                    continue
                ol = seq_region[start - 1:start - 1 + ln]
                if (len(ol) == ln and _oligo_ok(ol)
                        and not _in_windows(ol, exclude_windows)
                        and ol not in (avoid_seqs or set())):
                    return {"role": "seq", "dir": "F", "pos": start,
                            "len": ln, "seq": ol, "tm": tm_gc(ol)[0]}
    return None


UNIVERSAL_ORDER = [
    ("universal_1stPCR", "U-F", PRIMER_U_F),
    ("universal_1stPCR", "gR-R", PRIMER_GR_R),
    ("golden_gate", "Pps-R", PRIMER_PPS["B-R"]),
    ("golden_gate", "Pps-2", PRIMER_PPS["2"]),
    ("golden_gate", "Pps-3", PRIMER_PPS["3"]),
    ("golden_gate", "Pps-4", PRIMER_PPS["4"]),
    ("golden_gate", "Pgs-2", PRIMER_PGS["2"]),
    ("golden_gate", "Pgs-3", PRIMER_PGS["3"]),
    ("golden_gate", "Pgs-4", PRIMER_PGS["4"]),
    ("golden_gate", "Pgs-L", PRIMER_PGS["B-L"]),
    ("golden_gate", "PB-L", PRIMER_PB_L),
    ("golden_gate", "PB-R", PRIMER_PB_R),
    ("vector_seq", "SP-L1", PRIMER_SP_L1),
    ("vector_seq", "SP-L2", PRIMER_SP_L2),
    ("vector_seq", "SP-R", PRIMER_SP_R),
    ("genotyping", "Cas9-f", PRIMER_CAS9_F),
    ("genotyping", "Cas9-r", PRIMER_CAS9_R),
]
