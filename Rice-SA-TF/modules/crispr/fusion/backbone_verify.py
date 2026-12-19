# -*- coding: utf-8 -*-
"""Backbone-map verification for the pYLCRISPR/Cas9 Golden Gate system.

Reads a user-provided SnapGene binary ``.dna`` plasmid map (or FASTA) of the
pYLCRISPR/Cas9Pubi-H backbone and performs a read-only audit against the public
reference backbone (GenBank KR029109.1, Addgene #66187):

* pure-Python SnapGene ``.dna`` parser (sequence, features, primers, notes);
* circular rotation-aware sequence comparison against the reference FASTA,
  producing an edit list (substitutions / insertions / deletions / ambiguous
  bases) and identity metrics;
* BsaI Golden Gate interface audit (BsaI site count and orientation, 689 bp
  ccdB/LacZ stuffer, B-L/B-R sticky ends CGAG / CGGT, flanking context);
* binding-site audit for the pYL sequencing / colony-PCR / Cas9 primers;
* CDS translation checks from the ``.dna`` annotations and ambiguous-base flags;
* compatibility check of the Phase B 2-cassette build plan (B-R/2 + 2/B-L
  overhangs, OsU6a-OsU6c promoters, formal guide identity) against the
  observed backbone interface.

The audit never modifies formal guide / Phase B tables.  Outputs are written
only to the user-specified local results directory (never committed to main).
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import struct
import sys
import xml.etree.ElementTree as ET
from collections import Counter, defaultdict
from pathlib import Path

_HERE = Path(__file__).resolve().parent
_CRISPR_DIR = _HERE.parent
if str(_CRISPR_DIR) not in sys.path:
    sys.path.insert(0, str(_CRISPR_DIR))

from constants import (  # noqa: E402
    PRIMER_CAS9_F, PRIMER_CAS9_R, PRIMER_GR_R, PRIMER_PGS, PRIMER_PPS,
    PRIMER_PB_L, PRIMER_PB_R, PRIMER_SP_L1, PRIMER_SP_L2, PRIMER_SP_R,
    PRIMER_U_F, PROMOTER_CYCLE, golden_gate_pairings,
)

SNAPGENE_BINARY_TYPE = 0x09
EXPECTED_STUFFER_LEN = 689
EXPECTED_BL_BOTTOM_5PRIME = "CGAG"
EXPECTED_BR_TOP_5PRIME = "CGGT"
INTERFACE_FLANK_WINDOW_BP = 200

DEFAULT_PRIMERS = {
    "U-F": PRIMER_U_F,
    "gR-R": PRIMER_GR_R,
    "PB-L": PRIMER_PB_L,
    "PB-R": PRIMER_PB_R,
    "SP-L1": PRIMER_SP_L1,
    "SP-L2": PRIMER_SP_L2,
    "SP-R": PRIMER_SP_R,
    "Cas9-f": PRIMER_CAS9_F,
    "Cas9-r": PRIMER_CAS9_R,
}

_CODON_TABLE = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*",
    "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W",
    "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K",
    "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}


# --------------------------------------------------------------- basic utils
def revcomp(seq):
    return str(seq).upper().translate(str.maketrans("ACGTN", "TGCAN"))[::-1]


def translate_std(seq):
    seq = str(seq).upper()
    aa = []
    for i in range(0, len(seq) - len(seq) % 3, 3):
        aa.append(_CODON_TABLE.get(seq[i:i + 3], "X"))
    return "".join(aa)


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def circular_find(seq, motif):
    """Return 1-based start positions of ``motif`` on a circular sequence."""
    seq = seq.upper()
    motif = motif.upper()
    if not motif or len(motif) > len(seq):
        return []
    doubled = seq + seq[:len(motif) - 1]
    out = []
    start = 0
    while True:
        p = doubled.find(motif, start)
        if p < 0 or p >= len(seq):
            break
        out.append(p + 1)
        start = p + 1
    return out


def circular_slice(seq, start0, length):
    seq = seq.upper()
    n = len(seq)
    if n == 0 or length <= 0:
        return ""
    start0 %= n
    if start0 + length <= n:
        return seq[start0:start0 + length]
    reps = (start0 + length) // n + 1
    return (seq * reps)[start0:start0 + length]


# ------------------------------------------------------------- file readers
def _simplify_text(text):
    import re
    text = re.sub(r"<[^>]+>", "", text or "")
    return " ".join(text.split())


def parse_snapgene_dna(path):
    """Parse a SnapGene binary ``.dna`` file (no third-party dependency)."""
    path = Path(path)
    raw = path.read_bytes()
    if len(raw) < 10 or raw[0] != SNAPGENE_BINARY_TYPE:
        raise ValueError(f"not a SnapGene binary .dna file: {path}")
    hdr_len = struct.unpack(">I", raw[1:5])[0]
    header = raw[5:5 + hdr_len]
    if not header.startswith(b"SnapGene"):
        raise ValueError(f"unexpected SnapGene header in {path}")
    off = 5 + hdr_len
    packets = []
    while off + 5 <= len(raw):
        ptype = raw[off]
        plen = struct.unpack(">I", raw[off + 1:off + 5])[0]
        if off + 5 + plen > len(raw):
            raise ValueError(f"truncated SnapGene packet type {ptype} in {path}")
        packets.append((ptype, raw[off + 5:off + 5 + plen]))
        off += 5 + plen

    seq = ""
    features = []
    primers = []
    notes = {}
    for ptype, payload in packets:
        if ptype == 0 and not seq:
            # first byte is the SnapGene DNA packet flag byte
            seq = payload[1:].decode("ascii", errors="replace").upper()
        elif ptype == 10:
            features = _parse_features_xml(payload)
        elif ptype == 5:
            primers = _parse_primers_xml(payload)
        elif ptype == 6:
            notes = _parse_notes_xml(payload)
    if not seq:
        raise ValueError(f"no DNA sequence packet found in {path}")
    return {
        "format": "snapgene_dna",
        "path": str(path),
        "file_size_bytes": len(raw),
        "sha256": sha256_file(path),
        "sequence": seq,
        "length_bp": len(seq),
        "gc_pct": round(100.0 * (seq.count("G") + seq.count("C")) / len(seq), 3),
        "features": features,
        "primers": primers,
        "notes": notes,
        "packet_types": [p[0] for p in packets],
    }


def _parse_features_xml(payload):
    root = ET.fromstring(payload)
    feats = []
    for el in root.iter():
        if el.tag.split("}")[-1] != "Feature":
            continue
        name = el.attrib.get("name", "")
        ftype = el.attrib.get("type", "")
        direction = el.attrib.get("directionality", "")
        strand = "-" if direction == "2" else ("+" if direction == "1" else ".")
        note = ""
        for q in el:
            if q.tag.split("}")[-1] == "Q" and q.attrib.get("name") == "note":
                vals = [v.attrib.get("text", "") for v in q
                        if v.tag.split("}")[-1] == "V"]
                note = _simplify_text(" ".join(vals))
            elif q.tag.split("}")[-1] == "V" and not note:
                note = _simplify_text(q.attrib.get("text", ""))
        segments = []
        for sub in el.iter():
            if sub.tag.split("}")[-1] != "Segment":
                continue
            rng = sub.attrib.get("range", "")
            try:
                a, b = [int(x) for x in rng.replace("..", "-").split("-")[:2]]
            except ValueError:
                continue
            segments.append((min(a, b), max(a, b)))
        if not segments:
            continue
        feats.append({
            "name": name,
            "type": ftype,
            "strand": strand,
            "start": min(a for a, _b in segments),
            "end": max(b for _a, b in segments),
            "length_bp": sum(b - a + 1 for a, b in segments),
            "segments": segments,
            "note": note[:300],
        })
    feats.sort(key=lambda r: (r["start"], r["end"], r["name"]))
    return feats


def _parse_primers_xml(payload):
    root = ET.fromstring(payload)
    primers = []
    for el in root.iter():
        if el.tag.split("}")[-1] != "Primer":
            continue
        name = el.attrib.get("name", "")
        seq = el.attrib.get("sequence", "").upper()
        sites = []
        seen = set()
        for sub in el.iter():
            if sub.tag.split("}")[-1] != "BindingSite":
                continue
            loc = sub.attrib.get("location", "")
            strand = sub.attrib.get("boundStrand", "")
            key = (loc, strand)
            if key in seen:
                continue
            seen.add(key)
            sites.append({"location": loc, "bound_strand": strand})
        primers.append({"name": name, "sequence": seq, "binding_sites": sites})
    return primers


def _parse_notes_xml(payload):
    root = ET.fromstring(payload)
    notes = {}
    for child in root:
        tag = child.tag.split("}")[-1]
        keys = {k.lower(): v for k, v in child.attrib.items()}
        notes[tag] = {"value": (child.text or "").strip(), **keys}
    return notes


def parse_fasta_file(path):
    path = Path(path)
    seq_parts = []
    name = ""
    with open(path, encoding="utf-8", errors="ignore") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if seq_parts:
                    break
                name = line[1:].strip()
            else:
                seq_parts.append(line)
    seq = "".join(seq_parts).upper()
    if not seq:
        raise ValueError(f"empty FASTA file: {path}")
    return {
        "format": "fasta",
        "path": str(path),
        "file_size_bytes": path.stat().st_size,
        "sha256": sha256_file(path),
        "sequence": seq,
        "length_bp": len(seq),
        "gc_pct": round(100.0 * (seq.count("G") + seq.count("C")) / len(seq), 3),
        "features": [],
        "primers": [],
        "notes": {"RecordName": {"value": name}},
        "packet_types": [],
    }


def load_sequence_file(path):
    path = Path(path)
    suffix = path.suffix.lower()
    if suffix in (".fa", ".fasta", ".fna", ".fas"):
        return parse_fasta_file(path)
    return parse_snapgene_dna(path)


# ----------------------------------------------------- sequence comparison
def find_rotation_offset(ref, obs, k=31, probe_len=600, seeds=20):
    """Find the circular offset of ``obs`` that aligns its origin to ``ref``.

    Returns (offset0, score, max_score).  ``offset0`` is the 0-based start of
    the rotated observed sequence; 0 means no rotation.
    """
    ref = ref.upper()
    obs = obs.upper()
    if not ref or not obs:
        return 0, 0, 0
    probe = min(len(ref), probe_len)
    if probe < k:
        return 0, 0, 0
    doubled = obs + obs
    cands = set()
    step = max(1, probe // max(1, seeds))
    for rpos in range(0, probe - k + 1, step):
        seed = ref[rpos:rpos + k]
        start = 0
        while True:
            p = doubled.find(seed, start)
            if p < 0 or p >= len(obs):
                break
            cands.add((p - rpos) % len(obs))
            start = p + 1
    best_key = (-1, -1)
    best_s = 0
    best_lcp = 0
    best_matches = 0
    for s in cands:
        rot = obs[s:] + obs[:s]
        L = min(probe, len(rot))
        lcp = 0
        for a, b in zip(ref[:L], rot[:L]):
            if a != b:
                break
            lcp += 1
        matches = sum(1 for a, b in zip(ref[:L], rot[:L]) if a == b)
        key = (lcp, matches)
        if key > best_key:
            best_key = key
            best_s = s
            best_lcp = lcp
            best_matches = matches
    if best_lcp < k and best_matches < 0.8 * probe:
        return 0, 0, probe
    return best_s, best_lcp, probe


def _unique_kmer_positions(seq, k):
    d = {}
    for i in range(len(seq) - k + 1):
        km = seq[i:i + k]
        if km in d:
            d[km] = -1
        else:
            d[km] = i
    return d


def _lis_chain(anchors):
    """Longest increasing subsequence by observed coordinate (patience)."""
    import bisect
    if not anchors:
        return []
    tails = []
    tail_idx = []
    prev = [-1] * len(anchors)
    for idx, (_r, o) in enumerate(anchors):
        p = bisect.bisect_left(tails, o)
        if p == len(tails):
            tails.append(o)
            tail_idx.append(idx)
        else:
            tails[p] = o
            tail_idx[p] = idx
        prev[idx] = tail_idx[p - 1] if p > 0 else -1
    chain = []
    cur = tail_idx[-1]
    while cur != -1:
        chain.append(anchors[cur])
        cur = prev[cur]
    chain.reverse()
    return chain


def _nw_affine(a, b, match=2, mismatch=-3, gap_open=-5, gap_ext=-1):
    """Global affine-gap Needleman-Wunsch; returns op list ('M','I','D')."""
    n, m = len(a), len(b)
    if n == 0:
        return ["I"] * m
    if m == 0:
        return ["D"] * n
    neg = -10 ** 9
    M = [[neg] * (m + 1) for _ in range(n + 1)]
    Ix = [[neg] * (m + 1) for _ in range(n + 1)]
    Iy = [[neg] * (m + 1) for _ in range(n + 1)]
    TM = [[0] * (m + 1) for _ in range(n + 1)]
    TX = [[0] * (m + 1) for _ in range(n + 1)]
    TY = [[0] * (m + 1) for _ in range(n + 1)]
    M[0][0] = 0
    for i in range(1, n + 1):
        Ix[i][0] = gap_open + (i - 1) * gap_ext
        TX[i][0] = 1
    for j in range(1, m + 1):
        Iy[0][j] = gap_open + (j - 1) * gap_ext
        TY[0][j] = 2
    for i in range(1, n + 1):
        ai = a[i - 1]
        Mi1 = M[i - 1]
        Xi1 = Ix[i - 1]
        Yi1 = Iy[i - 1]
        Mi = M[i]
        Xi = Ix[i]
        Yi = Iy[i]
        TMi = TM[i]
        TXi = TX[i]
        TYi = TY[i]
        for j in range(1, m + 1):
            s = match if ai == b[j - 1] else mismatch
            best = Mi1[j - 1]
            src = 0
            if Xi1[j - 1] > best:
                best = Xi1[j - 1]
                src = 1
            if Yi1[j - 1] > best:
                best = Yi1[j - 1]
                src = 2
            Mi[j] = best + s
            TMi[j] = src
            v1 = Mi1[j] + gap_open
            v2 = Xi1[j] + gap_ext
            v3 = Yi1[j] + gap_open
            if v1 >= v2 and v1 >= v3:
                Xi[j] = v1
                TXi[j] = 0
            elif v2 >= v3:
                Xi[j] = v2
                TXi[j] = 1
            else:
                Xi[j] = v3
                TXi[j] = 2
            v1 = Mi[j - 1] + gap_open
            v2 = Yi[j - 1] + gap_ext
            v3 = Xi[j - 1] + gap_open
            if v1 >= v2 and v1 >= v3:
                Yi[j] = v1
                TYi[j] = 0
            elif v2 >= v3:
                Yi[j] = v2
                TYi[j] = 2
            else:
                Yi[j] = v3
                TYi[j] = 1
    state = 0
    val = M[n][m]
    if Ix[n][m] > val:
        state = 1
        val = Ix[n][m]
    if Iy[n][m] > val:
        state = 2
    i, j = n, m
    ops = []
    while i > 0 or j > 0:
        if state == 0:
            ops.append("M")
            p = TM[i][j]
            i -= 1
            j -= 1
            state = p
        elif state == 1:
            ops.append("D")
            p = TX[i][j]
            i -= 1
            state = p
        else:
            ops.append("I")
            p = TY[i][j]
            j -= 1
            state = p
    ops.reverse()
    return ops


def _emit_alignment_variants(rs, us, ref_off0, obs_off0):
    if not rs and not us:
        return []
    ops = _nw_affine(rs, us)
    out = []
    ai = bi = p = 0
    nops = len(ops)
    while p < nops:
        op = ops[p]
        if op == "M":
            if rs[ai] == us[bi]:
                ai += 1
                bi += 1
                p += 1
                continue
            s, t = ai, bi
            while p < nops and ops[p] == "M" and rs[ai] != us[bi]:
                ai += 1
                bi += 1
                p += 1
            out.append({
                "event_type": "substitution",
                "ref_0": ref_off0 + s, "obs_0": obs_off0 + t,
                "ref_allele": rs[s:ai], "obs_allele": us[t:bi],
            })
        elif op == "I":
            s, t = bi, ai
            while p < nops and ops[p] == "I":
                bi += 1
                p += 1
            out.append({
                "event_type": "insertion_in_observed",
                "ref_0": ref_off0 + t, "obs_0": obs_off0 + s,
                "ref_allele": "", "obs_allele": us[s:bi],
            })
        else:
            s, t = ai, bi
            while p < nops and ops[p] == "D":
                ai += 1
                p += 1
            out.append({
                "event_type": "deletion_in_observed",
                "ref_0": ref_off0 + s, "obs_0": obs_off0 + t,
                "ref_allele": rs[s:ai], "obs_allele": "",
            })
    return out


def diff_sequences(ref, obs, k=31):
    """Call exact edit events between two co-linear sequences.

    Sequences are not assumed to be identical in length; sparse differences are
    anchored on unique k-mers and local gap windows are aligned with affine-gap
    Needleman-Wunsch.
    """
    ref = ref.upper()
    obs = obs.upper()
    if len(ref) < k or len(obs) < k:
        # tiny sequences: direct alignment
        variants = _emit_alignment_variants(ref, obs, 0, 0)
        return variants, _summarize_variants(ref, obs, variants)
    rk = _unique_kmer_positions(ref, k)
    okm = _unique_kmer_positions(obs, k)
    anchors = []
    for km, rpos in rk.items():
        if rpos < 0:
            continue
        opos = okm.get(km, -1)
        if opos >= 0:
            anchors.append((rpos, opos))
    anchors.sort()
    chain = _lis_chain(anchors)
    variants = []
    if not chain:
        variants = _emit_alignment_variants(ref, obs, 0, 0)
        return variants, _summarize_variants(ref, obs, variants)

    groups = []
    for a in chain:
        if groups and (a[0] - a[1]) == (groups[-1][-1][0] - groups[-1][-1][1]):
            groups[-1].append(a)
        else:
            groups.append([a])

    # prefix
    r0, o0 = chain[0]
    if r0 or o0:
        variants.extend(_emit_alignment_variants(ref[:r0], obs[:o0], 0, 0))
    # gaps between anchors within a constant-diagonal group (substitutions)
    for g in groups:
        for a, b in zip(g, g[1:]):
            if b[0] > a[0] + k or b[1] > a[1] + k:
                rs = ref[a[0] + k:b[0]]
                us = obs[a[1] + k:b[1]]
                variants.extend(_emit_alignment_variants(
                    rs, us, a[0] + k, a[1] + k))
    # gaps between diagonal groups (indels / complex differences)
    for g1, g2 in zip(groups, groups[1:]):
        a = g1[-1]
        b = g2[0]
        rs = ref[a[0]:b[0] + k]
        us = obs[a[1]:b[1] + k]
        variants.extend(_emit_alignment_variants(rs, us, a[0], a[1]))
    # suffix
    a = chain[-1]
    rend, oend = a[0] + k, a[1] + k
    if rend < len(ref) or oend < len(obs):
        variants.extend(_emit_alignment_variants(
            ref[rend:], obs[oend:], rend, oend))

    # de-duplicate exact duplicate events (overlap of boundary segments)
    seen = set()
    uniq = []
    for v in variants:
        key = (v["event_type"], v["ref_0"], v["obs_0"],
               v["ref_allele"], v["obs_allele"])
        if key in seen:
            continue
        seen.add(key)
        uniq.append(v)
    uniq.sort(key=lambda v: (v["ref_0"], v["obs_0"], v["event_type"]))
    return uniq, _summarize_variants(ref, obs, uniq)


def _summarize_variants(ref, obs, variants):
    n_sub_bp = 0
    n_del_bp = 0
    n_ins_bp = 0
    counts = Counter()
    for v in variants:
        counts[v["event_type"]] += 1
        if v["event_type"] == "substitution":
            n_sub_bp += len(v["ref_allele"])
        elif v["event_type"] == "deletion_in_observed":
            n_del_bp += len(v["ref_allele"])
        else:
            n_ins_bp += len(v["obs_allele"])
    matches = len(ref) - n_sub_bp - n_del_bp
    aligned_cols = matches + n_sub_bp + n_del_bp + n_ins_bp
    base_cols = matches + n_sub_bp + n_del_bp
    return {
        "ref_length_bp": len(ref),
        "obs_length_bp": len(obs),
        "length_delta_bp": len(obs) - len(ref),
        "n_edit_events": len(variants),
        "n_substitution_events": counts.get("substitution", 0),
        "n_insertion_events": counts.get("insertion_in_observed", 0),
        "n_deletion_events": counts.get("deletion_in_observed", 0),
        "n_substituted_bp": n_sub_bp,
        "n_inserted_bp": n_ins_bp,
        "n_deleted_bp": n_del_bp,
        "net_length_change_bp": n_ins_bp - n_del_bp,
        "n_matched_bp": matches,
        "aligned_columns": aligned_cols,
        "identity_pct": round(100.0 * matches / aligned_cols, 4) if aligned_cols else 0.0,
        "base_identity_pct": round(100.0 * matches / base_cols, 4) if base_cols else 0.0,
        "obs_ambiguous_bases": sum(1 for c in obs if c not in "ACGT"),
    }


def compare_circular_sequences(ref, obs):
    """Rotation-aware comparison; observed positions are mapped to original obs."""
    ref = ref.upper()
    obs = obs.upper()
    shift, score, probe = find_rotation_offset(ref, obs)
    rot = obs[shift:] + obs[:shift] if shift else obs
    variants, summary = diff_sequences(ref, rot)
    for v in variants:
        obs_rot0 = v["obs_0"]
        v["obs_pos_1based"] = ((obs_rot0 + shift) % len(obs)) + 1
        v["ref_pos_1based"] = v["ref_0"] + 1
        v["ref_length"] = len(v["ref_allele"])
        v["obs_length"] = len(v["obs_allele"])
        v["length_delta"] = v["obs_length"] - v["ref_length"]
    summary["rotation_offset0"] = shift
    summary["rotation_score"] = score
    summary["rotation_probe_bp"] = probe
    return {"rotation_offset0": shift, "variants": variants, "summary": summary}


# ------------------------------------------------------ backbone interface
def scan_bsai_interface(seq):
    """Audit the pYL BsaI Golden Gate interface on a circular backbone."""
    seq = seq.upper()
    n = len(seq)
    minus = circular_find(seq, "GAGACC")   # B-L (reverse orientation)
    plus = circular_find(seq, "GGTCTC")    # B-R (forward orientation)
    total = len(minus) + len(plus)
    info = {
        "n_GAGACC_sites": len(minus),
        "n_GGTCTC_sites": len(plus),
        "total_bsai_sites": total,
        "GAGACC_positions_1based": minus,
        "GGTCTC_positions_1based": plus,
        "valid_single_pair": total == 2 and len(minus) == 1 and len(plus) == 1,
    }
    if not info["valid_single_pair"]:
        info.update({
            "checks": {"single_BsaI_pair": False},
            "interface_status": "INVALID_BSAI_INTERFACE",
        })
        return info
    i_bl = minus[0] - 1   # 0-based start of GAGACC
    i_br = plus[0] - 1    # 0-based start of GGTCTC
    d = (i_br - i_bl) % n
    c_l = (i_bl - 5) % n  # left backbone top strand cut boundary
    c_r = (i_br + 7) % n  # right backbone top strand start
    stuffer_len = d + 12
    stuffer = circular_slice(seq, c_l, stuffer_len)
    bl_top = circular_slice(seq, c_l, 4)
    br_top = circular_slice(seq, c_r, 4)
    bl_bottom = revcomp(bl_top)
    checks = {
        "single_BsaI_pair": True,
        "B_L_is_GAGACC_and_B_R_is_GGTCTC": True,
        "stuffer_len_689": stuffer_len == EXPECTED_STUFFER_LEN,
        "B_L_bottom_overhang_CGAG": bl_bottom == EXPECTED_BL_BOTTOM_5PRIME,
        "B_R_top_overhang_CGGT": br_top == EXPECTED_BR_TOP_5PRIME,
    }
    info.update({
        "B_L_GAGACC_start_1based": i_bl + 1,
        "B_R_GGTCTC_start_1based": i_br + 1,
        "B_L_to_B_R_distance_bp": d,
        "stuffer_len_bp": stuffer_len,
        "stuffer_sha256": hashlib.sha256(stuffer.encode()).hexdigest(),
        "cL_cut_boundary0": c_l,
        "cR_cut_boundary0": c_r,
        "B_L_top_overhang": bl_top,
        "vector_B_L_bottom_5prime": bl_bottom,
        "vector_B_R_top_5prime": br_top,
        "checks": checks,
        "interface_status": ("VALID_PYL_BSAI_INTERFACE" if all(checks.values())
                             else "BSAI_INTERFACE_MISMATCH"),
    })
    return info


def _point_in_interval0(pos0, start0, length, n):
    return ((pos0 - start0) % n) < length


def check_primer_bindings(seq, primers=None):
    seq = seq.upper()
    primers = primers or DEFAULT_PRIMERS
    rows = []
    for name, p in primers.items():
        p = p.upper()
        plus = circular_find(seq, p)
        minus = circular_find(seq, revcomp(p))
        rows.append({
            "primer_name": name,
            "primer_seq": p,
            "n_plus_hits": len(plus),
            "n_minus_hits": len(minus),
            "plus_positions_1based": ";".join(str(x) for x in plus),
            "minus_positions_1based": ";".join(str(x) for x in minus),
            "binding_status": ("found" if (plus or minus) else "not_found"),
        })
    return rows


def summarize_features(parsed):
    seq = parsed.get("sequence", "").upper()
    rows = []
    for f in parsed.get("features", []):
        a, b = f["start"], f["end"]
        sub = seq[a - 1:b] if 0 < a <= b <= len(seq) else ""
        if f.get("strand") == "-":
            sub = revcomp(sub)
        row = {
            "name": f["name"], "type": f["type"], "strand": f.get("strand", "."),
            "start_1based": a, "end_1based": b,
            "length_bp": f.get("length_bp", b - a + 1),
        }
        if f["type"] == "CDS" and sub:
            usable = sub[:len(sub) - len(sub) % 3]
            aa = translate_std(usable)
            trailing_stop = aa.endswith("*")
            protein = aa[:-1] if trailing_stop else aa
            row.update({
                "cds_mod3": len(sub) % 3,
                "start_codon": sub[:3],
                "stop_codon": sub[-3:],
                "starts_with_ATG": sub[:3] == "ATG",
                "protein_len_aa": len(protein),
                "internal_stops": protein.count("*"),
                "ambiguous_bases": sum(1 for c in sub if c not in "ACGT"),
                "translation_ok": (len(sub) % 3 == 0
                                   and protein.count("*") == 0),
            })
        rows.append(row)
    return rows


def _feature_hits(feature, pos1):
    segs = feature.get("segments") or [(feature["start"], feature["end"])]
    return any(a <= pos1 <= b for a, b in segs)


def _cds_variant_effect(variant, seq, features):
    """Predict the CDS consequence of a variant from the observed annotations.

    For single-base substitutions the reference allele is reconstructed on the
    observed CDS copy and both proteins are compared (e.g. ``p.A95S`` or
    ``synonymous``).  Indels inside a CDS are flagged as frameshift/in-frame
    according to their net length change.
    """
    pos1 = int(variant["obs_pos_1based"])
    effects = []
    for f in features:
        if f.get("type") != "CDS":
            continue
        if not _feature_hits(f, pos1):
            continue
        strand = f.get("strand", "+")
        a, b = f["start"], f["end"]
        sub = seq[a - 1:b]
        if strand == "-":
            sub = revcomp(sub)
        ev = variant["event_type"]
        if ev == "substitution" and len(variant["ref_allele"]) == len(variant["obs_allele"]):
            if len(variant["ref_allele"]) != 1:
                effects.append(f"{f['name']}:multi_base_substitution")
                continue
            idx = (pos1 - a) if strand != "-" else (b - pos1)
            ref_base = variant["ref_allele"]
            obs_base = variant["obs_allele"]
            if strand == "-":
                ref_base = revcomp(ref_base)
                obs_base = revcomp(obs_base)
            if not (0 <= idx < len(sub)) or sub[idx] != obs_base:
                effects.append(f"{f['name']}:position_mismatch")
                continue
            ref_cds = sub[:idx] + ref_base + sub[idx + 1:]
            usable = len(sub) - len(sub) % 3
            aa_obs = translate_std(sub[:usable])
            aa_ref = translate_std(ref_cds[:usable])
            ci = idx // 3
            if ci < len(aa_obs) and ci < len(aa_ref):
                if aa_obs[ci] == aa_ref[ci]:
                    effects.append(f"{f['name']}:synonymous({aa_ref[ci]}{ci + 1})")
                else:
                    effects.append(
                        f"{f['name']}:p.{aa_ref[ci]}{ci + 1}{aa_obs[ci]}")
                continue
        if ev in ("insertion_in_observed", "deletion_in_observed"):
            delta = variant.get("length_delta", 0)
            kind = "in_frame_indel" if delta % 3 == 0 else "frameshift_indel"
            effects.append(f"{f['name']}:{kind}(delta={delta:+d}bp)")
            continue
        effects.append(f"{f['name']}:complex_variant")
    return ";".join(effects) or "-"


def ambiguous_base_report(seq, features):
    rows = []
    for i, ch in enumerate(seq.upper()):
        if ch in "ACGT":
            continue
        pos1 = i + 1
        hits = [f["name"] for f in features if _feature_hits(f, pos1)]
        rows.append({"position_1based": pos1, "base": ch,
                     "features": ";".join(hits) or "-"})
    return rows


def _overhang(primer):
    i = primer.find("GGTCTC")
    return primer[i + 7:i + 11] if i >= 0 else ""


def check_build_plan(interface, build_plan_rows, formal_rows=None):
    """Check Phase B 2-cassette compatibility against the observed interface."""
    pairs = golden_gate_pairings(2)
    pps_over = {k: _overhang(v) for k, v in PRIMER_PPS.items()}
    pgs_over = {k: _overhang(v) for k, v in PRIMER_PGS.items()}
    req_bl_bottom = revcomp(pgs_over.get("B-L", ""))
    req_br_top = revcomp(pps_over.get("B-R", ""))
    internal_pair_ok = (revcomp(pps_over.get("2", "")) == pgs_over.get("2", ""))
    obs_bl = interface.get("vector_B_L_bottom_5prime", "")
    obs_br = interface.get("vector_B_R_top_5prime", "")
    vector_ok = (obs_bl == req_bl_bottom and obs_br == req_br_top)
    bsa_valid = bool(interface.get("checks", {}).get("single_BsaI_pair"))
    stuffer_ok = bool(interface.get("checks", {}).get("stuffer_len_689"))

    formal_map = {}
    if formal_rows:
        for r in formal_rows:
            formal_map[(str(r.get("candidate", "")), str(r.get("guide_no", "")))] = r
    by_gene = defaultdict(list)
    for r in build_plan_rows:
        by_gene[str(r.get("candidate", ""))].append(r)

    rows = []
    all_ok = True
    formal_checked = 0
    for gene in sorted(by_gene):
        recs = sorted(by_gene[gene], key=lambda x: int(x.get("cassette_no", 0) or 0))
        checks = {}
        checks["two_cassettes"] = len(recs) == 2
        if len(recs) == 2:
            c1, c2 = recs
            checks["promoters_OsU6a_OsU6c"] = (
                c1.get("promoter") == PROMOTER_CYCLE[0]
                and c2.get("promoter") == PROMOTER_CYCLE[1])
            checks["gg_pair_BR_2_and_2_BL"] = (
                c1.get("gg_pair") == f"{pairs[0][0]}/{pairs[0][1]}"
                and c2.get("gg_pair") == f"{pairs[1][0]}/{pairs[1][1]}")
            checks["vector_overhangs_match_observed"] = vector_ok
            checks["observed_interface_valid"] = bsa_valid and stuffer_ok
            if formal_map:
                ok_f = True
                for rec in recs:
                    key = (str(rec.get("candidate", "")),
                           str(rec.get("cassette_no", "")))
                    fg = formal_map.get(key)
                    if fg is None:
                        ok_f = False
                        break
                    formal_checked += 1
                    if (fg.get("protospacer", "").upper()
                            != rec.get("protospacer", "").upper()
                            or fg.get("pam", "") != rec.get("pam", "")):
                        ok_f = False
                        break
                checks["matches_formal_guides"] = ok_f
        status = "compatible" if checks and all(checks.values()) else "incompatible"
        if status != "compatible":
            all_ok = False
        rows.append({
            "gene_id": gene,
            "n_cassettes": len(recs),
            "cassette1_promoter": recs[0].get("promoter", "") if len(recs) == 2 else "",
            "cassette2_promoter": recs[1].get("promoter", "") if len(recs) == 2 else "",
            "cassette1_gg_pair": recs[0].get("gg_pair", "") if len(recs) == 2 else "",
            "cassette2_gg_pair": recs[1].get("gg_pair", "") if len(recs) == 2 else "",
            "vector_B_L_bottom_5prime_observed": obs_bl,
            "vector_B_R_top_5prime_observed": obs_br,
            "required_B_L_bottom": req_bl_bottom,
            "required_B_R_top": req_br_top,
            "checks": json.dumps(checks, sort_keys=True),
            "status": status,
        })
    summary = {
        "n_genes": len(by_gene),
        "n_cassettes": len(build_plan_rows),
        "n_compatible": sum(1 for r in rows if r["status"] == "compatible"),
        "n_incompatible": sum(1 for r in rows if r["status"] != "compatible"),
        "vector_required_B_L_bottom": req_bl_bottom,
        "vector_required_B_R_top": req_br_top,
        "internal_2_cassette_pairing_ok": internal_pair_ok,
        "observed_B_L_bottom": obs_bl,
        "observed_B_R_top": obs_br,
        "observed_overhangs_match_required": vector_ok,
        "formal_guides_checked": formal_checked,
        "status": ("ALL_CONSTRUCTS_COMPATIBLE" if all_ok and rows
                   else "COMPATIBILITY_ISSUES"),
    }
    return rows, summary


# ------------------------------------------------------------------ audit
def audit_backbone(observed, reference_seq=None, build_plan_rows=None,
                   formal_rows=None):
    obs_seq = observed["sequence"].upper()
    interface = scan_bsai_interface(obs_seq)
    result = {
        "observed_file": {
            "path": observed.get("path", ""),
            "format": observed.get("format", ""),
            "sha256": observed.get("sha256", ""),
            "file_size_bytes": observed.get("file_size_bytes"),
            "length_bp": len(obs_seq),
            "gc_pct": observed.get("gc_pct"),
            "notes": observed.get("notes", {}),
            "n_features": len(observed.get("features", [])),
            "n_annotated_primers": len(observed.get("primers", [])),
            "annotated_primers": observed.get("primers", []),
        },
        "interface": interface,
        "feature_checks": summarize_features(observed),
        "ambiguous_bases": ambiguous_base_report(obs_seq, observed.get("features", [])),
        "primer_bindings": check_primer_bindings(obs_seq),
    }
    if reference_seq is not None:
        ref_seq = reference_seq.upper()
        ref_interface = scan_bsai_interface(ref_seq)
        cmp_res = compare_circular_sequences(ref_seq, obs_seq)
        variants = cmp_res["variants"]
        # annotate observed variants with SnapGene features and interface region
        c_l = interface.get("cL_cut_boundary0")
        c_r = interface.get("cR_cut_boundary0")
        stuffer_len = interface.get("stuffer_len_bp")
        n_obs = len(obs_seq)
        for v in variants:
            pos1 = int(v["obs_pos_1based"])
            # for pure insertion, the anchor position is between bases; annotate
            # with overlapping features at pos1 / pos1-1
            hits = []
            for f in observed.get("features", []):
                if _feature_hits(f, pos1):
                    hits.append(f["name"])
            v["observed_features"] = ";".join(sorted(set(hits))) or "-"
            v["cds_effect"] = _cds_variant_effect(
                v, obs_seq, observed.get("features", []))
            if c_l is not None and c_r is not None and stuffer_len:
                v["in_cloning_module"] = _point_in_interval0(
                    pos1 - 1, c_l, stuffer_len, n_obs)
            else:
                v["in_cloning_module"] = False
        cmp_res["variants"] = variants
        result["comparison"] = cmp_res["summary"]
        result["variants"] = variants

        interface_identical = False
        comparison_detail = {}
        if interface.get("checks", {}).get("single_BsaI_pair") and \
                ref_interface.get("checks", {}).get("single_BsaI_pair"):
            sc_l = interface["cL_cut_boundary0"]
            rc_l = ref_interface["cL_cut_boundary0"]
            sc_r = interface["cR_cut_boundary0"]
            rc_r = ref_interface["cR_cut_boundary0"]
            w = INTERFACE_FLANK_WINDOW_BP
            stuffer_same = (interface["stuffer_len_bp"]
                            == ref_interface["stuffer_len_bp"]
                            and circular_slice(obs_seq, sc_l, interface["stuffer_len_bp"])
                            == circular_slice(ref_seq, rc_l, ref_interface["stuffer_len_bp"]))
            left_same = (circular_slice(obs_seq, (sc_l - w) % n_obs, w)
                         == circular_slice(ref_seq, (rc_l - w) % len(ref_seq), w))
            right_same = (circular_slice(obs_seq, sc_r, w)
                          == circular_slice(ref_seq, rc_r, w))
            interface_identical = bool(stuffer_same and left_same and right_same)
            comparison_detail = {
                "stuffer_identical": bool(stuffer_same),
                "left_flank_identical": bool(left_same),
                "right_flank_identical": bool(right_same),
                "flank_window_bp": w,
            }
        result["interface_vs_reference"] = {
            "reference_interface_status": ref_interface.get("interface_status"),
            "reference_stuffer_len_bp": ref_interface.get("stuffer_len_bp"),
            "reference_vector_B_L_bottom_5prime": ref_interface.get("vector_B_L_bottom_5prime"),
            "reference_vector_B_R_top_5prime": ref_interface.get("vector_B_R_top_5prime"),
            **comparison_detail,
            "cloning_module_identical": interface_identical,
            "status": ("INTERFACE_IDENTICAL_TO_REFERENCE" if interface_identical
                       else "INTERFACE_DIFFERS_FROM_REFERENCE"),
        }
        result["variants_in_cloning_module"] = sum(
            1 for v in variants if v.get("in_cloning_module"))
        # primer preservation vs reference
        ref_primers = {r["primer_name"]: r for r in check_primer_bindings(ref_seq)}
        obs_primers = {r["primer_name"]: r for r in result["primer_bindings"]}
        primer_cmp = []
        for name in obs_primers:
            rp = ref_primers.get(name, {})
            ref_found = rp.get("binding_status") == "found"
            obs_found = obs_primers[name]["binding_status"] == "found"
            primer_cmp.append({
                "primer_name": name,
                "reference_status": rp.get("binding_status", ""),
                "observed_status": obs_primers[name]["binding_status"],
                "preserved": (ref_found == obs_found),
                "reference_plus": rp.get("plus_positions_1based", ""),
                "reference_minus": rp.get("minus_positions_1based", ""),
                "observed_plus": obs_primers[name]["plus_positions_1based"],
                "observed_minus": obs_primers[name]["minus_positions_1based"],
            })
        result["primer_site_comparison"] = primer_cmp
        result["project_primers_preserved"] = all(
            r["preserved"] for r in primer_cmp)
    if build_plan_rows is not None:
        rows, bsumm = check_build_plan(
            interface, build_plan_rows, formal_rows=formal_rows)
        result["build_plan_rows"] = rows
        result["build_plan_summary"] = bsumm

    # overall status line
    if "comparison" in result:
        n_var = result["comparison"]["n_edit_events"]
        iface_ok = result.get("interface_vs_reference", {}).get(
            "cloning_module_identical", False)
        clone_ok = (iface_ok and result["interface"].get(
            "checks", {}).get("single_BsaI_pair", False))
        if clone_ok and n_var == 0:
            status = "IDENTICAL_TO_REFERENCE"
        elif clone_ok:
            status = "CLONING_INTERFACE_IDENTICAL_DISCREPANCIES_OUTSIDE_INTERFACE"
        else:
            status = "BACKBONE_REVIEW_REQUIRED"
        result["overall_status"] = status
    elif interface.get("checks", {}).get("single_BsaI_pair"):
        result["overall_status"] = "VALID_PYL_BSAI_INTERFACE_NO_REFERENCE"
    else:
        result["overall_status"] = "BACKBONE_REVIEW_REQUIRED"
    return result


# --------------------------------------------------------------- reporting
def _md_table(rows, cols, headers=None):
    headers = headers or cols
    lines = ["| " + " | ".join(headers) + " |",
             "|" + "|".join("---" for _ in cols) + "|"]
    for r in rows:
        vals = []
        for c in cols:
            v = str(r.get(c, ""))
            vals.append(v.replace("|", "\\|").replace("\n", " ") or "-")
        lines.append("| " + " | ".join(vals) + " |")
    return "\n".join(lines)


def write_report(result, out_dir, observed=None):
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    summary_path = out_dir / "backbone_verification_summary.json"
    with open(summary_path, "w", encoding="utf-8") as fh:
        json.dump(result, fh, ensure_ascii=False, indent=2)
    # variants tsv
    variants = result.get("variants", [])
    if variants:
        cols = ["ref_pos_1based", "obs_pos_1based", "event_type",
                "ref_allele", "obs_allele", "ref_length", "obs_length",
                "length_delta", "observed_features", "cds_effect",
                "in_cloning_module"]
        with open(out_dir / "backbone_sequence_variants.tsv", "w",
                  encoding="utf-8", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t",
                               extrasaction="ignore")
            w.writeheader()
            for v in variants:
                w.writerow(v)
    # feature tsv
    frows = result.get("feature_checks", [])
    if frows:
        cols = ["name", "type", "strand", "start_1based", "end_1based",
                "length_bp", "cds_mod3", "start_codon", "stop_codon",
                "starts_with_ATG", "protein_len_aa", "internal_stops",
                "ambiguous_bases", "translation_ok"]
        with open(out_dir / "backbone_features.tsv", "w",
                  encoding="utf-8", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t",
                               extrasaction="ignore")
            w.writeheader()
            for r in frows:
                w.writerow(r)
    # primer tsv
    prows = result.get("primer_bindings", [])
    if prows:
        cols = ["primer_name", "primer_seq", "binding_status",
                "n_plus_hits", "n_minus_hits",
                "plus_positions_1based", "minus_positions_1based"]
        with open(out_dir / "backbone_primer_sites.tsv", "w",
                  encoding="utf-8", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t",
                               extrasaction="ignore")
            w.writeheader()
            for r in prows:
                w.writerow(r)
    # build plan rows
    brows = result.get("build_plan_rows", [])
    if brows:
        cols = ["gene_id", "n_cassettes", "cassette1_promoter",
                "cassette2_promoter", "cassette1_gg_pair", "cassette2_gg_pair",
                "vector_B_L_bottom_5prime_observed",
                "vector_B_R_top_5prime_observed", "required_B_L_bottom",
                "required_B_R_top", "status", "checks"]
        with open(out_dir / "backbone_build_compat.tsv", "w",
                  encoding="utf-8", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t",
                               extrasaction="ignore")
            w.writeheader()
            for r in brows:
                w.writerow(r)

    # markdown report (Chinese, consistent with WP3 reports)
    of = result["observed_file"]
    iface = result["interface"]
    cmp_s = result.get("comparison", {})
    ivr = result.get("interface_vs_reference", {})
    L = []
    L.append("# 实际骨架图谱核对报告（backbone_verify）\n")
    L.append(f"- 输入文件：`{of['path']}`")
    L.append(f"- 格式：{of['format']}；长度 {of['length_bp']} bp；GC {of['gc_pct']}%")
    L.append(f"- SHA256：`{of['sha256']}`")
    notes = of.get("notes", {})
    if notes:
        note_txt = "; ".join(
            f"{k}={v.get('value', '')}" for k, v in notes.items()
            if k in ("UUID", "Type", "ConfirmedExperimentally", "Created",
                     "LastModified", "SequenceClass", "TransformedInto"))
        L.append(f"- SnapGene 元数据：{note_txt}")
    L.append(f"- SnapGene 注释：{of['n_features']} 个 feature（含 "
             f"{sum(1 for f in result.get('feature_checks', []) if f['type'] == 'CDS')} 个 CDS），"
             f"{of['n_annotated_primers']} 个引物（"
             + ", ".join(p['name'] for p in of.get('annotated_primers', [])) + "）")

    if "comparison" in result:
        L.append("\n## 1. 与公开参考骨架（KR029109.1，pYLCRISPR/Cas9Pubi-H）的序列比较\n")
        L.append(f"- 参考长度：{cmp_s['ref_length_bp']} bp；观测长度：{cmp_s['obs_length_bp']} bp；"
                 f"长度差：{cmp_s['length_delta_bp']:+d} bp")
        L.append(f"- 环状旋转对齐：offset={cmp_s['rotation_offset0']}（0-based），"
                 f"起始精确匹配长度 {cmp_s['rotation_score']}/{cmp_s['rotation_probe_bp']} bp")
        L.append(f"- 碱基一致率（不含 indel 空位列）：**{cmp_s['base_identity_pct']}%**"
                 f"（{cmp_s['n_matched_bp']}/{cmp_s['n_matched_bp'] + cmp_s['n_substituted_bp'] + cmp_s['n_deleted_bp']}）")
        L.append(f"- 全长一致率（含 indel 空位列）：**{cmp_s['identity_pct']}%** "
                 f"（{cmp_s['n_matched_bp']}/{cmp_s['aligned_columns']} 列一致；"
                 f"单个 1199 bp 插入会显著拉低该指标）")
        L.append(f"- 编辑事件：{cmp_s['n_edit_events']} 个（替换事件 "
                 f"{cmp_s['n_substitution_events']}，插入事件 {cmp_s['n_insertion_events']}"
                 f"（{cmp_s['n_inserted_bp']} bp），缺失事件 {cmp_s['n_deletion_events']}"
                 f"（{cmp_s['n_deleted_bp']} bp））；观测序列模糊碱基 "
                 f"{cmp_s['obs_ambiguous_bases']} 个")
        L.append("\n### 差异明细\n")
        vrows = []
        for v in result.get("variants", []):
            ref_all = v["ref_allele"] if len(v["ref_allele"]) <= 24 else v["ref_allele"][:24] + "…"
            obs_all = v["obs_allele"] if len(v["obs_allele"]) <= 24 else v["obs_allele"][:24] + "…"
            vrows.append({
                "ref_pos_1based": v["ref_pos_1based"],
                "obs_pos_1based": v["obs_pos_1based"],
                "event_type": v["event_type"],
                "ref_allele": ref_all or "-",
                "obs_allele": obs_all or "-",
                "len_delta": v["length_delta"],
                "observed_features": v.get("observed_features", "-"),
                "cds_effect": v.get("cds_effect", "-"),
                "in_cloning_module": "yes" if v.get("in_cloning_module") else "no",
            })
        L.append(_md_table(
            vrows,
            ["ref_pos_1based", "obs_pos_1based", "event_type", "ref_allele",
             "obs_allele", "len_delta", "observed_features", "cds_effect",
             "in_cloning_module"],
            ["ref_pos", "obs_pos", "event", "ref_allele", "obs_allele",
             "Δbp", "observed_feature", "cds_effect", "in_cloning_module"]))
        L.append("\n注：同聚物/重复区内的 indel 位置表示可能平移 ≤ 数 bp；等位串过长时报告截断，"
                 "完整序列见 `backbone_verification_summary.json` / `backbone_sequence_variants.tsv`。")
    L.append("\n## 2. BsaI Golden Gate 克隆接口核查\n")
    L.append(f"- 状态：**{iface.get('interface_status')}**")
    L.append(f"- 全序列 BsaI 位点：GAGACC（B-L）{iface['n_GAGACC_sites']} 个"
             + (f" @ {iface['GAGACC_positions_1based']}" if iface.get('GAGACC_positions_1based') else "")
             + f"；GGTCTC（B-R）{iface['n_GGTCTC_sites']} 个"
             + (f" @ {iface['GGTCTC_positions_1based']}" if iface.get('GGTCTC_positions_1based') else ""))
    if iface.get("valid_single_pair"):
        L.append(f"- stuffer 长度：{iface['stuffer_len_bp']} bp（期望 {EXPECTED_STUFFER_LEN} bp）")
        L.append(f"- 载体黏端：B-L 底链 5' `{iface['vector_B_L_bottom_5prime']}`（期望 {EXPECTED_BL_BOTTOM_5PRIME}）；"
                 f"B-R 顶链 5' `{iface['vector_B_R_top_5prime']}`（期望 {EXPECTED_BR_TOP_5PRIME}）")
        chk = iface.get("checks", {})
        L.append("- 接口检查：" + "; ".join(f"{k}={'PASS' if v else 'FAIL'}" for k, v in chk.items()))
    if ivr:
        L.append(f"- 与参考接口比较：**{ivr.get('status')}**（stuffer={ivr.get('stuffer_identical')}, "
                 f"左翼 {ivr.get('flank_window_bp', '?')} bp={ivr.get('left_flank_identical')}, "
                 f"右翼 {ivr.get('flank_window_bp', '?')} bp={ivr.get('right_flank_identical')}）")
        L.append(f"- 克隆模块内部差异数：**{result.get('variants_in_cloning_module', 0)}**")
    L.append("\n## 3. 引物结合位点核查\n")
    prows = []
    for r in result.get("primer_bindings", []):
        prows.append({
            "name": r["primer_name"],
            "plus": r["plus_positions_1based"] or "-",
            "minus": r["minus_positions_1based"] or "-",
            "status": r["binding_status"],
        })
    L.append(_md_table(prows, ["name", "plus", "minus", "status"]))
    if "primer_site_comparison" in result:
        lost = [r["primer_name"] for r in result["primer_site_comparison"]
                if not r["preserved"]]
        L.append(f"- 相对参考骨架的结合位点保持情况："
                 f"{'全部保持/缺失状态一致' if not lost else '变化：' + ','.join(lost)}"
                 f"（project_primers_preserved={result.get('project_primers_preserved')}）")
    L.append("\n## 4. CDS 翻译与模糊碱基\n")
    cds_rows = [r for r in result.get("feature_checks", []) if r.get("type") == "CDS"]
    if cds_rows:
        L.append(_md_table(
            cds_rows,
            ["name", "start_1based", "end_1based", "strand", "length_bp",
             "protein_len_aa", "internal_stops", "ambiguous_bases",
             "translation_ok"],
            ["CDS", "start", "end", "strand", "nt", "aa", "internal_stops",
             "N", "translation_ok"]))
    L.append("")
    if result.get("ambiguous_bases"):
        for ab in result["ambiguous_bases"]:
            L.append(f"- 模糊碱基：position {ab['position_1based']} = `{ab['base']}`"
                     f"（feature: {ab['features']}）")
    else:
        L.append("- 未发现模糊碱基。")
    if "build_plan_summary" in result:
        bs = result["build_plan_summary"]
        L.append("\n## 5. 与 Phase B 双盒构建计划的兼容性\n")
        L.append(f"- 基因数：{bs['n_genes']}；盒数：{bs['n_cassettes']}；"
                 f"兼容：{bs['n_compatible']}；不兼容：{bs['n_incompatible']}")
        L.append(f"- 2 盒配对（B-R/2 + 2/B-L）内部互补：{bs['internal_2_cassette_pairing_ok']}")
        L.append(f"- 载体所需黏端：B-L 底链 `{bs['vector_required_B_L_bottom']}`，"
                 f"B-R 顶链 `{bs['vector_required_B_R_top']}`；观测骨架提供："
                 f"`{bs['observed_B_L_bottom']}` / `{bs['observed_B_R_top']}`")
        L.append(f"- 与 formal guide 表核对条数：{bs['formal_guides_checked']}")
        L.append(f"- 结论：**{bs['status']}**")
    L.append("\n## 6. 总体判定与边界\n")
    L.append(f"- overall_status：**{result.get('overall_status')}**")
    L.append("- 本核对为设计层/图谱层计算审计，不等同于物理质粒测序；SnapGene 元数据"
             "`ConfirmedExperimentally=0` 时尤其需要湿实验验证。")
    L.append("- 正式 44 基因 / 88 条 guide 与 Phase B 表未做任何修改。")
    report_path = out_dir / "BACKBONE_VERIFICATION_REPORT.md"
    report_path.write_text("\n".join(L) + "\n", encoding="utf-8")
    return summary_path, report_path


# --------------------------------------------------------------------- CLI
def _read_tsv(path):
    with open(path, encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--backbone-dna", required=True,
                    help="SnapGene binary .dna or FASTA backbone file")
    ap.add_argument("--reference-fasta", default=None,
                    help="public reference backbone FASTA (e.g. KR029109.1)")
    ap.add_argument("--build-plan", default=None,
                    help="Phase B build_plan.tsv (2-cassette constructs)")
    ap.add_argument("--guides-tsv", default=None,
                    help="formal guides TSV for build-plan identity check")
    ap.add_argument("--out-dir", required=True,
                    help="local results directory (not committed to main)")
    args = ap.parse_args(argv)

    observed = load_sequence_file(args.backbone_dna)
    ref_seq = None
    if args.reference_fasta:
        ref_seq = parse_fasta_file(args.reference_fasta)["sequence"]
    build_rows = _read_tsv(args.build_plan) if args.build_plan else None
    formal_rows = _read_tsv(args.guides_tsv) if args.guides_tsv else None

    result = audit_backbone(observed, reference_seq=ref_seq,
                            build_plan_rows=build_rows,
                            formal_rows=formal_rows)
    summary_path, report_path = write_report(result, args.out_dir, observed)
    print(f"[backbone_verify] overall_status={result['overall_status']}")
    if "comparison" in result:
        s = result["comparison"]
        print(f"[backbone_verify] length={s['obs_length_bp']} vs ref "
              f"{s['ref_length_bp']} ({s['length_delta_bp']:+d} bp); "
              f"edit_events={s['n_edit_events']}; identity={s['identity_pct']}%")
    print(f"[backbone_verify] summary -> {summary_path}")
    print(f"[backbone_verify] report  -> {report_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
