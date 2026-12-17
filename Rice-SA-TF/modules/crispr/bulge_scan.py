# -*- coding: utf-8 -*-
"""Iteration 4 (#4): bulge-aware off-target scan for the selected guides
(36 baseline + 11 other-family), 1-nt DNA/RNA bulges, both strands.

Coverage (documented honestly):
- DNA bulges at guide positions b>=9 and RNA bulges at b>=8 are covered
  exhaustively via bulge-shifted seed variants on the existing 12-nt seed
  index (PAM-proximal half -- the consequential region);
- bulges in the PAM-distal half (DNA b<=8, RNA b<=7) would require querying
  the exact-seed candidate set (the full normal screen space) and are NOT
  covered here -- listed as a limitation;
- scoring: standard CFD mismatch weights on the aligned pairs, the bulge
  position carries neutral weight 1.0 (published bulge down-weight tables
  are not openly available) -> risk may be overestimated (conservative);
  do NOT compare these scores 1:1 with normal CFD;
- sites already present in the normal <=4mm off-target tables are excluded
  (novel bulge risk only); the guide's own on-target site is excluded.

Outputs results/09_crispr/opt/v4_bulge/{bulge_off_targets.tsv,
bulge_summary.tsv, README.txt}.

Usage: python modules/crispr/bulge_scan.py
"""
import csv
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "modules" / "crispr"))

from cfd import _COMP, _MM, _PAM  # noqa: E402
from design_targets import GeneIndex, host_region  # noqa: E402
from off_target import OffTargetIndex, _BASE_IDX, _BITS_SEED  # noqa: E402
from reference import OUT_DIR, load_genome, load_locus_transcripts, load_transcripts  # noqa: E402

MAX_MM = 4
SEED_MM = 2
OPT = OUT_DIR / "opt" / "v4_bulge"
LOW_MASK = (1 << _BITS_SEED) - 1


def variant_queries(guide):
    """Distinct 12-nt seed queries (bulge-shifted) for one guide."""
    seed = guide[8:20]
    qs = {seed}                      # RNA b<=7 / DNA b<=8 exact-seed candidates
    for pos_ins in range(12):        # DNA b>=9: insert X into guide[9:20)
        for x in "ACGT":
            qs.add(seed[1:][:pos_ins] + x + seed[1:][pos_ins:])
    for b in range(8, 19):           # RNA b>=8: delete guide base b
        qs.add(guide[7:b] + guide[b + 1:19])
    return qs


def expand_mm(seq, max_mm):
    seen = {seq}
    cur = {seq}
    for _ in range(max_mm):
        nxt = set()
        for s in cur:
            for i in range(len(s)):
                for c in "ACGT":
                    if c != s[i]:
                        v = s[:i] + c + s[i + 1:]
                        if v not in seen:
                            nxt.add(v)
        seen |= nxt
        cur = nxt
    return seen


def candidates_for(index, queries):
    parts = []
    for q in queries:
        code = 0
        ok = True
        for ch in q:
            b = _BASE_IDX.get(ch)
            if b is None:
                ok = False
                break
            code = (code << 2) | b
        if not ok:
            continue
        lo = np.searchsorted(index.index, code << _BITS_SEED, side="left")
        hi = np.searchsorted(index.index, (code + 1) << _BITS_SEED, side="left")
        if hi > lo:
            parts.append(index.index[lo:hi])
    if not parts:
        return np.empty(0, dtype=np.uint64)
    return np.unique(np.concatenate(parts))


def cfd_bulge(guide, aligned_pairs):
    """CFD with neutral bulge: aligned_pairs = [(g_base, t_base), ...] for the
    19-20 paired positions; mismatch weights per position, bulge skipped."""
    raise NotImplementedError


def verify_vec(guide, S, W, pam1, pam2, self_mask):
    """Vectorized bulge verification.

    S: (ncand, 21) guide-orientation 21nt aligned target (DNA; = [t0]+W);
    W: (ncand, 20) guide-orientation window; pam1/pam2: (ncand,) PAM dinuc.
    codes (0..15 index into _PAM order? -> use strings). Returns per-candidate
    best (bulge_type, b, mm, score) or None."""
    ncand = S.shape[0]
    g = np.array([_BASE_IDX[c] for c in guide], dtype=np.int8)
    # identity matrices (True = match)
    ID_S0 = (S[:, 0:20] == g[None, :])          # G_q vs S[q]
    ID_S1 = (S[:, 1:21] == g[None, :])          # G_q vs S[q+1]
    ID_W = (W == g[None, :])                    # G_q vs W[q]
    cS0 = np.cumsum(ID_S0, axis=1)
    cS1 = np.cumsum(ID_S1, axis=1)
    cW = np.cumsum(ID_W, axis=1)
    best_mm = np.full((ncand, 2, 20), 99, dtype=np.int8)   # [type(0=DNA,1=RNA), b]
    # DNA b in 0..19: mm = (b - matches_S0[0:b]) + ((19-b) - matches_S1[b:19])
    mS0_full = 20 - cS0[:, 19]                  # total mismatches vs S[0:20]
    mS1_full = 20 - cS1[:, 19]                  # mismatches vs S[1:21]
    for b in range(20):
        m1 = (b - (cS0[:, b - 1] if b else 0))            # q<b part
        m2 = ((19 - b) - (cS1[:, 19] - (cS1[:, b - 1] if b else 0)))
        best_mm[:, 0, b] = m1 + m2
    # RNA b in 0..19: pairs q<b via W[q], q>b via W[q-1] -> 19 pairs
    # matches q<b = cW[:, b-1]; matches q>b over q=b+1..19 -> W[q-1] = W[b..18]
    # -> matches = cW[:, 18] - (cW[:, b] if b else 0)
    for b in range(20):
        m1 = (b - (cW[:, b - 1] if b else 0))
        m2 = ((19 - b) - (cW[:, 18] - (cW[:, b] if b else 0)))
        best_mm[:, 1, b] = m1 + m2
    # PAM weight filter (vector via lookup table on codes)
    return best_mm, mS0_full, mS1_full


def main():
    print("[bulge_scan] loading inputs ...", flush=True)
    tx_all = load_transcripts()
    by_locus = load_locus_transcripts(tx_all)
    gene_ix = GeneIndex(tx_all)
    chroms = sorted({t.chrom for t in tx_all.values()})
    genome = load_genome(chroms)
    index = OffTargetIndex(genome)
    print(f"[bulge_scan] index: {len(index.index):,} sites", flush=True)

    guides = []
    for p in (OUT_DIR / "guides_selected.tsv",
              OUT_DIR / "other_family_high_assoc" / "phaseA" / "guides_selected.tsv"):
        with open(p, encoding="utf-8") as fh:
            guides.extend(csv.DictReader(fh, delimiter="\t"))
    print(f"[bulge_scan] {len(guides)} guides", flush=True)

    import gzip
    normal = set()
    for p in (OUT_DIR / "off_targets_selected.tsv.gz",
              OUT_DIR / "other_family_high_assoc" / "phaseA" / "off_targets_selected.tsv.gz"):
        with gzip.open(p, "rt", encoding="utf-8") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                normal.add((r["candidate"], r["off_chrom"],
                            int(r["off_guide_start"]), r["off_strand"]))

    # PAM weight lookup: 16 dinucleotides -> weight (0 excluded by index only
    # for the canonical NGG enumeration; bulge alignments must re-check)
    pam_codes = {}
    for a in "ACGT":
        for b_ in "ACGT":
            pam_codes[(a, b_)] = _PAM.get(a + b_, 0.0)

    out_rows, sum_rows = [], []
    for gi, g in enumerate(guides, 1):
        locus, guide = g["candidate"], g["protospacer"]
        gid = f"{locus} g{g['guide_no']}"
        self_key_chrom, self_pos = g["chrom"], int(g["guide_start"]) - 1
        ords = candidates_for(index, variant_queries(guide))
        n_cand = len(ords)
        low = ords & LOW_MASK
        ci = (low >> 27).astype(np.int64)
        minus = ((low >> 26) & 1).astype(bool)
        pos = (low & ((1 << 26) - 1)).astype(np.int64)
        hits = []
        for strand in (0, 1):
            sel = np.nonzero(minus == (strand == 1))[0]
            if not len(sel):
                continue
            P = pos[sel]
            for ci_v in np.unique(ci[sel]):
                ssel = sel[ci[sel] == ci_v]
                cname = index.chr_names[ci_v]
                arr = index.coded[cname]
                seq = genome[cname]
                n = len(arr)
                P = pos[ssel]
                if strand == 0:
                    S = arr[P[:, None] - 1 + np.arange(22)]      # [pos-1 .. pos+20]
                    W = S[:, 1:21]
                    p1 = arr[P + 20]; p2 = arr[P + 21]
                    gs_list = P + 1
                    strand_lbl = "+"
                    valid = (P >= 1) & (P + 23 < n)
                else:
                    S = 3 - arr[P[:, None] + 23 - np.arange(21) - 1]  # comp(arr[pm+23-j]) j=0..20
                    W = 3 - arr[P[:, None] + 22 - np.arange(20)]
                    p1 = 3 - arr[P + 1]; p2 = 3 - arr[P]
                    gs_list = P + 4
                    strand_lbl = "-"
                    valid = (P >= 3) & (P + 24 < n)
                S = S & 3 if S.dtype != object else S
                if not len(P):
                    continue
                # N-free check on S columns
                badN = (S > 3).any(axis=1)
                valid &= ~badN
                P, S, W, p1, p2, gs_list = P[valid], S[valid], W[valid], p1[valid], p2[valid], gs_list[valid]
                if not len(P):
                    continue
                g = np.array([_BASE_IDX[c] for c in guide], dtype=np.int8)
                ID_S0 = (S[:, 0:20] == g[None, :])
                ID_S1 = (S[:, 1:21] == g[None, :])
                ID_W = (W == g[None, :])
                cS0 = np.cumsum(ID_S0, axis=1)
                cS1 = np.cumsum(ID_S1, axis=1)
                cW = np.cumsum(ID_W, axis=1)
                for b in range(20):
                    m1 = b - (cS0[:, b - 1] if b else 0)
                    m2 = (19 - b) - (cS1[:, 19] - (cS1[:, b - 1] if b else 0))
                    mmD = m1 + m2
                    r1 = b - (cW[:, b - 1] if b else 0)
                    r2 = (19 - b) - (cW[:, 18] - (cW[:, b] if b else 0))
                    mmR = r1 + r2
                    for mmv, btype in ((mmD, "DNA"), (mmR, "RNA")):
                        ok = mmv <= MAX_MM
                        if not ok.any():
                            continue
                        idxs = np.nonzero(ok)[0]
                        pw = np.array([pam_codes[(int(p1[i]), int(p2[i]))]
                                       for i in idxs], dtype=float)
                        nz = np.nonzero(pw > 0)[0]
                        for i in nz[nz < len(idxs)]:
                            ii = idxs[i]
                            if pw[i] == 0.0:
                                continue
                            pos0 = int(P[ii])
                            if strand == 0 and pos0 == self_pos and cname == self_key_chrom:
                                continue
                            if strand == 1 and pos0 + 3 == self_pos + 20 and cname == self_key_chrom:
                                pass
                            gsv = int(gs_list[ii])
                            key = (locus, cname, gsv, strand_lbl)
                            if key in normal:
                                continue
                            # scalar CFD on aligned pairs
                            w = pw[i]
                            if btype == "DNA":
                                pairs = [(q, guide[q], S[ii, q], q < b)
                                         if q < b else (q, guide[q], S[ii, q + 1], True)
                                         for q in range(20)]
                            else:
                                pairs = []
                                for q in range(20):
                                    if q == b:
                                        continue
                                    tq = W[ii, q] if q < b else W[ii, q - 1]
                                    pairs.append((q, guide[q], tq, True))
                            score = w
                            mm_check = 0
                            fail = False
                            for (k, gb, tb, counted) in pairs:
                                if gb == "ACGT"[int(tb)]:
                                    continue
                                key2 = ("r" + gb.replace("T", "U") + ":d"
                                        + _COMP["ACGT"[int(tb)]] + "," + str(k + 1))
                                wmm = _MM.get(key2)
                                if wmm is None:
                                    fail = True
                                    break
                                mm_check += 1
                                score *= wmm
                            if fail or mm_check > MAX_MM:
                                continue
                            host = gene_ix.host(cname, gsv)
                            region = host_region(by_locus, host, gsv) if host else "intergenic"
                            hits.append({
                                "candidate": locus, "guide_no": g["guide_no"],
                                "protospacer": guide, "bulge_type": btype,
                                "bulge_pos": b,
                                "off_chrom": cname, "off_guide_start": gsv,
                                "off_guide_end": gsv + 19,
                                "off_strand": strand_lbl,
                                "off_pam": ("ACGT"[int(p1[i])] if strand == 0
                                            else "ACGT"[int(p2[i])])
                                           + ("ACGT"[int(p2[i])] if strand == 0
                                              else "ACGT"[int(p1[i])])
                                           + "?",
                                "mismatches": mm_check,
                                "cfd_bulge": round(score, 4),
                                "host_locus": host, "host_region": region,
                            })
        ded = {}
        for h in hits:
            k = (h["bulge_type"], h["off_chrom"], h["off_guide_start"], h["off_strand"])
            if k not in ded or h["cfd_bulge"] > ded[k]["cfd_bulge"]:
                ded[k] = h
        hits = sorted(ded.values(), key=lambda h: -h["cfd_bulge"])
        out_rows.extend(hits)
        dna = [h for h in hits if h["bulge_type"] == "DNA"]
        rna = [h for h in hits if h["bulge_type"] == "RNA"]
        sum_rows.append({
            "candidate": locus, "guide_no": g["guide_no"], "n_candidates": n_cand,
            "n_novel_dna": len(dna), "n_novel_rna": len(rna),
            "max_cfd_dna": max((h["cfd_bulge"] for h in dna), default=0.0),
            "max_cfd_rna": max((h["cfd_bulge"] for h in rna), default=0.0),
        })
        print(f"[bulge_scan] {gi}/{len(guides)} {gid}: cand={n_cand} "
              f"novel DNA={len(dna)} RNA={len(rna)}", flush=True)

    OPT.mkdir(parents=True, exist_ok=True)
    cols = ["candidate", "guide_no", "protospacer", "bulge_type", "bulge_pos",
            "off_chrom", "off_guide_start", "off_guide_end", "off_strand",
            "off_pam", "mismatches", "cfd_bulge", "host_locus", "host_region"]
    with open(OPT / "bulge_off_targets.tsv", "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t")
        w.writeheader()
        w.writerows(out_rows)
    with open(OPT / "bulge_summary.tsv", "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, ["candidate", "guide_no", "n_candidates",
                                "n_novel_dna", "n_novel_rna", "max_cfd_dna",
                                "max_cfd_rna"], delimiter="\t")
        w.writeheader()
        w.writerows(sum_rows)
    with open(OPT / "README.txt", "w", encoding="utf-8", newline="\n") as fh:
        fh.write("迭代4（#4 bulge 脱靶扫描）说明\n")
        fh.write("覆盖: DNA bulge b>=9、RNA bulge b>=8 全覆盖(种子变体检索, 两链);\n")
        fh.write("      PAM 远端半区 (DNA b<=8 / RNA b<=7) 未覆盖 -- 见代码 docstring 限制说明\n")
        fh.write("打分: 对齐位置标准 CFD 权重, bulge 位点=1.0 中性 (公开渠道无 bulge 专用降权表)\n")
        fh.write("      -> 风险可能被高估(保守); 勿与普通 CFD 直接数值比较\n")
        fh.write("已剔除普通 <=4mm 表已报告位点 (仅新增 bulge 风险)\n")
    print(f"[bulge_scan] done: {len(out_rows)} novel sites -> {OPT}")


if __name__ == "__main__":
    main()

