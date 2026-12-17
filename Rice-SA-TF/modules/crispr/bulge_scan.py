# -*- coding: utf-8 -*-
"""Iteration 4 (#4): bulge-aware off-target scan for the selected guides
(72 baseline + 22 other-family), 1-nt DNA/RNA bulges, both strands,
scored with the CRISPR-Bulge (OrensteinLab) ONNX ensemble.

Coverage (documented honestly):
- DNA bulges at guide slots b>=9 and RNA bulges at b>=8 are covered with
  the same seed-recall guarantee as the normal pipeline: the bulge-shifted
  seed queries are expanded with <=2 mismatches (631 variants each, same
  as off_target.search), on the PAM-proximal 12-nt index (both strands);
- bulges in the PAM-distal half (DNA b<=8, RNA b<=7) are only reachable
  for candidates whose exact seed matches (the full normal screen space);
  listed as a limitation;
- PAM scope: the candidate index only enumerates NGG/CCN sites, so all
  bulge candidates have an NGG PAM (CFD PAM weight 1.0) -- the same NGG
  distribution the CRISPR-Bulge models were trained on;
- sites already present in the normal <=4mm off-target tables are excluded
  (novel bulge risk only); the guide's own on-target frame is excluded;
- scoring: bulge_prob = mean cleavage probability of the 5-fold
  classification c_2 (GRU-Embd) ensemble from OrensteinLab/CRISPR-Bulge
  (MIT license; Sheridan et al., bioRxiv 2023.11.01.565099). cfd_bulge is
  kept as a continuity column (standard CFD mismatch weights on the paired
  positions, bulge skipped, PAM weight included); do NOT compare the two
  scores numerically -- different semantics.

Outputs results/09_crispr/opt/v4_bulge/{bulge_off_targets.tsv,
bulge_summary.tsv, README.txt} (override with --src-dir/--out-dir: read the
guide set from one opt/ version dir, e.g. opt/vfinal, and write next to it).

Usage: python modules/crispr/bulge_scan.py [--src-dir DIR] [--out-dir DIR]
"""
import csv
import gzip
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "modules" / "crispr"))

from cfd import _MM, _PAM, _COMP  # noqa: E402
from crispr_bulge_model import (  # noqa: E402
    aligned_strings, ensemble_probs, ensemble_probs_folds, tokenize_pair,
)
from design_targets import GeneIndex, host_region  # noqa: E402
from off_target import (  # noqa: E402
    _BASE_IDX, _BITS_SEED, OffTargetIndex, _decode,
    _iter_seed_variants,
)
from reference import OUT_DIR, load_genome, load_locus_transcripts, load_transcripts  # noqa: E402

MAX_MM = 4
OPT = OUT_DIR / "opt" / "v4_bulge"


def bulge_queries(guide):
    """Distinct bulge-shifted seed queries (12 nt strings) for one guide.

    exact seed        -> RNA b<=7 / DNA b<=8 candidates (partial, limitation)
    seed[1:] + ins X  -> DNA b=9..20 (extra genomic base at position b-1)
    guide[7:b] del    -> RNA b=8..19 (extra guide base at position b)
    """
    seed = guide[8:20]
    queries = {seed}
    for pos_ins in range(12):
        for x in "ACGT":
            queries.add(seed[1:][:pos_ins] + x + seed[1:][pos_ins:])
    for b in range(8, 20):
        queries.add(guide[7:b] + guide[b + 1:20])
    return queries


def candidate_ordinals(index, guide):
    """Union of candidate ordinals over all bulge-shifted seed queries,
    each expanded with <=2 seed mismatches (same recall as the normal
    pipeline's search screen)."""
    codes = set()
    for q in bulge_queries(guide):
        codes.update(_iter_seed_variants(tuple(_BASE_IDX[c] for c in q)))
    codes = np.unique(np.fromiter(codes, dtype=np.uint64))
    los = np.searchsorted(index.index, codes << _BITS_SEED, side="left")
    his = np.searchsorted(index.index, (codes + 1) << _BITS_SEED, side="left")
    total = int((his - los).sum())
    blocks = np.empty(total, dtype=np.uint64)
    w = 0
    for lo, hi in zip(los.tolist(), his.tolist()):
        if hi > lo:
            blocks[w:w + hi - lo] = index.index[lo:hi]
            w += hi - lo
    return np.unique(blocks[:w])


def scan_guide(index, locus, guide_no, guide, normal,
               self_chrom, self_pos0, scorer):
    """Scan one guide; returns (hits, n_candidates).

    normal: set of (locus, chrom, guide_start_1based, strand) already
    reported by the normal <=4mm tables (excluded here).
    self_chrom/self_pos0: the guide's own on-target frame (0-based).
    scorer: callable(tokens (N,24) int32) -> probs (N,) float32.
    """
    ords = candidate_ordinals(index, guide)
    n_cand = len(ords)
    low = ords & ((1 << _BITS_SEED) - 1)
    ci = (low >> 27).astype(np.int64)
    minus = ((low >> 26) & 1).astype(bool)
    pos = (low & ((1 << 26) - 1)).astype(np.int64)
    g = np.array([_BASE_IDX[c] for c in guide], dtype=np.int8)

    hits, tokens = [], []
    for strand in (0, 1):
        sel = np.nonzero(minus == (strand == 1))[0]
        if not len(sel):
            continue
        for ci_v in np.unique(ci[sel]):
            ssel = sel[ci[sel] == ci_v]
            cname = index.chr_names[ci_v]
            arr = index.coded[cname]
            n = len(arr)
            P = pos[ssel]
            strand_lbl = "+" if strand == 0 else "-"
            if strand == 0:
                valid = (P >= 1) & (P + 23 < n)
            else:
                valid = (P >= 0) & (P + 24 < n)
            P = P[valid]
            if not len(P):
                continue
            # guide-orientation position columns: index j holds position j-1
            # (positions -1..22). Codes 0..3 = ACGT, >3 = N/gap.
            if strand == 0:
                pb = arr[P[:, None] - 1 + np.arange(24)]
            else:
                pb = (3 - arr[P[:, None] + np.arange(24)])[:, ::-1]
            gs = (P + 1 if strand == 0 else P + 4).astype(np.int64)
            # DNA candidates: position -1 (pb col 0) must be a real base --
            # it is paired (b>=1) or the extra bulge base (b=0) either way
            # it appears in the model string.
            dna_ok = pb[:, 0] <= 3
            # identity matrices (True = match)
            I0 = (pb[:, 1:21] == g[None, :])          # guide[q] vs position q
            I1 = (pb[:, 0:20] == g[None, :])          # guide[q] vs position q-1
            I2 = (pb[:, 2:22] == g[None, :])          # guide[q] vs position q+1
            C0 = np.cumsum(I0, axis=1)
            C1 = np.cumsum(I1, axis=1)
            C2 = np.cumsum(I2, axis=1)
            zero = np.zeros(len(P), dtype=np.int64)
            total0 = C0[:, 19]
            for bt in ("DNA", "RNA"):
                for b in range(0, 21 if bt == "DNA" else 20):
                    if bt == "DNA":
                        pref = b - (C1[:, b - 1] if b >= 1 else zero)
                        suf = (20 - b) - (total0 - (C0[:, b - 1] if b >= 1 else zero))
                        mm = pref + suf
                        ok = (mm <= MAX_MM) & dna_ok
                    else:
                        pref = b - (C2[:, b - 1] if b >= 1 else zero)
                        suf = (19 - b) - (total0 - C0[:, b])
                        mm = pref + suf
                        ok = mm <= MAX_MM
                    idxs = np.nonzero(ok)[0]
                    for i in idxs:
                        i = int(i)
                        gsv = int(gs[i])
                        if cname == self_chrom and gsv == self_pos0 + 1:
                            continue
                        if (locus, cname, gsv, strand_lbl) in normal:
                            continue
                        pam3 = _decode(pb[i, 21:24])
                        # scalar CFD on paired positions (bulge skipped),
                        # multiplication order identical to cfd_score
                        score = _PAM.get(pam3[1:3], 0.0)
                        mm_check = 0
                        fail = False
                        for q in range(20):
                            if bt == "DNA":
                                col = q if q < b else q + 1
                            else:
                                if q == b:
                                    continue
                                col = q + 2 if q < b else q + 1
                            oc = int(pb[i, col])
                            if oc > 3:
                                fail = True
                                break
                            if guide[q] == "ACGT"[oc]:
                                continue
                            key = ("r" + guide[q].replace("T", "U") + ":d"
                                   + _COMP["ACGT"[oc]] + "," + str(q + 1))
                            wmm = _MM.get(key)
                            if wmm is None:
                                fail = True
                                break
                            mm_check += 1
                            score *= wmm
                        if fail:
                            continue
                        # aligned strings for the model
                        if bt == "DNA":
                            off_proto = _decode(pb[i, 0:21])      # positions -1..19
                        else:
                            off_proto = (_decode(pb[i, 2:b + 2]) + "-"
                                         + _decode(pb[i, b + 2:21]))
                        g_str, t_str = aligned_strings(guide, off_proto, pam3, bt, b)
                        hits.append({
                            "candidate": locus, "guide_no": guide_no,
                            "protospacer": guide, "bulge_type": bt,
                            "bulge_pos": b,
                            "off_chrom": cname, "off_guide_start": gsv,
                            "off_guide_end": gsv + 19,
                            "off_strand": strand_lbl,
                            "off_pam": pam3,
                            "mismatches": mm_check,
                            "cfd_bulge": round(score, 4),
                            "host_locus": None, "host_region": None,
                            "_ord": i,
                        })
                        tokens.append(tokenize_pair(g_str, t_str))
    if hits:
        folds = ensemble_probs_folds(np.asarray(tokens, dtype=np.int32))
        probs = folds.mean(axis=0)
        fmin = folds.min(axis=0)
        fmax = folds.max(axis=0)
        for h, p, lo, hi in zip(hits, probs, fmin, fmax):
            h["bulge_prob"] = round(float(p), 4)
            h["fold_min"] = round(float(lo), 4)
            h["fold_max"] = round(float(hi), 4)
    # dedup: one row per (bulge_type, chrom, frame start, strand)
    ded = {}
    for h in hits:
        k = (h["bulge_type"], h["off_chrom"], h["off_guide_start"],
             h["off_strand"])
        cur = ded.get(k)
        if cur is None or (h["bulge_prob"], h["cfd_bulge"]) > \
                (cur["bulge_prob"], cur["cfd_bulge"]):
            ded[k] = h
    hits = sorted(ded.values(), key=lambda h: (-h["bulge_prob"], -h["cfd_bulge"]))
    return hits, n_cand


def main():
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--src-dir", default=None,
                    help="opt version dir with guides_selected.tsv + "
                         "off_targets_selected.tsv.gz (default: baseline pair)")
    ap.add_argument("--out-dir", default=None,
                    help="output dir (default: src dir if --src-dir, else v4 dir)")
    args = ap.parse_args()
    out = Path(args.out_dir) if args.out_dir else (
        Path(args.src_dir) if args.src_dir else OPT)

    print("[bulge_scan] loading inputs ...", flush=True)
    tx_all = load_transcripts()
    by_locus = load_locus_transcripts(tx_all)
    gene_ix = GeneIndex(tx_all)
    chroms = sorted({t.chrom for t in tx_all.values()})
    genome = load_genome(chroms)
    index = OffTargetIndex(genome)
    print(f"[bulge_scan] index: {len(index.index):,} sites", flush=True)

    if args.src_dir:
        src = Path(args.src_dir)
        guide_paths = [src / "guides_selected.tsv"]
        off_paths = [src / "off_targets_selected.tsv.gz"]
    else:
        guide_paths = [OUT_DIR / "guides_selected.tsv",
                       OUT_DIR / "other_family_high_assoc" / "phaseA" / "guides_selected.tsv"]
        off_paths = [OUT_DIR / "off_targets_selected.tsv.gz",
                     OUT_DIR / "other_family_high_assoc" / "phaseA" / "off_targets_selected.tsv.gz"]

    guides = []
    for p in guide_paths:
        with open(p, encoding="utf-8") as fh:
            guides.extend(csv.DictReader(fh, delimiter="\t"))
    print(f"[bulge_scan] {len(guides)} guides (src={args.src_dir or 'baseline'})",
          flush=True)

    normal = set()
    for p in off_paths:
        with gzip.open(p, "rt", encoding="utf-8") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                normal.add((r["candidate"], r["off_chrom"],
                            int(r["off_guide_start"]), r["off_strand"]))

    out_rows, sum_rows = [], []
    for gi, g in enumerate(guides, 1):
        locus, guide = g["candidate"], g["protospacer"]
        gid = f"{locus} g{g['guide_no']}"
        hits, n_cand = scan_guide(
            index, locus, g["guide_no"], guide, normal,
            g["chrom"], int(g["guide_start"]) - 1, ensemble_probs)
        for h in hits:
            host = gene_ix.host(h["off_chrom"], h["off_guide_start"])
            h["host_locus"] = host
            h["host_region"] = host_region(by_locus, host,
                                           h["off_guide_start"]) if host else "intergenic"
            h.pop("_ord", None)
        out_rows.extend(hits)
        dna = [h for h in hits if h["bulge_type"] == "DNA"]
        rna = [h for h in hits if h["bulge_type"] == "RNA"]
        sum_rows.append({
            "candidate": locus, "guide_no": g["guide_no"], "n_candidates": n_cand,
            "n_novel_dna": len(dna), "n_novel_rna": len(rna),
            "max_cfd_dna": max((h["cfd_bulge"] for h in dna), default=0.0),
            "max_cfd_rna": max((h["cfd_bulge"] for h in rna), default=0.0),
            "max_prob_dna": max((h["bulge_prob"] for h in dna), default=0.0),
            "max_prob_rna": max((h["bulge_prob"] for h in rna), default=0.0),
        })
        print(f"[bulge_scan] {gi}/{len(guides)} {gid}: cand={n_cand} "
              f"novel DNA={len(dna)} RNA={len(rna)}", flush=True)

    out.mkdir(parents=True, exist_ok=True)
    cols = ["candidate", "guide_no", "protospacer", "bulge_type", "bulge_pos",
            "off_chrom", "off_guide_start", "off_guide_end", "off_strand",
            "off_pam", "mismatches", "cfd_bulge", "bulge_prob",
            "fold_min", "fold_max", "host_locus", "host_region"]
    with open(out / "bulge_off_targets.tsv", "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t")
        w.writeheader()
        w.writerows(out_rows)
    with open(out / "bulge_summary.tsv", "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, ["candidate", "guide_no", "n_candidates",
                                "n_novel_dna", "n_novel_rna", "max_cfd_dna",
                                "max_cfd_rna", "max_prob_dna", "max_prob_rna"],
                           delimiter="\t")
        w.writeheader()
        w.writerows(sum_rows)
    # the version dir's own README.txt belongs to the iteration note
    # (design_iterations); derived layers use prefixed names in src-dir mode
    readme_name = "README_bulge.txt" if args.src_dir else "README.txt"
    with open(out / readme_name, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(f"guide 来源: {args.src_dir or 'baseline（results/09_crispr + other_family phaseA）'}\n")
        fh.write("迭代4（#4 bulge 脱靶扫描，v4 = CRISPR-Bulge 模型打分版）说明\n")
        fh.write("模型: OrensteinLab/CRISPR-Bulge 5折 classification c_2 (GRU-Embd)\n")
        fh.write("      ensemble 均值 = bulge_prob (切割概率, 0-1);\n")
        fh.write("      Sheridan et al., bioRxiv 2023.11.01.565099, MIT License;\n")
        fh.write("      h5->ONNX 校验 max|d|<=1e-5 (convert_crisprbulge_onnx.py)\n")
        fh.write("覆盖: DNA bulge b>=9 / RNA bulge b>=8 种子变体检索(每查询 <=2 种子\n")
        fh.write("      错配展开, 与常规管线召回口径一致, 两链, NGG PAM);\n")
        fh.write("      PAM 远端半区 (DNA b<=8 / RNA b<=7) 仅限 exact-seed 候选 -- 限制\n")
        fh.write("对齐: 基准 23 字符 (20nt+NGG); DNA bulge=guide 侧插 '-',\n")
        fh.write("      RNA bulge=off-target 侧 '-'; 左侧 '-' 补齐至 24\n")
        fh.write("打分: bulge_prob=模型 ensemble 均值(主指标); cfd_bulge=标准 CFD\n")
        fh.write("      错配权重(bulge 位点跳过)xPAM 权重(连续性列); 两者口径不同,\n")
        fh.write("      勿直接数值比较; cfd_bulge=0 表示 CFD 权重表缺键, 行仍保留\n")
        fh.write("剔除: 普通 <=4mm 表已报告位点; guide 自身 on-target 框架;\n")
        fh.write("      position -1 含 N 的 DNA 候选 (无法进入模型字符串)\n")
    print(f"[bulge_scan] done: {len(out_rows)} novel sites -> {out}")


if __name__ == "__main__":
    main()
