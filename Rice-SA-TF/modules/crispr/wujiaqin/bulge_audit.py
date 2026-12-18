# -*- coding: utf-8 -*-
"""Bulge off-target audit for the iteration-4 guide set.

Runs the bulge-aware scanner (modules/crispr/bulge_off_target.py) on all 72
guides in results/09_crispr/iteration4/guides_selected.tsv and writes the
audit tables to results/09_crispr/iteration4/bulge_audit/.

Outputs
-------
bulge_guide_summary.tsv        one row per guide (72): hit counts, maximum
                               bCFD, detail of the top bulge hit, verdict
bulge_offtargets_top.tsv.gz    top 30 bulge hits per guide by bCFD
bulge_delivery_check.tsv       one row per ordered cassette (40): guide,
                               vector, max bCFD, verdict, top hit detail
bulge_class_stats.tsv          aggregate counts per bulge class
osbzip60_loc06_check.tsv       OsbZIP60 (LOC_Os07g44950) guides checked
                               directly against the LOC_Os06g01320 locus
                               (whole gene + 2 kb flanks, both strands,
                               canonical NGG, mismatches up to 8)

Usage: python modules/crispr/bulge_audit.py [--workers 12] [--limit N] [--iteration 4]
"""
import argparse
import csv
import gzip
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "modules" / "crispr"))

from bulge_off_target import BulgeScanner, decode, encode, _BASE_IDX  # noqa: E402
from reference import load_genome  # noqa: E402

ITER = ROOT / "results" / "09_crispr" / "iteration4"
OUT = ITER / "bulge_audit"
GUIDE_FILES = [
    (ITER / "guides_selected.tsv", "main"),
    (ITER / "other_family_high_assoc" / "phaseA" / "guides_selected.tsv",
     "other_family_phaseA"),
]
PLAN_FILES = [
    ITER / "coknock_4cassette" / "vector_plan.tsv",
    ITER / "high_assoc_2cassette" / "vector_plan.tsv",
    ITER / "other_family_high_assoc" / "vector_plan.tsv",
]
GATE = 0.6          # same hard threshold as the existing CFD off-target gate
WATCH = 0.3
LOC06 = ("Chr6", 195018, 208583)   # LOC_Os06g01320 gene span (1-based)

SUMMARY_COLS = [
    "candidate", "family", "symbol", "source", "guide_no", "protospacer",
    "pam", "chrom", "guide_start", "guide_end", "strand", "in_delivery",
    "vector_ids", "baseline_max_cfd", "baseline_rs2",
    "n_bulge_sites", "n_sites_gt06", "n_sites_ge03", "n_bulge_only_gt06",
    "n_mm0_sites",
    "max_bcfd", "max_bcfd_type", "max_bcfd_size", "max_bcfd_pos",
    "max_bcfd_base", "max_bcfd_mismatches", "max_bcfd_mismatch_desc",
    "max_bcfd_chrom", "max_bcfd_site_start", "max_bcfd_site_end",
    "max_bcfd_strand", "max_bcfd_pam", "max_bcfd_off_protospacer",
    "verdict",
]
TOP_COLS = [
    "candidate", "family", "symbol", "guide_no", "protospacer",
    "in_delivery", "vector_ids", "bulge_type", "bulge_size", "bulge_pos",
    "bulge_base", "mismatches", "mismatch_desc", "total_edits", "chrom",
    "site_start", "site_end", "strand", "pam", "off_protospacer", "bcfd",
]
DELIVERY_COLS = [
    "vector_id", "vector_name", "cassette_no", "promoter", "candidate",
    "symbol", "guide_no", "protospacer", "max_bcfd", "n_sites_gt06",
    "verdict", "top_bulge_type", "top_bulge_size", "top_bulge_pos",
    "top_bulge_base", "top_mismatches", "top_mismatch_desc",
    "top_site", "top_pam", "top_off_protospacer",
]


def read_tsv(path):
    with open(path, encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def write_tsv(path, cols, rows):
    with open(path, "w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t",
                           extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def target_interval(row):
    gs, ge = int(row["guide_start"]), int(row["guide_end"])
    if row["strand"] == "+":
        return {"chrom": row["chrom"], "start": gs, "end": ge + 3}
    return {"chrom": row["chrom"], "start": gs - 3, "end": ge}


def delivery_map():
    """(candidate, guide_no) -> ['SG01#1', ...] from the 3 vector plans."""
    out = {}
    for f in PLAN_FILES:
        for r in read_tsv(f):
            key = (r["candidate"], str(int(r["gene_guide_no"])))
            tag = f"{r['vector_id']}#{r['cassette_no']}"
            out.setdefault(key, []).append(tag)
    return out


def scan_region_bruteforce(scanner, guide, chrom, lo, hi, flank=2000,
                           max_mm=8):
    """Best bulge alignments of one guide inside a genomic interval.

    Brute-force over every canonical NGG PAM in [lo-flank, hi+flank] on both
    strands (small region), keeping per (class, site) the best alignment;
    returns hits with <= max_mm aligned mismatches sorted by bCFD desc.
    """
    g = [ _BASE_IDX[c] for c in guide ]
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


def main():
    global ITER, OUT, GUIDE_FILES, PLAN_FILES
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=12)
    ap.add_argument("--limit", type=int, default=0)
    ap.add_argument("--iteration", type=int, default=4)
    args = ap.parse_args()
    ITER = ROOT / "results" / "09_crispr" / f"iteration{args.iteration}"
    OUT = ITER / "bulge_audit"
    GUIDE_FILES = [
        (ITER / "guides_selected.tsv", "main"),
        (ITER / "other_family_high_assoc" / "phaseA" / "guides_selected.tsv",
         "other_family_phaseA"),
    ]
    PLAN_FILES = [
        ITER / "coknock_4cassette" / "vector_plan.tsv",
        ITER / "high_assoc_2cassette" / "vector_plan.tsv",
        ITER / "other_family_high_assoc" / "vector_plan.tsv",
    ]
    t0 = time.time()
    OUT.mkdir(parents=True, exist_ok=True)
    guides = []
    for f, src in GUIDE_FILES:
        for r in read_tsv(f):
            r["source"] = src
            guides.append(r)
    if args.limit:
        guides = guides[:args.limit]
    dmap = delivery_map()
    scanner = BulgeScanner(max_mm=4, max_bulge=2)
    for c in scanner.chr_names:
        scanner.valid25(c)
    print(f"[init] {len(guides)} guides, {args.workers} workers, "
          f"{round(time.time() - t0, 1)} s", flush=True)

    def work(row):
        t = time.time()
        hits = scanner.scan_guide(row["protospacer"],
                                  target=target_interval(row))
        return row, hits, time.time() - t

    results = []
    with ThreadPoolExecutor(max_workers=args.workers) as ex:
        futs = [ex.submit(work, r) for r in guides]
        for i, f in enumerate(futs, 1):
            row, hits, dt = f.result()
            results.append((row, hits))
            top = hits[0]["bcfd"] if hits else 0.0
            print(f"[{i:2d}/{len(guides)}] {row['candidate']} g{row['guide_no']}"
                  f" hits={len(hits)} max_bcfd={top} {round(dt, 1)}s",
                  flush=True)

    summary_rows, top_rows = [], []
    class_rows = {"RNA_1": [], "DNA_1": [], "RNA_2": [], "DNA_2": []}
    class_guides = {"RNA_1": set(), "DNA_1": set(), "RNA_2": set(),
                    "DNA_2": set()}
    by_key = {}
    for row, hits in results:
        key = (row["candidate"], str(int(row["guide_no"])))
        tags = dmap.get(key, [])
        in_del = "yes" if tags else "no"
        by_key[key] = (row, hits, tags)
        max_h = hits[0] if hits else None
        n_gt06 = sum(1 for h in hits if h["bcfd"] > GATE)
        n_ge03 = sum(1 for h in hits if h["bcfd"] >= WATCH)
        n_only = sum(1 for h in hits
                     if h["bcfd"] > GATE and h["mismatches"] == 0)
        n_mm0 = sum(1 for h in hits if h["mismatches"] == 0)
        verdict = ("fail_bulge_gate" if max_h and max_h["bcfd"] > GATE
                   else ("watch" if max_h and max_h["bcfd"] >= WATCH
                         else "pass"))
        sr = {
            "candidate": row["candidate"], "family": row["family"],
            "symbol": row["symbol"], "source": row["source"],
            "guide_no": row["guide_no"],
            "protospacer": row["protospacer"], "pam": row["pam"],
            "chrom": row["chrom"], "guide_start": row["guide_start"],
            "guide_end": row["guide_end"], "strand": row["strand"],
            "in_delivery": in_del, "vector_ids": ",".join(tags),
            "baseline_max_cfd": row["off_max_cfd"],
            "baseline_rs2": row["rs2"],
            "n_bulge_sites": len(hits), "n_sites_gt06": n_gt06,
            "n_sites_ge03": n_ge03, "n_bulge_only_gt06": n_only,
            "n_mm0_sites": n_mm0,
            "max_bcfd": max_h["bcfd"] if max_h else 0.0,
            "verdict": verdict,
        }
        if max_h:
            sr.update({
                "max_bcfd_type": max_h["bulge_type"],
                "max_bcfd_size": max_h["bulge_size"],
                "max_bcfd_pos": max_h["bulge_pos"],
                "max_bcfd_base": max_h["bulge_base"],
                "max_bcfd_mismatches": max_h["mismatches"],
                "max_bcfd_mismatch_desc": max_h["mismatch_desc"],
                "max_bcfd_chrom": max_h["chrom"],
                "max_bcfd_site_start": max_h["site_start"],
                "max_bcfd_site_end": max_h["site_end"],
                "max_bcfd_strand": max_h["strand"],
                "max_bcfd_pam": max_h["pam"],
                "max_bcfd_off_protospacer": max_h["off_protospacer"],
            })
        summary_rows.append(sr)
        for h in hits[:30]:
            tr = {k: row.get(k, "") for k in
                  ("candidate", "family", "symbol", "guide_no",
                   "protospacer")}
            tr.update({"in_delivery": in_del, "vector_ids": ",".join(tags)})
            for k in TOP_COLS:
                if k in h:
                    tr[k] = h[k]
            top_rows.append(tr)
        for h in hits:
            ck = f"{h['bulge_type']}_{h['bulge_size']}"
            class_rows[ck].append(h)
            class_guides[ck].add(key)

    write_tsv(OUT / "bulge_guide_summary.tsv", SUMMARY_COLS, summary_rows)
    with gzip.open(OUT / "bulge_offtargets_top.tsv.gz", "wt",
                   encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=TOP_COLS, delimiter="\t",
                           extrasaction="ignore")
        w.writeheader()
        w.writerows(top_rows)

    deliv_rows = []
    for f in PLAN_FILES:
        for r in read_tsv(f):
            key = (r["candidate"], str(int(r["gene_guide_no"])))
            if key not in by_key:
                continue
            grow, hits, tags = by_key[key]
            mh = hits[0] if hits else None
            dr = {
                "vector_id": r["vector_id"],
                "vector_name": r["vector_name"],
                "cassette_no": r["cassette_no"],
                "promoter": r["promoter"],
                "candidate": r["candidate"],
                "symbol": r["symbol"],
                "guide_no": r["gene_guide_no"],
                "protospacer": r["protospacer"],
                "max_bcfd": mh["bcfd"] if mh else 0.0,
                "n_sites_gt06": sum(1 for h in hits if h["bcfd"] > GATE),
                "verdict": ("fail_bulge_gate" if mh and mh["bcfd"] > GATE
                            else ("watch" if mh and mh["bcfd"] >= WATCH
                                  else "pass")),
            }
            if mh:
                dr.update({
                    "top_bulge_type": mh["bulge_type"],
                    "top_bulge_size": mh["bulge_size"],
                    "top_bulge_pos": mh["bulge_pos"],
                    "top_bulge_base": mh["bulge_base"],
                    "top_mismatches": mh["mismatches"],
                    "top_mismatch_desc": mh["mismatch_desc"],
                    "top_site": f"{mh['chrom']}:{mh['site_start']}-{mh['site_end']}({mh['strand']})",
                    "top_pam": mh["pam"],
                    "top_off_protospacer": mh["off_protospacer"],
                })
            deliv_rows.append(dr)
    write_tsv(OUT / "bulge_delivery_check.tsv", DELIVERY_COLS, deliv_rows)

    cstats = []
    for ck in ("RNA_1", "DNA_1", "RNA_2", "DNA_2"):
        hs = class_rows[ck]
        cstats.append({
            "class": ck,
            "total_sites": len(hs),
            "guides_with_sites": len(class_guides[ck]),
            "max_bcfd": max((h["bcfd"] for h in hs), default=0.0),
            "sites_gt06": sum(1 for h in hs if h["bcfd"] > GATE),
            "sites_mm0": sum(1 for h in hs if h["mismatches"] == 0),
        })
    write_tsv(OUT / "bulge_class_stats.tsv",
              ["class", "total_sites", "guides_with_sites", "max_bcfd",
               "sites_gt06", "sites_mm0"], cstats)

    # ---- OsbZIP60 vs LOC_Os06g01320 direct check
    osb = [r for r in guides if r["candidate"] == "LOC_Os07g44950"]
    reg_rows = []
    genome = scanner.genome
    for r in osb:
        gh = by_key[(r["candidate"], str(int(r["guide_no"])))][1]
        near = [h for h in gh if h["chrom"] == LOC06[0] and
                LOC06[1] - 5000 <= h["site_start"] <= LOC06[2] + 5000]
        for h in near[:20]:
            rr = {"candidate": r["candidate"], "symbol": r["symbol"],
                  "guide_no": r["guide_no"],
                  "protospacer": r["protospacer"],
                  "scope": "genome_scan_le4mm"}
            rr.update({k: h[k] for k in (
                "bulge_type", "bulge_size", "bulge_pos", "bulge_base",
                "mismatches", "mismatch_desc", "chrom", "site_start",
                "site_end", "strand", "pam", "off_protospacer", "bcfd")})
            reg_rows.append(rr)
        reg_hits = scan_region_bruteforce(
            scanner, r["protospacer"], LOC06[0], LOC06[1], LOC06[2],
            flank=2000, max_mm=8)
        for h in reg_hits[:20]:
            rr = {"candidate": r["candidate"], "symbol": r["symbol"],
                  "guide_no": r["guide_no"],
                  "protospacer": r["protospacer"],
                  "scope": "loc06_gene_plus_2kb_le8mm"}
            rr.update({k: h[k] for k in (
                "bulge_type", "bulge_size", "bulge_pos", "bulge_base",
                "mismatches", "mismatch_desc", "chrom", "site_start",
                "site_end", "strand", "pam", "off_protospacer", "bcfd")})
            reg_rows.append(rr)
    reg_cols = ["candidate", "symbol", "guide_no", "protospacer", "scope",
                "bulge_type", "bulge_size", "bulge_pos", "bulge_base",
                "mismatches", "mismatch_desc", "chrom", "site_start",
                "site_end", "strand", "pam", "off_protospacer", "bcfd"]
    write_tsv(OUT / "osbzip60_loc06_check.tsv", reg_cols, reg_rows)

    n_fail = sum(1 for r in summary_rows if r["verdict"] == "fail_bulge_gate")
    n_fail_del = sum(1 for r in deliv_rows if r["verdict"] == "fail_bulge_gate")
    print(f"done {round(time.time() - t0, 1)} s; guides fail={n_fail}/"
          f"{len(summary_rows)}, delivery fail={n_fail_del}/{len(deliv_rows)}",
          flush=True)


if __name__ == "__main__":
    main()
