# -*- coding: utf-8 -*-
"""Iteration 5: bulge-aware reselection on the full eligible pool.

The iteration-4 pair search only sees 20 nt substitution off-targets
(exact CFD <= 0.6).  The bulge audit (results/09_crispr/iteration4/
bulge_audit) shows that 13 of the 40 delivered cassettes exceed the same
0.6 threshold under the bulge-extended CFD (bCFD), including one perfect
0-mismatch DNA-bulge hit.  This iteration adds the bulge gate to the pair
search, keeping every other iteration-4 rule unchanged:

  eligible pool  : bad-mark clear, CDS cut, screen CFD <= 0.6, best
                   place_rank tier, RS2 >= max(0.55, iteration-4 min RS2
                   - 0.05), coverage >= iteration-4 min coverage
  pair rules     : cut spacing >= 50 bp, exact max CFD <= 0.6 for both
                   guides AND bulge max bCFD <= 0.6 for both guides (new)
  objective      : max(exact_max, bulge_max)  ->  bulge_max  ->  sum exact
                   CFD  ->  -min RS2  ->  -min coverage  ->  spacing
                   100-600 bp preferred  ->  GC distance  ->  min cut_site

Acceptance against iteration 4:
  * if the iteration-4 pair fails the bulge gate (>0.6), the best feasible
    pair replaces it;
  * otherwise the iteration-4 pair is replaced only by a strictly Pareto-
    improving pair (exact max, exact sum, bulge max and min RS2 all not
    worse) with one of the usual gains: combined ceiling >= 0.002, bulge
    max >= 0.002, sum exact CFD >= 0.1, or min RS2 >= 0.001;
  * the frozen Os11g02520/Os12g02440 pair (COK01, no eligible alternatives
    under the RS2 floor) and the 27 non-batch loci are copied verbatim.

Stage 1 (scan) computes exact CFD aggregates and bulge bCFD aggregates for
every eligible guide of the 18 re-selectable genes and caches them in
<out-dir>/bulge_pool_scan.tsv.gz.  Stage 2 (select) enumerates pairs.

Usage:
    python modules/crispr/iteration5_reselect.py --workers 12
    python modules/crispr/iteration5_reselect.py --stage select
"""
import argparse
import csv
import gzip
import itertools
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "modules" / "crispr"))

from iteration2_reselect import (  # noqa: E402
    COKEEP, GUIDE_COLS, HIGH_ASSOC, OTHER_DIR,
    annotate_risk, exact_metrics, load_rows, num,
)
from iteration4_reselect import eligible  # noqa: E402
from reference import (  # noqa: E402
    OUT_DIR, load_candidates, load_genome, load_locus_transcripts,
    load_paralog_map, load_phenotype_members, load_transcripts,
)
from off_target import OffTargetIndex  # noqa: E402
from bulge_off_target import BulgeScanner  # noqa: E402
from bulge_audit import target_interval  # noqa: E402
from design_targets import (  # noqa: E402
    COCUT_MIN_IDENTITY, OFF_MAX_SELECT, GeneIndex, annotate_off_rows,
)

PREV = OUT_DIR / "iteration4"
OTHER_PREV = PREV / "other_family_high_assoc" / "phaseA"
RS2_BAND = 0.05
RS2_FLOOR = 0.55
BULGE_GATE = 0.6
MIN_CFD_GAIN = 0.002
MIN_BULGE_GAIN = 0.002
MIN_SUM_GAIN = 0.1
MIN_RS2_GAIN = 0.001

SCAN_COLS = [
    "candidate", "family", "symbol", "source", "protospacer", "pam",
    "chrom", "guide_start", "guide_end", "strand", "cut_site", "rs2",
    "coverage", "gc_pct", "place_rank",
    "exact_max_cfd", "exact_sum_cfd", "exact_n_le4mm",
    "bulge_max_bcfd", "bulge_max_type", "bulge_max_size", "bulge_max_pos",
    "bulge_max_base", "bulge_max_mismatches", "bulge_max_mismatch_desc",
    "bulge_max_chrom", "bulge_max_site_start", "bulge_max_site_end",
    "bulge_max_strand", "bulge_max_pam", "bulge_max_off_protospacer",
    "bulge_n_sites", "bulge_n_gt06", "bulge_n_ge03", "bulge_n_mm_le2",
    "bulge_max_bcfd_mm_le2", "bulge_min_mismatches",
]
AUDIT_COLS = [
    "gene", "symbol", "action", "old_guides", "new_guides",
    "old_exact_max", "new_exact_max", "old_exact_sum", "new_exact_sum",
    "old_bulge_max", "new_bulge_max", "old_min_rs2", "new_min_rs2",
    "old_spacing", "new_spacing", "pool_eligible",
]


def log(msg):
    print(f"[iteration5] {msg}", flush=True)


def scan_one(row, index, scanner):
    ps = row["protospacer"]
    chrom, gs = row["chrom"], int(row["guide_start"])
    hits = [h for h in index.scan_exact(ps, 4)
            if not (h["mismatches"] == 0 and h["chrom"] == chrom
                    and abs(h["guide_start"] - gs) < 20)]
    ex_max = hits[0]["cfd"] if hits else 0.0
    ex_sum = round(sum(h["cfd"] for h in hits), 4)
    ex_n = len(hits)
    del hits
    tgt = target_interval(row)
    bh = scanner.scan_guide(ps, target=tgt)
    out = {k: row.get(k, "") for k in SCAN_COLS}
    out.update({
        "exact_max_cfd": f"{ex_max:.4f}", "exact_sum_cfd": f"{ex_sum:.4f}",
        "exact_n_le4mm": str(ex_n),
        "bulge_max_bcfd": "0.0", "bulge_max_type": "", "bulge_max_size": "",
        "bulge_max_pos": "", "bulge_max_base": "",
        "bulge_max_mismatches": "", "bulge_max_mismatch_desc": "",
        "bulge_max_chrom": "", "bulge_max_site_start": "",
        "bulge_max_site_end": "", "bulge_max_strand": "",
        "bulge_max_pam": "", "bulge_max_off_protospacer": "",
        "bulge_n_sites": "0", "bulge_n_gt06": "0", "bulge_n_ge03": "0",
        "bulge_n_mm_le2": "0", "bulge_max_bcfd_mm_le2": "0.0",
        "bulge_min_mismatches": "",
    })
    if bh:
        top = bh[0]
        low = [h for h in bh if h["mismatches"] <= 2]
        out.update({
            "bulge_max_bcfd": f"{top['bcfd']:.4f}",
            "bulge_max_type": top["bulge_type"],
            "bulge_max_size": str(top["bulge_size"]),
            "bulge_max_pos": str(top["bulge_pos"]),
            "bulge_max_base": top["bulge_base"],
            "bulge_max_mismatches": str(top["mismatches"]),
            "bulge_max_mismatch_desc": top["mismatch_desc"],
            "bulge_max_chrom": top["chrom"],
            "bulge_max_site_start": str(top["site_start"]),
            "bulge_max_site_end": str(top["site_end"]),
            "bulge_max_strand": top["strand"],
            "bulge_max_pam": top["pam"],
            "bulge_max_off_protospacer": top["off_protospacer"],
            "bulge_n_sites": str(len(bh)),
            "bulge_n_gt06": str(sum(1 for h in bh if h["bcfd"] > BULGE_GATE)),
            "bulge_n_ge03": str(sum(1 for h in bh if h["bcfd"] >= 0.3)),
            "bulge_n_mm_le2": str(len(low)),
            "bulge_max_bcfd_mm_le2": f"{max((h['bcfd'] for h in low), default=0.0):.4f}",
            "bulge_min_mismatches": str(min(h["mismatches"] for h in bh)),
        })
    return ps, out


def metrics_of(m):
    return {
        "exact_max": float(m["exact_max_cfd"]),
        "exact_sum": float(m["exact_sum_cfd"]),
        "bulge_max": float(m["bulge_max_bcfd"]),
    }


def pair_objective5(x, y, mx, my):
    d = abs(int(x["cut_site"]) - int(y["cut_site"]))
    ex = max(mx["exact_max"], my["exact_max"])
    bu = max(mx["bulge_max"], my["bulge_max"])
    return (
        max(ex, bu),
        bu,
        round(mx["exact_sum"] + my["exact_sum"], 4),
        -min(num(x, "rs2"), num(y, "rs2")),
        -min(num(x, "coverage"), num(y, "coverage")),
        0 if 100 <= d <= 600 else 1,
        abs(num(x, "gc_pct") - 60.0) + abs(num(y, "gc_pct") - 60.0),
        min(int(x["cut_site"]), int(y["cut_site"])),
    )


def load_batch(tx_all):
    by_locus = load_locus_transcripts(tx_all)
    cand36 = load_candidates(["WRKY", "AP2/ERF", "bZIP"])
    load_phenotype_members()
    paralogs36 = load_paralog_map()
    cand_set36 = {c[0] for c in cand36}
    paralogs_other = {}
    for r in load_rows(OTHER_DIR / "homologs_per_TF.tsv"):
        paralogs_other.setdefault(r["candidate"], []).append(
            (r["homolog_locus"], r["class"], float(r["identity"])))
    cand_other = [r["locus"] for r in load_rows(
        OTHER_DIR / "phaseA" / "candidates_input.tsv")]
    cand_set_other = set(cand_other)

    def partners_of(locus, paralogs, cand_set):
        return {h for h, _c, ident in paralogs.get(locus, [])
                if ident >= COCUT_MIN_IDENTITY and h in cand_set and h != locus}

    batch = {}
    for locus in HIGH_ASSOC:
        batch[locus] = ("36", paralogs36, cand_set36)
    for locus in cand_other:
        batch[locus] = ("other", paralogs_other, cand_set_other)
    for locus in sorted(COKEEP):
        batch[locus] = ("36", paralogs36, cand_set36)
    return (by_locus, batch, partners_of, paralogs36, cand_set36,
            paralogs_other, cand_set_other)


def build_scan_rows(pools, sel_prev, sel_other, batch):
    rows = []
    seen = set()
    for locus, (tag, _p, _c) in batch.items():
        if locus in COKEEP:
            continue
        prev = sorted(sel_prev.get(locus) or sel_other.get(locus) or [],
                      key=lambda r: int(r["guide_no"]))
        if len(prev) != 2:
            raise SystemExit(f"{locus}: expected 2 iteration-4 guides")
        prev_min_rs2 = min(num(r, "rs2") for r in prev)
        prev_min_cov = min(num(r, "coverage") for r in prev)
        gate_rs2 = max(RS2_FLOOR, prev_min_rs2 - RS2_BAND)
        sl = eligible(pools[tag].get(locus, []), gate_rs2, prev_min_cov)
        for r in sl:
            key = (r["protospacer"], r["chrom"], r["guide_start"],
                   r["guide_end"], r["strand"])
            if key in seen:
                continue
            seen.add(key)
            row = dict(r)
            row["candidate"] = r.get("candidate") or r.get("locus") or locus
            row["source"] = tag
            rows.append(row)
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-dir", default=str(OUT_DIR / "iteration5"))
    ap.add_argument("--workers", type=int, default=12)
    ap.add_argument("--stage", choices=("scan", "select", "all"),
                    default="all")
    ap.add_argument("--rescan", action="store_true")
    args = ap.parse_args()
    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    scan_path = out_dir / "bulge_pool_scan.tsv.gz"

    log("loading annotations")
    tx_all = load_transcripts()
    (by_locus, batch, partners_of, paralogs36, cand_set36,
     paralogs_other, cand_set_other) = load_batch(tx_all)

    pools = {"36": {}, "other": {}}
    for r in load_rows(OUT_DIR / "guides_all_scored.tsv.gz", gz=True):
        pools["36"].setdefault(r["locus"], []).append(r)
    for r in load_rows(OTHER_DIR / "phaseA" / "guides_all_scored.tsv.gz",
                       gz=True):
        pools["other"].setdefault(r["locus"], []).append(r)
    sel_prev, sel_other = {}, {}
    for r in load_rows(PREV / "guides_selected.tsv"):
        sel_prev.setdefault(r["candidate"], []).append(r)
    for r in load_rows(OTHER_PREV / "guides_selected.tsv"):
        sel_other.setdefault(r["candidate"], []).append(r)
    sum_prev = {r["candidate"]: r for r in load_rows(PREV / "candidate_summary.tsv")}
    sum_other = {r["candidate"]: r for r in load_rows(
        OTHER_PREV / "candidate_summary.tsv")}
    base_off = load_rows(PREV / "off_targets_selected.tsv.gz", gz=True)
    other_off_prev = load_rows(OTHER_PREV / "off_targets_selected.tsv.gz",
                               gz=True)

    chroms = sorted({t.chrom for t in tx_all.values()})
    scan_map = {}
    if args.stage in ("scan", "all") and (args.rescan or not scan_path.exists()):
        rows = build_scan_rows(pools, sel_prev, sel_other, batch)
        log(f"bulge/exact scan of {len(rows)} eligible guides "
            f"({args.workers} workers)")
        t0 = time.time()
        genome = load_genome(chroms)
        log("building off-target index + bulge scanner")
        index = OffTargetIndex(genome)
        scanner = BulgeScanner(genome)
        for cname in scanner.chr_names:
            scanner.valid25(cname)
        log(f"index ready: {len(index.index):,} PAM sites")

        scanned = {}

        def work(r):
            ts = time.time()
            ps, m = scan_one(r, index, scanner)
            return ps, m, time.time() - ts

        with ThreadPoolExecutor(max_workers=args.workers) as ex:
            futs = [ex.submit(work, r) for r in rows]
            for i, f in enumerate(futs, 1):
                ps, m, dt = f.result()
                scanned[(m["candidate"], ps)] = m
                log(f"[{i}/{len(rows)}] {m['candidate']} g? "
                    f"{m['protospacer']} exact={m['exact_max_cfd']} "
                    f"bulge={m['bulge_max_bcfd']} ({dt:.1f}s)")
        ordered = [scanned[(r["candidate"], r["protospacer"])] for r in rows]
        with gzip.open(scan_path, "wt", encoding="utf-8", newline="") as fh:
            w = csv.DictWriter(fh, SCAN_COLS, delimiter="\t",
                               extrasaction="ignore")
            w.writeheader()
            w.writerows(ordered)
        log(f"scan done in {time.time() - t0:.1f}s -> {scan_path}")
        if args.stage == "scan":
            return

    if args.stage in ("select", "all"):
        for r in load_rows(scan_path, gz=True):
            scan_map[(r["candidate"], r["protospacer"])] = r
        log(f"loaded scan table: {len(scan_map)} guides")
        log("building off-target index for selected-guide annotation")
        genome = load_genome(chroms)
        index = OffTargetIndex(genome)
        gene_ix = GeneIndex(tx_all)
    else:
        return

    cache = {}
    new_guides, new_off, new_sum, changes, audit_rows = [], [], [], [], []
    other_guides, other_off, other_sum = [], [], []

    def copy_prev(locus, tag, prev, action):
        tgt_g, tgt_o, tgt_s = ((new_guides, new_off, new_sum) if tag == "36"
                               else (other_guides, other_off, other_sum))
        for r in prev:
            tgt_g.append({k: r.get(k, "") for k in GUIDE_COLS})
        tgt_s.append(dict(sum_prev.get(locus) or sum_other[locus]))
        src = base_off if tag == "36" else other_off_prev
        for r in prev:
            tgt_o.extend(o for o in src if o["candidate"] == locus
                         and o["protospacer"] == r["protospacer"])
        pmin = min(num(r, "rs2") for r in prev)
        pmax = max(num(r, "off_max_cfd") for r in prev)
        psum = sum(num(r, "off_sum_cfd") for r in prev)
        pbulge = max(float(scan_map[(locus, r["protospacer"])]["bulge_max_bcfd"])
                     for r in prev) if all((locus, r["protospacer"]) in scan_map
                                           for r in prev) else float("nan")
        changes.append({
            "gene": locus, "action": action,
            "old_guides": ";".join(r["protospacer"] for r in prev),
            "new_guides": ";".join(r["protospacer"] for r in prev),
            "old_min_rs2": f"{pmin:.4f}", "new_min_rs2": f"{pmin:.4f}",
            "old_max_cfd": f"{pmax:.4f}", "new_max_cfd": f"{pmax:.4f}",
            "old_sum_cfd": f"{psum:.4f}", "new_sum_cfd": f"{psum:.4f}",
            "old_spacing": str(abs(int(prev[0]["cut_site"]) - int(prev[1]["cut_site"]))),
            "new_spacing": str(abs(int(prev[0]["cut_site"]) - int(prev[1]["cut_site"]))),
            "new_coverage": ";".join(r["coverage"] for r in prev),
        })
        audit_rows.append({
            "gene": locus, "symbol": prev[0].get("symbol", ""),
            "action": action,
            "old_guides": ";".join(r["protospacer"] for r in prev),
            "new_guides": ";".join(r["protospacer"] for r in prev),
            "old_exact_max": f"{pmax:.4f}", "new_exact_max": f"{pmax:.4f}",
            "old_exact_sum": f"{psum:.4f}", "new_exact_sum": f"{psum:.4f}",
            "old_bulge_max": (f"{pbulge:.4f}" if pbulge == pbulge else ""),
            "new_bulge_max": (f"{pbulge:.4f}" if pbulge == pbulge else ""),
            "old_min_rs2": f"{pmin:.4f}", "new_min_rs2": f"{pmin:.4f}",
            "old_spacing": str(abs(int(prev[0]["cut_site"]) - int(prev[1]["cut_site"]))),
            "new_spacing": str(abs(int(prev[0]["cut_site"]) - int(prev[1]["cut_site"]))),
            "pool_eligible": "",
        })

    ranked = 0
    for locus, (tag, paralogs, cand_set) in batch.items():
        prev = sorted(sel_prev.get(locus) or sel_other.get(locus) or [],
                      key=lambda r: int(r["guide_no"]))
        if len(prev) != 2:
            raise SystemExit(f"{locus}: expected 2 iteration-4 guides")
        prev_protos = {r["protospacer"] for r in prev}
        tgt_g, tgt_o, tgt_s = ((new_guides, new_off, new_sum) if tag == "36"
                               else (other_guides, other_off, other_sum))
        prev_min_rs2 = min(num(r, "rs2") for r in prev)
        prev_min_cov = min(num(r, "coverage") for r in prev)
        prev_max = max(num(r, "off_max_cfd") for r in prev)
        prev_sum = sum(num(r, "off_sum_cfd") for r in prev)
        if locus in COKEEP:
            copy_prev(locus, tag, prev,
                      "kept (frozen v1.5 co-knock pair; bulge audit flagged)")
            continue
        pm = {r["protospacer"]: metrics_of(scan_map[(locus, r["protospacer"])])
              for r in prev}
        prev_bulge = max(m["bulge_max"] for m in pm.values())
        prev_exact_max = max(m["exact_max"] for m in pm.values())

        gate_rs2 = max(RS2_FLOOR, prev_min_rs2 - RS2_BAND)
        sl = eligible(pools[tag].get(locus, []), gate_rs2, prev_min_cov)
        if {r["protospacer"] for r in sl} <= prev_protos:
            action = ("unresolved (no alternative eligible guide; bulge gate "
                      "failed)" if prev_bulge > BULGE_GATE
                      else "unchanged (no alternative eligible guide)")
            copy_prev(locus, tag, prev, action)
            log(f"{locus}: {action}; old bulge={prev_bulge:.4f}")
            continue
        metrics = {r["protospacer"]: metrics_of(
            scan_map[(locus, r["protospacer"])]) for r in sl}
        ranked += len(sl)
        chosen, best_key = None, None
        for x, y in itertools.combinations(sl, 2):
            if abs(int(x["cut_site"]) - int(y["cut_site"])) < 50:
                continue
            mx, my = metrics[x["protospacer"]], metrics[y["protospacer"]]
            if max(mx["exact_max"], my["exact_max"]) > OFF_MAX_SELECT:
                continue
            if max(mx["bulge_max"], my["bulge_max"]) > BULGE_GATE:
                continue
            if min(num(x, "rs2"), num(y, "rs2")) < gate_rs2:
                continue
            if min(num(x, "rs2"), num(y, "rs2")) < RS2_FLOOR:
                continue
            if min(num(x, "coverage"), num(y, "coverage")) < prev_min_cov:
                continue
            key = pair_objective5(x, y, mx, my)
            if best_key is None or key < best_key:
                best_key, chosen = key, (x, y)
        if chosen is None:
            action = ("unresolved (no feasible pair under bulge gate)"
                      if prev_bulge > BULGE_GATE
                      else "unchanged (no feasible new pair)")
            copy_prev(locus, tag, prev, action)
            log(f"{locus}: {action}; old bulge={prev_bulge:.4f}")
            continue

        guides = sorted(chosen, key=lambda r: (int(r["place_rank"]), -num(r, "rs2")))
        new_maxv = max(metrics[g["protospacer"]]["exact_max"] for g in guides)
        new_sumv = sum(metrics[g["protospacer"]]["exact_sum"] for g in guides)
        new_bulgev = max(metrics[g["protospacer"]]["bulge_max"] for g in guides)
        new_min_rs2 = min(num(r, "rs2") for r in guides)
        protos = [g["protospacer"] for g in guides]
        prev_feasible = prev_bulge <= BULGE_GATE and prev_exact_max <= OFF_MAX_SELECT
        new_ceil = max(new_maxv, new_bulgev)
        old_ceil = max(prev_exact_max, prev_bulge)
        pareto_ok = (new_maxv <= prev_exact_max + 1e-9
                     and new_sumv <= prev_sum + 1e-9
                     and new_bulgev <= prev_bulge + 1e-9
                     and new_min_rs2 >= prev_min_rs2 - 1e-9)
        gain = ((old_ceil - new_ceil) >= MIN_CFD_GAIN
                or (prev_bulge - new_bulgev) >= MIN_BULGE_GAIN
                or (prev_sum - new_sumv) >= MIN_SUM_GAIN
                or (new_min_rs2 - prev_min_rs2) >= MIN_RS2_GAIN)
        accept = (not prev_feasible) or (pareto_ok and gain)
        if not accept or set(protos) == prev_protos:
            copy_prev(locus, tag, prev,
                      "unchanged (iteration-4 pair not beaten)")
            continue

        ptns = partners_of(locus, paralogs, cand_set)
        fam_off = {h: cls for h, cls, _id in paralogs.get(locus, [])}
        risk_flag = False
        cocut_tot = {}
        for i, r in enumerate(guides, 1):
            m = exact_metrics(r, index, cache)
            annotate_risk(r, m, gene_ix, by_locus, cand_set, ptns, fam_off)
            if m["paralog_risk"]:
                risk_flag = True
            for h, n in m["cocut_by_host"].items():
                cocut_tot[h] = cocut_tot.get(h, 0) + n
            row = {k: r.get(k, "") for k in GUIDE_COLS}
            row["candidate"] = locus
            row.update({
                "guide_no": str(i),
                "rs2": f"{num(r, 'rs2'):.6f}" if r["rs2"] != "" else "",
                "off_max_cfd": f"{m['off_max_cfd']:.4f}",
                "off_n_le4mm": str(m["off_n_le4mm"]),
                "off_sum_cfd": f"{m['off_sum_cfd']:.4f}",
                "off_n_gt02cfd": str(m["off_n_gt02cfd"]),
                "off_n_seed0": str(m["off_n_seed0"]),
                "mit_specificity": f"{m['mit_specificity']:.4f}",
                "off_host_cds": str(m["off_host_cds"]),
                "cfd_fallback": "no",
                "off_max_cfd_nocut": f"{m['off_max_cfd_nocut']:.4f}",
                "off_sum_cfd_nocut": f"{m['off_sum_cfd_nocut']:.4f}",
                "off_n_cocut": str(m["off_n_cocut"]),
                "off_cocut_in_cds": str(m["off_cocut_in_cds"]),
            })
            tgt_g.append(row)
            t_sel = {"locus": locus, "family": r["family"],
                     "symbol": r["symbol"], "protospacer": r["protospacer"],
                     "pam": r["pam"]}
            tgt_o.extend(annotate_off_rows(
                t_sel, m["hit_rows"][:30], gene_ix, by_locus, cand_set,
                fam_off, ptns))

        locus_new = [x for x in tgt_g if x["candidate"] == locus]
        summary = dict(sum_prev.get(locus) or sum_other.get(locus) or {})
        summary["guides"] = ";".join(r["protospacer"] + r["pam"] for r in guides)
        summary["n_selected"] = "2"
        summary["off_max_cfd"] = f"{new_maxv:.4f}"
        summary["off_max_cfd_nocut"] = "{:.4f}".format(
            max(float(g["off_max_cfd_nocut"]) for g in locus_new))
        summary["paralog_offtarget_risk"] = "yes" if risk_flag else "no"
        summary["cfd_fallback"] = "no"
        summary["cocut_partners"] = ";".join(
            f"{h}:{n}" for h, n in sorted(cocut_tot.items()))
        tgt_s.append(summary)

        changes.append({
            "gene": locus, "action": "reselect",
            "old_guides": ";".join(r["protospacer"] for r in prev),
            "new_guides": ";".join(protos),
            "old_min_rs2": f"{prev_min_rs2:.4f}",
            "new_min_rs2": f"{new_min_rs2:.4f}",
            "old_max_cfd": f"{prev_max:.4f}",
            "new_max_cfd": f"{new_maxv:.4f}",
            "old_sum_cfd": f"{prev_sum:.4f}",
            "new_sum_cfd": f"{new_sumv:.4f}",
            "old_spacing": str(abs(int(prev[0]["cut_site"]) - int(prev[1]["cut_site"]))),
            "new_spacing": str(abs(int(guides[0]["cut_site"]) - int(guides[1]["cut_site"]))),
            "new_coverage": ";".join(r["coverage"] for r in guides),
        })
        audit_rows.append({
            "gene": locus, "symbol": guides[0].get("symbol", ""),
            "action": "reselect",
            "old_guides": ";".join(r["protospacer"] for r in prev),
            "new_guides": ";".join(protos),
            "old_exact_max": f"{prev_exact_max:.4f}",
            "new_exact_max": f"{new_maxv:.4f}",
            "old_exact_sum": f"{prev_sum:.4f}",
            "new_exact_sum": f"{new_sumv:.4f}",
            "old_bulge_max": f"{prev_bulge:.4f}",
            "new_bulge_max": f"{new_bulgev:.4f}",
            "old_min_rs2": f"{prev_min_rs2:.4f}",
            "new_min_rs2": f"{new_min_rs2:.4f}",
            "old_spacing": str(abs(int(prev[0]["cut_site"]) - int(prev[1]["cut_site"]))),
            "new_spacing": str(abs(int(guides[0]["cut_site"]) - int(guides[1]["cut_site"]))),
            "pool_eligible": str(len(sl)),
        })
        log(f"{locus}: exact max {prev_exact_max:.4f}->{new_maxv:.4f}, "
            f"sum {prev_sum:.4f}->{new_sumv:.4f}, "
            f"bulge max {prev_bulge:.4f}->{new_bulgev:.4f}, "
            f"min RS2 {prev_min_rs2:.3f}->{new_min_rs2:.3f}")

    done36 = {r["candidate"] for r in new_guides}
    kept = 0
    for locus in sorted(sel_prev):
        if locus in done36:
            continue
        prev = sorted(sel_prev[locus], key=lambda r: int(r["guide_no"]))
        copy_prev(locus, "36", prev, "unchanged (not in batch)")
        kept += 1
    log(f"carried over iteration-4 guides for {kept} non-batch loci; "
        f"{ranked} eligible guides scanned/checked")

    with open(out_dir / "guides_selected.tsv", "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, GUIDE_COLS, delimiter="\t")
        w.writeheader()
        w.writerows(new_guides)
    with open(out_dir / "candidate_summary.tsv", "w", newline="",
              encoding="utf-8") as fh:
        cols = list((sum_prev.get(next(iter(sum_prev))) or
                     sum_other.get(next(iter(sum_other)))).keys())
        w = csv.DictWriter(fh, cols, delimiter="\t")
        w.writeheader()
        w.writerows(new_sum)
    with gzip.open(out_dir / "off_targets_selected.tsv.gz", "wt",
                   encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, list(new_off[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(new_off)
    with open(out_dir / "reselection_changes.tsv", "w", newline="",
              encoding="utf-8") as fh:
        w = csv.DictWriter(fh, list(changes[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(changes)
    with open(out_dir / "bulge_pair_audit.tsv", "w", newline="",
              encoding="utf-8") as fh:
        w = csv.DictWriter(fh, AUDIT_COLS, delimiter="\t")
        w.writeheader()
        w.writerows(audit_rows)

    if other_guides:
        od = out_dir / "other_family_high_assoc" / "phaseA"
        od.mkdir(parents=True, exist_ok=True)
        with open(od / "guides_selected.tsv", "w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, GUIDE_COLS, delimiter="\t")
            w.writeheader()
            w.writerows(other_guides)
        with open(od / "candidate_summary.tsv", "w", newline="",
                  encoding="utf-8") as fh:
            w = csv.DictWriter(fh, list(other_sum[0].keys()), delimiter="\t")
            w.writeheader()
            w.writerows(other_sum)
        with gzip.open(od / "off_targets_selected.tsv.gz", "wt",
                       encoding="utf-8", newline="") as fh:
            w = csv.DictWriter(fh, list(other_off[0].keys()), delimiter="\t")
            w.writeheader()
            w.writerows(other_off)
        log(f"other-family phaseA: {len(other_guides)} guides, "
            f"{len(other_off)} off rows -> {od}")

    log(f"done: {len(new_guides)} guides, {len(new_off)} off rows -> {out_dir}")


if __name__ == "__main__":
    main()
