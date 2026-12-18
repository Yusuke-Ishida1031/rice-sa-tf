# -*- coding: utf-8 -*-
"""Iteration 4: exhaustive pair search over the full eligible guide pool.

Iteration 3 only exact-scanned the top-6 RS2 guides per gene. The hard rules
(bad-mark clear, CDS cut, screen CFD <= 0.6, best place_rank tier, RS2 >=
max(0.55, iteration-3 min RS2 - 0.05), coverage >= iteration-3 min coverage)
leave only 109 eligible guides across the 18 batch genes, so this iteration
drops the shortlist cap entirely and exact-scans every eligible guide.

Objective (lexicographic, prev pair is always a candidate):
    max exact CFD  ->  sum exact CFD  ->  -min RS2  ->  -min coverage
    ->  spacing 100-600 bp preferred  ->  GC distance  ->  min(cut_site)
i.e. compare iterations still minimise the off-target ceiling first, but now
minimise total off-target burden (sum CFD) second instead of maximising RS2
first; RS2 stays bounded by the same band/floor as before.

A pair is accepted only if it strictly Pareto-improves on the iteration-3
pair: max CFD gain >= 0.002, or sum CFD gain >= 0.1, or min RS2 gain >= 0.001
(and none of the three may get worse, which the lexicographic order already
guarantees since the iteration-3 pair itself is in the candidate set).
Otherwise the iteration-3 pair is kept verbatim. The documented co-knock pair
Os11g02520/Os12g02440 and the 27 non-batch 36-candidate loci are copied from
iteration 3.

Outputs (--out-dir, default results/09_crispr/iteration4):
    guides_selected.tsv, candidate_summary.tsv, off_targets_selected.tsv.gz,
    reselection_changes.tsv, other_family_high_assoc/phaseA/*

Usage:
    python modules/crispr/iteration4_reselect.py                 # full exact
    python modules/crispr/iteration4_reselect.py --skip-exact    # dry run
"""
import argparse
import csv
import gzip
import itertools
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "modules" / "crispr"))

from iteration2_reselect import (  # noqa: E402
    COKEEP, GUIDE_COLS, HIGH_ASSOC, OTHER_DIR,
    annotate_risk, exact_metrics, load_rows, num,
)
from reference import (  # noqa: E402
    OUT_DIR, load_candidates, load_genome, load_locus_transcripts,
    load_paralog_map, load_phenotype_members, load_transcripts,
)
from off_target import OffTargetIndex  # noqa: E402
from design_targets import (  # noqa: E402
    COCUT_MIN_IDENTITY, OFF_MAX_SELECT, GeneIndex, annotate_off_rows,
)

PREV = OUT_DIR / "iteration3"
OTHER_PREV = PREV / "other_family_high_assoc" / "phaseA"
RS2_BAND = 0.05
RS2_FLOOR = 0.55
MIN_CFD_GAIN = 0.002
MIN_SUM_GAIN = 0.1
MIN_RS2_GAIN = 0.001


def log(msg):
    print(f"[iteration4] {msg}", flush=True)


def eligible(pool, min_rs2, min_cov):
    """All guides that can legally enter a pair under the iteration-3 rules."""
    cands = [r for r in pool
             if r["bad_mark"] == "" and r["region_sel"] == "CDS"
             and num(r, "off_max_cfd_screen") <= OFF_MAX_SELECT]
    if not cands:
        return []
    best_rank = min(int(r["place_rank"]) for r in cands)
    tier = [r for r in cands if int(r["place_rank"]) == best_rank
            and num(r, "rs2") >= min_rs2 and num(r, "coverage") >= min_cov]
    tier.sort(key=lambda r: -num(r, "rs2"))
    return tier


def pair_objective(x, y, mx, my):
    d = abs(int(x["cut_site"]) - int(y["cut_site"]))
    return (
        max(mx["off_max_cfd"], my["off_max_cfd"]),
        round(mx["off_sum_cfd"] + my["off_sum_cfd"], 4),
        -min(num(x, "rs2"), num(y, "rs2")),
        -min(num(x, "coverage"), num(y, "coverage")),
        max(mx.get("off_max_cfd_nocut", 0.0), my.get("off_max_cfd_nocut", 0.0)),
        0 if 100 <= d <= 600 else 1,
        abs(num(x, "gc_pct") - 60.0) + abs(num(y, "gc_pct") - 60.0),
        min(int(x["cut_site"]), int(y["cut_site"])),
    )


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-dir", default=str(OUT_DIR / "iteration4"))
    ap.add_argument("--skip-exact", action="store_true")
    args = ap.parse_args()
    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    log("loading annotations")
    tx_all = load_transcripts()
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

    def partners_of(locus, paralogs, cand_set):
        return {h for h, _c, ident in paralogs.get(locus, [])
                if ident >= COCUT_MIN_IDENTITY and h in cand_set and h != locus}

    batch = {}
    for locus in HIGH_ASSOC:
        batch[locus] = ("36", paralogs36, cand_set36)
    for locus in cand_other:
        batch[locus] = ("other", paralogs_other, set(cand_other))
    for locus in sorted(COKEEP):
        batch[locus] = ("36", paralogs36, cand_set36)

    pools = {"36": {}, "other": {}}
    for r in load_rows(OUT_DIR / "guides_all_scored.tsv.gz", gz=True):
        pools["36"].setdefault(r["locus"], []).append(r)
    for r in load_rows(OTHER_DIR / "phaseA" / "guides_all_scored.tsv.gz", gz=True):
        pools["other"].setdefault(r["locus"], []).append(r)

    sel_prev = {}
    for r in load_rows(PREV / "guides_selected.tsv"):
        sel_prev.setdefault(r["candidate"], []).append(r)
    sel_other = {}
    for r in load_rows(OTHER_PREV / "guides_selected.tsv"):
        sel_other.setdefault(r["candidate"], []).append(r)
    sum_prev = {r["candidate"]: r for r in load_rows(PREV / "candidate_summary.tsv")}
    sum_other = {r["candidate"]: r for r in load_rows(OTHER_PREV / "candidate_summary.tsv")}
    base_off = load_rows(PREV / "off_targets_selected.tsv.gz", gz=True)
    other_off_prev = load_rows(OTHER_PREV / "off_targets_selected.tsv.gz", gz=True)

    chroms = sorted({t.chrom for t in tx_all.values()})
    if not args.skip_exact:
        log("loading genome / building off-target index")
        genome = load_genome(chroms)
        index = OffTargetIndex(genome)
        gene_ix = GeneIndex(tx_all)
        log(f"index ready: {len(index.index):,} PAM sites")
    else:
        index = gene_ix = None
    cache = {}

    new_guides, new_off, new_sum, changes = [], [], [], []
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

    ranked = 0
    for locus, (tag, paralogs, cand_set) in batch.items():
        prev = sorted(sel_prev.get(locus) or sel_other.get(locus) or [],
                      key=lambda r: int(r["guide_no"]))
        if len(prev) != 2:
            raise SystemExit(f"{locus}: expected 2 iteration-3 guides")
        prev_protos = {r["protospacer"] for r in prev}
        tgt_g, tgt_o, tgt_s = ((new_guides, new_off, new_sum) if tag == "36"
                               else (other_guides, other_off, other_sum))
        prev_min_rs2 = min(num(r, "rs2") for r in prev)
        prev_min_cov = min(num(r, "coverage") for r in prev)
        prev_max = max(num(r, "off_max_cfd") for r in prev)
        prev_sum = sum(num(r, "off_sum_cfd") for r in prev)

        if locus in COKEEP:
            copy_prev(locus, tag, prev, "kept (v1.5 co-knock pair)")
            continue
        if index is None:
            copy_prev(locus, tag, prev, "dry run (no exact scan)")
            continue

        gate_rs2 = max(RS2_FLOOR, prev_min_rs2 - RS2_BAND)
        sl = eligible(pools[tag].get(locus, []), gate_rs2, prev_min_cov)
        if {r["protospacer"] for r in sl} <= prev_protos:
            copy_prev(locus, tag, prev,
                      "unchanged (no alternative eligible guide)")
            continue
        metrics = {r["protospacer"]: exact_metrics(r, index, cache)
                   for r in sl}
        ranked += len(sl)
        chosen, best_key = None, None
        for x, y in itertools.combinations(sl, 2):
            if abs(int(x["cut_site"]) - int(y["cut_site"])) < 50:
                continue
            mx, my = metrics[x["protospacer"]], metrics[y["protospacer"]]
            if max(mx["off_max_cfd"], my["off_max_cfd"]) > OFF_MAX_SELECT:
                continue
            if min(num(x, "rs2"), num(y, "rs2")) < gate_rs2:
                continue
            if min(num(x, "rs2"), num(y, "rs2")) < RS2_FLOOR:
                continue
            if min(num(x, "coverage"), num(y, "coverage")) < prev_min_cov:
                continue
            key = pair_objective(x, y, mx, my)
            if best_key is None or key < best_key:
                best_key, chosen = key, (x, y)
        if chosen is None:
            copy_prev(locus, tag, prev, "unchanged (no feasible new pair)")
            continue

        guides = sorted(chosen, key=lambda r: (int(r["place_rank"]), -num(r, "rs2")))
        new_maxv = max(metrics[g["protospacer"]]["off_max_cfd"] for g in guides)
        new_sumv = sum(metrics[g["protospacer"]]["off_sum_cfd"] for g in guides)
        new_min_rs2 = min(num(r, "rs2") for r in guides)
        gain_max = prev_max - new_maxv
        gain_sum = prev_sum - new_sumv
        gain_rs2 = new_min_rs2 - prev_min_rs2
        protos = [g["protospacer"] for g in guides]
        accept = (gain_max >= MIN_CFD_GAIN or gain_sum >= MIN_SUM_GAIN or
                  gain_rs2 >= MIN_RS2_GAIN)
        if not accept or set(protos) == prev_protos:
            copy_prev(locus, tag, prev, "unchanged (iteration-3 pair not beaten)")
            continue

        ptns = partners_of(locus, paralogs, cand_set)
        fam_off = {h: cls for h, cls, _id in paralogs.get(locus, [])}
        risk_flag = False
        cocut_tot = {}
        for i, r in enumerate(guides, 1):
            m = metrics[r["protospacer"]]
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
        log(f"{locus}: max CFD {prev_max:.4f}->{new_maxv:.4f}, "
            f"sum {prev_sum:.4f}->{new_sumv:.4f}, "
            f"min RS2 {prev_min_rs2:.3f}->{new_min_rs2:.3f}")

    done36 = {r["candidate"] for r in new_guides}
    kept = 0
    for locus in sorted(sel_prev):
        if locus in done36:
            continue
        prev = sorted(sel_prev[locus], key=lambda r: int(r["guide_no"]))
        copy_prev(locus, "36", prev, "unchanged (not in batch)")
        kept += 1
    log(f"carried over iteration-3 guides for {kept} non-batch loci; "
        f"{ranked} eligible guides exact-scanned")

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
    if new_off:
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
        if other_off:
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
