# -*- coding: utf-8 -*-
"""Iteration 2: pair-level guide re-selection for the Phase-B vector batch.

Why: the baseline selection (design_targets.run_design) is greedy -- it takes
the best single guide, then the best remaining compatible guide. Greedy can
miss a pair that keeps the same weakest-guide activity while lowering the
pair's off-target ceiling (and it ignores isoform coverage and cut spacing).
This script keeps every hard rule of the baseline (bad-mark filter, CDS cut,
domain-first, GC rules, >=50 bp spacing, CFD <= 0.6 with 0.7 fallback) and
only changes the *pair* objective:

    max(place_rank)  ->  -min(RS2)  ->  max(screen max CFD)
    ->  sum(screen CFD)  ->  -min(isoform coverage)
    ->  spacing 100-600 bp preferred  ->  GC distance  ->  min(cut_site)

Only genes whose vector is redesigned in this iteration are touched; the
documented Os11g02520/Os12g02440 co-knock pair keeps its v1.5 guides.

Outputs (--out-dir, default results/09_crispr/iteration2):
    guides_selected.tsv, candidate_summary.tsv, off_targets_selected.tsv.gz,
    reselection_changes.tsv (old vs new, per gene)

Usage:
    python modules/crispr/iteration2_reselect.py
    python modules/crispr/iteration2_reselect.py --skip-exact   # dry run
"""
import argparse
import csv
import gzip
import itertools
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "modules" / "crispr"))

from reference import (  # noqa: E402
    OUT_DIR, load_candidates, load_genome, load_locus_transcripts,
    load_paralog_map, load_phenotype_members, load_transcripts,
)
from target_engine import GUIDE_LEN  # noqa: E402
from off_target import OffTargetIndex  # noqa: E402
from on_target import mit_guide_score, mit_hit_score  # noqa: E402
from design_targets import (  # noqa: E402
    COCUT_MIN_IDENTITY, MAX_MM, OFF_MAX_SELECT, GeneIndex,
    _mm_positions, _seed_mm, annotate_off_rows, host_cds_count,
)

COKEEP = {"LOC_Os11g02520", "LOC_Os12g02440"}   # v1.5 documented co-knock pair
HIGH_ASSOC = [
    "LOC_Os05g25770", "LOC_Os01g07120", "LOC_Os01g60640",
    "LOC_Os11g29870", "LOC_Os11g45850",
    "LOC_Os09g25060", "LOC_Os09g25070",
]
OTHER_DIR = OUT_DIR / "other_family_high_assoc"
OTHER_GUIDES_ALL = OTHER_DIR / "phaseA" / "guides_all_scored.tsv.gz"
OTHER_GUIDES_SEL = OTHER_DIR / "phaseA" / "guides_selected.tsv"
OTHER_SUMMARY = OTHER_DIR / "phaseA" / "candidate_summary.tsv"
OTHER_HOMOLOGS = OTHER_DIR / "homologs_per_TF.tsv"

GUIDE_COLS = [
    "candidate", "family", "symbol", "guide_no", "protospacer", "pam",
    "chrom", "guide_start", "guide_end", "strand", "cut_site", "gc_pct",
    "polyt", "pair_len", "bad_mark", "start_base_rule", "region_sel",
    "cds_offset_sel", "in_domain", "place_rank", "isoforms_hit", "coverage",
    "rs2", "off_max_cfd", "off_n_le4mm", "off_sum_cfd", "off_n_gt02cfd",
    "off_n_seed0", "mit_specificity", "off_host_cds", "off_max_cfd_screen",
    "cfd_fallback", "off_max_cfd_nocut", "off_sum_cfd_nocut", "off_n_cocut",
    "off_cocut_in_cds",
]


def log(msg):
    print(f"[iteration2] {msg}", flush=True)


def load_rows(path, gz=False):
    op = gzip.open if gz else open
    with op(path, "rt", encoding="utf-8-sig", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def num(r, key):
    return float(r[key]) if r[key] != "" else 0.0


def pair_key(x, y):
    d = abs(int(x["cut_site"]) - int(y["cut_site"]))
    return (
        max(int(x["place_rank"]), int(y["place_rank"])),
        -min(num(x, "rs2"), num(y, "rs2")),
        max(num(x, "off_max_cfd_screen"), num(y, "off_max_cfd_screen")),
        num(x, "off_sum_cfd_screen") + num(y, "off_sum_cfd_screen"),
        -min(num(x, "coverage"), num(y, "coverage")),
        0 if 100 <= d <= 600 else 1,
        abs(num(x, "gc_pct") - 60.0) + abs(num(y, "gc_pct") - 60.0),
        min(int(x["cut_site"]), int(y["cut_site"])),
    )


def ranked_pairs(pool, max_pairs=400):
    cands = [r for r in pool
             if r["bad_mark"] == "" and r["region_sel"] == "CDS"
             and num(r, "off_max_cfd_screen") <= OFF_MAX_SELECT]
    pairs = []
    for x, y in itertools.combinations(cands, 2):
        if abs(int(x["cut_site"]) - int(y["cut_site"])) < 50:
            continue
        pairs.append((pair_key(x, y), x, y))
    pairs.sort(key=lambda p: p[0])
    return cands, pairs[:max_pairs]


def exact_metrics(row, index, cache):
    ps = row["protospacer"]
    if ps in cache:
        return cache[ps]
    chrom, gs = row["chrom"], int(row["guide_start"])
    hits = [h for h in index.scan_exact(ps, MAX_MM)
            if not (h["mismatches"] == 0 and h["chrom"] == chrom
                    and abs(h["guide_start"] - gs) < GUIDE_LEN)]
    if hits:
        m = {"hit_rows": hits, "off_max_cfd": hits[0]["cfd"],
             "off_n_le4mm": len(hits),
             "off_sum_cfd": round(sum(h["cfd"] for h in hits), 4),
             "off_n_gt02cfd": sum(1 for h in hits if h["cfd"] > 0.2),
             "off_n_seed0": sum(1 for h in hits
                                if _seed_mm(ps, h["off_protospacer"]) == 0),
             "mit_specificity": round(mit_guide_score(
                 [mit_hit_score(_mm_positions(ps, h["off_protospacer"]))
                  for h in hits]), 4)}
    else:
        m = {"hit_rows": [], "off_max_cfd": 0.0, "off_n_le4mm": 0,
             "off_sum_cfd": 0.0, "off_n_gt02cfd": 0, "off_n_seed0": 0,
             "mit_specificity": 100.0}
    cache[ps] = m
    return m


def annotate_risk(row, m, gene_ix, by_locus, cand_set, partners, fam_off):
    risk, cocut, risk_hosts = [], [], {}
    for h in m["hit_rows"]:
        host = gene_ix.host(h["chrom"], h["guide_start"])
        if host and host in partners:
            cocut.append(h)
        else:
            risk.append(h)
    off_n_cocut = len(cocut)
    off_cocut_in_cds = sum(
        1 for h in cocut
        if host_region(by_locus, gene_ix.host(h["chrom"], h["guide_start"]),
                       h["guide_start"]) == "CDS")
    m["off_max_cfd_nocut"] = max((h["cfd"] for h in risk), default=0.0)
    m["off_sum_cfd_nocut"] = round(sum(h["cfd"] for h in risk), 4)
    m["off_n_cocut"] = off_n_cocut
    m["off_cocut_in_cds"] = off_cocut_in_cds
    m["off_host_cds"] = host_cds_count(m["hit_rows"], gene_ix, by_locus)
    m["paralog_risk"] = any(
        fam_off.get(gene_ix.host(h["chrom"], h["guide_start"])) for h in risk)
    for h in cocut:
        host = gene_ix.host(h["chrom"], h["guide_start"])
        risk_hosts[host] = risk_hosts.get(host, 0) + 1
    m["cocut_by_host"] = risk_hosts
    return m


def host_region(by_locus, locus, pos):
    from design_targets import host_region as hr
    return hr(by_locus, locus, pos)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-dir", default=str(OUT_DIR / "iteration2"))
    ap.add_argument("--skip-exact", action="store_true",
                    help="selection only; skip genome-wide exact rescans")
    args = ap.parse_args()
    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    log("loading annotations")
    tx_all = load_transcripts()
    by_locus = load_locus_transcripts(tx_all)
    cand36 = load_candidates(["WRKY", "AP2/ERF", "bZIP"])
    members36 = load_phenotype_members()
    paralogs36 = load_paralog_map()
    cand_set36 = {c[0] for c in cand36}
    paralogs_other = {}
    for r in load_rows(OTHER_HOMOLOGS):
        paralogs_other.setdefault(r["candidate"], []).append(
            (r["homolog_locus"], r["class"], float(r["identity"])))
    cand_other = [r["locus"] for r in load_rows(OTHER_DIR / "phaseA" / "candidates_input.tsv")]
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

    pool36 = load_rows(OUT_DIR / "guides_all_scored.tsv.gz", gz=True)
    pool_other = load_rows(OTHER_GUIDES_ALL, gz=True)
    pools = {"36": {}, "other": {}}
    for r in pool36:
        pools["36"].setdefault(r["locus"], []).append(r)
    for r in pool_other:
        pools["other"].setdefault(r["locus"], []).append(r)

    sel36 = {r["candidate"]: [] for r in load_rows(OUT_DIR / "guides_selected.tsv")}
    for r in load_rows(OUT_DIR / "guides_selected.tsv"):
        sel36[r["candidate"]].append(r)
    sel_other = {}
    for r in load_rows(OTHER_GUIDES_SEL):
        sel_other.setdefault(r["candidate"], []).append(r)
    sum36 = {r["candidate"]: r for r in load_rows(OUT_DIR / "candidate_summary.tsv")}
    sum_other = {r["candidate"]: r for r in load_rows(OTHER_SUMMARY)}

    if not args.skip_exact:
        log("loading genome / building off-target index")
        chroms = sorted({t.chrom for t in tx_all.values()})
        genome = load_genome(chroms)
        index = OffTargetIndex(genome)
        gene_ix = GeneIndex(tx_all)
        log(f"index ready: {len(index.index):,} PAM sites")
    else:
        index = gene_ix = None
    cache = {}

    base_off = load_rows(OUT_DIR / "off_targets_selected.tsv.gz", gz=True)
    new_guides, new_off, new_sum, changes = [], [], [], []
    other_guides, other_off, other_sum = [], [], []
    for locus, (tag, paralogs, cand_set) in batch.items():
        tgt_g, tgt_o, tgt_s = ((new_guides, new_off, new_sum) if tag == "36"
                               else (other_guides, other_off, other_sum))
        pool = pools[tag].get(locus, [])
        if not pool:
            log(f"!! {locus}: empty candidate pool")
            continue
        if locus in COKEEP:
            base = sel36[locus]
            base = sorted(base, key=lambda r: int(r["guide_no"]))
            if len(base) != 2:
                raise SystemExit(f"{locus}: expected 2 baseline guides")
            for r in base:
                tgt_g.append({k: r.get(k, "") for k in GUIDE_COLS})
            srow = sum36[locus]
            tgt_s.append(dict(srow))
            changes.append({
                "gene": locus, "action": "kept (v1.5 co-knock pair)",
                "old_guides": ";".join(r["protospacer"] for r in base),
                "new_guides": ";".join(r["protospacer"] for r in base),
                "old_min_rs2": f"{min(float(r['rs2']) for r in base):.4f}",
                "new_min_rs2": f"{min(float(r['rs2']) for r in base):.4f}",
                "old_max_cfd": f"{max(float(r['off_max_cfd']) for r in base):.4f}",
                "new_max_cfd": f"{max(float(r['off_max_cfd']) for r in base):.4f}",
                "old_spacing": str(abs(int(base[0]["cut_site"]) - int(base[1]["cut_site"]))),
                "new_spacing": str(abs(int(base[0]["cut_site"]) - int(base[1]["cut_site"]))),
                "new_coverage": ";".join(r["coverage"] for r in base),
            })
            for r in base:
                tgt_o.extend(o for o in base_off
                             if o["candidate"] == locus
                             and o["protospacer"] == r["protospacer"])
            continue

        cands, pairs = ranked_pairs(pool)
        chosen = None
        if args.skip_exact:
            chosen = pairs[0]
        else:
            for key, x, y in pairs:
                mx = exact_metrics(x, index, cache)
                my = exact_metrics(y, index, cache)
                if mx["off_max_cfd"] <= OFF_MAX_SELECT and my["off_max_cfd"] <= OFF_MAX_SELECT:
                    chosen = (key, x, y)
                    break
        if chosen is None:
            log(f"!! {locus}: no feasible pair under {OFF_MAX_SELECT}")
            continue
        _, x, y = chosen
        guides = sorted([x, y], key=lambda r: (int(r["place_rank"]), -num(r, "rs2")))
        partners = partners_of(locus, paralogs, cand_set)
        fam_off = {h: cls for h, cls, _id in paralogs.get(locus, [])}
        risk_flag = False
        cocut_tot = {}
        for i, r in enumerate(guides, 1):
            m = exact_metrics(r, index, cache) if index else None
            if m is None:
                m = {"off_max_cfd": num(r, "off_max_cfd_screen"), "hit_rows": [],
                     "off_n_le4mm": 0, "off_sum_cfd": 0.0, "off_n_gt02cfd": 0,
                     "off_n_seed0": 0, "mit_specificity": 0.0,
                     "off_max_cfd_nocut": num(r, "off_max_cfd_screen"),
                     "off_sum_cfd_nocut": 0.0, "off_n_cocut": 0,
                     "off_cocut_in_cds": 0, "off_host_cds": 0,
                     "paralog_risk": False, "cocut_by_host": {}}
            else:
                annotate_risk(r, m, gene_ix, by_locus, cand_set, partners, fam_off)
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
            if index:
                t_sel = {"locus": locus, "family": r["family"],
                         "symbol": r["symbol"], "protospacer": r["protospacer"],
                         "pam": r["pam"]}
                tgt_o.extend(annotate_off_rows(
                    t_sel, m["hit_rows"][:30], gene_ix, by_locus, cand_set,
                    fam_off, partners))

        locus_new = [x for x in tgt_g if x["candidate"] == locus]
        summary = dict(sum36.get(locus) or sum_other.get(locus) or {})
        summary["guides"] = ";".join(
            r["protospacer"] + r["pam"] for r in guides)
        summary["n_selected"] = "2"
        summary["off_max_cfd"] = "{:.4f}".format(
            max(num(g, "off_max_cfd") for g in locus_new))
        summary["off_max_cfd_nocut"] = "{:.4f}".format(
            max(float(g["off_max_cfd_nocut"]) for g in locus_new))
        summary["paralog_offtarget_risk"] = "yes" if risk_flag else "no"
        summary["cfd_fallback"] = "no"
        summary["cocut_partners"] = ";".join(
            f"{h}:{n}" for h, n in sorted(cocut_tot.items()))
        tgt_s.append(summary)

        old = sorted(sel36.get(locus) or sel_other.get(locus) or [],
                     key=lambda r: int(r["guide_no"]))
        old_min = min(float(r["rs2"]) for r in old) if old else 0
        old_max = max(float(r["off_max_cfd"]) for r in old) if old else 0
        old_sp = abs(int(old[0]["cut_site"]) - int(old[1]["cut_site"])) if len(old) == 2 else 0
        changes.append({
            "gene": locus,
            "action": "reselect" if old and [r["protospacer"] for r in old] !=
            [r["protospacer"] for r in guides] else "unchanged",
            "old_guides": ";".join(r["protospacer"] for r in old),
            "new_guides": ";".join(r["protospacer"] for r in guides),
            "old_min_rs2": f"{old_min:.4f}",
            "new_min_rs2": f"{min(num(r, 'rs2') for r in guides):.4f}",
            "old_max_cfd": f"{old_max:.4f}",
            "new_max_cfd": f"{max(float(g['off_max_cfd']) for g in locus_new):.4f}",
            "old_spacing": str(old_sp),
            "new_spacing": str(abs(int(guides[0]["cut_site"]) - int(guides[1]["cut_site"]))),
            "new_coverage": ";".join(r["coverage"] for r in guides),
        })
        log(f"{locus}: min RS2 {old_min:.3f}->{min(num(r,'rs2') for r in guides):.3f}, "
            f"max CFD {old_max:.3f}->{max(float(g['off_max_cfd']) for g in locus_new):.3f}")

    done36 = {r["candidate"] for r in new_guides}
    kept36 = 0
    for locus in sorted(sel36):
        if locus in done36:
            continue
        base = sorted(sel36[locus], key=lambda r: int(r["guide_no"]))
        for r in base:
            new_guides.append({k: r.get(k, "") for k in GUIDE_COLS})
        new_sum.append(dict(sum36[locus]))
        for r in base:
            new_off.extend(o for o in base_off
                           if o["candidate"] == locus
                           and o["protospacer"] == r["protospacer"])
        kept36 += 1
    log(f"carried over baseline guides for {kept36} untouched 36-candidate loci")

    with open(out_dir / "guides_selected.tsv", "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, GUIDE_COLS, delimiter="\t")
        w.writeheader()
        w.writerows(new_guides)
    with open(out_dir / "candidate_summary.tsv", "w", newline="",
              encoding="utf-8") as fh:
        w = csv.DictWriter(fh, list((sum36.get(next(iter(sum36))) or
                                     sum_other.get(next(iter(sum_other)))).keys()),
                           delimiter="\t")
        w.writeheader()
        w.writerows(new_sum)
    if index:
        off_cols = list(new_off[0].keys()) if new_off else [
            "candidate", "family", "symbol", "protospacer", "pam", "off_chrom",
            "off_guide_start", "off_guide_end", "off_strand", "off_pam",
            "off_protospacer", "mismatches", "mismatch_desc", "cfd",
            "off_seed_mm", "mit_hit", "host_locus", "host_region",
            "host_paralog_class", "host_is_candidate", "cocut"]
        with gzip.open(out_dir / "off_targets_selected.tsv.gz", "wt",
                       encoding="utf-8", newline="") as fh:
            w = csv.DictWriter(fh, off_cols, delimiter="\t")
            w.writeheader()
            w.writerows(new_off)
    with open(out_dir / "reselection_changes.tsv", "w", newline="",
              encoding="utf-8") as fh:
        w = csv.DictWriter(fh, list(changes[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(changes)

    if other_guides:
        other_dir = out_dir / "other_family_high_assoc" / "phaseA"
        other_dir.mkdir(parents=True, exist_ok=True)
        with open(other_dir / "guides_selected.tsv", "w", newline="",
                  encoding="utf-8") as fh:
            w = csv.DictWriter(fh, GUIDE_COLS, delimiter="\t")
            w.writeheader()
            w.writerows(other_guides)
        with open(other_dir / "candidate_summary.tsv", "w", newline="",
                  encoding="utf-8") as fh:
            w = csv.DictWriter(fh, list(other_sum[0].keys()), delimiter="\t")
            w.writeheader()
            w.writerows(other_sum)
        if other_off:
            with gzip.open(other_dir / "off_targets_selected.tsv.gz", "wt",
                           encoding="utf-8", newline="") as fh:
                w = csv.DictWriter(fh, list(other_off[0].keys()), delimiter="\t")
                w.writeheader()
                w.writerows(other_off)
        log(f"other-family phaseA: {len(other_guides)} guides, "
            f"{len(other_off)} off rows -> {other_dir}")

    log(f"done: {len(new_guides)} guides, {len(new_off)} off-target rows -> {out_dir}")


if __name__ == "__main__":
    main()
