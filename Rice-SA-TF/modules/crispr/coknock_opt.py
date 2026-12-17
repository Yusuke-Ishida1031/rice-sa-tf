# -*- coding: utf-8 -*-
"""Iteration 5 (deep optimisation): joint guide selection for 4-cassette
co-knockout vectors with vector-level union off-target risk.

Improvements over Iteration 2
-----------------------------
1. Off-target risk is evaluated at the *vector* level as the union of genomic
   sites hit by any of the four guides (independent-cleavage union
   ``1 - prod(1 - CFD_i)``), so a shared off-target site is no longer
   double-counted and compounding risk at one site is exposed.
2. CDS-hosted off-target sites are weighted separately (``union_cds``) because
   coding-region off-targets are more deleterious than intergenic ones.
3. Only guides cutting all annotated isoforms (coverage == 1.0) are allowed;
   guides with weak RS2 (< 0.40) are excluded.
4. Cassette primer quality (overall Tm spread and maximum Tm across all eight
   Method-2 primers, plus start-base regularity) is part of the vector score.
5. Hard constraints unchanged: exact max CFD <= 0.6 including expected partner
   co-cleavage, bad_mark empty, >=50 bp spacing within a gene, distinct
   protospacers, maximum feasible domain-breaking guide count.
"""
import csv
import gzip
import json
import math
import sys
from bisect import bisect_left, bisect_right
from concurrent.futures import ProcessPoolExecutor
from itertools import combinations, product
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "modules" / "crispr"))

from on_target import mit_guide_score, mit_hit_score  # noqa: E402
from primer_design import method2_primers, tm_gc  # noqa: E402
from constants import SGRNA_SCAFFOLD_76, SGRNA_TERMINATOR  # noqa: E402

CACHE_PATH = ROOT / "work" / "coknock_exact_cache.json.gz"
GUIDES_ALL = ROOT / "results" / "09_crispr" / "guides_all_scored.tsv.gz"
BASE_GUIDES = ROOT / "results" / "09_crispr" / "guides_selected.tsv"

WEIGHTS = dict(rs2_mean=.30, rs2_min=.10, dom=.15,
               union_sum=.08, union_bio=.15, union_max=.05,
               start=.05, tm=.05, gc=.04,
               exon=.02, hairpin=.01)
MIN_RS2 = 0.40
# rice biological region weights for residual off-target sites
REGION_BIO_WEIGHT = {
    "CDS": 3.0,
    "five_prime_UTR": 1.5, "three_prime_UTR": 1.5,
    "upstream": 1.5, "promoter": 1.5, "downstream": 1.0,
    "intron": 0.5, "intergenic": 0.15,
}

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
OFF_COLS = [
    "candidate", "family", "symbol", "protospacer", "pam", "off_chrom",
    "off_guide_start", "off_guide_end", "off_strand", "off_pam",
    "off_protospacer", "mismatches", "mismatch_desc", "cfd", "off_seed_mm",
    "mit_hit", "host_locus", "host_region", "host_paralog_class",
    "host_is_candidate", "cocut",
]


def partner_map(pairs):
    out = {}
    for pair in pairs:
        a, b = pair["genes"]
        out[a], out[b] = b, a
    return out


def _scan_chunk(chunk):
    from design_targets import GeneIndex, host_region
    from off_target import OffTargetIndex
    from reference import (load_genome, load_locus_transcripts,
                           load_transcripts)
    genome = load_genome([f"Chr{i}" for i in range(1, 13)])
    idx = OffTargetIndex(genome)
    tx = load_transcripts()
    by_locus = load_locus_transcripts(tx)
    gix = GeneIndex(tx)
    out = {}
    for locus, guide in chunk:
        hits = idx.scan_exact(guide, 4)
        rows = []
        for h in hits:
            host = gix.host(h["chrom"], h["guide_start"])
            region = (host_region(by_locus, host, h["guide_start"])
                      if host else "intergenic")
            cut = (h["guide_start"] + 16 if h["strand"] == "+"
                   else h["guide_end"] - 16)
            rows.append({
                "chrom": h["chrom"], "start": h["guide_start"],
                "end": h["guide_end"], "strand": h["strand"],
                "mm": h["mismatches"], "cfd": h["cfd"], "pam": h["pam"],
                "off": h["off_protospacer"], "host": host,
                "region": region, "cut": cut,
            })
        out[f"{locus}|{guide}"] = rows
    return out


def ensure_cache(genes, cache_path=CACHE_PATH):
    cache_path = Path(cache_path)
    if cache_path.exists():
        if cache_path.suffix == ".gz":
            cache = json.loads(gzip.open(cache_path, "rt", encoding="utf-8").read())
        else:
            cache = json.loads(cache_path.read_text(encoding="utf-8"))
    else:
        cache = {}
    rows = list(csv.DictReader(gzip.open(
        GUIDES_ALL, "rt", encoding="utf-8"), delimiter="\t"))
    todo = sorted({
        (r["locus"], r["protospacer"]) for r in rows
        if r["locus"] in genes
        and float(r["off_max_cfd_screen"]) <= 0.6 and r["bad_mark"] == ""
        and f"{r['locus']}|{r['protospacer']}" not in cache
    })
    if todo:
        n = min(8, len(todo))
        chunks = [todo[i::n] for i in range(n)]
        with ProcessPoolExecutor(max_workers=n) as ex:
            for part in ex.map(_scan_chunk, chunks):
                cache.update(part)
        if cache_path.suffix == ".gz":
            with gzip.open(cache_path, "wt", encoding="utf-8") as fh:
                fh.write(json.dumps(cache))
        else:
            cache_path.write_text(json.dumps(cache), encoding="utf-8")
    return cache


def _load_bio_context():
    """Load rice SA RNA-seq expression, SA-associated TF / WRKY family sets,
    transcript structures and promoter TSS maps for biological weighting."""
    from reference import load_locus_transcripts, load_transcripts, revcomp
    expr = {}
    p = ROOT / "results" / "04_expression" / "sa_rnaseq.tsv"
    if p.exists():
        with open(p, encoding="utf-8-sig") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                try:
                    expr[r["gene_id"]] = float(r["base_mean_cpm"])
                except (ValueError, KeyError):
                    pass
    tf = set()
    p = ROOT / "results" / "05_integration" / "top20_TF_per_SA_gene.tsv"
    if p.exists():
        with open(p, encoding="utf-8-sig") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                tf.add(r["tf_id"])
    wrky = set()
    p = ROOT / "results" / "08_homology" / "homologs_per_TF.tsv"
    if p.exists():
        with open(p, encoding="utf-8-sig") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                if r.get("family") == "WRKY":
                    wrky.add(r["homolog_locus"])
    tx_all = load_transcripts()
    by_locus = load_locus_transcripts(tx_all)
    tss_p, tss_m = {}, {}
    for locus, rows in by_locus.items():
        if not rows or not rows[0].exons:
            continue
        t = rows[0]
        tss = t.exons[0][0] if t.strand == "+" else t.exons[-1][1]
        if t.strand == "+":
            tss_p.setdefault(t.chrom, []).append((tss, locus))
        else:
            tss_m.setdefault(t.chrom, []).append((tss, locus))
    for d in (tss_p, tss_m):
        for c in d:
            d[c].sort()
    return expr, tf, wrky, by_locus, tss_p, tss_m


def _promoter_gene(chrom, pos, tss_p, tss_m):
    arr = tss_p.get(chrom, [])
    if arr:
        i = bisect_left(arr, (pos + 1, ""))
        if i < len(arr) and arr[i][0] - pos <= 2000:
            return arr[i][1]
    arr = tss_m.get(chrom, [])
    if arr:
        i = bisect_right(arr, (pos - 1, "\uffff")) - 1
        if i >= 0 and pos - arr[i][0] <= 2000:
            return arr[i][1]
    return ""


def _site_bio_weight(info, chrom, pos, expr, tf, wrky, tss_p, tss_m):
    host = info.get("host") or ""
    region = info.get("region", "intergenic")
    if not host:
        g = _promoter_gene(chrom, pos, tss_p, tss_m)
        if g:
            host = g
            region = "promoter"
        else:
            region = "intergenic"
    rw = REGION_BIO_WEIGHT.get(region, 0.15)
    cpm = expr.get(host, 0.0)
    ef = 1.0 + min(math.log2(1.0 + cpm) / 8.0, 1.0)
    tfw = 2.0 if host in wrky else (1.5 if host in tf else 1.0)
    return rw * ef * tfw, region, host


def _hairpin_stem(ps):
    from reference import revcomp
    best = 0
    n = len(ps)
    for i in range(n):
        for j in range(i + 3, n):
            k = 0
            while i + k < j and j + k < n and ps[i + k] == revcomp(ps[j + k]):
                k += 1
            best = max(best, k)
    return best


def _exon_boundary_dist(by_locus, locus, cut):
    dists = []
    for t in by_locus.get(locus, []):
        for s, e in t.exons:
            if s <= cut <= e:
                dists.append(min(cut - s, e - cut))
    return min(dists) if dists else 0


def load_meta(pairs, cache):
    genes = {g for p in pairs for g in p["genes"]}
    partner = partner_map(pairs)
    expr, tf, wrky, by_locus, tss_p, tss_m = _load_bio_context()
    rows = list(csv.DictReader(gzip.open(
        GUIDES_ALL, "rt", encoding="utf-8"), delimiter="\t"))
    meta = {}
    for r in rows:
        key = f"{r['locus']}|{r['protospacer']}"
        if r["locus"] not in genes or key not in cache:
            continue
        hits = cache[key]
        locus = r["locus"]
        p = partner[locus]
        own = [h for h in hits if h["host"] == locus and h["mm"] == 0]
        rest = [h for h in hits
                if not (h["host"] == locus and h["mm"] == 0)]
        cocut = [h for h in rest if h["host"] == p]
        risk = [h for h in rest if h["host"] != p]
        sites = {}
        for h in risk:
            sk = (h["chrom"], h["start"], h["end"], h["strand"])
            seed_mm = sum(1 for k, (x, y) in enumerate(zip(r["protospacer"], h["off"]))
                          if x != y and 8 <= k <= 19)
            bw, breg, bhost = _site_bio_weight(
                h, h["chrom"], h["start"], expr, tf, wrky, tss_p, tss_m)
            sites[sk] = {"cfd": h["cfd"], "host": h["host"],
                         "region": h["region"], "seed_mm": seed_mm,
                         "bio_weight": round(bw, 4), "bio_region": breg,
                         "bio_host": bhost}
        cut = int(r["cut_site"])
        meta[key] = {
            **r, "key": key, "own": own, "cocut": cocut, "risk": risk,
            "rest": rest, "sites": sites,
            "exon_boundary_dist": _exon_boundary_dist(by_locus, locus, cut),
            "hairpin": _hairpin_stem(r["protospacer"]),
            "off_max_cfd": max((h["cfd"] for h in rest), default=0.0),
            "off_max_cfd_nocut": max((h["cfd"] for h in risk), default=0.0),
            "off_sum_cfd": round(sum(h["cfd"] for h in rest), 4),
            "off_sum_cfd_nocut": round(sum(h["cfd"] for h in risk), 4),
            "off_n_le4mm": len(rest),
            "off_n_gt02cfd": sum(1 for h in rest if h["cfd"] > 0.2),
            "off_n_cocut": len(cocut),
            "off_cocut_in_cds": sum(1 for h in cocut if h["region"] == "CDS"),
        }
    return meta


def gc_pen(gc):
    """Rice CRISPR guide GC window: 40-70% is well supported; penalise
    extreme low-GC (<40%) and high-GC (>70%) guides."""
    gc = float(gc)
    if 40 <= gc <= 70:
        return 0.0
    if gc < 40:
        return (40 - gc) / 20.0
    return (gc - 70) / 30.0


def pair_start_ok(gene, a, b, gene_slot):
    """Number of the gene's two cassette promoters whose start base matches."""
    starts = [a["protospacer"][0], b["protospacer"][0]]
    if gene_slot == 0:      # cassettes 1/2: OsU6a (G) + OsU6c (G)
        return sum(1 for s in starts if s == "G")
    # cassettes 3/4: OsU3 (A) + OsU6b (G)
    if "A" in starts and "G" in starts:
        return 2
    return 1 if ("A" in starts or "G" in starts) else 0


def _primer_opts(gene_slot, a, b):
    proms = ["OsU6a", "OsU6c"] if gene_slot == 0 else ["OsU3", "OsU6b"]
    start_base = {"OsU6a": "G", "OsU6c": "G", "OsU3": "A", "OsU6b": "G"}
    opts = []
    for order in ((a, b), (b, a)):
        ok = 0
        tms = []
        int_risk = 0
        for g, prom in zip(order, proms):
            fwd, rev = method2_primers(prom, g["protospacer"])
            tms += [tm_gc(fwd)[0], tm_gc(rev)[0]]
            ok += (g["protospacer"][0] == start_base[prom])
            body = g["protospacer"] + SGRNA_SCAFFOLD_76 + SGRNA_TERMINATOR
            int_risk += ("ACGCGT" in body) + ("ACTAGT" in body)
        opts.append({"order": order, "ok": ok, "tms": tms,
                     "max_tm": max(tms), "min_tm": min(tms),
                     "int_risk": int_risk})
    return opts


def gene_pairs(meta, gene, gene_slot):
    items = [m for m in meta.values()
             if m["locus"] == gene and m["off_max_cfd"] <= 0.6
             and m["bad_mark"] == "" and m["coverage"] == "1.0"
             and float(m["rs2"]) >= MIN_RS2]
    out = []
    for a, b in combinations(items, 2):
        cuts = sorted(int(x["cut_site"]) for x in (a, b))
        if cuts[1] - cuts[0] < 50:
            continue
        if a["protospacer"] == b["protospacer"]:
            continue
        out.append({
            "gene": gene, "a": a, "b": b,
            "dom": (a["place_rank"] == "0") + (b["place_rank"] == "0"),
            "rs2_mean": (float(a["rs2"]) + float(b["rs2"])) / 2,
            "rs2_min": min(float(a["rs2"]), float(b["rs2"])),
            "max_off": max(a["off_max_cfd"], b["off_max_cfd"]),
            "max_nc": max(a["off_max_cfd_nocut"], b["off_max_cfd_nocut"]),
            "sum_nc": a["off_sum_cfd_nocut"] + b["off_sum_cfd_nocut"],
            "gc_score": 1.0 - (gc_pen(a["gc_pct"]) + gc_pen(b["gc_pct"])) / 2.0,
            "exon_score": (min(1.0, a["exon_boundary_dist"] / 50.0)
                           + min(1.0, b["exon_boundary_dist"] / 50.0)) / 2.0,
            "hairpin_score": (max(0.0, 1.0 - max(0, a["hairpin"] - 4) * 0.2)
                              + max(0.0, 1.0 - max(0, b["hairpin"] - 4) * 0.2)) / 2.0,
            "primer_opts": _primer_opts(gene_slot, a, b),
        })
    if not out:
        raise SystemExit(f"{gene}: no feasible guide pair under exact gate")
    max_dom = max(p["dom"] for p in out)
    return [p for p in out if p["dom"] == max_dom]


def union_risk(guides):
    """Vector-level union of residual off-target sites across all 4 guides."""
    site_infos = {}
    for g in guides:
        for sk, info in g["sites"].items():
            site_infos.setdefault(sk, []).append(info)
    union_sum = union_cds = union_max = union_cds_max = 0.0
    union_bio = union_bio_max = 0.0
    n_gt02 = 0
    seed0_sum = 0.0
    for infos in site_infos.values():
        p = 1.0
        for info in infos:
            p *= (1.0 - min(info["cfd"], 1.0))
        u = 1.0 - p
        union_sum += u
        union_max = max(union_max, u)
        if any(i["host"] and i["region"] == "CDS" for i in infos):
            union_cds += u
            union_cds_max = max(union_cds_max, u)
        bw = max(i.get("bio_weight", 1.0) for i in infos)
        union_bio += u * bw
        union_bio_max = max(union_bio_max, u * bw)
        if u > 0.2:
            n_gt02 += 1
        if any(i["seed_mm"] == 0 for i in infos):
            seed0_sum += u
    return {"union_sum": round(union_sum, 4),
            "union_cds": round(union_cds, 4),
            "union_max": round(union_max, 4),
            "union_cds_max": round(union_cds_max, 4),
            "union_bio": round(union_bio, 4),
            "union_bio_max": round(union_bio_max, 4),
            "n_gt02": n_gt02, "seed0_sum": round(seed0_sum, 4),
            "n_sites": len(site_infos)}


def _best_assignment(x, y):
    best = None
    for ox in x["primer_opts"]:
        for oy in y["primer_opts"]:
            tms = ox["tms"] + oy["tms"]
            ok = ox["ok"] + oy["ok"]
            spread = max(tms) - min(tms)
            max_tm = max(tms)
            key = (-ok, spread, max_tm)
            if best is None or key < best[0]:
                best = (key, ok, spread, max_tm,
                        ox["int_risk"] + oy["int_risk"])
    return best[1:]


def vector_evaluate(meta, x, y, genes):
    guides = [x["a"], x["b"], y["a"], y["b"]]
    ur = union_risk(guides)
    ok, spread, max_tm, int_risk = _best_assignment(x, y)
    mean_rs2 = (x["rs2_mean"] + y["rs2_mean"]) / 2
    min_rs2 = min(x["rs2_min"], y["rs2_min"])
    dom = (x["dom"] + y["dom"]) / 4.0
    max_total = max(x["max_off"], y["max_off"])
    start = ok / 4.0
    tm_score = max(0.0, 1.0 - spread / 15.0
                   - max(0.0, max_tm - 88.0) / 5.0)
    gc = (x["gc_score"] + y["gc_score"]) / 2.0
    exon = (x["exon_score"] + y["exon_score"]) / 2.0
    hairpin = (x["hairpin_score"] + y["hairpin_score"]) / 2.0
    score = (WEIGHTS["rs2_mean"] * mean_rs2
             + WEIGHTS["rs2_min"] * min_rs2
             + WEIGHTS["dom"] * dom
             + WEIGHTS["union_sum"] * max(0.0, 1 - ur["union_sum"] / 10.0)
             + WEIGHTS["union_bio"] * max(0.0, 1 - ur["union_bio"] / 25.0)
             + WEIGHTS["union_max"] * (1 - ur["union_max"] / 0.6)
             + WEIGHTS["start"] * start
             + WEIGHTS["tm"] * tm_score
             + WEIGHTS["gc"] * gc
             + WEIGHTS["exon"] * exon
             + WEIGHTS["hairpin"] * hairpin)
    info = {"score": round(score, 4), "rs2_mean": round(mean_rs2, 4),
            "rs2_min": round(min_rs2, 4), "dom": x["dom"] + y["dom"],
            "max_total": max_total, "start_ok": ok,
            "tm_spread": round(spread, 2), "max_tm": round(max_tm, 2),
            "gc_score": round(gc, 4), "exon_score": round(exon, 4),
            "hairpin_score": round(hairpin, 4),
            "min_exon_dist": min(g["exon_boundary_dist"] for g in guides),
            "max_hairpin": max(g["hairpin"] for g in guides),
            "int_risk": int_risk, **ur}
    return score, info


def select_guides(pairs):
    cache = ensure_cache({g for p in pairs for g in p["genes"]})
    meta = load_meta(pairs, cache)
    out = []
    for pair in pairs:
        genes = pair["genes"]
        pa = gene_pairs(meta, genes[0], 0)
        pb = gene_pairs(meta, genes[1], 1)
        best = None
        for x, y in product(pa, pb):
            if len({x["a"]["protospacer"], x["b"]["protospacer"],
                    y["a"]["protospacer"], y["b"]["protospacer"]}) != 4:
                continue
            sc, info = vector_evaluate(meta, x, y, genes)
            if best is None or sc > best[0]:
                best = (sc, info, x, y)
        if best is None:
            raise SystemExit(f"{pair['vector_id']}: no feasible combination")
        sc, info, x, y = best
        out.append({"pair": pair, "score": sc, "info": info,
                    "x": x, "y": y, "meta": meta})
        print(f"[coknock_opt] {pair['vector_id']} score={sc:.4f} "
              f"rs2={info['rs2_mean']:.3f}/{info['rs2_min']:.3f} "
              f"maxCFD={info['max_total']:.4f} union={info['union_sum']:.3f} "
              f"bio={info['union_bio']:.2f} cds={info['union_cds']:.3f} "
              f"start={info['start_ok']}/4 tmsp={info['tm_spread']:.1f} "
              f"exonMin={info['min_exon_dist']} hpMax={info['max_hairpin']} "
              f"{genes[0]}: {x['a']['protospacer']}/{x['b']['protospacer']} "
              f"{genes[1]}: {y['a']['protospacer']}/{y['b']['protospacer']}")
    return out, meta, cache


def _sort_pair(p):
    return sorted([p["a"], p["b"]],
                  key=lambda m: (int(m["place_rank"]), -float(m["rs2"]),
                                 int(m["cut_site"])))


def assign_cassettes(gene_rows, promoters):
    """Order a gene's two guides onto its two cassette promoters to maximise
    start-base regularity, then minimise Tm spread across all 4 primers."""
    best = None
    for order in (gene_rows, gene_rows[::-1]):
        recs = []
        for row, prom in zip(order, promoters):
            fwd, rev = method2_primers(prom, row["protospacer"])
            ok = (row["protospacer"][0] ==
                  {"OsU6a": "G", "OsU6c": "G", "OsU3": "A", "OsU6b": "G"}[prom])
            recs.append({"row": row, "prom": prom, "fwd": fwd, "rev": rev,
                         "ok": ok,
                         "tms": [tm_gc(fwd)[0], tm_gc(rev)[0]]})
        tms = [t for r in recs for t in r["tms"]]
        key = (-sum(r["ok"] for r in recs), max(tms) - min(tms), max(tms))
        if best is None or key < best[0]:
            best = (key, recs)
    return best[1]


def _guide_out_row(meta_row, guide_no):
    m = meta_row
    rest = m["rest"]
    from design_targets import _mm_positions, _seed_mm
    mit = round(mit_guide_score([
        mit_hit_score(_mm_positions(m["protospacer"], h["off"]))
        for h in rest]), 4) if rest else 100.0
    return {
        "candidate": m["locus"], "family": m["family"],
        "symbol": m["symbol"], "guide_no": guide_no,
        "protospacer": m["protospacer"], "pam": m["pam"],
        "chrom": m["chrom"], "guide_start": m["guide_start"],
        "guide_end": m["guide_end"], "strand": m["strand"],
        "cut_site": m["cut_site"], "gc_pct": m["gc_pct"],
        "polyt": m["polyt"], "pair_len": m["pair_len"],
        "bad_mark": m["bad_mark"], "start_base_rule": "unassigned",
        "region_sel": m["region_sel"], "cds_offset_sel": m["cds_offset_sel"],
        "in_domain": m["in_domain"], "place_rank": m["place_rank"],
        "isoforms_hit": m["isoforms_hit"], "coverage": m["coverage"],
        "rs2": m["rs2"], "off_max_cfd": m["off_max_cfd"],
        "off_n_le4mm": m["off_n_le4mm"], "off_sum_cfd": m["off_sum_cfd"],
        "off_n_gt02cfd": m["off_n_gt02cfd"],
        "off_n_seed0": sum(1 for h in rest
                           if _seed_mm(m["protospacer"], h["off"]) == 0),
        "mit_specificity": mit,
        "off_host_cds": sum(1 for h in rest
                            if h["host"] and h["region"] == "CDS"),
        "off_max_cfd_screen": m.get("off_max_cfd_screen", ""),
        "cfd_fallback": "no",
        "off_max_cfd_nocut": m["off_max_cfd_nocut"],
        "off_sum_cfd_nocut": m["off_sum_cfd_nocut"],
        "off_n_cocut": m["off_n_cocut"],
        "off_cocut_in_cds": m["off_cocut_in_cds"],
    }


def write_outputs(selected, meta, cache, out_dir):
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    # annotation context used by the audit (host candidate flag / paralog class)
    cand_set = set()
    cs_path = ROOT / "results" / "09_crispr" / "candidate_summary.tsv"
    if cs_path.exists():
        with open(cs_path, encoding="utf-8") as fh:
            cand_set = {r["candidate"] for r in csv.DictReader(fh, delimiter="\t")}
    hom_map = {}
    hom_path = ROOT / "results" / "08_homology" / "homologs_per_TF.tsv"
    if hom_path.exists():
        with open(hom_path, encoding="utf-8") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                hom_map.setdefault(r["candidate"], {})[r["homolog_locus"]] = r["class"]
    guide_rows, off_rows = [], []
    for sel in selected:
        pair = sel["pair"]
        x, y = sel["x"], sel["y"]
        for gene_slot, p in ((0, x), (1, y)):
            rows = _sort_pair(p)
            for i, m in enumerate(rows, 1):
                guide_rows.append(_guide_out_row(m, i))
        for m in [x["a"], x["b"], y["a"], y["b"]]:
            p = partner_map([pair])[m["locus"]]
            hits = sorted(
                [h for h in cache[m["key"]]
                 if not (h["host"] == m["locus"] and h["mm"] == 0)],
                key=lambda h: -h["cfd"])[:30]
            from design_targets import _mm_positions
            for h in hits:
                pos = _mm_positions(m["protospacer"], h["off"])
                host = h["host"] or ""
                off_rows.append({
                    "candidate": m["locus"], "family": m["family"],
                    "symbol": m["symbol"], "protospacer": m["protospacer"],
                    "pam": m["pam"], "off_chrom": h["chrom"],
                    "off_guide_start": h["start"], "off_guide_end": h["end"],
                    "off_strand": h["strand"], "off_pam": h["pam"],
                    "off_protospacer": h["off"], "mismatches": h["mm"],
                    "mismatch_desc": ";".join(
                        f"{k + 1}{m['protospacer'][k]}>{h['off'][k]}"
                        for k in pos),
                    "cfd": h["cfd"],
                    "off_seed_mm": sum(1 for k in pos if 8 <= k <= 19),
                    "mit_hit": round(mit_hit_score(pos), 6),
                    "host_locus": host,
                    "host_region": h["region"],
                    "host_paralog_class": hom_map.get(m["locus"], {}).get(host, ""),
                    "host_is_candidate": "yes" if host in cand_set else "no",
                    "cocut": "yes" if h["host"] == p else "no",
                })
    with open(out_dir / "guides_selected.tsv", "w", newline="",
              encoding="utf-8") as fh:
        w = csv.DictWriter(fh, GUIDE_COLS, delimiter="\t")
        w.writeheader()
        w.writerows(guide_rows)
    with gzip.open(out_dir / "off_targets_selected.tsv.gz", "wt",
                   newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, OFF_COLS, delimiter="\t")
        w.writeheader()
        w.writerows(off_rows)
    qc_cols = ["vector_id", "genes", "score", "rs2_mean", "rs2_min", "dom",
               "max_total", "union_sum", "union_cds", "union_max",
               "union_cds_max", "union_bio", "union_bio_max",
               "n_gt02", "seed0_sum", "n_sites",
               "start_ok", "tm_spread", "max_tm", "gc_score",
               "exon_score", "hairpin_score", "min_exon_dist", "max_hairpin",
               "int_risk"]
    qc_rows = []
    for sel in selected:
        pair = sel["pair"]
        info = sel.get("info", {})
        qc_rows.append({
            "vector_id": pair["vector_id"],
            "genes": ";".join(pair["genes"]),
            "score": info.get("score", round(sel.get("score", 0.0), 4)),
            **{k: info.get(k, "") for k in qc_cols if k not in ("vector_id", "genes", "score")},
        })
    with open(out_dir / "vector_qc.tsv", "w", newline="",
              encoding="utf-8") as fh:
        w = csv.DictWriter(fh, qc_cols, delimiter="\t")
        w.writeheader()
        w.writerows(qc_rows)
    print(f"[coknock_opt] wrote {len(guide_rows)} guides, "
          f"{len(off_rows)} off-target rows -> {out_dir}")


def main(pairs):
    selected, meta, cache = select_guides(pairs)
    write_outputs(selected, meta, cache,
                  ROOT / "results" / "09_crispr" / "coknock_4cassette")
    return selected


if __name__ == "__main__":
    from design_coknock import PAIRS
    main(PAIRS)
