# -*- coding: utf-8 -*-
"""Iteration 2: joint guide optimisation for 4-cassette co-knockout vectors.

The Phase A pipeline picks 2 guides per gene independently (place_rank > RS2 >
...), which is not optimal once two genes are co-delivered on one 4-cassette
vector.  This module re-selects guides jointly per gene pair with the
following hard constraints and objectives:

Hard constraints (unchanged project rules)
- exact max CFD <= 0.6 including expected partner co-cleavage sites;
- bad_mark empty (hard filters already applied in Phase A);
- cut spacing >= 50 bp between the two guides of one gene;
- distinct protospacers; at most one guide per gene pair per homologous cut;
- domain-breaking priority: keep the maximum feasible number of Pfam-domain
  guides per gene (4/4 when available, 2/4 for the near-identical pair where
  only one domain guide per gene passes the gate).

Objective (weighted, 0-1)
- 0.30 mean RS2 + 0.10 min RS2               on-target activity
- 0.15 domain fraction                        loss-of-function assurance
- 0.15 max total CFD safety + 0.05 max residual CFD
- 0.10 residual off-target load (sum CFD)     genome-wide safety
- 0.08 promoter start-base regularity         Method-2 primer regularity
- 0.05 GC preference (45-70%)                 synthesis / activity
- 0.02 effective distinct cut sites           avoid redundant cassettes

Exact off-target verification is cached in work/coknock_exact_cache.json; if
missing, the module rescans the candidates with the exact index in parallel.
"""
import csv
import gzip
import json
import sys
from concurrent.futures import ProcessPoolExecutor
from itertools import combinations, product
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "modules" / "crispr"))

from on_target import mit_guide_score, mit_hit_score  # noqa: E402
from primer_design import method2_primers, tm_gc  # noqa: E402

CACHE_PATH = ROOT / "work" / "coknock_exact_cache.json.gz"
GUIDES_ALL = ROOT / "results" / "09_crispr" / "guides_all_scored.tsv.gz"
BASE_GUIDES = ROOT / "results" / "09_crispr" / "guides_selected.tsv"

WEIGHTS = dict(rs2_mean=.30, rs2_min=.10, dom=.15, max_total=.15,
               sum_res=.10, start=.08, gc=.05, distinct=.02, max_res=.05)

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


def load_meta(pairs, cache):
    genes = {g for p in pairs for g in p["genes"]}
    partner = partner_map(pairs)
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
        meta[key] = {
            **r, "key": key, "own": own, "cocut": cocut, "risk": risk,
            "rest": rest,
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
    gc = float(gc)
    if 45 <= gc <= 70:
        return 0.0
    if gc < 45:
        return (45 - gc) / 45.0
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


def gene_pairs(meta, gene, gene_slot):
    items = [m for m in meta.values() if m["locus"] == gene
             and m["off_max_cfd"] <= 0.6 and m["bad_mark"] == ""]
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
            "start_ok": pair_start_ok(gene, a, b, gene_slot),
            "gc_score": 1.0 - (gc_pen(a["gc_pct"]) + gc_pen(b["gc_pct"])) / 2.0,
        })
    if not out:
        raise SystemExit(f"{gene}: no feasible guide pair under exact gate")
    max_dom = max(p["dom"] for p in out)
    return [p for p in out if p["dom"] == max_dom]


def _clusters(cuts, gap=10):
    cuts = sorted(set(cuts))
    cl = []
    for c in cuts:
        if not cl or c - cl[-1][-1] >= gap:
            cl.append([c])
        else:
            cl[-1].append(c)
    return cl


def distinct_frac(meta, guides, genes):
    vals = []
    for g in genes:
        cuts = []
        partner_guides = 0
        for m in guides:
            if m["locus"] == g:
                cuts.extend(int(h["cut"]) for h in m["own"])
            else:
                cc = [h for h in meta[m["key"]]["cocut"]
                      if h["host"] == g and h["cfd"] >= 0.2]
                if cc:
                    partner_guides += 1
                    cuts.extend(int(h["cut"]) for h in cc)
        target = max(2, 2 + partner_guides)
        vals.append(min(1.0, len(_clusters(cuts)) / target))
    return sum(vals) / len(vals)


def vector_score(meta, x, y, genes):
    guides = [x["a"], x["b"], y["a"], y["b"]]
    mean_rs2 = (x["rs2_mean"] + y["rs2_mean"]) / 2
    min_rs2 = min(x["rs2_min"], y["rs2_min"])
    dom = (x["dom"] + y["dom"]) / 4.0
    max_total = max(x["max_off"], y["max_off"])
    max_res = max(x["max_nc"], y["max_nc"])
    sum_res = x["sum_nc"] + y["sum_nc"]
    start = (x["start_ok"] + y["start_ok"]) / 4.0
    gc = (x["gc_score"] + y["gc_score"]) / 2.0
    dist = distinct_frac(meta, guides, genes)
    s = (WEIGHTS["rs2_mean"] * mean_rs2
         + WEIGHTS["rs2_min"] * min_rs2
         + WEIGHTS["dom"] * dom
         + WEIGHTS["max_total"] * (1 - max_total / 0.6)
         + WEIGHTS["sum_res"] * max(0.0, 1 - sum_res / 10.0)
         + WEIGHTS["start"] * start
         + WEIGHTS["gc"] * gc
         + WEIGHTS["distinct"] * dist
         + WEIGHTS["max_res"] * (1 - max_res / 0.6))
    return s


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
            sc = vector_score(meta, x, y, genes)
            if best is None or sc > best[0]:
                best = (sc, x, y)
        if best is None:
            raise SystemExit(f"{pair['vector_id']}: no feasible combination")
        sc, x, y = best
        out.append({"pair": pair, "score": sc, "x": x, "y": y, "meta": meta})
        print(f"[coknock_opt] {pair['vector_id']} score={sc:.4f} "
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
