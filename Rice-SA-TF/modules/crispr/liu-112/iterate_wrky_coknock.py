"""Compare bounded WRKY dual-KO variants against the unchanged main baseline."""
import argparse
import csv
import gzip
import sys
from collections import defaultdict
from functools import lru_cache
from itertools import permutations
from pathlib import Path

sys.path.append(str(Path(__file__).resolve().parent.parent))

from constants import PROMOTER_CYCLE
from design_coknock import PAIRS, _vector_digest
from design_targets import GeneIndex, MAX_MM, MIN_CUT_SPACING, OFF_MAX_SELECT
from off_target import OffTargetIndex
from primer_design import cassette_plan, design_amplicon, revcomp, start_base_ok
from reference import OUT_DIR, load_genome, load_transcripts


def read_rows(path):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8-sig", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def write_rows(path, rows):
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, rows[0], delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def products(fwd, rev, rev_len):
    """Pair sites on both strands; reverse hits are indexed by left edge."""
    return {
        (chrom, min(left, right), max(left + f_len, right + rev_len) - 1, strand)
        for chrom, left, strand, f_len in fwd
        for rchrom, right, rstrand, _ in rev
        if chrom == rchrom and strand != rstrand
        and ((strand == "+" and left < right) or (strand == "-" and right < left))
        and 0 < max(left + f_len, right + rev_len) - min(left, right) <= 3000
    }


def primer_audit(genome, amplicons, windows):
    @lru_cache(maxsize=None)
    def binding_sites(oligo, window=None):
        sites = set()
        regions = ((c, 0, s) for c, s in genome.items()) if window is None else [window]
        for chrom, offset, seq in regions:
            for strand, needle in (("+", oligo), ("-", revcomp(oligo))):
                if window is None:
                    start = seq.find(needle)
                    while start != -1:
                        sites.add((chrom, offset + start + 1, strand, len(needle)))
                        start = seq.find(needle, start + 1)
                else:
                    # Either half is exact for any ungapped single mismatch.
                    mid = len(needle) // 2
                    for shift, seed in ((0, needle[:mid]), (mid, needle[mid:])):
                        pos = seq.find(seed)
                        while pos != -1:
                            start = pos - shift
                            segment = seq[start:start + len(needle)] if start >= 0 else ""
                            if (len(segment) == len(needle) and
                                    sum(a != b for a, b in zip(needle, segment)) <= 1):
                                sites.add((chrom, offset + start + 1, strand, len(needle)))
                            pos = seq.find(seed, pos + 1)
        return sites

    for row in amplicons:
        fwd, rev = row["fwd_seq"], row["rev_seq"]
        exact = products(binding_sites(fwd), binding_sites(rev), len(rev))
        partner = windows[row["candidate"]]
        near = products(binding_sites(fwd, partner), binding_sites(rev, partner), len(rev))
        left = int(row["fwd_pos"])
        expected = (row["chrom"], left, left + int(row["product_bp"]) - 1, "+")
        row.update(
            exact_products=len(exact), expected_product=int(expected in exact),
            partner_products_le1mm_per_primer=len(near),
            passes=int(exact == {expected} and not near),
        )


def ordered(guides):
    # Keep the documented promoter order (including OsU6a first).
    return min(permutations(guides), key=lambda seq: (
        sum(not start_base_ok(p, g["protospacer"]) for p, g in zip(PROMOTER_CYCLE, seq)),
        sum(a is not b for a, b in zip(guides, seq)),
    ))


def find_amp(g, by_gene):
    cut = int(g["cut_site"])
    matches = [
        a for a in by_gene[g["candidate"]]
        if a["passes"] and int(a["fwd_pos"]) + len(a["fwd_seq"]) <= cut < int(a["rev_pos"])
    ]
    return min(matches, key=lambda a: (
        a["guide_no"] != g.get("guide_no"), int(a["pair_no"]), abs(int(a["product_bp"]) - 1200),
    ), default=None)


def expanded_assays(template, guides, genome, windows):
    gene, chrom = template["candidate"], template["chrom"]
    lo, hi = (f(int(g["cut_site"]) for g in guides) for f in (min, max))
    offset = lo - 801
    seq = genome[chrom][offset:hi + 800]
    rows = []
    for distance in (100, 300, 500, 700):
        left = (lo - offset - distance - 65, lo - offset - distance)
        right = (hi - offset + distance, hi - offset + distance + 65)
        for p in design_amplicon(seq, left, right, n_pairs=3):
            i = len(rows) + 1
            row = dict.fromkeys(template, "")
            row.update({k: p[k] for k in ("fwd_seq", "fwd_tm", "rev_seq", "rev_tm", "product_bp")})
            row.update(vector_id=template["vector_id"], candidate=gene, symbol=template["symbol"],
                       guide_no="new", pair_no=str(i), chrom=chrom,
                       fwd_name=f"{gene}-wide-{i}F", rev_name=f"{gene}-wide-{i}R",
                       fwd_pos=offset + p["fwd_pos"], rev_pos=offset + p["rev_pos"])
            rows.append(row)
    primer_audit(genome, rows, windows)
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out-dir", type=Path, required=True)
    parser.add_argument("--baseline", type=Path, required=True)
    parser.add_argument("--reuse-checks", type=Path,
                        help="Reuse this run's baseline primer and guide checks from a previous output directory.")
    args = parser.parse_args()
    base = args.baseline
    genes = {g for p in PAIRS for g in p["genes"]}
    selected = defaultdict(list)
    for g in read_rows(OUT_DIR / "guides_selected.tsv"):
        if g["candidate"] in genes:
            selected[g["candidate"]].append(g)

    tx = load_transcripts()
    host = GeneIndex(tx)
    genome = load_genome()
    windows = {}
    for pair in PAIRS:
        for gene, partner in (pair["genes"], pair["genes"][::-1]):
            exons = [(t.chrom, a, b) for t in tx.values() if t.locus == partner
                     for a, b in t.exons]
            chrom = exons[0][0]
            start = max(0, min(a for _, a, _ in exons) - 5001)
            end = max(b for _, _, b in exons) + 5000
            windows[gene] = chrom, start, genome[chrom][start:end]

    print("Checking reference amplicon products ...", flush=True)
    amps = read_rows(base / "amplicon_primers.tsv")
    checks = ("exact_products", "expected_product", "partner_products_le1mm_per_primer", "passes")
    if args.reuse_checks:
        prior = [r for r in read_rows(args.reuse_checks / "primer_screen.tsv") if r["guide_no"] != "new"]
        if [{k: v for k, v in r.items() if k not in checks} for r in prior] != amps:
            raise ValueError("Cached primer inputs do not match the baseline")
        for a, r in zip(amps, prior):
            a.update({k: int(r[k]) for k in checks})
    else:
        primer_audit(genome, amps, windows)
    by_gene = defaultdict(list)
    for a in amps:
        by_gene[a["candidate"]].append(a)

    guide_key = lambda g: tuple(g[k] for k in ("candidate", "protospacer", "pam", "chrom", "guide_start", "strand"))
    if args.reuse_checks:
        rescans = {guide_key(r): r for r in read_rows(args.reuse_checks / "guide_rescan.tsv")}
    else:
        print("Preparing full-PAM scan ...", flush=True)
        index = OffTargetIndex(genome)
    scored = read_rows(OUT_DIR / "guides_all_scored.tsv.gz")
    shortlist = []
    assay = []
    variants = []
    plans = []
    for pair in PAIRS:
        vid, pair_genes = pair["vector_id"], pair["genes"]
        baseline = [g for gene in pair_genes for g in selected[gene]]
        candidates = []
        for gene in pair_genes:
            original = {g["protospacer"] for g in selected[gene]}
            eligible = [
                dict(g, candidate=gene, guide_no="alt") for g in scored
                if g["locus"] == gene and g["protospacer"] not in original
                and g["rs2"] and float(g["coverage"]) == 1
                and float(g["off_max_cfd_screen"]) <= OFF_MAX_SELECT
            ]
            quality = lambda g: (int(g["place_rank"]), -float(g["rs2"]),
                                 float(g["off_max_cfd_screen"]), int(g["cut_site"]))
            for initial in ("A", "G"):
                pool = [g for g in eligible if g["protospacer"][0] == initial]
                candidates.extend(sorted(pool, key=quality)[:2])
            candidates.extend(sorted(
                (g for g in eligible if g["protospacer"][0] not in "AG"), key=quality
            )[:1])

        for g in baseline + candidates:
            if args.reuse_checks:
                cached = rescans.pop(guide_key(g))
                g.update(exact_max_cfd=float(cached["exact_max_cfd"]),
                         residual_cfd=float(cached["residual_cfd"]),
                         partner_hits=int(cached["partner_hits"]))
            else:
                print(f"{vid}: scanning {g['candidate']}:{g['guide_start']}:{g['strand']}", flush=True)
                hits = index.scan_exact(g["protospacer"], MAX_MM)
                own = (g["chrom"], int(g["guide_start"]), g["strand"])
                on = [h for h in hits if h["mismatches"] == 0 and
                      (h["chrom"], h["guide_start"], h["strand"]) == own]
                if len(on) != 1 or on[0]["pam"] != g["pam"]:
                    raise ValueError(f"Reference on-target not confirmed: {own}")
                partner = next(x for x in pair_genes if x != g["candidate"])
                off = [h for h in hits if h not in on]
                co = [h for h in off if host.host(h["chrom"], h["guide_start"]) == partner]
                other = [h for h in off if h not in co]
                g.update(exact_max_cfd=max((h["cfd"] for h in off), default=0.0),
                         residual_cfd=max((h["cfd"] for h in other), default=0.0),
                         partner_hits=len(co))
            shortlist.append({k: g[k] for k in (
                "candidate", "guide_no", "protospacer", "pam", "chrom", "guide_start", "guide_end",
                "strand", "cut_site", "coverage", "in_domain", "rs2", "off_max_cfd_screen",
                "exact_max_cfd", "residual_cfd", "partner_hits",
            )})

        for gene in pair_genes:
            if any(find_amp(g, by_gene) is None for g in selected[gene]):
                print(f"{vid}: expanding diagnostic primer search for {gene}", flush=True)
                new_rows = expanded_assays(by_gene[gene][0],
                                           [g for g in baseline + candidates if g["candidate"] == gene],
                                           genome, windows)
                by_gene[gene].extend(new_rows)
                amps.extend(new_rows)

        def metrics(seq, baseline_primers=False):
            chosen = [
                next(a for a in by_gene[g["candidate"]] if
                     a["guide_no"] == g["guide_no"] and a["pair_no"] == "1")
                if baseline_primers else find_amp(g, by_gene)
                for g in seq
            ]
            return dict(
                qualified_assays=sum(bool(a and a["passes"]) for a in chosen),
                matched_starts=sum(start_base_ok(p, g["protospacer"])
                                   for p, g in zip(PROMOTER_CYCLE, seq)),
                domain_guides=sum(g["in_domain"] == "yes" for g in seq),
                min_rs2=min(float(g["rs2"]) for g in seq),
                max_cfd=max(g["exact_max_cfd"] for g in seq),
                max_residual_cfd=max(g["residual_cfd"] for g in seq),
                partner_hits=sum(g["partner_hits"] for g in seq),
            ), chosen

        base_metrics, _ = metrics(baseline, baseline_primers=True)
        options = [("BASE", baseline, base_metrics), ("REUSE", ordered(baseline), None)]
        for candidate in candidates:
            if candidate["exact_max_cfd"] > OFF_MAX_SELECT:
                continue
            for i, g in enumerate(baseline):
                if g["candidate"] != candidate["candidate"]:
                    continue
                peers = [x for x in baseline if x is not g and x["candidate"] == g["candidate"]]
                if (int(candidate["place_rank"]) > int(g["place_rank"])
                        or float(candidate["rs2"]) < float(g["rs2"]) - 0.05
                        or float(candidate["coverage"]) < float(g["coverage"])
                        or any(abs(int(candidate["cut_site"]) - int(x["cut_site"])) < MIN_CUT_SPACING
                               for x in peers)):
                    continue
                seq = list(baseline)
                seq[i] = candidate
                options.append((f"ALT{len(options) - 1:02}", ordered(seq), None))

        evaluated = [(label, seq, values or metrics(seq)[0]) for label, seq, values in options]
        admissible = [(label, seq, v) for label, seq, v in evaluated[1:]
                      if v["max_cfd"] <= base_metrics["max_cfd"]
                      and v["max_residual_cfd"] <= base_metrics["max_residual_cfd"]
                      and v["matched_starts"] >= base_metrics["matched_starts"]]
        winner, seq, _ = min(admissible, key=lambda x: (
            -x[2]["qualified_assays"], -x[2]["matched_starts"],
            x[2]["max_residual_cfd"], x[2]["partner_hits"], -x[2]["min_rs2"],
            x[0] != "REUSE", x[0],
        ))
        for label, order, v in evaluated:
            variants.append(dict(vector_id=vid, variant=label, recommended=int(label == winner),
                                 cut_sites=";".join(g["cut_site"] for g in order), **v))
        records, gg = cassette_plan([(i, g["protospacer"]) for i, g in enumerate(seq, 1)])
        digest, _ = _vector_digest([g["protospacer"] for g in seq])
        _, chosen = metrics(seq)
        for g, rec, (pps, pgs, i), a in zip(seq, records, gg, chosen):
            plans.append(dict(vector_id=vid, variant=winner, cassette=i, candidate=g["candidate"],
                              source_guide_no=g["guide_no"], chrom=g["chrom"], cut_site=g["cut_site"],
                              pam=g["pam"], digest_enzyme=digest, gg_pair=f"{pps}/{pgs}", **rec))
            if a:
                row = {k: v for k, v in a.items() if not k.startswith("seq_primer_")}
                assay.append(dict(cassette=i, variant=winner, assayed_cut_site=g["cut_site"], **row))

    if args.reuse_checks and rescans:
        raise ValueError("Cached guide inputs do not match the shortlist")
    args.out_dir.mkdir(parents=True, exist_ok=True)
    for name, rows in (("primer_screen", amps), ("guide_rescan", shortlist),
                       ("variant_comparison", variants), ("vector_plan", plans)):
        write_rows(args.out_dir / f"{name}.tsv", rows)
    if assay:
        write_rows(args.out_dir / "recommended_assays.tsv", assay)


if __name__ == "__main__":
    main()
