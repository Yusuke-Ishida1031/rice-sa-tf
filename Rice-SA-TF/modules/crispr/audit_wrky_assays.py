"""Audit ungapped near-match amplicons and exact between-cut deletion alleles."""
import argparse
from collections import defaultdict
from functools import lru_cache
from pathlib import Path
from time import perf_counter

from iterate_wrky_coknock import read_rows, write_rows
from reference import OUT_DIR, load_genome, revcomp

MAX_PRODUCT = 3000
TERMINAL_BASES = 5


def bindings(seq, oligo):
    """Find both strand alignments with <=1 substitution, without seed pruning."""
    hits = {}
    for direction, probe in (("+", oligo), ("-", revcomp(oligo))):
        mid = len(probe) // 2
        for offset, seed in ((0, probe[:mid]), (mid, probe[mid:])):
            pos = seq.find(seed)
            while pos != -1:
                start = pos - offset
                pos = seq.find(seed, pos + 1)
                end = start + len(probe)
                if start < 0 or end > len(seq):
                    continue
                target = seq[start:end]
                if set(target) - set("ACGT"):
                    continue
                diff = [i for i, (p, t) in enumerate(zip(probe, target)) if p != t]
                if len(diff) <= 1:
                    terminal = any(i >= len(probe) - TERMINAL_BASES if direction == "+"
                                   else i < TERMINAL_BASES for i in diff)
                    hits[start, end, direction] = (len(diff), int(terminal))
    return hits


def pair_products(fwd, rev):
    """Use left-aligned, zero-based half-open coordinates for product intervals."""
    for (f0, f1, fd), fm in sorted(fwd.items()):
        for (r0, r1, rd), rm in sorted(rev.items()):
            if fd == rd:
                continue
            if fd == "+" and f1 <= r0 and r1 - f0 <= MAX_PRODUCT:
                yield (f0, r1, fd), fm, rm
            elif fd == "-" and r1 <= f0 and f1 - r0 <= MAX_PRODUCT:
                yield (r0, f1, fd), fm, rm


def boundary(g):
    """Convert the repository's strand-dependent cut-site label to a slice boundary."""
    return int(g["cut_site"]) - int(g["strand"] == "-")


def simulate_deletion(seq, row, boundaries):
    # The exact deletion is a reference-derived scenario, not a predicted allele.
    left, right = sorted(boundaries)
    size = right - left
    fwd, rev = row["fwd_seq"], row["rev_seq"]
    f0, r0 = int(row["fwd_pos"]) - 1, int(row["rev_pos"]) - 1
    f1, r1 = f0 + len(fwd), r0 + len(rev)
    if (seq[f0:f1], seq[r0:r1], r1 - f0) != (fwd, revcomp(rev), int(row["product_bp"])):
        raise ValueError("Assay positions or wild-type length do not match the reference")
    if f1 > left or r0 < right:
        return size, "", "not_spanning_both_cuts"
    new_amp = seq[f0:left] + seq[right:r1]
    if (new_amp[:len(fwd)], new_amp[-len(rev):]) != (fwd, revcomp(rev)):
        raise ValueError("Unexpected primer anchors on the simulated allele")
    return size, len(new_amp), "predicted_size_shift"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out-dir", type=Path, required=True)
    args = parser.parse_args()
    base = OUT_DIR / "coknock_4cassette" / "iteration2"
    by_key = {(g["candidate"], g["cut_site"]): g for g in read_rows(base / "evaluated_guides.tsv")}
    cuts, assays = defaultdict(list), {}
    for g in read_rows(base / "vector_plan.tsv"):
        cuts[g["candidate"]].append(boundary(by_key[g["candidate"], g["cut_site"]]))
    for r in read_rows(base / "recommended_assays.tsv"):
        key = r["candidate"], r["fwd_name"], r["rev_name"]
        assays.setdefault(key, r)
        if any(r[k] != assays[key][k] for k in ("fwd_seq", "rev_seq", "fwd_pos", "rev_pos")):
            raise ValueError("Assay names refer to different sequences or coordinates")

    t0 = perf_counter()
    genome = load_genome()

    @lru_cache(maxsize=None)
    def scan(chrom, primer):
        return bindings(genome[chrom], primer)

    summaries, raw_products = [], []
    for r in assays.values():
        print(f"Screen {r['vector_id']} {r['fwd_name']} / {r['rev_name']}", flush=True)
        fwd, rev = r["fwd_seq"], r["rev_seq"]
        start = int(r["fwd_pos"]) - 1
        end = start + int(r["product_bp"])
        expected = r["chrom"], start, end, "+"
        products = [(c, *p, fm, rm) for c in genome
                    for p, fm, rm in pair_products(scan(c, fwd), scan(c, rev))]
        matches = [p for p in products if p[:4] == expected and p[4:] == ((0, 0), (0, 0))]
        if len(matches) != 1:
            raise ValueError("The intended reference amplicon was not found uniquely")
        off = [p for p in products if p[:4] != expected]
        key_fields = dict(vector_id=r["vector_id"], candidate=r["candidate"],
                          fwd_name=r["fwd_name"], rev_name=r["rev_name"])
        for chrom, left, right, strand, (fm, ft), (rm, rt) in products:
            raw_products.append(dict(
                **key_fields, chrom=chrom, left_1based=left + 1, right_1based=right, strand=strand,
                bp=right - left, fwd_mismatches=fm, rev_mismatches=rm,
                fwd_terminal_mismatch=ft, rev_terminal_mismatch=rt,
                intended=int((chrom, left, right, strand) == expected),
            ))
        removed, after, state = simulate_deletion(genome[r["chrom"]], r, cuts[r["candidate"]])
        summaries.append(dict(
            **key_fields, intended_product_bp=end - start, extra_products_le1mm=len(off),
            extra_products_both_3prime_exact=sum(not p[4][1] and not p[5][1] for p in off),
            exact_intercut_deletion_bp=removed, simulated_deletion_product_bp=after,
            deletion_state=state,
        ))

    for gene in cuts:
        eligible = [r for r in summaries if r["candidate"] == gene
                    and r["extra_products_le1mm"] == 0 and r["deletion_state"] == "predicted_size_shift"]
        if eligible:
            primary = min(eligible, key=lambda r: (r["intended_product_bp"], r["fwd_name"], r["rev_name"]))
            for r in eligible:
                r["review_status"] = "primary" if r is primary else "backup"
    for r in summaries:
        r.setdefault("review_status", "needs_review")

    args.out_dir.mkdir(parents=True, exist_ok=True)
    write_rows(args.out_dir / "assay_genome_products.tsv", raw_products)
    write_rows(args.out_dir / "assay_comparison.tsv", summaries)
    print(f"Screened {len(summaries)} primer pairs in {perf_counter() - t0:.2f} s", flush=True)


if __name__ == "__main__":
    main()
