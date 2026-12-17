"""Audit hit distributions for the strict WRKY designs and named alternatives."""
import argparse
from collections import defaultdict
from pathlib import Path
from time import perf_counter

from design_coknock import PAIRS
from design_targets import GeneIndex, MAX_MM, cut_site
from iterate_wrky_coknock import read_rows, write_rows
from off_target import OffTargetIndex
from reference import OUT_DIR, load_genome, load_transcripts

REVIEW = {"COK01": ("ALT01",), "COK02": ("BASE", "ALT02")}
HIGH_CFD = 0.2


def load_review(base):
    guides = {(r["chrom"], r["cut_site"]): r
              for r in read_rows(base / "iteration2" / "evaluated_guides.tsv")}
    plan = read_rows(base / "iteration2" / "vector_plan.tsv")
    v1 = {(r["vector_id"], r["variant"]): r for r in read_rows(base / "iteration1" / "variant_comparison.tsv")}
    layouts = {}
    for pair in PAIRS:
        vid = pair["vector_id"]
        strict = [guides[(r["chrom"], r["cut_site"])] for r in plan if r["vector_id"] == vid]
        by_cut = defaultdict(list)
        for guide in guides.values():
            if guide["candidate"] in pair["genes"]:
                by_cut[guide["cut_site"]].append(guide)
        layouts[(vid, "strict")] = strict
        for alternate in REVIEW[vid]:
            coordinates = v1[vid, alternate]["cut_sites"].split(";")
            if any(len(by_cut[c]) != 1 for c in coordinates):
                raise ValueError(f"Ambiguous coordinates for {vid}/{alternate}")
            layouts[(vid, alternate)] = [by_cut[c][0] for c in coordinates]
        for (vector, _), rows in layouts.items():
            if vector != vid:
                continue
            if sorted(g["candidate"] for g in rows) != sorted(pair["genes"] * 2):
                raise ValueError("Variant does not contain two guides per intended gene")
    return layouts


def summarize(hits):
    residual = [h for h in hits if h["classification"] == "residual"]
    by_gene, by_cut = defaultdict(set), defaultdict(set)
    for h in residual:
        if h["cfd"] >= HIGH_CFD:
            if h["host_gene"]:
                by_gene[h["host_gene"]].add(h["source_cut"])
            by_cut[h["chrom"], h["hit_cut"], h["strand"]].add(h["source_cut"])
    shared = sorted(g for g, guides in by_gene.items() if len(guides) >= 2)
    return dict(
        guide_hit_pairs=len(residual),
        unique_residual_sites=len({(h["chrom"], h["hit_cut"], h["strand"]) for h in residual}),
        residual_high_pairs=sum(h["cfd"] >= HIGH_CFD for h in residual),
        residual_cds_pairs=sum(h["cut_in_host_cds"] for h in residual),
        residual_high_cds_pairs=sum(h["cut_in_host_cds"] and h["cfd"] >= HIGH_CFD for h in residual),
        residual_cfd_sum=round(sum(h["cfd"] for h in residual), 4),
        max_residual_cfd=max((h["cfd"] for h in residual), default=0.0),
        shared_high_gene_count=len(shared),
        shared_high_genes=";".join(shared) or "none",
        shared_high_site_count=sum(len(guides) >= 2 for guides in by_cut.values()),
        partner_pairs=sum(h["classification"] == "partner" for h in hits),
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out-dir", type=Path, required=True)
    args = parser.parse_args()
    layouts = load_review(OUT_DIR / "coknock_4cassette")
    partners = {g: p for d in PAIRS for g, p in (d["genes"], d["genes"][::-1])}
    t0 = perf_counter()
    genome = load_genome()
    transcripts = load_transcripts()
    host = GeneIndex(transcripts)
    cds = defaultdict(set)
    for t in transcripts.values():
        cds[t.locus].update((s[0], s[1]) for s in t.cds)
    index = OffTargetIndex(genome)
    print(f"Reference index ready in {perf_counter() - t0:.2f} s", flush=True)

    chosen = {row["cut_site"]: row for rows in layouts.values() for row in rows}
    if len(chosen) != len({(r["chrom"], r["cut_site"]) for rows in layouts.values() for r in rows}):
        raise ValueError("Guide scan identifiers overlap across chromosomes")
    scan, details, summary, per_guide = {}, [], [], []
    for n, (source_cut, g) in enumerate(chosen.items(), 1):
        timer = perf_counter()
        print(f"Scan {n}/{len(chosen)}: {g['candidate']} {source_cut}", flush=True)
        hits = index.scan_exact(g["protospacer"], MAX_MM)
        loc = (g["chrom"], int(g["guide_start"]), g["strand"])
        on = [h for h in hits if (h["chrom"], h["guide_start"], h["strand"]) == loc
              and h["mismatches"] == 0 and h["pam"] == g["pam"]]
        if len(on) != 1:
            raise ValueError(f"Expected exactly one reference on-target for {loc}")
        residual = []
        for h in hits:
            if h is on[0]:
                continue
            gene = host.host(h["chrom"], h["guide_start"])
            cut = cut_site(h["guide_start"], h["guide_end"], h["strand"])
            residual.append(dict(
                source_gene=g["candidate"], source_cut=source_cut, chrom=h["chrom"],
                hit_cut=cut, strand=h["strand"], guide_start=h["guide_start"], pam=h["pam"],
                mismatches=h["mismatches"], cfd=h["cfd"], host_gene=gene,
                cut_in_host_cds=int(any(a <= cut <= b for a, b in cds.get(gene, ()))),
                classification="partner" if gene == partners[g["candidate"]] else "residual",
            ))
        metrics = summarize(residual)
        if (metrics["max_residual_cfd"] != float(g["residual_cfd"])
                or metrics["partner_pairs"] != int(g["partner_hits"])
                or max((h["cfd"] for h in residual), default=0.0) != float(g["exact_max_cfd"])):
            raise ValueError(f"Iteration-2 scan metrics do not reproduce for {source_cut}")
        scan[source_cut] = residual
        details.extend(residual)
        per_guide.append(dict(source_gene=g["candidate"], source_cut=source_cut, **metrics))
        print(f"Done {n}/{len(chosen)} in {perf_counter() - timer:.2f} s", flush=True)

    for (vid, label), guides in layouts.items():
        cuts = [g["cut_site"] for g in guides]
        combined = [h for coordinate in cuts for h in scan[coordinate]]
        summary.append(dict(vector_id=vid, comparison=label, source_cuts=";".join(cuts), **summarize(combined)))
    args.out_dir.mkdir(parents=True, exist_ok=True)
    write_rows(args.out_dir / "offtarget_hits.tsv", details)
    write_rows(args.out_dir / "offtarget_guide_summary.tsv", per_guide)
    write_rows(args.out_dir / "offtarget_design_comparison.tsv", summary)
    print(f"Total off-target audit seconds: {perf_counter() - t0:.2f}", flush=True)


if __name__ == "__main__":
    main()
