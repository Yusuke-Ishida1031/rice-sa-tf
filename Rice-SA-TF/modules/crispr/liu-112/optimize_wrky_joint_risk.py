"""Select combinations with no shared high-CFD residual cut among eligible guides."""
import argparse
import sys
from collections import defaultdict
from pathlib import Path
from time import perf_counter

sys.path.append(str(Path(__file__).resolve().parent.parent))

from design_coknock import PAIRS
from design_targets import GeneIndex, MAX_MM, cut_site
from iterate_wrky_coknock import read_rows, write_rows
from off_target import OffTargetIndex
from reference import load_genome, load_transcripts

HIGH_CFD = 0.2


def joint_metrics(profiles):
    sites, genes = defaultdict(set), defaultdict(set)
    for guide, hits in profiles.items():
        for chrom, boundary, gene in hits:
            sites[chrom, boundary].add(guide)
            if gene:
                genes[gene].add(guide)
    shared = sorted(k for k, members in sites.items() if len(members) > 1)
    return dict(shared_sites=len(shared),
                shared_genes=sum(len(members) > 1 for members in genes.values()),
                site_ids=";".join(f"{chrom}:{pos}" for chrom, pos in shared))


def rank(records):
    eligible = [r for r in records if r["shared_sites"] == 0]
    return min(eligible, key=lambda r: (
        r["shared_genes"], -int(r["matched_starts"]), float(r["residual_max_cfd"]),
        int(r["partner_hits"]), float(r["residual_cfd_sum"]), -float(r["min_rs2"]),
        int(r["changes"]), r["variant"],
    ), default=None)


def scan_profile(row, index, host, partner):
    hits = index.scan_exact(row["protospacer"], MAX_MM)
    identity = row["chrom"], int(row["guide_start"]), row["strand"]
    on = [h for h in hits if h["mismatches"] == 0 and
          (h["chrom"], h["guide_start"], h["strand"]) == identity]
    if len(on) != 1 or on[0]["pam"] != row["pam"]:
        raise ValueError(f"Cannot verify on-target: {identity}")
    remaining = [(h, host.host(h["chrom"], h["guide_start"])) for h in hits if h is not on[0]]
    residual = [(h, gene) for h, gene in remaining if gene != partner]
    observed = (max((h["cfd"] for h, _ in remaining), default=0.0),
                max((h["cfd"] for h, _ in residual), default=0.0),
                len(remaining) - len(residual))
    expected = (float(row["exact_max_cfd"]), float(row["residual_cfd"]), int(row["partner_hits"]))
    if observed != expected:
        raise ValueError(f"Previously evaluated metrics changed for {identity}: {observed} != {expected}")
    # Normalize the strand-dependent label to the same reference boundary.
    return {(h["chrom"], cut_site(h["guide_start"], h["guide_end"], h["strand"])
             - int(h["strand"] == "-"), gene) for h, gene in residual if h["cfd"] >= HIGH_CFD}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--iteration2", type=Path, required=True)
    p.add_argument("--out-dir", type=Path, required=True)
    args = p.parse_args()
    start = perf_counter()
    tables = read_rows(args.iteration2 / "combination_comparison.tsv")
    guides = read_rows(args.iteration2 / "evaluated_guides.tsv")
    eligible, requests = defaultdict(list), {}
    for pair in PAIRS:
        vid, genes = pair["vector_id"], pair["genes"]
        by_gene_cut = {(g["candidate"], g["cut_site"]): g for g in guides if g["candidate"] in genes}
        for row in tables:
            if row["vector_id"] != vid or row["failures"] != "none":
                continue
            cuts = row["mapped_cuts"].split(";")
            if len(cuts) != 4:
                raise ValueError(f"Expected four cuts in {vid}/{row['variant']}")
            keys = tuple(zip((genes[0], genes[0], genes[1], genes[1]), cuts))
            eligible[vid].append((row, keys))
            for k in keys:
                requests[k] = by_gene_cut[k], next(x for x in genes if x != k[0])

    print(f"Loaded {len(tables)} mappings; {sum(map(len, eligible.values()))} passed the original gates.",
          flush=True)
    host = GeneIndex(load_transcripts())
    index = OffTargetIndex(load_genome())
    scans = {}
    for i, (k, (row, partner)) in enumerate(requests.items(), 1):
        t = perf_counter()
        scans[k] = scan_profile(row, index, host, partner)
        print(f"Scanned {i}/{len(requests)} {k[0]}:{k[1]} in {perf_counter() - t:.2f}s", flush=True)

    report, decisions = [], []
    for pair in PAIRS:
        vid = pair["vector_id"]
        local = [dict(vector_id=vid, variant=r["variant"], mapped_cuts=r["mapped_cuts"],
                      matched_starts=r["matched_starts"], residual_max_cfd=r["residual_max_cfd"],
                      partner_hits=r["partner_hits"], residual_cfd_sum=r["residual_cfd_sum"],
                      min_rs2=r["min_rs2"], changes=r["changes"],
                      **joint_metrics({k: scans[k] for k in keys}))
                 for r, keys in eligible[vid]]
        winner = rank(local)
        for r in local:
            r["selected"] = int(r is winner)
        report.extend(local)
        decisions.append(dict(vector_id=vid, original_gate_pass=len(local),
                              joint_gate_pass=sum(r["shared_sites"] == 0 for r in local),
                              selected=winner["variant"] if winner else "",
                              previous_reference=next(
                                  (r["variant"] for r in tables if r["vector_id"] == vid
                                   and r["recommended"] == "1"), ""),
                              decision="selected" if winner else "no_feasible_design"))
    args.out_dir.mkdir(parents=True, exist_ok=True)
    write_rows(args.out_dir / "joint_comparison.tsv", report)
    write_rows(args.out_dir / "selection.tsv", decisions)
    print(f"Completed uncached joint selection in {perf_counter() - start:.2f}s", flush=True)


if __name__ == "__main__":
    main()
