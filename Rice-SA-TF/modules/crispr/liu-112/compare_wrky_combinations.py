"""Compare WRKY vector combinations after a fresh iteration-1 replay."""
import argparse
import sys
from collections import defaultdict
from itertools import permutations, product
from pathlib import Path

sys.path.append(str(Path(__file__).resolve().parent.parent))

from constants import (PROMOTER_CYCLE, PROMOTER_START_BASE,
                       SGRNA_SCAFFOLD_76, SGRNA_TERMINATOR)
from design_coknock import PAIRS, _vector_digest
from design_targets import GeneIndex, MAX_MM, MIN_CUT_SPACING, OFF_MAX_SELECT
from iterate_wrky_coknock import find_amp, read_rows, write_rows
from off_target import OffTargetIndex
from primer_design import cassette_plan, start_base_ok
from reference import OUT_DIR, load_genome, load_transcripts


def key(g):
    return (g.get("candidate") or g["locus"], g["chrom"], g["guide_start"], g["strand"], g["protospacer"])


def passes_prescreen(old, new):
    return (int(new["place_rank"]) <= int(old["place_rank"])
            and float(new["coverage"]) >= float(old["coverage"])
            and float(new["rs2"]) + 0.05 >= float(old["rs2"])
            and (old["in_domain"] != "yes" or new["in_domain"] == "yes"))


def slot_failures(old, new):
    if key(old) == key(new):
        return ()
    failures = []
    if not passes_prescreen(old, new):
        failures.append("quality")
    if float(new["exact_max_cfd"]) > min(OFF_MAX_SELECT, float(old["exact_max_cfd"])):
        failures.append("exact_cfd")
    if float(new["residual_cfd"]) > float(old["residual_cfd"]):
        failures.append("residual_cfd")
    return tuple(failures)


def order_guides(guides):
    """Maximize matched starts among orders without an internal BsaI site."""
    def valid(order):
        for p, g in zip(PROMOTER_CYCLE, order):
            ps = g["protospacer"]
            transcribed = (ps if start_base_ok(p, ps) else PROMOTER_START_BASE[p] + ps)
            body = transcribed + SGRNA_SCAFFOLD_76 + SGRNA_TERMINATOR
            if "GGTCTC" in body or "GAGACC" in body:
                return False
        return True

    return min((o for o in permutations(guides) if valid(o)),
               key=lambda o: (
                   -sum(start_base_ok(p, g["protospacer"]) for p, g in zip(PROMOTER_CYCLE, o)),
                   sum(key(a) != key(b) for a, b in zip(guides, o)),
               ), default=None)


def summarize(original, chosen, by_gene):
    failures = set()
    for old, new in zip(original, chosen):
        failures.update(slot_failures(old, new))
    if any(abs(int(chosen[i]["cut_site"]) - int(chosen[i + 1]["cut_site"])) < MIN_CUT_SPACING
           for i in (0, 2)):
        failures.add("spacing")
    if len({g["protospacer"] for g in chosen}) != 4:
        failures.add("duplicate_spacer")
    partner_hits = sum(int(g["partner_hits"]) for g in chosen)
    if partner_hits > sum(int(g["partner_hits"]) for g in original):
        failures.add("partner_hits")
    order = order_guides(chosen)
    if order is None:
        failures.add("internal_bsai")
    assays = [find_amp(g, by_gene) for g in chosen]
    covered = sum(a is not None for a in assays)
    if covered != 4:
        failures.add("assay_coverage")
    return order, dict(
        failures=";".join(sorted(failures)) or "none",
        changes=sum(key(a) != key(b) for a, b in zip(original, chosen)),
        qualified_cut_sites=covered,
        matched_starts=sum(start_base_ok(p, g["protospacer"]) for p, g in zip(PROMOTER_CYCLE, order))
        if order else -1,
        exact_max_cfd=max(float(g["exact_max_cfd"]) for g in chosen),
        residual_max_cfd=max(float(g["residual_cfd"]) for g in chosen),
        residual_cfd_sum=round(sum(float(g["residual_cfd"]) for g in chosen), 4),
        partner_hits=partner_hits,
        min_rs2=min(float(g["rs2"]) for g in chosen),
    )


def rescan(row, index, host, partner):
    hits = index.scan_exact(row["protospacer"], MAX_MM)
    loc = (row["chrom"], int(row["guide_start"]), row["strand"])
    own = [h for h in hits if h["mismatches"] == 0
           and (h["chrom"], h["guide_start"], h["strand"]) == loc]
    if len(own) != 1 or own[0]["pam"] != row["pam"]:
        raise ValueError(f"Expected a unique on-target hit at {loc}")
    off = [h for h in hits if h is not own[0]]
    co = [h for h in off if host.host(h["chrom"], h["guide_start"]) == partner]
    return dict(
        exact_max_cfd=max((h["cfd"] for h in off), default=0.0),
        residual_cfd=max((h["cfd"] for h in off if h not in co), default=0.0),
        partner_hits=len(co),
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--iteration1", type=Path, required=True)
    parser.add_argument("--out-dir", type=Path, required=True)
    args = parser.parse_args()
    selected = read_rows(OUT_DIR / "guides_selected.tsv")
    scored = read_rows(OUT_DIR / "guides_all_scored.tsv.gz")
    rescanned = {key(g): g for g in read_rows(args.iteration1 / "guide_rescan.tsv")}
    prior_guides = set(rescanned)
    plans1 = read_rows(args.iteration1 / "vector_plan.tsv")
    base_by_gene = defaultdict(list)
    amp_by_gene = defaultdict(list)
    for g in selected:
        if key(g) in rescanned:
            g.update(rescanned[key(g)])
            base_by_gene[g["candidate"]].append(g)
    for a in read_rows(args.iteration1 / "primer_screen.tsv"):
        amp_by_gene[a["candidate"]].append(dict(a, passes=int(a["passes"])))

    partners = {gene: partner for p in PAIRS for gene, partner in (p["genes"], p["genes"][::-1])}
    missing = [
        g for g in scored if g["locus"] in partners and key(g) not in rescanned and g["rs2"]
        and float(g["off_max_cfd_screen"]) <= OFF_MAX_SELECT
        and any(passes_prescreen(old, g) for old in base_by_gene[g["locus"]])
    ]
    if missing:
        print(f"Rescanning {len(missing)} additional candidates ...", flush=True)
        index = OffTargetIndex(load_genome())
        host = GeneIndex(load_transcripts())
        for g in missing:
            print(f"Scan {g['locus']} {g['guide_start']} {g['strand']}", flush=True)
            new = dict(g, candidate=g["locus"], guide_no="alt")
            new.update(rescan(new, index, host, partners[g["locus"]]))
            rescanned[key(new)] = new

    pool = [dict(g, **rescanned[key(g)], scan_source="iteration1" if key(g) in prior_guides else "iteration2")
            for g in scored if key(g) in rescanned]
    if {key(g) for g in pool} != set(rescanned) or len(pool) != len(rescanned):
        raise ValueError("Rescan rows do not map one-to-one onto scored inputs")
    comparisons, placements, changes, assays = [], [], [], []
    for pair in PAIRS:
        vid, genes = pair["vector_id"], pair["genes"]
        base = [g for gene in genes for g in sorted(base_by_gene[gene], key=lambda g: int(g["guide_no"]))]
        options = [[g for g in pool if g["candidate"] == b["candidate"]
                    and (key(g) == key(b) or g["guide_no"] == "alt")] for b in base]
        legacy = {(p["candidate"], p["protospacer"]) for p in plans1 if p["vector_id"] == vid}
        local = []
        for chosen in product(*options):
            if len({key(g) for g in chosen}) != 4:
                continue
            order, metrics = summarize(base, chosen, amp_by_gene)
            variant = f"V2-{len(local):03}"
            record = dict(
                vector_id=vid, variant=variant, recommended=0,
                matches_iteration1=int({(g["candidate"], g["protospacer"]) for g in chosen} == legacy),
                mapped_cuts=";".join(str(g["cut_site"]) for g in chosen), **metrics,
            )
            local.append((record, chosen, order))
        rec, chosen, order = min(
            (x for x in local if x[0]["failures"] == "none"),
            key=lambda x: (
                -x[0]["matched_starts"], x[0]["residual_max_cfd"], x[0]["partner_hits"],
                x[0]["residual_cfd_sum"], -x[0]["min_rs2"], x[0]["changes"], x[0]["variant"],
            ),
        )
        rec["recommended"] = 1
        comparisons.extend(x[0] for x in local)
        for old, new in zip(base, chosen):
            changes.append(dict(
                vector_id=vid, variant=rec["variant"], candidate=new["candidate"],
                old_cut=old["cut_site"], new_cut=new["cut_site"],
                old_rs2=old["rs2"], new_rs2=new["rs2"],
                old_exact_max_cfd=old["exact_max_cfd"], new_exact_max_cfd=new["exact_max_cfd"],
                old_residual_cfd=old["residual_cfd"], new_residual_cfd=new["residual_cfd"],
                old_partner_hits=old["partner_hits"], new_partner_hits=new["partner_hits"],
            ))
        cassettes, gg = cassette_plan([(i, g["protospacer"]) for i, g in enumerate(order, 1)])
        enzyme, _ = _vector_digest([g["protospacer"] for g in order])
        for g, cassette, (pps, pgs, i) in zip(order, cassettes, gg):
            placements.append(dict(vector_id=vid, variant=rec["variant"], cassette=i,
                                   candidate=g["candidate"], chrom=g["chrom"], cut_site=g["cut_site"],
                                   pam=g["pam"], digest_enzyme=enzyme, gg_pair=f"{pps}/{pgs}", **cassette))
            a = find_amp(g, amp_by_gene)
            assays.append(dict(cassette=i, variant=rec["variant"], assayed_cut_site=g["cut_site"],
                               **{k: v for k, v in a.items() if not k.startswith("seq_primer_")}))
        print(f"{vid}: {len(local)} mappings; winner {rec['variant']}", flush=True)

    fields = (
        "candidate", "guide_no", "protospacer", "pam", "chrom", "guide_start", "guide_end", "strand",
        "cut_site", "coverage", "in_domain", "place_rank", "rs2", "off_max_cfd_screen",
        "exact_max_cfd", "residual_cfd", "partner_hits", "scan_source",
    )
    args.out_dir.mkdir(parents=True, exist_ok=True)
    for name, rows in (
        ("evaluated_guides", [{k: g[k] for k in fields} for g in pool]),
        ("combination_comparison", comparisons), ("guide_deltas", changes),
        ("vector_plan", placements), ("recommended_assays", assays),
    ):
        write_rows(args.out_dir / f"{name}.tsv", rows)


if __name__ == "__main__":
    main()
