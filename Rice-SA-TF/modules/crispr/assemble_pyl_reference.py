"""Reconstruct circular public pYL reference models from iteration-2 plans."""
import argparse
from collections import defaultdict
from copy import deepcopy
from pathlib import Path

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import SeqFeature, SimpleLocation
from Bio.SeqRecord import SeqRecord

from constants import (METHOD2_PREFIX17, PROMOTER_CYCLE, PRIMER_GR_R,
                       PRIMER_PGS, PRIMER_PPS, PRIMER_U_F, SGRNA_SCAFFOLD_76,
                       SGRNA_TERMINATOR, golden_gate_pairings)
from iterate_wrky_coknock import read_rows, write_rows
from primer_design import method2_primers, start_base_ok
from reference import revcomp

TEMPLATES = dict(zip(PROMOTER_CYCLE, ("KR029106.1", "KR029108.1", "KR029103.1", "KR029107.1")))
BACKBONES = {"H": "KR029109.1", "B": "KR029110.1"}


def positions(seq, motif):
    return [i for i in range(len(seq)) if seq.startswith(motif, i)]


def only(seq, motif):
    hits = positions(seq, motif)
    if len(hits) != 1:
        raise ValueError(f"Expected one copy of {motif}, found {len(hits)}")
    return hits[0]


def anneal(seq, primer, reverse=False):
    for length in range(len(primer), 14, -1):
        query = primer[-length:]
        hits = positions(seq, revcomp(query) if reverse else query)
        if hits:
            if len(hits) != 1:
                raise ValueError("Position primer has multiple binding sites")
            return hits[0], length
    raise ValueError("Position primer has no unique 15+ nt 3-prime match")


def make_cassette(row, template, pps, pgs):
    promoter, spacer = row["promoter"], row["protospacer"]
    fwd, rev = method2_primers(promoter, spacer)
    if (fwd, rev) != (row["primer_fwd"], row["primer_rev"]):
        raise ValueError("Method 2 primers do not match the design table")
    promoter_anchor = revcomp(METHOD2_PREFIX17[promoter])
    template_end = only(template, promoter_anchor) + len(promoter_anchor)
    scaffold_start = only(template, SGRNA_SCAFFOLD_76 + SGRNA_TERMINATOR)
    uf, gr = only(template, PRIMER_U_F), only(template, revcomp(PRIMER_GR_R))
    if not scaffold_start < gr < uf < template_end:
        raise ValueError("Unexpected circular template orientation")
    added = spacer[1:] if start_base_ok(promoter, spacer) else spacer
    if (revcomp(rev), fwd) != (promoter_anchor + added, added + SGRNA_SCAFFOLD_76[:17]):
        raise ValueError("First-PCR arms do not have the expected overlap")
    first = template[uf:template_end] + added + template[scaffold_start:gr + len(PRIMER_GR_R)]
    forward, reverse = PRIMER_PPS[pps], PRIMER_PGS[pgs]
    lpos, llen = anneal(first, forward)
    rpos, rlen = anneal(first, reverse, reverse=True)
    if lpos + llen >= rpos or rpos + rlen > len(first):
        raise ValueError("Position primer orientation is inconsistent")
    second = forward + first[lpos + llen:rpos] + revcomp(reverse)
    left = only(second, "GGTCTC") + 7
    right = only(second, "GAGACC") - 5
    core = second[left:right]
    guide_start = only(core, promoter_anchor + added + SGRNA_SCAFFOLD_76) + len(promoter_anchor) - 1
    transcript = core[guide_start:guide_start + len(added) + 1]
    if transcript != promoter_anchor[-1] + added:
        raise ValueError("Incorrect transcription start in simulated cassette")
    return dict(core=core, left=second[left:left + 4], right=second[right:right + 4],
                guide_start=guide_start, transcript=transcript, first_bp=len(first),
                second_bp=len(second), pps_anneal_nt=llen, pgs_anneal_nt=rlen)


def feature(start, end, strand, label, kind):
    return SeqFeature(SimpleLocation(start, end, strand=strand),
                      type=kind, qualifiers={"label": [label]})


def assemble(record, vid, variant, cassettes):
    backbone = str(record.seq)
    left, right = only(backbone, "GAGACC") - 5, only(backbone, "GGTCTC") + 7
    if left >= right:
        raise ValueError("Unexpected backbone orientation")
    ccd = [f for f in record.features if "ccdb" in str(f.qualifiers).lower()]
    if not ccd or any(not (left <= int(f.location.start) < int(f.location.end) <= right) for f in ccd):
        raise ValueError("BsaI window does not remove annotated ccdB")
    for (_, a), (_, b) in zip(cassettes, cassettes[1:]):
        if a["right"] != b["left"]:
            raise ValueError("Adjacent cassette overhangs do not match")
    first, last = cassettes[0][1], cassettes[-1][1]
    if (revcomp(last["right"]), revcomp(first["left"])) != (backbone[left:left + 4], backbone[right:right + 4]):
        raise ValueError("Backbone overhangs do not match the reversed cassette array")
    if len({c["left"] for _, c in cassettes} | {last["right"]}) != 5:
        raise ValueError("Overhang sequence is reused across junctions")

    insert = revcomp("".join(c["core"] for _, c in cassettes))
    final = backbone[:left] + insert + backbone[right:]
    circular = final + final[:5]
    if any(site in circular for site in ("GGTCTC", "GAGACC")):
        raise ValueError("The circular product contains a BsaI site")
    shift = len(insert) - (right - left)
    name = f"{vid}_{variant}"
    result = SeqRecord(Seq(final), id=name, name=name,
                       description=f"Public reference-only virtual pYL design on {record.id}",
                       annotations={"molecule_type": "DNA", "topology": "circular",
                                    "comment": "In silico reference model; experimental stock not confirmed."})
    for f in record.features:
        a, b = int(f.location.start), int(f.location.end)
        if f.type == "source" or left <= a < b <= right:
            continue
        if b <= left:
            result.features.append(deepcopy(f))
        elif a >= right:
            shifted = deepcopy(f)
            shifted.location = f.location + shift
            result.features.append(shifted)
        else:
            raise ValueError(f"Backbone feature crosses replacement boundary: {f.type}")
    offset = left + len(insert)
    for row, c in cassettes:
        length = len(c["core"])
        label = f"{row['cassette']}_{row['promoter']}_{row['candidate']}"
        result.features.append(feature(offset - length, offset, -1, label, "misc_feature"))
        g_end = offset - c["guide_start"]
        result.features.append(feature(g_end - len(c["transcript"]), g_end, -1, f"{label}_spacer", "misc_feature"))
        offset -= length
    result.features.sort(key=lambda f: int(f.location.start))
    return result, left, right, len(insert)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--plan", type=Path, required=True)
    parser.add_argument("--public-genbank", type=Path, required=True)
    parser.add_argument("--out-dir", type=Path, required=True)
    args = parser.parse_args()
    refs = SeqIO.to_dict(SeqIO.parse(args.public_genbank, "genbank"))
    for accession in (*TEMPLATES.values(), *BACKBONES.values()):
        record = refs[accession]
        if record.annotations.get("topology") != "circular" or set(str(record.seq)) - set("ACGT"):
            raise ValueError(f"{accession} must be a complete unambiguous circular reference")
    vectors = defaultdict(list)
    for row in read_rows(args.plan):
        vectors[row["vector_id"]].append(row)
    models, checks, products = [], [], []
    for vid, rows in vectors.items():
        rows.sort(key=lambda r: int(r["cassette"]))
        if ([int(r["cassette"]) for r in rows] != [1, 2, 3, 4]
                or [r["promoter"] for r in rows] != PROMOTER_CYCLE):
            raise ValueError("Unexpected cassette order")
        cassettes = []
        for row, (pps, pgs, _) in zip(rows, golden_gate_pairings(4)):
            if row["gg_pair"] != f"{pps}/{pgs}":
                raise ValueError("Plan disagrees with position-primer pairing")
            accession = TEMPLATES[row["promoter"]]
            cassette = make_cassette(row, str(refs[accession].seq), pps, pgs)
            cassettes.append((row, cassette))
            products.append(dict(vector_id=vid, cassette=row["cassette"], template=accession,
                                 promoter=row["promoter"], candidate=row["candidate"],
                                 gg_pair=row["gg_pair"], core_bp=len(cassette["core"]),
                                 **{k: v for k, v in cassette.items() if k != "core"}))
        for variant, accession in BACKBONES.items():
            rec, left, right, inserted = assemble(refs[accession], vid, variant, cassettes)
            models.append(rec)
            checks.append(dict(model=rec.id, public_backbone=accession, backbone_bp=len(refs[accession]),
                               removed_bp=right - left, insert_bp=inserted, total_bp=len(rec),
                               cassette_count=4, array_strand="-", bsai_sites=0,
                               experimental_stock="not_confirmed"))
    args.out_dir.mkdir(parents=True, exist_ok=True)
    SeqIO.write(models, args.out_dir / "reference_models.gb", "genbank")
    SeqIO.write(models, args.out_dir / "reference_models.fasta", "fasta")
    write_rows(args.out_dir / "cassette_checks.tsv", products)
    write_rows(args.out_dir / "assembly_summary.tsv", checks)


if __name__ == "__main__":
    main()
