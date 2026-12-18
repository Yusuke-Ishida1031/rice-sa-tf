# -*- coding: utf-8 -*-
"""Build the final pYLCRISPR/Cas9-MH/B expression-vector plan for an iteration
following the monocot pYL protocol (2014 edition, unpublished lab manual).

Only derived primer/assembly tables are written to the repository; the manual
itself is NOT copied or referenced on disk by this script.

Conventions taken from the manual:
- Promoter order by target count (section 4.4):
    2 targets: U3-U6a; 4 targets: U3-U6a-U6b-U6c (also full table for 1-8).
- 19/20-nt rule: if base 20 upstream of NGG matches the promoter start base
  (U3 -> A, U6 -> G), use 19 nt; otherwise use 20 nt (already implemented by
  primer_design.method2_primers).
- Overlapping-PCR cassette primers per target: gR-T# and U#-T#.
- Second-round position primers (section 4.3), verbatim sequences, with the
  first cassette using B1' (CTCG overhang) and the last cassette using BL
  (ACCG overhang).
- One-pot BsaI + T4 ligase Golden Gate ("边切边连", step 10) into uncut
  pYLCRISPR/Cas9-MH (HPT) or pYLCRISPR/Cas9-MB (Bar).

Inputs: results/09_crispr/iteration<N>/{coknock_4cassette,high_assoc_2cassette,
other_family_high_assoc}/vector_plan.tsv (selected guides of that iteration).
Outputs: results/09_crispr/iteration<N>/pyl_docx_build/
  pyl_vector_plan.tsv          40 cassettes / 18 vectors, final promoters and
                               both primer rounds
  pyl_vector_summary.tsv       18 vectors, one row each
  pyl_primers_order.tsv        order-ready oligo list
  pyl_second_round_primers.tsv all 16 manual position primers (used flag)

Usage: python modules/crispr/pyl_docx_vectors.py [--iteration 4]
"""
import argparse
import csv
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "modules" / "crispr"))

from constants import (  # noqa: E402
    PRIMER_CAS9_F, PRIMER_CAS9_R, PRIMER_GR_R, PRIMER_SP_L1, PRIMER_SP_L2,
    PRIMER_SP_R, PRIMER_U_F,
)
from primer_design import method2_primers, start_base_ok, tm_gc  # noqa: E402
from reference import revcomp  # noqa: E402

ITER = ROOT / "results" / "09_crispr" / "iteration4"
OUT_DIR = ITER / "pyl_docx_build"

# ---------------------------------------------------------------- manual 4.4
PROMOTER_ORDER = {
    1: ["OsU3"],
    2: ["OsU3", "OsU6a"],
    3: ["OsU3", "OsU6a", "OsU6b"],
    4: ["OsU3", "OsU6a", "OsU6b", "OsU6c"],
    5: ["OsU3", "OsU3", "OsU6a", "OsU6b", "OsU6c"],
    6: ["OsU3", "OsU3", "OsU6a", "OsU6a", "OsU6b", "OsU6c"],
    7: ["OsU3", "OsU3", "OsU6a", "OsU6a", "OsU6b", "OsU6b", "OsU6c"],
    8: ["OsU3", "OsU3", "OsU6a", "OsU6a", "OsU6b", "OsU6b", "OsU6c", "OsU6c"],
}

# ------------------------------------------------- manual 4.3 (verbatim seqs)
# Upstream (U) position primers, T1..T8; overhang = bases 14-17 (1-based).
DOCX_U = {
    1: ("Uctcg-B1'", "TTCAGAGGTCTCTCTCGCACTGGAATCGGCAGCAAAGG"),
    2: ("Uctga-B2'", "TTCAGAGGTCTCTCTGACACTGGAATCGGCAGCAAAGG"),
    3: ("Uaaga-B3'", "TTCAGAGGTCTCTAAGACACTGGAATCGGCAGCAAAGG"),
    4: ("Ugact-B4'", "TTCAGAGGTCTCTGACTCACTGGAATCGGCAGCAAAGG"),
    5: ("Uggac-B5'", "TTCAGAGGTCTCTGGACCACTGGAATCGGCAGCAAAGG"),
    6: ("Utctg-B6'", "TTCAGAGGTCTCTTCTGCACTGGAATCGGCAGCAAAGG"),
    7: ("Uaggt-B7'", "TTCAGAGGTCTCTAGGTCACTGGAATCGGCAGCAAAGG"),
    8: ("Ucgct-B8'", "TTCAGAGGTCTCTCGCTCACTGGAATCGGCAGCAAAGG"),
}
# Downstream (gR) junction reverse primers; index 8 is gRcggt-BL used for the
# last cassette of every array (replaces B9 as there is no 9th position).
DOCX_GR = {
    1: ("gRctga-B2", "AGCGTGGGTCTCGTCAGGGTCCATCCACTCCAAGCTC"),
    2: ("gRaaga-B3", "AGCGTGGGTCTCGTCTTGGTCCATCCACTCCAAGCTC"),
    3: ("gRgact-B4", "AGCGTGGGTCTCGAGTCGGTCCATCCACTCCAAGCTC"),
    4: ("gRggac-B5", "AGCGTGGGTCTCGGTCCGGTCCATCCACTCCAAGCTC"),
    5: ("gRtctg-B6", "AGCGTGGGTCTCGCAGAGGTCCATCCACTCCAAGCTC"),
    6: ("gRaggt-B7", "AGCGTGGGTCTCGACCTGGTCCATCCACTCCAAGCTC"),
    7: ("gRcgct-B8", "AGCGTGGGTCTCGAGCGGGTCCATCCACTCCAAGCTC"),
    8: ("gRcggt-BL", "AGCGTGGGTCTCGACCGGGTCCATCCACTCCAAGCTC"),
}

# Manual page 11 cassette sizes: promoter sgRNA cassette bp (BsaI-cut bp).
# The manual prints U6c-gRNA=924 bp (984 bp), which is arithmetically
# impossible (cut product must be shorter); 894 is used as the BsaI-cut size.
CASSETTE_SIZE = {
    "OsU3": (564, 534),
    "OsU6a": (629, 599),
    "OsU6b": (515, 485),
    "OsU6c": (924, 894),
}
CASSETTE_SIZE_NOTE = {
    "OsU6c": "manual prints '924 bp (984 bp)'; cut size assumed 894 bp",
}

VECTOR_ORDER = (
    [("coknock_4cassette", "COK01"), ("coknock_4cassette", "COK02")]
    + [("high_assoc_2cassette", f"SG{i:02d}") for i in range(1, 6)]
    + [("other_family_high_assoc", f"SG{i:02d}") for i in range(6, 17)]
)

PLAN_COLS = [
    "vector_id", "vector_name", "candidate", "family", "symbol",
    "cassette_no", "gene_guide_no", "promoter", "protospacer", "pam",
    "chrom", "guide_start", "guide_end", "strand", "cut_site", "rs2",
    "gc_pct", "off_max_cfd", "start_base_rule",
    "overlap_primer_fwd_name", "overlap_primer_fwd", "overlap_primer_fwd_tm",
    "overlap_primer_rev_name", "overlap_primer_rev", "overlap_primer_rev_tm",
    "second_pcr_fwd_name", "second_pcr_fwd_seq", "second_pcr_fwd_overhang",
    "second_pcr_rev_name", "second_pcr_rev_seq", "second_pcr_rev_overhang",
    "junction_pair", "cassette_bp_docx", "cassette_bsai_bp_docx",
    "cassette_size_note",
]
SUMMARY_COLS = [
    "vector_id", "vector_name", "n_cassettes", "promoters", "protospacers",
    "start_base_rules", "second_pcr_primer_pairs", "cassette_sizes_docx",
    "expected_asci_bp_approx", "backbone_options", "one_pot_mix",
    "colony_pcr_primary", "colony_pcr_alt", "junction_pcr_pairs",
    "sequencing_note",
]
ORDER_COLS = [
    "group", "vector_id", "candidate", "symbol", "name", "seq", "len", "tm",
    "gc", "note",
]
SECOND_COLS = [
    "primer_name", "role", "position", "overhang", "seq", "len", "tm", "gc",
    "bsai_site", "used_in_current_batch", "note",
]


def _overhang(seq):
    """4-nt BsaI overhang of a manual position primer (after GGTCTC N)."""
    assert seq[6:12] == "GGTCTC", seq
    return seq[13:17]


def _check_manual_primers():
    for i in range(1, 9):
        name, seq = DOCX_U[i]
        assert len(seq) == 38, (name, len(seq))
        assert _overhang(seq) == [
            "CTCG", "CTGA", "AAGA", "GACT", "GGAC", "TCTG", "AGGT", "CGCT"
        ][i - 1], (name, seq)
        name, seq = DOCX_GR[i]
        assert len(seq) == 37, (name, len(seq))
        want = ["TCAG", "TCTT", "AGTC", "GTCC", "CAGA", "ACCT", "AGCG", "ACCG"][i - 1]
        assert _overhang(seq) == want, (name, seq)
        if i <= 7:
            assert revcomp(_overhang(DOCX_GR[i][1])) == _overhang(DOCX_U[i + 1][1])
    assert DOCX_GR[8][0] == "gRcggt-BL"
    assert DOCX_GR[8][1].endswith("ACCGGGTCCATCCACTCCAAGCTC")


_check_manual_primers()


def load_vectors():
    """[(vector_id, vector_name, rows)] in delivery order."""
    cache = {}
    for sub, vid in VECTOR_ORDER:
        path = ITER / sub / "vector_plan.tsv"
        rows_all = list(csv.DictReader(open(path, encoding="utf-8"), delimiter="\t"))
        rows = [r for r in rows_all if r["vector_id"] == vid]
        rows.sort(key=lambda r: int(r["cassette_no"]))
        assert len(rows) in (2, 4), (vid, len(rows))
        cache[vid] = (vid, rows[0]["vector_name"], rows)
    return [cache[vid] for _, vid in VECTOR_ORDER]


def _order(group, vid, candidate, symbol, name, seq, note):
    t, gc = tm_gc(seq)
    return {
        "group": group, "vector_id": vid, "candidate": candidate,
        "symbol": symbol, "name": name, "seq": seq, "len": len(seq),
        "tm": t, "gc": gc, "note": note,
    }


def main():
    global ITER, OUT_DIR
    ap = argparse.ArgumentParser()
    ap.add_argument("--iteration", type=int, default=4)
    args = ap.parse_args()
    ITER = ROOT / "results" / "09_crispr" / f"iteration{args.iteration}"
    OUT_DIR = ITER / "pyl_docx_build"
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    vectors = load_vectors()
    plan_rows, summary_rows, order_rows = [], [], []
    used_second = set()

    for vid, vname, rows in vectors:
        n = len(rows)
        promoters = PROMOTER_ORDER[n]
        protos, rule_list, pair_list, size_list, size_cut_list = [], [], [], [], []
        cassette_names = []
        for idx, (row, prom) in enumerate(zip(rows, promoters), 1):
            ps = row["protospacer"]
            assert len(ps) == 20, (vid, ps)
            ok = start_base_ok(prom, ps)
            fwd, rev = method2_primers(prom, ps)
            fwd_name = f"{vid}-gRT{idx}"
            rev_name = f"{vid}-{prom}T{idx}"
            u_name, u_seq = DOCX_U[idx]
            if idx < n:
                g_name, g_seq = DOCX_GR[idx]
            else:
                g_name, g_seq = DOCX_GR[8]
            u_ov, g_ov = _overhang(u_seq), _overhang(g_seq)
            pair_label = f"{u_name}/{g_name}"
            used_second.add(u_name)
            used_second.add(g_name)
            size, size_cut = CASSETTE_SIZE[prom]
            plan_rows.append({
                "vector_id": vid, "vector_name": vname,
                "candidate": row["candidate"], "family": row["family"],
                "symbol": row["symbol"], "cassette_no": idx,
                "gene_guide_no": row["gene_guide_no"], "promoter": prom,
                "protospacer": ps, "pam": row["pam"], "chrom": row["chrom"],
                "guide_start": row["guide_start"], "guide_end": row["guide_end"],
                "strand": row["strand"], "cut_site": row["cut_site"],
                "rs2": row["rs2"], "gc_pct": row["gc_pct"],
                "off_max_cfd": row["off_max_cfd"],
                "start_base_rule": "ok (19 nt)" if ok else "mismatch (20 nt)",
                "overlap_primer_fwd_name": fwd_name,
                "overlap_primer_fwd": fwd,
                "overlap_primer_fwd_tm": tm_gc(fwd)[0],
                "overlap_primer_rev_name": rev_name,
                "overlap_primer_rev": rev,
                "overlap_primer_rev_tm": tm_gc(rev)[0],
                "second_pcr_fwd_name": u_name, "second_pcr_fwd_seq": u_seq,
                "second_pcr_fwd_overhang": u_ov,
                "second_pcr_rev_name": g_name, "second_pcr_rev_seq": g_seq,
                "second_pcr_rev_overhang": g_ov,
                "junction_pair": pair_label,
                "cassette_bp_docx": size,
                "cassette_bsai_bp_docx": size_cut,
                "cassette_size_note": CASSETTE_SIZE_NOTE.get(prom, ""),
            })
            protos.append(ps)
            rule_list.append("19nt" if ok else "20nt")
            pair_list.append(f"{fwd_name}+{rev_name}->{pair_label}")
            size_list.append(str(size))
            size_cut_list.append(str(size_cut))
            cassette_names.append(
                f"T{idx}:{prom}-{ps} ({u_name}/{g_name})")
            order_rows.append(_order(
                "overlap_pcr_cassette", vid, row["candidate"], row["symbol"],
                fwd_name, fwd,
                f"overlap PCR fwd, cassette {idx} ({prom}); target+scaffold17; "
                + ("19 nt target (start-base matched)" if ok else "20 nt target (start-base mismatch)")))
            order_rows.append(_order(
                "overlap_pcr_cassette", vid, row["candidate"], row["symbol"],
                rev_name, rev,
                f"overlap PCR rev, cassette {idx} ({prom}); RC(target)+promoter17"))

        # cassette-junction PCR pairs: forward primer of cassette i with reverse
        # primer of cassette i+1 (manual step 13 equivalent in this pipeline)
        junction_pcrs = []
        for i in range(n - 1):
            junction_pcrs.append(
                f"{vid}-gRT{i + 1}+{vid}-{promoters[i + 1]}T{i + 2}")
        asci_bp = sum(int(x) for x in size_cut_list)
        if n == 2:
            mix = "20-30 ng 2nd-PCR products + 60-80 ng uncut pYLCRISPR/Cas9-MH/B"
        else:
            mix = "60-70 ng 2nd-PCR products + 60-80 ng uncut pYLCRISPR/Cas9-MH/B"
        summary_rows.append({
            "vector_id": vid, "vector_name": vname, "n_cassettes": n,
            "promoters": ">".join(promoters),
            "protospacers": "; ".join(protos),
            "start_base_rules": "; ".join(rule_list),
            "second_pcr_primer_pairs": " | ".join(
                f"T{i}:{DOCX_U[i][0]}/{DOCX_GR[i][0] if i < n else DOCX_GR[8][0]}"
                for i in range(1, n + 1)),
            "cassette_sizes_docx": "; ".join(size_list),
            "expected_asci_bp_approx": asci_bp,
            "backbone_options": "pYLCRISPR/Cas9-MH (HPT) or -MB (Bar); same primers and Golden Gate",
            "one_pot_mix": mix + "; 15 uL; 10 U BsaI 37C 10 min; ATP to 1 mM; 35 U T4 ligase; 37C 5min/10C 5min/20C 5min x10-15",
            "colony_pcr_primary": f"SP-R + {vid}-{promoters[0]}T1",
            "colony_pcr_alt": f"{vid}-gRT{n} + SP2 (manual page-2 figure; confirm SP2 seq) or last-cassette fwd + vector-seq primer",
            "junction_pcr_pairs": "; ".join(junction_pcrs),
            "sequencing_note": (
                "sequence each target with its specific upstream primer; "
                "U6c cassette (long 742 bp promoter) as last cassette: use SP2"
                if "OsU6c" in promoters else
                "sequence each target with its specific upstream primer"),
        })

        # order rows for the second-round primers used in this vector are added
        # once globally below; cassette rows already appended above.

    # ---- docx second-round reference table (all 16 primers) --------------
    second_rows = []
    roles = {1: "T1 forward (B1')", 2: "T2 forward (B2')", 3: "T3 forward (B3')",
             4: "T4 forward (B4')", 5: "T5 forward (B5')", 6: "T6 forward (B6')",
             7: "T7 forward (B7')", 8: "T8 forward (B8')"}
    for i in range(1, 9):
        name, seq = DOCX_U[i]
        t, gc = tm_gc(seq)
        second_rows.append({
            "primer_name": name, "role": "forward U primer",
            "position": f"T{i}", "overhang": _overhang(seq), "seq": seq,
            "len": len(seq), "tm": t, "gc": gc, "bsai_site": "GGTCTC",
            "used_in_current_batch": "yes" if name in used_second else "no",
            "note": roles[i],
        })
    gr_roles = {1: "junction B2 reverse", 2: "junction B3 reverse",
                3: "junction B4 reverse", 4: "junction B5 reverse",
                5: "junction B6 reverse", 6: "junction B7 reverse",
                7: "junction B8 reverse", 8: "last cassette BL reverse"}
    for i in range(1, 9):
        name, seq = DOCX_GR[i]
        t, gc = tm_gc(seq)
        second_rows.append({
            "primer_name": name, "role": "reverse gR primer",
            "position": f"T{i + 1}" if i < 8 else "last", "overhang": _overhang(seq),
            "seq": seq, "len": len(seq), "tm": t, "gc": gc,
            "bsai_site": "GGTCTC",
            "used_in_current_batch": "yes" if name in used_second else "no",
            "note": gr_roles[i],
        })
        if name in used_second:
            order_rows.append(_order(
                "second_pcr_position", "", "", "", name, seq,
                f"manual 4.3 second-round position primer ({gr_roles[i]}); overhang {_overhang(seq)}"))
    for i in range(1, 9):
        name, seq = DOCX_U[i]
        if name in used_second:
            order_rows.append(_order(
                "second_pcr_position", "", "", "", name, seq,
                f"manual 4.3 second-round position primer ({roles[i]}); overhang {_overhang(seq)}"))

    # ---- universal / vector sequencing / genotyping oligos ---------------
    order_rows.append(_order("universal", "", "", "", "U-F", PRIMER_U_F,
                             "first-round universal fwd (manual 4.3 / overlap-PCR fusion)"))
    order_rows.append(_order("universal", "", "", "", "gRNA-R", PRIMER_GR_R,
                             "first-round universal rev (manual 4.3 / overlap-PCR fusion)"))
    order_rows.append(_order("vector_seq", "", "", "", "SP-L1", PRIMER_SP_L1,
                             "vector sequencing / colony PCR flank (existing set)"))
    order_rows.append(_order("vector_seq", "", "", "", "SP-L2", PRIMER_SP_L2,
                             "vector sequencing (existing set)"))
    order_rows.append(_order("vector_seq", "", "", "", "SP-R", PRIMER_SP_R,
                             "vector flank primer for colony PCR with cassette-1 reverse primer"))
    order_rows.append(_order("genotyping", "", "", "", "Cas9-f", PRIMER_CAS9_F,
                             "Cas9 presence check in transformants"))
    order_rows.append(_order("genotyping", "", "", "", "Cas9-r", PRIMER_CAS9_R,
                             "Cas9 presence check in transformants"))

    def write(path, cols, rows):
        with open(path, "w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, cols, delimiter="\t")
            w.writeheader()
            w.writerows(rows)

    write(OUT_DIR / "pyl_vector_plan.tsv", PLAN_COLS, plan_rows)
    write(OUT_DIR / "pyl_vector_summary.tsv", SUMMARY_COLS, summary_rows)
    write(OUT_DIR / "pyl_primers_order.tsv", ORDER_COLS, order_rows)
    write(OUT_DIR / "pyl_second_round_primers.tsv", SECOND_COLS, second_rows)
    print(f"vectors: {len(summary_rows)}, cassettes: {len(plan_rows)}, "
          f"order rows: {len(order_rows)}, second-round used: {len(used_second)}")


if __name__ == "__main__":
    main()
