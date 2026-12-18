# -*- coding: utf-8 -*-
"""FINAL Phase B file consistency audit (freeze-prep Phase 4).

Cross-checks build_plan / primers_order / amplicon_primers / Phase B audit /
vector compatibility audit against the final 88-guide design list:
  C1  88 guides <-> 88 cassettes (keys + sequences)
  C2  primer records correctly linked to gene/guide/amplicon region
  C3  primer direction, genome match, expected product length
  C4  no residue of the old 82-guide design (vfinal3-only guides and the old
      internal-BsaI guide must be absent from every Phase B file)
  C5  audit summaries consistent with the final design list
  C6  amplicon correspondence (>=1 pair per guide, keys == build_plan)

Output: results/09_crispr/phaseA_vfinal3_revision1/
        FINAL_PHASEB_CONSISTENCY_AUDIT.txt
"""
import csv
import datetime
import sys
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
CRISPR_DIR = ROOT / "modules" / "crispr"
if str(CRISPR_DIR) not in sys.path:
    sys.path.insert(0, str(CRISPR_DIR))

from reference import load_genome, load_transcripts  # noqa: E402

BASE = ROOT / "results" / "09_crispr"
R1A = BASE / "phaseA_vfinal3_revision1"
R1PB = BASE / "phaseB_vfinal3_revision1"
R1AUD = BASE / "phaseB_vfinal3_revision1_audit"
R1REV = BASE / "phaseB_vfinal3_revision1_review"
VF3 = BASE / "opt" / "vfinal3"
NOW = datetime.datetime.now().strftime("%Y-%m-%d %H:%M:%S")
OLD_BSAI_GUIDE = "AGGCGGAGACCGTGAAGGAT"


def read_tsv(p):
    with open(p, encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


_COMP = str.maketrans("ACGT", "TGCA")


def revcomp(s):
    return s.translate(_COMP)[::-1]


def main():
    formal = read_tsv(R1A / "vfinal3_revision1_guides_formal.tsv")
    plan = read_tsv(R1PB / "build_plan.tsv")
    order = read_tsv(R1PB / "primers_order.tsv")
    amp = read_tsv(R1PB / "amplicon_primers.tsv")
    pb_audit = read_tsv(R1AUD / "audit_summary.tsv")
    vec = read_tsv(R1A / "vector_protocol_compatibility_checks.tsv")
    vec_prot = read_tsv(R1A / "SP_primer_protocol_comparison.tsv")
    vf3_formal = read_tsv(BASE / "phaseA_vfinal3" / "formal_guides" /
                          "guides_selected.tsv")
    vf3_sel = read_tsv(VF3 / "guides_selected.tsv")
    tx = load_transcripts()
    genome = load_genome(sorted({t.chrom for t in tx.values()}))

    checks = []

    def add(cid, desc, ok, detail=""):
        checks.append((cid, desc, "PASS" if ok else "FAIL", detail))

    # C1: 88 guides <-> 88 cassettes
    fkeys = {(r["candidate"], r["guide_no"]): r["protospacer"] for r in formal}
    pkeys = {(r["candidate"], r["cassette_no"]): r["protospacer"] for r in plan}
    add("C1", f"88 formal guides <-> {len(plan)} build_plan cassettes "
        "(keys + sequences identical)", fkeys == pkeys and len(plan) == 88,
        f"formal={len(fkeys)} plan={len(pkeys)}")

    # C2: primer linkage (order rows -> guide/cassette via name convention)
    amp_pairs = {}
    for r in amp:
        amp_pairs.setdefault((r["candidate"], r["guide_no"]), []).append(r)
    sq_by = {}
    for r in amp:
        sq_by[(r["candidate"], r["guide_no"])] = (
            r["seq_primer_seq"], r["seq_primer_pos"])
    bad_link = []
    n_link = 0
    for r in order:
        if r["group"] in ("universal_1stPCR", "golden_gate", "vector_seq",
                          "genotyping"):
            continue
        n_link += 1
        cand = r["candidate"]
        name = r["name"]
        if r["group"] == "cassette_method2":
            import re as _re
            # forward: <promoter>T<n> (e.g. OsU6aT1); reverse: gRT<n>
            m = _re.match(r"^(?:OsU\w+T|gRT)(\d+)$", name)
            if not m or (cand, m.group(1)) not in pkeys:
                bad_link.append(f"{cand}/{name}:no_cassette")
        elif r["group"] == "amplicon_t0":
            import re as _re
            m = _re.match(_re.escape(cand) + r"-(\d+)([FR])1$", name)
            if not m:
                bad_link.append(f"{cand}/{name}:bad_t0_name")
            else:
                pair = amp_pairs.get((cand, m.group(1)), [])
                p1 = [x for x in pair if x["pair_no"] == "1"]
                if not p1:
                    bad_link.append(f"{cand}/{name}:no_pair1")
                else:
                    want = p1[0]["fwd_seq"] if m.group(2) == "F" \
                        else p1[0]["rev_seq"]
                    if r["seq"] != want:
                        bad_link.append(f"{cand}/{name}:seq_mismatch")
        elif r["group"] == "amplicon_seq":
            import re as _re
            # "-{n}SQ" regular internal seq primer; "-{n}F1" is the
            # documented fallback (= pair-1 fwd primer, note says so)
            m = _re.match(_re.escape(cand) + r"-(\d+)(?:SQ|F1)$", name)
            if not m:
                bad_link.append(f"{cand}/{name}:bad_seq_name")
            elif (cand, m.group(1)) not in pkeys:
                bad_link.append(f"{cand}/{name}:guide_missing")
            else:
                rows_g = amp_pairs.get((cand, m.group(1)), [])
                p1 = [x for x in rows_g if x["pair_no"] == "1"]
                ok_sq = (
                    r["seq"] in {x["seq_primer_seq"] for x in rows_g}
                    or (p1 and r["seq"] == p1[0]["fwd_seq"]))
                if not ok_sq:
                    bad_link.append(f"{cand}/{name}:seq_mismatch_vs_amplicon")
    add("C2", f"every non-universal primers_order row ({n_link}) links to its "
        "cassette/amplicon record via the name convention, with sequences "
        "matching build_plan / amplicon_primers", not bad_link,
        f"bad={len(bad_link)} {bad_link[:3]}")

    # C3: primer direction / genome match / product length (T0 pairs)
    bad_c3 = []
    n_amp_checked = 0
    prod_lens = []
    for r in amp:
        chrom = r["chrom"]
        seq = genome[chrom]
        fw, rv = r["fwd_seq"], r["rev_seq"]
        fpos, rpos = int(r["fwd_pos"]), int(r["rev_pos"])
        n_amp_checked += 1
        if seq[fpos - 1:fpos - 1 + len(fw)] != fw:
            bad_c3.append(f"{r['candidate']} g{r['guide_no']} p{r['pair_no']}: fwd_mismatch")
        # reverse primer binds the minus strand: revcomp(genome) == primer
        if revcomp(seq[rpos - 1:rpos - 1 + len(rv)]) != rv:
            bad_c3.append(f"{r['candidate']} g{r['guide_no']} p{r['pair_no']}: rev_mismatch")
        prod = rpos + len(rv) - fpos
        prod_lens.append(prod)
        exp = r.get("expected_product_len", "")
        if exp and int(exp) != prod:
            bad_c3.append(f"{r['candidate']} g{r['guide_no']} p{r['pair_no']}: "
                          f"product {prod} != {exp}")
    add("C3", f"amplicon primers: fwd genome match on plus strand, rev "
        f"matches revcomp(minus strand), product length "
        f"{min(prod_lens)}-{max(prod_lens)} bp ({n_amp_checked} rows)",
        not bad_c3, f"bad={len(bad_c3)} {bad_c3[:3]}")

    # C4: no old-design residue
    vf3_only = {r["protospacer"] for r in vf3_formal} - set(fkeys.values())
    old_in_files = []
    for name in ("build_plan.tsv", "primers_order.tsv", "amplicon_primers.tsv"):
        txt = (R1PB / name).read_text(encoding="utf-8")
        if OLD_BSAI_GUIDE in txt:
            old_in_files.append(f"{name}:old_bsai_guide")
        for ps in vf3_only:
            if ps in txt:
                old_in_files.append(f"{name}:{ps[:12]}...")
    add("C4", f"no residue of the old 82-guide design ({len(vf3_only)} "
        "vfinal3-only guides + old internal-BsaI guide absent from all "
        "Phase B files)", not old_in_files,
        f"vfinal3_only_guides={len(vf3_only)} bad={old_in_files[:3]}")

    # C5: audit summaries consistent with the final list
    pb_fail = [r for r in pb_audit if r["status"] == "FAIL"]
    pb_bsai = [r for r in pb_audit if r["check_id"] == "PB-BSAI1"]
    vec_fail = [r for r in vec if r["status"] == "FAIL"]
    pb_guide_rows = next((r["n_checked"] for r in pb_audit
                          if r["check_id"] == "PB-GUIDE1"), "")
    ok_c5 = (not pb_fail and not vec_fail and pb_bsai
             and pb_bsai[0]["status"] == "PASS"
             and str(len(plan)) == str(pb_guide_rows))
    add("C5", "Phase B audit (13 checks) and vector compatibility audit "
        "results consistent with the final 88-guide list", ok_c5,
        f"pb_audit={len(pb_audit)} rows, FAIL={len(pb_fail)}; "
        f"vec FAIL={len(vec_fail)}; PB-GUIDE1 n_checked={pb_guide_rows}")

    # C6: amplicon correspondence
    amp_keys = {(r["candidate"], r["guide_no"]) for r in amp}
    per_guide = Counter((r["candidate"], r["guide_no"]) for r in amp)
    ok_c6 = (amp_keys == set(fkeys)
             and all(per_guide[k] >= 1 for k in fkeys))
    add("C6", f"amplicon file covers exactly the 88 guides ({len(amp)} rows, "
        ">=1 pair each)", ok_c6,
        f"keys={len(amp_keys)} min_pairs={min(per_guide.values())} "
        f"max_pairs={max(per_guide.values())}")

    # C7: SP/vector primer inventory consistent with vector audit
    sp_names = {r["primer_name"] for r in vec_prot}
    add("C7", "SP / colony-PCR protocol comparison inventory complete "
        "(pipeline SP-L1/L2/R + Cas9-f/r + manual SP1/SP2 placeholders)",
        {"SP-L1", "SP-L2", "SP-R", "Cas9-f", "Cas9-r",
         "SP1 (manual)", "SP2 (manual)"} <= sp_names,
        f"names={sorted(sp_names)}")

    # ---- report ----
    n_pass = sum(1 for c in checks if c[2] == "PASS")
    L = []
    L.append("FINAL PHASE B FILE CONSISTENCY AUDIT — 冻结准备 Phase 4")
    L.append("=" * 78)
    L.append(f"生成时间: {NOW}")
    L.append(f"对象: build_plan.tsv ({len(plan)}) / primers_order.tsv "
             f"({len(order)}) / amplicon_primers.tsv ({len(amp)}) / "
             f"Phase B audit ({len(pb_audit)} checks) / "
             f"vector compatibility ({len(vec)} checks)")
    L.append("")
    for cid, desc, st, detail in checks:
        L.append(f"[{st}] {cid}: {desc}")
        L.append(f"       detail: {detail}")
    L.append("")
    L.append(f"汇总: {n_pass} PASS / {len(checks) - n_pass} FAIL")
    (R1A / "FINAL_PHASEB_CONSISTENCY_AUDIT.txt").write_text(
        "\n".join(L) + "\n", encoding="utf-8")
    print(f"[final-phaseb-consistency] {n_pass} PASS / "
          f"{len(checks) - n_pass} FAIL")
    for cid, _d, st, detail in checks:
        if st == "FAIL":
            print("  FAIL:", cid, detail[:160])


if __name__ == "__main__":
    main()
