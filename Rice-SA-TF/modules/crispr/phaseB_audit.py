# -*- coding: utf-8 -*-
"""Independent Phase B audit for the vfinal2 complete regeneration.

Checks (read-only; writes only to the audit dir):
  GUIDE : 94-guide version consistency across vfinal2 Phase A files, Phase B
          build_plan / amplicon_primers, genome sequence, PAM, cut site and
          isoform coverage; OsbZIP60 g2 special check (new g2 present, old g2
          absent from every Phase B design file).
  PRIM  : primer-to-guide consistency (Method 2 reconstruction, promoter /
          Golden Gate rules, Tm, digest notes, primers_order completeness).
  AMP   : amplicon primers genome/product/cut/SQ validation and pair counts.
  PAIR  : dual-guide deletion interval, reading-frame change, Pfam domain
          coverage for all 47 genes.
  CHANGE: 18 changed slots vfinal -> vfinal2 change record.
  REF   : reference genome version and experimental-material sequence status.

Outputs under --audit-dir:
  PHASE_B_AUDIT_REPORT.txt, audit_summary.tsv, audit_details.tsv,
  guides_94.tsv, file_manifest.tsv, changed_slots_vfinal_to_vfinal2.tsv,
  pair_deletion_analysis.tsv, manual_review_items.tsv
"""
import argparse
import csv
import datetime
import gzip
import hashlib
import subprocess
import sys
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
CRISPR_DIR = ROOT / "modules" / "crispr"
if str(CRISPR_DIR) not in sys.path:
    sys.path.insert(0, str(CRISPR_DIR))

from constants import (  # noqa: E402
    METHOD2_PREFIX17, PROMOTER_CYCLE, PROMOTER_START_BASE, SGRNA_SCAFFOLD_76,
    SGRNA_TERMINATOR, golden_gate_pairings,
)
from design_primers import _digest_note  # noqa: E402
from primer_design import (  # noqa: E402
    UNIVERSAL_ORDER, _oligo_ok, method2_primers, tm_gc,
)
from reference import (  # noqa: E402
    domain_genomic_interval, load_genome, load_locus_transcripts, load_pfam,
    load_transcripts, revcomp,
)

BASE = ROOT / "results" / "09_crispr"
DEFAULT_PHASEB = BASE / "phaseB_vfinal2"
DEFAULT_GUIDES = BASE / "opt" / "vfinal2"
DEFAULT_VFINAL = BASE / "opt" / "vfinal"
DEFAULT_AUDIT = BASE / "phaseB_vfinal2_audit"

OLD_OSBZIP60_G2 = "CCTGGCGGTGAGGTCGGCGA"
NEW_OSBZIP60_G2 = "GGGAGAGCGCGCACCAGTCG"


def read_tsv(path):
    with open(path, encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def read_gz_tsv(path):
    with gzip.open(path, "rt", encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def md5_file(path):
    h = hashlib.md5()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def cut_of(guide_start, guide_end, strand):
    return guide_start + 16 if strand == "+" else guide_end - 16


class Report:
    def __init__(self):
        self.summary = []
        self.details = []
        self.manual = []

    def check(self, cid, category, desc, checked, failures, note=""):
        nfail = len(failures)
        status = "PASS" if nfail == 0 else "FAIL"
        self.summary.append({
            "check_id": cid, "category": category, "description": desc,
            "n_checked": checked, "n_failed": nfail, "status": status,
            "note": note,
        })
        for item, msg in failures[:200]:
            self.details.append({"check_id": cid, "item": str(item),
                                 "message": str(msg)})
        print(f"[{status}] {cid:10s} {desc}: {checked - nfail}/{checked}"
              + (f"  ({nfail} failed)" if nfail else ""), flush=True)

    def info(self, cid, category, desc, note):
        self.summary.append({
            "check_id": cid, "category": category, "description": desc,
            "n_checked": "", "n_failed": "", "status": "INFO", "note": note,
        })
        print(f"[INFO] {cid:10s} {desc}: {note}", flush=True)

    def add_manual(self, item, issue, action):
        self.manual.append({"item": item, "issue": issue, "action": action})


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--phaseb-dir", default=str(DEFAULT_PHASEB))
    ap.add_argument("--guides-dir", default=str(DEFAULT_GUIDES))
    ap.add_argument("--vfinal-dir", default=str(DEFAULT_VFINAL))
    ap.add_argument("--audit-dir", default=str(DEFAULT_AUDIT))
    ap.add_argument("--flank", type=int, default=1000)
    ap.add_argument("--expected-changed", type=int, default=18,
                    help="expected number of changed slots vs --vfinal-dir")
    ap.add_argument("--label", default="vfinal2",
                    help="version label used in report/check text")
    ap.add_argument("--version-note",
                    default="vfinal2 (commit 971479f; previous vfinal d1ceb82 retained)")
    ap.add_argument("--guides-out-name", default="guides_94.tsv")
    ap.add_argument("--changed-out-name",
                    default="changed_slots_vfinal_to_vfinal2.tsv")
    args = ap.parse_args()

    phaseb = Path(args.phaseb_dir).resolve()
    guides_dir = Path(args.guides_dir).resolve()
    vfinal_dir = Path(args.vfinal_dir).resolve()
    audit_dir = Path(args.audit_dir).resolve()
    audit_dir.mkdir(parents=True, exist_ok=True)

    vf2_guides = read_tsv(guides_dir / "guides_selected.tsv")
    vf2_all = read_gz_tsv(guides_dir / "guides_all_scored.tsv.gz")
    vf2_all_sel = [r for r in vf2_all if r.get("selected") == "yes"]
    vf2_summary = {r["candidate"]: r for r in
                   read_tsv(guides_dir / "candidate_summary.tsv")}
    vf1_guides = read_tsv(vfinal_dir / "guides_selected.tsv")
    plan = read_tsv(phaseb / "build_plan.tsv")
    order = read_tsv(phaseb / "primers_order.tsv")
    amp = read_tsv(phaseb / "amplicon_primers.tsv")

    tx_all = load_transcripts()
    by_locus = load_locus_transcripts(tx_all)
    pfam = load_pfam()
    chroms = sorted({t.chrom for t in tx_all.values()})
    genome = load_genome(chroms)

    rep = Report()
    vf2_by_key = {(r["candidate"], r["guide_no"]): r for r in vf2_guides}
    vf2_by_gene = defaultdict(list)
    for r in vf2_guides:
        vf2_by_gene[r["candidate"]].append(r)
    for g in vf2_by_gene:
        vf2_by_gene[g].sort(key=lambda r: int(r["guide_no"]))
    plan_by_key = {(r["candidate"], r["cassette_no"]): r for r in plan}
    amp_by_guide = defaultdict(list)
    for r in amp:
        amp_by_guide[(r["candidate"], r["guide_no"])].append(r)

    # ---------------- GUIDE 1: Phase B guide set vs vfinal2 ---------------
    fails = []
    for k, g in vf2_by_key.items():
        p = plan_by_key.get(k)
        if p is None:
            fails.append((k, "missing in build_plan"))
            continue
        if p["protospacer"] != g["protospacer"]:
            fails.append((k, "build_plan protospacer != vfinal2"))
        if p["pam"] != g["pam"]:
            fails.append((k, "build_plan pam != vfinal2"))
    for k in plan_by_key:
        if k not in vf2_by_key:
            fails.append((k, "extra cassette in build_plan"))
    for k in vf2_by_key:
        if k not in amp_by_guide:
            fails.append((k, "missing in amplicon_primers"))
    for k in amp_by_guide:
        if k not in vf2_by_key:
            fails.append((k, "extra guide in amplicon_primers"))
    for r in amp:
        g = vf2_by_key.get((r["candidate"], r["guide_no"]))
        if g and (int(r["guide_start"]) != int(g["guide_start"])
                  or int(r["guide_end"]) != int(g["guide_end"])
                  or r["strand"] != g["strand"]):
            fails.append((f"{r['candidate']} g{r['guide_no']}",
                          "amplicon guide coords/strand != vfinal2"))
    rep.check("PB-GUIDE1", "GUIDE",
              f"Phase B guide set == {args.label} selected guides", len(vf2_guides),
              fails)

    # ---------------- GUIDE 2: vfinal2 internal consistency ---------------
    fails = []
    all_sel_by_ps = {(r["locus"], r["protospacer"]): r for r in vf2_all_sel}
    if len(vf2_all_sel) != len(vf2_guides):
        fails.append(("all_scored", f"selected rows {len(vf2_all_sel)} != {len(vf2_guides)}"))
    for g in vf2_guides:
        a = all_sel_by_ps.get((g["candidate"], g["protospacer"]))
        if a is None:
            fails.append((f"{g['candidate']} g{g['guide_no']}",
                          "not selected in guides_all_scored"))
            continue
        for col in ("pam", "chrom", "guide_start", "guide_end", "strand",
                    "cut_site", "coverage", "in_domain", "place_rank", "rs2",
                    "bulge_gate"):
            if str(a.get(col, "")) != str(g.get(col, "")):
                fails.append((f"{g['candidate']} g{g['guide_no']}",
                              f"{col} mismatch all_scored={a.get(col)} vs guides={g.get(col)}"))
    rep.check("PB-GUIDE2", "GUIDE",
              f"{args.label} guides_selected == guides_all_scored selected rows",
              len(vf2_guides), fails)

    # ---------------- GUIDE 3: candidate_summary consistency -------------
    fails = []
    for locus, gs in vf2_by_gene.items():
        s = vf2_summary.get(locus)
        if s is None:
            fails.append((locus, "missing in candidate_summary"))
            continue
        if len(gs) != 2 or int(s["n_selected"]) != len(gs):
            fails.append((locus, f"n_selected {s['n_selected']} vs {len(gs)}"))
        if set(g["protospacer"] + g["pam"] for g in gs) != set(s["guides"].split(";")):
            fails.append((locus, "guides string != selected guides"))
        if s.get("cov_mode") != "prefer" or s.get("ot_key") != "deepspcas9":
            fails.append((locus, f"config cov_mode={s.get('cov_mode')} ot_key={s.get('ot_key')}"))
        if s.get("isoform") not in tx_all:
            fails.append((locus, "isoform not in GFF3"))
        if s.get("cfd_fallback") == "yes":
            fails.append((locus, "cfd_fallback=yes"))
    rep.check("PB-GUIDE3", "GUIDE",
              f"{args.label} candidate_summary consistency", len(vf2_by_gene),
              fails)

    # ---------------- GUIDE 4: genome/PAM/cut/coverage recompute ----------
    fails = []
    for g in vf2_guides:
        ps, pam = g["protospacer"], g["pam"]
        chrom = g["chrom"]
        gs, ge = int(g["guide_start"]), int(g["guide_end"])
        st = g["strand"]
        if len(ps) != 20 or set(ps) - set("ACGT"):
            fails.append((f"{g['candidate']} g{g['guide_no']}", "protospacer not 20nt ACGT"))
            continue
        if len(pam) != 3 or not pam.endswith("GG"):
            fails.append((f"{g['candidate']} g{g['guide_no']}", f"PAM not NGG: {pam}"))
        if ge != gs + 19:
            fails.append((f"{g['candidate']} g{g['guide_no']}", "guide_end != guide_start+19"))
        seq = genome[chrom]
        if st == "+":
            ok_ps = seq[gs - 1:gs - 1 + 20] == ps
            ok_pam = seq[ge:ge + 3] == pam
        else:
            ok_ps = seq[gs - 1:gs - 1 + 20] == revcomp(ps)
            ok_pam = seq[gs - 4:gs - 1] == revcomp(pam)
        if not ok_ps:
            fails.append((f"{g['candidate']} g{g['guide_no']}", "protospacer != genome"))
        if not ok_pam:
            fails.append((f"{g['candidate']} g{g['guide_no']}", "PAM != genome"))
        cut = cut_of(gs, ge, st)
        if cut != int(g["cut_site"]):
            fails.append((f"{g['candidate']} g{g['guide_no']}",
                          f"cut_site {g['cut_site']} != computed {cut}"))
        isoforms = by_locus.get(g["candidate"], [])
        n_hit = sum(1 for iso in isoforms if iso.region_of_genomic(cut) == "CDS")
        cov = round(n_hit / len(isoforms), 2) if isoforms else 1.0
        if f"{n_hit}/{len(isoforms)}" != g["isoforms_hit"]:
            fails.append((f"{g['candidate']} g{g['guide_no']}",
                          f"isoforms_hit {g['isoforms_hit']} != {n_hit}/{len(isoforms)}"))
        if abs(float(g["coverage"]) - cov) > 1e-9:
            fails.append((f"{g['candidate']} g{g['guide_no']}",
                          f"coverage {g['coverage']} != {cov}"))
        chosen = tx_all.get(vf2_summary[g["candidate"]].get("isoform", ""))
        if chosen is None or chosen.region_of_genomic(cut) != "CDS":
            fails.append((f"{g['candidate']} g{g['guide_no']}",
                          "cut not in chosen isoform CDS"))
    rep.check("PB-GUIDE4", "GUIDE",
              "guide genome/PAM/cut/isoform-coverage recomputation",
              len(vf2_guides), fails)

    # ---------------- BSAI: internal BsaI site hard check -----------------
    # (vfinal3_revision1 P0: promoted from vector-compat note to a formal
    # Phase B build audit gate; both recognition directions are checked in
    # the protospacer, the expressed spacer (19/20-nt rule) and the final
    # expression cassette incl. the promoter|spacer junction)
    fails = []
    for r in plan:
        ps = r["protospacer"]
        rule_ok = ps[:1] == PROMOTER_START_BASE.get(r["promoter"], "")
        spacer = ps[1:] if rule_ok else ps
        junction = METHOD2_PREFIX17[r["promoter"]][-5:] + spacer
        cassette = spacer + SGRNA_SCAFFOLD_76 + SGRNA_TERMINATOR
        for label, seq in (("protospacer20", ps),
                           ("expressed_spacer", spacer),
                           ("promoter_junction", junction),
                           ("cassette", cassette)):
            if "GGTCTC" in seq or "GAGACC" in seq:
                fails.append((f"{r['candidate']} g{r['cassette_no']}",
                              f"internal BsaI site in {label}"))
    rep.check("PB-BSAI1", "BSAI",
              "no internal BsaI site (GGTCTC/GAGACC) in any protospacer / "
              "expressed spacer / promoter junction / expression cassette of "
              "the formal guides (pYLCRISPR Golden Gate compatibility)",
              len(plan), fails)

    # ---------------- GUIDE 5: OsbZIP60 special check ---------------------
    fails = []
    osb = {g["guide_no"]: g for g in vf2_by_gene.get("LOC_Os07g44950", [])}
    if osb.get("2", {}).get("protospacer") != NEW_OSBZIP60_G2:
        fails.append(("LOC_Os07g44950 g2", "new g2 != GGGAGAGCGCGCACCAGTCG"))
    if osb.get("1", {}).get("protospacer") != "GCCCTCAAGCAGCAATTGGG":
        fails.append(("LOC_Os07g44950 g1", "g1 unexpected"))
    # scan every Phase B design file for old g2 (literal + revcomp)
    old_targets = {OLD_OSBZIP60_G2, revcomp(OLD_OSBZIP60_G2)}
    scan_files = sorted(phaseb.glob("*.tsv"))
    for p in scan_files:
        txt = p.read_text(encoding="utf-8")
        for tgt in old_targets:
            if tgt in txt:
                fails.append((p.name, "old OsbZIP60 g2 sequence present"))
    # new g2 must appear in build_plan
    if sum(1 for r in plan if r["protospacer"] == NEW_OSBZIP60_G2) != 1:
        fails.append(("build_plan.tsv", "new OsbZIP60 g2 not exactly once"))
    rep.check("PB-GUIDE5", "GUIDE",
              "OsbZIP60 g2 = GGGAGAGCGCGCACCAGTCG; old g2 absent from Phase B design files",
              len(scan_files), fails)

    # ---------------- PRIM 1: plan primer reconstruction ------------------
    fails = []
    for locus, rows in sorted(((k, [r for r in plan if r["candidate"] == k])
                               for k in {r["candidate"] for r in plan})):
        rows.sort(key=lambda r: int(r["cassette_no"]))
        n = len(rows)
        exp_prom = [PROMOTER_CYCLE[i % len(PROMOTER_CYCLE)] for i in range(n)]
        exp_gg = [f"{a}/{b}" for a, b, _ in golden_gate_pairings(n)]
        if [r["promoter"] for r in rows] != exp_prom:
            fails.append((locus, f"promoters {[r['promoter'] for r in rows]}"))
        if [r["gg_pair"] for r in rows] != exp_gg:
            fails.append((locus, f"gg_pair {[r['gg_pair'] for r in rows]}"))
        for r in rows:
            g = vf2_by_key.get((locus, r["cassette_no"]))
            if g is None:
                fails.append((f"{locus}#{r['cassette_no']}", "guide missing"))
                continue
            if r["protospacer"] != g["protospacer"] or r["pam"] != g["pam"]:
                fails.append((f"{locus}#{r['cassette_no']}", "protospacer/pam != vfinal2"))
            fwd, rev = method2_primers(r["promoter"], r["protospacer"])
            if r["primer_fwd"] != fwd or r["primer_rev"] != rev:
                fails.append((f"{locus}#{r['cassette_no']}", "Method2 primer reconstruction mismatch"))
            tf, _ = tm_gc(fwd)
            tr, _ = tm_gc(rev)
            if abs(float(r["primer_fwd_tm"]) - tf) > 1e-6 or \
                    abs(float(r["primer_rev_tm"]) - tr) > 1e-6:
                fails.append((f"{locus}#{r['cassette_no']}", "primer Tm mismatch"))
            if r["primer_fwd_name"] != f"gRT{r['cassette_no']}" or \
                    r["primer_rev_name"] != f"{r['promoter']}T{r['cassette_no']}":
                fails.append((f"{locus}#{r['cassette_no']}", "primer names mismatch"))
            rule = "ok" if r["protospacer"][0] == PROMOTER_START_BASE.get(
                r["promoter"], "") else "mismatch"
            if r["start_base_rule"] != rule:
                fails.append((f"{locus}#{r['cassette_no']}", "start_base_rule mismatch"))
            exp_note = (f"colony PCR: SP-R + {r['primer_rev_name']}; "
                        + _digest_note(r["protospacer"]))
            if r["colony_pcr_note"] != exp_note:
                fails.append((f"{locus}#{r['cassette_no']}", "colony_pcr_note mismatch"))
    rep.check("PB-PRIM1", "PRIM",
              "build_plan primer reconstruction / promoter / GG / Tm / digest",
              len(plan), fails)

    # ---------------- PRIM 2: primers_order completeness ------------------
    fails = []
    for r in order:
        if int(r["len"]) != len(r["seq"]):
            fails.append((r["name"], "len != seq length"))
        if abs(float(r["tm"]) - tm_gc(r["seq"])[0]) > 1e-6:
            fails.append((r["name"], "Tm != tm_gc(seq)"))
    univ = {(r["name"], r["seq"]) for r in order if r["candidate"] == ""}
    for grp, name, seq in UNIVERSAL_ORDER:
        if (name, seq) not in univ:
            fails.append((name, "universal primer missing/mismatch"))
    non_univ = [r for r in order if r["candidate"] != ""]
    by_cn = defaultdict(list)
    for r in non_univ:
        by_cn[(r["candidate"], r["name"])].append(r)
    for r in plan:
        for nm, sq in ((r["primer_fwd_name"], r["primer_fwd"]),
                       (r["primer_rev_name"], r["primer_rev"])):
            hits = by_cn.get((r["candidate"], nm), [])
            if len(hits) != 1 or hits[0]["seq"] != sq:
                fails.append((f"{r['candidate']} {nm}", "cassette primer missing/mismatch in order"))
    extra_ordered_pairs = 0
    for k, rows in amp_by_guide.items():
        rows.sort(key=lambda x: int(x["pair_no"]))
        r1 = rows[0]
        for nm, sq in ((r1["fwd_name"], r1["fwd_seq"]),
                       (r1["rev_name"], r1["rev_seq"])):
            hits = [x for x in by_cn.get((k[0], nm), [])
                    if x["group"] == "amplicon_t0"]
            if len(hits) != 1 or hits[0]["seq"] != sq:
                fails.append((f"{k[0]} {nm}", "pair-1 amplicon_t0 primer missing/mismatch"))
        # optional extra ordered pairs (e.g. approved revision addendum):
        # if either primer appears in amplicon_t0, both must be present and match.
        for r in rows[1:]:
            hits_f = [x for x in by_cn.get((k[0], r["fwd_name"]), [])
                      if x["group"] == "amplicon_t0"]
            hits_r = [x for x in by_cn.get((k[0], r["rev_name"]), [])
                      if x["group"] == "amplicon_t0"]
            if hits_f or hits_r:
                extra_ordered_pairs += 1
                if len(hits_f) != 1 or hits_f[0]["seq"] != r["fwd_seq"]:
                    fails.append((f"{k[0]} {r['fwd_name']}", "extra ordered pair fwd missing/mismatch"))
                if len(hits_r) != 1 or hits_r[0]["seq"] != r["rev_seq"]:
                    fails.append((f"{k[0]} {r['rev_name']}", "extra ordered pair rev missing/mismatch"))
        r0 = rows[0]
        nm, sq = r0["seq_primer_name"], r0["seq_primer_seq"]
        hits = [x for x in by_cn.get((k[0], nm), [])
                if x["group"] == "amplicon_seq"]
        if len(hits) != 1 or hits[0]["seq"] != sq:
            fails.append((f"{k[0]} g{k[1]} {nm}", "amplicon_seq primer missing/mismatch"))
    exp_groups = {
        "cassette_method2": 2 * len(plan),
        "amplicon_t0": 2 * len(vf2_guides) + 2 * extra_ordered_pairs,
        "amplicon_seq": len(vf2_guides),
    }
    got_groups = Counter(r["group"] for r in non_univ)
    for grp, n_exp in exp_groups.items():
        if got_groups.get(grp, 0) != n_exp:
            fails.append((grp, f"group rows {got_groups.get(grp, 0)} != {n_exp}"))
    if len(non_univ) != sum(exp_groups.values()):
        fails.append(("non_universal", f"rows {len(non_univ)} != {sum(exp_groups.values())}"))
    rep.check("PB-PRIM2", "PRIM",
              "primers_order completeness / primer-to-guide linkage",
              len(order), fails)

    # ---------------- AMP 1: amplicon validation --------------------------
    fails = []
    for r in amp:
        chrom = r["chrom"]
        seq = genome[chrom]
        gs, ge = int(r["guide_start"]), int(r["guide_end"])
        fwd_p, rev_p = int(r["fwd_pos"]), int(r["rev_pos"])
        fs, rs = r["fwd_seq"], r["rev_seq"]
        if seq[fwd_p - 1:fwd_p - 1 + len(fs)] != fs:
            fails.append((f"{r['candidate']} g{r['guide_no']} p{r['pair_no']}",
                          "fwd primer != genome"))
        if revcomp(seq[rev_p - 1:rev_p - 1 + len(rs)]) != rs:
            fails.append((f"{r['candidate']} g{r['guide_no']} p{r['pair_no']}",
                          "rev primer != genome"))
        prod = rev_p + len(rs) - fwd_p
        if prod != int(r["product_bp"]) or prod < 250 or prod > 3000:
            fails.append((f"{r['candidate']} g{r['guide_no']} p{r['pair_no']}",
                          f"product_bp {r['product_bp']} calc {prod}"))
        g = vf2_by_key.get((r["candidate"], r["guide_no"]))
        if g:
            cut = int(g["cut_site"])
            if not (fwd_p <= cut <= rev_p + len(rs) - 1):
                fails.append((f"{r['candidate']} g{r['guide_no']} p{r['pair_no']}",
                              "cut site not inside amplicon"))
        if not _oligo_ok(fs) or not _oligo_ok(rs):
            fails.append((f"{r['candidate']} g{r['guide_no']} p{r['pair_no']}",
                          "primer fails _oligo_ok"))
        if abs(float(r["fwd_tm"]) - tm_gc(fs)[0]) > 1e-6 or \
                abs(float(r["rev_tm"]) - tm_gc(rs)[0]) > 1e-6:
            fails.append((f"{r['candidate']} g{r['guide_no']}", "amplicon Tm mismatch"))
    for (cand, gno), rows in amp_by_guide.items():
        rows.sort(key=lambda x: int(x["pair_no"]))
        mleft = max(int(r["fwd_pos"]) for r in rows)
        mright = min(int(r["rev_pos"]) + len(r["rev_seq"]) - 1 for r in rows)
        is_fallback = all(r["seq_primer_name"] == r["fwd_name"] for r in rows)
        if is_fallback:
            for r in rows:
                if (r["seq_primer_dir"] != "F"
                        or r["seq_primer_seq"] != r["fwd_seq"]
                        or r["seq_primer_pos"] != r["fwd_pos"]):
                    fails.append((f"{cand} g{gno} p{r['pair_no']}",
                                  "fallback seq primer != own pair F"))
        else:
            r0 = rows[0]
            nm, sdir, spos, sseq = (r0["seq_primer_name"], r0["seq_primer_dir"],
                                    int(r0["seq_primer_pos"]), r0["seq_primer_seq"])
            for r in rows:
                if (r["seq_primer_name"], r["seq_primer_dir"],
                        r["seq_primer_seq"], r["seq_primer_pos"]) != \
                        (nm, sdir, sseq, str(spos)):
                    fails.append((f"{cand} g{gno}", "SQ fields differ between pairs"))
                    break
            if not (mleft <= spos and spos + len(sseq) - 1 <= mright):
                fails.append((f"{cand} g{gno}", "SQ outside all amplicons"))
            if sdir == "F":
                if genome[r["chrom"]][spos - 1:spos - 1 + len(sseq)] != sseq:
                    fails.append((f"{cand} g{gno}", "SQ(F) != genome"))
            else:
                if revcomp(genome[r["chrom"]][spos - 1:spos - 1 + len(sseq)]) != sseq:
                    fails.append((f"{cand} g{gno}", "SQ(R) != genome"))
    rep.check("PB-AMP1", "AMP",
              "amplicon primers genome/product/cut/SQ validation", len(amp), fails)

    # ---------------- AMP 2: pair counts ----------------------------------
    pair_counts = {k: len(v) for k, v in amp_by_guide.items()}
    zero = [k for k in vf2_by_key if pair_counts.get(k, 0) == 0]
    fails = [(k, "no amplicon pairs") for k in zero]
    rep.check("PB-AMP2", "AMP", "every guide has >=1 amplicon pair",
              len(vf2_guides), fails)
    low_pairs = [(k, n) for k, n in sorted(pair_counts.items()) if n < 3]
    for k, n in low_pairs:
        rep.add_manual(
            f"{k[0]} g{k[1]}",
            f"only {n} amplicon pair(s) with flank={args.flank} (below 3-pair preference)",
            "manual review; not auto-fixed (no flank/threshold change without approval)")

    # ---------------- PAIR: dual-guide deletion analysis ------------------
    pair_rows = []
    pair_fails = []
    for locus, gs in sorted(vf2_by_gene.items()):
        g1, g2 = gs[0], gs[1]
        s = vf2_summary.get(locus, {})
        iso = tx_all.get(s.get("isoform", ""))
        c1 = int(g1["cut_site"])
        c2 = int(g2["cut_site"])
        lo, hi = min(c1, c2), max(c1, c2)
        dlen = hi - lo
        mod3 = dlen % 3
        reg1 = iso.region_of_genomic(c1) if iso else ""
        reg2 = iso.region_of_genomic(c2) if iso else ""
        off1 = iso.cds_offset_of_genomic(c1) if iso else None
        off2 = iso.cds_offset_of_genomic(c2) if iso else None
        ex1 = iso.exon_index_of_genomic(c1) if iso else 0
        ex2 = iso.exon_index_of_genomic(c2) if iso else 0
        dom_hits = []
        if iso:
            for acc, ps_, pe_ in pfam.get(iso.isoform, []):
                a, b = domain_genomic_interval(iso, acc, ps_, pe_)
                dlo, dhi = min(a, b), max(a, b)
                ov = max(0, min(hi, dhi) - max(lo, dlo) + 1)
                dom_hits.append((acc, dlo, dhi, ov))
        dom_overlap = sum(x[3] for x in dom_hits)
        dom_list = ";".join(f"{a}:{ov}bp" for a, _, _, ov in dom_hits)
        if g1["chrom"] != g2["chrom"]:
            pair_fails.append((locus, "two guides on different chromosomes"))
        if abs(c1 - c2) < 50:
            pair_fails.append((locus, f"cut spacing {abs(c1 - c2)} < 50"))
        if not (reg1 == "CDS" and reg2 == "CDS"):
            pair_fails.append((locus, f"cuts not both CDS: {reg1}/{reg2}"))
        pair_rows.append({
            "candidate": locus, "symbol": s.get("symbol", ""),
            "isoform": s.get("isoform", ""), "chrom": g1["chrom"],
            "guide1_no": g1["guide_no"], "guide1_protospacer": g1["protospacer"],
            "guide1_cut": c1, "guide2_no": g2["guide_no"],
            "guide2_protospacer": g2["protospacer"], "guide2_cut": c2,
            "deletion_start": lo, "deletion_end": hi,
            "deletion_len_bp": dlen, "mod3": mod3,
            "frame_shift": "yes" if mod3 else "no",
            "cut1_region": reg1, "cut2_region": reg2,
            "cut1_cds_offset": "" if off1 is None else off1,
            "cut2_cds_offset": "" if off2 is None else off2,
            "cut1_exon": ex1, "cut2_exon": ex2,
            "cut_spacing_ge50": "yes" if abs(c1 - c2) >= 50 else "no",
            "pfam_domains": dom_list,
            "pfam_overlap_bp": dom_overlap,
            "domain_disrupted": "yes" if dom_overlap > 0 else "no",
            "selected_domain": s.get("domain", ""),
            "selected_domain_span": s.get("domain_span", ""),
        })
    rep.check("PB-PAIR1", "PAIR",
              "dual-guide deletion: same chrom / cut spacing / both cuts CDS",
              len(vf2_by_gene), pair_fails)
    no_frame = [r["candidate"] for r in pair_rows if r["frame_shift"] == "no"]
    no_domain = [r["candidate"] for r in pair_rows if r["domain_disrupted"] == "no"]
    if no_frame:
        rep.info("PB-PAIR2", "PAIR",
                 "in-frame deletion (mod3==0)", ";".join(no_frame))
    if no_domain:
        rep.info("PB-PAIR3", "PAIR",
                 "deletion does not overlap a Pfam domain", ";".join(no_domain))
    if no_frame or no_domain:
        rep.add_manual(
            "双 guide 删除设计观察",
            f"设计层面删除长度为 3 的倍数（框内）的基因 {len(no_frame)} 个"
            f"{(': ' + ';'.join(no_frame)) if no_frame else ''}；"
            f"删除区间未覆盖 Pfam 域基因 {len(no_domain)} 个"
            f"{(': ' + ';'.join(no_domain)) if no_domain else ''}",
            "人工审核确认其敲除策略（移码/NHEJ 实际修复结果或域外破坏）；未修改任何设计")

    # ---------------- CHANGE: 18 changed slots ----------------------------
    vf1_by_key = {(r["candidate"], r["guide_no"]): r for r in vf1_guides}
    decisions = {}
    dec_path = guides_dir / "bulge_gate_decisions.tsv"
    if dec_path.exists():
        for r in read_tsv(dec_path):
            decisions[r["protospacer"]] = r
    changed = []
    vf2_selected_ps = {g["protospacer"] for g in vf2_guides}
    for k in sorted(vf2_by_key):
        old = vf1_by_key.get(k)
        new = vf2_by_key[k]
        if old and old["protospacer"] == new["protospacer"]:
            continue
        is_osb = (k == ("LOC_Os07g44950", "2"))
        old_ps = ("(withheld per instruction: old g2 excluded by bulge gate; "
                  "see opt/vfinal2/bulge_gate_decisions.tsv)"
                  if is_osb else (old["protospacer"] if old else ""))
        old_dec = decisions.get(old["protospacer"]) if old else None
        changed.append({
            "candidate": k[0], "family": new.get("family", ""),
            "symbol": new.get("symbol", ""), "guide_no": k[1],
            "old_protospacer": old_ps,
            "new_protospacer": new["protospacer"],
            "old_selected_elsewhere": ("yes" if (old and not is_osb
                                                 and old["protospacer"] in vf2_selected_ps)
                                       else "no"),
            "old_deepspcas9": old.get("deepspcas9", "") if old else "",
            "new_deepspcas9": new.get("deepspcas9", ""),
            "old_off_max_cfd": old.get("off_max_cfd", "") if old else "",
            "new_off_max_cfd": new.get("off_max_cfd", ""),
            "new_bulge_max_prob": new.get("bulge_max_prob", ""),
            "new_bulge_gate": new.get("bulge_gate", ""),
            "old_gate": old_dec.get("gate", "") if old_dec else "",
            "old_gate_reason": old_dec.get("reason", "") if old_dec else "",
        })
    fails = []
    if len(changed) != args.expected_changed:
        fails.append(("changed_slots",
                      f"count {len(changed)} != {args.expected_changed}"))
    for c in changed:
        if sum(1 for r in plan if r["candidate"] == c["candidate"]
               and r["cassette_no"] == c["guide_no"]
               and r["protospacer"] == c["new_protospacer"]) != 1:
            fails.append((f"{c['candidate']} g{c['guide_no']}", "new guide not in build_plan"))
    # old sequences must not remain as residual guides in Phase B design files
    # (an old sequence may legitimately appear only if it is itself a selected
    # guide for another slot in vfinal2 -- slot swap; withheld old g2 checked
    # in PB-GUIDE5)
    design_text = "\n".join((phaseb / f).read_text(encoding="utf-8")
                            for f in ("build_plan.tsv", "primers_order.tsv",
                                      "amplicon_primers.tsv"))
    for c in changed:
        if c["old_protospacer"] and not c["old_protospacer"].startswith("(withheld"):
            if c["old_protospacer"] in design_text and \
                    c["old_protospacer"] not in vf2_selected_ps:
                fails.append((f"{c['candidate']} g{c['guide_no']}",
                              "old guide sequence present in Phase B design files"))
    rep.check("PB-CHANGE1", "CHANGE",
              f"changed slots recorded (expected {args.expected_changed}); "
              "no old guide in Phase B files", len(changed), fails)

    # ---------------- REF: reference genome / material sequence -----------
    ref_info = []
    gpath = ROOT / "database" / "genome" / "all.chrs.con"
    gff = ROOT / "database" / "annotation" / "all.gff3"
    pf = ROOT / "database" / "annotation" / "all.pfam"
    ref_info.append(f"genome FASTA: {gpath.relative_to(ROOT)} (size={gpath.stat().st_size} B, md5={md5_file(gpath)})")
    ref_info.append(f"annotation GFF3: {gff.relative_to(ROOT)} (size={gff.stat().st_size} B, md5={md5_file(gff)})")
    ref_info.append(f"Pfam table: {pf.relative_to(ROOT)} (size={pf.stat().st_size} B, md5={md5_file(pf)})")
    ref_info.append("reference: MSU release 7 on IRGSP-1.0 (Nipponbare), per reference.py")
    rap = ROOT / "database" / "annotation" / "rapdb"
    if rap.exists():
        ref_info.append("RAPDB IRGSP-1.0 representative annotation 2026-02-05 present for cross-check")
    rep.info("PB-REF1", "REF", "reference genome version", " | ".join(ref_info[:2]))
    rep.info("PB-REF2", "REF", "experimental material sequence consistency",
             "NO recipient/material genome sequence file found in workspace; "
             "reference vs experimental material consistency = 待验证 (NOT assumed identical)")
    rep.add_manual("参考基因组 vs 实验材料序列",
                   "工作区只有 IRGSP-1.0 (Nipponbare) 参考基因组，未提供转化受体品种/材料序列",
                   "待验证；不得默认材料与参考序列一致；建议对实际材料扩增测序确认所有 guide/脱靶位点")

    # ---------------- file manifest --------------------------------------
    file_manifest = []
    for p in sorted(phaseb.glob("*.tsv")):
        rows = read_tsv(p)
        cols = list(rows[0].keys()) if rows else []
        file_manifest.append({
            "file": p.name, "rows": len(rows), "columns": len(cols),
            "md5": md5_file(p), "path": str(p.relative_to(ROOT)),
        })
    for name, expected in (("build_plan.tsv", len(plan)),
                           ("primers_order.tsv", len(order)),
                           ("amplicon_primers.tsv", len(amp))):
        pass
    rep.check("PB-FILES", "FILES", "Phase B design files present",
              3, [] if all((phaseb / f).exists() for f in
                           ("build_plan.tsv", "primers_order.tsv", "amplicon_primers.tsv"))
              else [("files", "missing")])

    # ---------------- outputs --------------------------------------------
    def write_tsv(name, cols, rows):
        with open(audit_dir / name, "w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, cols, delimiter="\t")
            w.writeheader()
            w.writerows(rows)

    # guides_94
    guides_rows = []
    for g in vf2_guides:
        k = (g["candidate"], g["guide_no"])
        p = plan_by_key.get(k, {})
        guides_rows.append({
            "candidate": g["candidate"], "family": g.get("family", ""),
            "symbol": g.get("symbol", ""), "guide_no": g["guide_no"],
            "protospacer": g["protospacer"], "pam": g["pam"],
            "chrom": g["chrom"], "guide_start": g["guide_start"],
            "guide_end": g["guide_end"], "strand": g["strand"],
            "cut_site": g["cut_site"], "in_domain": g["in_domain"],
            "place_rank": g["place_rank"], "isoforms_hit": g["isoforms_hit"],
            "coverage": g["coverage"], "rs2": g["rs2"],
            "deepspcas9": g["deepspcas9"], "off_max_cfd": g["off_max_cfd"],
            "off_n_le4mm": g.get("off_n_le4mm", ""),
            "off_host_cds": g.get("off_host_cds", ""),
            "mit_specificity": g.get("mit_specificity", ""),
            "off_max_cfd_nocut": g.get("off_max_cfd_nocut", ""),
            "bulge_max_prob": g.get("bulge_max_prob", ""),
            "bulge_max_cds_off": g.get("bulge_max_cds_off", ""),
            "bulge_gate": g.get("bulge_gate", ""),
            "pool_sort_rank": g.get("pool_sort_rank", ""),
            "promoter": p.get("promoter", ""),
            "primer_fwd_name": p.get("primer_fwd_name", ""),
            "primer_fwd": p.get("primer_fwd", ""),
            "primer_rev_name": p.get("primer_rev_name", ""),
            "primer_rev": p.get("primer_rev", ""),
            "gg_pair": p.get("gg_pair", ""),
            "amplicon_pairs": pair_counts.get(k, 0),
            "sq_primer_name": (amp_by_guide[k][0]["seq_primer_name"]
                               if k in amp_by_guide else ""),
        })
    write_tsv(args.guides_out_name, list(guides_rows[0].keys()), guides_rows)

    write_tsv("file_manifest.tsv",
              ["file", "rows", "columns", "md5", "path"], file_manifest)
    write_tsv(args.changed_out_name,
              list(changed[0].keys()) if changed else ["candidate"], changed)
    write_tsv("pair_deletion_analysis.tsv",
              list(pair_rows[0].keys()) if pair_rows else ["candidate"], pair_rows)
    write_tsv("audit_summary.tsv",
              ["check_id", "category", "description", "n_checked", "n_failed",
               "status", "note"], rep.summary)
    write_tsv("audit_details.tsv",
              ["check_id", "item", "message"], rep.details)
    write_tsv("manual_review_items.tsv",
              ["item", "issue", "action"], rep.manual)

    # ---------------- report text ----------------------------------------
    n_checks = len(rep.summary)
    n_pass = sum(1 for r in rep.summary if r["status"] == "PASS")
    n_fail = sum(1 for r in rep.summary if r["status"] == "FAIL")
    n_info = sum(1 for r in rep.summary if r["status"] == "INFO")
    try:
        head = subprocess.check_output(
            ["git", "-C", str(ROOT), "rev-parse", "HEAD"],
            text=True).strip()
    except Exception:
        head = "971479f"
    lines = []
    lines.append(f"Phase B 重生成审计报告（{args.label} 全量重生成）")
    lines.append("=" * 72)
    lines.append(f"生成日期: {datetime.date.today().isoformat()}")
    lines.append(f"基准版本: {args.version_note}")
    lines.append(f"Phase A 选点来源: {guides_dir.relative_to(ROOT)} (未修改)")
    lines.append(f"Phase B 输出目录: {phaseb.relative_to(ROOT)} (全新生成，非局部替换)")
    lines.append(f"Phase B 生成命令: python modules/crispr/design_primers.py "
                 f"--guides-tsv {guides_dir.relative_to(ROOT)}/guides_selected.tsv "
                 f"--out-dir {phaseb.relative_to(ROOT)} --flank {args.flank}")
    lines.append(f"翼宽说明: flank={args.flank}（沿用 other_family/coknock/high_assoc 的统一规则；"
                 f"旧基线 36 基因 Phase B 为 flank=600；引物质量约束未变）")
    lines.append(f"审计脚本: modules/crispr/phaseB_audit.py")
    lines.append("")
    lines.append("一、Phase B 文件清单")
    lines.append("-" * 72)
    for fm in file_manifest:
        lines.append(f"  {fm['file']:24s} rows={fm['rows']:<5d} cols={fm['columns']:<3d} md5={fm['md5']}")
    lines.append(f"  primers_order 分组: {dict(Counter(r['group'] for r in order))}")
    lines.append("")
    lines.append(f"二、{len(vf2_guides)} 条 guide 完整清单（详细表见 {args.guides_out_name}）")
    lines.append("-" * 72)
    lines.append("candidate\tsymbol\tg\tprotospacer\tpam\tchrom:start-end(strand)\tcut\tcoverage\tdeepspcas9\toff_max_cfd\tbulge_max\tpromoter\tpairs")
    for g in vf2_guides:
        p = plan_by_key.get((g["candidate"], g["guide_no"]), {})
        lines.append(f"{g['candidate']}\t{g.get('symbol','')}\tg{g['guide_no']}\t{g['protospacer']}\t{g['pam']}\t{g['chrom']}:{g['guide_start']}-{g['guide_end']}({g['strand']})\t{g['cut_site']}\t{g['coverage']}\t{g['deepspcas9']}\t{g['off_max_cfd']}\t{g.get('bulge_max_prob','')}\t{p.get('promoter','')}\t{pair_counts.get((g['candidate'],g['guide_no']),0)}")
    lines.append("")
    lines.append(f"三、变更槽位（详细表见 {args.changed_out_name}）")
    lines.append("-" * 72)
    for c in changed:
        lines.append(f"  {c['candidate']} g{c['guide_no']}  old={c['old_protospacer']}  new={c['new_protospacer']}  "
                     f"DeepSpCas9 {c['old_deepspcas9']}->{c['new_deepspcas9']}  "
                     f"off {c['old_off_max_cfd']}->{c['new_off_max_cfd']}  gate={c['new_bulge_gate']}"
                     + (f"  old_gate={c['old_gate']}" if c['old_gate'] else ""))
    lines.append("")
    lines.append(f"四、双 guide 删除区间分析（{len(pair_rows)} 基因，详细表见 pair_deletion_analysis.tsv）")
    lines.append("-" * 72)
    for r in pair_rows:
        lines.append(f"  {r['candidate']} {r['symbol']}: cuts {r['guide1_cut']}/{r['guide2_cut']} "
                     f"deletion {r['deletion_start']}-{r['deletion_end']} len={r['deletion_len_bp']}bp "
                     f"mod3={r['mod3']} frame_shift={r['frame_shift']} "
                     f"domains={r['pfam_domains'] or 'none'} overlap={r['pfam_overlap_bp']}bp")
    lines.append("")
    lines.append("五、参考基因组版本与材料一致性")
    lines.append("-" * 72)
    for x in ref_info:
        lines.append("  " + x)
    lines.append("  实验材料（转化受体）序列: 未提供；参考基因组-材料一致性 = 待验证（未默认一致）")
    lines.append("")
    lines.append("六、一致性检查结果")
    lines.append("-" * 72)
    lines.append(f"  总检查项={n_checks}  PASS={n_pass}  FAIL={n_fail}  INFO={n_info}")
    for r in rep.summary:
        lines.append(f"  [{r['status']:4s}] {r['check_id']:10s} {r['description']}: "
                     f"checked={r['n_checked']} failed={r['n_failed']}"
                     + (f" | {r['note']}" if r['note'] else ""))
    if rep.details:
        lines.append("  失败明细:")
        for d in rep.details[:200]:
            lines.append(f"    {d['check_id']} {d['item']}: {d['message']}")
    lines.append("")
    lines.append("七、未解决问题与人工审核记录")
    lines.append("-" * 72)
    for m in rep.manual:
        lines.append(f"  - {m['item']}: {m['issue']} -> {m['action']}")
    lines.append("  - Bulge 闸门阈值 0.9/0.5/0.8 仍为试运行实验配置，不是已验证的生物学安全标准。")
    lines.append("  - 本轮只生成计算设计文件与审计报告；未订购引物、未启动实验构建。")
    lines.append("  - 旧 OsbZIP60 g2 序列仅保存在 vfinal2 既有审计轨迹中；本报告及 Phase B 设计/订购文件中均不出现该序列。")
    lines.append("")
    lines.append("结论: " + ("全部一致性检查通过。" if n_fail == 0 else f"存在 {n_fail} 项 FAIL，需人工处理后再交付。"))
    (audit_dir / "PHASE_B_AUDIT_REPORT.txt").write_text(
        "\n".join(lines) + "\n", encoding="utf-8")

    print(f"[phaseB_audit] report -> {audit_dir / 'PHASE_B_AUDIT_REPORT.txt'}")
    print(f"[phaseB_audit] checks: {n_checks} PASS={n_pass} FAIL={n_fail} INFO={n_info}")
    print(f"[phaseB_audit] manual items: {len(rep.manual)}")
    return 0 if n_fail == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
