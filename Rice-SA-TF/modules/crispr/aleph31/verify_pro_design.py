# -*- coding: utf-8 -*-
"""Independent end-to-end cache-free V2 verification of ALL Pro CRISPR-Cas9 deliverables.

Does NOT read ANY optimization caches (`pro_exact_cache`, `pro_bulge_cache`,
`pro_fold_cache`). Recomputes everything from scratch from raw reference
FASTA / GFF3 / RAP-DB / Ensembl 57 / Pfam / public NCBI plasmid GenBank files:

1. [1/5] Fresh whole-genome full-PAM `scan_exact` across all 40 selected guides
   (18 vectors, using `COK_PARTNERS` consistently for `coknock_4cassette`)
   -> bit-exact parity with every suite's `guides_selected.tsv` & selection gates.
2. [2/5] Fresh 12-chromosome V2 `BulgeOffTargetIndex` (`NGG + NAG + NGA`,
   `max_mm=2, include_2bp=True, include_nga=True`) evaluated at exact `cut_site`
   under `RiceBioContext` V2 (MSU7 + Ensembl/RAP-DB CDS):
   -> confirms 0 unintended `1-bp <=1mm` NGG/NAG CDS bulges across all 40 guides,
   -> reports `1-bp+2mm`, `2-bp+1mm`, and `NGA` CDS hits (fails on any severe
      unintended CDS hit with `bulge_score >= 0.25`),
   -> confirms 0 Graf toxic motifs (`graf_gcc`/`graf_tt`) and 0 internal BsaI sites,
   -> confirms `OsbZIP60` (`CCTGGCGGTGAGGTCGGCGA`) -> `LOC_Os06g01320` positive
      control with `thermo_prob >= 0.95` and `bulge_score >= 0.90`.
3. [3/5] Fresh `RiceIsoformConcordance` RAP-DB 2026-02-05 CDS concordance check
   on all 40 delivered guides (flags any intron/UTR discordance).
4. [4/5] Fresh whole-genome exact copy-number (`== 1`) & full-length `dna_3p_dimer`
   verification on ALL ordered genotyping primers (`amplicon_primers.tsv`) AND
   ALL 21/21 spanning deletion primers (`span_primers.tsv`, 20 genes + COK02_Chr9_16kb).
5. [5/5] Independent Biopython re-parse & CDS DNA+AA translation verification
   of ALL 36 assembled circular `.gb` plasmids (`Pubi-H` & `Pubi-B`).
"""
from __future__ import annotations

import csv
import sys
import time
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

from Bio import SeqIO
from Bio.Seq import Seq

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "modules" / "crispr"))

import genotyping_pro as gp  # noqa: E402
import knockout_bio as kb  # noqa: E402
import offtarget_pro as otp  # noqa: E402
import vector_assembler_zeng2018 as va  # noqa: E402
from constants import DIAG_SITES, PRIMER_SP_L1, PRIMER_SP_R  # noqa: E402
from design_targets import GeneIndex, _mm_positions, _seed_mm, host_region  # noqa: E402
from on_target import mit_guide_score, mit_hit_score  # noqa: E402
from reference import OUT_DIR, load_genome, load_locus_transcripts, load_transcripts, revcomp  # noqa: E402

SUITES = ("coknock_4cassette", "high_assoc_2cassette", "other_family_high_assoc")

COK_PARTNERS = {
    "LOC_Os12g02440": "LOC_Os11g02520",
    "LOC_Os11g02520": "LOC_Os12g02440",
    "LOC_Os09g25060": "LOC_Os09g25070",
    "LOC_Os09g25070": "LOC_Os09g25060",
}


def _fresh_exact_worker(rows):
    from off_target import OffTargetIndex

    tx = load_transcripts()
    by_locus = load_locus_transcripts(tx)
    gix = GeneIndex(tx)
    genome = load_genome(sorted({t.chrom for t in tx.values()}))
    idx = OffTargetIndex(genome)
    out = []
    for suite, r, partners in rows:
        ps = r["protospacer"]
        gs = int(r["guide_start"])
        hits = [
            h for h in idx.scan_exact(ps, 4)
            if not (h["mismatches"] == 0 and h["chrom"] == r["chrom"]
                    and abs(h["guide_start"] - gs) < 20)
        ]
        hosts = [gix.host(h["chrom"], h["guide_start"]) for h in hits]
        cocut_i = [i for i, hl in enumerate(hosts) if hl in partners]
        risk_i = [i for i, hl in enumerate(hosts) if hl not in partners]
        mx = hits[0]["cfd"] if hits else 0.0
        su = round(sum(h["cfd"] for h in hits), 4)
        n_gt02 = sum(1 for h in hits if h["cfd"] > 0.2)
        n_seed0 = sum(1 for h in hits if _seed_mm(ps, h["off_protospacer"]) == 0)
        mx_nc = max((hits[i]["cfd"] for i in risk_i), default=0.0)
        su_nc = round(sum(hits[i]["cfd"] for i in risk_i), 4)
        mit = round(mit_guide_score([
            mit_hit_score(_mm_positions(ps, h["off_protospacer"])) for h in hits
        ]), 4) if hits else 100.0
        cocut_cds = sum(
            1 for i in cocut_i if host_region(by_locus, hosts[i], hits[i]["guide_start"]) == "CDS"
        )
        fails = []
        for col, calc in (
            ("off_max_cfd", mx),
            ("off_n_le4mm", len(hits)),
            ("off_sum_cfd", su),
            ("off_n_gt02cfd", n_gt02),
            ("off_n_seed0", n_seed0),
            ("off_n_cocut", len(cocut_i)),
            ("off_cocut_in_cds", cocut_cds),
            ("off_max_cfd_nocut", mx_nc),
            ("off_sum_cfd_nocut", su_nc),
            ("mit_specificity", mit),
        ):
            if abs(float(r[col]) - float(calc)) > 1e-4 + 1e-9:
                fails.append(f"{col}: stored={r[col]} fresh={calc}")
        gate_val = mx_nc if suite == "coknock_4cassette" else mx
        if gate_val > 0.6 + 1e-9:
            gate_lbl = "off_max_cfd_nocut" if suite == "coknock_4cassette" else "off_max_cfd"
            fails.append(f"selection gate violated: {gate_lbl}={gate_val:.4f} > 0.6")
        out.append((suite, r["candidate"], r["guide_no"], ps, fails))
    return out


def _unintended_cds_hosts_at_cut(bio_ctx: otp.RiceBioContext, chrom: str, cut_pos: int,
                                 allowed_hosts: set) -> list:
    """Return all non-transposon MSU7 + Ensembl/RAP-DB CDS hosts at `cut_pos`
    excluding `allowed_hosts` (self + intended co-knockout partner & RAP-DB aliases)."""
    msu_cds = [
        loc for loc in bio_ctx.all_hosts(chrom, cut_pos)
        if loc not in bio_ctx.transposons and bio_ctx._worst_msu_region(loc, cut_pos) == "CDS"
    ]
    ens_cds = [
        loc for loc in bio_ctx.ens_cds_ix.query(chrom, cut_pos)
        if loc not in bio_ctx.transposons
    ]
    return sorted((set(msu_cds) | set(ens_cds)) - allowed_hosts)


def main():
    t0 = time.time()
    print("[verify_pro] Loading raw genome & annotations (ZERO caches) ...", flush=True)
    tx_all = load_transcripts()
    by_locus = load_locus_transcripts(tx_all)
    genome = load_genome([f"Chr{i}" for i in range(1, 13)])
    bio_ctx = otp.RiceBioContext(tx_all, by_locus)

    with open(OUT_DIR / "candidate_summary.tsv", encoding="utf-8") as fh:
        base_sum = {r["candidate"]: r for r in csv.DictReader(fh, delimiter="\t")}
    with open(OUT_DIR / "other_family_high_assoc" / "phaseA" / "candidate_summary.tsv",
              encoding="utf-8") as fh:
        other_sum = {r["candidate"]: r for r in csv.DictReader(fh, delimiter="\t")}
    all_sum = {**base_sum, **other_sum}

    # Gather all 40 selected guides across the 3 suites (with consistent COK_PARTNERS!)
    guide_jobs = []
    for suite in SUITES:
        with open(OUT_DIR / suite / "guides_selected.tsv", encoding="utf-8") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                sr = all_sum[r["candidate"]]
                partners = {p.split(":")[0] for p in sr.get("cocut_partners", "").split(";") if p}
                if suite == "coknock_4cassette" and r["candidate"] in COK_PARTNERS:
                    partners.add(COK_PARTNERS[r["candidate"]])
                guide_jobs.append((suite, r, partners))
    assert len(guide_jobs) == 40, f"Expected 40 guides, got {len(guide_jobs)}"

    # ------------------------------------------------------------------ [1/5]
    print("[verify_pro] 1/5: Fresh full-PAM scan_exact on all 40 guides (no cache) ...", flush=True)
    n_w = 8
    chunks = [guide_jobs[i::n_w] for i in range(n_w)]
    exact_fails = []
    with ProcessPoolExecutor(max_workers=n_w) as ex:
        for part in ex.map(_fresh_exact_worker, chunks):
            for suite, cand, gno, _ps, fails in part:
                if fails:
                    exact_fails.append((f"{suite}:{cand}-g{gno}", "; ".join(fails)))
    print(f"  [1/5] Exact full-PAM parity: {40 - len(exact_fails)}/40 PASS (fails={len(exact_fails)})",
          flush=True)

    # ------------------------------------------------------------------ [2/5]
    print("[verify_pro] 2/5: Fresh 12-chr V2 BulgeOffTargetIndex (NGG+NAG+NGA, max_mm=2, 2bp) "
          "on 40 guides + OsbZIP60 ...", flush=True)
    bidx = otp.BulgeOffTargetIndex(genome, include_nag=True, include_nga=True)
    bulge_1bp_1mm_cds_fails = []
    bulge_severe_other_cds_fails = []
    tier_cds_hits = defaultdict(list)
    graf_fails = []
    bsai_fails = []

    for suite, r, partners in guide_jobs:
        ps = r["protospacer"]
        cand = r["candidate"]
        gid = f"{suite}:{cand}-g{r['guide_no']}"
        allowed_hosts = {cand} | set(partners)
        for loc in list(allowed_hosts):
            allowed_hosts.update(bio_ctx.msu_to_rap.get(loc, ()))

        hits = bidx.scan_bulges(
            ps, max_mm=2, exclude=(r["chrom"], int(r["guide_start"])),
            include_2bp=True, include_nga=True,
        )
        for h in hits:
            cds_hosts = _unintended_cds_hosts_at_cut(
                bio_ctx, h["chrom"], h["cut_site"], allowed_hosts
            )
            if not cds_hosts:
                continue
            tier = otp._bulge_tier(h)
            summary_hit = (
                gid,
                f"hosts={','.join(cds_hosts)} tier={tier} {h['bulge_type']}@{h['bulge_pos']} "
                f"mm={h['mismatches']} {h['pam']}({h['pam_class']}) "
                f"cut={h['chrom']}:{h['cut_site']}{h['strand']} "
                f"score={h['bulge_score']:.4f} thermo={h['thermo_prob']:.4f}",
            )
            tier_cds_hits[tier].append(summary_hit)
            if tier == "1bp_1mm":
                bulge_1bp_1mm_cds_fails.append(summary_hit)
            elif h["bulge_score"] >= 0.25:
                bulge_severe_other_cds_fails.append(summary_hit)

        mot = kb.graf_and_rice_motifs(ps)
        if mot["graf_gcc"] or mot["graf_tt"]:
            graf_fails.append((gid, ps))
        rc = kb.cassette_restriction_check(ps)
        if rc["has_bsai"]:
            bsai_fails.append((gid, ps))

    # Positive control: OsbZIP60 (CCTGGCGGTGAGGTCGGCGA) -> LOC_Os06g01320
    pos_ctrl = bidx.scan_bulges(
        "CCTGGCGGTGAGGTCGGCGA", max_mm=2, include_2bp=True, include_nga=True
    )
    pos_hits = [
        h for h in pos_ctrl
        if "LOC_Os06g01320" in bio_ctx.all_hosts(h["chrom"], h["cut_site"])
    ]
    pos_best = max(pos_hits, key=lambda h: h["bulge_score"]) if pos_hits else None
    pos_ok = bool(
        pos_best is not None
        and pos_best["thermo_prob"] >= 0.95
        and pos_best["bulge_score"] >= 0.90
    )
    pos_desc = (
        f"PASS (thermo={pos_best['thermo_prob']:.4f}, score={pos_best['bulge_score']:.4f}, "
        f"{pos_best['bulge_type']}@{pos_best['bulge_pos']} {pos_best['pam']})"
        if pos_ok else f"FAIL (hits={len(pos_hits)}, best={pos_best})"
    )
    print(
        f"  [2/5] V2 Bulge CDS (unintended @ cut_site, MSU7+Ensembl/RAP-DB): "
        f"1bp<=1mm NGG/NAG={len(bulge_1bp_1mm_cds_fails)} (expect 0); "
        f"1bp+2mm={len(tier_cds_hits['1bp_2mm'])}, 2bp+1mm={len(tier_cds_hits['2bp'])}, "
        f"NGA={len(tier_cds_hits['nga'])} (severe>=0.25 fails={len(bulge_severe_other_cds_fails)}); "
        f"Graf toxic={len(graf_fails)} (expect 0); BsaI={len(bsai_fails)} (expect 0); "
        f"OsbZIP60->LOC_Os06g01320={pos_desc}",
        flush=True,
    )
    for tier_lbl in ("1bp_2mm", "2bp", "nga"):
        if tier_cds_hits[tier_lbl]:
            print(f"        [{tier_lbl} CDS hits ({len(tier_cds_hits[tier_lbl])})]:", flush=True)
            for item, msg in tier_cds_hits[tier_lbl][:15]:
                print(f"          - {item}: {msg}", flush=True)

    # ------------------------------------------------------------------ [3/5]
    print("[verify_pro] 3/5: Fresh RAP-DB 2026-02-05 / Ensembl 57 CDS concordance on all 40 guides ...",
          flush=True)
    target_loci = sorted({r["candidate"] for _, r, _ in guide_jobs})
    concord = kb.RiceIsoformConcordance(target_loci=target_loci)
    rapdb_fails = []
    non_constitutive = []
    for suite, r, _partners in guide_jobs:
        ev = concord.evaluate_cut(r["candidate"], r["chrom"], int(r["cut_site"]))
        gid = f"{suite}:{r['candidate']}-g{r['guide_no']}"
        if not ev["rapdb_cds_concordant"]:
            rapdb_fails.append((
                gid,
                f"RAP-DB non-concordant ({ev['rapdb_id']} @ {r['chrom']}:{r['cut_site']})",
            ))
        if not ev["ensembl_constitutive_cds"]:
            non_constitutive.append(
                f"{gid} ({ev['ensembl_n_cds_hit']}/{ev['ensembl_n_isoforms']}, "
                f"expr_w={ev['expr_weighted_iso_cov']:.2f})"
            )
    print(
        f"  [3/5] RAP-DB 2026-02-05 CDS concordance: {40 - len(rapdb_fails)}/40 PASS "
        f"(fails={len(rapdb_fails)}; Ensembl constitutive={40 - len(non_constitutive)}/40)",
        flush=True,
    )
    if non_constitutive:
        print("        non-constitutive Ensembl isoforms (info):", "; ".join(non_constitutive[:10]),
              flush=True)

    # ------------------------------------------------------------------ [4/5]
    print("[verify_pro] 4/5: Fresh whole-genome copy-number & full-length dna_3p_dimer check "
          "on ALL T0 & 21/21 spanning primers ...", flush=True)
    primers_to_check = []
    dimer_fails = []
    span_fails = []
    span_labels_seen = set()
    span_row_count = 0
    worst_p1_dimer = 0.0
    worst_span_dimer = 0.0
    expected_span_labels = set(target_loci) | {"COK02_Chr9_16kb"}

    for suite in SUITES:
        with open(OUT_DIR / suite / "genotyping_qc.tsv", encoding="utf-8") as fh:
            gqc_map = {
                (r["candidate"], r["guide_no"], r["pair_no"]): r
                for r in csv.DictReader(fh, delimiter="\t")
            }
        with open(OUT_DIR / suite / "amplicon_primers.tsv", encoding="utf-8") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                fs, rs = r["fwd_seq"].upper(), r["rev_seq"].upper()
                primers_to_check.append((f"{suite}:{r['fwd_name']}", fs))
                primers_to_check.append((f"{suite}:{r['rev_name']}", rs))
                gqc_r = gqc_map.get((r["candidate"], r["guide_no"], r["pair_no"]), {})
                sq_mode = gqc_r.get("sq_mode", "shared_SQ")
                sq_seq = r["seq_primer_seq"].upper()
                if sq_mode == "shared_SQ":
                    primers_to_check.append((f"{suite}:{r['seq_primer_name']}", sq_seq))
                if str(r["pair_no"]) == "1":
                    gid = f"{suite}:{r['candidate']}-g{r['guide_no']}-p1"
                    d_run, d_dg = kb.dna_3p_dimer(fs, rs)
                    if d_dg < worst_p1_dimer:
                        worst_p1_dimer = d_dg
                    if d_run >= 4 and d_dg <= -4.0:
                        dimer_fails.append((gid, f"Pair-1 F-R 3' dimer run={d_run} dG={d_dg}"))
                    for role, sq in (("F", fs), ("R", rs)):
                        sr_run, sr_dg = kb.dna_3p_dimer(sq, sq)
                        if sr_run >= 4 and sr_dg <= -4.5:
                            dimer_fails.append((f"{gid}:{role}", f"self-dimer run={sr_run} dG={sr_dg}"))
                    if sq_mode != "fallback_F":
                        sq_run, sq_dg = kb.dna_3p_dimer(sq_seq, sq_seq)
                        if sq_run >= 4 and sq_dg <= -4.5:
                            dimer_fails.append((f"{gid}:SQ", f"SQ self-dimer run={sq_run} dG={sq_dg}"))

        sp_path = OUT_DIR / suite / "span_primers.tsv"
        if not sp_path.exists():
            span_fails.append((suite, "missing span_primers.tsv"))
            continue
        with open(sp_path, encoding="utf-8") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                span_row_count += 1
                lbl = r.get("label") or r.get("candidate", "")
                span_labels_seen.add(lbl)
                chrom = r["chrom"]
                fs, rs = r["fwd_seq"].upper(), r["rev_seq"].upper()
                fp, rp = int(r["fwd_pos"]), int(r["rev_pos"])
                primers_to_check.append((f"{suite}:{r['fwd_name']}", fs))
                primers_to_check.append((f"{suite}:{r['rev_name']}", rs))
                cseq = genome.get(chrom, "")
                if cseq[fp - 1:fp - 1 + len(fs)] != fs or revcomp(cseq[rp - 1:rp - 1 + len(rs)]) != rs:
                    span_fails.append((lbl, f"genome slice mismatch ({chrom}:{fp}/{rp})"))
                wt_bp = rp + len(rs) - fp
                stored_wt = int(r["wt_product_bp"])
                is_tandem = (r.get("mode") == "tandem_deletion_junction" or lbl == "COK02_Chr9_16kb")
                if wt_bp != stored_wt:
                    span_fails.append((lbl, f"wt_product_bp stored={stored_wt} calc={wt_bp}"))
                if not is_tandem and stored_wt > 3000:
                    span_fails.append((lbl, f"wt_product_bp {stored_wt} > 3000"))
                if r.get("cut_margin_fwd", "") != "" and int(r["cut_margin_fwd"]) < 80:
                    span_fails.append((lbl, f"cut_margin_fwd={r['cut_margin_fwd']} < 80"))
                if r.get("cut_margin_rev", "") != "" and int(r["cut_margin_rev"]) < 80:
                    span_fails.append((lbl, f"cut_margin_rev={r['cut_margin_rev']} < 80"))
                d_run, d_dg = kb.dna_3p_dimer(fs, rs)
                if d_dg < worst_span_dimer:
                    worst_span_dimer = d_dg
                if d_run >= 4 and d_dg <= -4.0:
                    dimer_fails.append((f"SPAN:{lbl}", f"F-R 3' dimer run={d_run} dG={d_dg}"))
                for role, sq in (("F", fs), ("R", rs)):
                    sr_run, sr_dg = kb.dna_3p_dimer(sq, sq)
                    if sr_run >= 4 and sr_dg <= -4.5:
                        dimer_fails.append((f"SPAN:{lbl}:{role}", f"self-dimer run={sr_run} dG={sr_dg}"))

    missing_span = sorted(expected_span_labels - span_labels_seen)
    if missing_span:
        span_fails.append(("coverage", f"missing span assays: {','.join(missing_span)}"))
    if span_row_count != 21:
        span_fails.append(("count", f"span rows={span_row_count} != 21"))

    uniq_oligos = sorted({s for _, s in primers_to_check})
    fresh_counts = gp.batch_genome_exact_counts(uniq_oligos, n_workers=8, genome=genome)
    non_uniq = [(nm, s, fresh_counts[s]) for nm, s in primers_to_check if fresh_counts[s] != 1]
    print(
        f"  [4/5] Unique oligos={len(uniq_oligos)}, non-single-copy={len(non_uniq)} (expect 0); "
        f"span assays={span_row_count}/21 (fails={len(span_fails)}); "
        f"full-length dna_3p_dimer fails={len(dimer_fails)} "
        f"(worst Pair-1 dG={worst_p1_dimer:.2f}, worst Span dG={worst_span_dimer:.2f})",
        flush=True,
    )

    # ------------------------------------------------------------------ [5/5]
    print("[verify_pro] 5/5: Independent Biopython re-parse & CDS DNA+AA translation check "
          "on 36 .gb plasmids ...", flush=True)
    pro_dir = OUT_DIR / "pro_design"
    vec_dir = pro_dir / "vectors"
    with open(pro_dir / "digest_plan.tsv", encoding="utf-8") as fh:
        dig_rows = list(csv.DictReader(fh, delimiter="\t"))
    assert len(dig_rows) == 36, f"Expected 36 plasmids, got {len(dig_rows)}"

    bb_cds_cache = {}
    for bb_key, meta in va.BACKBONE_PLASMIDS.items():
        bb_rec = SeqIO.read(str(va.PLASMID_DIR / meta["gb"]), "genbank")
        cds_map = {}
        for f in bb_rec.features:
            if f.type == "CDS":
                lbl = (f.qualifiers.get("product") or f.qualifiers.get("gene")
                       or f.qualifiers.get("label") or ["CDS"])[0]
                if "ccdb" in lbl.lower():
                    continue
                dna = str(f.extract(bb_rec.seq)).upper()
                cds_map[lbl] = (dna, str(Seq(dna).translate(table=11)))
        bb_cds_cache[bb_key] = cds_map

    gb_fails = []
    for r in dig_rows:
        gbp = vec_dir / r["gb_file"]
        rec = SeqIO.read(str(gbp), "genbank")
        seq = str(rec.seq).upper()
        if len(seq) != int(r["length_bp"]):
            gb_fails.append((r["gb_file"], f"length mismatch {len(seq)} != {r['length_bp']}"))
        bsai = len(va._find_circular_sites(seq, "GGTCTC")) + len(va._find_circular_sites(seq, "GAGACC"))
        if bsai != 0:
            gb_fails.append((r["gb_file"], f"BsaI={bsai}"))
        if len(va._find_all(seq, PRIMER_SP_L1)) != 1 or len(va._find_all(seq, revcomp(PRIMER_SP_R))) != 1:
            gb_fails.append((r["gb_file"], "SP-L1/SP-R binding count != 1"))
        if ";".join(map(str, va._digest_circular(seq, "GGCGCGCC"))) != r["asci_frags_bp"]:
            gb_fails.append((r["gb_file"], "AscI mismatch"))
        if ";".join(map(str, va._digest_circular(seq, DIAG_SITES["MluI"]))) != r["mlui_frags_bp"]:
            gb_fails.append((r["gb_file"], "MluI mismatch"))
        if ";".join(map(str, va._digest_circular(seq, DIAG_SITES["SpeI"]))) != r["spei_frags_bp"]:
            gb_fails.append((r["gb_file"], "SpeI mismatch"))

        asm_cds = {}
        for f in rec.features:
            if f.type == "CDS":
                lbl = (f.qualifiers.get("product") or f.qualifiers.get("gene")
                       or f.qualifiers.get("label") or ["CDS"])[0]
                dna = str(f.extract(rec.seq)).upper()
                asm_cds[lbl] = (dna, str(Seq(dna).translate(table=11)))
        for lbl, (dna_ref, aa_ref) in bb_cds_cache[r["backbone"]].items():
            if lbl not in asm_cds:
                gb_fails.append((r["gb_file"], f"CDS missing: {lbl}"))
            elif asm_cds[lbl][0] != dna_ref or asm_cds[lbl][1] != aa_ref:
                gb_fails.append((r["gb_file"], f"CDS DNA/AA altered: {lbl}"))
    print(f"  [5/5] 36 circular .gb plasmids verified (DNA+AA CDS): "
          f"{36 - len(gb_fails)}/36 PASS (fails={len(gb_fails)})", flush=True)

    total_fails = (
        len(exact_fails)
        + len(bulge_1bp_1mm_cds_fails)
        + len(bulge_severe_other_cds_fails)
        + len(graf_fails)
        + len(bsai_fails)
        + (0 if pos_ok else 1)
        + len(rapdb_fails)
        + len(span_fails)
        + len(dimer_fails)
        + len(non_uniq)
        + len(gb_fails)
    )
    print(f"\n[verify_pro] SUMMARY in {time.time() - t0:.1f}s: TOTAL FAILS = {total_fails}", flush=True)
    for tag, flist in (
        ("EXACT FAILS", exact_fails),
        ("BULGE 1bp<=1mm CDS FAILS", bulge_1bp_1mm_cds_fails),
        ("BULGE SEVERE OTHER-TIER CDS FAILS (>=0.25)", bulge_severe_other_cds_fails),
        ("GRAF FAILS", graf_fails),
        ("BSAI FAILS", bsai_fails),
        ("RAP-DB CONCORDANCE FAILS", rapdb_fails),
        ("SPAN PRIMER FAILS", span_fails),
        ("DIMER FAILS", dimer_fails),
        ("NON-UNIQ PRIMERS", non_uniq),
        ("GB FAILS", gb_fails),
    ):
        if flist:
            print(f"  {tag} ({len(flist)}):", flist[:10])
    if not pos_ok:
        print(f"  POS-CTRL FAIL: OsbZIP60 -> LOC_Os06g01320 ({pos_desc})")
    if total_fails > 0:
        sys.exit(1)


if __name__ == "__main__":
    main()
