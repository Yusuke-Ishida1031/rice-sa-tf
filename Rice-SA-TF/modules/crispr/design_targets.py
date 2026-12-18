# -*- coding: utf-8 -*-
"""Phase A: batch CRISPR KO target design for the candidate SA-TF set.

For every candidate TF (Top3 families, Phase-2 outputs):
1. enumerate all SpCas9 NGG targets across the gene span (both strands);
2. score each target (GC / polyT / scaffold pairing / bad marks, CRISPR-GE
   tiers), annotate region and Pfam-domain placement per isoform, and check
   isoform coverage of the cut site;
3. genome-wide off-target search (seed index) scored by CFD (Doench 2016);
4. flag off-targets hosted by paralogs from the Phase-2b homology scan, and
   separate "redundancy co-cut" sites (host is another *candidate* member with
   >= 90% full-length protein identity) from true off-target risk: co-cut is
   the intended outcome of a deliberate double knockout, so it is
   reported on its own (cocut / off_n_cocut / off_max_cfd_nocut) and is not
   counted as residual risk. The 0.6 / 0.7 CFD cap still applies to the
   total maximum, so guide selection stays conservative (a shared site that
   also hits a non-candidate locus can never be rescued by this rule);
5. select up to 2 guides per gene by placement rank (domain-breaking >
   early CDS > other), then Rule Set 2 on-target activity (Doench 2016 /
   Azimuth V3 nopos model, see on_target.py), then fewer bad marks, then
   off-target risk (max CFD, then CFD load); guides above CFD 0.6 are
   excluded first, with a documented relaxation to 0.7 when a gene would
   otherwise have no guide. Selection uses the fast seed-index screen, which
   can only underestimate off-target risk, and every guide that is finally
   reported is re-checked with the exhaustive full-PAM genome scan
   (scan_exact, CRISPR-GE web parity: non-NGG PAMs are scored with their
   Doench 2016 PAM weight), so the delivered off_max_cfd / off_n_le4mm are
   complete for <= 4 mismatches over all PAMs. Selected guides additionally
   carry the Hsu 2013 MIT specificity aggregate and per-site MIT hit scores.

Outputs (results/09_crispr/):
- guides_all_scored.tsv.gz    every enumerated target with annotations
- guides_selected.tsv         chosen guides per TF (orderable)
- off_targets_selected.tsv.gz off-targets of the selected guides
- candidate_summary.tsv       one row per TF (guides, symbols, paralog flags)

Usage: python modules/crispr/design_targets.py [--families WRKY,AP2/ERF,bZIP]
"""
import argparse
import csv
import gzip
import io
import sys
from contextlib import contextmanager
from bisect import bisect_right
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "modules" / "crispr"))

from reference import (  # noqa: E402
    OUT_DIR, load_brief_annotation, load_candidates, load_genome,
    load_locus_transcripts, load_paralog_map, load_pfam,
    load_phenotype_members, load_transcripts, domain_genomic_interval,
    revcomp,
)
from target_engine import GUIDE_LEN, enumerate_targets, score_target  # noqa: E402
from off_target import OffTargetIndex  # noqa: E402
from on_target import rs2_score, mit_hit_score, mit_guide_score  # noqa: E402
from bsai_filter import check_candidate as bsai_check_candidate  # noqa: E402

FAMILY_DOMAIN = {"WRKY": "PF03106", "AP2/ERF": "PF00847", "bZIP": "PF00170"}
# Zeng 2018 GC 40-80 % / 50-70 % efficiency rule is applied by
# target_engine.score_target (bad marks). GC is not a separate ranking key
# any more: the RS2 activity score already contains the GC / Tm / sequence
# features (see on_target.py).
OFF_MAX_SELECT = 0.6      # CRISPR-GE tooltip: >0.6 not recommended
OFF_MAX_FALLBACK = 0.7    # protocol paper: >=0.7 high risk; relaxation tier
# 冗余共切口径：宿主是另一个候选成员，且两者全长蛋白一致性 >= 0.90
#（"近似不可区分"）。注意不能直接用 homologs_per_TF 的 class 标签：
# close_paralog 是 0.40-0.90 的宽带（含 WRKY76/62 串联、OsOBF1-OsbZIP14
# 这类非冗余关系），而 near_identical 还被 0.8 覆盖度门槛卡掉——11g02520
# ↔12g02440 一致性 0.958 却因覆盖度 0.76/0.80 被标 close_paralog。
COCUT_MIN_IDENTITY = 0.90
MAX_MM = 4
MAX_OFF_ROWS = 30
N_SELECT = 2
MIN_CUT_SPACING = 50
FLANK = 2                 # bases outside the gene span kept for PAM pairing


ALL_COLS = [
    "locus", "family", "symbol", "strand", "protospacer", "pam",
    "chrom", "guide_start", "guide_end", "pam_start", "cut_site", "gc_pct",
    "polyt", "pair_len", "bad_mark", "start_base_rule", "region_sel",
    "cds_offset_sel", "in_domain", "place_rank", "isoforms_hit", "coverage",
    "rs2", "off_max_cfd_screen", "off_n_le4mm_screen", "off_host_cds_screen",
    "off_sum_cfd_screen", "off_n_gt02cfd_screen", "off_n_seed0_screen",
    "bulge_max_prob", "bulge_max_cds_off", "bulge_gate",
    "bsai_n_sites", "bsai_hit", "bsai_desc", "selected",
]
SEL_COLS = [
    "candidate", "family", "symbol", "guide_no", "protospacer", "pam",
    "chrom", "guide_start", "guide_end", "strand", "cut_site", "gc_pct",
    "polyt", "pair_len", "bad_mark", "start_base_rule", "region_sel",
    "cds_offset_sel", "in_domain", "place_rank", "isoforms_hit", "coverage",
    "rs2", "deepspcas9", "off_max_cfd", "off_n_le4mm", "off_sum_cfd",
    "off_n_gt02cfd", "off_n_seed0", "mit_specificity", "off_host_cds",
    "off_max_cfd_screen", "cfd_fallback", "off_max_cfd_nocut",
    "off_sum_cfd_nocut", "off_n_cocut", "off_cocut_in_cds",
    "bulge_max_prob", "bulge_max_cds_off", "bulge_gate",
    "bsai_n_sites", "bsai_hit", "pool_sort_rank",
]
OFF_COLS = [
    "candidate", "family", "symbol", "protospacer", "pam",
    "off_chrom", "off_guide_start", "off_guide_end", "off_strand",
    "off_pam", "off_protospacer", "mismatches", "mismatch_desc", "cfd",
    "off_seed_mm", "mit_hit",
    "host_locus", "host_region", "host_paralog_class", "host_is_candidate",
    "cocut",
]
SUM_COLS = [
    "candidate", "family", "symbol", "isoform", "n_isoforms", "domain",
    "domain_span", "n_targets", "n_filtered", "n_searched", "n_selected",
    "guides", "off_max_cfd", "paralog_offtarget_risk", "cfd_fallback",
    "cov_mode", "cov_relaxed", "ot_key",
    "annotation", "cocut_partners", "off_max_cfd_nocut",
]


def log(msg):
    print(f"[design_targets] {msg}", flush=True)


def cut_site(guide_start, guide_end, strand):
    """Blunt cut 3 bp 5' of the PAM: between protospacer positions 17/18."""
    return guide_start + 16 if strand == "+" else guide_end - 16


def _mm_positions(guide, off):
    """0-based mismatch positions between two 20 nt protospacers."""
    return [i for i, (a, b) in enumerate(zip(guide, off)) if a != b]


def _seed_mm(guide, off):
    """Mismatches within the PAM-proximal seed (protospacer positions 9-20,
    0-based 8..19)."""
    return sum(1 for p in _mm_positions(guide, off) if 8 <= p <= 19)


class GeneIndex:
    """Sorted gene spans per chromosome for host-locus lookup.

    maxend[i] = max exon-end of spans[0..i], so a backward walk may stop as
    soon as no earlier-starting gene can still contain pos (handles nested
    genes, e.g. genes inside another gene's intron)."""

    def __init__(self, tx_all):
        by_chr = {}
        for t in tx_all.values():
            if not t.exons:
                continue
            s = min(e[0] for e in t.exons)
            e = max(e[1] for e in t.exons)
            by_chr.setdefault(t.chrom, []).append((s, e, t.locus))
        self.data = {}
        for c, spans in by_chr.items():
            spans.sort()
            starts = [s for s, _e, _l in spans]
            maxend, best = [], -1
            for _s, e, _l in spans:
                best = max(best, e)
                maxend.append(best)
            self.data[c] = (starts, spans, maxend)

    def host(self, chrom, pos):
        starts, spans, maxend = self.data.get(chrom, ([], [], []))
        i = bisect_right(starts, pos) - 1
        while i >= 0:
            if maxend[i] < pos:
                break
            s, e, locus = spans[i]
            if s <= pos <= e:
                return locus
            i -= 1
        return ""


def host_region(by_locus, locus, pos):
    """Region label of pos inside its host locus (first transcript with exons)."""
    for t in by_locus.get(locus, []):
        if t.exons:
            return t.region_of_genomic(pos)
    return "intergenic"


def host_cds_count(sites, gene_ix, by_locus):
    """Number of off-target sites whose host gene has them inside a CDS."""
    n = 0
    for s in sites:
        locus = gene_ix.host(s["chrom"], s["guide_start"])
        if locus and host_region(by_locus, locus, s["guide_start"]) == "CDS":
            n += 1
    return n


def annotate_off_rows(t_sel, off_sites, gene_ix, by_locus, cand_set, fam_off,
                      cocut_partners=frozenset()):
    rows = []
    for o in off_sites:
        host = gene_ix.host(o["chrom"], o["guide_start"])
        pos = _mm_positions(t_sel["protospacer"], o["off_protospacer"])
        rows.append({
            "candidate": t_sel["locus"], "family": t_sel["family"],
            "symbol": t_sel["symbol"], "protospacer": t_sel["protospacer"],
            "pam": t_sel["pam"],
            "off_chrom": o["chrom"], "off_guide_start": o["guide_start"],
            "off_guide_end": o["guide_end"], "off_strand": o["strand"],
            "off_pam": o["pam"], "off_protospacer": o["off_protospacer"],
            "mismatches": o["mismatches"], "mismatch_desc": o["mismatch_desc"],
            "cfd": o["cfd"],
            "off_seed_mm": sum(1 for p in pos if 8 <= p <= 19),
            "mit_hit": round(mit_hit_score(pos), 6),
            "host_locus": host,
            "host_region": host_region(by_locus, host, o["guide_start"]) if host else "intergenic",
            "host_paralog_class": fam_off.get(host, ""),
            "host_is_candidate": "yes" if host in cand_set else "no",
            # 冗余共切：宿主是另一个候选成员且同源等级达近全同/近旁系
            "cocut": "yes" if host in cocut_partners else "no",
        })
    return rows


def selection_sort_key(t, cov_mode="off", ot_key="rs2"):
    """Deterministic selection order for the candidate guide pool.

    cov_mode:
      "off"    legacy order (v2.10 baseline, byte-compatible ranking);
      "prefer" within the same placement tier, guides cutting the CDS of
               every annotated isoform (coverage == 1.0) rank before partial
               ones -- soft isoform-coverage preference;
      "strict" handled in the selection loop (first pass restricted to
               coverage == 1.0 candidates), the sort key is unchanged.
    ot_key: which on-target activity column drives the ranking
      ("rs2" = Rule Set 2 legacy; "deepspcas9" = DeepSpCas9, iteration 2).
    """
    ot = t.get(ot_key, "")
    ot_val = -(ot if ot != "" else -1.0)
    cov_tier = 0
    if cov_mode == "prefer" and float(t["coverage"]) != 1.0:
        cov_tier = 1
    return (t["place_rank"], cov_tier, ot_val, len(t["bad_mark"]),
            t["off_max_cfd"], t["off_sum_cfd"], abs(t["gc_pct"] - 60.0),
            t["cut_site"])


def run_design(candidates, members, paralogs, out_dir=OUT_DIR,
               cov_mode="off", ot_key="rs2",
               bulge_gate=False, bulge_hard_prob=0.9,
               bulge_med_prob=0.5, bulge_fold_min=0.8,
               full_candidates=None, pin_guides=None):
    """Phase A core: design guides for an explicit candidate set.

    candidates: [(locus, family, symbol)]; members: locus -> dict with
    isoform_used / pfam_domain / domain_start / domain_end keys;
    paralogs: locus -> [(homolog_locus, class, identity)].
    cov_mode / ot_key: see selection_sort_key (defaults reproduce the
    v2.10 baseline behaviour exactly).
    bulge_gate: when True, apply the Stage-1 bulge safety gate before
    activity ranking (hard_exclude / manual_review are held out of automatic
    selection and written to bulge_gate_decisions.tsv; only pass candidates
    are ranked and selected). Default False preserves v2.10/vfinal behaviour.
    full_candidates: optional complete candidate list used for redundancy
    co-cut partner detection and host_is_candidate annotation when `candidates`
    is a slice of the full set (keeps slice runs identical to a full run).
    pin_guides: optional {locus: {slot_int: protospacer}} constraining
    designated slots to exactly the approved replacement guide (人工已批准的
    guide 替换).  A pinned slot is filled only after the pinned candidate
    passes every hard gate (bad_mark, internal-BsaI hard filter, off-target
    caps incl. exact rescan, bulge gate, spacing); a failed pin leaves the
    slot empty -- never auto-replaced -- and is written to pin_validation.tsv.
    """
    log("loading candidates / annotations")
    if ot_key == "deepspcas9":
        from on_target_deep import deepspcas9_available
        if not deepspcas9_available():
            raise SystemExit(
                "ot_key=deepspcas9 requires modules/crispr/data/deepspcas9.onnx "
                "(ONNX, input [N,30,4] one-hot ACGT 30mer). See on_target_deep.py "
                "for the weight-acquisition status; refusing to silently fall "
                "back to a different ranking model.")
    tx_all = load_transcripts()
    by_locus = load_locus_transcripts(tx_all)
    brief = load_brief_annotation()
    full_list = candidates if full_candidates is None else full_candidates
    cand_set = {c[0] for c in full_list}
    log(f"{len(candidates)} candidates")

    # 冗余共切伙伴映射：候选成员之间全长一致性 >= COCUT_MIN_IDENTITY 的对
    # （即"双敲"设计中必然同时被切除、互切不构成额外风险的成员）
    cocut_partners = {}
    for locus, _fam, _sym in full_list:
        ps = {h for h, _cls, ident in paralogs.get(locus, [])
              if ident >= COCUT_MIN_IDENTITY and h in cand_set and h != locus}
        if ps:
            cocut_partners[locus] = ps
    for a, ps in list(cocut_partners.items()):
        for b in ps:
            cocut_partners.setdefault(b, set()).add(a)
    for a in sorted(cocut_partners):
        log(f"redundancy pair: {a} <-> {','.join(sorted(cocut_partners[a]))}")

    log("loading genome (12 chr)")
    chroms = sorted({t.chrom for t in tx_all.values()})
    genome = load_genome(chroms)

    log("building genome-wide off-target index")
    index = OffTargetIndex(genome)
    log(f"index built: {len(index.index):,} PAM sites")

    gene_ix = GeneIndex(tx_all)
    pfam = load_pfam() if bulge_gate else None
    if bulge_gate:
        from safety_gate import evaluate_bulge_gate, gate_reason
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    all_rows, sel_rows, off_rows, sum_rows = [], [], [], []
    gate_trail_rows, slot_summary_rows, selected_top_hit_rows = [], [], []
    pin_audit_rows = []
    for locus, family, symbol in candidates:
        mrow = members.get(locus, {})
        iso_used = mrow.get("isoform_used", "")
        t_chosen = tx_all.get(iso_used)
        if t_chosen is None:
            log(f"!! {locus}: isoform {iso_used} not in GFF3, skipped")
            continue
        isoforms = by_locus.get(locus, [])
        # domain: prefer the Phase-2d selected Pfam domain (some bZIPs carry
        # PF07716 Big_bZIP instead of PF00170), fall back to the family default
        domain_acc = mrow.get("pfam_domain") or FAMILY_DOMAIN.get(family)
        dom_span = None
        try:
            ds, de = int(mrow.get("domain_start", 0)), int(mrow.get("domain_end", 0))
        except (TypeError, ValueError):
            ds, de = 0, 0
        if domain_acc and ds and de:
            lo, hi = domain_genomic_interval(t_chosen, domain_acc, ds, de)
            dom_span = (min(lo, hi), max(lo, hi))
        g_lo = min(e[0] for e in t_chosen.exons) - FLANK
        g_hi = max(e[1] for e in t_chosen.exons) + FLANK
        seq = genome[t_chosen.chrom][g_lo - 1:g_hi]

        targets = list(enumerate_targets(seq, offset=g_lo - 1))
        scored = []
        for t in targets:
            t["promoter"] = None
            score_target(t)
            if t["bad_mark"] in ("!!", "!!!"):
                continue
            # P0 (vfinal3_revision1): internal BsaI hard filter.  A candidate
            # carrying GGTCTC / GAGACC in the protospacer, expressed spacer or
            # assembled cassette is never selectable; the annotated row is
            # kept in guides_all_scored for a traceable elimination reason.
            bsai = bsai_check_candidate(t["protospacer"])
            t["bsai_n_sites"] = bsai["ps_n_sites"]
            t["bsai_hit"] = bsai["hit"]
            t["bsai_desc"] = bsai["desc"]
            if bsai["excluded"]:
                t["bsai_filtered"] = "yes"
            cut = cut_site(t["guide_start"], t["guide_end"], t["strand"])
            regions = [iso.region_of_genomic(cut) for iso in isoforms]
            cds_off_sel = t_chosen.cds_offset_of_genomic(cut)
            if not any(r == "CDS" for r in regions):
                continue
            # a cut inside the domain span only breaks the domain if it is
            # actually coding in the chosen isoform (not an intron of it)
            in_dom = bool(dom_span and dom_span[0] - 30 <= cut <= dom_span[1]
                          and cds_off_sel is not None)
            # "hit" = the cut falls in the CDS of that isoform (a UTR/intron
            # cut does not necessarily abolish the encoded protein)
            n_iso_hit = sum(1 for r in regions if r == "CDS")
            coverage = round(n_iso_hit / len(isoforms), 2) if isoforms else 1.0
            early = cds_off_sel is not None and cds_off_sel <= 300
            place = 0 if in_dom else 1 if early else 2 if cds_off_sel else 3
            t.update({
                "locus": locus, "family": family, "symbol": symbol,
                "chrom": t_chosen.chrom, "cut_site": cut,
                "region_sel": t_chosen.region_of_genomic(cut),
                "cds_offset_sel": "" if cds_off_sel is None else cds_off_sel,
                "in_domain": "yes" if in_dom else "no",
                "place_rank": place,
                "isoforms_hit": f"{n_iso_hit}/{len(isoforms)}",
                "coverage": coverage,
            })
            # Rule Set 2 on-target activity (Azimuth V3 nopos): needs the
            # Azimuth 30mer context = 4nt upstream + protospacer + NGG + 3nt
            # downstream on the protospacer strand.
            chrom_len = len(genome[t_chosen.chrom])
            gs, ge = t["guide_start"], t["guide_end"]
            t["rs2"] = ""
            if t["strand"] == "+" and gs - 5 >= 0 and ge + 6 <= chrom_len:
                up = genome[t_chosen.chrom][gs - 5:gs - 1]
                dn = genome[t_chosen.chrom][ge + 3:ge + 6]
            elif t["strand"] == "-" and ge + 4 <= chrom_len and gs - 7 >= 0:
                up = revcomp(genome[t_chosen.chrom][ge:ge + 4])
                dn = revcomp(genome[t_chosen.chrom][gs - 7:gs - 4])
            else:
                up = dn = None
            if up is not None:
                v = rs2_score(t["protospacer"], up, t["pam"], dn)
                if v is not None:
                    t["rs2"] = round(v, 6)
            # iteration-2 on-target model (same 30mer context: 4nt upstream +
            # protospacer + PAM + 3nt downstream). Lazy import so the legacy
            # path never touches the deep-learning dependency. Score scale is
            # 0-100 (official DeepSpCas9 convention, %.3f output); "" when the
            # context is unscoreable (N bases) -- never None, which would
            # crash the selection sort key.
            if ot_key == "deepspcas9" and up is not None:
                from on_target_deep import deepspcas9_score
                v = deepspcas9_score(up + t["protospacer"] + t["pam"] + dn)
                t["deepspcas9"] = "" if v is None else round(v, 3)
            scored.append(t)

        log(f"{locus} {symbol or ''}: {len(targets)} targets, "
            f"{len(scored)} after hard filter -> off-target search")
        fam_off = {h: cls for h, cls, _id in paralogs.get(locus, [])}
        pool, bsai_excluded, n_searched = [], [], 0
        for t in scored:
            ots = index.search(t["protospacer"], max_mismatches=MAX_MM,
                               max_results=MAX_OFF_ROWS)
            n_searched += 1
            off_sites = [o for o in ots
                         if not (o["mismatches"] == 0
                                 and o["chrom"] == t_chosen.chrom
                                 and abs(o["guide_start"] - t["guide_start"]) < GUIDE_LEN)]
            off_sites = off_sites[:MAX_OFF_ROWS]
            t["off_sites"] = off_sites
            t["off_max_cfd"] = max((o["cfd"] for o in off_sites), default=0.0)
            # screen count is capped by search(max_results=MAX_OFF_ROWS):
            # it is a top-N-by-CFD estimate, not the true <=4mm count
            t["off_n_le4mm"] = len(off_sites)
            t["off_host_cds"] = host_cds_count(off_sites, gene_ix, by_locus)
            # screen-based off-target load aggregates (top-30 view)
            t["off_sum_cfd"] = round(sum(o["cfd"] for o in off_sites), 4)
            t["off_n_gt02cfd"] = sum(1 for o in off_sites if o["cfd"] > 0.2)
            t["off_n_seed0"] = sum(1 for o in off_sites
                                   if _seed_mm(t["protospacer"],
                                               o["off_protospacer"]) == 0)
            if t.get("bsai_filtered") == "yes":
                # P0 hard filter: fully annotated for audit, never selectable
                bsai_excluded.append(t)
            else:
                pool.append(t)
        if bsai_excluded:
            log(f"{locus}: {len(bsai_excluded)} candidates hard-filtered by "
                "internal BsaI site (kept in guides_all_scored for audit)")

        # documented priority: domain-breaking > RS2 activity > fewer bad
        # marks > lower off-target risk (max CFD) > lower CFD load > closest
        # to ideal GC (final tiebreak)
        pool.sort(key=lambda t: selection_sort_key(t, cov_mode=cov_mode,
                                                   ot_key=ot_key))
        pool_rank = {id(t): i for i, t in enumerate(pool, 1)}

        selected, cfd_fallback = [], "no"
        gene_eval = []
        bulge_cache = {}

        def exact_verify(t):
            """Exhaustive rescan of one candidate; the fast screen can only
            underestimate the true maximum CFD, never overestimate it.

            Two-stage: scan_exact_until() rejects guides with any site above
            the loosest cap (0.7) cheaply (vectorized, unrounded block max);
            survivors get the full site list from scan_exact()."""
            if "off_max_cfd_exact" in t:
                return t
            exceeded, _ = index.scan_exact_until(t["protospacer"], MAX_MM,
                                                 cap=OFF_MAX_FALLBACK,
                                                 exclude=(t_chosen.chrom,
                                                          t["guide_start"]))
            if exceeded:
                t["exact_sites"] = None               # marker: max > 0.7
                t["off_max_cfd_exact"] = None
                return t
            hits = [h for h in index.scan_exact(t["protospacer"], MAX_MM)
                    if not (h["mismatches"] == 0
                            and h["chrom"] == t_chosen.chrom
                            and abs(h["guide_start"] - t["guide_start"]) < GUIDE_LEN)]
            t["exact_sites"] = hits
            t["off_max_cfd_exact"] = hits[0]["cfd"] if hits else 0.0
            t["off_n_exact"] = len(hits)
            t["off_host_cds_exact"] = host_cds_count(hits, gene_ix, by_locus)
            t["off_sum_cfd_exact"] = round(sum(h["cfd"] for h in hits), 4)
            t["off_n_gt02cfd_exact"] = sum(1 for h in hits if h["cfd"] > 0.2)
            t["off_n_seed0_exact"] = sum(1 for h in hits
                                         if _seed_mm(t["protospacer"],
                                                     h["off_protospacer"]) == 0)
            # 冗余共切（预期双敲）与残余风险分开统计：共切位点不计入
            # off_max_cfd_nocut / off_sum_cfd_nocut，单列计数与 CDS 分布
            partners = cocut_partners.get(locus, set())
            host_pairs = [(h, gene_ix.host(h["chrom"], h["guide_start"]))
                          for h in hits]
            cocut_hits = [(h, host) for h, host in host_pairs if host in partners]
            risk_hits = [(h, host) for h, host in host_pairs if host not in partners]
            t["off_n_cocut_exact"] = len(cocut_hits)
            by_host = {}
            for _h, host in cocut_hits:
                by_host[host] = by_host.get(host, 0) + 1
            t["cocut_by_host"] = by_host
            t["off_cocut_in_cds_exact"] = sum(
                1 for h, host in cocut_hits
                if host_region(by_locus, host, h["guide_start"]) == "CDS")
            t["off_max_cfd_nocut_exact"] = max((h["cfd"] for h, _ in risk_hits),
                                               default=0.0)
            t["off_sum_cfd_nocut_exact"] = round(sum(h["cfd"] for h, _ in risk_hits), 4)
            # 残余旁系风险：非共切位点落在同源等级已知的宿主里
            t["paralog_risk_exact"] = any(fam_off.get(host) for _h, host in risk_hits)
            t["mit_specificity_exact"] = round(mit_guide_score(
                [mit_hit_score(_mm_positions(t["protospacer"], h["off_protospacer"]))
                 for h in hits]), 4)
            return t

        # ---- pinned replacement slots (vfinal3_revision1 approved guides) ----
        # A pinned slot must be filled by exactly the approved protospacer and
        # only after it passes every hard gate; a failed pin leaves the slot
        # empty (no low-quality auto-replacement) and is written to
        # pin_validation.tsv for the status layer / manual review.
        pins = {int(k): v
                for k, v in (pin_guides or {}).get(locus, {}).items()}
        pin_state = {}
        for slot, ps_pin in sorted(pins.items()):
            st = {"slot": slot, "ps": ps_pin, "t": None, "ok": False,
                  "cap70": False, "reason": ""}
            matches = [t for t in pool if t["protospacer"] == ps_pin]
            if len(matches) != 1:
                st["reason"] = (
                    "pinned protospacer not found uniquely in the scored pool "
                    f"(n={len(matches)}); likely removed by a hard filter "
                    "(bad_mark / internal BsaI / non-CDS cut)")
            else:
                t = matches[0]
                st["t"] = t
                if t.get("bsai_filtered") == "yes":
                    st["reason"] = ("internal BsaI site(s): "
                                    f"{t.get('bsai_desc', '')}")
                elif t["off_max_cfd"] > OFF_MAX_FALLBACK:
                    st["reason"] = (f"screen off_max_cfd {t['off_max_cfd']} > "
                                    f"{OFF_MAX_FALLBACK}")
                else:
                    if bulge_gate:
                        gate = bulge_cache.get(id(t))
                        if gate is None:
                            gate = evaluate_bulge_gate(
                                index, locus, t["protospacer"],
                                t_chosen.chrom, t["guide_start"], t["strand"],
                                gene_ix, by_locus, pfam,
                                cocut_partners.get(locus, set()),
                                hard_prob=bulge_hard_prob,
                                med_prob=bulge_med_prob,
                                fold_min=bulge_fold_min)
                            bulge_cache[id(t)] = gate
                            t["bulge_max_prob"] = gate["max_prob"]
                            t["bulge_max_cds_off"] = gate["max_cds_off"]
                            t["bulge_gate"] = gate["gate"]
                            gene_eval.append((t, gate))
                        if gate["gate"] != "pass":
                            st["reason"] = (f"bulge gate {gate['gate']}: "
                                            + gate_reason(gate))
                    if not st["reason"]:
                        exact_verify(t)
                        m = t["off_max_cfd_exact"]
                        if m is None or m > OFF_MAX_FALLBACK:
                            st["reason"] = (f"exact off_max_cfd > "
                                            f"{OFF_MAX_FALLBACK}")
                        else:
                            st["ok"] = True
                            st["cap70"] = m > OFF_MAX_SELECT
            pin_state[slot] = st
            log(f"pin {locus} g{slot} {ps_pin}: "
                + ("OK" + (" (needs fallback cap 0.7)" if st["cap70"] else "")
                   if st["ok"] else "FAILED: " + st["reason"]))

        non_pin_slots = N_SELECT - len(pin_state)
        filled, pending_pin = -1, False
        used_pin_map = {}
        for cap in (OFF_MAX_SELECT, OFF_MAX_FALLBACK):
            # cov_mode="strict": first pass only considers candidates whose
            # cut site lands in the CDS of every annotated isoform; if fewer
            # than N_SELECT survive the gates, the pass is retried without
            # the restriction (fallback is annotated via cov_relaxed).
            passes = [(True, False), (False, False)] if cov_mode == "strict" \
                else [(False, False)]
            selected = []
            cov_relaxed = ""
            for restrict_cov, _unused in passes:
                selected = []
                used_pin_map = {}
                # pinned slots first: the approved guide occupies its slot at
                # the cap tier it passed; a cap70 pin stays reserved for the
                # fallback pass (slot empty at the 0.6 tier)
                for slot, st in sorted(pin_state.items()):
                    if not st["ok"]:
                        continue
                    if st["cap70"] and cap != OFF_MAX_FALLBACK:
                        continue
                    if restrict_cov and float(st["t"]["coverage"]) != 1.0:
                        continue
                    selected.append(st["t"])
                    used_pin_map[slot] = st["t"]
                pinned_ps = {st["ps"] for st in pin_state.values()}
                filled = 0
                for t in pool:
                    if filled >= non_pin_slots:
                        break
                    if t["protospacer"] in pinned_ps:
                        continue
                    if restrict_cov and float(t["coverage"]) != 1.0:
                        continue
                    if t["off_max_cfd"] > cap:
                        continue          # screen > cap implies exact > cap
                    if any(abs(t["cut_site"] - s["cut_site"]) < MIN_CUT_SPACING
                           for s in selected):
                        continue
                    if bulge_gate:
                        gate = bulge_cache.get(id(t))
                        if gate is None:
                            gate = evaluate_bulge_gate(
                                index, locus, t["protospacer"], t_chosen.chrom,
                                t["guide_start"], t["strand"], gene_ix,
                                by_locus, pfam, cocut_partners.get(locus, set()),
                                hard_prob=bulge_hard_prob,
                                med_prob=bulge_med_prob,
                                fold_min=bulge_fold_min)
                            bulge_cache[id(t)] = gate
                            t["bulge_max_prob"] = gate["max_prob"]
                            t["bulge_max_cds_off"] = gate["max_cds_off"]
                            t["bulge_gate"] = gate["gate"]
                            gene_eval.append((t, gate))
                        if gate["gate"] != "pass":
                            continue
                    exact_verify(t)
                    m = t["off_max_cfd_exact"]
                    if m is None or m > cap:
                        continue
                    selected.append(t)
                    filled += 1
                used_ids = {id(x) for x in used_pin_map.values()}
                pending_pin = any(st["ok"] and id(st["t"]) not in used_ids
                                  for st in pin_state.values())
                if filled >= non_pin_slots and not pending_pin:
                    break
            if filled >= non_pin_slots and not pending_pin:
                break
            if cov_mode == "strict" and selected and \
                    any(float(s["coverage"]) != 1.0 for s in selected):
                cov_relaxed = "yes"
        if selected and max(s["off_max_cfd_exact"] for s in selected
                            if s["off_max_cfd_exact"] is not None) > OFF_MAX_SELECT:
            cfd_fallback = "yes"

        sel_paralog_risk = "no"
        sel_ids = {id(t) for t in selected}
        sel_guide_no = {}
        if pins:
            # slot-designated numbering: pinned guides keep their approved
            # slot number; remaining guides fill the free slots in
            # place_rank order (guide_no == slot, never renumbered)
            by_slot = dict(used_pin_map)
            used_ids = {id(x) for x in used_pin_map.values()}
            rest = sorted((t for t in selected if id(t) not in used_ids),
                          key=lambda x: x["place_rank"])
            free = [s for s in range(1, N_SELECT + 1) if s not in by_slot]
            for t, s in zip(rest, free):
                by_slot[s] = t
            ordered = [by_slot[s] for s in sorted(by_slot)]
            slot_nos = sorted(by_slot)
        else:
            ordered = sorted(selected, key=lambda x: x["place_rank"])
            slot_nos = None
        for i, t in enumerate(ordered, 1):
            gno = slot_nos[i - 1] if slot_nos else i
            sel_guide_no[id(t)] = gno
            sel_rows.append({
                "candidate": locus, "family": family, "symbol": symbol,
                "guide_no": gno, "protospacer": t["protospacer"], "pam": t["pam"],
                "chrom": t_chosen.chrom, "guide_start": t["guide_start"],
                "guide_end": t["guide_end"], "strand": t["strand"],
                "cut_site": t["cut_site"], "gc_pct": t["gc_pct"],
                "polyt": t["polyt"], "pair_len": t["pair_len"],
                "bad_mark": t["bad_mark"], "start_base_rule": t["start_base_rule"],
                "region_sel": t["region_sel"], "cds_offset_sel": t["cds_offset_sel"],
                "in_domain": t["in_domain"], "place_rank": t["place_rank"],
                "isoforms_hit": t["isoforms_hit"], "coverage": t["coverage"],
                "rs2": t["rs2"],
                "deepspcas9": t.get("deepspcas9", ""),
                "off_max_cfd": t["off_max_cfd_exact"],
                "off_n_le4mm": t["off_n_exact"],
                "off_sum_cfd": t["off_sum_cfd_exact"],
                "off_n_gt02cfd": t["off_n_gt02cfd_exact"],
                "off_n_seed0": t["off_n_seed0_exact"],
                "mit_specificity": t["mit_specificity_exact"],
                "off_host_cds": t["off_host_cds_exact"],
                "off_max_cfd_screen": t["off_max_cfd"],
                "cfd_fallback": cfd_fallback,
                "off_max_cfd_nocut": t["off_max_cfd_nocut_exact"],
                "off_sum_cfd_nocut": t["off_sum_cfd_nocut_exact"],
                "off_n_cocut": t["off_n_cocut_exact"],
                "off_cocut_in_cds": t["off_cocut_in_cds_exact"],
                "bulge_max_prob": t.get("bulge_max_prob", ""),
                "bulge_max_cds_off": t.get("bulge_max_cds_off", ""),
                "bulge_gate": t.get("bulge_gate", ""),
                "bsai_n_sites": t.get("bsai_n_sites", ""),
                "bsai_hit": t.get("bsai_hit", ""),
                "pool_sort_rank": pool_rank.get(id(t), ""),
            })
            rows = annotate_off_rows(t, t["exact_sites"][:MAX_OFF_ROWS],
                                     gene_ix, by_locus, cand_set, fam_off,
                                     cocut_partners.get(locus, frozenset()))
            off_rows.extend(rows)
            if t.get("paralog_risk_exact"):
                sel_paralog_risk = "yes"

        # pinned-slot audit rows (validation evidence for the status layer)
        for slot, st in sorted(pin_state.items()):
            t = st["t"]
            sp_other = ""
            if st["ok"]:
                others = [x for x in selected if id(x) != id(t)]
                if others:
                    sp_other = min(abs(t["cut_site"] - x["cut_site"])
                                   for x in others)
            pin_audit_rows.append({
                "locus": locus, "symbol": symbol, "slot_guide_no": slot,
                "pinned_protospacer": st["ps"],
                "pin_status": "ok" if st["ok"] else "failed",
                "failure_reason": st["reason"],
                "resolved_protospacer": t["protospacer"] if t else "",
                "chrom": t_chosen.chrom if t else "",
                "guide_start": t["guide_start"] if t else "",
                "guide_end": t["guide_end"] if t else "",
                "strand": t["strand"] if t else "",
                "pam": t["pam"] if t else "",
                "cut_site": t["cut_site"] if t else "",
                "gc_pct": t["gc_pct"] if t else "",
                "polyt": t["polyt"] if t else "",
                "pair_len": t["pair_len"] if t else "",
                "bad_mark": t["bad_mark"] if t else "",
                "region_sel": t["region_sel"] if t else "",
                "cds_offset_sel": t["cds_offset_sel"] if t else "",
                "in_domain": t["in_domain"] if t else "",
                "place_rank": t["place_rank"] if t else "",
                "coverage": t["coverage"] if t else "",
                "isoforms_hit": t["isoforms_hit"] if t else "",
                "rs2": t["rs2"] if t else "",
                "deepspcas9": t.get("deepspcas9", "") if t else "",
                "off_max_cfd_screen": t["off_max_cfd"] if t else "",
                "off_max_cfd_exact":
                    t.get("off_max_cfd_exact", "") if t else "",
                "off_n_le4mm_exact": t.get("off_n_exact", "") if t else "",
                "off_host_cds_exact": t.get("off_host_cds_exact", "")
                    if t else "",
                "mit_specificity": t.get("mit_specificity_exact", "")
                    if t else "",
                "bulge_max_prob": t.get("bulge_max_prob", "") if t else "",
                "bulge_max_cds_off": t.get("bulge_max_cds_off", "")
                    if t else "",
                "bulge_gate": t.get("bulge_gate", "") if t else "",
                "bsai_n_sites": t.get("bsai_n_sites", "") if t else "",
                "bsai_hit": t.get("bsai_hit", "") if t else "",
                "spacing_to_other_selected_bp": sp_other,
                "cfd_cap_tier_used": ("0.7" if st["cap70"] else
                                      "0.6" if st["ok"] else ""),
            })

        partner_counts = sorted(
            (p, sum(s["cocut_by_host"].get(p, 0) for s in selected))
            for p in cocut_partners.get(locus, set()))
        sum_rows.append({
            "candidate": locus, "family": family, "symbol": symbol,
            "isoform": iso_used, "n_isoforms": len(isoforms),
            "domain": domain_acc or "",
            "domain_span": f"{dom_span[0]}-{dom_span[1]}" if dom_span else "",
            "n_targets": len(targets), "n_filtered": len(scored),
            "n_searched": n_searched, "n_selected": len(selected),
            "guides": ";".join(s["protospacer"] + s["pam"] for s in selected),
            "off_max_cfd": max((s["off_max_cfd_exact"] for s in selected), default=""),
            "paralog_offtarget_risk": sel_paralog_risk,
            "cfd_fallback": cfd_fallback,
            "cov_mode": cov_mode, "cov_relaxed": cov_relaxed or "no",
            "ot_key": ot_key,
            "annotation": brief.get(locus, ""),
            "cocut_partners": ";".join(f"{p}:{n}" for p, n in partner_counts),
            "off_max_cfd_nocut": max(
                (s["off_max_cfd_nocut_exact"] for s in selected), default=""),
        })
        if bulge_gate:
            n_pass = sum(1 for _t, g in gene_eval if g["gate"] == "pass")
            n_review = sum(1 for _t, g in gene_eval if g["gate"] == "review")
            n_excl = sum(1 for _t, g in gene_eval if g["gate"] == "excluded")
            slots_filled = len(selected)
            slots_unfilled = max(0, N_SELECT - slots_filled)
            due_hold = slots_unfilled if (n_review > 0 and slots_unfilled > 0) else 0
            slot_summary_rows.append({
                "locus": locus, "symbol": symbol or "",
                "slots_required": N_SELECT, "slots_filled": slots_filled,
                "slots_unfilled": slots_unfilled,
                "slots_unfilled_due_to_hold": due_hold,
                "n_evaluated": len(gene_eval), "n_pass": n_pass,
                "n_review": n_review, "n_hard_exclude": n_excl,
                "review_candidates": ";".join(
                    t["protospacer"] for t, g in gene_eval
                    if g["gate"] == "review"),
                "selected_guides": ";".join(
                    s["protospacer"] for s in selected),
                "note": ("hold: review candidates are NOT auto-selected; "
                         "unfilled slot(s) need manual decision")
                if due_hold else "",
            })
            for t, gate in gene_eval:
                top = gate["risk_hits"][0] if gate["risk_hits"] else None
                gate_trail_rows.append({
                    "locus": locus, "symbol": symbol or "",
                    "protospacer": t["protospacer"], "pam": t["pam"],
                    "chrom": t_chosen.chrom, "guide_start": t["guide_start"],
                    "guide_end": t["guide_end"], "strand": t["strand"],
                    "cut_site": t["cut_site"], "place_rank": t["place_rank"],
                    "coverage": t["coverage"], "bad_mark": t["bad_mark"],
                    "rs2": t.get("rs2", ""),
                    "deepspcas9": t.get("deepspcas9", ""),
                    "off_max_cfd_screen": t.get("off_max_cfd", ""),
                    "off_max_cfd_exact": t.get("off_max_cfd_exact", ""),
                    "off_n_le4mm": t.get("off_n_exact", ""),
                    "off_host_cds": t.get("off_host_cds_exact", ""),
                    "mit_specificity": t.get("mit_specificity_exact", ""),
                    "bulge_max_prob": gate["max_prob"],
                    "bulge_max_cds_off": gate["max_cds_off"],
                    "gate": gate["gate"], "reason": gate_reason(gate),
                    "top_bulge_type": top["bulge_type"] if top else "",
                    "top_bulge_pos": top["bulge_pos"] if top else "",
                    "top_mismatches": top["mismatches"] if top else "",
                    "top_cfd_bulge": top["cfd_bulge"] if top else "",
                    "top_prob": top["prob"] if top else "",
                    "top_fold_min": top["fold_min"] if top else "",
                    "top_fold_max": top["fold_max"] if top else "",
                    "top_host": top["host_locus"] if top else "",
                    "top_region": top["host_region"] if top else "",
                    "top_consequence": top["consequence"] if top else "",
                    "top_cds_offset": top["cds_offset"] if top else "",
                    "top_pfam": top["pfam"] if top else "",
                    "pool_sort_rank": pool_rank.get(id(t), ""),
                    "final_guide_no": sel_guide_no.get(id(t), ""),
                    "selected": "yes" if id(t) in sel_ids else "no",
                })
                if id(t) in sel_ids:
                    for h in gate.get("top_hits", []):
                        selected_top_hit_rows.append({
                            "locus": locus, "symbol": symbol or "",
                            "guide_no": sel_guide_no.get(id(t), ""),
                            "protospacer": t["protospacer"],
                            "bulge_type": h["bulge_type"],
                            "bulge_pos": h["bulge_pos"],
                            "mismatches": h["mismatches"],
                            "cfd_bulge": h["cfd_bulge"],
                            "bulge_prob": h["prob"],
                            "fold_min": h["fold_min"],
                            "fold_max": h["fold_max"],
                            "off_chrom": h["off_chrom"],
                            "off_guide_start": h["off_guide_start"],
                            "off_guide_end": h["off_guide_end"],
                            "off_strand": h["off_strand"],
                            "off_pam": h["off_pam"],
                            "host_locus": h["host_locus"],
                            "host_region": h["host_region"],
                            "consequence": h["consequence"],
                            "cds_offset": h["cds_offset"],
                            "pfam": h["pfam"],
                            "tier": h["tier"],
                            "is_self": "yes" if h.get("is_self") else "no",
                            "is_cocut": "yes" if h.get("is_cocut") else "no",
                        })
        for t in pool + bsai_excluded:
            row = {k: t.get(k, "") for k in ALL_COLS
                   if not k.endswith("_screen")}
            row["off_max_cfd_screen"] = t["off_max_cfd"]
            row["off_n_le4mm_screen"] = t["off_n_le4mm"]
            row["off_host_cds_screen"] = t["off_host_cds"]
            row["off_sum_cfd_screen"] = t["off_sum_cfd"]
            row["off_n_gt02cfd_screen"] = t["off_n_gt02cfd"]
            row["off_n_seed0_screen"] = t["off_n_seed0"]
            row["selected"] = "yes" if id(t) in sel_ids else "no"
            all_rows.append(row)

    if bulge_gate:
        dec_cols = [
            "locus", "symbol", "protospacer", "pam", "chrom", "guide_start",
            "guide_end", "strand", "cut_site", "place_rank", "coverage",
            "bad_mark", "rs2", "deepspcas9", "off_max_cfd_screen",
            "off_max_cfd_exact", "off_n_le4mm", "off_host_cds",
            "mit_specificity", "bulge_max_prob", "bulge_max_cds_off",
            "gate", "reason", "top_bulge_type", "top_bulge_pos",
            "top_mismatches", "top_cfd_bulge", "top_prob", "top_fold_min",
            "top_fold_max", "top_host", "top_region", "top_consequence",
            "top_cds_offset", "top_pfam", "pool_sort_rank", "final_guide_no",
            "selected",
        ]
        with open(out_dir / "bulge_gate_decisions.tsv", "w", newline="",
                  encoding="utf-8") as fh:
            w = csv.DictWriter(fh, dec_cols, delimiter="\t")
            w.writeheader()
            w.writerows(gate_trail_rows)
        slot_cols = [
            "locus", "symbol", "slots_required", "slots_filled",
            "slots_unfilled", "slots_unfilled_due_to_hold", "n_evaluated",
            "n_pass", "n_review", "n_hard_exclude", "review_candidates",
            "selected_guides", "note",
        ]
        with open(out_dir / "gate_slot_summary.tsv", "w", newline="",
                  encoding="utf-8") as fh:
            w = csv.DictWriter(fh, slot_cols, delimiter="\t")
            w.writeheader()
            w.writerows(slot_summary_rows)
        hit_cols = [
            "locus", "symbol", "guide_no", "protospacer", "bulge_type",
            "bulge_pos", "mismatches", "cfd_bulge", "bulge_prob", "fold_min",
            "fold_max", "off_chrom", "off_guide_start", "off_guide_end",
            "off_strand", "off_pam", "host_locus", "host_region",
            "consequence", "cds_offset", "pfam", "tier", "is_self",
            "is_cocut",
        ]
        with open(out_dir / "selected_guide_bulge_top_hits.tsv", "w",
                  newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, hit_cols, delimiter="\t")
            w.writeheader()
            w.writerows(selected_top_hit_rows)
    if pin_guides:
        pin_cols = [
            "locus", "symbol", "slot_guide_no", "pinned_protospacer",
            "pin_status", "failure_reason", "resolved_protospacer", "chrom",
            "guide_start", "guide_end", "strand", "pam", "cut_site", "gc_pct",
            "polyt", "pair_len", "bad_mark", "region_sel", "cds_offset_sel",
            "in_domain", "place_rank", "coverage", "isoforms_hit", "rs2",
            "deepspcas9", "off_max_cfd_screen", "off_max_cfd_exact",
            "off_n_le4mm_exact", "off_host_cds_exact", "mit_specificity",
            "bulge_max_prob", "bulge_max_cds_off", "bulge_gate",
            "bsai_n_sites", "bsai_hit", "spacing_to_other_selected_bp",
            "cfd_cap_tier_used",
        ]
        with open(out_dir / "pin_validation.tsv", "w", newline="",
                  encoding="utf-8") as fh:
            w = csv.DictWriter(fh, pin_cols, delimiter="\t")
            w.writeheader()
            w.writerows(pin_audit_rows)
        log(f"pin validation rows: {len(pin_audit_rows)} -> pin_validation.tsv")
    write_outputs(all_rows, sel_rows, off_rows, sum_rows, out_dir)
    log(f"done: {len(sum_rows)} TFs, {len(sel_rows)} guides, "
        f"{len(off_rows)} off-target rows")


@contextmanager
def _open_gz(path):
    """gzip 写入并固定 header mtime=0，保证复跑后字节级 MD5 一致。"""
    with open(path, "wb") as raw:
        with gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0) as gz:
            with io.TextIOWrapper(gz, encoding="utf-8", newline="") as fh:
                yield fh


def write_outputs(all_rows, sel_rows, off_rows, sum_rows, out_dir=OUT_DIR):
    out_dir = Path(out_dir)
    out_all = out_dir / "guides_all_scored.tsv.gz"
    with _open_gz(out_all) as fh:
        w = csv.DictWriter(fh, ALL_COLS, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        w.writerows(all_rows)

    with open(out_dir / "guides_selected.tsv", "w", newline="",
              encoding="utf-8") as fh:
        w = csv.DictWriter(fh, SEL_COLS, delimiter="\t")
        w.writeheader()
        w.writerows(sel_rows)

    with _open_gz(out_dir / "off_targets_selected.tsv.gz") as fh:
        w = csv.DictWriter(fh, OFF_COLS, delimiter="\t")
        w.writeheader()
        w.writerows(off_rows)

    with open(out_dir / "candidate_summary.tsv", "w", newline="",
              encoding="utf-8") as fh:
        w = csv.DictWriter(fh, SUM_COLS, delimiter="\t")
        w.writeheader()
        w.writerows(sum_rows)


def load_candidate_tsv(path):
    """Custom candidate table (locus, family, symbol, isoform_used,
    pfam_domain, domain_start, domain_end) -> (candidates, members)."""
    candidates, members = [], {}
    with open(path, encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            locus = row["locus"]
            candidates.append((locus, row["family"], row.get("symbol", "")))
            members[locus] = row
    return candidates, members


def load_homolog_tsv(path):
    """Custom homolog table (same columns as homologs_per_TF.tsv) -> paralog map."""
    out = {}
    with open(path, encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            out.setdefault(row["candidate"], []).append(
                (row["homolog_locus"], row["class"], float(row["identity"])))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--families", default="WRKY,AP2/ERF,bZIP")
    ap.add_argument("--candidates-tsv", default="",
                    help="optional custom candidate TSV (locus, family, symbol, "
                         "isoform_used, pfam_domain, domain_start, domain_end)")
    ap.add_argument("--homologs-tsv", default="",
                    help="optional custom paralog table "
                         "(same columns as homologs_per_TF.tsv)")
    ap.add_argument("--out-dir", default="",
                    help="optional output directory (default results/09_crispr)")
    ap.add_argument("--cov-mode", default="off", choices=["off", "prefer", "strict"],
                    help="isoform-coverage handling in guide selection "
                         "(off = v2.10 legacy behaviour)")
    ap.add_argument("--ot-key", default="rs2", choices=["rs2", "deepspcas9"],
                    help="on-target activity model used for ranking")
    ap.add_argument("--bulge-gate", action="store_true",
                    help="apply the Stage-1 bulge safety gate before activity "
                         "ranking (hard_exclude/manual_review held out of "
                         "automatic selection; see safety_gate.py)")
    ap.add_argument("--bulge-hard-prob", type=float, default=0.9,
                    help="provisional hard-exclude bulge_prob threshold")
    ap.add_argument("--bulge-med-prob", type=float, default=0.5,
                    help="provisional manual-review bulge_prob threshold")
    ap.add_argument("--bulge-fold-min", type=float, default=0.8,
                    help="minimum 5-fold minimum probability for high confidence")
    args = ap.parse_args()

    if args.candidates_tsv:
        candidates, members = load_candidate_tsv(args.candidates_tsv)
        paralogs = load_homolog_tsv(args.homologs_tsv) if args.homologs_tsv else {}
    else:
        families = [f.strip() for f in args.families.split(",") if f.strip()]
        candidates = load_candidates(families)
        members = load_phenotype_members()
        paralogs = load_paralog_map()
    out_dir = Path(args.out_dir) if args.out_dir else OUT_DIR
    run_design(candidates, members, paralogs, out_dir,
               cov_mode=args.cov_mode, ot_key=args.ot_key,
               bulge_gate=args.bulge_gate,
               bulge_hard_prob=args.bulge_hard_prob,
               bulge_med_prob=args.bulge_med_prob,
               bulge_fold_min=args.bulge_fold_min)


if __name__ == "__main__":
    main()
