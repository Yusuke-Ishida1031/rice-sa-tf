# -*- coding: utf-8 -*-
"""Next-generation multi-strategy CRISPR-Cas9 rice knockout vector optimizer.

Designs and compares 5 competing optimization strategies in parallel across ALL
18 high-association SA-TF knockout vectors (20 genes, 40 cassettes):
- Suite 1 (`coknock_4cassette`): COK01 (12g02440/11g02520), COK02 (09g25060/09g25070)
- Suite 2 (`high_assoc_2cassette`): SG01-SG05 (5 Top-3 family >=3-target TFs)
- Suite 3 (`other_family_high_assoc`): SG06-SG16 (11 other-family >=3-target TFs)

Strategies evaluated side-by-side:
- S0_Baseline_Main     : original `main` greedy selection (reference benchmark)
- S1_Balanced_MultiObj : linear multi-objective across Activity/KO/Safety/Build
- S2_Safety_Bulge_First: strict off-target + 1-bp bulge + SA-pathway safety first
- S3_KO_Escape_Proof   : null-allele + frameshift + NMD + anti-escape + dual excision first
- S4_Pareto_TOPSIS     : 4D Pareto frontier + weighted TOPSIS + minimax-regret guard
                         with 100-scenario weight-perturbation robustness verification

Hard constraints (never violated):
- Exact full-PAM genome-wide max CFD <= 0.6 (including expected co-cut sites)
- Clean CRISPR-GE marks (`bad_mark == ""`)
- Zero internal BsaI sites (`GGTCTC` / `GAGACC`) across promoter+target+scaffold
- Cut spacing >= 50 bp within every gene; distinct protospacers per vector
- 100% coverage of all functional Pfam/InterPro domain-bearing isoforms
"""
from __future__ import annotations

import argparse
import csv
import gzip
import json
import math
import random
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from itertools import combinations, product
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Set, Tuple

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "modules" / "crispr"))

import knockout_bio as kb  # noqa: E402
import offtarget_pro as otp  # noqa: E402
from constants import (  # noqa: E402
    DIAG_SITES,
    PROMOTER_START_BASE,
    SGRNA_SCAFFOLD_76,
    SGRNA_TERMINATOR,
)
from design_targets import GeneIndex, _mm_positions, _seed_mm, host_region  # noqa: E402
from on_target import mit_guide_score, mit_hit_score  # noqa: E402
from primer_design import method2_primers, tm_gc  # noqa: E402
from reference import (  # noqa: E402
    OUT_DIR,
    load_genome,
    load_locus_transcripts,
    load_pfam,
    load_transcripts,
)

PRO_EXACT_CACHE = ROOT / "work" / "pro_exact_cache.json.gz"
PRO_BULGE_CACHE = ROOT / "work" / "pro_bulge_cache.json.gz"
PRO_FOLD_CACHE = ROOT / "work" / "pro_fold_cache.json.gz"
LEGACY_COK_CACHE = Path(r"<repo-root>/Rice-SA-TF\work\coknock_exact_cache.json.gz")

_FOLD_MEM_CACHE: Dict[str, dict] = {}


def _load_fold_cache() -> None:
    if not _FOLD_MEM_CACHE and PRO_FOLD_CACHE.exists():
        _FOLD_MEM_CACHE.update(json.loads(gzip.open(PRO_FOLD_CACHE, "rt", encoding="utf-8").read()))


def _save_fold_cache() -> None:
    PRO_FOLD_CACHE.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(PRO_FOLD_CACHE, "wt", encoding="utf-8") as fh:
        fh.write(json.dumps(_FOLD_MEM_CACHE))


def _cached_fold(ps: str, prom: Optional[str]) -> dict:
    k = f"{ps}|{prom or ''}"
    v = _FOLD_MEM_CACHE.get(k)
    if v is None:
        v = kb.sgrna_folding_profile(ps, prom)
        _FOLD_MEM_CACHE[k] = v
    return v

COK_VECTORS = [
    {
        "vector_id": "COK01", "suite": "coknock_4cassette",
        "genes": ["LOC_Os12g02440", "LOC_Os11g02520"],
        "promoters": ["OsU6a", "OsU6c", "OsU3", "OsU6b"],
        "note": "near-identical redundant WRKY pair (OsWRKY95/OsWRKY89-104); 4-cassette co-knockout",
    },
    {
        "vector_id": "COK02", "suite": "coknock_4cassette",
        "genes": ["LOC_Os09g25060", "LOC_Os09g25070"],
        "promoters": ["OsU6a", "OsU6c", "OsU3", "OsU6b"],
        "note": "tandem Chr9 WRKY76/WRKY62 pair (16 kb apart, 0 intervening genes); 4-cassette co-knockout",
    },
]

HA_GENES = [
    "LOC_Os05g25770",
    "LOC_Os01g07120",
    "LOC_Os01g60640",
    "LOC_Os11g29870",
    "LOC_Os11g45850",
]

OTHER_GENES = [
    "LOC_Os01g39330",
    "LOC_Os02g45054",
    "LOC_Os03g12370",
    "LOC_Os05g10620",
    "LOC_Os05g50310",
    "LOC_Os06g39906",
    "LOC_Os07g48450",
    "LOC_Os08g34010",
    "LOC_Os08g42400",
    "LOC_Os09g24820",
    "LOC_Os12g10630",
]


def all_vector_specs() -> List[dict]:
    specs = list(COK_VECTORS)
    for i, g in enumerate(HA_GENES, 1):
        specs.append({
            "vector_id": f"SG{i:02d}", "suite": "high_assoc_2cassette",
            "genes": [g], "promoters": ["OsU6a", "OsU6c"],
            "note": "single-gene 2-cassette vector (Top-3 family >=3-target TF)",
        })
    for i, g in enumerate(OTHER_GENES, 6):
        specs.append({
            "vector_id": f"SG{i:02d}", "suite": "other_family_high_assoc",
            "genes": [g], "promoters": ["OsU6a", "OsU6c"],
            "note": "single-gene 2-cassette vector (other-family >=3-target TF)",
        })
    return specs


# =============================================================================
# Parallel Exact Mismatch & Bulge Cache Builders
# =============================================================================

def _exact_scan_worker(chunk: List[Tuple[str, str]]) -> Dict[str, list]:
    from off_target import OffTargetIndex
    tx = load_transcripts()
    by_locus = load_locus_transcripts(tx)
    gix = GeneIndex(tx)
    genome = load_genome(sorted({t.chrom for t in tx.values()}))
    idx = OffTargetIndex(genome)
    out = {}
    for locus, ps in chunk:
        hits = idx.scan_exact(ps, 4)
        rows = []
        for h in hits:
            host = gix.host(h["chrom"], h["guide_start"])
            region = host_region(by_locus, host, h["guide_start"]) if host else "intergenic"
            cut = h["guide_start"] + 16 if h["strand"] == "+" else h["guide_end"] - 16
            rows.append({
                "chrom": h["chrom"], "start": h["guide_start"],
                "end": h["guide_end"], "strand": h["strand"],
                "mm": h["mismatches"], "cfd": h["cfd"], "pam": h["pam"],
                "off": h["off_protospacer"], "host": host,
                "region": region, "cut": cut,
            })
        out[f"{locus}|{ps}"] = rows
    return out


def load_or_build_exact_cache(jobs: Sequence[Tuple[str, str]],
                              n_workers: int = 12,
                              cache_path: Path = PRO_EXACT_CACHE) -> Dict[str, list]:
    cache: Dict[str, list] = {}
    if cache_path.exists():
        cache = json.loads(gzip.open(cache_path, "rt", encoding="utf-8").read())
    elif LEGACY_COK_CACHE.exists():
        # Seed with existing COK01/COK02 exact cache to save ~3 min; exact format identical
        cache = json.loads(gzip.open(LEGACY_COK_CACHE, "rt", encoding="utf-8").read())
        print(f"[vector_opt_pro] seeded exact cache with {len(cache)} legacy COK entries")

    todo = sorted({(loc, ps) for loc, ps in jobs if f"{loc}|{ps}" not in cache})
    if todo:
        print(f"[vector_opt_pro] running exact full-PAM genome scan for {len(todo)} guides "
              f"across {min(n_workers, len(todo))} workers ...", flush=True)
        t0 = time.time()
        n = min(n_workers, len(todo))
        chunks = [todo[i::n] for i in range(n)]
        with ProcessPoolExecutor(max_workers=n) as ex:
            for part in ex.map(_exact_scan_worker, chunks):
                cache.update(part)
        cache_path.parent.mkdir(parents=True, exist_ok=True)
        with gzip.open(cache_path, "wt", encoding="utf-8") as fh:
            fh.write(json.dumps(cache))
        print(f"[vector_opt_pro] exact scan done in {time.time()-t0:.1f}s -> {cache_path} ({len(cache)} total)",
              flush=True)
    return cache


def load_or_build_bulge_cache(jobs: Sequence[Tuple[str, str, str, int]],
                              genome: Dict[str, str],
                              bio_ctx: otp.RiceBioContext,
                              cache_path: Path = PRO_BULGE_CACHE) -> Dict[str, list]:
    """Build or load genome-wide 1-bp DNA/RNA bulge off-target cache (NGG+NAG, <=1 mm)."""
    cache: Dict[str, list] = {}
    if cache_path.exists():
        cache = json.loads(gzip.open(cache_path, "rt", encoding="utf-8").read())
    todo = sorted({(loc, ps, ch, gs) for loc, ps, ch, gs in jobs if f"{loc}|{ps}" not in cache})
    if todo:
        print(f"[vector_opt_pro] building 12-chr BulgeOffTargetIndex & scanning {len(todo)} guides ...",
              flush=True)
        t0 = time.time()
        bidx = otp.BulgeOffTargetIndex(genome, include_nag=True)
        print(f"[vector_opt_pro] bulge index ready ({len(bidx.index):,} NGG+NAG sites) in {time.time()-t0:.1f}s",
              flush=True)
        t1 = time.time()
        for loc, ps, ch, gs in todo:
            hits = bidx.scan_bulges(ps, max_mm=1, exclude=(ch, gs))
            rows = []
            for h in hits:
                host = bio_ctx.gene_ix.host(h["chrom"], h["start"])
                reg = host_region(bio_ctx.by_locus, host, h["start"]) if host else "intergenic"
                rows.append({**h, "host": host, "region": reg})
            cache[f"{loc}|{ps}"] = rows
        cache_path.parent.mkdir(parents=True, exist_ok=True)
        with gzip.open(cache_path, "wt", encoding="utf-8") as fh:
            fh.write(json.dumps(cache))
        print(f"[vector_opt_pro] bulge scan of {len(todo)} guides done in {time.time()-t1:.1f}s -> {cache_path}",
              flush=True)
    return cache


# =============================================================================
# Candidate Pool Preparation & Full Biophysics Annotation
# =============================================================================

def _load_summary_and_candidates():
    """Load candidate_summary + guides_all_scored + baseline guides_selected for all 20 genes."""
    base_sum = {r["candidate"]: r for r in csv.DictReader(
        open(OUT_DIR / "candidate_summary.tsv", encoding="utf-8"), delimiter="\t")}
    other_sum = {r["candidate"]: r for r in csv.DictReader(
        open(OUT_DIR / "other_family_high_assoc" / "phaseA" / "candidate_summary.tsv",
             encoding="utf-8"), delimiter="\t")}
    all_sum = {**base_sum, **other_sum}

    base_sel = list(csv.DictReader(
        open(OUT_DIR / "guides_selected.tsv", encoding="utf-8"), delimiter="\t"))
    other_sel = list(csv.DictReader(
        open(OUT_DIR / "other_family_high_assoc" / "phaseA" / "guides_selected.tsv",
             encoding="utf-8"), delimiter="\t"))
    baseline_by_gene: Dict[str, List[dict]] = {}
    for r in base_sel + other_sel:
        baseline_by_gene.setdefault(r["candidate"], []).append(r)
    for v in baseline_by_gene.values():
        v.sort(key=lambda x: int(x["guide_no"]))

    all_genes = set(all_sum) & {g for v in all_vector_specs() for g in v["genes"]}
    cands_by_gene: Dict[str, List[dict]] = {g: [] for g in all_genes}
    for path in (
        OUT_DIR / "guides_all_scored.tsv.gz",
        OUT_DIR / "other_family_high_assoc" / "phaseA" / "guides_all_scored.tsv.gz",
    ):
        with gzip.open(path, "rt", encoding="utf-8") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                if r["locus"] in all_genes:
                    cands_by_gene[r["locus"]].append(r)
    return all_sum, baseline_by_gene, cands_by_gene


def _load_interpro_zinc_fingers(gene_isoforms: Set[str]) -> Dict[str, List[Tuple[str, int, int]]]:
    """Extract C2H2 / DNA-binding InterPro domains (for genes like LOC_Os02g45054
    whose secondary C2H2 zinc fingers appear in SMART/Superfamily in all.interpro)."""
    out: Dict[str, List[Tuple[str, int, int]]] = {}
    ipr = ROOT / "database" / "annotation" / "all.interpro"
    if not ipr.exists():
        return out
    with open(ipr, encoding="utf-8") as fh:
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 8 or parts[0] not in gene_isoforms:
                continue
            src, acc = parts[1], parts[2]
            if src in ("HMMPfam", "PatternScan", "ProfileScan", "HMMSmart", "superfamily"):
                desc = " ".join(parts[3:9]).lower()
                if any(k in desc for k in ("zinc finger", "c2h2", "wrky", "ap2", "bzip", "hlh", "hsf", "homeo", "nac", "nam", "zf-hd")):
                    try:
                        out.setdefault(parts[0], []).append((acc, int(parts[4]), int(parts[5])))
                    except ValueError:
                        pass
    return out


def prepare_enriched_candidates(
    specs: Sequence[dict],
    n_workers: int = 12,
    top_k_exact: int = 34,
):
    """Score all passing candidates with knockout_bio, bulge scanner & exact scan."""
    tx_all = load_transcripts()
    by_locus = load_locus_transcripts(tx_all)
    pfam = load_pfam()
    genome = load_genome([f"Chr{i}" for i in range(1, 13)])
    bio_ctx = otp.RiceBioContext(tx_all, by_locus)
    all_sum, baseline_by_gene, raw_by_gene = _load_summary_and_candidates()

    # Build gene domain maps (including all Pfam + InterPro C2H2 zinc fingers)
    target_isos = {all_sum[g]["isoform"] for g in raw_by_gene}
    ipr_extra = _load_interpro_zinc_fingers(target_isos)
    gene_doms: Dict[str, dict] = {}
    dom_iso_sets: Dict[str, List[str]] = {}
    for g in sorted(raw_by_gene):
        sr = all_sum[g]
        iso = sr["isoform"]
        t = tx_all[iso]
        pf = list(pfam.get(iso, []))
        # For LOC_Os02g45054 (OsIDD4), add its SMART/Superfamily C2H2 zinc fingers
        if g == "LOC_Os02g45054":
            for acc, s, e in ipr_extra.get(iso, []):
                if not any(abs(s - ps) <= 5 and abs(e - pe) <= 5 for _, ps, pe in pf):
                    pf.append((acc, s, e))
        dspan = None
        if sr.get("domain_span") and "-" in sr["domain_span"]:
            a, b = map(int, sr["domain_span"].split("-"))
            dspan = (a, b)
        gene_doms[g] = kb.analyze_gene_domains(t, genome, pf, dspan)
        # Functional domain-bearing isoforms for this gene
        disos = [ti.isoform for ti in by_locus[g] if pfam.get(ti.isoform)]
        if not disos:
            disos = [iso]
        dom_iso_sets[g] = disos

    # First pass: biophysics scoring of all clean, non-BsaI, screen-CFD<=0.6 candidates
    _load_fold_cache()
    fold_before = len(_FOLD_MEM_CACHE)
    print("[vector_opt_pro] computing full RNA MFE folding + KO biophysics for all clean candidates ...",
          flush=True)
    t0 = time.time()
    pre_by_gene: Dict[str, List[dict]] = {}
    bulge_jobs = []
    # Also ensure baseline guides & legacy aleph31 guides are always included in exact pool
    forced_ps: Dict[str, Set[str]] = {
        g: {r["protospacer"] for r in baseline_by_gene.get(g, [])} for g in raw_by_gene
    }
    legacy_cok_sel = Path(r"<repo-root>/Rice-SA-TF\results\09_crispr\coknock_4cassette\guides_selected.tsv")
    if legacy_cok_sel.exists():
        for r in csv.DictReader(open(legacy_cok_sel, encoding="utf-8"), delimiter="\t"):
            forced_ps.setdefault(r["candidate"], set()).add(r["protospacer"])

    for g in sorted(raw_by_gene):
        sr = all_sum[g]
        t = tx_all[sr["isoform"]]
        gd = gene_doms[g]
        disos = set(dom_iso_sets[g])
        enriched = []
        for r in raw_by_gene[g]:
            ps = r["protospacer"]
            is_forced = ps in forced_ps.get(g, set())
            scr_cfd = float(r["off_max_cfd_screen"])
            if not is_forced:
                if scr_cfd > 0.6 or r["bad_mark"] != "":
                    continue
                if r["rs2"] == "" or float(r["rs2"]) < 0.38:
                    continue
            rc = kb.cassette_restriction_check(ps)
            if rc["has_bsai"] and not is_forced:
                continue
            cut = int(r["cut_site"])
            # Check functional domain-bearing isoform coverage
            d_hit = sum(
                1 for ti in by_locus[g]
                if ti.isoform in disos and ti.region_of_genomic(cut) == "CDS"
            )
            dom_iso_cov = d_hit / max(1, len(disos))
            if dom_iso_cov < 1.0 and not is_forced:
                continue

            mot = kb.graf_and_rice_motifs(ps)
            fp_base = _cached_fold(ps, None)
            ko = kb.knockout_consequence_profile(t, by_locus, genome, gd, cut, ps, r["strand"])
            rs2_val = float(r["rs2"]) if r["rs2"] != "" else 0.35
            act_base = (
                0.52 * rs2_val
                + 0.22 * fp_base["folding_score"]
                + 0.16 * mot["motif_score"]
                + 0.10 * mot["rice_seq_score"]
            )
            item = {
                **r,
                "key": f"{g}|{ps}",
                "rs2_val": rs2_val,
                "dom_iso_cov": round(dom_iso_cov, 4),
                "restr": rc,
                "motifs": mot,
                "fold_base": fp_base,
                "ko": ko,
                "act_score": round(act_base, 4),
                "forced": is_forced,
                # Use true 5'->3' CDS-space domain check (immune to minus-strand
                # dom_span[0]-30 post-domain artifact in baseline guides_all_scored)
                "is_in_any_dom": bool(ko["direct_in_any_dom"]),
            }
            enriched.append(item)
            bulge_jobs.append((g, ps, r["chrom"], int(r["guide_start"])))
        pre_by_gene[g] = enriched
    if len(_FOLD_MEM_CACHE) > fold_before:
        _save_fold_cache()
    print(f"[vector_opt_pro] biophysics done for {len(bulge_jobs)} candidates in {time.time()-t0:.1f}s",
          flush=True)

    # Second pass: genome-wide 1-bp bulge scan for ALL passing candidates (~25-35 s total)
    bulge_cache = load_or_build_bulge_cache(bulge_jobs, genome, bio_ctx)

    # Select top diverse candidates per gene for exact full-PAM scan
    exact_jobs = []
    shortlist_by_gene: Dict[str, List[dict]] = {}
    for g, items in pre_by_gene.items():
        fam = all_sum[g]["family"]
        for it in items:
            bhits = bulge_cache.get(it["key"], [])
            bsites = {}
            b_bio_est = 0.0
            for h in bhits:
                bw, breg, bhost = bio_ctx.site_weight(
                    h["chrom"], h["start"], h["host"], h["region"], fam
                )
                bk = (h["chrom"], h["start"], h["strand"])
                bsites[bk] = {
                    **h, "bio_weight": bw, "bio_region": breg, "bio_host": bhost,
                }
                b_bio_est += h["score"] * bw
            it["bulge_hits"] = bhits
            it["bulge_risk_sites"] = bsites
            it["bulge_bio_est"] = round(b_bio_est, 4)

        # Rank candidates by a composite pre-screen proxy to pick top_k_exact
        # while ALWAYS keeping forced guides, all in-domain guides (up to top_k),
        # and top full-coverage guides (essential for 07g48450/03g12370/02g45054/11g45850)
        def _pre_key(it):
            scr_cfd = float(it["off_max_cfd_screen"])
            scr_sum = float(it["off_sum_cfd_screen"])
            b_pen = min(0.5, it["bulge_bio_est"] * 0.15)
            return -(
                0.35 * it["act_score"]
                + 0.35 * it["ko"]["ko_efficacy"]
                + 0.18 * (1.0 - scr_cfd / 0.65)
                + 0.12 * math.exp(-scr_sum / 6.0)
                - b_pen
                - (0.05 if it["restr"]["has_mlui"] or it["restr"]["has_spei"] else 0.0)
            )

        ranked = sorted(items, key=_pre_key)
        keep_keys = set()
        picked = []

        def _add(c):
            if c["key"] not in keep_keys:
                keep_keys.add(c["key"])
                picked.append(c)

        for c in items:
            if c["forced"]:
                _add(c)
        # Keep top domain candidates
        for c in ranked:
            if c["is_in_any_dom"] and len(picked) < top_k_exact:
                _add(c)
        # Ensure cov==1.0 representation (critical for 03g12370, 07g48450, 02g45054)
        cov1_added = 0
        for c in ranked:
            if float(c["coverage"]) == 1.0 and cov1_added < 12:
                _add(c)
                cov1_added += 1
        # Fill remainder up to top_k_exact + 6
        for c in ranked:
            if len(picked) >= top_k_exact + 6:
                break
            _add(c)

        shortlist_by_gene[g] = picked
        for c in picked:
            exact_jobs.append((g, c["protospacer"]))

    # Third pass: exact full-PAM scan for all shortlisted candidates in parallel!
    exact_cache = load_or_build_exact_cache(exact_jobs, n_workers=n_workers)

    # Attach exact mismatch risk sites & summary stats to every shortlisted candidate
    partner_of = {}
    for sp in specs:
        if len(sp["genes"]) == 2:
            a, b = sp["genes"]
            partner_of[a], partner_of[b] = b, a

    for g, items in shortlist_by_gene.items():
        fam = all_sum[g]["family"]
        part = partner_of.get(g, "")
        for it in items:
            hits = exact_cache[it["key"]]
            gs = int(it["guide_start"])
            ch = it["chrom"]
            ps = it["protospacer"]
            rest = [
                h for h in hits
                if not (h["mm"] == 0 and h["chrom"] == ch and abs(h["start"] - gs) < 20)
            ]
            cocut = [h for h in rest if part and h["host"] == part]
            risk = [h for h in rest if not (part and h["host"] == part)]
            mm_sites = {}
            for h in risk:
                sk = (h["chrom"], h["start"], h["end"], h["strand"])
                smm = _seed_mm(ps, h["off"])
                bw, breg, bhost = bio_ctx.site_weight(
                    h["chrom"], h["start"], h["host"], h["region"], fam
                )
                mm_sites[sk] = {
                    "cfd": h["cfd"], "host": h["host"], "region": h["region"],
                    "seed_mm": smm, "bio_weight": bw, "bio_region": breg,
                    "bio_host": bhost,
                }
            mit = round(mit_guide_score([
                mit_hit_score(_mm_positions(ps, h["off"])) for h in rest
            ]), 4) if rest else 100.0
            it.update({
                "exact_rest": rest,
                "exact_cocut": cocut,
                "exact_risk": risk,
                "mm_risk_sites": mm_sites,
                "off_max_cfd": max((h["cfd"] for h in rest), default=0.0),
                "off_max_cfd_nocut": max((h["cfd"] for h in risk), default=0.0),
                "off_sum_cfd": round(sum(h["cfd"] for h in rest), 4),
                "off_sum_cfd_nocut": round(sum(h["cfd"] for h in risk), 4),
                "off_n_le4mm": len(rest),
                "off_n_gt02cfd": sum(1 for h in rest if h["cfd"] > 0.2),
                "off_n_seed0": sum(1 for h in rest if _seed_mm(ps, h["off"]) == 0),
                "off_host_cds": sum(1 for h in rest if h["host"] and h["region"] == "CDS"),
                "off_n_cocut": len(cocut),
                "off_cocut_in_cds": sum(1 for h in cocut if h["region"] == "CDS"),
                "mit_specificity": mit,
            })

    return shortlist_by_gene, gene_doms, all_sum, baseline_by_gene, bio_ctx, by_locus, genome


# =============================================================================
# Vector Combination Evaluator (2-Cassette & 4-Cassette Unified!)
# =============================================================================

def _best_promoter_order_pair(g1: dict, g2: dict, promoters: Sequence[str]) -> dict:
    """Optimize order of (g1, g2) onto 2 promoters (e.g. OsU6a/OsU6c or OsU3/OsU6b)
    accounting for Pol III +1 start base, transcribed sgRNA MFE folding,
    Method-2 overlap & primer NN thermodynamics, and diagnostic restriction sites."""
    best = None
    for order in ((g1, g2), (g2, g1)):
        ok = 0
        tms_web = []
        ov_scores = []
        prim_scores = []
        fold_scores = []
        diag_hits = 0
        has_bsai = False
        for g, prom in zip(order, promoters):
            ps = g["protospacer"]
            sb = PROMOTER_START_BASE[prom]
            s_ok = (ps[0] == sb)
            ok += int(s_ok)
            fwd, rev = method2_primers(prom, ps)
            tms_web.extend([tm_gc(fwd)[0], tm_gc(rev)[0]])
            tgt = ps[1:] if s_ok else ps
            ov_tm = kb.dna_nn_tm(tgt)
            # Ideal Method-2 overlap NN Tm: 56..68 C (2nd PCR anneals at 58 C)
            ov_s = 1.0 if 56.0 <= ov_tm <= 68.0 else max(0.2, 1.0 - min(abs(ov_tm - 56.0), abs(ov_tm - 68.0)) / 15.0)
            ov_scores.append(ov_s)
            hp_f, dg_f = kb.dna_antiparallel_hairpin(fwd)
            hp_r, dg_r = kb.dna_antiparallel_hairpin(rev)
            dr, ddg = kb.dna_3p_dimer(fwd, rev)
            ps_s = (
                max(0.0, 1.0 - max(0.0, -min(dg_f, dg_r) - 2.5) / 5.0)
                - (0.20 if (dr >= 4 and ddg <= -4.5) else 0.0)
            )
            prim_scores.append(max(0.0, ps_s))
            fp = _cached_fold(ps, prom)
            fold_scores.append(fp["folding_score"])
            rc = kb.cassette_restriction_check(ps, prom)
            if rc["has_bsai"]:
                has_bsai = True
            diag_hits += int(rc["has_mlui"]) + int(rc["has_spei"]) + int(rc["has_asci"])
        spread = max(tms_web) - min(tms_web)
        max_tm = max(tms_web)
        tm_s = max(0.0, 1.0 - spread / 15.0 - max(0.0, max_tm - 88.0) / 5.0)
        build_q = (
            0.35 * (ok / 2.0)
            + 0.25 * (sum(ov_scores) / 2.0)
            + 0.20 * (0.5 * (sum(prim_scores) / 2.0) + 0.5 * tm_s)
            + 0.20 * (1.0 if diag_hits == 0 else max(0.0, 1.0 - 0.5 * diag_hits))
        )
        rec = {
            "order": order, "has_bsai": has_bsai, "start_ok": ok,
            "tms_web": tms_web, "tm_spread": round(spread, 2),
            "max_tm": round(max_tm, 2), "diag_hits": diag_hits,
            "fold_mean": round(sum(fold_scores) / 2.0, 4),
            "fold_min": round(min(fold_scores), 4),
            "build_q": round(build_q, 4),
        }
        key = (int(has_bsai), -build_q, -ok, spread)
        if best is None or key < best[0]:
            best = (key, rec)
    return best[1]


def evaluate_vector_combo(
    spec: dict,
    gene_guide_pairs: Sequence[Tuple[dict, dict]],
    gene_doms: Dict[str, dict],
    bio_ctx: otp.RiceBioContext,
    by_locus: dict,
) -> Optional[dict]:
    """Evaluate a complete 2-cassette or 4-cassette vector candidate on all 4 axes."""
    genes = spec["genes"]
    promoters = spec["promoters"]
    n_cassettes = len(promoters)
    all_guides = [g for pair in gene_guide_pairs for g in pair]
    if len({g["protospacer"] for g in all_guides}) != n_cassettes:
        return None

    # Optimize per-gene cassette assignment onto its 2 designated promoters
    assigns = []
    ordered_guides = []
    for idx, (g1, g2) in enumerate(gene_guide_pairs):
        a = _best_promoter_order_pair(g1, g2, promoters[2 * idx:2 * idx + 2])
        if a["has_bsai"]:
            return None
        assigns.append(a)
        ordered_guides.extend(a["order"])

    # Axis 1: Activity (RS2 + promoter-specific 97-nt RNA MFE fold + Graf/RS3 + rice GC/seed)
    rs2_vals = [g["rs2_val"] for g in ordered_guides]
    rs2_mean = sum(rs2_vals) / n_cassettes
    rs2_min = min(rs2_vals)
    fold_mean = sum(a["fold_mean"] for a in assigns) / len(assigns)
    fold_min = min(a["fold_min"] for a in assigns)
    motif_mean = sum(g["motifs"]["motif_score"] for g in ordered_guides) / n_cassettes
    rice_seq_mean = sum(g["motifs"]["rice_seq_score"] for g in ordered_guides) / n_cassettes
    n_graf_bad = sum(1 for g in ordered_guides if g["motifs"]["graf_gcc"] or g["motifs"]["graf_tt"])
    activity = (
        0.38 * rs2_mean + 0.14 * rs2_min
        + 0.14 * fold_mean + 0.10 * fold_min
        + 0.14 * motif_mean + 0.10 * rice_seq_mean
    )
    if fold_min < 0.60:
        activity = max(0.0, activity - 0.25 * (0.60 - fold_min))

    # Axis 2: Knockout Efficacy (frameshift + Shi2015 null prob + NMD + anti-escape + dual synergy)
    ko_vals = [g["ko"]["ko_efficacy"] for g in ordered_guides]
    ko_mean = sum(ko_vals) / n_cassettes
    ko_min = min(ko_vals)
    pnull_min = min(g["ko"]["p_null_shi"] for g in ordered_guides)
    syns = []
    iso_unions = []
    n_mh_traps = 0
    for gene, (g1, g2) in zip(genes, gene_guide_pairs):
        syn = kb.dual_guide_synergy(g1, g2, gene_doms[gene])
        syns.append(syn)
        isos = by_locus[gene]
        c1, c2 = int(g1["cut_site"]), int(g2["cut_site"])
        u_hit = sum(
            1 for ti in isos
            if ti.region_of_genomic(c1) == "CDS" or ti.region_of_genomic(c2) == "CDS"
        )
        iso_unions.append(u_hit / max(1, len(isos)))
        if g1["ko"]["inframe_mh_trap"] and g2["ko"]["inframe_mh_trap"]:
            n_mh_traps += 1
    syn_mean = sum(s["synergy_score"] for s in syns) / len(syns)
    iso_union_mean = sum(iso_unions) / len(iso_unions)
    in_dom_frac = sum(1 for g in ordered_guides if g["is_in_any_dom"]) / n_cassettes
    ko_efficacy = (
        0.34 * ko_mean + 0.16 * ko_min
        + 0.30 * syn_mean + 0.12 * iso_union_mean + 0.08 * in_dom_frac
        - 0.08 * n_mh_traps
    )
    if pnull_min < 0.35:
        ko_efficacy = max(0.0, ko_efficacy - 0.35 * (0.35 - pnull_min))
    ko_efficacy = max(0.0, min(1.0, ko_efficacy))

    # Axis 3: Bio-Safety (vector-level union exact CFD + 1-bp DNA/RNA bulge + rice SA-pathway bio risk)
    fams = {g["family"] for g in ordered_guides}
    cocut_hosts = set(genes) if len(genes) == 2 else set()
    risk = otp.compute_vector_offtarget_risk(ordered_guides, fams, bio_ctx, cocut_hosts)
    mit_min = min(g["mit_specificity"] for g in ordered_guides)
    max_total_cfd = max(g["off_max_cfd"] for g in ordered_guides)

    sc_bio = 22.0 if n_cassettes == 4 else 11.0
    sc_bulge = 3.0 if n_cassettes == 4 else 1.5
    sc_sum = 11.0 if n_cassettes == 4 else 5.5
    bio_safety = (
        0.34 * math.exp(-risk["union_bio"] / sc_bio)
        + 0.24 * math.exp(-risk["bulge_union_bio"] / sc_bulge)
        + 0.18 * max(0.0, 1.0 - risk["union_max"] / 0.6)
        + 0.12 * math.exp(-risk["union_sum"] / sc_sum)
        + 0.12 * (mit_min / 100.0)
    )
    if risk["sa_gene_cfd"] > 0.05:
        bio_safety = max(0.0, bio_safety - 0.35 * risk["sa_gene_cfd"])
    if risk["bulge_n_cds"] > 0 and risk["bulge_max_score"] >= 0.45:
        bio_safety = max(0.0, bio_safety - 0.15 * risk["bulge_max_score"])

    # Axis 4: Build Quality (Zeng 2018 Method-2 overlapping PCR + Golden Gate)
    all_tms = [t for a in assigns for t in a["tms_web"]]
    tm_spread = round(max(all_tms) - min(all_tms), 2)
    max_tm = round(max(all_tms), 2)
    start_ok = sum(a["start_ok"] for a in assigns)
    diag_hits = sum(a["diag_hits"] for a in assigns)
    build_quality = sum(a["build_q"] for a in assigns) / len(assigns)
    # Cross-vector Tm spread harmony for 4-cassette vectors
    if n_cassettes == 4:
        build_quality = 0.85 * build_quality + 0.15 * max(0.0, 1.0 - tm_spread / 16.0)

    return {
        "vector_id": spec["vector_id"],
        "genes": genes,
        "ordered_guides": ordered_guides,
        "gene_guide_pairs": gene_guide_pairs,
        "syns": syns,
        "axes": (round(activity, 5), round(ko_efficacy, 5),
                 round(bio_safety, 5), round(build_quality, 5)),
        "activity": round(activity, 4),
        "ko_efficacy": round(ko_efficacy, 4),
        "bio_safety": round(bio_safety, 4),
        "build_quality": round(build_quality, 4),
        "rs2_mean": round(rs2_mean, 4),
        "rs2_min": round(rs2_min, 4),
        "fold_mean": round(fold_mean, 4),
        "fold_min": round(fold_min, 4),
        "pnull_min": round(pnull_min, 4),
        "motif_mean": round(motif_mean, 4),
        "n_graf_bad": n_graf_bad,
        "frameshift_mean": round(sum(g["ko"]["frameshift_prob"] for g in ordered_guides) / n_cassettes, 4),
        "nmd_mean": round(sum(g["ko"]["nmd_eff"] for g in ordered_guides) / n_cassettes, 4),
        "dom_loss_mean": round(sum(g["ko"]["dom_loss_frac"] for g in ordered_guides) / n_cassettes, 4),
        "alt_atg_max": round(max(g["ko"]["alt_atg_risk"] for g in ordered_guides), 3),
        "splice_min": min(g["ko"]["splice_dist"] for g in ordered_guides),
        "iso_union_cov": round(iso_union_mean, 4),
        "in_dom_count": sum(1 for g in ordered_guides if g["in_domain"] == "yes"),
        "in_any_dom_count": sum(1 for g in ordered_guides if g["is_in_any_dom"]),
        "span_genomic": ";".join(str(s["span_genomic_bp"]) for s in syns),
        "span_oof": ";".join("yes" if s["span_oof"] else "no" for s in syns),
        "joint_ko_min": round(min(s["joint_ko_prob"] for s in syns), 4),
        "max_total_cfd": round(max_total_cfd, 4),
        "mit_min": round(mit_min, 2),
        "start_ok": start_ok,
        "tm_spread": tm_spread,
        "max_tm": max_tm,
        "diag_hits": diag_hits,
        **risk,
    }


# =============================================================================
# 5 Competing Optimization Strategies (Pareto + TOPSIS + Robustness!)
# =============================================================================

def _pareto_front(records: List[dict]) -> List[dict]:
    """Exact 4D non-dominated Pareto frontier maximizing (Activity, KO, Safety, Build)."""
    # Sort descending by sum of axes for fast dominance pruning
    ordered = sorted(records, key=lambda r: -sum(r["axes"]))
    front: List[dict] = []
    for cand in ordered:
        ca = cand["axes"]
        dominated = False
        for f in front:
            fa = f["axes"]
            if (fa[0] >= ca[0] and fa[1] >= ca[1] and fa[2] >= ca[2] and fa[3] >= ca[3]
                    and fa != ca):
                dominated = True
                break
        if not dominated:
            # Remove any previously added points dominated by cand (rare due to sort)
            front = [
                f for f in front
                if not (ca[0] >= f["axes"][0] and ca[1] >= f["axes"][1]
                        and ca[2] >= f["axes"][2] and ca[3] >= f["axes"][3]
                        and ca != f["axes"])
            ]
            front.append(cand)
    return front


def _topsis_rank(front: List[dict], weights: Tuple[float, float, float, float]) -> List[Tuple[float, dict]]:
    """Weighted TOPSIS on the 4D Pareto frontier with anchored span floors.

    Anchored span floors prevent an axis with a narrow natural dynamic range
    (especially `Build_Quality`, which varies only ~0.16 on Pol III +1 base)
    from being min-max inflated and overriding major gains in Bio_Safety,
    KO_Efficacy, or Activity.
    """
    if len(front) == 1:
        return [(1.0, front[0])]
    mat = [list(r["axes"]) for r in front]
    mins = [min(row[j] for row in mat) for j in range(4)]
    maxs = [max(row[j] for row in mat) for j in range(4)]
    span_floors = (0.15, 0.15, 0.20, 0.45)
    spans = [max(maxs[j] - mins[j], span_floors[j]) for j in range(4)]

    scored = []
    for r, row in zip(front, mat):
        norm = [(row[j] - mins[j]) / spans[j] for j in range(4)]
        d_pos = math.sqrt(sum(weights[j] * ((1.0 - norm[j]) ** 2) for j in range(4)))
        d_neg = math.sqrt(sum(weights[j] * (norm[j] ** 2) for j in range(4)))
        closeness = d_neg / (d_pos + d_neg + 1e-12)
        min_core = min(row[0], row[1], row[2])
        guarded = closeness - 0.18 * max(0.0, 0.60 - min_core)
        scored.append((round(guarded, 6), r))
    scored.sort(key=lambda x: (-x[0], -sum(x[1]["axes"])))
    return scored


def _robustness_test(front: List[dict], winner: dict,
                     base_w: Tuple[float, float, float, float] = (0.28, 0.34, 0.34, 0.04),
                     n_scenarios: int = 100, seed: int = 20261217) -> dict:
    """Monte-Carlo ±30% weight perturbation robustness test on the Pareto front."""
    if len(front) <= 1:
        return {"pareto_size": len(front), "top1_rate": 1.0, "top3_rate": 1.0, "worst_rank": 1}
    rng = random.Random(seed)
    w_key = tuple(g["protospacer"] for g in winner["ordered_guides"])
    ranks = []
    for _ in range(n_scenarios):
        pw = [w * rng.uniform(0.70, 1.30) for w in base_w]
        s = sum(pw)
        nw = tuple(x / s for x in pw)
        ranked = _topsis_rank(front, nw)
        rk = next(
            (i + 1 for i, (_sc, r) in enumerate(ranked)
             if tuple(g["protospacer"] for g in r["ordered_guides"]) == w_key),
            len(front),
        )
        ranks.append(rk)
    return {
        "pareto_size": len(front),
        "top1_rate": round(sum(1 for x in ranks if x == 1) / len(ranks), 3),
        "top3_rate": round(sum(1 for x in ranks if x <= 3) / len(ranks), 3),
        "worst_rank": max(ranks),
    }


def optimize_one_vector(
    spec: dict,
    shortlist_by_gene: Dict[str, List[dict]],
    gene_doms: Dict[str, dict],
    baseline_by_gene: Dict[str, List[dict]],
    bio_ctx: otp.RiceBioContext,
    by_locus: dict,
) -> dict:
    """Enumerate all feasible guide combinations for one vector and run all 5 strategies."""
    genes = spec["genes"]
    gene_pair_pools: List[List[Tuple[dict, dict]]] = []

    for g in genes:
        # Strict hard exact gate: exact max CFD <= 0.6, clean bad_mark, no BsaI, rs2 >= 0.40
        items = [
            c for c in shortlist_by_gene[g]
            if c["off_max_cfd"] <= 0.6 + 1e-9
            and c["bad_mark"] == ""
            and not c["restr"]["has_bsai"]
            and c["rs2_val"] >= 0.40
            and c["dom_iso_cov"] >= 1.0
        ]
        # Prefer Graf-2019 toxic-motif-free guides (no 3'-GCC or 3'-TT) when >= 3 exist
        no_graf = [c for c in items if not (c["motifs"]["graf_gcc"] or c["motifs"]["graf_tt"])]
        if len(no_graf) >= 3:
            items = no_graf
        # Exclude broken-scaffold sgRNAs (Liang 2016: folding_score < 0.58 or
        # scaffold_preserved_frac < 0.65 — eliminates severely misfolded guides
        # like fold=0.37 without over-pruning healthy GC-rich rice guides!)
        good_fold = [
            c for c in items
            if c["fold_base"]["scaffold_preserved_frac"] >= 0.65
            and c["fold_base"]["folding_score"] >= 0.58
        ]
        if len(good_fold) >= 2 and any(abs(int(a["cut_site"]) - int(b["cut_site"])) >= 50 for a, b in combinations(good_fold, 2)):
            items = good_fold
        # Exclude post-domain / dead-KO cuts (p_null_shi < 0.35) when valid alternatives exist
        good_ko = [c for c in items if c["ko"]["p_null_shi"] >= 0.35]
        if len(good_ko) >= 2 and any(abs(int(a["cut_site"]) - int(b["cut_site"])) >= 50 for a, b in combinations(good_ko, 2)):
            items = good_ko
        # Fallback to rs2 >= 0.35 only if fewer than 2 guides pass
        if len(items) < 2:
            items = [
                c for c in shortlist_by_gene[g]
                if c["off_max_cfd"] <= 0.6 + 1e-9
                and c["bad_mark"] == ""
                and not c["restr"]["has_bsai"]
                and c["dom_iso_cov"] >= 1.0
            ]
        pairs = []
        for a, b in combinations(items, 2):
            if abs(int(a["cut_site"]) - int(b["cut_site"])) < 50:
                continue
            if a["protospacer"] == b["protospacer"]:
                continue
            pairs.append((a, b))
        if not pairs:
            raise RuntimeError(f"{spec['vector_id']} ({g}): no feasible guide pairs under exact hard gates")
        # Shi et al. (2015 Nat Biotechnol) domain-targeting floor: when feasible
        # in-domain pairs exist, require at least 1 directly-in-domain guide per gene
        # (protects against in-frame N-terminal tail indels & alt-ATG reinitiation).
        dom_ge1 = [p for p in pairs if (int(p[0]["is_in_any_dom"]) + int(p[1]["is_in_any_dom"])) >= 1]
        if dom_ge1:
            pairs = dom_ge1
        # For 4-cassette vectors with large pair pools (COK02), prefer true 2/2 in-domain per gene
        if len(genes) == 2 and len(pairs) > 120:
            strict_dom = [p for p in pairs if p[0]["is_in_any_dom"] and p[1]["is_in_any_dom"]]
            if len(strict_dom) >= 20:
                pairs = strict_dom
            if len(pairs) > 120:
                pairs.sort(key=lambda p: -(
                    p[0]["act_score"] + p[1]["act_score"]
                    + p[0]["ko"]["ko_efficacy"] + p[1]["ko"]["ko_efficacy"]
                    - 0.3 * (p[0]["off_max_cfd_nocut"] + p[1]["off_max_cfd_nocut"])
                    - 0.2 * (p[0]["bulge_bio_est"] + p[1]["bulge_bio_est"])
                ))
                pairs = pairs[:120]
        gene_pair_pools.append(pairs)

    # Evaluate all combinations
    all_combos: List[dict] = []
    if len(genes) == 1:
        for p in gene_pair_pools[0]:
            ev = evaluate_vector_combo(spec, [p], gene_doms, bio_ctx, by_locus)
            if ev is not None:
                all_combos.append(ev)
    else:
        for pa, pb in product(gene_pair_pools[0], gene_pair_pools[1]):
            ev = evaluate_vector_combo(spec, [pa, pb], gene_doms, bio_ctx, by_locus)
            if ev is not None:
                all_combos.append(ev)

    if not all_combos:
        raise RuntimeError(f"{spec['vector_id']}: zero feasible combinations")

    # S0: Evaluate baseline `main` selection under the exact same engine
    s0_rec = None
    try:
        base_pairs = []
        for g in genes:
            b_ps = [r["protospacer"] for r in baseline_by_gene[g]]
            cmap = {c["protospacer"]: c for c in shortlist_by_gene[g]}
            base_pairs.append((cmap[b_ps[0]], cmap[b_ps[1]]))
        s0_rec = evaluate_vector_combo(spec, base_pairs, gene_doms, bio_ctx, by_locus)
    except Exception:
        s0_rec = None

    # S1: Balanced Multi-Objective linear scalarization
    def _s1(r):
        a, k, s, b = r["axes"]
        return 0.28 * a + 0.34 * k + 0.34 * s + 0.04 * b
    s1_win = max(all_combos, key=_s1)

    # S2: Safety & Bulge First
    def _s2(r):
        a, k, s, b = r["axes"]
        b_bonus = 0.05 if r["bulge_n_cds"] == 0 else 0.0
        return 0.20 * a + 0.24 * k + 0.52 * s + 0.04 * b + b_bonus
    s2_win = max(all_combos, key=_s2)

    # S3: Knockout Escape-Proof First
    def _s3(r):
        a, k, s, b = r["axes"]
        return 0.24 * a + 0.50 * k + 0.22 * s + 0.04 * b
    s3_win = max(all_combos, key=_s3)

    # S4: Exact 4D Pareto Frontier + Anchored Weighted TOPSIS + Minimax Guard + 100-scenario Robustness
    front = _pareto_front(all_combos)
    base_w = (0.28, 0.34, 0.34, 0.04)
    topsis_ranked = _topsis_rank(front, base_w)
    s4_win = topsis_ranked[0][1]
    rob = _robustness_test(front, s4_win, base_w, n_scenarios=100)

    return {
        "vector_id": spec["vector_id"],
        "suite": spec["suite"],
        "genes": genes,
        "n_evaluated": len(all_combos),
        "pareto_size": len(front),
        "robustness": rob,
        "strategies": {
            "S0_Baseline_Main": s0_rec,
            "S1_Balanced_MultiObj": s1_win,
            "S2_Safety_Bulge_First": s2_win,
            "S3_KO_Escape_Proof": s3_win,
            "S4_Pareto_TOPSIS": s4_win,
        },
        "winner": s4_win,
    }


def run_benchmark_only(n_workers: int = 12):
    """Run full 5-strategy benchmark across all 18 vectors and print comparison."""
    specs = all_vector_specs()
    shortlist, gene_doms, all_sum, base_sel, bio_ctx, by_locus, genome = (
        prepare_enriched_candidates(specs, n_workers=n_workers)
    )
    results = []
    for sp in specs:
        res = optimize_one_vector(sp, shortlist, gene_doms, base_sel, bio_ctx, by_locus)
        results.append(res)
        s0 = res["strategies"]["S0_Baseline_Main"]
        s4 = res["winner"]
        s0_str = (
            f"S0[A={s0['activity']:.3f} K={s0['ko_efficacy']:.3f} S={s0['bio_safety']:.3f} "
            f"B={s0['build_quality']:.3f} cfd={s0['max_total_cfd']:.3f} uBio={s0['union_bio']:.1f} "
            f"blg={s0['bulge_n_cds']}cds/{s0['bulge_max_score']:.2f} graf={s0['n_graf_bad']}]"
            if s0 else "S0[N/A]"
        )
        s4_str = (
            f"S4[A={s4['activity']:.3f} K={s4['ko_efficacy']:.3f} S={s4['bio_safety']:.3f} "
            f"B={s4['build_quality']:.3f} cfd={s4['max_total_cfd']:.3f} uBio={s4['union_bio']:.1f} "
            f"blg={s4['bulge_n_cds']}cds/{s4['bulge_max_score']:.2f} graf={s4['n_graf_bad']} "
            f"fs={s4['frameshift_mean']:.2f} oof={s4['span_oof']} span={s4['span_genomic']}bp "
            f"dom={s4['in_any_dom_count']}/{len(s4['ordered_guides'])} rob={res['robustness']['top1_rate']:.2f}/{res['robustness']['top3_rate']:.2f}]"
        )
        print(f"{sp['vector_id']:5s} ({','.join(g.replace('LOC_Os','') for g in sp['genes']):17s}) n={res['n_evaluated']:5d} PF={res['pareto_size']:3d}")
        print(f"   {s0_str}")
        print(f"   {s4_str}")
    _save_fold_cache()
    return results, shortlist, gene_doms, all_sum, base_sel, bio_ctx, by_locus, genome


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=12)
    args = ap.parse_args()
    run_benchmark_only(n_workers=args.workers)
