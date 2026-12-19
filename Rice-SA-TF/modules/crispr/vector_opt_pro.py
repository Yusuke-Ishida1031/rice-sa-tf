# -*- coding: utf-8 -*-
"""Next-generation multi-strategy CRISPR-Cas9 rice knockout vector optimizer (V2).

Designs and compares 7 competing optimization strategies across ALL 45
SA-TF knockout vectors (47 genes, 94 sgRNA cassettes):
- Suite 1 (`coknock_4cassette`): COK01 (12g02440/11g02520), COK02 (09g25060/09g25070)
- Suite 2 (`high_assoc_2cassette`): SG01-SG05 (5 Top-3 family >=3-target TFs)
- Suite 3 (`other_family_high_assoc`): SG06-SG16 (11 other-family >=3-target TFs)
- Suite 4 (`top3_remaining_2cassette`): SG17-SG43 (27 remaining Top-3 family TFs)

V2 Upgrades:
1. Schema-versioned fold (`v2_turner2004_uuuu`) and bulge
   (`v2_csr_1bp2mm_2bp1mm_nga_rloop`) caches with automatic V1 invalidation and
   reusable 128M-site `BulgeOffTargetIndex`.
2. Protein-space merged domains (`all.pfam` + `all.interpro` across all isoforms),
   zero dependence on corrupted minus-strand `domain_span`, and multi-annotation
   RAP-DB 2026 / Ensembl 57 / PRJDB13649 isoform concordance (`RiceIsoformConcordance`).
3. Co-knockout partner consistency (`COK_PARTNERS` for BOTH `COK01` & `COK02`):
   gates 4-cassette co-knockout vectors on `off_max_cfd_nocut <= 0.6` while
   preserving strict `off_max_cfd <= 0.6` for single-gene 2-cassette vectors.
4. Cut-site-anchored `RiceBioContext` V2 and PAM-unified `(chrom, pam_pos, strand)`
   off-target risk across exact mismatches + 1-bp/2-bp/NGA bulges.
5. Promoter-specific Turner-2004 + 3'-UUUU RNA folding, SantaLucia/von Ahsen NN
   overlap Tm, full-length hetero/self-dimer QC, and 8-way 4-cassette joint
   gene-slot & promoter optimization.
6. Upgraded 4 biophysical axes (Activity, KO Efficacy, Bio-Safety, Build Quality)
   with 5-step hard-preference biological cascade.
7. 7 competing strategies (`S0_Baseline_Main`, `S1_Balanced_MultiObj`,
   `S2_Safety_Bulge_First`, `S3_KO_Escape_Proof`, `S4_Pareto_TOPSIS`,
   `S5_Minimax_Chebyshev`, `S6_Nash_Bargaining`) + 200-scenario ±30% weight
   perturbation robustness audit.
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
from typing import Callable, Dict, List, Optional, Sequence, Set, Tuple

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
    revcomp,
)

PRO_EXACT_CACHE = ROOT / "work" / "pro_exact_cache.json.gz"
PRO_BULGE_CACHE = ROOT / "work" / "pro_bulge_cache.json.gz"
PRO_FOLD_CACHE = ROOT / "work" / "pro_fold_cache.json.gz"
LEGACY_COK_CACHE = Path(r"<repo-root>/Rice-SA-TF\work\coknock_exact_cache.json.gz")

FOLD_CACHE_SCHEMA = "v2_turner2004_uuuu"
BULGE_CACHE_SCHEMA = "v2_csr_1bp2mm_2bp1mm_nga_rloop"

COK_PARTNERS: Dict[str, str] = {
    "LOC_Os12g02440": "LOC_Os11g02520",
    "LOC_Os11g02520": "LOC_Os12g02440",
    "LOC_Os09g25060": "LOC_Os09g25070",
    "LOC_Os09g25070": "LOC_Os09g25060",
}

STRATEGY_NAMES: Tuple[str, ...] = (
    "S0_Baseline_Main",
    "S1_Balanced_MultiObj",
    "S2_Safety_Bulge_First",
    "S3_KO_Escape_Proof",
    "S4_Pareto_TOPSIS",
    "S5_Minimax_Chebyshev",
    "S6_Nash_Bargaining",
)

BASE_WEIGHTS: Tuple[float, float, float, float] = (0.28, 0.34, 0.34, 0.04)
ANCHORED_SPAN_FLOORS: Tuple[float, float, float, float] = (0.15, 0.15, 0.20, 0.45)
NASH_DISAGREEMENT: Tuple[float, float, float, float] = (0.35, 0.35, 0.25, 0.30)

_FOLD_MEM_CACHE: Dict[str, dict] = {}


def _fold_cache_key(ps: str, prom: Optional[str]) -> str:
    """Canonical fold cache key: OsU6a/OsU6b/OsU6c share '+1 G'; OsU3 uses '+1 A'."""
    ps_u = ps.upper()
    if prom and prom in PROMOTER_START_BASE:
        return f"{ps_u}|{PROMOTER_START_BASE[prom]}"
    return f"{ps_u}|{prom or ''}"


def _load_fold_cache() -> None:
    if not _FOLD_MEM_CACHE and PRO_FOLD_CACHE.exists():
        try:
            raw = json.loads(gzip.open(PRO_FOLD_CACHE, "rt", encoding="utf-8").read())
        except Exception as exc:
            print(f"[vector_opt_pro] fold cache unreadable ({exc}); rebuilding V2 cache", flush=True)
            return
        if (
            isinstance(raw, dict)
            and raw.get("__schema__") == FOLD_CACHE_SCHEMA
            and isinstance(raw.get("data"), dict)
        ):
            _FOLD_MEM_CACHE.update(raw["data"])
        else:
            print(
                f"[vector_opt_pro] invalidating stale fold cache (schema != {FOLD_CACHE_SCHEMA})",
                flush=True,
            )


def _save_fold_cache() -> None:
    PRO_FOLD_CACHE.parent.mkdir(parents=True, exist_ok=True)
    payload = {"__schema__": FOLD_CACHE_SCHEMA, "data": _FOLD_MEM_CACHE}
    with gzip.open(PRO_FOLD_CACHE, "wt", encoding="utf-8") as fh:
        fh.write(json.dumps(payload))


def _cached_fold(ps: str, prom: Optional[str]) -> dict:
    k = _fold_cache_key(ps, prom)
    v = _FOLD_MEM_CACHE.get(k)
    if v is None:
        v = kb.sgrna_folding_profile(ps, prom)
        _FOLD_MEM_CACHE[k] = v
    return v


def _fold_batch_worker(chunk: List[Tuple[str, Optional[str]]]) -> Dict[str, dict]:
    out: Dict[str, dict] = {}
    for ps, prom in chunk:
        k = _fold_cache_key(ps, prom)
        if k not in out:
            out[k] = kb.sgrna_folding_profile(ps, prom)
    return out


def _warm_fold_cache(jobs: Sequence[Tuple[str, Optional[str]]], n_workers: int = 8) -> None:
    """Populate missing promoter-specific Turner-2004 + 3'-UUUU folds in parallel."""
    missing_map: Dict[str, Tuple[str, Optional[str]]] = {}
    for ps, prom in jobs:
        k = _fold_cache_key(ps, prom)
        if k not in _FOLD_MEM_CACHE and k not in missing_map:
            missing_map[k] = (ps.upper(), prom)
    todo = sorted(missing_map.values())
    if not todo:
        return
    if len(todo) < 64 or n_workers <= 1:
        for ps, prom in todo:
            _cached_fold(ps, prom)
        return
    n = min(n_workers, 8, len(todo))
    chunks = [todo[i::n] for i in range(n)]
    with ProcessPoolExecutor(max_workers=n) as ex:
        for part in ex.map(_fold_batch_worker, chunks):
            _FOLD_MEM_CACHE.update(part)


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

# Remaining 27 Top-3 family (WRKY / AP2/ERF / bZIP) genes from candidate_summary.tsv
# ordered by (-top20_target_count, locus): SG17-SG26 (n_targets=2), SG27-SG43 (n_targets=1)
REM_TOP3_GENES = [
    "LOC_Os01g54890",  # SG17 (n_targets=2)
    "LOC_Os02g16680",  # SG18 (n_targets=2)
    "LOC_Os03g08470",  # SG19 (n_targets=2)
    "LOC_Os03g20310",  # SG20 (n_targets=2)
    "LOC_Os06g50310",  # SG21 (n_targets=2)
    "LOC_Os07g42510",  # SG22 (n_targets=2)
    "LOC_Os08g07970",  # SG23 (n_targets=2)
    "LOC_Os12g32250",  # SG24 (n_targets=2)
    "LOC_Os12g37415",  # SG25 (n_targets=2)
    "LOC_Os12g40920",  # SG26 (n_targets=2)
    "LOC_Os01g40260",  # SG27 (n_targets=1)
    "LOC_Os01g53040",  # SG28 (n_targets=1)
    "LOC_Os02g03960",  # SG29 (n_targets=1)
    "LOC_Os02g10860",  # SG30 (n_targets=1)
    "LOC_Os03g08460",  # SG31 (n_targets=1)
    "LOC_Os03g08490",  # SG32 (n_targets=1)
    "LOC_Os03g21710",  # SG33 (n_targets=1)
    "LOC_Os06g07030",  # SG34 (n_targets=1)
    "LOC_Os06g09390",  # SG35 (n_targets=1)
    "LOC_Os07g40570",  # SG36 (n_targets=1)
    "LOC_Os07g44950",  # SG37 (n_targets=1, OsbZIP60)
    "LOC_Os07g48820",  # SG38 (n_targets=1)
    "LOC_Os08g43090",  # SG39 (n_targets=1)
    "LOC_Os09g28310",  # SG40 (n_targets=1)
    "LOC_Os11g02480",  # SG41 (n_targets=1)
    "LOC_Os11g06170",  # SG42 (n_targets=1)
    "LOC_Os12g13170",  # SG43 (n_targets=1)
]


def all_vector_specs(include_remaining_top3: bool = True) -> List[dict]:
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
    if include_remaining_top3:
        for i, g in enumerate(REM_TOP3_GENES, 17):
            specs.append({
                "vector_id": f"SG{i:02d}", "suite": "top3_remaining_2cassette",
                "genes": [g], "promoters": ["OsU6a", "OsU6c"],
                "note": "single-gene 2-cassette vector (Top-3 family remaining TF)",
            })
    return specs


# =============================================================================
# Parallel Exact Mismatch & Bulge V2 Cache Builders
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
        cache = json.loads(gzip.open(LEGACY_COK_CACHE, "rt", encoding="utf-8").read())
        print(f"[vector_opt_pro] seeded exact cache with {len(cache)} legacy COK entries", flush=True)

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


def get_or_build_bulge_index(
    genome: Dict[str, str],
    bidx: Optional[otp.BulgeOffTargetIndex] = None,
) -> otp.BulgeOffTargetIndex:
    """Reuse an already-built 12-chr BulgeOffTargetIndex V2, or build it once."""
    if bidx is not None:
        return bidx
    t0 = time.time()
    idx = otp.BulgeOffTargetIndex(genome, include_nag=True, include_nga=True)
    print(
        f"[vector_opt_pro] bulge CSR V2 index ready ({len(idx.index):,} NGG+NAG+NGA sites, "
        f"{idx.index_bytes / 1e6:.0f} MB) in {time.time() - t0:.1f}s",
        flush=True,
    )
    return idx


def load_or_build_bulge_cache(
    jobs: Sequence[Tuple[str, str, str, int]],
    genome: Dict[str, str],
    bio_ctx: otp.RiceBioContext,
    cache_path: Path = PRO_BULGE_CACHE,
) -> Tuple[Dict[str, list], Optional[otp.BulgeOffTargetIndex]]:
    """Build or load schema-versioned genome-wide bulge V2 cache
    (1-bp <=2mm NGG+NAG, 2-bp <=1mm NGG+NAG, 1-bp <=1mm NGA + R-loop thermo).

    Returns `(cache, bidx)` where `bidx` is the built `BulgeOffTargetIndex` if
    constructed during this call, else `None` (allowing downstream reuse in
    `_run_osbzip60_bulge_demo` without rebuilding the 128M-site CSR index twice).
    """
    cache: Dict[str, list] = {}
    if cache_path.exists():
        try:
            raw = json.loads(gzip.open(cache_path, "rt", encoding="utf-8").read())
        except Exception as exc:
            print(f"[vector_opt_pro] bulge cache unreadable ({exc}); rebuilding V2 cache", flush=True)
            raw = None
        if (
            isinstance(raw, dict)
            and raw.get("__schema__") == BULGE_CACHE_SCHEMA
            and isinstance(raw.get("data"), dict)
        ):
            cache = raw["data"]
        else:
            print(
                f"[vector_opt_pro] invalidating stale bulge cache (schema != {BULGE_CACHE_SCHEMA})",
                flush=True,
            )

    todo = sorted({(loc, ps, ch, gs) for loc, ps, ch, gs in jobs if f"{loc}|{ps}" not in cache})
    bidx: Optional[otp.BulgeOffTargetIndex] = None
    if todo:
        print(
            f"[vector_opt_pro] building 12-chr BulgeOffTargetIndex V2 (NGG+NAG+NGA) & "
            f"scanning {len(todo)} guides ...",
            flush=True,
        )
        bidx = get_or_build_bulge_index(genome, None)
        t1 = time.time()
        for i_job, (loc, ps, ch, gs) in enumerate(todo, 1):
            hits = bidx.scan_bulges(
                ps, max_mm=2, exclude=(ch, gs), include_2bp=True, include_nga=True
            )
            rows = []
            for h in hits:
                cut_s = int(h["cut_site"])
                host = bio_ctx.gene_ix.host(h["chrom"], cut_s)
                reg = host_region(bio_ctx.by_locus, host, cut_s) if host else "intergenic"
                rows.append({**h, "host": host, "region": reg})
            cache[f"{loc}|{ps}"] = rows
            if i_job % 300 == 0 or i_job == len(todo):
                print(
                    f"  [bulge_v2] {i_job}/{len(todo)} guides scanned ({time.time() - t1:.1f}s)",
                    flush=True,
                )
        cache_path.parent.mkdir(parents=True, exist_ok=True)
        payload = {"__schema__": BULGE_CACHE_SCHEMA, "data": cache}
        with gzip.open(cache_path, "wt", encoding="utf-8") as fh:
            fh.write(json.dumps(payload))
        print(
            f"[vector_opt_pro] bulge V2 scan of {len(todo)} guides done in "
            f"{time.time() - t1:.1f}s -> {cache_path} ({len(cache)} total)",
            flush=True,
        )
    return cache, bidx


# =============================================================================
# Candidate Pool Preparation & Full V2 Biophysics Annotation
# =============================================================================

def _load_summary_and_candidates(target_genes: Optional[Set[str]] = None):
    """Load candidate_summary + guides_all_scored + baseline guides_selected for target genes."""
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

    wanted = target_genes if target_genes is not None else {g for v in all_vector_specs() for g in v["genes"]}
    all_genes = set(all_sum) & wanted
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


def _extract_context_40(genome: Dict[str, str], chrom: str, gs: int, ge: int, strand: str) -> str:
    """Extract 40-bp guide-strand flanking window (10 bp up + 20 bp spacer + 10 bp down)."""
    cseq = genome[chrom]
    lo = max(0, gs - 11)
    hi = min(len(cseq), ge + 10)
    frag = cseq[lo:hi]
    return frag if strand == "+" else revcomp(frag)


def prepare_enriched_candidates(
    specs: Sequence[dict],
    n_workers: int = 12,
    top_k_exact: int = 34,
):
    """Score all passing candidates with V2 knockout_bio, RAP-DB/Ensembl concordance,
    V2 bulge CSR scanner & exact full-PAM scan."""
    tx_all = load_transcripts()
    by_locus = load_locus_transcripts(tx_all)
    pfam = load_pfam()
    genome = load_genome([f"Chr{i}" for i in range(1, 13)])
    bio_ctx = otp.RiceBioContext(tx_all, by_locus)
    target_genes = {g for sp in specs for g in sp["genes"]}
    all_sum, baseline_by_gene, raw_by_gene = _load_summary_and_candidates(target_genes=target_genes)

    # True protein-space merged domains across ALL isoforms of all target genes
    all_target_isoforms = {ti.isoform for g in raw_by_gene for ti in by_locus[g]}
    ipr_all = kb.load_all_interpro_domains(target_models=all_target_isoforms)
    iso_conc = kb.RiceIsoformConcordance(target_loci=sorted(raw_by_gene))

    gene_doms: Dict[str, dict] = {}
    dom_iso_sets: Dict[str, List[str]] = {}
    gene_ens_cds: Dict[str, Dict[str, List[Tuple[int, int]]]] = {}
    gene_ens_expr: Dict[str, Dict[str, float]] = {}
    for g in sorted(raw_by_gene):
        sr = all_sum[g]
        iso = sr["isoform"]
        t = tx_all[iso]
        pf = list(pfam.get(iso, []))
        # NEVER pass corrupted minus-strand domain_span from candidate_summary.tsv!
        gene_doms[g] = kb.analyze_gene_domains(
            t, genome, pf, primary_domain_span=None, interpro_hits=ipr_all.get(iso, [])
        )
        # Functional domain-bearing isoforms (Pfam OR InterPro -> rescues LOC_Os07g48450.2!)
        disos = [
            ti.isoform for ti in by_locus[g]
            if pfam.get(ti.isoform) or ipr_all.get(ti.isoform)
        ]
        if not disos:
            disos = [iso]
        dom_iso_sets[g] = disos

        # Precompute Ensembl 57 CDS & PRJDB13649 isoform expression map for union coverage
        g_chr_norm = kb._norm_chrom(t.chrom)
        ens_map: Dict[str, List[Tuple[int, int]]] = {}
        expr_map: Dict[str, float] = {}
        for rid in iso_conc.msu_to_rap.get(g, []):
            for tid, (ch, segs) in iso_conc.ens_cds.get(rid, {}).items():
                if ch == g_chr_norm:
                    ens_map[tid] = segs
                    expr_map[tid] = iso_conc.tx_mean_expr.get(tid, 0.0)
        gene_ens_cds[g] = ens_map
        gene_ens_expr[g] = expr_map

    # Ensure baseline & legacy COK guides are always retained for S0 benchmark parity
    forced_ps: Dict[str, Set[str]] = {
        g: {r["protospacer"] for r in baseline_by_gene.get(g, [])} for g in raw_by_gene
    }
    legacy_cok_sel = Path(r"<repo-root>/Rice-SA-TF\results\09_crispr\coknock_4cassette\guides_selected.tsv")
    if legacy_cok_sel.exists():
        for r in csv.DictReader(open(legacy_cok_sel, encoding="utf-8"), delimiter="\t"):
            forced_ps.setdefault(r["candidate"], set()).add(r["protospacer"])

    # Pre-filter candidate pool & warm promoter-specific Turner-2004 + 3'-UUUU fold cache
    _load_fold_cache()
    fold_before = len(_FOLD_MEM_CACHE)
    print(
        "[vector_opt_pro] computing V2 Turner-2004+UUUU promoter-aware RNA folding & KO biophysics ...",
        flush=True,
    )
    t0 = time.time()

    filtered_raw: Dict[str, List[Tuple[dict, dict, float, bool]]] = {}
    fold_jobs: List[Tuple[str, Optional[str]]] = []
    for g in sorted(raw_by_gene):
        disos = set(dom_iso_sets[g])
        is_cok_gene = g in COK_PARTNERS
        kept = []
        for r in raw_by_gene[g]:
            ps = r["protospacer"]
            is_forced = ps in forced_ps.get(g, set())
            scr_cfd = float(r["off_max_cfd_screen"])
            if not is_forced:
                # For COK01/COK02 genes, do NOT drop when scr_cfd > 0.6 (includes partner co-cuts!)
                if (not is_cok_gene) and scr_cfd > 0.6:
                    continue
                if r["bad_mark"] != "":
                    continue
                if r["rs2"] == "" or float(r["rs2"]) < 0.38:
                    continue
            rc = kb.cassette_restriction_check(ps)
            if rc["has_bsai"] and not is_forced:
                continue
            cut = int(r["cut_site"])
            d_hit = sum(
                1 for ti in by_locus[g]
                if ti.isoform in disos and ti.region_of_genomic(cut) == "CDS"
            )
            dom_iso_cov = d_hit / max(1, len(disos))
            if dom_iso_cov < 1.0 and not is_forced:
                continue
            kept.append((r, rc, dom_iso_cov, is_forced))
            fold_jobs.append((ps, "OsU6a"))
            if is_cok_gene:
                fold_jobs.append((ps, "OsU3"))
        filtered_raw[g] = kept

    _warm_fold_cache(fold_jobs, n_workers=n_workers)

    pre_by_gene: Dict[str, List[dict]] = {}
    bulge_jobs = []
    for g in sorted(raw_by_gene):
        sr = all_sum[g]
        t = tx_all[sr["isoform"]]
        gd = gene_doms[g]
        is_cok_gene = g in COK_PARTNERS
        ens_map = gene_ens_cds[g]
        expr_map = gene_ens_expr[g]
        enriched = []
        for r, rc, dom_iso_cov, is_forced in filtered_raw[g]:
            ps = r["protospacer"]
            gs = int(r["guide_start"])
            ge = int(r["guide_end"])
            cut = int(r["cut_site"])
            ctx_40 = _extract_context_40(genome, r["chrom"], gs, ge, r["strand"])
            mot = kb.graf_and_rice_motifs(ps, context_seq=ctx_40)

            fp_u6 = _cached_fold(ps, "OsU6a")
            if is_cok_gene:
                fp_u3 = _cached_fold(ps, "OsU3")
                fp_best = max(
                    (fp_u6, fp_u3),
                    key=lambda fp: (
                        fp["scaffold_preserved_frac"] >= 0.70 and fp["folding_score"] >= 0.62,
                        fp["folding_score"],
                        fp["scaffold_preserved_frac"],
                    ),
                )
            else:
                fp_u3 = None
                fp_best = fp_u6

            ko = kb.knockout_consequence_profile(t, by_locus, genome, gd, cut, ps, r["strand"])
            conc = iso_conc.evaluate_cut(g, r["chrom"], cut)
            ens_hit_tids = frozenset(
                tid for tid, segs in ens_map.items()
                if any(s <= cut <= e for s, e in segs)
            )

            rs2_val = float(r["rs2"]) if r["rs2"] != "" else 0.35
            act_base = (
                0.44 * rs2_val
                + 0.20 * fp_best["folding_score"]
                + 0.14 * (0.65 * mot["motif_score"] + 0.35 * mot["rs3_tracr_score"])
                + 0.12 * mot["rloop_score"]
                + 0.10 * (0.65 * mot["rice_seq_score"] + 0.35 * mot["nuc_access_score"])
            )
            item = {
                **r,
                "key": f"{g}|{ps}",
                "rs2_val": rs2_val,
                "dom_iso_cov": round(dom_iso_cov, 4),
                "restr": rc,
                "motifs": mot,
                "fold_u6": fp_u6,
                "fold_u3": fp_u3,
                "fold_best": fp_best,
                "fold_base": fp_best,  # promoter-aware alias (never promoter=None!)
                "ko": ko,
                "rapdb_id": str(conc["rapdb_id"]),
                "rapdb_cds_concordant": bool(conc["rapdb_cds_concordant"]),
                "ensembl_constitutive_cds": bool(conc["ensembl_constitutive_cds"]),
                "ensembl_n_isoforms": int(conc["ensembl_n_isoforms"]),
                "ensembl_n_cds_hit": int(conc["ensembl_n_cds_hit"]),
                "expr_weighted_iso_cov": float(conc["expr_weighted_iso_cov"]),
                "ens_hit_tids": ens_hit_tids,
                "ens_tx_expr": expr_map,
                "act_score": round(act_base, 4),
                "forced": is_forced,
                "is_in_any_dom": bool(ko["direct_in_any_dom"]),
            }
            enriched.append(item)
            bulge_jobs.append((g, ps, r["chrom"], gs))
        pre_by_gene[g] = enriched

    if len(_FOLD_MEM_CACHE) > fold_before:
        _save_fold_cache()
    print(
        f"[vector_opt_pro] V2 biophysics done for {len(bulge_jobs)} candidates in {time.time() - t0:.1f}s",
        flush=True,
    )

    # Second pass: genome-wide V2 bulge scan (1-bp <=2mm, 2-bp <=1mm, NGA 1-bp <=1mm)
    bulge_cache, bidx = load_or_build_bulge_cache(bulge_jobs, genome, bio_ctx)

    # Annotate bulge hits with Cut-Site RiceBioContext V2 & build exact-scan shortlist
    exact_jobs = []
    shortlist_by_gene: Dict[str, List[dict]] = {}
    for g, items in pre_by_gene.items():
        fam = all_sum[g]["family"]
        part = COK_PARTNERS.get(g, "")
        is_cok_gene = g in COK_PARTNERS
        for it in items:
            bhits = bulge_cache.get(it["key"], [])
            bsites: Dict[Tuple[str, int, str], dict] = {}
            b_bio_est = 0.0
            n_unintended_1bp1mm_cds = 0
            n_unintended_bulge_cds = 0
            for h in bhits:
                cut_s = int(h["cut_site"])
                bw, breg, bhost = bio_ctx.site_weight(
                    h["chrom"], h["start"], h["host"], h["region"], fam,
                    strand=h["strand"], cut_site=cut_s,
                )
                bk = (h["chrom"], int(h["pam_pos"]), h["strand"])
                binfo = {
                    **h,
                    "bio_weight": bw,
                    "bio_region": breg,
                    "bio_host": bhost,
                }
                prev_b = bsites.get(bk)
                if prev_b is None or float(binfo["bulge_score"]) > float(prev_b["bulge_score"]):
                    bsites[bk] = binfo

                # Exclude intended COK partner from pre-screen bulge penalty (NEVER SA synth!)
                is_partner_only = bool(
                    part
                    and h.get("host", "") == part
                    and bhost not in bio_ctx.sa_synth_genes
                    and bhost not in bio_ctx.sa_synth_rap_ids
                    and (not bhost or bhost == part)
                )
                if not is_partner_only:
                    sc_b = float(h.get("bulge_score", h.get("score", 0.0)))
                    b_bio_est += sc_b * bw
                    is_cds = (breg == "CDS") or bool(h.get("host") and h.get("region") == "CDS")
                    if is_cds:
                        n_unintended_bulge_cds += 1
                        if otp._bulge_tier(binfo) == "1bp_1mm":
                            n_unintended_1bp1mm_cds += 1

            it["bulge_hits"] = bhits
            it["bulge_risk_sites"] = bsites
            it["bulge_bio_est"] = round(b_bio_est, 4)
            it["n_unintended_1bp1mm_cds"] = n_unintended_1bp1mm_cds
            it["n_unintended_bulge_cds"] = n_unintended_bulge_cds

        def _pre_key(it):
            scr_cfd = float(it["off_max_cfd_screen"])
            scr_sum = float(it["off_sum_cfd_screen"])
            b_pen = min(0.60, it["bulge_bio_est"] * 0.08)
            cfd_term = (
                (0.06 * (1.0 - min(1.0, scr_cfd)) + 0.08 * math.exp(-scr_sum / 10.0))
                if is_cok_gene
                else (0.18 * (1.0 - scr_cfd / 0.65) + 0.12 * math.exp(-scr_sum / 6.0))
            )
            rap_bonus = 0.40 if it["rapdb_cds_concordant"] else -0.40
            b1_bonus = 0.35 if it["n_unintended_1bp1mm_cds"] == 0 else -0.35 * it["n_unintended_1bp1mm_cds"]
            graf_bonus = 0.15 if not (it["motifs"]["graf_gcc"] or it["motifs"]["graf_tt"]) else -0.15
            expr_bonus = 0.10 * it["expr_weighted_iso_cov"]
            return -(
                0.32 * it["act_score"]
                + 0.34 * it["ko"]["ko_efficacy"]
                + cfd_term
                + rap_bonus
                + b1_bonus
                + graf_bonus
                + expr_bonus
                - b_pen
                - (0.05 if it["restr"]["has_mlui"] or it["restr"]["has_spei"] else 0.0)
            )

        ranked = sorted(items, key=_pre_key)
        gene_top_k = max(top_k_exact, 65) if is_cok_gene else top_k_exact
        keep_keys: Set[str] = set()
        picked: List[dict] = []

        def _add(c: dict) -> None:
            if c["key"] not in keep_keys:
                keep_keys.add(c["key"])
                picked.append(c)

        # 1) Always retain forced baseline guides (S0 benchmark parity)
        for c in items:
            if c["forced"]:
                _add(c)
        # 2) Prioritize RAP-DB concordant, 0 1bp<=1mm CDS bulge, in-domain candidates
        for c in ranked:
            if (
                c["rapdb_cds_concordant"]
                and c["n_unintended_1bp1mm_cds"] == 0
                and c["is_in_any_dom"]
                and len(picked) < gene_top_k
            ):
                _add(c)
        # 3) Ensure full-coverage & high-expression isoform coverage representation
        cov_added = 0
        for c in ranked:
            if (
                c["rapdb_cds_concordant"]
                and c["n_unintended_1bp1mm_cds"] == 0
                and (float(c["coverage"]) == 1.0 or c["expr_weighted_iso_cov"] >= 0.95)
                and cov_added < 16
                and len(picked) < gene_top_k + 4
            ):
                _add(c)
                cov_added += 1
        # 4) Fill remainder up to gene_top_k + 6
        for c in ranked:
            if len(picked) >= gene_top_k + 6:
                break
            _add(c)

        shortlist_by_gene[g] = picked
        for c in picked:
            exact_jobs.append((g, c["protospacer"]))

    # Third pass: exact full-PAM scan for all shortlisted candidates in parallel
    exact_cache = load_or_build_exact_cache(exact_jobs, n_workers=n_workers)

    # Attach cut-site-anchored RiceBioContext V2 risk sites & summary stats
    for g, items in shortlist_by_gene.items():
        fam = all_sum[g]["family"]
        part = COK_PARTNERS.get(g, "")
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
            for h in rest:
                cut_h = int(h.get("cut", h["start"] + 16 if h["strand"] == "+" else h["end"] - 16))
                bw, breg, bhost = bio_ctx.site_weight(
                    h["chrom"], h["start"], h["host"], h["region"], fam,
                    strand=h["strand"], cut_site=cut_h,
                )
                # Exclude intended COK partner from mm_risk_sites (NEVER exclude SA synth!)
                if (
                    part
                    and h.get("host", "") == part
                    and bhost not in bio_ctx.sa_synth_genes
                    and bhost not in bio_ctx.sa_synth_rap_ids
                    and (not bhost or bhost == part)
                ):
                    continue
                sk = (h["chrom"], h["start"], h["end"], h["strand"])
                smm = _seed_mm(ps, h["off"])
                mm_sites[sk] = {
                    "cfd": h["cfd"], "host": h["host"], "region": h["region"],
                    "cut": cut_h, "seed_mm": smm,
                    "bio_weight": bw, "bio_region": breg, "bio_host": bhost,
                }
            mit = round(mit_guide_score([
                mit_hit_score(_mm_positions(ps, h["off"])) for h in rest
            ]), 4) if rest else 100.0
            mit_nocut = round(mit_guide_score([
                mit_hit_score(_mm_positions(ps, h["off"])) for h in risk
            ]), 4) if risk else 100.0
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
                "mit_specificity_nocut": mit_nocut,
            })

    return shortlist_by_gene, gene_doms, all_sum, baseline_by_gene, bio_ctx, by_locus, genome, bidx


# =============================================================================
# Vector Combination Evaluator (2-Cassette & 8-Way 4-Cassette Unified!)
# =============================================================================

def _best_promoter_order_pair(g1: dict, g2: dict, promoters: Sequence[str]) -> dict:
    """Optimize order of (g1, g2) onto 2 promoters (e.g. OsU6a/OsU6c or OsU3/OsU6b)
    accounting for Pol III +1 start base, promoter-specific Turner-2004+UUUU
    sgRNA MFE folding, SantaLucia/von Ahsen Method-2 overlap NN Tm, full-length
    hetero/self-dimers, antiparallel hairpins, and diagnostic restriction sites."""
    best = None
    for order in ((g1, g2), (g2, g1)):
        ok = 0
        tms_web = []
        ov_scores = []
        prim_scores = []
        fold_scores = []
        scaf_fracs = []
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
            ov_s = (
                1.0 if 56.0 <= ov_tm <= 68.0
                else max(0.2, 1.0 - min(abs(ov_tm - 56.0), abs(ov_tm - 68.0)) / 15.0)
            )
            ov_scores.append(ov_s)
            _hp_f, dg_f = kb.dna_antiparallel_hairpin(fwd)
            _hp_r, dg_r = kb.dna_antiparallel_hairpin(rev)
            dr_fr, ddg_fr = kb.dna_3p_dimer(fwd, rev)
            dr_ff, ddg_ff = kb.dna_3p_dimer(fwd, fwd)
            dr_rr, ddg_rr = kb.dna_3p_dimer(rev, rev)
            hp_s = max(0.0, 1.0 - max(0.0, -min(dg_f, dg_r) - 2.5) / 5.0)
            dim_pen = 0.0
            if dr_fr >= 4 and ddg_fr <= -4.5:
                dim_pen += 0.22
            elif ddg_fr <= -3.5:
                dim_pen += 0.08
            if (dr_ff >= 4 and ddg_ff <= -4.5) or (dr_rr >= 4 and ddg_rr <= -4.5):
                dim_pen += 0.18
            elif min(ddg_ff, ddg_rr) <= -3.5:
                dim_pen += 0.06
            prim_scores.append(max(0.0, hp_s - dim_pen))

            fp = _cached_fold(ps, prom)
            fold_scores.append(fp["folding_score"])
            scaf_fracs.append(fp["scaffold_preserved_frac"])
            rc = kb.cassette_restriction_check(ps, prom)
            if rc["has_bsai"]:
                has_bsai = True
            diag_hits += int(rc["has_mlui"]) + int(rc["has_spei"]) + int(rc["has_asci"])
        spread = max(tms_web) - min(tms_web)
        max_tm = max(tms_web)
        tm_s = max(0.0, 1.0 - spread / 15.0 - max(0.0, max_tm - 88.0) / 5.0)
        build_q = (
            0.34 * (ok / 2.0)
            + 0.26 * (sum(ov_scores) / 2.0)
            + 0.22 * (0.55 * (sum(prim_scores) / 2.0) + 0.45 * tm_s)
            + 0.18 * (1.0 if diag_hits == 0 else max(0.0, 1.0 - 0.5 * diag_hits))
        )
        fold_mean = sum(fold_scores) / 2.0
        fold_min = min(fold_scores)
        scaf_min = min(scaf_fracs)
        fold_healthy = int(scaf_min >= 0.70 and fold_min >= 0.62)
        joint_pf = 0.60 * build_q + 0.25 * fold_mean + 0.15 * fold_min
        rec = {
            "order": order,
            "has_bsai": has_bsai,
            "start_ok": ok,
            "tms_web": tms_web,
            "tm_spread": round(spread, 2),
            "max_tm": round(max_tm, 2),
            "diag_hits": diag_hits,
            "fold_mean": round(fold_mean, 4),
            "fold_min": round(fold_min, 4),
            "scaf_min": round(scaf_min, 4),
            "fold_healthy": bool(fold_healthy),
            "build_q": round(build_q, 4),
        }
        key = (int(has_bsai), -fold_healthy, -round(joint_pf, 5), -ok, -round(fold_min, 4), spread)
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
    """Evaluate a complete 2-cassette or 4-cassette vector candidate on all 4 V2 axes."""
    genes = list(spec["genes"])
    promoters = list(spec["promoters"])
    n_cassettes = len(promoters)
    all_guides = [g for pair in gene_guide_pairs for g in pair]
    if len({g["protospacer"] for g in all_guides}) != n_cassettes:
        return None

    # Optimize promoter & grouped gene-slot assignment:
    # - 2-cassette (1 gene): 2 promoter orderings
    # - 4-cassette (2 genes): ALL 8 valid grouped orderings
    #   (gene0 on OsU6a/OsU6c, gene1 on OsU3/OsU6b) AND
    #   (gene1 on OsU6a/OsU6c, gene0 on OsU3/OsU6b)
    if len(genes) == 1:
        slot_layouts = [(genes, list(gene_guide_pairs))]
    else:
        slot_layouts = [
            ([genes[0], genes[1]], [gene_guide_pairs[0], gene_guide_pairs[1]]),
            ([genes[1], genes[0]], [gene_guide_pairs[1], gene_guide_pairs[0]]),
        ]

    best_layout = None
    for lay_genes, lay_pairs in slot_layouts:
        assigns = []
        ordered_guides = []
        bad_bsai = False
        for idx, (g1, g2) in enumerate(lay_pairs):
            a = _best_promoter_order_pair(g1, g2, promoters[2 * idx:2 * idx + 2])
            if a["has_bsai"]:
                bad_bsai = True
                break
            assigns.append(a)
            ordered_guides.extend(a["order"])
        if bad_bsai:
            continue
        all_tms = [t for a in assigns for t in a["tms_web"]]
        tm_spread = round(max(all_tms) - min(all_tms), 2)
        max_tm = round(max(all_tms), 2)
        start_ok = sum(a["start_ok"] for a in assigns)
        diag_hits = sum(a["diag_hits"] for a in assigns)
        build_q = sum(a["build_q"] for a in assigns) / len(assigns)
        if n_cassettes == 4:
            build_q = 0.85 * build_q + 0.15 * max(0.0, 1.0 - tm_spread / 16.0)
        fold_mean = sum(a["fold_mean"] for a in assigns) / len(assigns)
        fold_min = min(a["fold_min"] for a in assigns)
        scaf_min = min(a["scaf_min"] for a in assigns)
        fold_ok = int(scaf_min >= 0.70 and fold_min >= 0.62)
        joint_lay = 0.55 * build_q + 0.28 * fold_mean + 0.17 * fold_min
        lay_key = (-fold_ok, -round(joint_lay, 5), -start_ok, -round(fold_min, 4), tm_spread)
        if best_layout is None or lay_key < best_layout[0]:
            best_layout = (
                lay_key,
                lay_genes,
                ordered_guides,
                assigns,
                tm_spread,
                max_tm,
                start_ok,
                diag_hits,
                build_q,
                fold_mean,
                fold_min,
                scaf_min,
            )

    if best_layout is None:
        return None

    (
        _lay_key,
        ordered_genes,
        ordered_guides,
        _assigns,
        tm_spread,
        max_tm,
        start_ok,
        diag_hits,
        build_quality,
        fold_mean,
        fold_min,
        scaf_min,
    ) = best_layout

    # Axis 1: Activity (RS2 + promoter-specific Turner-2004+UUUU fold +
    # Graf/RS3-tracr + Sugimoto/CRISPRoff net R-loop + rice GC/nucleosome)
    rs2_vals = [g["rs2_val"] for g in ordered_guides]
    rs2_mean = sum(rs2_vals) / n_cassettes
    rs2_min = min(rs2_vals)
    motif_mean = sum(g["motifs"]["motif_score"] for g in ordered_guides) / n_cassettes
    rs3_tracr_mean = sum(g["motifs"]["rs3_tracr_score"] for g in ordered_guides) / n_cassettes
    rloop_mean = sum(g["motifs"]["rloop_score"] for g in ordered_guides) / n_cassettes
    rice_seq_mean = sum(g["motifs"]["rice_seq_score"] for g in ordered_guides) / n_cassettes
    nuc_access_mean = sum(g["motifs"]["nuc_access_score"] for g in ordered_guides) / n_cassettes
    n_graf_bad = sum(1 for g in ordered_guides if g["motifs"]["graf_gcc"] or g["motifs"]["graf_tt"])

    activity = (
        0.32 * rs2_mean
        + 0.12 * rs2_min
        + 0.12 * fold_mean
        + 0.08 * fold_min
        + 0.14 * (0.65 * motif_mean + 0.35 * rs3_tracr_mean)
        + 0.12 * rloop_mean
        + 0.10 * (0.65 * rice_seq_mean + 0.35 * nuc_access_mean)
    )
    if fold_min < 0.62:
        activity -= 0.30 * (0.62 - fold_min)
    if scaf_min < 0.70:
        activity -= 0.25 * (0.70 - scaf_min)
    activity = max(0.0, min(1.0, activity))

    # Axis 2: Knockout Efficacy (V2 frameshift/MMEJ/d=1/+1 + true merged domains +
    # Plant NMD + inter-domain alt-ATG + multi-family core motifs + exact dual
    # synergy + MSU7 isoform union + PRJDB13649 expression-weighted union + RAP-DB)
    ko_vals = [g["ko"]["ko_efficacy"] for g in ordered_guides]
    ko_mean = sum(ko_vals) / n_cassettes
    ko_min = min(ko_vals)
    pnull_min = min(g["ko"]["p_null_shi"] for g in ordered_guides)
    syns = []
    iso_unions = []
    expr_iso_unions = []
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

        tx_expr = g1.get("ens_tx_expr") or g2.get("ens_tx_expr") or {}
        if tx_expr:
            u_tids = g1.get("ens_hit_tids", frozenset()) | g2.get("ens_hit_tids", frozenset())
            tot_w = sum(tx_expr.values())
            if tot_w > 0.0:
                u_expr = sum(tx_expr[tid] for tid in u_tids if tid in tx_expr) / tot_w
            else:
                u_expr = len(u_tids) / len(tx_expr)
        else:
            u_expr = max(
                float(g1.get("expr_weighted_iso_cov", 1.0)),
                float(g2.get("expr_weighted_iso_cov", 1.0)),
            )
        expr_iso_unions.append(u_expr)

        if g1["ko"]["inframe_mh_trap"] and g2["ko"]["inframe_mh_trap"]:
            n_mh_traps += 1

    syn_mean = sum(s["synergy_score"] for s in syns) / len(syns)
    iso_union_mean = sum(iso_unions) / len(iso_unions)
    expr_iso_union_mean = sum(expr_iso_unions) / len(expr_iso_unions)
    in_dom_frac = sum(1 for g in ordered_guides if g["is_in_any_dom"]) / n_cassettes
    n_rapdb_discordant = sum(1 for g in ordered_guides if not g.get("rapdb_cds_concordant", True))

    ko_efficacy = (
        0.30 * ko_mean
        + 0.15 * ko_min
        + 0.26 * syn_mean
        + 0.09 * iso_union_mean
        + 0.12 * expr_iso_union_mean
        + 0.08 * in_dom_frac
        - 0.08 * n_mh_traps
        - 0.18 * n_rapdb_discordant
    )
    if pnull_min < 0.35:
        ko_efficacy -= 0.35 * (0.35 - pnull_min)
    ko_efficacy = max(0.0, min(1.0, ko_efficacy))

    # Axis 3: Bio-Safety (PAM-unified mismatch+bulge bio risk, zero double-counting,
    # SA biosynthesis guard, granular bulge CDS tier penalties)
    fams = {g["family"] for g in ordered_guides}
    cocut_hosts = set(genes) if len(genes) == 2 else set()
    risk = otp.compute_vector_offtarget_risk(ordered_guides, fams, bio_ctx, cocut_hosts)
    mit_min = min(g["mit_specificity"] for g in ordered_guides)
    mit_eff_min = min(g.get("mit_specificity_nocut", g["mit_specificity"]) for g in ordered_guides)
    max_total_cfd = max(g["off_max_cfd"] for g in ordered_guides)
    max_nocut_cfd = max(g["off_max_cfd_nocut"] for g in ordered_guides)

    sc_unified = 40.0 if n_cassettes == 4 else 20.0
    sc_bulge = 10.0 if n_cassettes == 4 else 5.0
    sc_sum = 11.0 if n_cassettes == 4 else 5.5
    bio_safety = (
        0.34 * math.exp(-risk["unified_union_bio"] / sc_unified)
        + 0.24 * math.exp(-risk["bulge_union_bio"] / sc_bulge)
        + 0.18 * max(0.0, 1.0 - risk["union_max"] / 0.6)
        + 0.12 * math.exp(-risk["union_sum"] / sc_sum)
        + 0.12 * (mit_eff_min / 100.0)
    )
    if risk["sa_gene_cfd"] > 0.05:
        bio_safety -= 0.40 * risk["sa_gene_cfd"]
    if risk["bulge_1bp_1mm_cds"] > 0:
        bio_safety -= 0.25 * risk["bulge_1bp_1mm_cds"]
    if risk["bulge_cds_max"] >= 0.15:
        bio_safety -= 0.25 * (risk["bulge_cds_max"] - 0.10)
    if risk["bulge_2bp_cds"] > 0:
        bio_safety -= 0.06 * risk["bulge_2bp_cds"]
    bio_safety = max(0.0, min(1.0, bio_safety))

    build_quality = max(0.0, min(1.0, build_quality))

    return {
        "vector_id": spec["vector_id"],
        "genes": genes,
        "ordered_genes": ordered_genes,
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
        "scaf_min": round(scaf_min, 4),
        "rloop_mean": round(rloop_mean, 4),
        "rs3_tracr_mean": round(rs3_tracr_mean, 4),
        "nuc_access_mean": round(nuc_access_mean, 4),
        "pnull_min": round(pnull_min, 4),
        "motif_mean": round(motif_mean, 4),
        "n_graf_bad": n_graf_bad,
        "rapdb_concordant_count": n_cassettes - n_rapdb_discordant,
        "frameshift_mean": round(sum(g["ko"]["frameshift_prob"] for g in ordered_guides) / n_cassettes, 4),
        "nmd_mean": round(sum(g["ko"]["nmd_eff"] for g in ordered_guides) / n_cassettes, 4),
        "dom_loss_mean": round(sum(g["ko"]["dom_loss_frac"] for g in ordered_guides) / n_cassettes, 4),
        "alt_atg_max": round(max(g["ko"]["alt_atg_risk"] for g in ordered_guides), 3),
        "splice_min": min(g["ko"]["splice_dist"] for g in ordered_guides),
        "iso_union_cov": round(iso_union_mean, 4),
        "expr_iso_union_cov": round(expr_iso_union_mean, 4),
        "in_dom_count": sum(1 for g in ordered_guides if g["in_domain"] == "yes"),
        "in_any_dom_count": sum(1 for g in ordered_guides if g["is_in_any_dom"]),
        "span_genomic": ";".join(str(s["span_genomic_bp"]) for s in syns),
        "span_oof": ";".join("yes" if s["span_oof"] else "no" for s in syns),
        "joint_ko_min": round(min(s["joint_ko_prob"] for s in syns), 4),
        "max_total_cfd": round(max_total_cfd, 4),
        "max_nocut_cfd": round(max_nocut_cfd, 4),
        "mit_min": round(mit_min, 2),
        "mit_nocut_min": round(mit_eff_min, 2),
        "start_ok": start_ok,
        "tm_spread": tm_spread,
        "max_tm": max_tm,
        "diag_hits": diag_hits,
        **risk,
    }


# =============================================================================
# 7 Competing Multi-Objective Optimization Strategies + 200-Scenario Robustness
# =============================================================================

def _pareto_front(records: List[dict]) -> List[dict]:
    """Exact 4D non-dominated Pareto frontier maximizing (Activity, KO, Safety, Build)."""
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
            front = [
                f for f in front
                if not (ca[0] >= f["axes"][0] and ca[1] >= f["axes"][1]
                        and ca[2] >= f["axes"][2] and ca[3] >= f["axes"][3]
                        and ca != f["axes"])
            ]
            front.append(cand)
    return front


def _topsis_rank(front: List[dict], weights: Tuple[float, float, float, float]) -> List[Tuple[float, dict]]:
    """S4: Weighted TOPSIS on the 4D Pareto frontier with anchored span floors
    and minimax core guard."""
    if len(front) == 1:
        return [(1.0, front[0])]
    mat = [list(r["axes"]) for r in front]
    mins = [min(row[j] for row in mat) for j in range(4)]
    maxs = [max(row[j] for row in mat) for j in range(4)]
    spans = [max(maxs[j] - mins[j], ANCHORED_SPAN_FLOORS[j]) for j in range(4)]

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


def _chebyshev_rank(front: List[dict], weights: Tuple[float, float, float, float]) -> List[Tuple[float, dict]]:
    """S5: Augmented weighted Tchebycheff minimax-regret scalarization on the 4D
    Pareto frontier using anchored spans:
      minimize max_j w_j * gap_j + 0.05 * sum_j w_j * gap_j
    where gap_j = (maxs[j] - row[j]) / max(maxs[j] - mins[j], span_floor[j]).
    Returns `(utility, rec)` sorted descending (`utility = 1.0 - cheb_loss`)."""
    if len(front) == 1:
        return [(1.0, front[0])]
    mat = [list(r["axes"]) for r in front]
    mins = [min(row[j] for row in mat) for j in range(4)]
    maxs = [max(row[j] for row in mat) for j in range(4)]
    spans = [max(maxs[j] - mins[j], ANCHORED_SPAN_FLOORS[j]) for j in range(4)]

    scored = []
    for r, row in zip(front, mat):
        gaps = [(maxs[j] - row[j]) / spans[j] for j in range(4)]
        w_gaps = [weights[j] * gaps[j] for j in range(4)]
        cheb_loss = max(w_gaps) + 0.05 * sum(w_gaps)
        utility = 1.0 - cheb_loss
        scored.append((round(utility, 6), r))
    scored.sort(key=lambda x: (-x[0], -sum(x[1]["axes"])))
    return scored


def _nash_rank(
    front: List[dict],
    weights: Tuple[float, float, float, float],
    disagreement: Tuple[float, float, float, float] = NASH_DISAGREEMENT,
) -> List[Tuple[float, dict]]:
    """S6: Weighted Nash bargaining product on the 4D Pareto frontier:
      maximize prod_j max(1e-4, x_j - d_j)^{w_j}
    with disagreement point `d = (0.35, 0.35, 0.25, 0.30)`."""
    if len(front) == 1:
        return [(1.0, front[0])]
    scored = []
    for r in front:
        row = r["axes"]
        log_prod = sum(
            weights[j] * math.log(max(1e-4, row[j] - disagreement[j]))
            for j in range(4)
        )
        prod_val = math.exp(log_prod)
        scored.append((round(prod_val, 6), r))
    scored.sort(key=lambda x: (-x[0], -sum(x[1]["axes"])))
    return scored


def _robustness_test(
    front: List[dict],
    winner: dict,
    base_w: Tuple[float, float, float, float] = BASE_WEIGHTS,
    n_scenarios: int = 200,
    seed: int = 20261217,
    rank_fn: Callable[[List[dict], Tuple[float, float, float, float]], List[Tuple[float, dict]]] = _topsis_rank,
) -> dict:
    """Monte-Carlo ±30% weight perturbation robustness test on the Pareto front."""
    if len(front) <= 1:
        return {"pareto_size": len(front), "top1_rate": 1.0, "top3_rate": 1.0, "worst_rank": 1}
    rng = random.Random(seed)
    w_key = tuple(g["protospacer"] for g in winner["ordered_guides"])
    ranks = []
    for _ in range(n_scenarios):
        pw = [w * rng.uniform(0.70, 1.30) for w in base_w]
        s = sum(pw)
        nw = (pw[0] / s, pw[1] / s, pw[2] / s, pw[3] / s)
        ranked = rank_fn(front, nw)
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


def _has_spaced_pair(pool: Sequence[dict], min_spacing: int = 50) -> bool:
    for a, b in combinations(pool, 2):
        if a["protospacer"] != b["protospacer"] and abs(int(a["cut_site"]) - int(b["cut_site"])) >= min_spacing:
            return True
    return False


def optimize_one_vector(
    spec: dict,
    shortlist_by_gene: Dict[str, List[dict]],
    gene_doms: Dict[str, dict],
    baseline_by_gene: Dict[str, List[dict]],
    bio_ctx: otp.RiceBioContext,
    by_locus: dict,
    winner_strategy: str = "S4_Pareto_TOPSIS",
) -> dict:
    """Enumerate all feasible guide combinations for one vector and run all 7 strategies."""
    genes = spec["genes"]
    is_cok = len(genes) == 2
    gene_pair_pools: List[List[Tuple[dict, dict]]] = []

    for g in genes:
        # Base hard exact gate:
        # - Co-knockout (len==2): off_max_cfd_nocut <= 0.6 (unlocks COK01 12g02440/11g02520!)
        # - Single-gene (len==1): strict off_max_cfd <= 0.6
        def _base_filter(min_rs2: float) -> List[dict]:
            out = []
            for c in shortlist_by_gene[g]:
                cfd_val = c["off_max_cfd_nocut"] if is_cok else c["off_max_cfd"]
                if cfd_val > 0.6 + 1e-9:
                    continue
                if c["bad_mark"] != "" or c["restr"]["has_bsai"]:
                    continue
                if c["dom_iso_cov"] < 1.0:
                    continue
                if c["rs2_val"] < min_rs2:
                    continue
                out.append(c)
            return out

        items = _base_filter(0.40)
        if not _has_spaced_pair(items):
            items = _base_filter(0.38)
        if not _has_spaced_pair(items):
            items = _base_filter(0.0)

        # 5-step hard-preference biological cascade (applied only if >=2 spaced guides survive)
        cascade_preds = (
            lambda c: bool(c.get("rapdb_cds_concordant", True)),
            lambda c: not (c["motifs"]["graf_gcc"] or c["motifs"]["graf_tt"]),
            lambda c: int(c.get("n_unintended_1bp1mm_cds", 0)) == 0,
            lambda c: (
                c["fold_best"]["scaffold_preserved_frac"] >= 0.70
                and c["fold_best"]["folding_score"] >= 0.62
            ),
            lambda c: c["ko"]["p_null_shi"] >= 0.35,
        )
        for pred in cascade_preds:
            sub = [c for c in items if pred(c)]
            if len(sub) >= 2 and _has_spaced_pair(sub):
                items = sub

        pairs = [
            (a, b) for a, b in combinations(items, 2)
            if abs(int(a["cut_site"]) - int(b["cut_site"])) >= 50
            and a["protospacer"] != b["protospacer"]
        ]
        if not pairs:
            raise RuntimeError(f"{spec['vector_id']} ({g}): no feasible guide pairs under exact hard gates")

        # Pair-level domain floor: require >=1 guide directly in a real merged domain when feasible
        dom_ge1 = [p for p in pairs if (int(p[0]["is_in_any_dom"]) + int(p[1]["is_in_any_dom"])) >= 1]
        if dom_ge1:
            pairs = dom_ge1

        # For 4-cassette vectors with large pair pools, keep top 120 diverse pairs
        # (balancing 2/2 in-domain and top overall multi-objective pairs)
        if is_cok and len(pairs) > 120:
            def _pair_rank(p: Tuple[dict, dict]) -> float:
                a, b = p
                return -(
                    a["act_score"] + b["act_score"]
                    + a["ko"]["ko_efficacy"] + b["ko"]["ko_efficacy"]
                    + 0.25 * (a["expr_weighted_iso_cov"] + b["expr_weighted_iso_cov"])
                    - 0.35 * (a["off_max_cfd_nocut"] + b["off_max_cfd_nocut"])
                    - 0.15 * (a["bulge_bio_est"] + b["bulge_bio_est"])
                )

            strict_dom = sorted([p for p in pairs if p[0]["is_in_any_dom"] and p[1]["is_in_any_dom"]], key=_pair_rank)
            all_sorted = sorted(pairs, key=_pair_rank)
            picked_p: List[Tuple[dict, dict]] = []
            seen_p: Set[Tuple[str, str]] = set()
            for p in strict_dom[:80]:
                pk = (p[0]["protospacer"], p[1]["protospacer"])
                if pk not in seen_p:
                    seen_p.add(pk)
                    picked_p.append(p)
            for p in all_sorted:
                if len(picked_p) >= 120:
                    break
                pk = (p[0]["protospacer"], p[1]["protospacer"])
                if pk not in seen_p:
                    seen_p.add(pk)
                    picked_p.append(p)
            pairs = picked_p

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

    # S0: Evaluate baseline `main` selection under the exact same V2 engine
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
    def _s1(r: dict) -> float:
        a, k, s, b = r["axes"]
        return 0.28 * a + 0.34 * k + 0.34 * s + 0.04 * b
    s1_win = max(all_combos, key=_s1)

    # S2: Safety & Bulge First
    def _s2(r: dict) -> float:
        a, k, s, b = r["axes"]
        if r["bulge_1bp_1mm_cds"] == 0 and r["bulge_n_cds"] == 0:
            b_bonus = 0.05
        elif r["bulge_1bp_1mm_cds"] == 0:
            b_bonus = 0.025
        else:
            b_bonus = 0.0
        return 0.20 * a + 0.24 * k + 0.52 * s + 0.04 * b + b_bonus
    s2_win = max(all_combos, key=_s2)

    # S3: Knockout Escape-Proof First
    def _s3(r: dict) -> float:
        a, k, s, b = r["axes"]
        return 0.24 * a + 0.50 * k + 0.22 * s + 0.04 * b
    s3_win = max(all_combos, key=_s3)

    # Exact 4D Pareto Frontier for S4, S5, S6
    front = _pareto_front(all_combos)

    # S4: Pareto + Anchored Weighted TOPSIS + Minimax Core Guard
    s4_win = _topsis_rank(front, BASE_WEIGHTS)[0][1]

    # S5: Pareto + Augmented Weighted Tchebycheff Minimax-Regret
    s5_win = _chebyshev_rank(front, BASE_WEIGHTS)[0][1]

    # S6: Pareto + Weighted Nash Bargaining Product
    s6_win = _nash_rank(front, BASE_WEIGHTS)[0][1]

    # 200-scenario ±30% weight-perturbation robustness across S4, S5, S6
    rob_s4 = _robustness_test(front, s4_win, BASE_WEIGHTS, n_scenarios=200, rank_fn=_topsis_rank)
    rob_s5 = _robustness_test(front, s5_win, BASE_WEIGHTS, n_scenarios=200, rank_fn=_chebyshev_rank)
    rob_s6 = _robustness_test(front, s6_win, BASE_WEIGHTS, n_scenarios=200, rank_fn=_nash_rank)

    strategies = {
        "S0_Baseline_Main": s0_rec,
        "S1_Balanced_MultiObj": s1_win,
        "S2_Safety_Bulge_First": s2_win,
        "S3_KO_Escape_Proof": s3_win,
        "S4_Pareto_TOPSIS": s4_win,
        "S5_Minimax_Chebyshev": s5_win,
        "S6_Nash_Bargaining": s6_win,
    }
    rob_by_strategy = {
        "S4_Pareto_TOPSIS": rob_s4,
        "S5_Minimax_Chebyshev": rob_s5,
        "S6_Nash_Bargaining": rob_s6,
    }
    if winner_strategy not in strategies or strategies[winner_strategy] is None:
        winner_strategy = "S4_Pareto_TOPSIS"

    return {
        "vector_id": spec["vector_id"],
        "suite": spec["suite"],
        "genes": genes,
        "n_evaluated": len(all_combos),
        "pareto_size": len(front),
        "winner_strategy": winner_strategy,
        "robustness": rob_by_strategy.get(winner_strategy, rob_s4),
        "robustness_by_strategy": rob_by_strategy,
        "strategies": strategies,
        "winner": strategies[winner_strategy],
    }


def summarize_strategy_comparison(results: Sequence[dict]) -> Dict[str, dict]:
    """Compute multi-vector aggregate summary metrics for all 7 strategies."""
    summary: Dict[str, dict] = {}
    for sname in STRATEGY_NAMES:
        recs = [r["strategies"][sname] for r in results if r["strategies"].get(sname) is not None]
        if not recs:
            continue
        n = len(recs)
        a_m = sum(x["activity"] for x in recs) / n
        k_m = sum(x["ko_efficacy"] for x in recs) / n
        s_m = sum(x["bio_safety"] for x in recs) / n
        b_m = sum(x["build_quality"] for x in recs) / n
        comp = 0.28 * a_m + 0.34 * k_m + 0.34 * s_m + 0.04 * b_m
        min_core = min(min(x["activity"], x["ko_efficacy"], x["bio_safety"]) for x in recs)
        mean_min_core = sum(min(x["activity"], x["ko_efficacy"], x["bio_safety"]) for x in recs) / n
        tot_b1 = sum(x["bulge_1bp_1mm_cds"] for x in recs)
        tot_b_all = sum(x["bulge_n_cds"] for x in recs)
        tot_graf = sum(x["n_graf_bad"] for x in recs)
        tot_guides = sum(len(x["ordered_guides"]) for x in recs)
        tot_rap = sum(x["rapdb_concordant_count"] for x in recs)
        u_bio = sum(x["unified_union_bio"] for x in recs) / n
        expr_u = sum(x["expr_iso_union_cov"] for x in recs) / n
        robs = [
            r["robustness_by_strategy"][sname]
            for r in results
            if sname in r.get("robustness_by_strategy", {})
        ]
        summary[sname] = {
            "n_vectors": n,
            "activity_mean": round(a_m, 4),
            "ko_mean": round(k_m, 4),
            "safety_mean": round(s_m, 4),
            "build_mean": round(b_m, 4),
            "weighted_mean": round(comp, 4),
            "min_core_axis": round(min_core, 4),
            "mean_min_core": round(mean_min_core, 4),
            "unified_union_bio_mean": round(u_bio, 2),
            "expr_iso_union_mean": round(expr_u, 4),
            "bulge_1bp1mm_cds_total": tot_b1,
            "bulge_all_cds_total": tot_b_all,
            "graf_bad_total": tot_graf,
            "rapdb_concordant_total": f"{tot_rap}/{tot_guides}",
            "robust_top1_mean": round(sum(x["top1_rate"] for x in robs) / len(robs), 3) if robs else None,
            "robust_top3_mean": round(sum(x["top3_rate"] for x in robs) / len(robs), 3) if robs else None,
        }
    return summary


def run_benchmark_only(n_workers: int = 12):
    """Run full 7-strategy V2 benchmark across all configured vectors and print comparison."""
    specs = all_vector_specs()
    shortlist, gene_doms, all_sum, base_sel, bio_ctx, by_locus, genome, bidx = (
        prepare_enriched_candidates(specs, n_workers=n_workers)
    )
    results = []
    for sp in specs:
        res = optimize_one_vector(sp, shortlist, gene_doms, base_sel, bio_ctx, by_locus)
        results.append(res)
        s0 = res["strategies"]["S0_Baseline_Main"]
        w = res["winner"]
        wname = res["winner_strategy"]
        s0_str = (
            f"S0[A={s0['activity']:.3f} K={s0['ko_efficacy']:.3f} S={s0['bio_safety']:.3f} "
            f"B={s0['build_quality']:.3f} cfd_nc={s0['max_nocut_cfd']:.3f} uBio={s0['unified_union_bio']:.1f} "
            f"b1={s0['bulge_1bp_1mm_cds']}cds rap={s0['rapdb_concordant_count']}/{len(s0['ordered_guides'])} graf={s0['n_graf_bad']}]"
            if s0 else "S0[N/A]"
        )
        w_str = (
            f"{wname[:2]}[A={w['activity']:.3f} K={w['ko_efficacy']:.3f} S={w['bio_safety']:.3f} "
            f"B={w['build_quality']:.3f} cfd_nc={w['max_nocut_cfd']:.3f} uBio={w['unified_union_bio']:.1f} "
            f"b1={w['bulge_1bp_1mm_cds']}cds rap={w['rapdb_concordant_count']}/{len(w['ordered_guides'])} graf={w['n_graf_bad']} "
            f"fs={w['frameshift_mean']:.2f} oof={w['span_oof']} span={w['span_genomic']}bp "
            f"expr={w['expr_iso_union_cov']:.3f} dom={w['in_any_dom_count']}/{len(w['ordered_guides'])} "
            f"rob={res['robustness']['top1_rate']:.2f}/{res['robustness']['top3_rate']:.2f}]"
        )
        print(f"{sp['vector_id']:5s} ({','.join(g.replace('LOC_Os','') for g in sp['genes']):17s}) n={res['n_evaluated']:5d} PF={res['pareto_size']:3d}")
        print(f"   {s0_str}")
        print(f"   {w_str}")

    agg = summarize_strategy_comparison(results)
    print(f"\n=== 7-STRATEGY {len(specs)}-VECTOR AGGREGATE COMPARISON ===")
    for sname, st in agg.items():
        print(
            f"{sname:22s} A={st['activity_mean']:.4f} K={st['ko_mean']:.4f} "
            f"S={st['safety_mean']:.4f} B={st['build_mean']:.4f} "
            f"W={st['weighted_mean']:.4f} minCore={st['min_core_axis']:.4f} "
            f"uBio={st['unified_union_bio_mean']:5.2f} b1={st['bulge_1bp1mm_cds_total']} "
            f"bAll={st['bulge_all_cds_total']} rap={st['rapdb_concordant_total']} "
            f"rob={st['robust_top1_mean']}/{st['robust_top3_mean']}"
        )
    _save_fold_cache()
    return results, shortlist, gene_doms, all_sum, base_sel, bio_ctx, by_locus, genome, bidx


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=12)
    args = ap.parse_args()
    run_benchmark_only(n_workers=args.workers)
