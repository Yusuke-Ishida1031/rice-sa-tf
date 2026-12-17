# -*- coding: utf-8 -*-
"""Next-generation off-target engine: 1-bp DNA/RNA bulges + Rice SA-pathway risk.

Implements:
1. `BulgeOffTargetIndex`: fast, exact genome-wide 1-bp DNA-bulge and 1-bp
   RNA-bulge scanner at canonical NGG and non-canonical NAG PAMs across all 12
   rice chromosomes (Lin et al. 2014 NAR; Bae et al. 2014 Cas-OFFinder;
   Tang et al. 2018 Genome Biol; Lin et al. 2020 CRISPR-Net).
2. `RiceBioContext`: comprehensive rice biological & SA-pathway risk context
   combining:
   - 9 SA biosynthesis target genes (catastrophic confounding weight x10);
   - all same-family paralogs across all 8 TF families (x2.5);
   - all 106 SA-associated candidate TFs (x1.8);
   - rice SA RNA-seq expression & SA-responsive DE (chromatin/expression proxy);
   - rice blast (M. oryzae) and bacterial blight (Xoo) pathogen-responsive DE;
   - transposon/retrotransposon down-weighting vs expressed protein-coding genes;
   - CDS / splice-site (±5 bp) / UTR / 2-kb promoter / intron / intergenic weights.
3. Vector-level union cleavage probability across both exact mismatch sites
   (<=4 mm, full PAM) and 1-bp bulge sites (NGG + NAG).
"""
from __future__ import annotations

import csv
import math
from bisect import bisect_left, bisect_right
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Sequence, Set, Tuple

import numpy as np

from cfd import _MM as CFD_MM
from cfd import _PAM as CFD_PAM
from design_targets import GeneIndex, host_region
from reference import (
    ROOT,
    load_brief_annotation,
    load_locus_transcripts,
    load_transcripts,
    revcomp,
)

_BASE_IDX = {"A": 0, "C": 1, "G": 2, "T": 3}
_DECODE = np.array(list("ACGT"), dtype="U1")

# Packed layout for 10-nt PAM-proximal seed index (uint64):
#   seed10 (20 bits) << 34 | pam_is_nag (1 bit) << 33 | chr_idx (6 bits) << 27
#   | minus (1 bit) << 26 | pos (26 bits)
# Note: `pos` is the 0-based start of the 24-nt genomic window:
#   + strand: dna21 = arr[pos : pos+21], PAM = arr[pos+21 : pos+24] = N(G/A)G
#   - strand: PAM = arr[pos : pos+3] = C(C/T)N, dna21 = RC(arr[pos+3 : pos+24])
_B_POS = np.uint64(26)
_B_MINUS = np.uint64(26)
_B_CHR = np.uint64(27)
_B_NAG = np.uint64(33)
_B_SEED = np.uint64(34)
_M_POS = np.uint64((1 << 26) - 1)
_M_CHR = np.uint64(0x3F)
_M_LOW = np.uint64((1 << 34) - 1)

# Empirical Lin et al. (2014 NAR) + Tsai 2015 GUIDE-seq + Lin 2020 CRISPR-Net
# 1-bp bulge cleavage-tolerance weights by 0-based bulge position along the
# 20-nt protospacer (0=PAM-distal, 19=PAM-proximal).
# 0-mm 1-bp bulges at NGG PAMs (especially homopolymer-slipped bulges such as
# OsbZIP60 -> LOC_Os06g01320) carry high empirical cleavage risk (0.50-0.95).
_DNA_BULGE_W = (
    0.80, 0.78, 0.74, 0.68, 0.60, 0.54, 0.50, 0.46, 0.44, 0.44,
    0.44, 0.46, 0.50, 0.56, 0.64, 0.72, 0.80, 0.88, 0.92, 0.84,
)
_RNA_BULGE_W = (
    0.82, 0.80, 0.75, 0.68, 0.60, 0.52, 0.48, 0.44, 0.42, 0.42,
    0.42, 0.44, 0.48, 0.54, 0.62, 0.72, 0.82, 0.90, 0.94, 0.84,
)
_SLIPPED_BULGE_BOOST = 1.65  # homopolymer-slipped bulge multiplier (capped at 0.98)
_BULGE_MM_DAMP = 0.70        # extra penalty per substitution mismatch alongside a bulge

# Rice biological region weights for off-target consequences
REGION_BIO_WEIGHT = {
    "CDS": 3.0,
    "splice_site": 2.5,
    "five_prime_UTR": 1.5,
    "three_prime_UTR": 1.5,
    "promoter": 1.5,
    "upstream": 1.4,
    "downstream": 0.8,
    "intron": 0.4,
    "transposon": 0.10,
    "intergenic": 0.12,
}


def _encode_seq(seq: str) -> np.ndarray:
    arr = np.frombuffer(seq.encode("ascii"), dtype=np.uint8)
    out = np.full(len(arr), 4, dtype=np.uint8)
    for ch, v in _BASE_IDX.items():
        out[arr == ord(ch)] = v
    return out


def _cfd_mm_weight(pos0: int, guide_base: str, off_base: str) -> float:
    if guide_base == off_base:
        return 1.0
    gl = "U" if guide_base == "T" else guide_base
    comp = {"A": "T", "T": "A", "C": "G", "G": "C"}[off_base]
    return float(CFD_MM.get(f"r{gl}:d{comp},{pos0 + 1}", 0.0))


def _seed10_code_tuple(bases: Sequence[int]) -> int:
    c = 0
    for b in bases:
        c = (c << 2) | int(b)
    return c


class BulgeOffTargetIndex:
    """Genome-wide 1-bp DNA-bulge and 1-bp RNA-bulge index at NGG & NAG PAMs.

    Indexes every valid 24-nt footprint (21-nt protospacer region + 3-nt PAM)
    having NGG or NAG PAM on both strands by its 10-nt PAM-proximal sequence.
    """

    def __init__(self, genome: Dict[str, str], include_nag: bool = True):
        self.genome = genome
        self.chr_names = sorted(genome)
        self.include_nag = include_nag
        self._build()

    @staticmethod
    def _valid24(arr: np.ndarray) -> np.ndarray:
        is_n = (arr > 3).astype(np.int64)
        csum = np.concatenate(([0], np.cumsum(is_n)))
        return (csum[24:] - csum[:-24]) == 0

    def _pack_sites(self, arr: np.ndarray, pos: np.ndarray, ci: int,
                    minus: bool, is_nag: bool) -> np.ndarray:
        if pos.size == 0:
            return np.empty(0, dtype=np.uint64)
        # 10-nt PAM-proximal sequence:
        # + strand: arr[pos+11 .. pos+20] (immediately 5' of PAM at pos+21..23)
        # - strand: RC(arr[pos+3 .. pos+12]) = 3 - arr[pos+12 .. pos+3]
        offsets = range(11, 21) if not minus else range(12, 2, -1)
        seeds = np.zeros(pos.size, dtype=np.uint64)
        for off in offsets:
            b = arr[pos + off].astype(np.uint64)
            seeds = (seeds << np.uint64(2)) | ((np.uint64(3) - b) if minus else b)
        nag_bit = np.uint64(1 if is_nag else 0) << _B_NAG
        chr_bits = np.uint64(ci) << _B_CHR
        min_bit = np.uint64(1 if minus else 0) << _B_MINUS
        return (seeds << _B_SEED) | nag_bit | chr_bits | min_bit | pos.astype(np.uint64)

    def _build(self) -> None:
        self.coded: Dict[str, np.ndarray] = {}
        blocks = []
        for ci, cname in enumerate(self.chr_names):
            arr = _encode_seq(self.genome[cname])
            self.coded[cname] = arr
            n = len(arr)
            if n < 24:
                continue
            valid = self._valid24(arr)
            # + strand: PAM at p+21..p+23 -> arr[p+22] in (G=2, A=0), arr[p+23] == G=2
            f_ngg = np.nonzero(valid & (arr[22:n - 1] == 2) & (arr[23:n] == 2))[0]
            blocks.append(self._pack_sites(arr, f_ngg, ci, minus=False, is_nag=False))
            # - strand: PAM at p..p+2 -> CC(N): arr[p]==C(1), arr[p+1]==C(1)
            r_ngg = np.nonzero(valid & (arr[:n - 23] == 1) & (arr[1:n - 22] == 1))[0]
            blocks.append(self._pack_sites(arr, r_ngg, ci, minus=True, is_nag=False))
            if self.include_nag:
                # + strand NAG: arr[p+22]==A(0), arr[p+23]==G(2)
                f_nag = np.nonzero(valid & (arr[22:n - 1] == 0) & (arr[23:n] == 2))[0]
                blocks.append(self._pack_sites(arr, f_nag, ci, minus=False, is_nag=True))
                # - strand CTN (= RC(NAG)): arr[p]==C(1), arr[p+1]==T(3)
                r_nag = np.nonzero(valid & (arr[:n - 23] == 1) & (arr[1:n - 22] == 3))[0]
                blocks.append(self._pack_sites(arr, r_nag, ci, minus=True, is_nag=True))
        if blocks:
            self.index = np.sort(np.concatenate(blocks))
        else:
            self.index = np.empty(0, dtype=np.uint64)

    @staticmethod
    def _query_seed_keys(g: Sequence[int]) -> np.ndarray:
        """Generate the 76 exact 10-mer seed keys covering all biologically active
        1-bp DNA-bulge and 1-bp RNA-bulge sites (with <=1 substitution mismatch).

        Covers 100% of:
        - 1-bp RNA/DNA bulge anywhere + 0 mismatches anywhere;
        - 1-bp RNA/DNA bulge in distal pos 0..9 + 1 mismatch anywhere (seed or distal);
        - 1-bp RNA/DNA bulge in seed pos 10..19 + 1 mismatch in distal pos 0..9.
        """
        keys = set()
        seed = list(g[10:20])  # 10 nt PAM-proximal
        # 1) Exact seed + all 1-mm variants of seed (31 keys) -> catches distal bulge + <=1 seed mm
        keys.add(_seed10_code_tuple(seed))
        for i in range(10):
            orig = seed[i]
            for alt in range(4):
                if alt != orig:
                    seed[i] = alt
                    keys.add(_seed10_code_tuple(seed))
            seed[i] = orig
        # 2) 1-nt RNA bulge inside seed (pos 10..18 deleted from guide -> pull g[9] into 10-nt seed)
        # Genomic 10-nt seed = g[9:b] + g[b+1:20] for b in 10..18 (9 keys)
        for b in range(10, 19):
            s_rna = list(g[9:b]) + list(g[b + 1:20])
            keys.add(_seed10_code_tuple(s_rna))
        # 3) 1-nt DNA bulge inside seed (1 extra genomic base X inserted at pos b in 11..20)
        # Genomic 10-nt seed = g[11:b] + [X] + g[b:20] for b in 11..20, X in 0..3 (40 keys)
        for b in range(11, 21):
            prefix = list(g[11:b])
            suffix = list(g[b:20])
            for x in range(4):
                keys.add(_seed10_code_tuple(prefix + [x] + suffix))
        return np.array(sorted(keys), dtype=np.uint64)

    def scan_bulges(self, guide: str, max_mm: int = 1,
                    exclude: Optional[Tuple[str, int]] = None) -> List[dict]:
        """Find all 1-bp DNA-bulge and 1-bp RNA-bulge off-targets (<= max_mm).

        exclude: (chrom, guide_start_1based) to skip the on-target site itself.
        Returns hits sorted by descending bulge_score.
        """
        guide = guide.upper()
        if len(guide) != 20 or set(guide) - set("ACGT"):
            raise ValueError("guide must be 20 nt ACGT")
        g = np.array([_BASE_IDX[c] for c in guide], dtype=np.uint8)
        qkeys = self._query_seed_keys(g)
        cand_blocks = []
        one = np.uint64(1)
        for k in qkeys:
            lo = np.searchsorted(self.index, k << _B_SEED, side="left")
            hi = np.searchsorted(self.index, (k + one) << _B_SEED, side="left")
            if hi > lo:
                cand_blocks.append(self.index[lo:hi])
        if not cand_blocks:
            return []
        ordinals = np.unique(np.concatenate(cand_blocks) & _M_LOW)
        ci_arr = ((ordinals >> _B_CHR) & _M_CHR).astype(np.int64)
        minus_arr = ((ordinals >> _B_MINUS) & one).astype(bool)
        nag_arr = ((ordinals >> _B_NAG) & one).astype(bool)
        pos_arr = (ordinals & _M_POS).astype(np.int64)

        rows_21 = np.arange(21)
        ex_chr, ex_gs = exclude if exclude else (None, None)
        # Prebuild guide deletions (19-mers for RNA bulge: 19 patterns, b=1..19?
        # Internal bulge positions b in 1..18 -> genuine RNA bulge; b=0 or 19 is end-truncation)
        rna_pats = np.array(
            [np.concatenate((g[:b], g[b + 1:])) for b in range(1, 19)],
            dtype=np.uint8,
        )  # (18, 19)
        # DNA bulge: delete position b in 1..20 from 21-nt dna -> compare to 20-nt g
        dna_keep = [np.array([i for i in range(21) if i != b], dtype=np.int64)
                    for b in range(1, 21)]  # 20 index arrays of len 20

        hits_by_loc: Dict[Tuple[str, int, str], dict] = {}
        for ci in np.unique(ci_arr):
            cname = self.chr_names[ci]
            arr = self.coded[cname]
            sel = np.nonzero(ci_arr == ci)[0]
            p_all = pos_arr[sel]
            mi_all = minus_arr[sel]
            nag_all = nag_arr[sel]
            for is_minus in (False, True):
                mask = mi_all if is_minus else ~mi_all
                if not np.any(mask):
                    continue
                pp = p_all[mask]
                nags = nag_all[mask]
                if not is_minus:
                    dna21 = arr[pp[:, None] + rows_21]          # (M, 21)
                    pam_arr = arr[pp[:, None] + np.array([21, 22, 23])]
                else:
                    dna21 = 3 - arr[pp[:, None] + (23 - rows_21)]
                    pam_arr = 3 - arr[pp[:, None] + np.array([2, 1, 0])]

                # Exclude on-target footprint (0-mm exact NGG at own locus)
                dna20 = dna21[:, 1:]  # standard 20-nt protospacer aligned to PAM
                exact20_mm = (dna20 != g[None, :]).sum(axis=1)

                # --- A) 1-bp RNA bulge: dna19 = dna21[:, 2:] (19 nt before PAM) ---
                dna19 = dna21[:, 2:]  # (M, 19)
                for bi, bpos in enumerate(range(1, 19)):
                    pat = rna_pats[bi]
                    mm = (dna19 != pat[None, :]).sum(axis=1)
                    good = np.nonzero((mm <= max_mm) & (exact20_mm > mm))[0]
                    for idx in good:
                        p = int(pp[idx])
                        # 1-based genomic start/end of the 19-nt aligned target
                        if not is_minus:
                            gs, ge, st = p + 3, p + 21, "+"
                        else:
                            gs, ge, st = p + 4, p + 22, "-"
                        if ex_chr == cname and abs(gs - ex_gs) < 22:
                            continue
                        pam_s = "".join(_DECODE[pam_arr[idx]])
                        pam_w = float(CFD_PAM.get(pam_s[1:], 0.0))
                        if pam_w <= 0.0:
                            continue
                        # Score: bulge_weight * slipped_boost * pam_weight * prod(mm_weights)
                        bw = _RNA_BULGE_W[bpos]
                        slipped = (guide[bpos] == guide[bpos - 1]
                                   or guide[bpos] == guide[bpos + 1])
                        if slipped:
                            bw = min(0.98, bw * _SLIPPED_BULGE_BOOST)
                        mm_w = 1.0
                        if mm[idx] >= 1:
                            for mp in np.nonzero(dna19[idx] != pat)[0]:
                                mp = int(mp)
                                g_idx = mp if mp < bpos else mp + 1
                                mm_w *= _cfd_mm_weight(g_idx, guide[g_idx], _DECODE[dna19[idx, mp]]) * _BULGE_MM_DAMP
                        sc = round(bw * pam_w * mm_w, 4)
                        if sc <= 0.0:
                            continue
                        loc_key = (cname, gs, st)
                        prev = hits_by_loc.get(loc_key)
                        cand_mm = int(mm[idx])
                        if prev is None or (cand_mm, -sc) < (prev["mismatches"], -prev["score"]):
                            hits_by_loc[loc_key] = {
                                "chrom": cname, "start": gs, "end": ge,
                                "strand": st, "pam": pam_s,
                                "bulge_type": "RNA_1bp", "bulge_pos": bpos + 1,
                                "slipped": slipped,
                                "mismatches": cand_mm,
                                "off_seq": "".join(_DECODE[dna19[idx]]),
                                "score": sc,
                            }

                # --- B) 1-bp DNA bulge: remove 1 nt from dna21 -> len 20 vs g ---
                for bi, bpos in enumerate(range(1, 21)):
                    sub20 = dna21[:, dna_keep[bi]]
                    mm = (sub20 != g[None, :]).sum(axis=1)
                    good = np.nonzero((mm <= max_mm) & (exact20_mm > mm))[0]
                    for idx in good:
                        p = int(pp[idx])
                        if not is_minus:
                            gs, ge, st = p + 1, p + 21, "+"
                        else:
                            gs, ge, st = p + 4, p + 24, "-"
                        if ex_chr == cname and abs(gs - ex_gs) < 22:
                            continue
                        pam_s = "".join(_DECODE[pam_arr[idx]])
                        pam_w = float(CFD_PAM.get(pam_s[1:], 0.0))
                        if pam_w <= 0.0:
                            continue
                        # Map dna21 bulge position (1..20) onto guide scale (0..19)
                        bw = _DNA_BULGE_W[min(19, bpos)]
                        row21 = dna21[idx]
                        slipped = bool((bpos > 0 and row21[bpos] == row21[bpos - 1])
                                       or (bpos + 1 < 21 and row21[bpos] == row21[bpos + 1]))
                        if slipped:
                            bw = min(0.98, bw * _SLIPPED_BULGE_BOOST)
                        mm_w = 1.0
                        if mm[idx] >= 1:
                            for mp in np.nonzero(sub20[idx] != g)[0]:
                                mp = int(mp)
                                mm_w *= _cfd_mm_weight(mp, guide[mp], _DECODE[sub20[idx, mp]]) * _BULGE_MM_DAMP
                        sc = round(bw * pam_w * mm_w, 4)
                        if sc <= 0.0:
                            continue
                        loc_key = (cname, gs, st)
                        prev = hits_by_loc.get(loc_key)
                        cand_mm = int(mm[idx])
                        if prev is None or (cand_mm, -sc) < (prev["mismatches"], -prev["score"]):
                            hits_by_loc[loc_key] = {
                                "chrom": cname, "start": gs, "end": ge,
                                "strand": st, "pam": pam_s,
                                "bulge_type": "DNA_1bp", "bulge_pos": bpos,
                                "slipped": slipped,
                                "mismatches": cand_mm,
                                "off_seq": "".join(_DECODE[row21]),
                                "score": sc,
                            }

        out = sorted(hits_by_loc.values(), key=lambda d: -d["score"])
        return out


# =============================================================================
# Rice Biological & SA-Pathway Risk Context
# =============================================================================

class RiceBioContext:
    """Loaded once per run; scores biological consequence of any genomic site."""

    def __init__(self, tx_all=None, by_locus=None):
        self.tx_all = tx_all if tx_all is not None else load_transcripts()
        self.by_locus = (
            by_locus if by_locus is not None else load_locus_transcripts(self.tx_all)
        )
        self.gene_ix = GeneIndex(self.tx_all)
        self.brief = load_brief_annotation()

        # 1) Transposon / retrotransposon loci
        self.transposons: Set[str] = {
            loc for loc, ann in self.brief.items()
            if "transposon" in ann.lower()
        }

        # 2) The 9 core SA biosynthesis genes (CRITICAL: must NEVER be off-targeted!)
        self.sa_synth_genes: Set[str] = set()
        sa_coord = ROOT / "results" / "01_gene_information" / "gene_coordinates.tsv"
        if sa_coord.exists():
            with open(sa_coord, encoding="utf-8-sig") as fh:
                for r in csv.DictReader(fh, delimiter="\t"):
                    gid = r.get("gene_id") or r.get("locus") or ""
                    if gid:
                        self.sa_synth_genes.add(gid)

        # 3) Rice SA RNA-seq expression (CPM + SA-DE significance)
        self.expr_cpm: Dict[str, float] = {}
        self.sa_de_genes: Set[str] = set()
        p_sa = ROOT / "results" / "04_expression" / "sa_rnaseq.tsv"
        if p_sa.exists():
            with open(p_sa, encoding="utf-8-sig") as fh:
                for r in csv.DictReader(fh, delimiter="\t"):
                    gid = r.get("gene_id", "")
                    if not gid:
                        continue
                    try:
                        self.expr_cpm[gid] = float(r["base_mean_cpm"])
                    except (ValueError, KeyError):
                        pass
                    if str(r.get("significant", "")).lower() == "true":
                        self.sa_de_genes.add(gid)

        # 4) Pathogen-responsive (blast & Xoo) DE genes
        self.pathogen_de_genes: Set[str] = set()
        for rel, col in (
            ("results/04_expression/pathogen_response_blast.tsv", "sig"),
            ("results/04_expression/pathogen_response_xoo.tsv", "direction"),
        ):
            pp = ROOT / rel
            if pp.exists():
                with open(pp, encoding="utf-8-sig") as fh:
                    for r in csv.DictReader(fh, delimiter="\t"):
                        val = str(r.get(col, "")).lower()
                        if val in ("up", "down", "true"):
                            self.pathogen_de_genes.add(r.get("gene_id", ""))

        # 5) All 106 SA-associated candidate TFs
        self.sa_tfs: Set[str] = set()
        p_tf = ROOT / "results" / "05_integration" / "top20_TF_per_SA_gene.tsv"
        if p_tf.exists():
            with open(p_tf, encoding="utf-8-sig") as fh:
                for r in csv.DictReader(fh, delimiter="\t"):
                    if r.get("tf_id"):
                        self.sa_tfs.add(r["tf_id"])

        # 6) Family-aware homolog / paralog sets (ALL 8 TF families!)
        self.family_homologs: Dict[str, Set[str]] = {}
        self.candidate_homologs: Dict[str, Dict[str, str]] = {}
        for rel in (
            "results/08_homology/homologs_per_TF.tsv",
            "results/09_crispr/other_family_high_assoc/homologs_per_TF.tsv",
        ):
            hp = ROOT / rel
            if hp.exists():
                with open(hp, encoding="utf-8-sig") as fh:
                    for r in csv.DictReader(fh, delimiter="\t"):
                        cand = r["candidate"]
                        fam = r["family"]
                        hl = r["homolog_locus"]
                        self.family_homologs.setdefault(fam, set()).add(hl)
                        self.family_homologs[fam].add(cand)
                        self.candidate_homologs.setdefault(cand, {})[hl] = r["class"]

        # 7) TSS promoter index & splice-junction cache per chromosome
        self.tss_p: Dict[str, List[Tuple[int, str]]] = {}
        self.tss_m: Dict[str, List[Tuple[int, str]]] = {}
        for locus, rows in self.by_locus.items():
            if not rows or not rows[0].exons:
                continue
            t = rows[0]
            tss = t.exons[0][0] if t.strand == "+" else t.exons[-1][1]
            if t.strand == "+":
                self.tss_p.setdefault(t.chrom, []).append((tss, locus))
            else:
                self.tss_m.setdefault(t.chrom, []).append((tss, locus))
        for d in (self.tss_p, self.tss_m):
            for c in d:
                d[c].sort()

    def promoter_gene(self, chrom: str, pos: int) -> str:
        arr = self.tss_p.get(chrom, [])
        if arr:
            i = bisect_left(arr, (pos + 1, ""))
            if i < len(arr) and arr[i][0] - pos <= 2000:
                return arr[i][1]
        arr = self.tss_m.get(chrom, [])
        if arr:
            i = bisect_right(arr, (pos - 1, "\uffff")) - 1
            if i >= 0 and pos - arr[i][0] <= 2000:
                return arr[i][1]
        return ""

    def _is_near_splice(self, host: str, pos: int, tol: int = 5) -> bool:
        for t in self.by_locus.get(host, []):
            ex = t.exons
            if len(ex) <= 1:
                continue
            for idx, (s, e) in enumerate(ex):
                if idx > 0 and abs(pos - s) <= tol:
                    return True
                if idx < len(ex) - 1 and abs(pos - e) <= tol:
                    return True
        return False

    def site_weight(self, chrom: str, pos: int, host: str, region: str,
                    target_family: str) -> Tuple[float, str, str]:
        """Biological consequence weight w_s for a residual off-target site."""
        if not host:
            g = self.promoter_gene(chrom, pos)
            if g:
                host = g
                region = "promoter"
            else:
                region = "intergenic"
        if host and host in self.transposons:
            return REGION_BIO_WEIGHT["transposon"], "transposon", host

        if host and region == "intron" and self._is_near_splice(host, pos, tol=5):
            eff_region = "splice_site"
        else:
            eff_region = region
        rw = REGION_BIO_WEIGHT.get(eff_region, 0.12)

        # Expression / open-chromatin accessibility factor (1.0 .. 2.0)
        cpm = self.expr_cpm.get(host, 0.0)
        ef = 1.0 + min(math.log2(1.0 + cpm) / 8.0, 1.0)
        if host in self.sa_de_genes:
            ef *= 1.25
        if host in self.pathogen_de_genes:
            ef *= 1.25

        # Pathway / functional-family confounding factor
        if host in self.sa_synth_genes:
            pw = 10.0   # catastrophic: hitting an SA biosynthesis target gene!
        elif host in self.family_homologs.get(target_family, ()):
            pw = 2.5    # same-family paralog confounding
        elif host in self.sa_tfs:
            pw = 1.8    # another SA-pathway candidate TF
        else:
            pw = 1.0

        return round(rw * ef * pw, 4), eff_region, host


def compute_vector_offtarget_risk(
    guides: Sequence[dict],
    target_families: Set[str],
    bio_ctx: RiceBioContext,
    cocut_hosts: Set[str],
) -> dict:
    """Compute vector-level union off-target risk across mismatch + bulge sites."""
    primary_fam = next(iter(target_families)) if target_families else ""
    mm_sites: Dict[Tuple[str, int, int, str], List[dict]] = {}
    bulge_sites: Dict[Tuple[str, int, str], List[dict]] = {}

    for g in guides:
        for sk, info in g["mm_risk_sites"].items():
            if info["host"] in cocut_hosts:
                continue
            mm_sites.setdefault(sk, []).append(info)
        for bk, binfo in g.get("bulge_risk_sites", {}).items():
            if binfo["host"] in cocut_hosts:
                continue
            bulge_sites.setdefault(bk, []).append(binfo)

    union_sum = union_cds = union_max = union_cds_max = 0.0
    union_bio = union_bio_max = 0.0
    seed0_sum = sa_gene_cfd = paralog_sum = 0.0
    n_gt02 = 0
    for infos in mm_sites.values():
        p = 1.0
        for info in infos:
            p *= (1.0 - min(info["cfd"], 1.0))
        u = 1.0 - p
        union_sum += u
        union_max = max(union_max, u)
        if any(i["host"] and i["region"] == "CDS" for i in infos):
            union_cds += u
            union_cds_max = max(union_cds_max, u)
        bw = max(i["bio_weight"] for i in infos)
        union_bio += u * bw
        union_bio_max = max(union_bio_max, u * bw)
        if u > 0.2:
            n_gt02 += 1
        if any(i["seed_mm"] == 0 for i in infos):
            seed0_sum += u
        if any(i["bio_host"] in bio_ctx.sa_synth_genes for i in infos):
            sa_gene_cfd = max(sa_gene_cfd, u)
        if any(
            any(i["bio_host"] in bio_ctx.family_homologs.get(f, ()) for f in target_families)
            for i in infos
        ):
            paralog_sum += u

    b_sum = b_cds = b_max = b_bio = 0.0
    b_n_cds = 0
    for infos in bulge_sites.values():
        p = 1.0
        for info in infos:
            p *= (1.0 - min(info["score"], 1.0))
        u = 1.0 - p
        b_sum += u
        b_max = max(b_max, u)
        if any(i["host"] and i["region"] == "CDS" for i in infos):
            b_cds += u
            b_n_cds += 1
        bw = max(i["bio_weight"] for i in infos)
        b_bio += u * bw

    return {
        "union_sum": round(union_sum, 4),
        "union_cds": round(union_cds, 4),
        "union_max": round(union_max, 4),
        "union_cds_max": round(union_cds_max, 4),
        "union_bio": round(union_bio, 4),
        "union_bio_max": round(union_bio_max, 4),
        "n_gt02": n_gt02,
        "seed0_sum": round(seed0_sum, 4),
        "n_sites": len(mm_sites),
        "sa_gene_cfd": round(sa_gene_cfd, 4),
        "paralog_sum": round(paralog_sum, 4),
        "bulge_n_sites": len(bulge_sites),
        "bulge_n_cds": b_n_cds,
        "bulge_union_sum": round(b_sum, 4),
        "bulge_union_cds": round(b_cds, 4),
        "bulge_union_bio": round(b_bio, 4),
        "bulge_max_score": round(b_max, 4),
    }
