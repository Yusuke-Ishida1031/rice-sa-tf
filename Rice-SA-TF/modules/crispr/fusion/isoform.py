# -*- coding: utf-8 -*-
"""Multi-annotation isoform concordance audit for guide cut sites.

Adapted for the vfinal3_revision1 fusion audit layer from aleph31's MVP
(``knockout_bio.RiceIsoformConcordance``, source branch
``aleph31_pro @ df574ca``).  The model cross-validates MSU7 guide cut sites
against independent rice annotation/expression resources:

- RAP-DB 2026-02-05 MSU -> RAP mapping (``RAP-MSU_2026-02-05.txt.gz``)
- RAP-DB 2026-02-05 representative transcript exons (``*.gtf.gz``)
- Ensembl Plants 57 IRGSP-1.0 CDS models (``Oryza_sativa.IRGSP-1.0.57.gff3.gz``)
- PRJDB13649 isoform-level RNA-seq counts (expression-weighted coverage)

This is a read-only audit: it does not alter the canonical MSU7/Pfam-based
selection, but flags guides whose cut sites disagree with independent
annotation models for manual review.
"""
from __future__ import annotations

import gzip
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Set, Tuple

ROOT = Path(__file__).resolve().parents[3]
RAP_MSU_DEFAULT = ROOT / "database" / "annotation" / "rapdb" / "RAP-MSU_2026-02-05.txt.gz"
RAP_GTF_DEFAULT = (
    ROOT / "database" / "annotation" / "rapdb"
    / "IRGSP-1.0_representative_transcript_exon_2026-02-05.gtf.gz"
)
ENSEMBL_GFF3_DEFAULT = (
    ROOT / "database" / "annotation" / "Oryza_sativa.IRGSP-1.0.57.gff3.gz"
)
PRJDB13649_CSV_DEFAULT = (
    ROOT / "database" / "expression" / "PRJDB13649" / "source"
    / "PRJDB13649_transcript_count_matrix.csv"
)


def _norm_chrom(chrom: str) -> str:
    """Normalize rice chromosome identifiers ('Chr09', 'Chr9', '9') -> '9'."""
    c = chrom.strip()
    if c.lower().startswith("chr"):
        c = c[3:]
    c = c.lstrip("0") or c
    return c


class RiceIsoformConcordance:
    """Fast multi-annotation isoform concordance & expression-weighted CDS model.

    Pass ``target_loci`` (MSU locus IDs and/or RAP gene IDs) to filter during
    streaming ingestion for < 1 s startup.
    """

    def __init__(
        self,
        target_loci: Optional[Iterable[str]] = None,
        rap_msu_path: Path = RAP_MSU_DEFAULT,
        rap_gtf_path: Path = RAP_GTF_DEFAULT,
        ensembl_gff3_path: Path = ENSEMBL_GFF3_DEFAULT,
        expr_csv_path: Path = PRJDB13649_CSV_DEFAULT,
    ) -> None:
        self.msu_to_rap: Dict[str, List[str]] = {}
        # rap_gene_id -> {transcript_id: (norm_chrom, [(start, end), ...])}
        self.rap_gtf_exons: Dict[str, Dict[str, Tuple[str, List[Tuple[int, int]]]]] = {}
        self.ens_cds: Dict[str, Dict[str, Tuple[str, List[Tuple[int, int]]]]] = {}
        self.ens_canonical: Dict[str, str] = {}
        self.tx_mean_expr: Dict[str, float] = {}

        want_msu: Optional[Set[str]] = None
        want_rap: Optional[Set[str]] = None
        if target_loci is not None:
            want_msu = set()
            want_rap = set()
            for loc in target_loci:
                loc = str(loc).strip()
                if loc.startswith("LOC_"):
                    want_msu.add(loc.split(".", 1)[0])
                elif loc:
                    want_rap.add(loc.split(".", 1)[0])

        # 1) Load RAP-MSU mapping
        rap_msu_p = Path(rap_msu_path)
        if rap_msu_p.is_file():
            tmp_map: Dict[str, Set[str]] = {}
            with gzip.open(rap_msu_p, "rt", encoding="utf-8") as fh:
                for line in fh:
                    parts = line.rstrip("\n").split("\t")
                    if len(parts) < 2 or parts[1] == "None":
                        continue
                    rap_id = parts[0].strip()
                    for raw_m in parts[1].split(","):
                        msu_loc = raw_m.strip().split(".", 1)[0]
                        if not msu_loc:
                            continue
                        if want_msu is not None and msu_loc not in want_msu and rap_id not in want_rap:
                            continue
                        tmp_map.setdefault(msu_loc, set()).add(rap_id)
            for k, v in tmp_map.items():
                self.msu_to_rap[k] = sorted(v)

        target_raps: Optional[Set[str]] = None
        if want_rap is not None:
            target_raps = set(want_rap)
            for rlist in self.msu_to_rap.values():
                target_raps.update(rlist)

        # 2) Load RAP-DB 2026-02-05 representative transcript exons
        rap_gtf_p = Path(rap_gtf_path)
        if rap_gtf_p.is_file() and (target_raps is None or target_raps):
            with gzip.open(rap_gtf_p, "rt", encoding="utf-8") as fh:
                for line in fh:
                    if "\texon\t" not in line:
                        continue
                    parts = line.split("\t")
                    if len(parts) < 9:
                        continue
                    attr = parts[8]
                    gi = attr.find('gene_id "')
                    if gi < 0:
                        continue
                    ge = attr.find('"', gi + 9)
                    gid = attr[gi + 9:ge]
                    if target_raps is not None and gid not in target_raps:
                        continue
                    ti = attr.find('transcript_id "')
                    if ti < 0:
                        continue
                    te = attr.find('"', ti + 15)
                    tid = attr[ti + 15:te]
                    ch = _norm_chrom(parts[0])
                    s, e = int(parts[3]), int(parts[4])
                    g_dict = self.rap_gtf_exons.setdefault(gid, {})
                    if tid not in g_dict:
                        g_dict[tid] = (ch, [(s, e)])
                    else:
                        g_dict[tid][1].append((s, e))

        # 3) Load Ensembl 57 CDS annotations (filtered strictly to target_raps)
        ens_tx_to_gene: Dict[str, str] = {}
        ens_p = Path(ensembl_gff3_path)
        if ens_p.is_file() and (target_raps is None or target_raps):
            with gzip.open(ens_p, "rt", encoding="utf-8") as fh:
                for line in fh:
                    if not line or line[0] == "#":
                        continue
                    parts = line.split("\t")
                    if len(parts) < 9:
                        continue
                    kind = parts[2]
                    if kind == "mRNA":
                        attr = parts[8]
                        pi = attr.find("Parent=gene:")
                        if pi < 0:
                            continue
                        pe = attr.find(";", pi + 12)
                        gid = attr[pi + 12:pe] if pe >= 0 else attr[pi + 12:].strip()
                        if target_raps is not None and gid not in target_raps:
                            continue
                        ii = attr.find("ID=transcript:")
                        if ii < 0:
                            continue
                        ie = attr.find(";", ii + 14)
                        tid = attr[ii + 14:ie] if ie >= 0 else attr[ii + 14:].strip()
                        ens_tx_to_gene[tid] = gid
                        if "Ensembl_canonical" in attr:
                            self.ens_canonical[gid] = tid
                    elif kind == "CDS":
                        attr = parts[8]
                        pi = attr.find("Parent=transcript:")
                        if pi < 0:
                            continue
                        pe = attr.find(";", pi + 18)
                        tid = attr[pi + 18:pe] if pe >= 0 else attr[pi + 18:].strip()
                        gid = ens_tx_to_gene.get(tid)
                        if gid is None:
                            continue
                        ch = _norm_chrom(parts[0])
                        s, e = int(parts[3]), int(parts[4])
                        g_dict = self.ens_cds.setdefault(gid, {})
                        if tid not in g_dict:
                            g_dict[tid] = (ch, [(s, e)])
                        else:
                            g_dict[tid][1].append((s, e))

        # 4) Load PRJDB13649 isoform-level mean counts for target transcripts
        expr_p = Path(expr_csv_path)
        if expr_p.is_file() and (target_raps is None or ens_tx_to_gene):
            with open(expr_p, encoding="utf-8") as fh:
                fh.readline()  # skip header
                for line in fh:
                    c = line.find(",")
                    if c < 0:
                        continue
                    raw_tid = line[:c].strip()
                    tid = raw_tid[11:] if raw_tid.startswith("transcript:") else raw_tid
                    if target_raps is not None and tid not in ens_tx_to_gene:
                        continue
                    vals = [float(x) for x in line[c + 1:].strip().split(",") if x]
                    if vals:
                        self.tx_mean_expr[tid] = sum(vals) / len(vals)

    def evaluate_cut(self, msu_locus: str, chrom: str, cut_site: int) -> dict:
        """Evaluate RAP-DB 2026 / Ensembl 57 CDS concordance and PRJDB13649
        expression-weighted isoform coverage for a guide cut at ``(chrom, cut_site)``."""
        locus_key = str(msu_locus).split(".", 1)[0]
        rap_ids = self.msu_to_rap.get(locus_key, [])
        if not rap_ids and not locus_key.startswith("LOC_"):
            rap_ids = [locus_key]

        if not rap_ids:
            return {
                "rapdb_id": "",
                "rapdb_cds_concordant": True,
                "ensembl_n_isoforms": 0,
                "ensembl_n_cds_hit": 0,
                "ensembl_constitutive_cds": True,
                "expr_weighted_iso_cov": 1.0,
            }

        n_chr = _norm_chrom(chrom)
        pos = int(cut_site)

        def _rap_rank(rid: str) -> Tuple[float, int, str]:
            ens_txs = self.ens_cds.get(rid, {})
            tot_e = sum(self.tx_mean_expr.get(tid, 0.0) for tid in ens_txs)
            tot_bp = sum(e - s + 1 for (_ch, segs) in ens_txs.values() for s, e in segs)
            return (tot_e, tot_bp, rid)

        primary_rap = max(rap_ids, key=_rap_rank)

        rap_gtf_tx: Dict[str, List[Tuple[int, int]]] = {}
        ens_cds_tx: Dict[str, List[Tuple[int, int]]] = {}
        for rid in rap_ids:
            for tid, (ch, segs) in self.rap_gtf_exons.get(rid, {}).items():
                if ch == n_chr:
                    rap_gtf_tx[tid] = segs
            for tid, (ch, segs) in self.ens_cds.get(rid, {}).items():
                if ch == n_chr:
                    ens_cds_tx[tid] = segs

        ens_n = len(ens_cds_tx)
        hit_cds: Dict[str, bool] = {
            tid: any(s <= pos <= e for s, e in segs)
            for tid, segs in ens_cds_tx.items()
        }
        ens_hit = sum(1 for v in hit_cds.values() if v)
        ens_constitutive = (ens_hit == ens_n) if ens_n > 0 else True

        if ens_n > 0:
            total_w = sum(self.tx_mean_expr.get(tid, 0.0) for tid in ens_cds_tx)
            if total_w > 0.0:
                hit_w = sum(
                    self.tx_mean_expr.get(tid, 0.0)
                    for tid, is_hit in hit_cds.items()
                    if is_hit
                )
                expr_cov = hit_w / total_w
            else:
                expr_cov = ens_hit / ens_n
        else:
            expr_cov = 1.0

        if not rap_gtf_tx and not ens_cds_tx:
            rapdb_concordant = True
        else:
            in_shared_rap_cds = any(
                hit_cds[tid] and any(s <= pos <= e for s, e in rap_gtf_tx[tid])
                for tid in ens_cds_tx
                if tid in rap_gtf_tx
            )
            in_new_rap2026_tx = any(
                any(s <= pos <= e for s, e in segs)
                for tid, segs in rap_gtf_tx.items()
                if tid not in ens_cds_tx
            )
            in_ens_only_cds = (not rap_gtf_tx) and any(hit_cds.values())
            rapdb_concordant = bool(
                in_shared_rap_cds or in_new_rap2026_tx or in_ens_only_cds
            )

        return {
            "rapdb_id": primary_rap,
            "rapdb_cds_concordant": rapdb_concordant,
            "ensembl_n_isoforms": ens_n,
            "ensembl_n_cds_hit": ens_hit,
            "ensembl_constitutive_cds": ens_constitutive,
            "expr_weighted_iso_cov": round(expr_cov, 4),
        }


def audit_guides_isoform(rows, concordance: RiceIsoformConcordance):
    """Attach isoform-concordance fields to canonical formal guide rows."""
    out = []
    for r in rows:
        cut = r.get("cut_site", "")
        chrom = r.get("chrom", "")
        loc = r.get("candidate", "")
        res = concordance.evaluate_cut(loc, chrom, int(cut))
        out.append({
            "candidate": loc,
            "guide_no": r.get("guide_no", ""),
            "protospacer": r.get("protospacer", ""),
            "chrom": chrom,
            "cut_site": cut,
            "candidate_in_domain": r.get("in_domain", ""),
            **{k: (str(v).lower() if isinstance(v, bool) else v)
               for k, v in res.items()},
        })
    return out
