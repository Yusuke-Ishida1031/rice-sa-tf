# -*- coding: utf-8 -*-
"""Shared helpers for the Rice SA-TF sensitivity_v1 analysis (branch sensitivity/v1-bcfd-isoform-pareto).

All formal vfinal3_revision1 outputs are read-only. Every output is written under
<archive>/results/sensitivity_v1/ (never committed to GitHub).
"""
from __future__ import annotations

import csv
import gzip
import hashlib
import json
import os
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

ARCH = Path(os.environ.get(
    "SENS_ARCHIVE",
    str(Path(__file__).resolve().parents[4].parent / "local_archive" / "Rice-SA-TF")))
OUT_ROOT = ARCH / "results" / "sensitivity_v1"
DAIJUNWEI = ARCH / "results" / "09_crispr" / "daijunwei"
FUSION = DAIJUNWEI / "fusion_audit_vfinal3_revision1"
VF3 = DAIJUNWEI / "opt" / "vfinal3_revision1"
VF3_FORMAL = DAIJUNWEI / "phaseA_vfinal3_revision1" / "formal_guides"
VF3_PHASEB = DAIJUNWEI / "phaseB_vfinal3_revision1"

REL_TSV = {
    "slot_status": DAIJUNWEI / "phaseA_vfinal3_revision1" / "vfinal3_revision1_slot_status.tsv",
    "gene_status": DAIJUNWEI / "phaseA_vfinal3_revision1" / "vfinal3_revision1_gene_status.tsv",
    "formal_guides": DAIJUNWEI / "phaseA_vfinal3_revision1" / "vfinal3_revision1_guides_formal.tsv",
    "formal_scored": VF3_FORMAL / "guides_all_scored.tsv.gz",
    "full_pool": VF3 / "guides_all_scored.tsv.gz",
    "bulge_decisions": VF3 / "bulge_gate_decisions.tsv",
    "build_plan": VF3_PHASEB / "build_plan.tsv",
    "primers_order": VF3_PHASEB / "primers_order.tsv",
    "amplicon_primers": VF3_PHASEB / "amplicon_primers.tsv",
    "fusion_bcfd": FUSION / "bcfd_guide_audit.tsv",
    "fusion_iso": FUSION / "isoform_concordance_audit.tsv",
    "fusion_geno": FUSION / "genotyping_qc_details.tsv",
    "fusion_proto": FUSION / "protocol_promoter_compare.tsv",
}
SENS = {
    "bcfd_pool": OUT_ROOT / "experiment_A_bcfd" / "bcfd_pool118.tsv",
    "iso_pool": OUT_ROOT / "experiment_B_isoform" / "isoform_pool118.tsv",
    "iso_all": OUT_ROOT / "experiment_B_isoform" / "isoform_all_candidates.tsv.gz",
}


def read_tsv(p):
    p = Path(p)
    if p.suffix == ".gz":
        with gzip.open(p, "rt", encoding="utf-8") as f:
            return pd.read_csv(f, sep="\t", dtype=str, keep_default_na=False)
    return pd.read_csv(p, sep="\t", dtype=str, keep_default_na=False)


def write_tsv(p, df_or_rows, cols=None):
    p = Path(p)
    p.parent.mkdir(parents=True, exist_ok=True)
    if isinstance(df_or_rows, pd.DataFrame):
        df_or_rows.to_csv(p, sep="\t", index=False)
    else:
        cols = cols or (list(df_or_rows[0].keys()) if df_or_rows else [])
        with open(p, "w", encoding="utf-8", newline="") as f:
            w = csv.DictWriter(f, fieldnames=cols, delimiter="\t", extrasaction="ignore")
            w.writeheader()
            w.writerows(df_or_rows)


def write_json(p, obj):
    p = Path(p)
    p.parent.mkdir(parents=True, exist_ok=True)
    with open(p, "w", encoding="utf-8") as f:
        json.dump(obj, f, ensure_ascii=False, indent=2)


def md5(p):
    return hashlib.md5(Path(p).read_bytes()).hexdigest()


def sha256(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def num(s):
    return pd.to_numeric(s, errors="coerce")


def load_base_pool():
    """118-candidate original hard-gate pool with isoform + bCFD + base fields."""
    pool = read_tsv(SENS["iso_pool"])
    bcfd = read_tsv(SENS["bcfd_pool"])
    # merge bcfd columns (by locus, protospacer); keep pool rows
    bcols = ["locus", "protospacer", "bcfd_max", "bcfd_n_gt06", "bcfd_verdict",
             "bcfd_total_hits", "bcfd_top_chrom", "bcfd_top_strand", "bcfd_top_site",
             "bcfd_top_pam", "bcfd_top_off_protospacer", "bcfd_top_type",
             "bcfd_top_size", "bcfd_top_pos", "bcfd_top_mismatches",
             "bcfd_top_mismatch_desc"]
    b = bcfd[[c for c in bcols if c in bcfd.columns]].copy()
    # dedupe bcfd if any
    b = b.drop_duplicates(subset=["locus", "protospacer"])
    df = pool.merge(b, on=["locus", "protospacer"], how="left", suffixes=("", "_bcfd"))
    # add in_domain / coverage / bad_mark / region_sel / bsai from full pool
    full = read_tsv(REL_TSV["full_pool"])
    base_cols = ["locus", "protospacer", "in_domain", "coverage", "bad_mark",
                 "region_sel", "bsai_n_sites", "bsai_hit", "off_max_cfd_screen_full" ]
    f = full.copy()
    f = f.rename(columns={"off_max_cfd_screen": "off_max_cfd_screen_full"})
    f = f[[c for c in base_cols if c in f.columns]].drop_duplicates(subset=["locus", "protospacer"])
    df = df.merge(f, on=["locus", "protospacer"], how="left")
    # numeric conversions
    for c in ["deepspcas9", "rs2", "off_max_cfd_screen", "off_max_cfd_exact",
              "off_max_cfd_screen_full", "off_n_le4mm", "bulge_max_prob",
              "bulge_max_cds_off", "mit_specificity", "bcfd_max", "bcfd_n_gt06",
              "expr_weighted_iso_cov", "ensembl_n_isoforms", "ensembl_n_cds_hit",
              "guide_start", "guide_end", "cut_site", "pool_sort_rank", "final_guide_no"]:
        if c in df.columns:
            df[c] = pd.to_numeric(df[c], errors="coerce")
    for c in ["rapdb_cds_concordant", "ensembl_constitutive_cds"]:
        df[c] = df[c].astype(str).str.lower().map({"true": True, "false": False})
    df["in_domain_bool"] = df["in_domain"].astype(str).str.lower().eq("yes")
    df["bcfd_fail"] = df["bcfd_max"] > 0.6
    df["bcfd_watch"] = (df["bcfd_max"] >= 0.5) & (df["bcfd_max"] <= 0.6)
    df["bcfd_tier"] = pd.cut(
        df["bcfd_max"],
        bins=[-0.001, 0.4, 0.5, 0.6, 0.7, 10.0],
        labels=["<=0.4", "0.4-0.5", "0.5-0.6", "0.6-0.7", ">0.7"],
    ).astype(str)
    df["selected_bool"] = df["selected"].astype(str).str.lower().eq("yes")
    return df


# ------------------------------------------------------------------
# Minimal annotation feature classifier for biological review (pool)
# ------------------------------------------------------------------
class AnnotationClassifier:
    """Classify cut sites into MSU7 / RAP-DB 2026 / Ensembl 57 CDS/exon/intron/UTR.

    Coordinates are 1-based inclusive; chromosome names normalized.
    """
    def __init__(self, loci):
        self.loci = set(loci)
        self.msu_to_rap = defaultdict(set)
        self.rap_tx = defaultdict(dict)      # rap_gene -> tid -> (chrom, [(s,e) exons])
        self.rap_cds = defaultdict(dict)     # rap_gene -> tid -> [(s,e)] from RAP 2026 annotation if available
        self.ens_tx = defaultdict(dict)      # rap_gene -> tid -> (chrom, exons, cds)
        self.ens_canonical = {}
        self.tx_expr = {}
        self._load()
        self._load_msu_regions()

    @staticmethod
    def _norm_chrom(c):
        c = str(c).strip()
        if c.lower().startswith("chr"):
            c = c[3:]
        return c.lstrip("0") or c

    def _load(self):
        ann = ARCH / "database" / "annotation"
        # RAP-MSU map
        p = ann / "rapdb" / "RAP-MSU_2026-02-05.txt.gz"
        if p.is_file():
            with gzip.open(p, "rt", encoding="utf-8") as f:
                for line in f:
                    parts = line.rstrip("\n").split("\t")
                    if len(parts) < 2 or parts[1] == "None":
                        continue
                    rid = parts[0].strip()
                    for m in parts[1].split(","):
                        loc = m.strip().split(".", 1)[0]
                        if loc in self.loci:
                            self.msu_to_rap[loc].add(rid)
        raps = {r for s in self.msu_to_rap.values() for r in s}
        # RAP-DB GTF exons
        p = ann / "rapdb" / "IRGSP-1.0_representative_transcript_exon_2026-02-05.gtf.gz"
        if p.is_file():
            with gzip.open(p, "rt", encoding="utf-8") as f:
                for line in f:
                    if "\texon\t" not in line:
                        continue
                    parts = line.rstrip("\n").split("\t")
                    if len(parts) < 9:
                        continue
                    attr = parts[8]
                    gi = attr.find('gene_id "')
                    ti = attr.find('transcript_id "')
                    if gi < 0 or ti < 0:
                        continue
                    gid = attr[gi + 9: attr.find('"', gi + 9)]
                    tid = attr[ti + 15: attr.find('"', ti + 15)]
                    if gid not in raps:
                        continue
                    ch = self._norm_chrom(parts[0])
                    self.rap_tx[gid].setdefault(tid, (ch, []))[1].append((int(parts[3]), int(parts[4])))
        # Ensembl 57 GFF3
        p = ann / "Oryza_sativa.IRGSP-1.0.57.gff3.gz"
        if p.is_file():
            ens_tx_to_gene = {}
            with gzip.open(p, "rt", encoding="utf-8") as f:
                for line in f:
                    if not line or line[0] == "#":
                        continue
                    parts = line.rstrip("\n").split("\t")
                    if len(parts) < 9:
                        continue
                    kind = parts[2]
                    attr = parts[8]
                    if kind == "mRNA":
                        pi = attr.find("Parent=gene:")
                        ii = attr.find("ID=transcript:")
                        if pi < 0 or ii < 0:
                            continue
                        pe = attr.find(";", pi + 12)
                        gid = attr[pi + 12:pe] if pe >= 0 else attr[pi + 12:].strip()
                        ie = attr.find(";", ii + 14)
                        tid = attr[ii + 14:ie] if ie >= 0 else attr[ii + 14:].strip()
                        if gid not in raps:
                            continue
                        ens_tx_to_gene[tid] = gid
                        ch = self._norm_chrom(parts[0])
                        self.ens_tx[gid].setdefault(tid, {"chrom": ch, "exons": [], "cds": []})
                        if "Ensembl_canonical" in attr:
                            self.ens_canonical[gid] = tid
                    elif kind in ("CDS", "exon"):
                        pi = attr.find("Parent=transcript:")
                        if pi < 0:
                            continue
                        pe = attr.find(";", pi + 18)
                        tid = attr[pi + 18:pe] if pe >= 0 else attr[pi + 18:].strip()
                        gid = ens_tx_to_gene.get(tid)
                        if gid is None:
                            continue
                        key = "cds" if kind == "CDS" else "exons"
                        self.ens_tx[gid][tid].setdefault(key, []).append((int(parts[3]), int(parts[4])))
        # PRJDB13649 isoform mean expression
        p = ARCH / "database" / "expression" / "PRJDB13649" / "source" / "PRJDB13649_transcript_count_matrix.csv"
        if p.is_file():
            with open(p, encoding="utf-8") as f:
                next(f, None)
                for line in f:
                    c = line.find(",")
                    if c < 0:
                        continue
                    raw = line[:c].strip()
                    tid = raw[11:] if raw.startswith("transcript:") else raw
                    vals = [float(x) for x in line[c + 1:].strip().split(",") if x]
                    if vals:
                        self.tx_expr[tid] = sum(vals) / len(vals)

    def _load_msu_regions(self):
        # MSU region is already in guides_all_scored (region_sel); no extra parse needed
        pass

    @staticmethod
    def _in_intervals(pos, segs):
        return any(s <= pos <= e for s, e in segs)

    def classify(self, locus, chrom, cut_site, msu_region=""):
        pos = int(cut_site)
        nch = self._norm_chrom(chrom)
        raps = self.msu_to_rap.get(locus, set())
        rap_in_exon = False
        rap_in_any = False
        ens_in_cds = False
        ens_in_exon = False
        ens_n = 0
        ens_hits = 0
        ens_tids = []
        major_hit = None
        major_tid = None
        for gid in raps:
            for tid, (ch, segs) in self.rap_tx.get(gid, {}).items():
                if ch == nch:
                    rap_in_any = True
                    if self._in_intervals(pos, segs):
                        rap_in_exon = True
            txd = self.ens_tx.get(gid, {})
            if txd:
                # choose major tx: canonical if available else highest mean expr
                if major_tid is None:
                    cand_tids = list(txd.keys())
                    canonical = self.ens_canonical.get(gid)
                    if canonical in txd:
                        major_tid = canonical
                    else:
                        major_tid = max(cand_tids, key=lambda t: (self.tx_expr.get(t, 0.0), t))
                for tid, rec in txd.items():
                    if rec["chrom"] != nch:
                        continue
                    ens_n += 1
                    cds_hit = self._in_intervals(pos, rec.get("cds", []))
                    exon_hit = cds_hit or self._in_intervals(pos, rec.get("exons", []))
                    if cds_hit:
                        ens_hits += 1
                    if exon_hit:
                        ens_in_exon = True
                    if cds_hit:
                        ens_in_cds = True
                    ens_tids.append((tid, cds_hit, self.tx_expr.get(tid, 0.0)))
                if major_tid in txd:
                    rec = txd[major_tid]
                    if rec["chrom"] == nch:
                        major_hit = self._in_intervals(pos, rec.get("cds", []))
        if ens_n > 0:
            ens_constitutive = (ens_hits == ens_n)
        else:
            ens_constitutive = True
        # RAP region classification (CDS from concordance logic: shared ensembl CDS + rap exon, or new RAP transcript)
        # Instead use ensembl CDS presence in any corresponding transcript as CDS proxy; preserve explicit subclass.
        if rap_in_exon and ens_in_cds:
            rap_region = "CDS_or_exon_concordant"
        elif rap_in_exon and not ens_in_cds:
            rap_region = "exon_nonCDS_or_UTR"
        elif rap_in_any:
            rap_region = "intron_or_intergenic"
        else:
            rap_region = "no_RAP_model_or_other_chrom"
        ens_region = "CDS" if ens_in_cds else ("exon_nonCDS" if ens_in_exon else "nonCDS_or_intronic")
        return {
            "rap_region": rap_region,
            "ens_region": ens_region,
            "ens_n_isoforms": ens_n,
            "ens_n_cds_hit": ens_hits,
            "ens_constitutive_calc": ens_constitutive,
            "major_tx_id": major_tid or "",
            "major_isoform_hit": major_hit,
            "msu_region": msu_region,
        }


# ------------------------------------------------------------------
# Selection helpers
# ------------------------------------------------------------------
def _pair_distance(a, b):
    if str(a.get("chrom", "")) != str(b.get("chrom", "")):
        return 10**9
    return abs(float(a["cut_site"]) - float(b["cut_site"]))


def choose_gene_pair(sub, score_fn, min_spacing=50.0, max_n=2):
    """Choose up to 2 candidates from one gene's eligible rows.

    score_fn(row) returns a tuple sorted descending (higher is better).
    Pair selection maximizes tuple (sum of primary score, min primary score,
    -max cfd, -max bcfd) over all feasible pairs; fallback to best single.
    Returns list of selected row dicts / Series (length 0-2).
    """
    if sub is None or len(sub) == 0:
        return []
    rows = [r for _, r in sub.iterrows()]
    # sort by score desc for determinism
    rows.sort(key=lambda r: score_fn(r), reverse=True)
    if len(rows) == 1:
        return rows[:1]

    def pair_key(pair):
        s0 = score_fn(pair[0])
        s1 = score_fn(pair[1])
        deeps = [float(pair[0].get("deepspcas9", 0) or 0), float(pair[1].get("deepspcas9", 0) or 0)]
        cfds = [float(pair[0].get("off_max_cfd_exact", 0) or 0), float(pair[1].get("off_max_cfd_exact", 0) or 0)]
        bcfds = [float(pair[0].get("bcfd_max", 0) or 0), float(pair[1].get("bcfd_max", 0) or 0)]
        # prefer higher deep, higher min(), lower max cfd, lower max bcfd
        return (sum(deeps), min(deeps), -max(cfds), -max(bcfds),
                float(s0[0]), float(s1[0]))

    best = None
    for i in range(len(rows)):
        for j in range(i + 1, len(rows)):
            if _pair_distance(rows[i], rows[j]) < min_spacing:
                continue
            k = pair_key([rows[i], rows[j]])
            if best is None or k > best[0]:
                best = (k, [rows[i], rows[j]])
    if best is not None:
        return best[1]
    return rows[:1]


def select_all(df, elig_mask=None, score_fn=None, min_spacing=50.0, genes=None):
    """Run per-gene selection on eligible candidates. Returns selected DataFrame with gene_status."""
    if elig_mask is None:
        elig_mask = pd.Series(True, index=df.index)
    if score_fn is None:
        def score_fn(r):
            return (float(r.get("deepspcas9", 0) or 0),
                    -float(r.get("bcfd_max", 0) or 0),
                    -float(r.get("off_max_cfd_exact", 0) or 0))
    if genes is None:
        genes = sorted(df["locus"].unique())
    sel_rows = []
    status = {}
    for g in genes:
        sub = df[(df["locus"] == g) & elig_mask.loc[df.index]]
        chosen = choose_gene_pair(sub, score_fn, min_spacing=min_spacing)
        status[g] = "full" if len(chosen) == 2 else ("partial" if len(chosen) == 1 else "none")
        for slot, r in enumerate(chosen, 1):
            d = r.to_dict()
            d["strategy_guide_no"] = slot
            sel_rows.append(d)
    sel = pd.DataFrame(sel_rows) if sel_rows else df.iloc[0:0].copy()
    return sel, status


def frozen_selected(df):
    """Frozen automated selection in the 118 pool: selected == yes (94 rows, 2/gene)."""
    return df[df["selected_bool"]].copy()


def strategy_summary(sel, status, baseline_df, formal_keys, genes_47, formal_genes):
    """Summarize a strategy selection against frozen baseline (88 formal guides) and pool."""
    sel_keys = set(zip(sel["locus"], sel["protospacer"])) if len(sel) else set()
    formal_sel = sel[sel["locus"].isin(formal_genes)] if len(sel) else sel
    n_by_gene = sel["locus"].value_counts().to_dict() if len(sel) else {}
    # formal guide retention/replacement (compare key-level guides and per-gene slot)
    base_formal = baseline_df[baseline_df["locus"].isin(formal_genes)]
    base_keys = set(zip(base_formal["locus"], base_formal["protospacer"]))
    kept = len(base_keys & sel_keys)
    lost = len(base_keys - sel_keys)
    new_guides = len(sel_keys - base_keys)
    # formal genes with 2 guides in this strategy
    formal_full_genes = sum(1 for g in formal_genes if n_by_gene.get(g, 0) >= 2)
    formal_partial_genes = sum(1 for g in formal_genes if n_by_gene.get(g, 0) == 1)
    formal_none_genes = sum(1 for g in formal_genes if n_by_gene.get(g, 0) == 0)
    def stats(d):
        if len(d) == 0:
            return {}
        return {
            "n_guides": int(len(d)),
            "n_genes": int(d["locus"].nunique()),
            "deep_mean": round(float(d["deepspcas9"].mean()), 3) if "deepspcas9" in d else None,
            "deep_median": round(float(d["deepspcas9"].median()), 3) if "deepspcas9" in d else None,
            "deep_min": round(float(d["deepspcas9"].min()), 3) if "deepspcas9" in d else None,
            "cfd_max": round(float(d["off_max_cfd_exact"].max()), 4) if "off_max_cfd_exact" in d and d["off_max_cfd_exact"].notna().any() else None,
            "cfd_mean": round(float(d["off_max_cfd_exact"].mean()), 4) if "off_max_cfd_exact" in d and d["off_max_cfd_exact"].notna().any() else None,
            "bcfd_max": round(float(d["bcfd_max"].max()), 4) if "bcfd_max" in d and d["bcfd_max"].notna().any() else None,
            "bcfd_mean": round(float(d["bcfd_max"].mean()), 4) if "bcfd_max" in d and d["bcfd_max"].notna().any() else None,
            "expr_cov_mean": round(float(d["expr_weighted_iso_cov"].mean()), 4) if "expr_weighted_iso_cov" in d else None,
            "domain_frac": round(float(d["in_domain_bool"].mean()), 4) if "in_domain_bool" in d and len(d) else None,
            "rapdb_concordant_frac": round(float(d["rapdb_cds_concordant"].mean()), 4) if "rapdb_cds_concordant" in d and len(d) else None,
            "ens_const_frac": round(float(d["ensembl_constitutive_cds"].mean()), 4) if "ensembl_constitutive_cds" in d and len(d) else None,
        }
    return {
        "n_genes_full_47": sum(1 for g in genes_47 if n_by_gene.get(g, 0) >= 2),
        "n_genes_partial_47": sum(1 for g in genes_47 if n_by_gene.get(g, 0) == 1),
        "n_genes_none_47": sum(1 for g in genes_47 if n_by_gene.get(g, 0) == 0),
        "n_guides_47": int(len(sel)),
        "formal_genes_full_44": formal_full_genes,
        "formal_genes_partial_44": formal_partial_genes,
        "formal_genes_none_44": formal_none_genes,
        "formal_genes_all2_44": sum(1 for g in formal_genes if n_by_gene.get(g, 0) >= 2),
        "formal_baseline_guides_kept": kept,
        "formal_baseline_guides_lost": lost,
        "formal_new_guides": new_guides,
        "formal_replacement_rate": round(lost / len(base_keys), 4) if base_keys else None,
        "all47_stats": stats(sel),
        "formal_selected_stats": stats(formal_sel),
    }
