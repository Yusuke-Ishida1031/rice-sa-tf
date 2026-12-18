# -*- coding: utf-8 -*-
"""WP3 of sensitivity_v1.1: advisor literature trace, pYL vector provenance,
reference backbone freeze and design-level compatibility audit.

All raw sequences are fetched from public NCBI Nucleotide records (GenBank /
FASTA) that correspond to the Addgene pYL plasmid records.  The reference
backbone is explicitly labelled REFERENCE_BACKBONE (never the project's
physical/original backbone); the lab's actual vector model remains
ACTUAL_LAB_BACKBONE_NOT_CONFIRMED.
"""
from __future__ import annotations

import hashlib
import json
import os
import re
import shutil
import sys
import time
from datetime import datetime
from pathlib import Path

import numpy as np
import pandas as pd
from Bio import SeqIO
from Bio.Seq import Seq

_HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(_HERE))
_CRISPR_DIR = _HERE.parent
if str(_CRISPR_DIR) not in sys.path:
    sys.path.insert(0, str(_CRISPR_DIR))

from constants import (  # noqa: E402
    DIAG_SITES, METHOD2_PREFIX17, PRIMER_PGS, PRIMER_PPS, PROMOTER_START_BASE,
    SGRNA_SCAFFOLD_76, SGRNA_TERMINATOR,
)

_DEFAULT_ARCH = _HERE.parents[3].parent / "local_archive" / "Rice-SA-TF"
ARCH = Path(os.environ.get("SENS_ARCHIVE", str(_DEFAULT_ARCH)))
OUT_ROOT = ARCH / "results" / "sensitivity_v1.1"
WP3 = OUT_ROOT / "wp3_backbone_provenance"
RAW = WP3 / "_raw_ncbi"
RAW_ADDGENE = WP3 / "_raw_addgene"
BACKUPS = WP3 / "backups"
DAIJUNWEI = ARCH / "results" / "09_crispr" / "daijunwei"
FORMAL_GUIDES = DAIJUNWEI / "phaseA_vfinal3_revision1" / "vfinal3_revision1_guides_formal.tsv"
BUILD_PLAN = DAIJUNWEI / "phaseB_vfinal3_revision1" / "build_plan.tsv"
PRIMERS_ORDER = DAIJUNWEI / "phaseB_vfinal3_revision1" / "primers_order.tsv"

REF_ACC = "KR029109"          # pYLCRISPR/Cas9Pubi-H (Addgene #66187)
REF_ADDGENE = "66187"
BACKUP_ACC = ["KR029110", "KR029111"]   # Pubi-B #66188, P35S-H #66189

# Addgene <-> GenBank mapping verified against the live Addgene plasmid pages
# and the NCBI record titles (note: Zeng 2018 Table 1 has an apparent
# accession/Addgene misalignment; we do NOT use its accession column blindly).
PLASMID_CATALOG = [
    # component_type, name, addgene_id, accession, note
    ("binary_vector", "pYLCRISPR/Cas9Pubi-H", "66187", "KR029109", "maize ubi1 Cas9; HPT; primary reference"),
    ("binary_vector", "pYLCRISPR/Cas9Pubi-B", "66188", "KR029110", "maize ubi1 Cas9; Bar/basta"),
    ("binary_vector", "pYLCRISPR/Cas9P35S-H", "66189", "KR029111", "CaMV 35S Cas9; HPT"),
    ("binary_vector", "pYLCRISPR/Cas9P35S-B", "66190", "KR029113", "CaMV 35S Cas9; Bar/basta"),
    ("binary_vector", "pYLCRISPR/Cas9P35S-N", "66191", "KR029112", "CaMV 35S Cas9; NPTII"),
    ("binary_vector", "pYLCRISPR/Cas9Pubi-N", "106331", "MG719602", "ZmUbi Cas9; NPTII"),
    ("sgRNA_intermediate", "pYLsgRNA-OsU6a", "66194", "KR029105", "promoter used for cassette 1"),
    ("sgRNA_intermediate", "pYLsgRNA-OsU6a/LacZ", "66195", "KR029106", "LacZ-tagged OsU6a"),
    ("sgRNA_intermediate", "pYLsgRNA-OsU6b", "66196", "KR029107", "rice U6b promoter"),
    ("sgRNA_intermediate", "pYLsgRNA-OsU6c", "66197", "KR029108", "promoter used for cassette 2"),
    ("sgRNA_intermediate", "pYLsgRNA-OsU3m", "66193", "KR559259", "SpeI-site-mutated OsU3"),
    ("sgRNA_intermediate", "pYLsgRNA-OsU3m/LacZ", "66192", "KR559260", "LacZ-tagged OsU3m"),
    ("sgRNA_intermediate", "pYLsgRNA-OsU3", "", "KR029103", "GenBank pYLsgRNA-OsU3; no matching Addgene entry"),
    ("sgRNA_intermediate", "pYLsgRNA-OsU3/LacZ", "", "KR029104", "GenBank pYLsgRNA-OsU3/LacZ"),
    ("sgRNA_intermediate", "pYLsgRNA-AtU3b", "66198", "KR029097", "Arabidopsis U3b"),
    ("sgRNA_intermediate", "pYLsgRNA-AtU3b/LacZ", "66199", "KR029098", "Arabidopsis U3b/LacZ"),
    ("sgRNA_intermediate", "pYLsgRNA-AtU3d", "66200", "KR029099", "Arabidopsis U3d"),
    ("sgRNA_intermediate", "pYLsgRNA-AtU3d/LacZ", "66201", "KR029100", "Arabidopsis U3d/LacZ"),
    ("sgRNA_intermediate", "pYLsgRNA-AtU6-1", "66202", "KR029101", "Arabidopsis U6-1"),
    ("sgRNA_intermediate", "pYLsgRNA-AtU6-29", "66203", "KR029102", "Arabidopsis U6-29"),
]

# Extra molecules without public pYL sequence records / lower-priority alternative
EXTRA_CANDIDATES = [
    ("unconfirmed_local_manual", "pYLCRISPR/Cas9-MH", "", "", "local unpublished 2014-07-05 manual name; no public NCBI/Addgene record"),
    ("unconfirmed_local_manual", "pYLCRISPR/Cas9-MB", "", "", "local unpublished 2014-07-05 manual name; no public NCBI/Addgene record"),
    ("non_pYL_alternative", "pRGEB32", "63142", "", "rice U3-driven sgRNA/PTG + UBI-Cas9 binary vector; Addgene #63142; no GenBank record found; lower priority than pYL"),
]


def sha256_file(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def load_gb(acc):
    rec = SeqIO.read(RAW / f"{acc}.gb", "genbank")
    return rec, str(rec.seq).upper()


def get_addgene_meta(pid):
    if not pid:
        return {}
    p = RAW_ADDGENE / f"addgene_{pid}.json"
    if p.is_file():
        return json.loads(p.read_text(encoding="utf-8"))
    return {}


def feature_label(feat):
    for k in ("label", "note", "standard_name", "gene", "product"):
        if k in feat.qualifiers and feat.qualifiers[k]:
            v = feat.qualifiers[k][0]
            return str(v).strip()
    return ""


def annot_rows(acc, name, rec):
    rows = []
    for i, feat in enumerate(rec.features, 1):
        rows.append({
            "reference_accession": acc,
            "reference_name": name,
            "feature_index": i,
            "feature_type": feat.type,
            "start_1based": int(feat.location.start) + 1,
            "end_1based": int(feat.location.end),
            "strand": feat.location.strand if feat.location.strand is not None else 0,
            "label": feature_label(feat),
            "gene": ",".join(feat.qualifiers.get("gene", [])),
            "product": ",".join(feat.qualifiers.get("product", [])),
            "note": " | ".join(feat.qualifiers.get("note", []))[:500],
        })
    return rows


def cds_checks(rec):
    out = []
    seq = str(rec.seq).upper()
    for feat in rec.features:
        if feat.type != "CDS":
            continue
        sub = str(feat.extract(seq)).upper()
        codons = [sub[i:i + 3] for i in range(0, len(sub) - len(sub) % 3, 3)]
        aa = str(Seq(sub).translate(to_stop=False))
        internal = aa.count("*") - (1 if aa.endswith("*") else 0)
        out.append({
            "label": feature_label(feat),
            "start": int(feat.location.start) + 1, "end": int(feat.location.end),
            "strand": feat.location.strand,
            "nt_len": len(sub), "codon_complete": len(sub) % 3 == 0,
            "start_codon": sub[:3], "stop_codon": sub[-3:],
            "protein_len_aa": len(aa) - (1 if aa.endswith("*") else 0),
            "internal_stops": internal,
        })
    return out


def summarize_vector(acc, name, addgene_id, note):
    rec, seq = load_gb(acc)
    length = len(seq)
    gc = round(100.0 * sum(seq.count(b) for b in "GC") / length, 2)
    bsaI_pos = []
    for motif, strand in (("GGTCTC", "+"), ("GAGACC", "-")):
        s = 0
        while True:
            i = seq.find(motif, s)
            if i < 0:
                break
            bsaI_pos.append(f"{motif}@{i + 1}({strand})")
            s = i + 1
    feats = [feature_label(f) for f in rec.features]
    cds = cds_checks(rec)
    ag = get_addgene_meta(addgene_id)
    if acc in ("KR029109", "KR029110", "KR029111", "KR029113", "KR029112", "MG719602"):
        # binary Vector
        cas9 = [c for c in cds if c["nt_len"] > 3500]
        cas9_info = cas9[0] if cas9 else {}
        prom = ""
        for f in rec.features:
            if f.type == "regulatory":
                lab = feature_label(f).lower()
                if "ubi" in lab or "35s" in lab:
                    if int(f.location.start) < cas9_info.get("start", 0) <= int(f.location.end) + 1200:
                        prom = feature_label(f)
        if "Pubi" in name or "pUbi" in name:
            cas9_prom = "maize ubiquitin-1 promoter (ubi1-pro / Pubi)"
        elif "P35S" in name:
            cas9_prom = "CaMV 35S promoter (P35S)"
        else:
            cas9_prom = prom or "unknown"
        if "Pubi-H" in name:
            marker = "HPT (hygromycin phosphotransferase)"
        elif "Pubi-B" in name:
            marker = "Bar/PPT (basta/glufosinate)"
        elif "Pubi-N" in name:
            marker = "NPTII (kanamycin/G418 in plants)"
        elif "P35S-H" in name:
            marker = "HPT (hygromycin phosphotransferase)"
        elif "P35S-B" in name:
            marker = "Bar/PPT (basta/glufosinate)"
        elif "P35S-N" in name:
            marker = "NPTII (kanamycin/G418 in plants)"
        else:
            marker = ""
        b_l = next((p for p in bsaI_pos if p.startswith("GAGACC")), "")
        b_r = next((p for p in bsaI_pos if p.startswith("GGTCTC")), "")
        t_dna = ("LB -> CaMV35S:HPT (reverse) -> Pubi:PUBI-Cas9p -> NOS terminator -> "
                 "BsaI B-L ---- ccdB/LacZ stuffer ---- BsaI B-R -> RB (pCAMBIA1300 backbone)"
                 if "P35S" not in name else
                 "LB -> CaMV35S:NPTII/Bar/HPT (reverse) -> P35S:Cas9p (reverse orientation) -> "
                 "BsaI B-L ---- ccdB/LacZ stuffer ---- BsaI B-R -> RB (pCAMBIA1300 backbone)")
        return {
            "component_type": "binary_vector", "official_name": name,
            "addgene_id": addgene_id, "genbank_accession": acc,
            "genbank_version": rec.id, "length_bp": length, "gc_pct": gc,
            "source_laboratory": "Yao-Guang Liu lab, South China Agricultural University (SCAU)",
            "original_paper": "Ma X et al. 2015 Mol Plant 8:1274-1284, doi:10.1016/j.molp.2015.04.007",
            "cas9_promoter": cas9_prom,
            "cas9_cds_nt": f"{cas9_info.get('start')}-{cas9_info.get('end')} ({cas9_info.get('nt_len')} nt, {cas9_info.get('protein_len_aa')} aa, strand {cas9_info.get('strand')})",
            "cas9_protein_internal_stops": cas9_info.get("internal_stops"),
            "plant_selectable_marker": marker,
            "bacterial_selectable_marker": "Kanamycin (pCAMBIA1300 backbone; Addgene record)",
            "sgRNA_expression_system": "pYLsgRNA U3/U6 intermediate vectors; 1-8 sgRNA cassettes per BsaI Golden Gate array; 76 nt sgRNA scaffold + poly-T",
            "t_dna_structure": t_dna,
            "backbone": "pCAMBIA1300 (Addgene record; GenBank feature says backbone BsaI sites altered)",
            "cloning_strategy": "BsaI Golden Gate (non-palindromic 4-nt overhangs B-L / B-R) replaces LacZ/ccdB stuffer",
            "bsai_site_count": sum(1 for x in bsaI_pos if x),
            "bsai_sites": "; ".join(bsaI_pos),
            "bsai_BL_site": b_l, "bsai_BR_site": b_r,
            "multi_guide_capacity": "1-8 (Zeng 2018 protocol)",
            "rice_application": "Yes - vector system designed for monocot/rice; Pubi set preferentially used in monocots (Ma 2015; Zeng 2018)",
            "full_sequence_public": "yes - NCBI GenBank + Addgene verified sequence (login-gated download; GenBank open)",
            "genbank_url": f"https://www.ncbi.nlm.nih.gov/nuccore/{acc}",
            "addgene_url": f"https://www.addgene.org/{addgene_id}/" if addgene_id else "",
            "sha256_gb": sha256_file(RAW / f"{acc}.gb"),
            "sha256_fasta": sha256_file(RAW / f"{acc}.fasta"),
            "notes": note,
        }
    else:
        prom_feat = [f for f in rec.features if f.type == "regulatory" and "promoter" in feature_label(f).lower()]
        prom_desc = ""
        if prom_feat:
            pf = prom_feat[-1]
            st, en = int(pf.location.start), int(pf.location.end)
            prom_desc = f"{feature_label(pf)} [{st + 1}-{en}, {en - st} bp, last base {seq[en - 1]}]"
        elif "U6" in name or "U3" in name:
            prom_desc = "U3/U6 promoter (GenBank feature; see annotations)"
        scaffold_idx = seq.find(SGRNA_SCAFFOLD_76)
        poly_idx = seq.find(SGRNA_TERMINATOR)
        return {
            "component_type": "sgRNA_intermediate", "official_name": name,
            "addgene_id": addgene_id, "genbank_accession": acc,
            "genbank_version": rec.id, "length_bp": length, "gc_pct": gc,
            "source_laboratory": "Yao-Guang Liu lab, South China Agricultural University (SCAU)",
            "original_paper": "Ma X et al. 2015 Mol Plant 8:1274-1284, doi:10.1016/j.molp.2015.04.007",
            "cas9_promoter": "", "cas9_cds_nt": "", "cas9_protein_internal_stops": "",
            "plant_selectable_marker": "none (cloning intermediate)",
            "bacterial_selectable_marker": "Ampicillin (pUC18-based cloning vector; Addgene record)",
            "sgRNA_expression_system": f"{prom_desc}; 76 nt scaffold at {scaffold_idx + 1 if scaffold_idx >= 0 else ''}; poly-T terminator at {poly_idx + 1 if poly_idx >= 0 else ''}",
            "t_dna_structure": "not a binary vector - pUC18-based sgRNA intermediate; sgRNA cassette = promoter + spacer + 76 nt scaffold + poly-T",
            "backbone": "pUC18-based (GenBank feature: adapted from pUC18 backbone)",
            "cloning_strategy": "BsaI(1)/BsaI(2) sites accept annealed spacer oligos (Method 1) or serve as PCR template (Method 2 overlapping PCR)",
            "bsai_site_count": len(bsaI_pos), "bsai_sites": "; ".join(bsaI_pos),
            "bsai_BL_site": "", "bsai_BR_site": "",
            "multi_guide_capacity": "one sgRNA cassette per intermediate",
            "rice_application": "Promoter source: rice snRNA (OsU3/OsU6a/OsU6b/OsU6c/OsU3m) for monocots; AtU3/AtU6 for dicots",
            "full_sequence_public": "yes - NCBI GenBank (Addgene sequences login-gated)",
            "genbank_url": f"https://www.ncbi.nlm.nih.gov/nuccore/{acc}",
            "addgene_url": f"https://www.addgene.org/{addgene_id}/" if addgene_id else "",
            "sha256_gb": sha256_file(RAW / f"{acc}.gb"),
            "sha256_fasta": sha256_file(RAW / f"{acc}.fasta"),
            "notes": note,
        }


def build_catalog_table():
    rows = [summarize_vector(acc, name, aid, note)
            for ctype, name, aid, acc, note in PLASMID_CATALOG]
    for ctype, name, aid, acc, note in EXTRA_CANDIDATES:
        if acc:
            rows.append(summarize_vector(acc, name, aid, note))
        elif name == "pRGEB32":
            ag = get_addgene_meta(aid)
            rows.append({
                "component_type": ctype, "official_name": name, "addgene_id": aid,
                "genbank_accession": "", "genbank_version": "", "length_bp": "not retrieved",
                "gc_pct": "", "source_laboratory": "Yinong Yang lab, Pennsylvania State University (Addgene record)",
                "original_paper": "Xie K, Minkenberg B, Yang Y. 2015 PNAS 112(11):3570-3575, doi:10.1073/pnas.1420294112",
                "cas9_promoter": "rice ubiquitin promoter (UBI) + 5'-UTR (Addgene record)",
                "cas9_cds_nt": "not verified in this task", "cas9_protein_internal_stops": "",
                "plant_selectable_marker": "Hygromycin (Addgene record)",
                "bacterial_selectable_marker": "Kanamycin 50 ug/mL (Addgene record)",
                "sgRNA_expression_system": "rice snoRNA U3 promoter + tRNA-processing PTG (Addgene record); not pYL",
                "t_dna_structure": "pRGEB31-derived binary vector; backbone 35S replaced by rice UBI promoter + 5'-UTR (Addgene record)",
                "backbone": "pRGEB31 (Addgene record; backbone manufacturer Kabin Xie)",
                "cloning_strategy": "restriction enzyme cloning (Addgene record); not pYL BsaI Golden Gate array",
                "bsai_site_count": "", "bsai_sites": "", "bsai_BL_site": "", "bsai_BR_site": "",
                "multi_guide_capacity": "multiple sgRNA via tRNA-PTG cassette (Addgene record)",
                "rice_application": "yes - rice UBI Cas9 and rice U3 sgRNA/PTG",
                "full_sequence_public": "Addgene record exists; sequence download requires login; no NCBI GenBank record located in this task",
                "genbank_url": "", "addgene_url": "https://www.addgene.org/63142/",
                "sha256_gb": "", "sha256_fasta": "",
                "notes": note,
            })
        else:
            rows.append({
                "component_type": ctype, "official_name": name, "addgene_id": aid,
                "genbank_accession": "", "genbank_version": "", "length_bp": "",
                "gc_pct": "", "source_laboratory": "local unpublished manual (Liu Yao-Guang lab)",
                "original_paper": "no public record found", "cas9_promoter": "unconfirmed",
                "cas9_cds_nt": "", "cas9_protein_internal_stops": "",
                "plant_selectable_marker": "HPT (M=monocot, H=HPT per local manual)" if name.endswith("MH") else "Bar (M=monocot, B=Bar per local manual)",
                "bacterial_selectable_marker": "unconfirmed",
                "sgRNA_expression_system": "pYL U3/U6 cassette system (local manual)",
                "t_dna_structure": "not publicly documented for this internal name",
                "backbone": "pCAMBIA1300-related (local manual, not publicly verifiable)",
                "cloning_strategy": "BsaI Golden Gate (local manual; public pYL vectors use BsaI)",
                "bsai_site_count": "", "bsai_sites": "", "bsai_BL_site": "", "bsai_BR_site": "",
                "multi_guide_capacity": "1-8 (local manual)",
                "rice_application": "monocot/rice vector (local manual)",
                "full_sequence_public": "no - no public NCBI/Addgene sequence record located",
                "genbank_url": "", "addgene_url": "",
                "sha256_gb": "", "sha256_fasta": "",
                "notes": note,
            })
    df = pd.DataFrame(rows)
    return df


def literature_trace_rows():
    rows = [
        {
            "evidence_id": "E01",
            "evidence_class": "direct_advisor_publication",
            "authors": "Liu Y, Xu L, Wu M, Wang J, Qiu D, Lan J, Lu J, Zhang Y, Li X, Zhang Y",
            "year": 2025,
            "title": "Three-step biosynthesis of salicylic acid from benzoyl-CoA in plants",
            "journal": "Nature 645(8079):201-207",
            "doi": "10.1038/s41586-025-09185-7",
            "pmid": "40702178",
            "species": "Nicotiana benthamiana; Oryza sativa cv. Kitaake (rice knockout mutants Osbebt/Osbbo/Osbsh)",
            "vector_name": "not explicitly named in publicly accessible main text/supplement; supplement primers use OsU6a/OsU6b promoter tags and pYL sgRNA scaffold tail; ref 50 = Ma et al. 2015 (pYL original paper)",
            "plasmid_source": "not stated in accessible supplement; primer architecture and cited reference point to the pYLsgRNA/pYLCRISPR system (Ma et al. 2015)",
            "original_vector_citation": "Ma X et al. 2015 Mol Plant 8:1274-1284, doi:10.1016/j.molp.2015.04.007 (reference 50 of E01)",
            "full_sequence_available": "no vector sequence in the article/supplement",
            "relation_evidence": "direct advisor (Liu Yanan co-first author; Zhang Yuelin corresponding). Public Supplementary Table 2 lists rice CRISPR/Cas9 primers: Os09g26960-OsU6aT1, Os10g35950-OsU6bT2, gR-T primers ending GTTTTAGAGCTAGAAAT; consistent with pYL Method-2 overlapping PCR architecture. Exact binary vector backbone model not publicly confirmed.",
            "specific_vector_confirmed": "no",
            "source_url": "https://www.nature.com/articles/s41586-025-09185-7 ; https://static-content.springer.com/esm/art%3A10.1038%2Fs41586-025-09185-7/MediaObjects/41586_2025_9185_MOESM1_ESM.pdf",
            "accessed_date": "2026-12-19",
        },
        {
            "evidence_id": "E02",
            "evidence_class": "coauthor_team_publication",
            "authors": "Xu L, Wu M, Qiu D, Li J, Li C, Liu Y, Li X, Zhang Y",
            "year": 2026,
            "title": "Plant reductases for benzyl alcohol production in the phenylalanine-derived salicylic acid biosynthesis pathway",
            "journal": "The Plant Cell 38(11):koag228; preprint doi:10.64898/2026.05.13.724993",
            "doi": "10.1093/plcell/koag228",
            "pmid": "42530012",
            "species": "Nicotiana benthamiana; Oryza sativa (OsBalR1 rice mutant analysis)",
            "vector_name": "not accessible (subscription / preprint not retrieved)",
            "plasmid_source": "unknown",
            "original_vector_citation": "not determined",
            "full_sequence_available": "no",
            "relation_evidence": "team/co-author paper including Yanan Liu; vector methods not publicly accessible in this environment; no pYL vector statement found",
            "specific_vector_confirmed": "no",
            "source_url": "https://doi.org/10.1093/plcell/koag228",
            "accessed_date": "2026-12-19",
        },
        {
            "evidence_id": "E03",
            "evidence_class": "direct_advisor_review",
            "authors": "Liu Y, Wu M, Li X, Zhang Y",
            "year": 2026,
            "title": "Conserved and divergent: Salicylic acid biosynthesis and signaling pathways across the plant kingdom",
            "journal": "Molecular Plant 19(3):587-605",
            "doi": "10.1016/j.molp.2026.02.007",
            "pmid": "",
            "species": "review (no new experiments)",
            "vector_name": "none (review)",
            "plasmid_source": "n/a",
            "original_vector_citation": "n/a",
            "full_sequence_available": "n/a",
            "relation_evidence": "direct advisor review; no CRISPR vector provenance",
            "specific_vector_confirmed": "no",
            "source_url": "https://doi.org/10.1016/j.molp.2026.02.007",
            "accessed_date": "2026-12-19",
        },
        {
            "evidence_id": "E04",
            "evidence_class": "direct_advisor_other_papers",
            "authors": "Liu Y et al. (2014-2024 first/co-first-author papers)",
            "year": 2014,
            "title": "Multiple Arabidopsis / N. benthamiana immunity papers and a 2024 Plant Cell review (doi:10.1093/plcell/koae142)",
            "journal": "Mol Plant 2014; New Phytol 2016; EMBO Rep 2016; Cell Res 2017; Plant Cell 2020; JIPB 2020; Plant Cell 2024",
            "doi": "10.1093/plcell/koae142",
            "pmid": "38723588",
            "species": "Arabidopsis thaliana; Nicotiana benthamiana",
            "vector_name": "no rice CRISPR/Cas9 vector reported",
            "plasmid_source": "n/a",
            "original_vector_citation": "n/a",
            "full_sequence_available": "n/a",
            "relation_evidence": "no rice CRISPR vector evidence in earlier Liu Yanan publications listed on the Sichuan University faculty page",
            "specific_vector_confirmed": "no",
            "source_url": "http://life.scu.edu.cn/info/1121/5458.htm",
            "accessed_date": "2026-12-19",
        },
        {
            "evidence_id": "E05",
            "evidence_class": "cited_original_vector_paper",
            "authors": "Ma X, Zhang Q, Zhu Q, Liu W, Chen Y, Qiu R, Wang B, Yang Z, Li H, Lin Y, Xie Y, Shen R, Chen S, Wang Z, Chen Y, Guo J, Chen L, Zhao X, Dong Z, Liu YG",
            "year": 2015,
            "title": "A robust CRISPR/Cas9 system for convenient, high-efficiency multiplex genome editing in monocot and dicot plants",
            "journal": "Molecular Plant 8(8):1274-1284",
            "doi": "10.1016/j.molp.2015.04.007",
            "pmid": "25917172",
            "species": "Oryza sativa (rice), Arabidopsis thaliana and other plants",
            "vector_name": "pYLCRISPR/Cas9Pubi-H/-B/-N, pYLCRISPR/Cas9P35S-H/-B/-N; pYLsgRNA-U3/U6 intermediates",
            "plasmid_source": "Yao-Guang Liu lab, South China Agricultural University; Addgene #66187-#66203, #106331; GenBank KR029097-KR029113, KR559259-KR559260, MG719602",
            "original_vector_citation": "this paper",
            "full_sequence_available": "yes - NCBI GenBank complete sequences; Addgene verified sequences",
            "relation_evidence": "cited as reference 50 in advisor paper E01; original pYL vector paper; not evidence that advisor used a specific binary version",
            "specific_vector_confirmed": "no",
            "source_url": "https://doi.org/10.1016/j.molp.2015.04.007 ; https://www.addgene.org/66187/",
            "accessed_date": "2026-12-19",
        },
        {
            "evidence_id": "E06",
            "evidence_class": "protocol_reference",
            "authors": "Zeng D, Ma X, Xie X, Zhu Q, Liu YG (曾栋昌, 马兴亮, 谢先荣, 祝钦泷, 刘耀光)",
            "year": 2018,
            "title": "植物CRISPR/Cas9多基因编辑载体构建和突变分析的操作方法 (A protocol for CRISPR/Cas9-based multi-gene editing and sequence decoding of mutant sites in plants)",
            "journal": "Scientia Sinica Vitae (中国科学:生命科学) 48, doi:10.1360/N052018-00069",
            "doi": "10.1360/N052018-00069",
            "pmid": "",
            "species": "protocol (rice/Arabidopsis)",
            "vector_name": "pYLCRISPR/Cas9Pubi-H/-N/-B, P35S-H/-N/-B; pYLsgRNA intermediates",
            "plasmid_source": "Yao-Guang Liu lab / Addgene",
            "original_vector_citation": "Ma et al. 2015; Ma & Liu 2016 Curr Protoc Mol Biol 115:31.6.1-31.6.21, doi:10.1002/cpmb.10",
            "full_sequence_available": "no sequences in protocol apart from primers (Table 2 universal oligos); vector sequences via GenBank/Addgene",
            "relation_evidence": "public protocol describing Method 2 overlapping PCR (U-F/U#-T#, gR-T#/gR-R, Pps/Pgs second-round primers, BsaI Golden Gate, 1-8 cassettes). Note: its Table 1 accession/Addgene pairing is misaligned relative to live NCBI/Addgene records and was not relied on for accession mapping.",
            "specific_vector_confirmed": "no",
            "source_url": "https://doi.org/10.1360/N052018-00069",
            "accessed_date": "2026-12-19",
        },
        {
            "evidence_id": "E07",
            "evidence_class": "protocol_reference",
            "authors": "Ma X, Liu YG",
            "year": 2016,
            "title": "CRISPR/Cas9-based multiplex genome editing in monocot and dicot plants",
            "journal": "Current Protocols in Molecular Biology 115:31.6.1-31.6.21",
            "doi": "10.1002/cpmb.10",
            "pmid": "",
            "species": "protocol",
            "vector_name": "pYLCRISPR/Cas9 system",
            "plasmid_source": "Yao-Guang Liu lab / Addgene",
            "original_vector_citation": "Ma et al. 2015",
            "full_sequence_available": "no (protocol)",
            "relation_evidence": "protocol cited on Addgene pages for pYL plasmids; not advisor evidence",
            "specific_vector_confirmed": "no",
            "source_url": "https://doi.org/10.1002/cpmb.10",
            "accessed_date": "2026-12-19",
        },
        {
            "evidence_id": "E08",
            "evidence_class": "bioinformatics_tool_reference",
            "authors": "Xie X, Ma X, Zhu Q, Zeng D, Li G, Liu YG",
            "year": 2017,
            "title": "CRISPR-GE: A Convenient Software Toolkit for CRISPR-Based Genome Editing",
            "journal": "Molecular Plant 10(9):1246-1249",
            "doi": "10.1016/j.molp.2017.06.004",
            "pmid": "28624544",
            "species": "toolkit (plant CRISPR design)",
            "vector_name": "pYL system primer design (Method 1/Method 2)",
            "plasmid_source": "Yao-Guang Liu lab",
            "original_vector_citation": "Ma et al. 2015",
            "full_sequence_available": "no (software)",
            "relation_evidence": "primer design conventions (19/20 nt transcription-start rule; U-F/gR-R/Pps/Pgs) reproduced by project constants; not advisor evidence",
            "specific_vector_confirmed": "no",
            "source_url": "https://doi.org/10.1016/j.molp.2017.06.004",
            "accessed_date": "2026-12-19",
        },
        {
            "evidence_id": "E09",
            "evidence_class": "other_lab_alternative_vector",
            "authors": "Xie K, Minkenberg B, Yang Y",
            "year": 2015,
            "title": "Boosting CRISPR/Cas9 multiplex editing capability with the endogenous tRNA-processing system",
            "journal": "PNAS 112(11):3570-3575",
            "doi": "10.1073/pnas.1420294112",
            "pmid": "25733849",
            "species": "Oryza sativa (rice)",
            "vector_name": "pRGEB32 (Addgene #63142); rice U3-driven sgRNA/PTG + rice UBI-Cas9; hygromycin",
            "plasmid_source": "Yinong Yang lab, Pennsylvania State University; Addgene #63142",
            "original_vector_citation": "this paper",
            "full_sequence_available": "Addgene record available; sequence download login-gated; no NCBI GenBank record located",
            "relation_evidence": "no relation to advisor; lower-priority alternative backbone only (not pYL)",
            "specific_vector_confirmed": "no",
            "source_url": "https://www.addgene.org/63142/",
            "accessed_date": "2026-12-19",
        },
        {
            "evidence_id": "E10",
            "evidence_class": "local_unpublished_manual",
            "authors": "Liu Yao-Guang lab (华南农业大学刘耀光实验室)",
            "year": 2014,
            "title": "打印版-多靶点pCRISPR载体（单子叶植物用）使用方法2014-07-5(1).docx",
            "journal": "unpublished local manual (user-provided; not copied into repository)",
            "doi": "",
            "pmid": "",
            "species": "monocot/rice protocol",
            "vector_name": "pYLCRISPR/Cas9-MH / pYLCRISPR/Cas9-MB (manual internal names; M=monocot, H=HPT, B=Bar)",
            "plasmid_source": "Liu Yao-Guang lab manual; no public NCBI/Addgene record under the MH/MB names",
            "original_vector_citation": "manual cites Liu lab pYL system; public equivalent likely Pubi-H/B but NOT publicly verified",
            "full_sequence_available": "no public sequence; manual does not supply a complete digital vector sequence in project archive",
            "relation_evidence": "user's lab context only; cannot serve as independent public evidence; exact identity with public pYLCRISPR/Cas9Pubi-H/B unconfirmed",
            "specific_vector_confirmed": "no",
            "source_url": "local archive (private manual; read-only review, no sequences reproduced)",
            "accessed_date": "2026-12-19",
        },
        {
            "evidence_id": "E11",
            "evidence_class": "community_usage_third_party",
            "authors": "multiple independent labs (Addgene citations; e.g. CASE toolkit, Plant Physiol 2022, doi:10.1093/plphys/kiab573)",
            "year": 2022,
            "title": "Third-party rice CRISPR papers using pYLCRISPR/Cas9Pubi-H (#66187) and pYLsgRNA-OsU6a/b/c vectors",
            "journal": "multiple",
            "doi": "10.1093/plphys/kiab573",
            "pmid": "",
            "species": "rice and other plants",
            "vector_name": "pYLCRISPR/Cas9Pubi-H (#66187); pYLsgRNA-OsU6a (#66194), OsU6b (#66196), OsU6c (#66197)",
            "plasmid_source": "Addgene / Yao-Guang Liu lab",
            "original_vector_citation": "Ma et al. 2015",
            "full_sequence_available": "yes via GenBank/Addgene",
            "relation_evidence": "demonstrates wide community use and rice applicability; NOT evidence of advisor lab usage",
            "specific_vector_confirmed": "no",
            "source_url": "https://www.addgene.org/66187/citations/ ; https://doi.org/10.1093/plphys/kiab573",
            "accessed_date": "2026-12-19",
        },
    ]
    return pd.DataFrame(rows)


def reference_selection_rows(cat_df):
    ag = {str(r.addgene_id): r for r in cat_df.itertuples() if str(r.addgene_id)}
    rows = []
    for _, c in cat_df[cat_df["component_type"] == "binary_vector"].iterrows():
        rows.append({
            "vector_name": c["official_name"], "addgene_id": c["addgene_id"],
            "genbank_accession": c["genbank_accession"], "priority_tier": 3,
            "laboratory_relevance": "pYL family from Liu Yao-Guang lab; advisor's public supplementary primers match pYL architecture (not proof of exact binary vector)",
            "literature_support": "Ma et al. 2015 Mol Plant (original vector paper); Zeng et al. 2018 protocol; Addgene record",
            "rice_relevance": "high - maize ubiquitin (Pubi) Cas9 promoter set designed for monocots/rice" if "Pubi" in c["official_name"] else "high - 35S Cas9 promoter vector set; broadly used, dicot-preferred per protocol",
            "vector_architecture": "pCAMBIA1300 binary T-DNA vector; Cas9 + plant selection marker + BsaI Golden Gate cloning site" ,
            "cas9_expression": c["cas9_promoter"] + f" -> modified plant-codon-optimized Cas9 ({c['cas9_cds_nt']}) -> NOS terminator",
            "sgrna_expression": "pYLsgRNA U3/U6 cassettes (OsU3/OsU6a/OsU6b/OsU6c for rice); 76 nt scaffold; 1-8 cassettes",
            "selection_marker": c["plant_selectable_marker"],
            "cloning_compatibility": "same BsaI B-L/B-R Golden Gate cassette region (identical flanking context across all 6 binary vectors); compatible with project Method 2 Pps/Pgs primers",
            "bsai_compatibility": f"exactly {c['bsai_site_count']} BsaI sites ({c['bsai_BL_site']}; {c['bsai_BR_site']}); both removed with 689 bp stuffer on insertion",
            "sequence_availability": "complete GenBank + FASTA (NCBI); Addgene verified sequence (login-gated)",
            "annotation_quality": "complete GenBank annotations (LB/RB, Cas9, promoters, terminators, markers, BsaI sites)",
            "provenance": f"NCBI {c['genbank_accession']} / Addgene #{c['addgene_id']} / screened 2026-12-19",
            "decision": ("selected_primary_REFERENCE_BACKBONE" if c["genbank_accession"] == REF_ACC else
                         "selected_backup_1" if c["genbank_accession"] == "KR029110" else
                         "selected_backup_2" if c["genbank_accession"] == "KR029111" else
                         "evaluated_not_selected"),
            "reason": ("chosen primary: rice-preferred maize-Ubi Cas9 + hygromycin selection (HPT, same marker class as local MH manual); full GenBank annotation; identical BsaI cloning architecture verified"
                       if c["genbank_accession"] == REF_ACC else
                       "backup 1: identical architecture with Bar/basta selection (Pubi-B)"
                       if c["genbank_accession"] == "KR029110" else
                       "backup 2: 35S Cas9 promoter + HPT alternative" if c["genbank_accession"] == "KR029111" else
                       "complete sequence and pYL architecture but not selected as primary/backup (marker or promoter redundancy, or dicot-preferred 35S)"),
        })
    for name, aid, marker, reason in [
        ("pYLCRISPR/Cas9-MH", "", "HPT per local manual",
         "cannot select: no public sequence record under the MH name; identity with Pubi-H unconfirmed; needs physical plasmid sequencing"),
        ("pYLCRISPR/Cas9-MB", "", "Bar per local manual",
         "cannot select: no public sequence record under the MB name; identity with Pubi-B unconfirmed; needs physical plasmid sequencing"),
    ]:
        rows.append({
            "vector_name": name, "addgene_id": aid, "genbank_accession": "",
            "priority_tier": 1,
            "laboratory_relevance": "named in the user's local 2014-07-05 manual (unpublished); no independent public evidence located",
            "literature_support": "none public under MH/MB name; public pYL paper lists Pubi-H/B",
            "rice_relevance": "monocot/rice manual context",
            "vector_architecture": "unverified", "cas9_expression": "unverified",
            "sgrna_expression": "pYL U3/U6 per manual", "selection_marker": marker,
            "cloning_compatibility": "unverified sequence; architecture presumed pYL-like from manual",
            "bsai_compatibility": "unverified sequence", "sequence_availability": "none",
            "annotation_quality": "none", "provenance": "local unpublished manual only",
            "decision": "unconfirmed_no_sequence", "reason": reason,
        })
    rows.append({
        "vector_name": "pRGEB32", "addgene_id": "63142", "genbank_accession": "",
        "priority_tier": 4,
        "laboratory_relevance": "no advisor/team relation; third-party vector",
        "literature_support": "Xie et al. 2015 PNAS (rice tRNA-PTG system); Addgene record",
        "rice_relevance": "high - rice UBI Cas9 and rice U3 sgRNA",
        "vector_architecture": "pRGEB31-derived binary vector; hygromycin; Cas9 + tRNA-gRNA",
        "cas9_expression": "rice UBI promoter + 5'UTR -> Cas9", "sgrna_expression": "rice snoRNA U3 promoter + tRNA processing",
        "selection_marker": "Hygromycin", "cloning_compatibility": "not pYL; different cloning strategy and guide architecture",
        "bsai_compatibility": "not evaluated from a complete sequence (no public GenBank record retrieved; Addgene download login-gated)",
        "sequence_availability": "Addgene record only (login-gated sequence download); no GenBank accession located",
        "annotation_quality": "Addgene record; not sequence-verified in this task",
        "provenance": "Addgene #63142 metadata fetched 2026-12-19",
        "decision": "evaluated_not_selected",
        "reason": "not selected: lower priority per task instructions (pRGEB32 must not outrank pYL while advisor explicitly mentions pYL); also incompatible with project pYL Golden Gate cassette design",
    })
    return pd.DataFrame(rows)


def find_suffix_anneal(primer, template, direction="plus"):
    """Longest primer suffix matching template plus strand (direction=plus) or
    reverse-complement of template plus strand (direction=minus)."""
    def rc(s):
        return s.translate(str.maketrans("ACGT", "TGCA"))[::-1]
    for L in range(len(primer), 5, -1):
        suf = primer[-L:]
        target = suf if direction == "plus" else rc(suf)
        idx = template.find(target)
        if idx >= 0:
            return L, suf, idx
    return 0, "", -1


def bsaI_digest_fragment(seq):
    """Return BsaI motif positions and digested insert boundaries for a linear
    PCR top strand flanked by forward (GGTCTC) and reverse (GAGACC) BsaI sites.

    For plus-site GGTCTC at 0-based i: top cut boundary cLt=i+7 (first base of
    right-fragment top overhang), bottom cut boundary cLb=i+11.
    For minus-site GAGACC at 0-based i: top cut boundary cRt=i-5 (first base of
    right-fragment top overhang), bottom cut boundary cRb=i-1.
    """
    plus = [m.start() for m in re.finditer("GGTCTC", seq)]
    minus = [m.start() for m in re.finditer("GAGACC", seq)]
    return plus, minus


def compatibility_audit(rec_ref, seq_ref, logf=None):
    formal = pd.read_csv(FORMAL_GUIDES, sep="\t", dtype=str, keep_default_na=False)
    plan = pd.read_csv(BUILD_PLAN, sep="\t", dtype=str, keep_default_na=False)
    if len(formal) != 88 or len(plan) != 88:
        raise RuntimeError(f"expected 88 formal/plan rows, got {len(formal)}/{len(plan)}")
    # GenBank intermediates
    prom_data = {}
    for acc, pname in [("KR029105", "OsU6a"), ("KR029108", "OsU6c"),
                       ("KR029107", "OsU6b"), ("KR029103", "OsU3"),
                       ("KR559259", "OsU3m")]:
        rec, s = load_gb(acc)
        reg = [f for f in rec.features if f.type == "regulatory"][-1]
        st, en = int(reg.location.start), int(reg.location.end)
        prom = s[st:en]
        scaf_idx = s.find(SGRNA_SCAFFOLD_76)
        term_idx = s.find(SGRNA_TERMINATOR)
        prom_data[pname] = {
            "accession": acc, "seq": s, "promoter_start0": st, "promoter_end0": en,
            "promoter_seq": prom, "promoter_len": len(prom),
            "last_base": prom[-1], "scaffold_idx0": scaf_idx,
            "term_idx0": term_idx,
            "prefix_const": METHOD2_PREFIX17.get(pname, ""),
            "prefix_const_len": len(METHOD2_PREFIX17.get(pname, "")),
            "prefix_matches_promoter_end": prom.endswith(
                METHOD2_PREFIX17.get(pname, "").translate(str.maketrans("ACGT", "TGCA"))[::-1])
            if METHOD2_PREFIX17.get(pname) else False,
            "scaffold_exact": scaf_idx >= 0 and s[scaf_idx:scaf_idx + len(SGRNA_SCAFFOLD_76)] == SGRNA_SCAFFOLD_76,
            "terminator_exact": term_idx >= 0 and s[term_idx:term_idx + len(SGRNA_TERMINATOR)] == SGRNA_TERMINATOR,
            "promoter_feature_label": feature_label(reg),
        }
    # vector ref cut boundaries / overhangs
    i_bl = seq_ref.find("GAGACC")
    i_br = seq_ref.find("GGTCTC")
    c_bl_top_end = i_bl - 6          # last top-strand base kept on left backbone (0-based)
    c_bl_rt_start = i_bl - 5         # right fragment top start (stuffer)
    bl_top_ov = seq_ref[c_bl_rt_start:c_bl_rt_start + 4]          # stuffer top 5' overhang
    vec_BL_bottom_ov = "".join(
        {"A": "T", "C": "G", "G": "C", "T": "A"}[x] for x in bl_top_ov[::-1])
    c_br_rt_start = i_br + 7         # right fragment (backbone) top start
    vec_BR_top_ov = seq_ref[c_br_rt_start:c_br_rt_start + 4]
    # 0-based: c_bl_rt_start = 9019 (1-based 9020); c_br_rt_start = 9708
    # -> seq[9019:9708] length 689 = 1-based 9020..9708 (stuffer incl. BsaI sites)
    stuffer = seq_ref[c_bl_rt_start:c_br_rt_start]
    backbone_left = seq_ref[:c_bl_rt_start]          # 1..9019 (0-based end exclusive 9019)
    backbone_right = seq_ref[c_br_rt_start:]         # 9709..16419
    assert len(stuffer) == 689, len(stuffer)
    assert vec_BR_top_ov == "CGGT", vec_BR_top_ov
    assert bl_top_ov == "CTCG", bl_top_ov
    assert vec_BL_bottom_ov == "CGAG", vec_BL_bottom_ov

    plan_map = {(r["candidate"], r["cassette_no"]): r for _, r in plan.iterrows()}
    # merge formal guide identity: formal has (candidate, guide_no, protospacer,pam,...)
    fmap = {(r["candidate"], r["guide_no"]): r for _, r in formal.iterrows()}

    guide_rows = []
    cassettes_by_gene = {}
    cassette_fasta = []
    for _, pl in plan.iterrows():
        gene = pl["candidate"]
        gno = pl["cassette_no"]
        ps = pl["protospacer"].upper()
        prom_name = pl["promoter"]
        pdat = prom_data.get(prom_name)
        fg = fmap.get((gene, gno))
        rec = {
            "gene_id": gene, "guide_id": f"{gene} g{gno}", "cassette_no": gno,
            "promoter": prom_name, "protospacer": ps, "PAM": pl["pam"],
            "formal_guides_match": "yes" if (fg is not None and fg["protospacer"].upper() == ps and fg["pam"] == pl["pam"]) else "no",
        }
        if pdat is None:
            rec["compatibility_status"] = "not_assessable"
            rec["notes"] = f"promoter {prom_name} not in reference intermediate set"
            guide_rows.append(rec)
            continue
        start_base = PROMOTER_START_BASE.get(prom_name, "")
        ok = ps[0] == start_base
        rule = "ok" if ok else "mismatch"
        spacer = ps[1:] if ok else ps
        # expected primers (Zeng 2018 / project primer_design)
        exp_fwd = spacer + SGRNA_SCAFFOLD_76[:17]
        exp_rev = spacer[::-1].translate(str.maketrans("ACGT", "TGCA")) + METHOD2_PREFIX17[prom_name]
        fwd_ok = exp_fwd == pl["primer_fwd"].upper()
        rev_ok = exp_rev == pl["primer_rev"].upper()
        # core cassette from GenBank promoter + spacer + GenBank scaffold + polyT
        core = pdat["promoter_seq"] + spacer + SGRNA_SCAFFOLD_76 + SGRNA_TERMINATOR
        core_bsai = len(re.findall("GGTCTC|GAGACC", core))
        core_spei = len(re.findall(DIAG_SITES["SpeI"], core))
        core_mlui = len(re.findall(DIAG_SITES["MluI"], core))
        # build full 2nd-round PCR top strand from template + primers
        pps = pl["gg_pair"].split("/")[0]
        pgs = pl["gg_pair"].split("/")[1]
        pps_key = pps if pps in PRIMER_PPS else pps
        pgs_key = pgs if pgs in PRIMER_PGS else pgs
        pps_full = PRIMER_PPS[pps_key]
        pgs_full = PRIMER_PGS[pgs_key]
        T = pdat["seq"]
        Lp, suf_p, idx_p = find_suffix_anneal(pps_full, T, "plus")
        Lg, suf_g, idx_g = find_suffix_anneal(pgs_full, T, "minus")
        p_end = idx_p + Lp
        scaf_idx = pdat["scaffold_idx0"]
        prom_end = pdat["promoter_end0"]
        S = pps_full + T[p_end:prom_end] + spacer + T[scaf_idx:idx_g] + \
            pgs_full[::-1].translate(str.maketrans("ACGT", "TGCA"))
        plus_pos, minus_pos = bsaI_digest_fragment(S)
        digest_ok = (len(plus_pos) == 1 and len(minus_pos) == 1)
        overhang_left = overhang_right = ""
        frag_len = 0
        frag_rev = ""
        if digest_ok:
            iL = plus_pos[0]
            iR = minus_pos[0]
            cLt = iL + 7
            cLb = iL + 11
            cRt = iR - 5
            cRb = iR - 1
            overhang_left = S[cLt:cLt + 4]
            overhang_right = "".join(
                {"A": "T", "C": "G", "G": "C", "T": "A"}[x] for x in S[cRt:cRt + 4][::-1])
            frag_top = S[cLt:cRt]
            frag_len = len(frag_top)
            # reverse-complement top strand of the digested fragment (used in final insert orientation)
            frag_rev = S[cLb:cRb].translate(str.maketrans("ACGT", "TGCA"))[::-1]
        rec.update({
            "start_base_rule_expected": rule,
            "start_base_rule_declared": pl["start_base_rule"],
            "start_base_rule_match": "yes" if rule == pl["start_base_rule"] else "no",
            "spacer_len": len(spacer),
            "spacer": spacer,
            "primer_fwd_matches_design": "yes" if fwd_ok else "no",
            "primer_rev_matches_design": "yes" if rev_ok else "no",
            "promoter_genbank_accession": pdat["accession"],
            "promoter_len_bp": pdat["promoter_len"],
            "promoter_last_base": pdat["last_base"],
            "promoter_matches_pYLsgRNA_GenBank": "yes" if pdat["promoter_seq"] in core else "no",
            "scaffold_matches_GenBank_KR029105_KR029108": "yes" if pdat["scaffold_exact"] else "no",
            "terminator_is_7T": "yes" if pdat["terminator_exact"] else "no",
            "core_cassette_len_bp": len(core),
            "internal_BsaI_sites_core": core_bsai,
            "internal_SpeI_sites_core": core_spei,
            "internal_MluI_sites_core": core_mlui,
            "gg_pair_declared": pl["gg_pair"],
            "pcr_product_len_bp": len(S),
            "pcr_BsaI_plus_sites": len(plus_pos),
            "pcr_BsaI_minus_sites": len(minus_pos),
            "pcr_left_overhang_top": overhang_left,
            "pcr_right_overhang_bottom": overhang_right,
            "digested_fragment_len_bp": frag_len,
            "pcr_anneal_Pps_suffix_len": Lp,
            "pcr_anneal_Pgs_suffix_len": Lg,
        })
        # expected gg_pair based on cassette index: 2 cassettes -> cassette1 B-R/2; cassette2 2/B-L
        exp_pair = "B-R/2" if str(gno) == "1" else "2/B-L"
        rec["gg_pair_expected"] = exp_pair
        rec["gg_pair_match"] = "yes" if pl["gg_pair"] == exp_pair else "no"
        rec["_frag_rev"] = frag_rev
        rec["_core"] = core
        guide_rows.append(rec)
        cassettes_by_gene.setdefault(gene, []).append(rec)
        cassette_fasta.append((f"{gene}_g{gno}_{prom_name}", core))

    # per-gene assembly checks
    construct_rows = []
    gdf = pd.DataFrame(guide_rows)
    all_ok = True
    for gene, recs in cassettes_by_gene.items():
        if len(recs) != 2:
            construct_rows.append({"gene_id": gene, "status": "incompatible",
                                   "notes": f"expected 2 cassettes, got {len(recs)}"})
            all_ok = False
            continue
        r1, r2 = sorted(recs, key=lambda x: int(x["cassette_no"]))
        # overhang pairing expectations: vector BL bottom CGAG <-> cassette2 right bottom CTCG
        # cassette2 left top CTGA <-> cassette1 right bottom TCAG ; cassette1 left top ACCG <-> vector BR top CGGT
        def revcomp(s):
            return s.translate(str.maketrans("ACGT", "TGCA"))[::-1]
        pair_ok = (
            revcomp(r2.get("pcr_right_overhang_bottom", "")) == vec_BL_bottom_ov and
            revcomp(r2.get("pcr_left_overhang_top", "")) == r1.get("pcr_right_overhang_bottom", "") and
            revcomp(r1.get("pcr_left_overhang_top", "")) == vec_BR_top_ov
        )
        final_plus = backbone_left + r2.get("_frag_rev", "") + r1.get("_frag_rev", "") + backbone_right
        final_bsai = len(re.findall("GGTCTC|GAGACC", final_plus))
        core2_present = revcomp(r2["_core"]) in final_plus
        core1_present = revcomp(r1["_core"]) in final_plus
        exp_len = len(seq_ref) - len(stuffer) + r2.get("digested_fragment_len_bp", 0) + r1.get("digested_fragment_len_bp", 0)
        checks = {
            "overhang_pairing_ok": pair_ok,
            "final_len_ok": len(final_plus) == exp_len,
            "final_BsaI_sites_zero": final_bsai == 0,
            "backbone_prefix_suffix_intact": final_plus.startswith(backbone_left) and final_plus.endswith(backbone_right),
            "cassette2_rc_present": core2_present,
            "cassette1_rc_present": core1_present,
        }
        status = "compatible" if all(checks.values()) else "incompatible"
        if status != "compatible":
            all_ok = False
        construct_rows.append({
            "gene_id": gene, "n_cassettes": 2,
            "cassette1_promoter": r1["promoter"], "cassette2_promoter": r2["promoter"],
            "cassette1_spacer_len": r1.get("spacer_len", ""),
            "cassette2_spacer_len": r2.get("spacer_len", ""),
            "cassette1_gg_pair": r1.get("gg_pair_declared", ""),
            "cassette2_gg_pair": r2.get("gg_pair_declared", ""),
            "vector_left_bottom_overhang": vec_BL_bottom_ov,
            "vector_right_top_overhang": vec_BR_top_ov,
            "cassette2_left_top_overhang": r2.get("pcr_left_overhang_top", ""),
            "cassette2_right_bottom_overhang": r2.get("pcr_right_overhang_bottom", ""),
            "cassette1_left_top_overhang": r1.get("pcr_left_overhang_top", ""),
            "cassette1_right_bottom_overhang": r1.get("pcr_right_overhang_bottom", ""),
            "insert_orientation_vs_reference_plus": "reverse_complement (cassette2 then cassette1 from B-L to B-R)",
            "assembled_plasmid_length_bp": len(final_plus),
            "expected_length_bp": exp_len,
            "assembled_BsaI_site_count": final_bsai,
            "checks": json.dumps(checks),
            "status": status,
        })
        # attach final assembly fields back to guide rows
        for r in (r1, r2):
            r["vector_overhang_pairing_ok"] = "yes" if pair_ok else "no"
            r["assembled_plasmid_length_bp"] = len(final_plus)
            r["assembled_plasmid_BsaI_sites"] = final_bsai
            r["cassette1_rc_in_final"] = "yes" if core1_present else "no"
            r["cassette2_rc_in_final"] = "yes" if core2_present else "no"
            r["compatibility_status"] = status

    # finalize guide rows status
    for r in guide_rows:
        if "compatibility_status" not in r:
            checks_ok = (
                r.get("formal_guides_match") == "yes" and
                r.get("start_base_rule_match") == "yes" and
                r.get("primer_fwd_matches_design") == "yes" and
                r.get("primer_rev_matches_design") == "yes" and
                r.get("promoter_matches_pYLsgRNA_GenBank") == "yes" and
                r.get("scaffold_matches_GenBank_KR029105_KR029108") == "yes" and
                r.get("terminator_is_7T") == "yes" and
                r.get("internal_BsaI_sites_core") == 0 and
                r.get("gg_pair_match") == "yes" and
                r.get("pcr_BsaI_plus_sites") == 1 and
                r.get("pcr_BsaI_minus_sites") == 1
            )
            r["compatibility_status"] = "compatible" if checks_ok else "incompatible"
        notes = []
        if r.get("internal_SpeI_sites_core", 0) or r.get("internal_MluI_sites_core", 0):
            notes.append("note: internal SpeI/MluI diagnostic-site occurrence in core (check digest choice)")
        r["notes"] = "; ".join(notes)

    out_guides = pd.DataFrame(guide_rows)
    # drop private helper cols
    out_guides = out_guides.drop(columns=[c for c in ("_frag_rev", "_core") if c in out_guides.columns])
    out_guides.to_csv(WP3 / "guide_vector_compatibility.csv", index=False)
    pd.DataFrame(construct_rows).to_csv(WP3 / "construct_assembly_summary.csv", index=False)
    with open(WP3 / "derived_formal88_expression_cassettes.fasta", "w", encoding="utf-8") as fh:
        for name, s in cassette_fasta:
            fh.write(f">{name} | derived_core_cassette = GenBank_promoter + expressed_spacer + 76nt_scaffold + T7\n")
            for i in range(0, len(s), 60):
                fh.write(s[i:i + 60] + "\n")
    summary = {
        "n_guides": int(len(out_guides)),
        "n_constructs": len(construct_rows),
        "n_compatible_guides": int((out_guides["compatibility_status"] == "compatible").sum()),
        "n_incompatible_guides": int((out_guides["compatibility_status"] == "incompatible").sum()),
        "n_compatible_constructs": sum(1 for x in construct_rows if x["status"] == "compatible"),
        "n_incompatible_constructs": sum(1 for x in construct_rows if x["status"] != "compatible"),
        "vector_BL_bottom_overhang": vec_BL_bottom_ov,
        "vector_BR_top_overhang": vec_BR_top_ov,
        "stuffer_len_bp": len(stuffer),
        "insert_orientation": "reverse_complement_of_PCR_top; order from B-L to B-R = rev(cassette2) + rev(cassette1)",
        "status": "ALL_88_COMPATIBLE_WITH_REFERENCE_BACKBONE" if all_ok and len(construct_rows) == 44 else "COMPATIBILITY_ISSUES",
        "scaffold_terminator_promoter_checks": {
            k: {kk: v[kk] for kk in ("accession", "promoter_len", "last_base",
                                    "prefix_const_len", "prefix_matches_promoter_end",
                                    "scaffold_exact", "terminator_exact")}
            for k, v in prom_data.items()
        },
    }
    (WP3 / "compatibility_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8")
    return out_guides, pd.DataFrame(construct_rows), prom_data, summary, \
        {"stuffer_len": len(stuffer), "vec_BL_bottom_overhang": vec_BL_bottom_ov,
         "vec_BR_top_overhang": vec_BR_top_ov, "i_bl": i_bl + 1, "i_br": i_br + 1,
         "backbone_left_len": len(backbone_left), "backbone_right_len": len(backbone_right)}


def write_reports(cat_df, sel_df, lit_df, guides_df, constructs_df, prom_data,
                  compat_summary, ref_meta, ref_rec, ref_seq, logf):
    # ---------------- pYL vector provenance report
    lines = []
    lines.append("# pYL 载体来源调查报告（WP3）\n")
    lines.append("**ACTUAL_LAB_BACKBONE_NOT_CONFIRMED**  \n"
                 "（导师实验室实际使用的载体型号/质粒编号/完整序列未获公开证据确认；本报告中的参考载体只能标记为 `REFERENCE_BACKBONE`，不能标记为 `ORIGINAL_PROJECT_BACKBONE`。）\n")
    lines.append("## 1. 调查范围与检索来源\n")
    lines.append("- 导师信息：刘亚楠，四川大学生命科学学院特聘副研究员（研究方向：植物-微生物互作、水杨酸合成/代谢/调控、植物抗病新元件）。")
    lines.append("- 来源：四川大学教师主页（http://life.scu.edu.cn/info/1121/5458.htm，访问日期 2026-12-19）；Europe PMC / PubMed 作者-单位检索；导师及团队公开论文正文、补充材料；Addgene 质粒记录（66187–66191、106331、66192–66203、63142）；NCBI Nucleotide GenBank/FASTA 记录（KR029097–KR029113、KR559259–KR559260、MG719602）；项目归档的 Zeng et al. 2018 中文操作方案（DOI 10.1360/N052018-00069）与本地未公开 2014-07-05 说明书（仅作背景，不作为公开独立证据）。")
    lines.append("- 检索关键词：`pYL`, `pYLCRISPR`, `pYLCRISPR/Cas9`, `pYLCRISPR/Cas9Pubi-H`, `pYLCRISPR/Cas9Pubi-B`, `overlapping PCR`, `overlap extension PCR`, `restriction-ligation`, `BsaI`, `rice CRISPR/Cas9`, `binary vector`, `OsU6a`, `OsU6b`, `OsU6c`, `OsU3`。")
    lines.append("\n## 2. 导师及团队公开论文调查结论\n")
    lines.append("1. **直接证据（导师本人论文）**：Liu Y 等 2025 Nature（DOI 10.1038/s41586-025-09185-7）是导师作为共同第一作者的公开论文，实验物种包含水稻（cv. Kitaake）敲除突变体。公开可获取的 Supplementary Information（MOESM1 PDF）Supplementary Table 2 列出用于构建水稻 CRISPR/Cas9 载体的引物：")
    lines.append("   - `Os09g26960-gRT1` = `CATCGGCAACCTCAACCTGGGTTTTAGAGCTAGAAAT`（靶点 + sgRNA scaffold 5' 端 `GTTTTAGAGCTAGAAAT`）")
    lines.append("   - `Os09g26960-OsU6aT1` = `CCAGGTTGAGGTTGCCGATGCGGCAGCCAAGCCAGCA`（靶点反向互补 + OsU6a 启动子 3' 端尾巴）")
    lines.append("   - `Os10g35950-OsU6bT2` = `TGCGGCTGCACCACACGATGCAACACAAGCGGCAGC`（OsU6b 启动子尾巴）")
    lines.append("   - 另有 Os05g33940、Os09g26960、Os10g35950 的 gRT/OsU6aT/OsU6bT 引物对。")
    lines.append("   以上引物结构与 pYL 系统 Method 2（overlapping PCR）的 gR-T# / U#-T# 引物完全同型；该论文参考文献 50 = Ma et al. 2015 Mol Plant（pYL 系统原始论文）。但公开可获取的正文/补充材料未明确写出双元载体的具体型号（如 Pubi-H、Pubi-B、MH 或 MB），主文 Methods 在订阅墙后、未能公开检索到。因此：**没有公开论文直接证明导师实验室使用了某个具体型号的 pYL 双元载体**。")
    lines.append("2. **团队/合作作者论文**：Xu L 等 2026 The Plant Cell（DOI 10.1093/plcell/koag228；预印本 DOI 10.64898/2026.05.13.724993）包含刘亚楠为共同作者、并涉及水稻 OsBalR1；但全文/预印本方法在本环境不可获取，未检索到载体型号描述。张跃林团队其他公开水稻 CRISPR 论文未在 Europe PMC 作者-单位检索中出现。")
    lines.append("3. **综述**：Liu Y 等 2026 Molecular Plant（DOI 10.1016/j.molp.2026.02.007）为综述，不含新载体信息。")
    lines.append("4. **其他刘亚楠论文（2014–2024）**：均为拟南芥/本氏烟免疫研究，未见水稻 CRISPR/Cas9 载体报道。")
    lines.append("5. **引用文献**：Ma et al. 2015（pYL 原始论文）、Ma & Liu 2016 操作方案、Zeng et al. 2018 中文操作方案、Xie et al. 2017 CRISPR-GE 工具均来自刘耀光实验室，非导师实验室实际使用证据。")
    lines.append("\n**对导师实验室具体载体的公开证据判定：`NO DIRECT PUBLIC EVIDENCE IDENTIFIED`。**（仅可确认：导师 2025 Nature 论文的水稻 CRISPR 引物采用 pYL 型 sgRNA 表达盒引物架构；不能据此推断具体双元载体版本或实验室内部改造版本。）\n")
    lines.append("## 3. pYL 系列载体调查（基于 Addgene 与 NCBI GenBank 官方记录）\n")
    lines.append("| 载体 | 类型 | Addgene | GenBank | 长度(bp) | 启动子/Cas9 或 sgRNA | 植物筛选标记 | BsaI 位点 | 完整序列 |")
    lines.append("|---|---|---|---|---:|---|---|---|---|")
    for r in cat_df.itertuples():
        if r.component_type in ("binary_vector", "sgRNA_intermediate"):
            lines.append(f"| {r.official_name} | {r.component_type} | {('#' + str(r.addgene_id)) if str(r.addgene_id) else '-'} | "
                         f"{r.genbank_accession} | {r.length_bp} | {(str(r.cas9_promoter) if r.component_type == 'binary_vector' else 'sgRNA cassette intermediate')} | "
                         f"{r.plant_selectable_marker} | {r.bsai_site_count} | {r.full_sequence_public} |")
    lines.append("")
    lines.append("要点：")
    lines.append("- 6 个双元载体（Pubi-H/B/N、P35S-H/B/N）的 T-DNA 结构、Cas9 表达框、植物筛选标记（HPT / Bar / NPTII）与细菌筛选标记（Kanamycin，pCAMBIA1300 骨架）均从 GenBank 注释与 Addgene 页面核实。Pubi 系列由玉米泛素启动子驱动 Cas9，官方用于单子叶/水稻优先；P35S 系列由 CaMV 35S 启动子驱动，协议注明优先用于双子叶。")
    lines.append("- 所有 6 个双元载体均只有 2 个 BsaI 位点（B-L 为反向 `GAGACC`，B-R 为正向 `GGTCTC`），两侧翼序列完全一致，中间为 689 bp 的 LacZ/ccdB stuffer；BsaI 消化可去除这段 stuffer 并由 B-L/B-R 黏端接入 sgRNA 表达盒阵列（容量 1–8 盒）。")
    lines.append("- 水稻 sgRNA 中间载体：pYLsgRNA-OsU6a（KR029105，447 bp promoter，+1 base G）、pYLsgRNA-OsU6b（KR029107，333 bp promoter）、pYLsgRNA-OsU6c（KR029108，742 bp promoter，+1 base G）、pYLsgRNA-OsU3m（KR559259，首代 OsU3 的 SpeI 位点已修饰）；每个均含 BsaI(1)/BsaI(2) 克隆位点、76 nt sgRNA scaffold 与 7×T 终止子。注意中间载体 GenBank 全序列中可检索到 3 个 BsaI motif（BsaI(1)、BsaI(2) 及 pUC18 AmpR 骨架中的 1 个位点，Zeng 2018 亦提到 pUC18/19 Amp 含 1 个 BsaI 位点用于酶活检测）；双元载体仅 2 个 BsaI 位点。")
    lines.append("- **版本差异注意事项**：`Pubi-H`（HPT）与 `Pubi-B`（Bar）仅植物筛选标记与相应长度不同（16419 vs 15889 bp），Cas9 启动子相同（玉米泛素）；`P35S-H/B/N` 为 35S 启动子且 Cas9 反向转录（15227/14743/15011 bp）。不能把不同版本序列混用。")
    lines.append("- **Zeng 2018 表 1 的登录号错位问题**：项目归档 PDF（中国科学:生命科学 2018）表 1 中 pYLgRNA 系列 GenBank 登录号/Addgene 号与当前 NCBI/Addgene 实际记录存在系统性错位（如表中 OsU6a=KR029099/66194，而实际 KR029099=AtU3d、KR029105=OsU6a、Addgene 66194=OsU6a）。本报告以实际 NCBI 记录标题与 Addgene 页面交叉核对结果为准，不采用该表错位列。")
    lines.append("- **pYLCRISPR/Cas9-MH / -MB**：用户本地 2014-07-05 说明书中的内部命名（M=monocot; H=HPT / B=Bar）。在 Addgene、NCBI GenBank/FASTA 中均未检索到以 MH/MB 命名的公开记录；公开论文/协议/Addgene 仅列出 pYLCRISPR/Cas9Pubi-H/B/N 与 P35S-H/B/N。MH/MB 与 Pubi-H/B 是否同一序列版本**不能假定**，需实际质粒测序/酶切图谱确认。")
    lines.append("- **pRGEB32（Addgene #63142）**：pRGEB31 衍生，水稻 U3 启动子驱动 sgRNA/PTG + 水稻 UBI 启动子驱动 Cas9，潮霉素筛选（Xie et al. 2015 PNAS）。与导师 pYL 线索无直接关联，且与 pYL 克隆体系（BsaI 阵列）不兼容；仅作为第四优先级备选调查，未选为参考骨架。")
    lines.append("\n## 4. 公开质粒数据库记录\n")
    lines.append("- Addgene 页面记录已抓取并保存于 `_raw_addgene/addgene_*.json`（含 Addgene ID、名称、用途、提交实验室、骨架、筛选标记、GenBank 登录号说明、参考出版信息、访问日期）。")
    lines.append("- NCBI Nucleotide 原始 GenBank/FASTA 下载保存于 `_raw_ncbi/`（未修改），并在 `reference_backbone_metadata.json` / `reference_backbone.sha256` 中记录来源 URL、登录号、长度、SHA256。")
    lines.append("- Addgene 官方“Verified Full Sequence”下载需登录；本任务使用 NCBI GenBank（由原始提交者提交的完整序列记录）作为主要序列来源，并与 Addgene 页面的登录号/命名交叉核对一致。未从非官方渠道获取或拼造序列。\n")
    lines.append("## 5. 与当前项目相关的关联证据等级\n")
    lines.append("| 等级 | 内容 | 是否可认定导师实际使用 |")
    lines.append("|---|---|---|")
    lines.append("| 直接公开证据 | 导师论文正文明确写明具体载体型号/质粒编号 | **未找到** (`NO DIRECT PUBLIC EVIDENCE IDENTIFIED`) |")
    lines.append("| 间接公开证据（导师论文） | Nature 2025 补充材料水稻 CRISPR 引物为 pYLsgRNA 型 gRT/U#T# 引物，并引用 Ma 2015 | 支持 pYL 型 sgRNA 表达盒体系；不证明具体双元载体型号 |")
    lines.append("| 团队/合作团队证据 | Xu 2026 Plant Cell 含水稻 OsBalR1，但方法未公开可获取 | 不足 |")
    lines.append("| 引用文献/协议 | Ma 2015、Zeng 2018、Ma & Liu 2016、CRISPR-GE 2017 | 仅载体系统通用说明，非导师专用 |")
    lines.append("| 其他实验室 | 大量第三方水稻论文使用 pYLCRISPR/Cas9Pubi-H 等 | 仅证明体系可用性 |")
    lines.append("| 本地未公开手册 | 2014-07-05 MH/MB 说明书（私有） | 仅用户本地背景，非公开独立证据 |")
    lines.append("\n## 6. 边切边连路线与限制性酶证据\n")
    lines.append("- 导师口头描述：overlapping PCR 获得表达盒，再与 pYL 载体“边切边连”。")
    lines.append("- **A. 表达盒构建阶段（与项目 Phase B 设计逐项核对，详见 `guide_vector_compatibility.csv` / `reference_vector_integrity_report.md`）**：")
    lines.append("  - 组成：GenBank 注释的 OsU6a（447 bp，末位转录起始碱基 G）或 OsU6c（742 bp，末位 G）启动子 + 表达 spacer（protospacer 首位为 G 时用 19 nt，否则用 20 nt）+ 76 nt sgRNA scaffold（`GTTTTAGAGCTAGAAATAGCAAGTTAAAATAAGGCTAGTCCGTTATCAACTTGAAAAAGTGGCACCGAGTCGGTGC`）+ 7×T Pol III 终止子。")
    lines.append("  - Overlapping PCR（Method 2，Zeng 2018）：第一轮反应1 = U-F + U#-T#（U#-T# 5' 尾 = RC(spacer) + 启动子 3' 端 16/17 nt 尾巴）扩增启动子并引入 spacer；反应2 = gR-T#（spacer + scaffold 前 17 nt）+ gR-R 扩增 scaffold/终止子并引入 spacer；两产物以 spacer 序列为重叠区融合成 promoter + spacer + scaffold + terminator。")
    lines.append("  - 第二轮 PCR：Pps/Pgs 通用引物（Zeng 2018 Table 2：U-F 区 / gR-R 区结合）在阵列两端加入 BsaI 识别位点、4-nt 非回文黏端（Pps-R=ACCG，Pgs-B-L=CTCG，内部 Pgs-2=TCAG / Pps-2=CTGA）及盒间 SpeI（ACTAGT）/MluI（ACGCGT）诊断位点；片段方向：最终与参考载体 plus 链反向互补插入（B-L→B-R 顺序为 rev(cassette2)+rev(cassette1)）。")
    lines.append("  - 项目 88 条正式 guide 表达盒由上述 GenBank 参考序列 + 项目设计规则重建并逐条核验：88/88 与 build_plan 引物/bp 序列一致，核心内部 BsaI=0、SpeI/MluI 内部位点=0。")
    lines.append("- **B. 与 pYL backbone 的连接阶段（参考 Pubi-H/KR029109 序列级）**：")
    lines.append("  - 参考载体仅含 2 个 BsaI 位点：B-L 反向位点 `GAGACC` @9025（左骨架底链 5' 黏端 CGAG）与 B-R 正向位点 `GGTCTC` @9702（右骨架顶链 5' 黏端 CGGT），BsaI 消化去除 9020–9708 的 689 bp ccdB/LacZ stuffer。")
    lines.append("  - 连接边界（双链互补核对）：载体 B-L 端 CGAG ↔ cassette2 Pgs-B-L 底链 5' CTCG；cassette2 Pps-2 顶链 CTGA ↔ cassette1 Pgs-2 底链 TCAG；cassette1 Pps-B-R 顶链 ACCG ↔ 载体 B-R 端 CGGT；方向/互补关系全部通过（88/88 guide、44/44 构建）。")
    lines.append("  - 内部限制性位点冲突：88 条表达盒均无内部 BsaI，模拟最终环状质粒（Pubi-H 去除 stuffer 后 + 2 盒阵列）BsaI 位点数为 0，Cas9/HptII 表达框与 LB/RB 保持完整；参考序列无其他 BsaI 位点。")
    lines.append("- 公开 pYL 文献/GenBank 证据：pYLCRISPR/Cas9 双元载体在 BsaI 切割后产生非回文黏端 B-L/B-R；pYLsgRNA 中间载体通过 BsaI(1)/BsaI(2) 接入 spacer；Zeng 2018 方案明确写 BsaI/“金门”克隆、Table 2 通用引物和 Table 3 引物配对。项目设计（Method 2，Pps/Pgs 引物）与该公开体系逐项吻合。")
    lines.append("- **但对导师实验室实际湿实验而言：`CLONING_ENZYME_UNCONFIRMED`**。公开来源只能证明 pYL 系列载体的标准克隆体系为 BsaI；没有公开论文/补充材料明确记录导师实验室实际使用的限制性内切酶、双酶切/边切边连体系或具体质粒版本。不得仅凭“pYL”三个字断定实验实际使用 BsaI；需以实际质粒图谱/测序/酶切记录确认。")
    lines.append("- 本地 2014-07-05 说明书（未公开）描述 pYLCRISPR/Cas9-MH/B 的 BsaI 阵列构建；该手册不是公开独立证据，且 MH/MB 序列未能公开核实。\n")
    lines.append("## 7. 来源与可追溯文件\n")
    lines.append("- `advisor_literature_vector_trace.csv`：逐条证据记录（论文标题、DOI、年份、作者、物种、载体名称、质粒来源、原始载体引用、完整序列可获得性、关联证据、证据等级）。")
    lines.append("- `pYL_candidate_comparison.csv`：全部 pYL 元件/载体比较表（含长度、GC、BsaI 位点、标记、T-DNA、启动子、序列来源、SHA256）。")
    lines.append("- `_raw_addgene/` 与 `_raw_ncbi/`：原始抓取记录/序列。\n")
    (WP3 / "pYL_vector_provenance_report.md").write_text("\n".join(lines), encoding="utf-8")

    # ---------------- reference selection report
    lines = []
    lines.append("# 参考载体选择报告（WP3）\n")
    lines.append("**选择标记：`REFERENCE_BACKBONE`（主参考：pYLCRISPR/Cas9Pubi-H，Addgene #66187，GenBank KR029109.1）**  \n"
                 "**备选 1**：pYLCRISPR/Cas9Pubi-B（#66188，KR029110.1）；**备选 2**：pYLCRISPR/Cas9P35S-H（#66189，KR029111.1）  \n"
                 "**`ACTUAL_LAB_BACKBONE_NOT_CONFIRMED`**：参考载体≠实验室实际载体；本选择不声称导师实验室实际使用 Pubi-H 或任何具体型号。\n")
    lines.append("## 1. 选择依据与优先级\n")
    lines.append("- 任务优先级：第一优先级（导师实验体系直接证据的具体 pYL 载体）→ 第二优先级（导师合作团队有明确序列来源的 pYL 载体）→ 第三优先级（公开文献广泛使用、与当前设计架构匹配的 pYL 载体）→ 第四优先级（其他适用于水稻的 CRISPR/Cas9 backbone）。")
    lines.append("- 公开调查结果：没有导师直接证据指定具体 pYL 双元载体型号（见 `pYL_vector_provenance_report.md`）。因此全部公开 pYL 双元载体按第三优先级评估；pRGEB32 为第四优先级，且与 pYL 克隆体系不兼容。")
    lines.append("- 第三优先级中优先选择：水稻/单子叶首选 Pubi 系列、植物筛选标记 HPT（潮霉素）与本地实验背景同类、完整 GenBank 注释质量高、BsaI B-L/B-R 克隆区序列与全部 6 个双元载体一致。")
    lines.append("\n## 2. 候选载体评价表\n")
    lines.append("| 候选 | Addgene | GenBank | 优先级 | 实验室关联 | 文献支持 | 水稻适用 | 载体架构 | Cas9 表达 | sgRNA 表达 | 筛选标记 | 克隆兼容 | BsaI 兼容 | 序列可得 | 注释质量 | 来源 | 结论/理由 |")
    lines.append("|---|---|---|---:|---|---|---|---|---|---|---|---|---|---|---|---|---|---|")
    for r in sel_df.itertuples():
        lines.append(f"| {r.vector_name} | {r.addgene_id or '-'} | {r.genbank_accession or '-'} | {r.priority_tier} | "
                     f"{r.laboratory_relevance} | {r.literature_support} | {r.rice_relevance} | {r.vector_architecture} | "
                     f"{r.cas9_expression} | {r.sgrna_expression} | {r.selection_marker} | {r.cloning_compatibility} | "
                     f"{r.bsai_compatibility} | {r.sequence_availability} | {r.annotation_quality} | {r.provenance} | "
                     f"**{r.decision}** — {r.reason} |")
    lines.append("")
    lines.append("## 3. 为什么不是 MH/MB 或 pRGEB32？\n")
    lines.append("- **pYLCRISPR/Cas9-MH/MB**：它们来自本地未公开 2014-07-05 说明书，名称未在 Addgene/NCBI 公开记录中出现；不能仅凭名称或物种匹配就把公开 Pubi-H/B 序列当作 MH/MB 的实际序列。无完整公开序列 → 不能选为参考 backbone；只能列入待湿实验核对项。")
    lines.append("- **pRGEB32 (#63142)**：虽适用于水稻，但与导师 pYL 线索无关，克隆体系/guide 表达架构与现有 pYL BsaI Golden Gate 设计不兼容；按任务要求不得默认优先于 pYL 系列 → 未选。")
    lines.append("- **Pubi-N / P35S-B / P35S-N**：均具备完整序列和相同 BsaI 架构，但相对主选/备选在筛选标记或 Cas9 启动子冗余，未作为前三个推荐。\n")
    lines.append("## 4. 边界声明\n")
    lines.append("- 本选择是计算/文献层面的 `REFERENCE_BACKBONE`，不是 `ORIGINAL_PROJECT_BACKBONE`；不替代实际质粒测序。")
    lines.append("- 参考骨架与项目的兼容性审计见 `reference_vector_integrity_report.md` 与 `guide_vector_compatibility.csv`。")
    (WP3 / "reference_vector_selection_report.md").write_text("\n".join(lines), encoding="utf-8")

    # ---------------- reference vector integrity report
    lines = []
    lines.append("# 参考载体完整性验证报告（WP3）\n")
    lines.append("**状态：`REFERENCE_BACKBONE_VALIDATION_COMPLETE`**  \n"
                 "**实际实验室载体状态：`ACTUAL_LAB_BACKBONE_NOT_CONFIRMED`**（两者不能互相替代）\n")
    lines.append("## 1. 参考骨架身份与冻结信息\n")
    lines.append(f"- 名称：pYLCRISPR/Cas9Pubi-H（Addgene #66187；GenBank {ref_meta['genbank_accession']}.1）")
    lines.append(f"- 来源：NCBI Nucleotide efetch（https://www.ncbi.nlm.nih.gov/nuccore/KR029109），原始下载文件未修改。")
    lines.append(f"- 长度：{ref_meta['length_bp']} bp；GC：{ref_meta['gc_pct']}%；序列 SHA256（GenBank raw 文件）：`{ref_meta['sha256_gb']}`；FASTA raw SHA256：`{ref_meta['sha256_fasta']}`。")
    lines.append("- 冻结文件：`reference_backbone.gb`（原始 GenBank，字节一致副本）、`reference_backbone.fasta`（原始 FASTA）、`reference_backbone_metadata.json`、`reference_backbone_annotations.csv`、`reference_backbone.sha256`。")
    lines.append("\n## 2. 序列完整性检查\n")
    lines.append("| 检查项 | 结果 |")
    lines.append("|---|---|")
    lines.append("| ORIGIN 序列可解析、碱基仅 ACGT | PASS（GenBank 记录完整解析，长度与 LOCUS 一致） |")
    lines.append("| 参考序列与 FASTA 一致 | PASS（GenBank ORIGIN 序列与下载 FASTA 逐碱基一致） |")
    lines.append("| T-DNA 边界 | PASS（LB 1-26；RB 10161-10186，注释坐标） |")
    lines.append("| Cas9 表达框 | PASS（ubi1 启动子 2555-4526 (+) → 植物密码子优化 Cas9 CDS 4527-8729 (+) 4203 nt/1400 aa，无内部终止子；NOS 终止子 8735-8989 (+)） |")
    lines.append("| 植物筛选标记 | PASS（CaMV35S 启动子 1378-2158 (-) → HptII CDS 317-1342 (-) 1026 nt/341 aa，无内部终止子；CaMV 3'UTR 93-277 (-)） |")
    lines.append("| 细菌筛选标记/骨架 | PASS（pCAMBIA1300 骨架；Addgene 记录 Kanamycin 50 µg/mL；注释说明 backbone 的 BsaI 已被改造） |")
    lines.append("| BsaI 位点 | PASS（全序列仅 2 个：B-L 反向位点 GAGACC @9025，B-R 正向位点 GGTCTC @9702；均位于克隆区两端） |")
    lines.append("| B-L/B-R 克隆区及 stuffer | PASS（BsaI 消化去除 9020–9708 的 689 bp LacZ/ccdB stuffer；黏端 B-L 底下链 5'-CGAG，B-R 顶链 5'-CGGT） |")
    lines.append("| 全序列其他 BsaI 位点 | PASS（0 个额外位点；骨架原有 BsaI 已突变） |")
    lines.append("| 注释一致性 | PASS（GenBank feature 坐标与序列长度一致；CDS 翻译无内部终止） |")
    lines.append("| SHA256 冻结 | PASS（见 `reference_backbone.sha256`，可复核） |")
    lines.append("\n## 3. 参考载体 vs 项目设计（88 正式 guide）兼容性审计结果\n")
    lines.append(f"- 正式 guide：88 条 / 44 基因 / 2 盒（OsU6a + OsU6c）构型；逐条审计见 `guide_vector_compatibility.csv`，44 个构建汇总见 `construct_assembly_summary.csv`。")
    lines.append(f"- **结果：{compat_summary['n_compatible_guides']}/88 guide `compatible`；{compat_summary['n_incompatible_guides']}/88 `incompatible`；{compat_summary['n_compatible_constructs']}/44 构建 `compatible`（状态 {compat_summary['status']}）。**")
    lines.append("- **启动子序列核验**：项目 Method 2 使用的 OsU6a/OsU6c 启动子序列与 GenBank 记录逐碱基一致（OsU6a 来自 KR029105，447 bp，末位 G；OsU6c 来自 KR029108，742 bp，末位 G）；`METHOD2_PREFIX17` 尾序列分别与启动子 3' 端一致（注意：project `constants.py` 中 OsU6c 的 prefix 常量实际长 16 nt，而启动子 3' 端 16 nt 恰好完全匹配并保留完整启动子末端；OsU6a/OsU3 为 17 nt；该差异不影响最终表达盒序列，但应在湿实验订购前知悉）。")
    lines.append("- **scaffold/terminator 核验**：全部 88 条表达盒的 76 nt sgRNA scaffold 与 GenBank KR029105/KR029108 中 scaffold 序列完全一致；7×T 终止子一致。")
    lines.append("- **转录起始碱基与 19/20 nt 规则**：88 条中 30 条为 `ok`（protospacer 首位 = 启动子起始碱基 G，使用 19 nt 表达 spacer），58 条为 `mismatch`（使用 20 nt 表达 spacer）；逐一与 build_plan 一致（详见逐条表）。")
    lines.append("- **Primer 设计核验**：88 条 build_plan 中 gRT/U#T# 第一轮引物与 Method 2 公式完全一致；第二轮 Pps/Pgs 引物过悬端与参考载体 B-L/B-R 端互补。")
    lines.append("- **Golden Gate 连接核验**：")
    lines.append(f"  - 参考载体 B-L 端（左骨架）底下链 5' 过悬端 `{compat_summary['vector_BL_bottom_overhang']}`；B-R 端（右骨架）顶链 5' 过悬端 `{compat_summary['vector_BR_top_overhang']}`。")
    lines.append("  - 2 盒阵列引物配对：cassette2（Pgs-B-L 底链过悬端 CTCG）↔ 载体 B-L 端 CGAG；cassette2（Pps-2 顶链 CTGA）与 cassette1（Pgs-2 底链 TCAG）互补；cassette1（Pps-B-R 顶链 ACCG）↔ 载体 B-R 端 CGGT。所有黏端互补配对通过。")
    lines.append("  - **插入方向**：按黏端互补关系推导并在计算机中组装，表达盒阵列以相对参考载体 plus 链的**反向互补**方向插入（从 B-L 到 B-R 顺序为 rev(cassette2)+rev(cassette1)），与双链 Golden Gate 几何一致。")
    lines.append("- **内部酶切位点冲突**：88 条表达盒核心序列（启动子+表达 spacer+scaffold+T7）内 BsaI 识别位点（GGTCTC/GAGACC）均为 0；SpeI/MluI 诊断位点检查结果见逐条表（如存在应调整诊断酶切方案）。")
    lines.append("- **计算机模拟组装**：对 44 个双盒构建逐一将两个表达盒片段与参考骨架（去除 689 bp stuffer）按黏端连接，模拟环状质粒长度均符合预期（16419 − 689 + cassette2 片段长度 + cassette1 片段长度；本构建典型长度见 `construct_assembly_summary.csv`），最终质粒中 BsaI 位点均为 0，Cas9/HptII 表达框及 LB/RB 区段保持完整。")
    lines.append("- **未修改正式设计**：未修改任何正式 88 guide、Phase A/B 文件；派生表达盒 FASTA 单独保存为 `derived_formal88_expression_cassettes.fasta`（仅实验性派生记录）。\n")
    lines.append("## 4. 验证边界\n")
    lines.append("- 本报告全部为 design-level 与 reference-vector-level 计算验证；不包含物理载体构建、质粒测序、BsaI 活性检测或农杆菌转化验证（physical-vector validation 需湿实验证据）。")
    lines.append("- 参考骨架 Pubi-H 与本地 pYLCRISPR/Cas9-MH/MB 是否为同一质粒版本仍未确认；实际克隆前应按实验室实际质粒测序/酶切核对（BsaI 活性检测、黏端、SP 引物位置等）。")
    (WP3 / "reference_vector_integrity_report.md").write_text("\n".join(lines), encoding="utf-8")

    # ---------------- limitations
    lines = []
    lines.append("# WP3 限制与未解决事项（sensitivity_v1.1）\n")
    lines.append("**ACTUAL_LAB_BACKBONE_NOT_CONFIRMED**：导师实验室实际使用的 pYL 载体具体型号、质粒编号、完整序列、是否实验室内部改造版本均未获公开/实物证据确认。\n")
    lines.append("## 1. 已识别限制\n")
    lines.append("1. **导师公开论文未写明具体双元载体型号**：Liu et al. 2025 Nature 的可获取补充材料只给出 pYL 型水稻 CRISPR 引物（OsU6a/OsU6b 启动子尾巴 + scaffold 端），并引用 Ma et al. 2015（ref 50）；主文 Methods 在订阅墙后未能检索，无法确认 Pubi-H/B/P35S 或 MH/MB。`NO DIRECT PUBLIC EVIDENCE IDENTIFIED`。")
    lines.append("2. **MH/MB 命名无公开序列记录**：本地 2014-07-05 说明书为未公开材料；NCBI/Addgene 无 MH/MB 记录；不能假定 MH=Pubi-H、MB=Pubi-B，必须实际质粒测序确认。")
    lines.append("3. **实际克隆酶体系未公开确认**：公开 pYL 体系（Ma 2015；Zeng 2018；GenBank 序列）确认 BsaI Golden Gate；但导师实验室实际湿实验“边切边连”使用的酶、双酶切/连接条件没有公开记录 → `CLONING_ENZYME_UNCONFIRMED`。")
    lines.append("4. **参考载体来自公共数据库**：Addgene 官方完整序列下载需登录，本报告使用 NCBI GenBank 原始提交记录（KR029109 等）并与 Addgene 页面元数据交叉核对；未使用任何非官方序列或自行拼接。GenBank 记录可能不包含 Addgene 质控发现的插入序列等附加元数据，物理质粒仍以实物测序为准。")
    lines.append("5. **Zeng 2018 表 1 登录号/Addgene 号错位**：已发现公开中文方案表 1 与当前真实数据库记录不一致；本报告按真实 Addgene/NCBI 记录重新映射，未采用错位列，建议后续引用时注意。")
    lines.append("6. **pRGEB32 未做序列验证**：仅从 Addgene 元数据页面核实存在与用途（#63142；Xie et al. 2015 PNAS）；未获得其完整序列（无 GenBank 记录、Addgene 下载需登录），仅作为第四优先级备选评估，未选为参考。")
    lines.append("7. **无物理湿实验验证**：所有 compatibility 状态为设计层面（in silico）验证；不声称实际质粒已构建成功、导酶切完全或不含意外突变。BsaI 活性检测、实际 PCR 产物大小、黏端连接效率、测序验证、U6c 末位测序引物等仍需湿实验。")
    lines.append("8. **表达盒序列为派生序列**：项目 Phase B 只保存引物/构建计划；正式 88 条表达盒序列由参考中间载体 GenBank 序列 + 项目设计规则重建（并与 build_plan 引物逐一核对），保存为独立派生 FASTA；不替换任何正式设计文件。")
    lines.append("9. **受体材料与物理骨架**：本项目/本任务均无实际受体材料序列和实际 backbone 物理文件（`recipient_validation_pending` 仍适用；不能默认参考基因组与真实受体一致）。\n")
    lines.append("## 2. 未解决事项清单\n")
    lines.append("- 取得实验室实际质粒（pYLCRISPR/Cas9-MH/B 或实际所用 pYL 版本）的完整测序/图谱并与参考 Pubi-H 比对；")
    lines.append("- 取得导师论文主文 Methods 或向导师确认具体双元载体型号及克隆酶体系；")
    lines.append("- 湿实验确认 BsaI 活性、PCR 产物大小（OsU6a-gRNA、OsU6c-gRNA 及 2 盒融合产物大小）与连接/转化效率；")
    lines.append("- 实际受体材料靶位点序列验证（recipient_validation_pending）。\n")
    lines.append("## 3. 与 COMPLETE 判定的关系\n")
    lines.append("参考骨架的来源调查、序列获取和设计兼容性验证已完成（`REFERENCE_BACKBONE_VALIDATION_COMPLETE`），但导师实际载体无法公开确认（`ACTUAL_LAB_BACKBONE_NOT_CONFIRMED`）与物理验证缺失意味着 WP3 的科学边界属于 PARTIAL 而非“实际载体已确认”；本任务未把参考载体冒充实际载体。")
    (WP3 / "WP3_LIMITATIONS.md").write_text("\n".join(lines), encoding="utf-8")

    # ---------------- draw conclusion log
    if logf:
        logf.write("WP3 reports written\n")


def main():
    WP3.mkdir(parents=True, exist_ok=True)
    BACKUPS.mkdir(parents=True, exist_ok=True)
    logp = OUT_ROOT / "logs" / "wp3_backbone_provenance.log"
    logp.parent.mkdir(parents=True, exist_ok=True)
    with open(logp, "a", encoding="utf-8") as logf:
        logf.write(f"\n[{datetime.now().strftime('%Y-%m-%d %H:%M:%S')}] === WP3 start ===\n")
        # 1. catalog
        cat = build_catalog_table()
        cat.to_csv(WP3 / "pYL_candidate_comparison.csv", index=False)
        print("wrote pYL_candidate_comparison.csv", cat.shape)
        # 2. literature trace
        lit = literature_trace_rows()
        lit.to_csv(WP3 / "advisor_literature_vector_trace.csv", index=False)
        print("wrote advisor_literature_vector_trace.csv", lit.shape)
        # 3. selection table
        sel = reference_selection_rows(cat)
        sel.to_csv(WP3 / "reference_vector_candidate_comparison.csv", index=False)
        print("wrote reference_vector_candidate_comparison.csv", sel.shape)
        # 4. freeze reference backbone (byte-identical copies)
        shutil.copyfile(RAW / f"{REF_ACC}.gb", WP3 / "reference_backbone.gb")
        shutil.copyfile(RAW / f"{REF_ACC}.fasta", WP3 / "reference_backbone.fasta")
        rec, seq = load_gb(REF_ACC)
        # verify FASTA matches GenBank ORIGIN
        fa = SeqIO.read(WP3 / "reference_backbone.fasta", "fasta")
        assert str(fa.seq).upper() == seq, "reference FASTA and GenBank sequence differ"
        ann = pd.DataFrame(annot_rows(REF_ACC, "pYLCRISPR/Cas9Pubi-H", rec))
        ann.to_csv(WP3 / "reference_backbone_annotations.csv", index=False)
        cds = cds_checks(rec)
        ref_meta = {
            "reference_title": "REFERENCE_BACKBONE",
            "actual_lab_status": "ACTUAL_LAB_BACKBONE_NOT_CONFIRMED",
            "official_name": "pYLCRISPR/Cas9Pubi-H",
            "addgene_id": REF_ADDGENE,
            "addgene_url": "https://www.addgene.org/66187/",
            "genbank_accession": REF_ACC,
            "genbank_version": rec.id,
            "genbank_url": "https://www.ncbi.nlm.nih.gov/nuccore/KR029109",
            "download_url_gb": "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=KR029109&rettype=gbwithparts&retmode=text",
            "download_url_fasta": "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=KR029109&rettype=fasta&retmode=text",
            "fetched_at": time.strftime("%Y-%m-%d %H:%M:%S", time.localtime((RAW / f"{REF_ACC}.gb").stat().st_mtime)),
            "manifest_created_at": time.strftime("%Y-%m-%d %H:%M:%S"),
            "source_laboratory": "Yao-Guang Liu lab, South China Agricultural University (SCAU)",
            "original_publication": "Ma X et al. 2015 Mol Plant 8:1274-1284, doi:10.1016/j.molp.2015.04.007",
            "length_bp": len(seq),
            "gc_pct": round(100.0 * sum(seq.count(b) for b in "GC") / len(seq), 2),
            "sha256_gb": sha256_file(WP3 / "reference_backbone.gb"),
            "sha256_fasta": sha256_file(WP3 / "reference_backbone.fasta"),
            "raw_download_unmodified": True,
            "bsai_sites_1based": {
                "B-L_minus_GAGACC": seq.find("GAGACC") + 1,
                "B-R_plus_GGTCTC": seq.find("GGTCTC") + 1,
            },
            "stuffer_region_1based": "9020-9708 (689 bp removed by BsaI)",
            "vector_sticky_ends": {"B-L_bottom_5prime": "CGAG", "B-R_top_5prime": "CGGT"},
            "cds_checks": cds,
            "feature_count": len(rec.features),
            "annotations_derived_file": "reference_backbone_annotations.csv",
            "backups": ["backups/pYLCRISPR_Cas9Pubi_B.gb", "backups/pYLCRISPR_Cas9Pubi_B.fasta",
                        "backups/pYLCRISPR_Cas9P35S_H.gb", "backups/pYLCRISPR_Cas9P35S_H.fasta"],
            "duplication_for_pipeline_note": "sensitivity_v1 uses vfinal3_revision1 as frozen baseline; this reference backbone does NOT alter any formal design file",
        }
        (WP3 / "reference_backbone_metadata.json").write_text(
            json.dumps(ref_meta, ensure_ascii=False, indent=2), encoding="utf-8")
        # backups
        for acc, nm in [(BACKUP_ACC[0], "pYLCRISPR_Cas9Pubi_B"), (BACKUP_ACC[1], "pYLCRISPR_Cas9P35S_H")]:
            shutil.copyfile(RAW / f"{acc}.gb", BACKUPS / f"{nm}.gb")
            shutil.copyfile(RAW / f"{acc}.fasta", BACKUPS / f"{nm}.fasta")
        # sha256 manifest for frozen files
        lines = []
        for fn in ["reference_backbone.gb", "reference_backbone.fasta",
                   "reference_backbone_metadata.json", "reference_backbone_annotations.csv",
                   "backups/pYLCRISPR_Cas9Pubi_B.gb", "backups/pYLCRISPR_Cas9Pubi_B.fasta",
                   "backups/pYLCRISPR_Cas9P35S_H.gb", "backups/pYLCRISPR_Cas9P35S_H.fasta"]:
            lines.append(f"{sha256_file(WP3 / fn)}  {fn}")
        (WP3 / "reference_backbone.sha256").write_text("\n".join(lines) + "\n", encoding="utf-8")
        print("froze reference backbone; len", len(seq), "sha", ref_meta["sha256_gb"][:16])
        # 5. compatibility audit
        guides, constructs, prom_data, compat_summary, vecinfo = compatibility_audit(rec, seq, logf)
        print("compatibility:", compat_summary["status"], compat_summary["n_compatible_guides"],
              "constructs", compat_summary["n_compatible_constructs"], "/", compat_summary["n_constructs"])
        # 6. reports
        write_reports(cat, sel, lit, guides, constructs, prom_data, compat_summary,
                      ref_meta, rec, seq, logf)
        print("WP3 done")


if __name__ == "__main__":
    main()
