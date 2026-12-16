"""目标基因的功能证据档案与通路归类（分级为建议，不替代人工判断）。"""
from __future__ import annotations

import re

import pandas as pd

SA_GO = {"GO:0009696", "GO:0009697", "GO:0009751", "GO:0009863"}

PHENYLPROPANOID_KEYWORDS = [
    "cinnamoyl", "cinnamyl", "cinnamate", "cinnamic", "phenylalanine ammonia",
    "4-coumarate", "coumarate", "coa ligase", "coa reductase", "ccr", "cad",
    "thiolase", "3-ketoacyl", "hydroxyacyl", "beta-oxidation", "peroxisomal",
    "benzoate", "benzoyl", "benzyl", "baHD", "acyltransferase", "transferase",
    "cytochrome p450", "hydrolase", "esterase", "amp-binding", "dehydrogenase",
    "methyltransferase", "o-methyltransferase",
]

SA_KEYWORDS = ["salicyl", "salicylic", "isochorismate", "chorismate", "ics1", "pbs3"]

# 策展基因名直接给出的 SA 证据（RAP-DB CGSNL：SA-DEFICIENT GENE 1-4）
SA_CURATED_PATTERN = r"sa[-\s]?deficient"

TF_KEYWORDS = [
    "transcription factor", "wrky", "myb", "bzip", "bhlh", "nac domain",
    "ap2", "erf", "mads", "homeobox", "zinc finger", "tga", "dof",
]


def _hits(text: str, keywords: list[str]) -> list[str]:
    text = (text or "").lower()
    return [kw for kw in keywords if kw in text]


def _whole_word_hits(text: str, keywords: list[str]) -> list[str]:
    """短缩写（erf/tga/dof 等）必须整词匹配，避免 enoylreductase 这类误命中。"""
    text = (text or "").lower()
    hits = []
    for kw in keywords:
        if re.search(rf"(?<![a-z]){re.escape(kw)}(?![a-z])", text):
            hits.append(kw)
    return hits


def classify(annotation: str, note: str, go_terms: list[str], interpro_desc: list[str],
             pfam_names: list[str], curated_names: list[str] | None = None) -> dict:
    """生成功能证据档案；分类只是建议，需人工复核。"""
    text = " ".join(filter(None, [annotation, note, " ".join(interpro_desc), " ".join(pfam_names),
                                  " ".join(curated_names or [])])).lower()
    curated = [n for n in (curated_names or []) if n and re.search(SA_CURATED_PATTERN, n, re.IGNORECASE)]
    sa_go_hits = [g for g in go_terms if g in SA_GO]
    sa_kw = _hits(text, SA_KEYWORDS)
    pp_kw = _hits(text, PHENYLPROPANOID_KEYWORDS)
    tf_kw = _whole_word_hits(text, TF_KEYWORDS)

    if curated:
        role = "SA pathway (curated genetic evidence)"
        reason = f"RAP-DB/CGSNL 策展基因名直接提示 SA 缺陷表型: {', '.join(curated)}"
        level = "strong"
    elif sa_go_hits or sa_kw:
        role = "Direct biosynthesis"
        reason = f"SA 相关证据: GO={sa_go_hits or 'NA'}; 关键词={sa_kw or 'NA'}"
        level = "strong" if sa_go_hits else "moderate"
    elif pp_kw:
        role = "Associated metabolism"
        reason = f"苯丙烷/苯甲酸相关关键词: {', '.join(pp_kw[:6])}"
        level = "moderate"
    else:
        role = "Uncertain"
        reason = "未检索到 SA 或苯丙烷通路直接证据"
        level = "weak"

    return {
        "pathway_role": role,
        "role_reason": reason,
        "evidence_level": level,
        "sa_curated_names": ";".join(curated),
        "sa_go_terms": ";".join(sa_go_hits),
        "sa_keywords": ";".join(sa_kw),
        "phenylpropanoid_keywords": ";".join(pp_kw[:10]),
        "is_transcription_factor": bool(tf_kw),
        "tf_keywords": ";".join(tf_kw),
        "manual_review_required": True,
    }


def build_function_profile(gene_id: str, annotation: str, note: str, go_df: pd.DataFrame,
                           interpro_df: pd.DataFrame, pfam_df: pd.DataFrame,
                           transcript_prefix: str, curated_names: list[str] | None = None) -> dict:
    prefix = re.escape(transcript_prefix)
    go_sub = go_df[go_df["transcript_id"].str.startswith(transcript_prefix)] if not go_df.empty else go_df
    ipr_sub = interpro_df[interpro_df["model"].str.startswith(transcript_prefix)] if not interpro_df.empty else interpro_df
    pfam_sub = pfam_df[pfam_df["model"].str.startswith(transcript_prefix)] if not pfam_df.empty else pfam_df

    go_terms = go_sub["go_id"].dropna().unique().tolist() if not go_sub.empty else []
    go_names = go_sub["go_term"].dropna().unique().tolist() if not go_sub.empty else []
    ipr_desc = ipr_sub["ipr_desc"].dropna().unique().tolist() if not ipr_sub.empty else []
    pfam_names = pfam_sub["hmm_name"].dropna().unique().tolist() if not pfam_sub.empty else []

    profile = classify(annotation, note, go_terms, ipr_desc, pfam_names, curated_names)
    profile.update(
        {
            "gene_id": gene_id,
            "msu_annotation": annotation,
            "msu_note": note,
            "go_count": len(go_terms),
            "go_terms": ";".join(go_terms[:40]),
            "go_names": ";".join(go_names[:40]),
            "interpro_domains": ";".join(ipr_desc[:20]),
            "pfam_domains": ";".join(pfam_names[:20]),
        }
    )
    return profile
