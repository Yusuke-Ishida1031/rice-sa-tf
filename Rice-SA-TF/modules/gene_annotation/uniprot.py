"""UniProt 蛋白功能核查（尽力而为，网络不可用时降级为 NA）。"""
from __future__ import annotations

import requests

BASE = "https://rest.uniprot.org/uniprotkb/search"
UA = {"User-Agent": "Rice-SA-TF/0.1 (academic use)"}


def _query(term: str, timeout: int = 30) -> list[dict]:
    params = {
        "query": term,
        "format": "json",
        "size": 3,
        "fields": "accession,protein_name,cc_function,gene_names,xref_rapdb,xref_msu",
    }
    response = requests.get(BASE, params=params, headers=UA, timeout=timeout)
    response.raise_for_status()
    return response.json().get("results", [])


def _summarize(entry: dict) -> dict:
    name = ""
    description = entry.get("proteinDescription", {})
    recommended = description.get("recommendedName", {})
    if recommended:
        name = recommended.get("fullName", {}).get("value", "")
    function = ""
    for comment in entry.get("comments", []):
        if comment.get("commentType") == "FUNCTION":
            texts = comment.get("texts", [])
            if texts:
                function = texts[0].get("value", "")
                break
    return {
        "uniprot_id": entry.get("primaryAccession", ""),
        "uniprot_protein_name": name,
        "uniprot_function": function[:600],
    }


def lookup(candidates: list[str], organism_id: str = "39947") -> dict:
    """按候选 ID 依次尝试检索，返回首个命中。"""
    for cand in candidates:
        if not cand:
            continue
        for term in (f"gene_exact:{cand} AND organism_id:{organism_id}", f"{cand} AND organism_id:{organism_id}"):
            try:
                results = _query(term)
            except Exception as exc:  # noqa: BLE001
                return {"uniprot_id": "NA", "uniprot_protein_name": "NA",
                        "uniprot_function": f"检索失败: {type(exc).__name__}"}
            if results:
                summary = _summarize(results[0])
                summary["uniprot_query"] = term
                return summary
    return {"uniprot_id": "NA", "uniprot_protein_name": "NA",
            "uniprot_function": "NA", "uniprot_query": "no_hit"}
