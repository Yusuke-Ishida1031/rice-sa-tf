"""序列工具：反向互补、IUPAC 匹配、序列质量指标。"""
from __future__ import annotations

import re

_PAIRS = {
    "A": "T", "C": "G", "G": "C", "T": "A", "U": "A",
    "R": "Y", "Y": "R", "S": "S", "W": "W", "K": "M", "M": "K",
    "B": "V", "D": "H", "H": "D", "V": "B", "N": "N",
}
_COMPLEMENT = {ord(k): v for k, v in _PAIRS.items()}
_COMPLEMENT.update({ord(k.lower()): v.lower() for k, v in _PAIRS.items()})

IUPAC_SETS = {
    "A": "A", "C": "C", "G": "G", "T": "T",
    "R": "AG", "Y": "CT", "S": "CG", "W": "AT", "K": "GT", "M": "AC",
    "B": "CGT", "D": "AGT", "H": "ACT", "V": "ACG", "N": "ACGT",
}


def revcomp(seq: str) -> str:
    return seq.translate(_COMPLEMENT)[::-1]


def gc_content(seq: str) -> float:
    if not seq:
        return 0.0
    seq = seq.upper()
    return (seq.count("G") + seq.count("C")) / len(seq)


def n_fraction(seq: str) -> float:
    if not seq:
        return 0.0
    return seq.upper().count("N") / len(seq)


def iupac_to_regex(pattern: str) -> re.Pattern:
    """把 IUPAC 简并序列转为正则；允许直接写 [CT] 这类字符类。用于顺式元件扫描。"""
    parts = []
    i = 0
    while i < len(pattern):
        base = pattern[i]
        if base == "[":
            end = pattern.index("]", i)
            parts.append(pattern[i:end + 1])
            i = end + 1
            continue
        if base in IUPAC_SETS:
            chars = IUPAC_SETS[base]
            parts.append(chars if len(chars) == 1 else f"[{chars}]")
        else:
            raise ValueError(f"非法 IUPAC 字符: {base} in {pattern}")
        i += 1
    return re.compile("".join(parts))


def find_iupac(seq: str, pattern: str, both_strands: bool = True) -> list[dict]:
    """返回 1-based 命中位置；负链位置以正链坐标表示。"""
    regex = iupac_to_regex(pattern)
    hits: list[dict] = []
    for match in regex.finditer(seq.upper()):
        hits.append({"start": match.start() + 1, "end": match.end(), "strand": "+", "match": match.group()})
    if both_strands:
        rc = revcomp(seq.upper())
        length = len(seq)
        for match in regex.finditer(rc):
            hits.append(
                {
                    "start": length - match.end() + 1,
                    "end": length - match.start(),
                    "strand": "-",
                    "match": revcomp(match.group()),
                }
            )
    return hits
