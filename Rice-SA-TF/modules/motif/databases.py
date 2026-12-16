"""Motif 数据库与水稻 TF 家族成员表。"""
from __future__ import annotations

import re
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import pandas as pd
import requests

API = "https://jaspar.genereg.net/api/v1/matrix/{mid}/"
UA = {"User-Agent": "Rice-SA-TF/0.1 (academic use)"}

FAMILY_PATTERNS = {
    "WRKY": r"WRKY",
    "MYB": r"MYB|R2R3",
    "bZIP": r"bZIP|basic leucine zipper",
    "bHLH": r"bHLH|helix-loop-helix",
    "AP2/ERF": r"\bAP2\b|ERF(?![A-Za-z])|EREBP",
    "NAC": r"\bNAC(?![a-z])",
    "TGA": r"\bTGA(?![A-Za-z])",
    "Dof": r"\bDof",
    "GATA": r"GATA",
    "MADS": r"MADS",
    "HSF": r"heat shock factor|\bHSF",
    "GRAS": r"GRAS",
    "ARF": r"auxin response factor|\bARF",
    "TCP": r"\bTCP",
    "SBP": r"\bSBP|\bSPL",
    "C2H2": r"C2H2|zinc finger",
    "NF-Y": r"NF-Y|CCAAT-binding",
    "HD-ZIP": r"HD-ZIP|homeobox",
    "Trihelix": r"Trihelix|\bGT-",
}

_ALIASES = {
    "dof": "Dof", "wrky": "WRKY", "myb": "MYB", "myb-related": "MYB", "bzip": "bZIP",
    "bhlh": "bHLH", "ap2": "AP2/ERF", "erf": "AP2/ERF", "ap2/erf": "AP2/ERF",
    "erf/dreb": "AP2/ERF", "dreb": "AP2/ERF",
    "nac": "NAC", "tga": "TGA", "gata": "GATA", "mads": "MADS", "hsf": "HSF",
    "gras": "GRAS", "arf": "ARF", "tcp": "TCP", "sbp": "SBP", "c2h2": "C2H2",
    "nf-y": "NF-Y", "hd-zip": "Homeobox", "homeobox": "Homeobox",
    "homeodomain": "Homeobox", "trihelix": "Trihelix",
    # JASPAR plants 中未采用标准家族名的条目（人工核对后加入）
    "type ii": "MADS", "c4-gata-related": "GATA", "idd": "C2H2",
    "bes/bzr": "bHLH", "tale-type hd": "Homeobox",
}

# JASPAR 的 bZIP 亚组统一映射到 bZIP 一级家族
_GROUP_BZIP = {f"group {letter}" for letter in "abcdefghiks"}

# 不属于本项目 18 个目标家族的条目：保留在未映射清单中，不静默丢弃，
# 也不按 jaspar_class 强行并入 MYB/bZIP，避免错误放大。
_OUT_OF_SCOPE = {
    "garp_g2-like", "garp_arr-b", "lbd", "e2f", "camta", "b3", "rav", "lav",
    "ahl", "grf", "eil", "cpp", "plinc", "voz", "frs/frf", "jumonji",
    "type i", "s1fa-like", "stat", "yabby", "zf-hd", "dbb", "geBP".lower(),
}

_OUT_OF_SCOPE_CLASSES = {
    "CPP", "BBR/BPC", "EIL", "LEAFY", "RWP-RK", "B3",
    "GCM domain factors", "Fork head/winged helix factors", "A.T hook factors",
    "C3H zinc finger factors", "Other all-alpha-helical DNA-binding domains",
    "STAT", "YABBY", "ZF-HD", "DBB", "GeBP",
}

_CLASS_TO_FAMILY = {
    "AP2/EREBP": "AP2/ERF",
    "Basic leucine zipper factors (bZIP)": "bZIP",
    "Basic helix-loop-helix factors (bHLH)": "bHLH",
    "Tryptophan cluster factors": "MYB",
    "MADS box factors": "MADS",
    "Other C4 zinc finger-type factors": "Dof",
    "C2H2 zinc finger factors": "C2H2",
    "Homeo domain factors": "Homeobox",
    "TCP": "TCP",
    "HSF": "HSF",
    "GATA": "GATA",
    "WRKY": "WRKY",
    "NAC": "NAC",
    "GRAS": "GRAS",
    "Auxin response factors": "ARF",
    "SBP": "SBP",
    "NF-Y": "NF-Y",
    "Trihelix": "Trihelix",
}


def classify_family(raw_family: str, raw_class: str = "") -> tuple[str, str, str]:
    """把 JASPAR family/class 映射到项目家族，并返回 (family, status, source)。

    status:
    - jaspar_family：家族名直接命中；
    - jaspar_class：家族名不在别名表，按 DNA 结合结构域类别兜底；
    - outside_scope：属于 JASPAR 但不在本项目 18 个目标家族内；
    - metadata_unavailable：JASPAR 元数据缺失；
    - unassigned：无法判定。
    """
    family = str(raw_family or "").strip()
    klass = str(raw_class or "").strip()
    key = family.lower()
    if not family or key == "nan":
        if klass:
            mapped = _CLASS_TO_FAMILY.get(klass, "")
            if mapped:
                return (mapped, "jaspar_class", klass)
            if klass in _OUT_OF_SCOPE_CLASSES:
                return ("", "outside_scope", klass)
        return ("", "metadata_unavailable", "")
    mapped = _ALIASES.get(key, "")
    if not mapped and key in _GROUP_BZIP:
        mapped = "bZIP"
    if mapped:
        return (mapped, "jaspar_family", family)
    if key in _OUT_OF_SCOPE:
        return ("", "outside_scope", family)
    mapped = _CLASS_TO_FAMILY.get(klass, "")
    if mapped:
        return (mapped, "jaspar_class", klass)
    return ("", "unassigned", family)


def normalize_family(raw: str) -> str:
    return classify_family(raw, "")[0]


def motif_ids_from_meme(meme_path: str | Path) -> list[str]:
    ids = []
    with open(meme_path, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("MOTIF"):
                ids.append(line.split()[1])
    return ids


def _fetch_one(mid: str, timeout: int = 30) -> dict:
    try:
        response = requests.get(API.format(mid=mid), headers=UA, timeout=timeout)
        response.raise_for_status()
        data = response.json()
        families = data.get("family") or []
        return {
            "motif_id": mid,
            "motif_name": data.get("name", ""),
            "jaspar_family": ";".join(families),
            "jaspar_class": ";".join(data.get("class") or []),
            "tax_group": data.get("tax_group", ""),
            "species": ";".join(s.get("name", "") for s in data.get("species", [])),
        }
    except Exception:  # noqa: BLE001
        return {"motif_id": mid, "motif_name": "", "jaspar_family": "",
                "jaspar_class": "", "tax_group": "", "species": ""}


def load_jaspar_meta(meme_path: str | Path, cache_path: str | Path, logger,
                     workers: int = 8) -> pd.DataFrame:
    """带本地缓存地获取 JASPAR motif 家族注释。"""
    ids = motif_ids_from_meme(meme_path)
    cache_path = Path(cache_path)
    if cache_path.exists():
        cached = pd.read_csv(cache_path, sep="\t", dtype=str).fillna("")
    else:
        cached = pd.DataFrame(columns=["motif_id", "motif_name", "jaspar_family",
                                       "jaspar_class", "tax_group", "species"])
    known = set(cached.loc[cached["motif_name"].fillna("").astype(str).str.len() > 0, "motif_id"])
    missing = [m for m in ids if m not in known]
    if missing:
        # 重试历史空记录，避免一次网络失败被永久缓存
        cached = cached[~cached["motif_id"].isin(missing)].copy()
        logger.info("JASPAR 元数据缺失 %d 条，开始在线获取", len(missing))
        with ThreadPoolExecutor(max_workers=workers) as pool:
            fetched = list(pool.map(_fetch_one, missing))
        cached = pd.concat([cached, pd.DataFrame(fetched)], ignore_index=True)
        cached = cached.drop_duplicates(subset="motif_id", keep="last")
        cache_path.parent.mkdir(parents=True, exist_ok=True)
        cached.to_csv(cache_path, sep="\t", index=False, encoding="utf-8-sig")
        logger.info("JASPAR 元数据缓存写入 %s", cache_path)

    cached = cached[cached["motif_id"].isin(ids)].copy()
    classified = cached.apply(
        lambda row: classify_family(row.get("jaspar_family", ""), row.get("jaspar_class", "")),
        axis=1,
    )
    cached["tf_family"] = [item[0] for item in classified]
    cached["mapping_status"] = [item[1] for item in classified]
    cached["mapping_source"] = [item[2] for item in classified]
    return cached.reset_index(drop=True)


DOMAIN_PATTERNS = {
    "WRKY": [r"WRKY"],
    "MYB": [r"Myb_DNA-binding", r"Myb-like", r"\bMyb\b"],
    "bZIP": [r"bZIP", r"Basic-leucine zipper"],
    "bHLH": [r"\bHLH\b", r"Helix-loop-helix"],
    "AP2/ERF": [r"\bAP2\b", r"Ethylene-responsive", r"EREBP"],
    "NAC": [r"\bNAM\b", r"\bNAC\b", r"No apical meristem"],
    "Dof": [r"\bDof\b"],
    "GATA": [r"\bGATA\b"],      # 原 r"GATA" 会命中 GATASE（谷氨酰胺转氨酶）
    "MADS": [r"MADS", r"SRF-type", r"SRF-TF"],
    "HSF": [r"Heat shock factor", r"\bHSF\b", r"HSF_DNA"],
    "GRAS": [r"\bGRAS\b"],
    "ARF": [r"Auxin response factor", r"Auxin_resp"],
    "TCP": [r"Transcription factor.{0,30}\bTCP\b", r"^TCP$"],
    "SBP": [r"Squamosa", r"\bSBP\b"],
    "C2H2": [r"Zinc finger, C2H2", r"zf-C2H2"],
    "NF-Y": [r"NF-Y", r"CCAAT-binding"],
    "Homeobox": [r"Homeobox"],
    "Trihelix": [r"Trihelix"],
}

# 同名不同物 / 非 TF 条目的行级排除：命中则该行不参与对应家族的判定。
# 依据 2026-12-03 全家族审计（work/phylogeny_qa/family_member_audit_v2.tsv）：
# GATASE（谷氨酰胺转氨酶）、nascent polypeptide-associated complex（核糖体 NAC）、
# clathrin AP-2 adaptor、Foie gras、HSF-binding protein、Target of Myb（TOM 转运蛋白）。
EXCLUDE_RULES = {
    "GATA": [r"GATASE", r"Glutamine amidotransferase", r"amidotransferase",
             r"IPR017926", r"IPR000991", r"IPR000583", r"IPR017932", r"IPR004412"],
    "NAC": [r"Nascent polypeptide", r"IPR002715", r"PF01849", r"PS51151"],
    "AP2/ERF": [r"Clathrin adaptor", r"adaptin", r"IPR008968"],
    "GRAS": [r"Foie.?gras", r"IPR021773", r"PF11817"],
    "HSF": [r"Heat shock factor binding", r"HSBP1", r"IPR009643", r"PF06825"],
    "MYB": [r"Target of Myb", r"IPR014645"],
    # dsRNA 结合锌指与整合酶型锌指不是 DNA 结合 TF
    "C2H2": [r"double-stranded RNA", r"PTHR23067", r"integrase"],
}

# 显著性门槛：InterPro 行 E 可解析且不显著 -> 不作为证据；
# Pfam 行 bit 过低 -> 不作为证据。E=N/A 的 PROSITE pattern 行
# （如 C2H2 的 PS00028）保留，它们是有效的结构域证据。
IPR_EVAL_MAX = 1e-3
PFAM_BIT_MIN = 15.0

# 明确的非 TF 催化域（Pfam acc），用于基因级交叉校验：
# Panther 远缘 Myb 家族（IPR015495）成员若同时携带这些域，属酶类嵌合/误归类。
CATALYTIC_PFAMS = {
    "PF02163", "PF00753", "PF00176", "PF00271", "PF00164", "PF00790", "PF03127",
    "PF00069", "PF07714", "PF00481", "PF00012", "PF00076", "PF00226", "PF00122",
    "PF00501", "PF00668", "PF00109", "PF00326", "PF00026", "PF00082", "PF00118",
    "PF01849",
}
CATALYTIC_BIT_MIN = 20.0


def _match_family(text: str, patterns: dict[str, list[str]],
                  exclude: dict[str, list[str]] | None = None) -> list[str]:
    hits = []
    for family, regexes in patterns.items():
        if exclude and any(re.search(rx, text, re.IGNORECASE)
                           for rx in exclude.get(family, [])):
            continue
        for regex in regexes:
            if re.search(regex, text, re.IGNORECASE):
                hits.append(family)
                break
    return hits


def build_family_members_from_domains(interpro_path: str | Path, pfam_path: str | Path,
                                      out_path: str | Path) -> pd.DataFrame:
    """用 InterPro/Pfam 结构域判定 TF 家族，覆盖全基因组且直接对应 LOC_Os ID。

    显著性门槛（2026-12-03 修复）：InterPro 行要求 E<1e-3（E=N/A 的 PROSITE
    pattern 除外），Pfam 行要求 bit>=15；并对同名不同物条目做行级排除
    （见 EXCLUDE_RULES），避免注释文本正则把酶/转运蛋白误收为 TF。
    """
    records: dict[tuple[str, str], dict] = {}
    catalytic: dict[str, set[str]] = {}   # gene_id -> 显著非 TF 催化域

    with open(interpro_path, encoding="utf-8", errors="replace") as fh:
        next(fh, None)
        for line in fh:
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 10:
                continue
            try:
                evalue = float(fields[6])
            except ValueError:
                evalue = None          # N/A（PROSITE pattern 等）保留
            if evalue is not None and evalue >= IPR_EVAL_MAX:
                continue               # 统计上不显著的匹配不作为证据
            descriptions = [f for f in (fields[8], fields[3]) if f and f != "N/A"]
            if not descriptions:
                continue
            text = " ".join(descriptions)
            # 排除规则还需检查 acc 字段（如 PF01849 / PS51151 / IPR002715）
            candidate = " ".join((text, fields[2], fields[7]))
            hits = _match_family(candidate, DOMAIN_PATTERNS, EXCLUDE_RULES)
            if not hits:
                continue
            gene_id = fields[0].rsplit(".", 1)[0]
            annotation = f"InterPro {fields[7]}: {fields[8]}"
            weak_annotation = fields[7] == "N/A" and fields[8] == "N/A"
            for family in hits:
                key = (gene_id, family)
                # 避免 "InterPro N/A: N/A" 行覆盖已有的有效注释
                if key not in records or (not weak_annotation
                                          and records[key]["annotation"].startswith("InterPro N/A")):
                    records[key] = {
                        "gene_id": gene_id,
                        "tf_family": family,
                        "annotation": annotation,
                        "membership_source": "InterPro domain (MSU7 annotation)",
                        "manual_review_required": "Y",
                    }

    with open(pfam_path, encoding="utf-8", errors="replace") as fh:
        next(fh, None)
        for line in fh:
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 5:
                continue
            try:
                bit = float(fields[4])
            except ValueError:
                continue
            if bit < PFAM_BIT_MIN:
                continue               # 低分 Pfam 命中不作为证据
            gene_id = fields[0].rsplit(".", 1)[0]
            acc = fields[1].split(".")[0]
            if acc in CATALYTIC_PFAMS and bit >= CATALYTIC_BIT_MIN:
                catalytic.setdefault(gene_id, set()).add(acc)
            for family in _match_family(f"{fields[2]} {fields[1]}", DOMAIN_PATTERNS,
                                        EXCLUDE_RULES):
                records.setdefault(
                    (gene_id, family),
                    {
                        "gene_id": gene_id,
                        "tf_family": family,
                        "annotation": f"Pfam {fields[2]}",
                        "membership_source": "Pfam domain (MSU7 annotation)",
                        "manual_review_required": "Y",
                    },
                )

    # 基因级交叉校验：Panther 远缘 Myb 家族（IPR015495）成员若同时携带明确的
    # 非 TF 催化域（如 Peptidase_M50），属于酶类嵌合/误归类，剔除。
    records = {key: rec for key, rec in records.items()
               if not (rec["annotation"].startswith("InterPro IPR015495")
                       and key[0] in catalytic)}

    members = pd.DataFrame(list(records.values()))
    Path(out_path).parent.mkdir(parents=True, exist_ok=True)
    members.to_csv(out_path, sep="\t", index=False, encoding="utf-8-sig")
    return members


def build_family_members(locus_info_path: str | Path, out_path: str | Path,
                         ensembl_gff3: str | Path | None = None) -> pd.DataFrame:
    """构建水稻 TF 家族成员表。

    优先用 Ensembl Plants 基因名（如 OsWRKY102 / R2R3-MYB）判定家族，
    并通过 IRGSP-1.0 坐标重叠映射回 MSU 的 LOC_Os ID。
    MSU 注释文本本身几乎不含家族关键词，仅作为兜底。
    """
    msu = pd.read_csv(locus_info_path, sep="\t", dtype=str).fillna("")
    msu = msu.rename(columns={"chr": "chrom", "locus": "gene_id", "ori": "strand"})
    if "is_TE" in msu.columns:
        msu = msu[msu["is_TE"] != "Y"]
    msu["chrom"] = msu["chrom"].str.replace("^Chr", "", regex=True)
    msu["start"] = pd.to_numeric(msu["start"], errors="coerce")
    msu["stop"] = pd.to_numeric(msu["stop"], errors="coerce")
    msu = msu.dropna(subset=["start", "stop"])

    rows: list[dict] = []
    if ensembl_gff3 and Path(ensembl_gff3).exists():
        rows = _members_from_ensembl(msu, Path(ensembl_gff3))

    if not rows:
        for _, gene in msu.iterrows():
            text = f"{gene.get('annotation', '')} {gene.get('model', '')}"
            for family, pattern in FAMILY_PATTERNS.items():
                if re.search(pattern, text, re.IGNORECASE):
                    rows.append(_member_row(gene["gene_id"], family, gene.get("annotation", ""),
                                            "MSU7 annotation text (regex)"))

    members = pd.DataFrame(rows).drop_duplicates(subset=["gene_id", "tf_family"])
    Path(out_path).parent.mkdir(parents=True, exist_ok=True)
    members.to_csv(out_path, sep="\t", index=False, encoding="utf-8-sig")
    return members


def _member_row(gene_id: str, family: str, annotation: str, source: str) -> dict:
    return {
        "gene_id": gene_id,
        "tf_family": family,
        "annotation": annotation,
        "membership_source": source,
        "manual_review_required": "Y",
    }


def _parse_ensembl_genes(path: Path) -> list[dict]:
    import gzip

    opener = gzip.open if path.suffix == ".gz" else open
    genes = []
    with opener(path, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("#") or "\tgene\t" not in line:
                continue
            fields = line.rstrip("\n").split("\t")
            attrs = {}
            for item in fields[8].split(";"):
                if "=" in item:
                    key, value = item.split("=", 1)
                    attrs[key.strip()] = value.strip()
            name = attrs.get("Name", "")
            description = attrs.get("description", "")
            if not name and not description:
                continue
            genes.append(
                {
                    "chrom": fields[0].replace("Chr", ""),
                    "start": int(fields[3]),
                    "end": int(fields[4]),
                    "name": name,
                    "description": description,
                    "ensembl_id": attrs.get("ID", "").replace("gene:", ""),
                }
            )
    return genes


def _members_from_ensembl(msu: pd.DataFrame, path: Path) -> list[dict]:
    from bisect import bisect_right

    ens = _parse_ensembl_genes(path)
    by_chrom: dict[str, list[dict]] = {}
    for gene in ens:
        by_chrom.setdefault(gene["chrom"], []).append(gene)
    starts = {}
    for chrom, items in by_chrom.items():
        items.sort(key=lambda g: g["start"])
        starts[chrom] = [g["start"] for g in items]

    rows: list[dict] = []
    for _, locus in msu.iterrows():
        chrom = locus["chrom"]
        items = by_chrom.get(chrom)
        if not items:
            continue
        pos = bisect_right(starts[chrom], int(locus["stop"])) - 1
        best = None
        best_overlap = 0
        scanned = 0
        while pos >= 0 and scanned < 50:
            gene = items[pos]
            if gene["start"] <= int(locus["stop"]):
                overlap = min(int(locus["stop"]), gene["end"]) - max(int(locus["start"]), gene["start"]) + 1
                if overlap > best_overlap:
                    best, best_overlap = gene, overlap
                if gene["end"] < int(locus["start"]) and best is not None:
                    break
            pos -= 1
            scanned += 1
        if best is None or best_overlap <= 0:
            continue
        text = f'{best["name"]} {best["description"]}'
        for family, pattern in FAMILY_PATTERNS.items():
            if re.search(pattern, text, re.IGNORECASE):
                rows.append(
                    _member_row(
                        locus["gene_id"], family,
                        f'Ensembl Name={best["name"]}; {best["description"][:160]}',
                        f'Ensembl Plants gene name/description ({best["ensembl_id"]})',
                    )
                )
    return rows
