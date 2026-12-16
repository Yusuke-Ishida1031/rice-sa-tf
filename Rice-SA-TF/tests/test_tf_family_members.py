# -*- coding: utf-8 -*-
"""TF 家族成员判定的回归测试。

背景：2026-12-03 审计发现原判定只做注释文本正则，不看 evalue/bit，
把 GATASE（谷氨酰胺转氨酶）、核糖体 NAC、clathrin AP-2 adaptor、Foie gras、
HSF-binding protein、Target of Myb 等非 TF 蛋白误收进对应 TF 家族。
本测试锁定修复后的行为。
"""
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from modules.motif import databases  # noqa: E402

IPR_HEADER = ["model", "method", "method_acc", "method_desc", "match_start",
              "match_end", "evalue", "ipr_acc", "ipr_desc", "ipr_go"]
PFAM_HEADER = ["model", "hmm_acc", "hmm_name", "hmm_type", "bit_score", "evalue",
               "prot_match_start", "prot_match_end", "hmm_match_start", "hmm_match_end"]


def _ipr(model, method_acc, method_desc, evalue, ipr_acc, ipr_desc):
    return [model, "HMMPfam", method_acc, method_desc, "10", "60", evalue, ipr_acc, ipr_desc, "N/A"]


def _pfam(model, hmm_acc, hmm_name, bit):
    return [model, hmm_acc, hmm_name, "Domain", str(bit), "1e-10", "10", "60", "1", "60"]


def _build(tmp_path, ipr_rows, pfam_rows):
    ipr = tmp_path / "test.interpro"
    pfam = tmp_path / "test.pfam"
    ipr.write_text("\t".join(IPR_HEADER) + "\n" +
                   "\n".join("\t".join(r) for r in ipr_rows) + "\n", encoding="utf-8")
    pfam.write_text("\t".join(PFAM_HEADER) + "\n" +
                    "\n".join("\t".join(r) for r in pfam_rows) + "\n", encoding="utf-8")
    out = tmp_path / "members.tsv"
    df = databases.build_family_members_from_domains(ipr, pfam, out)
    return {(r["gene_id"], r["tf_family"]) for _, r in df.iterrows()}


def test_gatase_is_not_gata(tmp_path):
    """GATASE_TYPE_1 前四个字母是 GATA，但它是谷氨酰胺转氨酶，不得判为 GATA。"""
    ipr = [
        _ipr("LOC_Os01g00010.1", "PS51273", "GATASE_TYPE_1", "13.484", "IPR017926",
             "Glutamine amidotransferase type 1"),
        _ipr("LOC_Os01g00020.1", "PF00117", "GATase", "7.4e-58", "IPR000991",
             "Glutamine amidotransferase class-I"),
        _ipr("LOC_Os01g00030.1", "PS00028", "GATA_ZN_FINGER", "1e-20", "IPR000679",
             "Zinc finger, GATA-type"),
    ]
    got = _build(tmp_path, ipr, [])
    assert ("LOC_Os01g00010", "GATA") not in got
    assert ("LOC_Os01g00020", "GATA") not in got
    assert ("LOC_Os01g00030", "GATA") in got


def test_nascent_polypeptide_is_not_nac(tmp_path):
    """核糖体相关 nascent polypeptide-associated complex 不是 NAM/ATAF/CUC。"""
    ipr = [
        _ipr("LOC_Os02g00010.1", "PS51151", "NAC_AB", "14.865", "IPR002715",
             "Nascent polypeptide-associated complex"),
        _ipr("LOC_Os02g00020.1", "PF02365", "NAM", "2e-40", "IPR003441",
             "No apical meristem (NAM) protein"),
    ]
    got = _build(tmp_path, ipr, [_pfam("LOC_Os02g00030.1", "PF01849", "NAC", 65)])
    assert ("LOC_Os02g00010", "NAC") not in got
    assert ("LOC_Os02g00030", "NAC") not in got
    assert ("LOC_Os02g00020", "NAC") in got


def test_clathrin_ap2_is_not_ap2erf(tmp_path):
    """clathrin adaptor (ap2 adaptor) 与 APETALA2/ERF 同名不同物。"""
    ipr = [
        _ipr("LOC_Os03g00010.1", "SSF49447", "Second domain of Mu2 adaptin subunit (ap50) of ap2 adaptor",
             "6.6e-102", "IPR008968", "Clathrin adaptor, mu subunit"),
    ]
    got = _build(tmp_path, ipr, [_pfam("LOC_Os03g00020.1", "PF00847", "AP2", 60)])
    assert ("LOC_Os03g00010", "AP2/ERF") not in got
    assert ("LOC_Os03g00020", "AP2/ERF") in got


def test_foie_gras_is_not_gras(tmp_path):
    """Foie gras（脂肪肝相关蛋白）不是 GRAS 转录因子。"""
    ipr = [
        _ipr("LOC_Os04g00010.1", "PTHR14374", "FOIE GRAS", "1.7e-50", "N/A", "N/A"),
    ]
    got = _build(tmp_path, ipr, [
        _pfam("LOC_Os04g00010.1", "PF11817", "Foie-gras_1", 40),
        _pfam("LOC_Os04g00020.1", "PF03514", "GRAS", 100),
    ])
    assert ("LOC_Os04g00010", "GRAS") not in got
    assert ("LOC_Os04g00020", "GRAS") in got


def test_hsf_binding_protein_is_not_hsf(tmp_path):
    """HSF-binding protein (HSBP1) 是 HSF 的负调控因子，本身不是 TF。"""
    ipr = [
        _ipr("LOC_Os05g00010.1", "PTHR19424", "HEAT SHOCK FACTOR BINDING PROTEIN 1",
             "2.3e-06", "IPR009643", "Heat shock factor binding protein 1"),
    ]
    got = _build(tmp_path, ipr, [
        _pfam("LOC_Os05g00010.1", "PF06825", "HSBP1", 45),
        _pfam("LOC_Os05g00020.1", "PF00447", "HSF_DNA-bind", 80),
    ])
    assert ("LOC_Os05g00010", "HSF") not in got
    assert ("LOC_Os05g00020", "HSF") in got


def test_target_of_myb_is_not_myb(tmp_path):
    """Target of Myb (TOM) 是转运蛋白，不是 MYB 转录因子。"""
    ipr = [
        _ipr("LOC_Os06g00010.1", "PTHR12345", "TARGET OF MYB PROTEIN 1",
             "1e-80", "IPR014645", "Target of Myb protein 1"),
    ]
    got = _build(tmp_path, ipr, [
        _pfam("LOC_Os06g00010.1", "PF00790", "VHS", 86),
        _pfam("LOC_Os06g00020.1", "PF00249", "Myb_DNA-binding", 50),
    ])
    assert ("LOC_Os06g00010", "MYB") not in got
    assert ("LOC_Os06g00020", "MYB") in got


def test_weak_profile_matches_are_dropped(tmp_path):
    """PS50090 MYB_LIKE E=7.8、PS50888 HLH E=8.9 这类噪声级匹配不得作为证据。"""
    ipr = [
        _ipr("LOC_Os07g00010.1", "PS50090", "MYB_LIKE", "7.863", "IPR017877", "MYB-like"),
        _ipr("LOC_Os07g00020.1", "PS50888", "HLH", "8.939", "IPR001092",
             "Helix-loop-helix DNA-binding domain"),
        _ipr("LOC_Os07g00030.1", "PS50811", "WRKY", "8.754", "IPR003657", "DNA-binding WRKY"),
    ]
    got = _build(tmp_path, ipr, [])
    assert ("LOC_Os07g00010", "MYB") not in got
    assert ("LOC_Os07g00020", "bHLH") not in got
    assert ("LOC_Os07g00030", "WRKY") not in got


def test_evalue_na_pattern_is_kept(tmp_path):
    """PROSITE pattern（E=N/A）是有效证据：C2H2 的 PS00028 不能被误删。"""
    ipr = [
        _ipr("LOC_Os08g00010.1", "PS00028", "ZINC_FINGER_C2H2_1", "N/A",
             "IPR007087", "Zinc finger, C2H2-type"),
    ]
    got = _build(tmp_path, ipr, [])
    assert ("LOC_Os08g00010", "C2H2") in got


def test_valid_annotation_not_overwritten_by_na(tmp_path):
    """有效 InterPro 注释不得被后续 'InterPro N/A: N/A' 行覆盖。"""
    ipr = [
        _ipr("LOC_Os09g00010.1", "PTHR10641", "MYB-RELATED", "1e-50", "IPR015495",
             "Myb transcription factor"),
        _ipr("LOC_Os09g00010.1", "PTHR10641:SF30", "R2R3-MYB TRANSCRIPTION FACTOR",
             "1e-50", "N/A", "N/A"),
    ]
    out = tmp_path / "members.tsv"
    databases.build_family_members_from_domains(
        _write(tmp_path / "a.interpro", ipr), _write(tmp_path / "a.pfam", []), out)
    import pandas as pd
    df = pd.read_csv(out, sep="\t", encoding="utf-8-sig", dtype=str)
    ann = df.loc[df["gene_id"] == "LOC_Os09g00010", "annotation"].iloc[0]
    assert "IPR015495" in ann
    assert "N/A: N/A" not in ann


def test_panther_myb_with_catalytic_domain_is_dropped(tmp_path):
    """Panther 远缘 Myb（IPR015495）成员若带明确催化域（Peptidase_M50），属酶类嵌合，剔除。"""
    ipr = [
        _ipr("LOC_Os10g00010.1", "PTHR10641", "MYB-RELATED", "2.3e-08", "IPR015495",
             "Myb transcription factor"),
        _ipr("LOC_Os10g00020.1", "PTHR10641", "MYB-RELATED", "2.3e-08", "IPR015495",
             "Myb transcription factor"),
    ]
    got = _build(tmp_path, ipr, [_pfam("LOC_Os10g00010.1", "PF02163", "Peptidase_M50", 22)])
    assert ("LOC_Os10g00010", "MYB") not in got     # 带肽酶域 -> 剔除
    assert ("LOC_Os10g00020", "MYB") in got         # 无催化域 -> 保留


def test_rapdb_trihelix_chimera_is_excluded(tmp_path):
    """RAP-DB 描述的 metallo-beta-lactamase-trihelix 嵌合体（GRY79）不得补为 Trihelix。"""
    import gzip
    from modules.motif import family_supplement

    annotation = tmp_path / "rap.tsv"
    annotation.write_text(
        "Locus_ID\tDescription\tCGSNL Gene Symbol\tCGSNL Gene Name\n"
        "Os02g0539600\tPutative metallo-beta-lactamase-trihelix chimera, Chloroplast development\tGRY79\t-\n"
        "Os11g0163500\tTrihelix transcription factor, Positive regulation of salt stress\tMSL37\t-\n",
        encoding="utf-8")
    rap_msu = tmp_path / "rap_msu.txt"
    rap_msu.write_text("Os02g0539600\tLOC_Os02g33610.1\nOs11g0163500\tLOC_Os11g06410.1\n",
                       encoding="utf-8")
    df = family_supplement.supplement_from_rapdb(annotation, rap_msu)
    genes = set(df["gene_id"]) if not df.empty else set()
    assert "LOC_Os02g33610" not in genes
    assert "LOC_Os11g06410" in genes


def _write(path, rows):
    path.write_text("\t".join(IPR_HEADER) + "\n" +
                    "\n".join("\t".join(r) for r in rows) + "\n", encoding="utf-8")
    return path
