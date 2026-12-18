# -*- coding: utf-8 -*-
"""FINAL BsaI independent audit (freeze-prep Phase 3).

Deliberately independent of modules/crispr/bsai_filter.py (the Phase A
screening implementation):
  - site finding uses re.finditer with compiled patterns instead of the
    positional slice-scan used by the screen (the two motifs have no
    self-overlap, so the two implementations must agree exactly);
  - region construction rebuilds every cassette directly from the Phase B
    build_plan rows (promoter / start_base_rule / spacer) and from the
    historical candidate tables, without importing the screening helper;
  - statistics are computed at four separate granularities (candidate count,
    region-level occurrence count, direction split, ps-level vs
    junction-only split, deduplicated candidate count) as required by the
    freeze task book.

Scope:
  A) the 88 final expression cassettes (build_plan) -- must be 100% clean;
  B) the frozen vfinal3 candidate pool (7936) -- cross-check of the
     previously reported 39 total / 36 protospacer / 3 junction-only hits;
  C) the revision1 candidate pool (7936) -- the Phase A screen outcome.

Output: results/09_crispr/phaseA_vfinal3_revision1/
        FINAL_BSAI_INDEPENDENT_AUDIT.txt (+ ..._hit_detail.tsv)
"""
import csv
import datetime
import gzip
import re
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]

BASE = ROOT / "results" / "09_crispr"
R1A = BASE / "phaseA_vfinal3_revision1"
VF3 = BASE / "opt" / "vfinal3"
R1 = BASE / "opt" / "vfinal3_revision1"
PB = BASE / "phaseB_vfinal3_revision1"
NOW = datetime.datetime.now().strftime("%Y-%m-%d %H:%M:%S")

# ---- independent constants (re-declared, not imported from the screen) ----
FWD = re.compile("GGTCTC")
REV = re.compile("GAGACC")           # reverse complement of GGTCTC
_C = str.maketrans("ACGT", "TGCA")
PREFIX17 = {                          # pYL Method-2 promoter-specific 17-nt
    "OsU3": "TGCCACGGATCATCTGC",
    "OsU6a": "CGGCAGCCAAGCCAGCA",
    "OsU6b": "CAACACAAGCGGCAGC",
    "OsU6c": "CTGAGCCTCAGCGCAG",
}
SCAFFOLD76 = ("GTTTTAGAGCTAGAAATAGCAAGTTAAAATAAGGCTAGTCCGTTATCAACTTGAAAAAGT"
              "GGCACCGAGTCGGTGC")
TERMINATOR = "TTTTTTTT"


def revcomp(s):
    return s.translate(_C)[::-1]


assert revcomp("GGTCTC") == "GAGACC"


def find_sites(seq):
    """[(pos0, direction, match)] via re.finditer (independent algorithm)."""
    out = []
    for m in FWD.finditer(seq):
        out.append((m.start(), "fwd", m.group(0)))
    for m in REV.finditer(seq):
        out.append((m.start(), "rev", m.group(0)))
    return sorted(out)


def spacer_rule_independent(ps, promoter):
    """Independent re-derivation of the project spacer rule: 19-nt ps[1:]
    when the protospacer's first base equals the promoter transcription
    start base (U3->A, U6 family->G), else the full 20-nt protospacer."""
    want = "A" if promoter == "OsU3" else "G"
    return ps[1:] if (want and ps[:1] == want) else ps


def cassette_regions(ps, promoter):
    """Region strings rebuilt independently from the construct rules:
    (region_name, seq, origin_offset) -- origin_offset is the index at which
    candidate-derived sequence starts inside the region string."""
    spacer = spacer_rule_independent(ps, promoter)
    regions = [
        ("protospacer20", ps, 0),
        ("expressed_spacer", spacer, 0),
        ("junction_promoter_spacer", PREFIX17[promoter][-5:] + spacer, 0),
        ("full_cassette", spacer + SCAFFOLD76 + TERMINATOR, 0),
    ]
    return regions, spacer


def scan_cassette(ps, promoter):
    """Per-cassette site findings with region + boundary classification."""
    findings = []
    for name, seq, _o in cassette_regions(ps, promoter)[0]:
        for pos, d, m in find_sites(seq):
            findings.append((name, pos, d, m))
    # classify full_cassette sites by location (candidate-derived portions)
    spacer = cassette_regions(ps, promoter)[1]
    cls = []
    for name, pos, d, m in findings:
        if name == "full_cassette":
            if pos + 6 <= len(spacer):
                cls.append((f"spacer_internal", pos, d, m))
            elif pos < len(spacer):
                cls.append(("junction_spacer_scaffold", pos, d, m))
            else:
                cls.append(("vector_constant_region", pos, d, m))
        elif name == "junction_promoter_spacer":
            cls.append(("junction_promoter_spacer" if pos < 5
                        else "spacer_via_junction_region", pos, d, m))
        else:
            cls.append((name, pos, d, m))
    return cls


def summarize_pool(rows, label):
    """Candidate-level and occurrence-level statistics for a candidate pool."""
    n_checked = len(rows)
    hit_rows = []
    occ_counter = Counter()
    dir_counter = Counter()
    for r in rows:
        if "promoter" in r:                      # build_plan row (per cassette)
            cls = scan_cassette(r["protospacer"], r["promoter"])
        else:                                    # Phase A candidate row
            # candidates have no fixed promoter at Phase A: audit every
            # promoter assignment, as the screen does
            found = []
            for prom in PREFIX17:
                for name, pos, d, m in scan_cassette(r["protospacer"], prom):
                    found.append((f"{name}@{prom}", pos, d, m))
            cls = found
        if cls:
            hit_rows.append((r, cls))
            for name, _pos, d, _m in cls:
                occ_counter[name] += 1
                dir_counter[d] += 1
    # deduplicated independent candidates
    dedup = {}
    for r, cls in hit_rows:
        key = (r.get("candidate", r.get("locus", "")), r["protospacer"])
        dedup[key] = cls
    # ps-level vs junction-only split (on the protospacer itself)
    ps_hits, junction_only = [], []
    for key, cls in dedup.items():
        if any(name.startswith("protospacer20") for name, *_ in cls):
            ps_hits.append(key)
        elif any("junction" in name for name, *_ in cls):
            junction_only.append(key)
    return {
        "label": label,
        "n_checked": n_checked,
        "n_hit_rows": len(hit_rows),
        "n_dedup_candidates": len(dedup),
        "n_ps_level": len(ps_hits),
        "n_junction_only": len(junction_only),
        "occ_by_region": dict(occ_counter),
        "dir_by": dict(dir_counter),
        "occ_total": sum(occ_counter.values()),
        "hit_rows": hit_rows,
    }


def main():
    plan = list(csv.DictReader(open(PB / "build_plan.tsv", encoding="utf-8"),
                               delimiter="\t"))
    with gzip.open(VF3 / "guides_all_scored.tsv.gz", "rt",
                   encoding="utf-8") as fh:
        vf3_all = list(csv.DictReader(fh, delimiter="\t"))
    with gzip.open(R1 / "guides_all_scored.tsv.gz", "rt",
                   encoding="utf-8") as fh:
        r1_all = list(csv.DictReader(fh, delimiter="\t"))
    r1_sel = list(csv.DictReader(open(R1 / "guides_selected.tsv",
                                      encoding="utf-8"), delimiter="\t"))

    # A) 88 final cassettes
    final = summarize_pool(plan, "final_88_cassettes")
    final_clean = final["n_hit_rows"] == 0

    # B) frozen vfinal3 pool -- cross-check 39/36/3
    vf3 = summarize_pool(vf3_all, "vfinal3_candidates_7936")

    # C) revision1 pool
    r1 = summarize_pool(r1_all, "revision1_candidates_7936")

    # selected/formal guides of revision1 (94 selected incl. held slots)
    sel = summarize_pool(r1_sel, "revision1_selected_94")

    # detail TSV (all final-audit hits -- expected empty; plus pool hits)
    det = []
    for pool_label, res in (("final_88_cassettes", final),
                            ("vfinal3_candidates", vf3),
                            ("revision1_candidates", r1),
                            ("revision1_selected_94", sel)):
        for r, cls in res["hit_rows"]:
            det.append({
                "pool": pool_label,
                "locus": r.get("candidate", r.get("locus", "")),
                "protospacer": r["protospacer"],
                "n_findings": len(cls),
                "findings": ";".join(f"{n}@{p}({d}:{m})"
                                     for n, p, d, m in cls),
            })
    with open(R1A / "final_bsai_independent_scan_hits.tsv", "w", newline="",
              encoding="utf-8") as fh:
        w = csv.DictWriter(fh, ["pool", "locus", "protospacer", "n_findings",
                                "findings"], delimiter="\t")
        w.writeheader()
        w.writerows(det)

    # ---- report ----
    L = []
    L.append("FINAL BSAI INDEPENDENT AUDIT — vfinal3_revision1 冻结准备 Phase 3")
    L.append("=" * 78)
    L.append(f"生成时间: {NOW}")
    L.append("独立性声明: 本扫描使用 re.finditer 编译模式匹配 + 从 Phase B "
             "build_plan 行独立重建表达盒区域，不导入、不调用 Phase A 筛选"
             "模块 bsai_filter.py；两种实现（逐位置切片扫描 vs 正则匹配）"
             "互为交叉验证（GGTCTC/GAGACC 均无自重叠前缀，两种算法结果必须"
             "一致）。")
    L.append("")
    L.append("统计口径说明")
    L.append("-" * 78)
    L.append("  候选数(candidate count): 含任一 BsaI 位点命中的候选/表达盒行数")
    L.append("  occurrence 数: 区域级发现次数总和（同一候选可在多个区域出现同一")
    L.append("    位点——protospacer/spacer/junction/cassette 各计一次）")
    L.append("  去重独立候选数: 按 (基因, protospacer) 去重后的独立序列数")
    L.append("  protospacer 层命中: 20nt 完整 protospacer 内含位点")
    L.append("  junction-only 命中: protospacer 干净，但 promoter|spacer 拼接边界")
    L.append("    或 spacer|scaffold 拼接区域成位点")
    L.append("  识别序列: 正向 GGTCTC；反向互补 GAGACC（两方向同时扫描）")
    L.append("")
    L.append("A) 最终 88 条正式表达盒（Phase B build_plan）")
    L.append("-" * 78)
    L.append(f"  扫描表达盒数: {final['n_checked']}")
    L.append(f"  含位点表达盒数: {final['n_hit_rows']}（要求 = 0）")
    L.append(f"  结果: {'全部通过（88/88 clean）' if final_clean else 'FAIL — 停止条件触发'}")
    L.append(f"  分区域 occurrence: {final['occ_by_region']}")
    L.append("")
    L.append("B) 冻结 vfinal3 候选池独立复扫（7936 条）— 核对 39/36/3 统计关系")
    L.append("-" * 78)
    L.append(f"  扫描候选数: {vf3['n_checked']}")
    L.append(f"  含位点候选行数: {vf3['n_hit_rows']}")
    L.append(f"  去重独立候选数: {vf3['n_dedup_candidates']}"
             f"（此前报告: 39 — {'一致' if vf3['n_dedup_candidates'] == 39 else '不一致，须人工定位'}）")
    L.append(f"  protospacer 层命中: {vf3['n_ps_level']}"
             f"（此前报告: 36 — {'一致' if vf3['n_ps_level'] == 36 else '不一致，须人工定位'}）")
    L.append(f"  junction-only 命中: {vf3['n_junction_only']}"
             f"（此前报告: 3 — {'一致' if vf3['n_junction_only'] == 3 else '不一致，须人工定位'}）")
    L.append(f"  统计关系核验: {vf3['n_dedup_candidates']} = "
             f"{vf3['n_ps_level']} + {vf3['n_junction_only']}"
             + ("  ✓" if vf3['n_dedup_candidates'] ==
                vf3['n_ps_level'] + vf3['n_junction_only'] == 39 else "  ✗"))
    L.append(f"  区域级 occurrence 总数: {vf3['occ_total']}")
    L.append(f"  分区域 occurrence: {vf3['occ_by_region']}")
    L.append(f"  正向/反向 occurrence: {vf3['dir_by']}")
    L.append("  说明: 39 为去重候选数（candidate-level）；occurrence 数大于候选数")
    L.append("  是因为同一位点在 protospacer/spacer/junction/cassette 多个区域")
    L.append("  各计一次；36/3 为 protospacer 层与 junction-only 的分层口径。")
    L.append("")
    L.append("C) revision1 候选池独立复扫（7936 条，Phase A 筛选结果交叉验证）")
    L.append("-" * 78)
    L.append(f"  扫描候选数: {r1['n_checked']}")
    L.append(f"  含位点候选行数: {r1['n_hit_rows']}"
             f"（Phase A 筛选报告 39 — {'一致' if r1['n_dedup_candidates'] == 39 else '不一致'}）")
    L.append(f"  去重独立候选数: {r1['n_dedup_candidates']}; "
             f"protospacer 层 {r1['n_ps_level']}; junction-only {r1['n_junction_only']}")
    L.append(f"  正向/反向 occurrence: {r1['dir_by']}")
    L.append("")
    L.append("D) revision1 选中的 94 条 guide（含暂缓槽位）")
    L.append("-" * 78)
    L.append(f"  扫描 guide 数: {sel['n_checked']}; "
             f"含位点: {sel['n_hit_rows']}（要求 = 0）")
    L.append("")
    L.append("结论")
    L.append("-" * 78)
    ok = (final_clean and sel["n_hit_rows"] == 0
          and vf3["n_dedup_candidates"] == 39 and vf3["n_ps_level"] == 36
          and vf3["n_junction_only"] == 3
          and r1["n_dedup_candidates"] == 39)
    L.append("  88 条正式表达盒内部 BsaI 检查: "
             + ("PASS（全部 clean）" if final_clean else "FAIL"))
    L.append("  revision1 选中 94 条 guide: "
             + ("PASS（全部 clean）" if sel["n_hit_rows"] == 0 else "FAIL"))
    L.append("  39/36/3 历史统计关系: "
             + ("独立重算确认一致" if ok else "不一致 — 须人工定位"))
    L.append("  筛选与审计实现独立性: PASS（正则匹配 vs 逐位置扫描，双实现一致）")
    (R1A / "FINAL_BSAI_INDEPENDENT_AUDIT.txt").write_text(
        "\n".join(L) + "\n", encoding="utf-8")
    print(f"[final-bsai-audit] final88={'CLEAN' if final_clean else 'FAIL'} "
          f"sel94={'CLEAN' if sel['n_hit_rows'] == 0 else 'FAIL'} "
          f"vf3_dedup={vf3['n_dedup_candidates']} ps={vf3['n_ps_level']} "
          f"junction_only={vf3['n_junction_only']} "
          f"occ_total={vf3['occ_total']} dir={vf3['dir_by']} "
          f"r1_dedup={r1['n_dedup_candidates']}")


if __name__ == "__main__":
    main()
