# -*- coding: utf-8 -*-
"""vfinal3_revision1 BsaI hard-filter scans.

Subcommands:
  scan-vfinal3    Independent re-scan of ALL vfinal3 candidates (read-only
                  input opt/vfinal3/guides_all_scored.tsv.gz) with the new
                  bsai_filter rules.  Recomputes every statistic from scratch
                  (historical counts are NOT copied).  Writes
                  vfinal3_revision1_bsai_rescan_of_vfinal3.tsv (all affected
                  candidates with region-level evidence) and
                  vfinal3_revision1_bsai_rescan_summary.txt.

  audit-revision1 Derives the formal deliverable
                  vfinal3_revision1_bsaI_filter_audit.tsv from the
                  revision1 Phase A run (opt/vfinal3_revision1) after the
                  full rerun: every candidate with a BsaI hit, with
                  selected/slot context, plus scope-level PASS counts.
"""
import argparse
import csv
import datetime
import gzip
import sys
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
CRISPR_DIR = ROOT / "modules" / "crispr"
if str(CRISPR_DIR) not in sys.path:
    sys.path.insert(0, str(CRISPR_DIR))

from bsai_filter import check_candidate  # noqa: E402
from functional_review import write_tsv  # noqa: E402

BASE = ROOT / "results" / "09_crispr"
VF3 = BASE / "opt" / "vfinal3"
VF2 = BASE / "opt" / "vfinal2"
R1 = BASE / "opt" / "vfinal3_revision1"
PA = BASE / "phaseA_vfinal3"
R1PA = BASE / "phaseA_vfinal3_revision1"
NOW = datetime.datetime.now().strftime("%Y-%m-%d %H:%M:%S")
BASELINE = "vfinal3_revision1 (vfinal3 + 6 approved replacements + internal BsaI Phase A hard filter)"
REFERENCE = "MSU release 7 on IRGSP-1.0 (Nipponbare)"


def read_gz(p):
    with gzip.open(p, "rt", encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def read_tsv(p):
    with open(p, encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


COLS = ["source", "locus", "family", "symbol", "protospacer", "pam",
        "chrom", "guide_start", "guide_end", "strand", "cut_site",
        "region_sel", "in_domain", "bad_mark", "off_max_cfd_screen",
        "ps_fwd_n", "ps_rev_n", "ps_n_sites", "hit", "n_regions_hit",
        "regions_hit", "bsai_desc", "selected_slot", "selection_impact"]


def scan_rows(rows, source):
    """Annotate every candidate row with the BsaI check; return (all, hit)."""
    out, hits = [], []
    for r in rows:
        res = check_candidate(r["protospacer"])
        rr = dict(r)
        rr["source"] = source
        rr["ps_fwd_n"] = res["ps_fwd_n"]
        rr["ps_rev_n"] = res["ps_rev_n"]
        rr["ps_n_sites"] = res["ps_n_sites"]
        rr["hit"] = res["hit"]
        rr["n_regions_hit"] = res["n_regions_hit"]
        rr["regions_hit"] = res["regions_hit"]
        rr["bsai_desc"] = res["desc"]
        out.append(rr)
        if res["excluded"]:
            hits.append(rr)
    return out, hits


def write_hit_rows(path, hits, slot_ctx, source_label):
    """slot_ctx: (locus, protospacer) -> (slot_label, impact_label)."""
    rows = []
    for r in hits:
        slot, impact = slot_ctx((r["locus"], r["protospacer"]))
        rows.append({
            "source": source_label,
            "locus": r["locus"], "family": r.get("family", ""),
            "symbol": r.get("symbol", ""),
            "protospacer": r["protospacer"], "pam": r["pam"],
            "chrom": r["chrom"], "guide_start": r["guide_start"],
            "guide_end": r["guide_end"], "strand": r["strand"],
            "cut_site": r["cut_site"], "region_sel": r.get("region_sel", ""),
            "in_domain": r.get("in_domain", ""),
            "bad_mark": r.get("bad_mark", ""),
            "off_max_cfd_screen": r.get("off_max_cfd_screen", ""),
            "ps_fwd_n": r["ps_fwd_n"], "ps_rev_n": r["ps_rev_n"],
            "ps_n_sites": r["ps_n_sites"], "hit": r["hit"],
            "n_regions_hit": r["n_regions_hit"],
            "regions_hit": r["regions_hit"], "bsai_desc": r["bsai_desc"],
            "selected_slot": slot,
            "selection_impact": impact,
        })
    write_tsv(path, COLS, rows)
    return rows


def cmd_scan_vfinal3():
    R1PA.mkdir(parents=True, exist_ok=True)
    vf3_all = read_gz(VF3 / "guides_all_scored.tsv.gz")
    vf3_sel = read_tsv(VF3 / "guides_selected.tsv")
    formal = read_tsv(PA / "formal_guides" / "guides_selected.tsv")
    vf2_sel = read_tsv(VF2 / "guides_selected.tsv")
    print(f"[bsai-scan] vfinal3 candidates: {len(vf3_all)}")

    formal_map = {(r["candidate"], r["protospacer"]): f"g{r['guide_no']}"
                  for r in formal}
    sel_map = {(r["candidate"], r["protospacer"]): f"g{r['guide_no']}"
               for r in vf3_sel}

    def ctx(key):
        if key in formal_map:
            return formal_map[key], "FORMAL_GUIDE_CARRIES_BSAI"
        if key in sel_map:
            return sel_map[key] + " (selected_not_formal)", \
                "selected_guideset_only"
        return "", "candidate_pool_only"

    _all, hits = scan_rows(vf3_all, "vfinal3_candidates_rescan")
    rows = write_hit_rows(
        R1PA / "vfinal3_revision1_bsai_rescan_of_vfinal3.tsv",
        hits, ctx, "vfinal3_candidates_rescan")

    # independent statistics (recomputed, not copied from any prior report)
    fwd_c = sum(1 for r in hits if r["ps_fwd_n"] > 0)
    rev_c = sum(1 for r in hits if r["ps_rev_n"] > 0)
    multi_c = sum(1 for r in hits if r["ps_n_sites"] >= 2)
    genes = sorted({r["locus"] for r in hits})
    slots_hit_formal = sorted({(r["locus"], r["selected_slot"]) for r in rows
                               if r["selected_slot"]})
    formal_hits = [r for r in rows if r["selected_slot"]]
    # alternative-availability screen per affected gene (informational):
    # BsaI-free candidates with screen cap <= 0.7 / <= 0.6
    alt = defaultdict(lambda: {"le07": 0, "le06": 0})
    hit_ps = {(r["locus"], r["protospacer"]) for r in rows}
    for r in vf3_all:
        if (r["locus"], r["protospacer"]) in hit_ps:
            continue
        try:
            scr = float(r.get("off_max_cfd_screen") or 9)
        except ValueError:
            continue
        if scr <= 0.7:
            alt[r["locus"]]["le07"] += 1
        if scr <= 0.6:
            alt[r["locus"]]["le06"] += 1
    vf2_hits = [r for r in vf2_sel
                if check_candidate(r["protospacer"])["excluded"]]

    lines = []
    lines.append("vfinal3 全部候选内部 BsaI 位点独立重扫（vfinal3_revision1 P0）")
    lines.append("=" * 72)
    lines.append(f"基准: {BASELINE}")
    lines.append(f"参考基因组: {REFERENCE}; 生成时间: {NOW}")
    lines.append("识别序列: 正向 GGTCTC；反向互补 GAGACC（两方向同时检查）。")
    lines.append("检查范围: 完整 protospacer(20nt)、19nt/20nt 表达 spacer 变体、")
    lines.append("4 种 pYL 启动子的 promoter|spacer 跨边界序列、spacer+scaffold+terminator 表达盒。")
    lines.append("")
    lines.append(f"候选总数（重算）: {len(vf3_all)}")
    lines.append(f"含正向位点（GGTCTC）候选数: {fwd_c}")
    lines.append(f"含反向互补位点（GAGACC）候选数: {rev_c}")
    lines.append(f"同时包含多位点（>=2 个位点）候选数: {multi_c}")
    lines.append(f"受影响候选总数（任一区域命中）: {len(hits)}")
    lines.append(f"受影响基因数: {len(genes)}")
    lines.append("受影响基因: " + "; ".join(genes))
    lines.append(f"vfinal3 正式 82 条中受影响的 guide: {len(formal_hits)}")
    for r in formal_hits:
        lines.append(f"  {r['locus']} {r['selected_slot']} {r['protospacer']} "
                     f"({r['hit']}: {r['bsai_desc'].split(';')[0]})")
    lines.append(f"受影响槽位（正式选中 guide 携带位点）: "
                 + "; ".join(f"{l} {s}" for l, s in slots_hit_formal))
    lines.append(f"vfinal2 selected 94 条中含位点 guide: {len(vf2_hits)}")
    lines.append("")
    lines.append("被过滤候选的合格替代可用性（信息性统计，非替代承诺）:")
    for g in genes:
        a = alt.get(g, {"le07": 0, "le06": 0})
        lines.append(f"  {g}: 无 BsaI 位点且 screen<=0.7 候选 {a['le07']} 条; "
                     f"screen<=0.6 候选 {a['le06']} 条")
    lines.append("")
    lines.append("正式纳入基因数影响的判定: 由 vfinal3_revision1 Phase A 全量重跑"
                 "（含 pin 替换）与状态表实际确认；本文件只提供候选层证据。")
    (R1PA / "vfinal3_revision1_bsai_rescan_summary.txt").write_text(
        "\n".join(lines) + "\n", encoding="utf-8")
    print(f"[bsai-scan] hits={len(hits)} genes={len(genes)} "
          f"formal_hits={len(formal_hits)} multi={multi_c}")


def cmd_audit_revision1():
    r1_all = read_gz(R1 / "guides_all_scored.tsv.gz")
    r1_sel = read_tsv(R1 / "guides_selected.tsv")
    formal = read_tsv(R1PA / "vfinal3_revision1_guides_formal.tsv")
    plan = read_tsv(BASE / "phaseB_vfinal3_revision1" / "build_plan.tsv")
    sel_map = {(r["candidate"], r["protospacer"]): f"g{r['guide_no']}"
               for r in r1_sel}
    formal_map = {(r["candidate"], r["protospacer"]): f"g{r['guide_no']}"
                  for r in formal}
    _all, hits = scan_rows(r1_all, "vfinal3_revision1_phaseA")

    def ctx(key):
        if key in formal_map:
            return formal_map[key], "FORMAL_GUIDE_CARRIES_BSAI"
        if key in sel_map:
            return sel_map[key] + " (selected_not_formal)", \
                "selected_guideset_only"
        return "", "candidate_pool_only"

    rows = write_hit_rows(
        R1PA / "vfinal3_revision1_bsaI_filter_audit.tsv",
        hits, ctx, "vfinal3_revision1_phaseA")
    formal_carry = [r for r in rows if r["selected_slot"]]
    plan_carry = [r["protospacer"] for r in plan
                  if check_candidate(r["protospacer"])["excluded"]]
    # scope summary rows appended as a second machine-readable file
    scope = [
        {"scope": "revision1_phaseA_all_candidates",
         "n_checked": len(r1_all), "n_with_internal_bsai": len(hits)},
        {"scope": "revision1_selected_guides",
         "n_checked": len(r1_sel), "n_with_internal_bsai": len(
             [1 for r in r1_sel
              if check_candidate(r["protospacer"])["excluded"]])},
        {"scope": "revision1_formal_guides",
         "n_checked": len(formal), "n_with_internal_bsai": len(formal_carry)},
        {"scope": "revision1_phaseB_build_plan",
         "n_checked": len(plan), "n_with_internal_bsai": len(plan_carry)},
    ]
    write_tsv(R1PA / "vfinal3_revision1_bsaI_filter_scope_counts.tsv",
              ["scope", "n_checked", "n_with_internal_bsai"], scope)
    print(f"[bsai-audit] revision1 hits={len(hits)} "
          f"formal_carry={len(formal_carry)} plan_carry={len(plan_carry)}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=["scan-vfinal3", "audit-revision1"])
    args = ap.parse_args()
    if args.cmd == "scan-vfinal3":
        cmd_scan_vfinal3()
    else:
        cmd_audit_revision1()


if __name__ == "__main__":
    main()
