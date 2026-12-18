# -*- coding: utf-8 -*-
"""Phase B 扩展：关联靶基因数≥3 的候选 TF —— 单基因双靶点（2 盒）敲除载体设计。

36 个候选 TF 中 top20 关联靶基因数≥3 的共 8 个；其中 3 个（LOC_Os09g25060、
LOC_Os09g25070、LOC_Os11g02520）已在 coknock_4cassette 的双基因共敲载体中
覆盖，本脚本覆盖剩余 5 个单基因候选（Loci 按关联靶标数/编号排列）：

  SG01 LOC_Os05g25770 (4 个)   SG02 LOC_Os01g07120 (3 个)
  SG03 LOC_Os01g60640 (3 个)   SG04 LOC_Os11g29870 (3 个)
  SG05 LOC_Os11g45850 (3 个)

每个基因 2 条已选 guide -> 2 盒载体，规则同 design_primers.py：
- 盒 1/2 启动子 OsU6a / OsU6c；金门配对 B-R/2、2/B-L；
- Method 2 重叠 PCR 一扩引物；
- T0 判型引物沿用阶段 B 原表（过滤为 5 基因子集）；
- 载体级诊断酶切（扫描 2 盒内部 MluI/SpeI）。

输出目录 results/09_crispr/high_assoc_2cassette/：
- vector_plan.tsv       5 载体 × 2 盒 = 10 行
- primers_order.tsv     5 载体合成寡核苷酸订单（含 17 条通用引物）
- amplicon_primers.tsv  5 基因的 T0 判型引物子集（阶段 B 原表过滤）
- vector_summary.tsv    载体级汇总

用法：python modules/crispr/design_high_assoc.py
"""
import csv
import gzip
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "modules" / "crispr"))
sys.path.insert(0, str(Path(__file__).resolve().parent))

from design_coknock import (  # noqa: E402
    AMP_COLS, ORDER_COLS, PLAN_COLS, SUMMARY_COLS,
    _order, _short, _vector_digest,
)
from constants import PROMOTER_LAYOUT_2  # noqa: E402
from primer_design import cassette_plan, method2_primers  # noqa: E402
from reference import OUT_DIR  # noqa: E402

OUT_SUBDIR = "high_assoc_2cassette"

# 36 候选 TF 中 top20 关联靶基因数≥3、且不在双敲共切对中的 5 个单基因
# 基因顺序 = 载体编号顺序（按关联靶标数降序，4 个的在前，同数按编号）
GENES = [
    "LOC_Os05g25770",
    "LOC_Os01g07120",
    "LOC_Os01g60640",
    "LOC_Os11g29870",
    "LOC_Os11g45850",
]


def main():
    out_dir = OUT_DIR / OUT_SUBDIR
    out_dir.mkdir(parents=True, exist_ok=True)

    with open(OUT_DIR / "guides_selected.tsv", encoding="utf-8") as fh:
        sel = list(csv.DictReader(fh, delimiter="\t"))
    by_gene = {}
    for r in sel:
        by_gene.setdefault(r["candidate"], []).append(r)
    for rows in by_gene.values():
        rows.sort(key=lambda r: int(r["guide_no"]))

    with open(OUT_DIR / "candidate_summary.tsv", encoding="utf-8") as fh:
        cand = {r["candidate"]: r for r in csv.DictReader(fh, delimiter="\t")}

    with open(OUT_DIR / "amplicon_primers.tsv", encoding="utf-8") as fh:
        amp_all = list(csv.DictReader(fh, delimiter="\t"))
    amp_by_guide = {}
    for r in amp_all:
        amp_by_guide.setdefault((r["candidate"], r["guide_no"]), []).append(r)
    for rows in amp_by_guide.values():
        rows.sort(key=lambda r: int(r["pair_no"]))

    with open(OUT_DIR / "primers_order.tsv", encoding="utf-8") as fh:
        universal_rows = [r for r in csv.DictReader(fh, delimiter="\t")
                          if r["candidate"] == ""]

    with gzip.open(OUT_DIR / "off_targets_selected.tsv.gz", "rt", encoding="utf-8") as fh:
        cocut_rows = {}
        for r in csv.DictReader(fh, delimiter="\t"):
            if r.get("cocut") == "yes":
                cocut_rows.setdefault((r["candidate"], r["protospacer"]), []).append(r)

    top20_counts = {}
    top20_path = ROOT / "results" / "05_integration" / "top20_TF_per_SA_gene.tsv"
    if top20_path.exists():
        with open(top20_path, encoding="utf-8-sig") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                top20_counts[r["tf_id"]] = top20_counts.get(r["tf_id"], 0) + 1

    plan_rows, order_rows, summary_rows, amp_out_rows = [], [], [], []
    for idx, gene in enumerate(GENES, 1):
        vid = f"SG{idx:02d}"
        rows = by_gene.get(gene, [])
        if len(rows) != 2:
            raise SystemExit(f"{gene}: expected 2 selected guides, got {len(rows)}")
        guides = [(i + 1, r["protospacer"]) for i, r in enumerate(rows)]
        records, gg = cassette_plan(guides, method="method2",
                                    promoters=PROMOTER_LAYOUT_2)
        if [rec["promoter"] for rec in records] != PROMOTER_LAYOUT_2:
            raise SystemExit(f"{vid}: unexpected promoter assignment")
        for rec, meta in zip(records, rows):
            fwd, rev = method2_primers(rec["promoter"], meta["protospacer"])
            assert fwd == rec["primer_fwd"] and rev == rec["primer_rev"]
        digest_enzyme, digest_note = _vector_digest([r["protospacer"] for r in rows])
        vector_name = _short(gene)

        for i, (rec, meta, (pps, pgs, gi)) in enumerate(zip(records, rows, gg), 1):
            assert gi == i
            plan_rows.append({
                "vector_id": vid, "vector_name": vector_name,
                "candidate": meta["candidate"], "family": meta["family"],
                "symbol": meta["symbol"],
                "cassette_no": i, "gene_guide_no": meta["guide_no"],
                "promoter": rec["promoter"], "protospacer": rec["protospacer"],
                "pam": meta["pam"], "chrom": meta["chrom"],
                "guide_start": meta["guide_start"], "guide_end": meta["guide_end"],
                "strand": meta["strand"], "cut_site": meta["cut_site"],
                "rs2": meta["rs2"], "gc_pct": meta["gc_pct"],
                "in_domain": meta["in_domain"], "place_rank": meta["place_rank"],
                "off_max_cfd": meta["off_max_cfd"],
                "off_max_cfd_nocut": meta["off_max_cfd_nocut"],
                "off_n_cocut": meta["off_n_cocut"],
                "primer_fwd_name": rec["primer_fwd_name"],
                "primer_fwd": rec["primer_fwd"],
                "primer_fwd_tm": rec["primer_fwd_tm"],
                "primer_rev_name": rec["primer_rev_name"],
                "primer_rev": rec["primer_rev"],
                "primer_rev_tm": rec["primer_rev_tm"],
                "adapter_top": rec.get("adapter_top", ""),
                "adapter_bottom": rec.get("adapter_bottom", ""),
                "start_base_rule": rec["start_base_rule"],
                "gg_pair": f"{pps}/{pgs}",
                "colony_pcr_note": (
                    f"colony PCR: SP-R + {rec['primer_rev_name']}; {digest_note}"
                ),
            })

        for rec, meta in zip(records, rows):
            order_rows.append(_order(
                "cassette_method2", vid, meta["candidate"], meta["symbol"],
                rec["primer_fwd_name"], rec["primer_fwd"], "1st PCR fwd"))
            order_rows.append(_order(
                "cassette_method2", vid, meta["candidate"], meta["symbol"],
                rec["primer_rev_name"], rec["primer_rev"], "1st PCR rev"))

        symbol = rows[0]["symbol"]
        for meta in rows:
            amp_rows = amp_by_guide[(gene, meta["guide_no"])]
            if not amp_rows:
                raise SystemExit(f"{gene} g{meta['guide_no']}: no amplicon primers")
            for r in amp_rows:
                amp_out_rows.append({"vector_id": vid, **r})
            p1 = [r for r in amp_rows if r["pair_no"] == "1"][0]
            order_rows.append(_order(
                "amplicon_t0", vid, gene, symbol,
                p1["fwd_name"], p1["fwd_seq"],
                f"genotyping fwd (chrom {p1['chrom']}:{p1['fwd_pos']})"))
            order_rows.append(_order(
                "amplicon_t0", vid, gene, symbol,
                p1["rev_name"], p1["rev_seq"],
                f"genotyping rev (chrom {p1['chrom']}:{p1['rev_pos']})"))
            if p1["seq_primer_name"] == p1["fwd_name"]:
                note = "internal seq primer (F, fallback = pair-1 fwd)"
            else:
                note = f"internal seq primer ({p1['seq_primer_dir']})"
            order_rows.append(_order(
                "amplicon_seq", vid, gene, symbol,
                p1["seq_primer_name"], p1["seq_primer_seq"], note))

        cocut_detail = []
        for meta in rows:
            for c in cocut_rows.get((meta["candidate"], meta["protospacer"]), []):
                cocut_detail.append(
                    "%s-g%s->%s(%s,mm%s,CFD%s)" % (
                        _short(meta["candidate"]), meta["guide_no"],
                        _short(c["host_locus"]), c["host_region"],
                        c["mismatches"], c["cfd"]))
        risk = cand.get(gene, {}).get("paralog_offtarget_risk", "")
        summary_rows.append({
            "vector_id": vid, "vector_name": vector_name,
            "genes": _short(gene),
            "note": f"single-gene 2-cassette vector; paralog_offtarget_risk={risk}",
            "n_cassettes": len(records),
            "cassette_order": ";".join(
                f"{_short(meta['candidate'])}-g{meta['guide_no']}" for meta in rows),
            "promoters": ";".join(rec["promoter"] for rec in records),
            "gg_pairs": ";".join(f"{pps}/{pgs}" for pps, pgs, _ in gg),
            "digest_enzyme": digest_enzyme, "digest_note": digest_note,
            "max_off_cfd": "%.4f" % max(float(r["off_max_cfd"]) for r in rows),
            "max_off_cfd_nocut": "%.4f" % max(float(r["off_max_cfd_nocut"]) for r in rows),
            "n_cocut_sites": sum(int(r["off_n_cocut"]) for r in rows),
            "cocut_detail": "; ".join(cocut_detail),
            "top20_target_counts": f"{_short(gene)}={top20_counts.get(gene, 0)}",
        })

    for r in universal_rows:
        order_rows.append({
            "group": r["group"], "vector_id": "", "candidate": "",
            "symbol": r.get("symbol", ""), "item": r.get("item", ""),
            "name": r["name"], "seq": r["seq"], "len": r["len"],
            "tm": r["tm"], "note": r["note"],
        })

    def _write(name, cols, rows):
        path = out_dir / name
        with open(path, "w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, cols, delimiter="\t")
            w.writeheader()
            w.writerows(rows)
        print(f"[design_high_assoc] {name}: {len(rows)} rows -> {path}")

    _write("vector_plan.tsv", PLAN_COLS, plan_rows)
    _write("primers_order.tsv", ORDER_COLS, order_rows)
    _write("amplicon_primers.tsv", AMP_COLS, amp_out_rows)
    _write("vector_summary.tsv", SUMMARY_COLS, summary_rows)
    print(f"[design_high_assoc] done: {len(GENES)} single-gene vectors, "
          f"{len(plan_rows)} cassettes")


if __name__ == "__main__":
    main()
