# -*- coding: utf-8 -*-
"""Phase B 扩展：双基因共敲 4 盒（4 靶点）敲除载体设计。

对每个共敲基因对（每基因 2 条已选 guide、共 4 条）输出一套 pYLCRISPR/Cas9
四盒串联载体的构建方案：

- 启动子按位置固定：盒 1-4 = OsU6a / OsU6c / OsU3 / OsU6b；穷举 4! 盒序，
  依次优化起始碱基匹配、双基因相邻块、相对原始顺序的位移和确定性平局；
- 金门第二 PCR 配对（Zeng 2018 表 3，n=4）：B-R/2、2/3、3/4、4/B-L；
- Method 2 重叠 PCR 一扩引物（gR-T# / U#-T#，规则同 design_primers.py）；
- T0 判型扩增/测序引物由 optimize_coknock.py 按最终 guide 逐位点重建；
- 载体级诊断酶切：扫描 4 个表达盒内部的 MluI/SpeI 位点后给出推荐酶；
- guide 选择采用双基因联合优化：总 CFD 保留预期伙伴共切，残余 CFD 单独审计。

输出目录 results/09_crispr/coknock_4cassette/：
- vector_plan.tsv        2 载体 × 4 盒 = 8 行
- primers_order.tsv      两载体合成寡核苷酸订单（表达盒/判型/测序 + 17 条通用引物）
- amplicon_primers.tsv   4 基因的 T0 判型引物子集（阶段 B 原表过滤）
- vector_summary.tsv     载体级汇总（布局、启动子、金门配对、酶切、脱靶/共切）
- layout_candidates.tsv  每载体全部 24 种盒序及目标函数审计

用法：
python modules/crispr/optimize_coknock.py
python modules/crispr/design_coknock.py
"""
import csv
import gzip
import sys
from itertools import permutations
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "modules" / "crispr"))

from constants import (  # noqa: E402
    DIAG_SITES, SGRNA_SCAFFOLD_76, SGRNA_TERMINATOR,
)
from primer_design import (  # noqa: E402
    cassette_plan, method2_primers, tm_gc,
)
from reference import OUT_DIR  # noqa: E402

OUT_SUBDIR = "coknock_4cassette"

# 双基因同时敲除的基因对（每基因 2 条 guide、一载体 4 盒）。
# 初始顺序仅作为布局优化的位移基准，最终盒序由 24 种排列的目标函数决定。
PAIRS = [
    {
        "vector_id": "COK01",
        "genes": ["LOC_Os12g02440", "LOC_Os11g02520"],
        "note": ("near-identical redundant pair; intended partner co-cut is excluded "
                 "only from residual-CFD selection; inspect total CFD and cocut detail."),
    },
    {
        "vector_id": "COK02",
        "genes": ["LOC_Os09g25060", "LOC_Os09g25070"],
        "note": "tandem WRKY pair on Chr9; co-knockout",
    },
]

PLAN_COLS = [
    "vector_id", "vector_name", "candidate", "family", "symbol",
    "cassette_no", "gene_guide_no", "promoter", "protospacer", "pam",
    "chrom", "guide_start", "guide_end", "strand", "cut_site",
    "rs2", "gc_pct", "in_domain", "place_rank",
    "off_max_cfd", "off_max_cfd_nocut", "off_sum_cfd_nocut", "off_n_cocut",
    "primer_fwd_name", "primer_fwd", "primer_fwd_tm",
    "primer_rev_name", "primer_rev", "primer_rev_tm",
    "adapter_top", "adapter_bottom", "start_base_rule", "gg_pair",
    "colony_pcr_note",
]
ORDER_COLS = [
    "group", "vector_id", "candidate", "symbol", "item", "name",
    "seq", "len", "tm", "note",
]
AMP_COLS = [
    "vector_id", "candidate", "symbol", "guide_no", "chrom", "guide_start",
    "guide_end", "strand", "pair_no", "fwd_name", "fwd_seq", "fwd_pos",
    "fwd_tm", "rev_name", "rev_seq", "rev_pos", "rev_tm", "product_bp",
    "seq_primer_name", "seq_primer_dir", "seq_primer_seq", "seq_primer_pos",
    "seq_primer_tm",
]
SUMMARY_COLS = [
    "vector_id", "vector_name", "genes", "note", "selection_algorithm",
    "layout_algorithm", "n_layout_candidates", "n_start_base_matches",
    "n_start_base_mismatches", "n_cassettes", "cassette_order", "promoters",
    "gg_pairs", "digest_enzyme", "digest_note", "min_rs2", "mean_rs2",
    "max_off_cfd", "max_off_cfd_nocut", "sum_off_cfd_nocut",
    "n_cocut_sites", "cocut_detail", "top20_target_counts",
]
LAYOUT_ALGORITHM = "r2_exhaustive_4perm_start_base_gene_block_displacement"
LAYOUT_COLS = [
    "vector_id", "candidate_no", "layout_rank", "selected", "layout_algorithm",
    "source_index_order", "cassette_order", "promoters", "start_base_rules",
    "n_start_base_matches", "n_start_base_mismatches", "gene_blocks_adjacent",
    "total_displacement",
]


def _short(locus):
    return locus.replace("LOC_Os", "Os")


def _order(group, vector_id, candidate, symbol, name, seq, note):
    tm, gc = tm_gc(seq)
    return {
        "group": group, "vector_id": vector_id, "candidate": candidate,
        "symbol": symbol, "item": "", "name": name, "seq": seq,
        "len": len(seq), "tm": tm, "note": f"{note}; GC {gc}%",
    }


def _vector_digest(protospacers):
    """载体级诊断酶切：扫描 4 个表达盒内部（protospacer+scaffold+7T）的
    MluI / SpeI 位点。规则同 design_primers._digest_note：任一杯内出现
    MluI 即全载体改用 SpeI，出现 SpeI 即改用 MluI；两者都无则用 MluI。"""
    m_hits, s_hits = [], []
    for i, ps in enumerate(protospacers, 1):
        body = ps + SGRNA_SCAFFOLD_76 + SGRNA_TERMINATOR
        if DIAG_SITES["MluI"] in body:
            m_hits.append(str(i))
        if DIAG_SITES["SpeI"] in body:
            s_hits.append(str(i))
    check = "Cas9 check: Cas9-f/r"
    if m_hits and not s_hits:
        return "SpeI", ("vector digest: SpeI (cassette %s carries an internal "
                        "MluI site - do NOT use MluI); %s" % ("/".join(m_hits), check))
    if s_hits and not m_hits:
        return "MluI", ("vector digest: MluI (cassette %s carries an internal "
                        "SpeI site - do NOT use SpeI); %s" % ("/".join(s_hits), check))
    if m_hits and s_hits:
        return "none", ("vector digest: MluI/SpeI both carry internal site "
                        "(cassettes %s/%s); %s" % ("/".join(m_hits), "/".join(s_hits), check))
    return "MluI", f"vector digest: MluI; {check}"


def _guide_amplicons(meta, amp_by_guide):
    """引物除基因/guide_no 外必须匹配坐标和链，防止混用不同版本结果。"""
    rows = amp_by_guide.get((meta["candidate"], meta["guide_no"]), [])
    keys = ("chrom", "guide_start", "guide_end", "strand")
    rows = [r for r in rows if all(str(r[k]) == str(meta[k]) for k in keys)]
    if not rows:
        raise SystemExit(f"{meta['candidate']} g{meta['guide_no']}: "
                         "no amplicon primers matching guide coordinates")
    return rows


def _t0_note(cassettes, amp_by_guide):
    """按最终 guide 的实际 pair-1 引物生成跨基因共享提示，避免静态警告过期。"""
    by_seq = {}
    for meta in cassettes:
        rows = _guide_amplicons(meta, amp_by_guide)
        p1 = next(r for r in rows if r["pair_no"] == "1")
        for key in ("fwd_seq", "rev_seq", "seq_primer_seq"):
            by_seq.setdefault(p1[key], set()).add(meta["candidate"])
    shared = [(seq, sorted(genes)) for seq, genes in by_seq.items() if len(genes) > 1]
    if shared:
        detail = "; ".join(f"{seq} ({'/'.join(genes)})" for seq, genes in sorted(shared))
        return (" T0 pair-1 has cross-gene identical primer sequences: " + detail
                + "; interpret the partner loci jointly.")
    return " T0 pair-1 primer sequences are distinct between the partner genes."


def _adjacent_gene_blocks(cassettes):
    """True when every gene occurs in exactly one contiguous cassette block."""
    seen = set()
    previous = None
    for meta in cassettes:
        gene = meta["candidate"]
        if gene != previous:
            if gene in seen:
                return False
            seen.add(gene)
            previous = gene
    return True


def optimize_cassette_layout(cassettes, vector_id=""):
    """Exhaustively rank all 24 four-cassette layouts without changing guides.

    The promoter and Golden-Gate pairing stay attached to the cassette position.
    Objectives are lexicographic: fewest start-base mismatches, adjacent gene
    blocks, least displacement from the input order, then source-index order.
    """
    if len(cassettes) != 4:
        raise ValueError(f"expected 4 cassettes, got {len(cassettes)}")

    evaluated = []
    for candidate_no, order in enumerate(permutations(range(4)), 1):
        ordered = [cassettes[i] for i in order]
        guides = [(i + 1, r["protospacer"]) for i, r in enumerate(ordered)]
        records, gg = cassette_plan(guides, method="method2")
        mismatches = sum(r["start_base_rule"] == "mismatch" for r in records)
        adjacent = _adjacent_gene_blocks(ordered)
        displacement = sum(abs(new_i - old_i) for new_i, old_i in enumerate(order))
        objective = (mismatches, int(not adjacent), displacement, order)
        row = {
            "vector_id": vector_id,
            "candidate_no": candidate_no,
            "layout_rank": "",
            "selected": "no",
            "layout_algorithm": LAYOUT_ALGORITHM,
            "source_index_order": ";".join(str(i + 1) for i in order),
            "cassette_order": ";".join(
                f"{_short(r['candidate'])}-g{r['guide_no']}" for r in ordered),
            "promoters": ";".join(r["promoter"] for r in records),
            "start_base_rules": ";".join(r["start_base_rule"] for r in records),
            "n_start_base_matches": 4 - mismatches,
            "n_start_base_mismatches": mismatches,
            "gene_blocks_adjacent": "yes" if adjacent else "no",
            "total_displacement": displacement,
        }
        evaluated.append((objective, ordered, records, gg, row))

    evaluated.sort(key=lambda item: item[0])
    for rank, item in enumerate(evaluated, 1):
        item[-1]["layout_rank"] = rank
    evaluated[0][-1]["selected"] = "yes"
    best = evaluated[0]
    return best[1], best[2], best[3], [item[-1] for item in evaluated], best[-1]


def main():
    out_dir = OUT_DIR / OUT_SUBDIR
    opt_dir = out_dir / "optimization"
    out_dir.mkdir(parents=True, exist_ok=True)

    with open(opt_dir / "guides_optimized.tsv", encoding="utf-8") as fh:
        sel = list(csv.DictReader(fh, delimiter="\t"))
    by_gene = {}
    for r in sel:
        by_gene.setdefault(r["candidate"], []).append(r)
    for rows in by_gene.values():
        rows.sort(key=lambda r: int(r["guide_no"]))

    with open(opt_dir / "amplicon_primers.tsv", encoding="utf-8") as fh:
        amp_all = list(csv.DictReader(fh, delimiter="\t"))
    amp_by_guide = {}
    for r in amp_all:
        amp_by_guide.setdefault((r["candidate"], r["guide_no"]), []).append(r)
    for rows in amp_by_guide.values():
        rows.sort(key=lambda r: int(r["pair_no"]))

    with open(OUT_DIR / "primers_order.tsv", encoding="utf-8") as fh:
        order_all = list(csv.DictReader(fh, delimiter="\t"))
    universal_rows = [r for r in order_all if r["candidate"] == ""]

    with gzip.open(opt_dir / "off_targets_optimized.tsv.gz", "rt", encoding="utf-8") as fh:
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
    layout_rows = []
    for pair in PAIRS:
        vid = pair["vector_id"]
        genes = pair["genes"]
        cassettes = []
        for gene in genes:
            rows = by_gene.get(gene, [])
            if len(rows) != 2:
                raise SystemExit(f"{gene}: expected 2 selected guides, got {len(rows)}")
            cassettes.extend(rows)
        if len(cassettes) != 4:
            raise SystemExit(f"{vid}: expected 4 guides, got {len(cassettes)}")

        cassettes, records, gg, candidates, best_layout = optimize_cassette_layout(
            cassettes, vid)
        layout_rows.extend(candidates)
        if len({rec["promoter"] for rec in records}) != 4:
            raise SystemExit(f"{vid}: promoters are not distinct")
        for rec, meta in zip(records, cassettes):
            fwd, rev = method2_primers(rec["promoter"], meta["protospacer"])
            assert fwd == rec["primer_fwd"] and rev == rec["primer_rev"]
        digest_enzyme, digest_note = _vector_digest([r["protospacer"] for r in cassettes])
        vector_name = "+".join(_short(g) for g in genes)

        for i, (rec, meta, (pps, pgs, idx)) in enumerate(zip(records, cassettes, gg), 1):
            assert idx == i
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
                "off_sum_cfd_nocut": meta["off_sum_cfd_nocut"],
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

        # ---- oligo order: cassette primers + genotyping primers ----------
        for rec, meta in zip(records, cassettes):
            order_rows.append(_order(
                "cassette_method2", vid, meta["candidate"], meta["symbol"],
                rec["primer_fwd_name"], rec["primer_fwd"], "1st PCR fwd"))
            order_rows.append(_order(
                "cassette_method2", vid, meta["candidate"], meta["symbol"],
                rec["primer_rev_name"], rec["primer_rev"], "1st PCR rev"))

        for gene in genes:
            rows = by_gene[gene]
            symbol = rows[0]["symbol"]
            for meta in rows:
                amp_rows = _guide_amplicons(meta, amp_by_guide)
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

        # ---- vector summary ---------------------------------------------
        order_lbl = [f"{_short(meta['candidate'])}-g{meta['guide_no']}" for meta in cassettes]
        cocut_detail = []
        for meta in cassettes:
            for c in cocut_rows.get((meta["candidate"], meta["protospacer"]), []):
                cocut_detail.append(
                    "%s-g%s->%s(%s,mm%s,CFD%s)" % (
                        _short(meta["candidate"]), meta["guide_no"],
                        _short(c["host_locus"]), c["host_region"],
                        c["mismatches"], c["cfd"]))
        rs2_values = [float(r["rs2"]) for r in cassettes]
        summary_rows.append({
            "vector_id": vid, "vector_name": vector_name,
            "genes": ";".join(_short(g) for g in genes),
            "note": pair.get("note", "") + _t0_note(cassettes, amp_by_guide),
            "selection_algorithm": "r1_pair_residual_cfd",
            "layout_algorithm": LAYOUT_ALGORITHM,
            "n_layout_candidates": len(candidates),
            "n_start_base_matches": best_layout["n_start_base_matches"],
            "n_start_base_mismatches": best_layout["n_start_base_mismatches"],
            "n_cassettes": len(records),
            "cassette_order": ";".join(order_lbl),
            "promoters": ";".join(rec["promoter"] for rec in records),
            "gg_pairs": ";".join(f"{pps}/{pgs}" for pps, pgs, _ in gg),
            "digest_enzyme": digest_enzyme, "digest_note": digest_note,
            "min_rs2": "%.6f" % min(rs2_values),
            "mean_rs2": "%.6f" % (sum(rs2_values) / len(rs2_values)),
            "max_off_cfd": "%.4f" % max(float(r["off_max_cfd"]) for r in cassettes),
            "max_off_cfd_nocut": "%.4f" % max(float(r["off_max_cfd_nocut"]) for r in cassettes),
            "sum_off_cfd_nocut": "%.4f" % sum(float(r["off_sum_cfd_nocut"]) for r in cassettes),
            "n_cocut_sites": sum(int(r["off_n_cocut"]) for r in cassettes),
            "cocut_detail": "; ".join(cocut_detail),
            "top20_target_counts": ";".join(
                f"{_short(g)}={top20_counts.get(g, 0)}" for g in genes),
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
        print(f"[design_coknock] {name}: {len(rows)} rows -> {path}")

    _write("vector_plan.tsv", PLAN_COLS, plan_rows)
    _write("primers_order.tsv", ORDER_COLS, order_rows)
    _write("amplicon_primers.tsv", AMP_COLS, amp_out_rows)
    _write("vector_summary.tsv", SUMMARY_COLS, summary_rows)
    _write("layout_candidates.tsv", LAYOUT_COLS, layout_rows)
    print(f"[design_coknock] done: {len(PAIRS)} vectors, {len(plan_rows)} cassettes")


if __name__ == "__main__":
    main()
