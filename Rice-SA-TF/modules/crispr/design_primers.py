# -*- coding: utf-8 -*-
"""Phase B: orderable oligo table and Golden-Gate assembly plan.

Reads results/09_crispr/guides_selected.tsv (Phase A) and produces:
- primers_order.tsv         every oligo to synthesize, grouped and ready to
                            paste into a company order form
- build_plan.tsv            per-TF vector plan: cassette order, promoter
                            rotation, Golden-Gate pairing, colony-PCR scheme
- amplicon_primers.tsv      per-TF genotyping amplicons + internal sequencing
                            primers (T0 mutation detection)

Usage: python modules/crispr/design_primers.py [--method method2]
"""
import argparse
import csv
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "modules" / "crispr"))

from reference import OUT_DIR, load_genome, load_transcripts  # noqa: E402
from constants import (  # noqa: E402
    DIAG_SITES, SGRNA_SCAFFOLD_76, SGRNA_TERMINATOR,
)
from primer_design import (  # noqa: E402
    UNIVERSAL_ORDER, cassette_plan, design_amplicon, design_seq_primer,
)

FLANK = 600           # amplicon flank around each target (bp)
PAIRS_PER_TF = 6


def log(msg):
    print(f"[design_primers] {msg}", flush=True)


def _digest_note(protospacer):
    """质粒验证酶切建议（2026-11-25 审计修复问题3）：诊断酶切依赖
    盒间引入的 MluI/SpeI 位点；若表达盒内部（protospacer+scaffold+终止子）
    恰好形成同序列位点，该酶会把表达盒从内部切开，必须换用另一酶。
    全 64 盒扫描：内部 MluI 仅 2 处（ps/scaffold 接头），无内部 SpeI。"""
    cassette = protospacer + SGRNA_SCAFFOLD_76 + SGRNA_TERMINATOR
    has_m = DIAG_SITES["MluI"] in cassette
    has_s = DIAG_SITES["SpeI"] in cassette
    check = "Cas9 check: Cas9-f/r"
    if has_m and not has_s:
        return (f"vector digest: SpeI (cassette carries an internal MluI site "
                f"at the ps/scaffold junction - do NOT use MluI); {check}")
    if has_s and not has_m:
        return (f"vector digest: MluI (cassette carries an internal SpeI site "
                f"- do NOT use SpeI); {check}")
    return f"vector digest: MluI; {check}"


ORDER_COLS = [
    "group", "candidate", "symbol", "item", "name", "seq", "len", "tm",
    "note",
]
PLAN_COLS = [
    "candidate", "family", "symbol", "cassette_no", "promoter", "protospacer",
    "pam", "primer_fwd_name", "primer_fwd", "primer_fwd_tm",
    "primer_rev_name", "primer_rev", "primer_rev_tm",
    "adapter_top", "adapter_bottom", "start_base_rule",
    "gg_pair", "colony_pcr_note",
]
AMP_COLS = [
    "candidate", "symbol", "guide_no", "chrom", "guide_start", "guide_end",
    "strand", "pair_no", "fwd_name", "fwd_seq", "fwd_pos", "fwd_tm",
    "rev_name", "rev_seq", "rev_pos", "rev_tm", "product_bp",
    "seq_primer_name", "seq_primer_dir", "seq_primer_seq", "seq_primer_pos",
    "seq_primer_tm",
]


def load_selected(path=None):
    path = Path(path) if path else OUT_DIR / "guides_selected.tsv"
    rows = []
    with open(path, encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            rows.append(row)
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--method", default="method2",
                    choices=["method2", "method1", "both"])
    ap.add_argument("--guides-tsv", default="",
                    help="optional custom guides_selected.tsv")
    ap.add_argument("--out-dir", default="",
                    help="optional output directory (default results/09_crispr)")
    ap.add_argument("--flank", type=int, default=600,
                    help="amplicon primer search flank around the target (bp, default 600)")
    args = ap.parse_args()
    flank = args.flank
    methods = {"method2", "method1"} & ({args.method} if args.method != "both"
                                        else {"method2", "method1"})
    out_dir = Path(args.out_dir) if args.out_dir else OUT_DIR
    out_dir.mkdir(parents=True, exist_ok=True)

    selected = load_selected(args.guides_tsv)
    log(f"{len(selected)} selected guides")
    by_tf = {}
    for r in selected:
        by_tf.setdefault(r["candidate"], []).append(r)
    for tf in by_tf:
        by_tf[tf].sort(key=lambda r: int(r["guide_no"]))

    tx_all = load_transcripts()
    chroms = sorted({t.chrom for t in tx_all.values()})
    genome = load_genome(chroms)

    order_rows, plan_rows, amp_rows = [], [], []
    for locus, rows in by_tf.items():
        symbol = rows[0]["symbol"]
        family = rows[0]["family"]
        guides = [(int(r["guide_no"]), r["protospacer"]) for r in rows]
        for method in sorted(methods):
            records, gg = cassette_plan(guides, method=method)
            for rec, (pps, pgs, idx) in zip(records, gg):
                plan_rows.append({
                    "candidate": locus, "family": family, "symbol": symbol,
                    "cassette_no": rec["guide_no"], "promoter": rec["promoter"],
                    "protospacer": rec["protospacer"],
                    "pam": rows[idx - 1]["pam"],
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
                        f"colony PCR: SP-R + {rec['primer_rev_name']}; "
                        + _digest_note(rec["protospacer"])),
                })
                if method == "method2":
                    order_rows.append(_order("cassette_method2", locus, symbol,
                                             rec["primer_fwd_name"],
                                             rec["primer_fwd"], "1st PCR fwd"))
                    order_rows.append(_order("cassette_method2", locus, symbol,
                                             rec["primer_rev_name"],
                                             rec["primer_rev"], "1st PCR rev"))
                else:
                    order_rows.append(_order("adapter_method1", locus, symbol,
                                             f"{rec['promoter']}T{rec['guide_no']}-F",
                                             rec["adapter_top"],
                                             "adapter top strand"))
                    order_rows.append(_order("adapter_method1", locus, symbol,
                                             f"{rec['promoter']}T{rec['guide_no']}-R",
                                             rec["adapter_bottom"],
                                             "adapter bottom strand"))

        # ---- genotyping amplicons: one per guide -----------------------
        for r in rows:
            chrom = r["chrom"]
            gs, ge = int(r["guide_start"]), int(r["guide_end"])
            seq = genome[chrom][max(0, gs - 1 - flank): ge + flank]
            off = max(0, gs - 1 - flank)   # 0-based start of seq in chrom
            t_lo = gs - off                # 1-based within seq
            t_hi = ge - off
            pairs = design_amplicon(
                seq,
                (max(1, t_lo - flank), max(1, t_lo - 120)),
                (min(len(seq), t_hi + 120), min(len(seq), t_hi + flank)),
                n_pairs=PAIRS_PER_TF,
            )
            # SQ 引物必须完整落在该 guide 全部扩增子内部：
            # 左界 = 各对 F 引物 5' 端最大值，右界 = 各对 R 结合窗右缘最小值
            # （2026-11-25 审计修复 BUG-2）
            if pairs:
                sq = design_seq_primer(
                    seq, t_lo, t_hi, r["strand"],
                    min_left=max(p["fwd_pos"] for p in pairs),
                    max_right=min(p["rev_pos"] + p["rev_len"] - 1 for p in pairs),
                )
            else:
                sq = None
            for i, p in enumerate(pairs, 1):
                # 无满足"内部全部扩增子"的共享 SQ 时，按对回退用该对自身的 F 引物
                # （结合窗必在自己扩增子内；pair 1 的 F 已在订单中，备份对按需订购）
                if sq is None:
                    sq_i = {"dir": "F", "pos": p["fwd_pos"], "len": p["fwd_len"],
                            "seq": p["fwd_seq"], "tm": p["fwd_tm"]}
                    sq_name = f"{locus}-{r['guide_no']}F{i}"
                else:
                    sq_i = sq
                    sq_name = f"{locus}-{r['guide_no']}SQ"
                amp_rows.append({
                    "candidate": locus, "symbol": symbol,
                    "guide_no": r["guide_no"], "chrom": chrom,
                    "guide_start": gs, "guide_end": ge, "strand": r["strand"],
                    "pair_no": i,
                    "fwd_name": f"{locus}-{r['guide_no']}F{i}",
                    "fwd_seq": p["fwd_seq"], "fwd_pos": off + p["fwd_pos"],
                    "fwd_tm": p["fwd_tm"],
                    "rev_name": f"{locus}-{r['guide_no']}R{i}",
                    "rev_seq": p["rev_seq"], "rev_pos": off + p["rev_pos"],
                    "rev_tm": p["rev_tm"],
                    "product_bp": p["product_bp"],
                    "seq_primer_name": sq_name,
                    "seq_primer_dir": sq_i["dir"],
                    "seq_primer_seq": sq_i["seq"],
                    "seq_primer_pos": off + sq_i["pos"],
                    "seq_primer_tm": sq_i["tm"],
                })
            if sq:
                order_rows.append(_order("amplicon_seq", locus, symbol,
                                         f"{locus}-{r['guide_no']}SQ",
                                         sq["seq"],
                                         f"internal seq primer ({sq['dir']})"))
            elif pairs:
                # BUG-B 审计修复（问题4）：回退路径同样写入订单。该 guide 无
                # 共享 SQ 时测序用 pair 1 的 F 引物，显式进 amplicon_seq 组，
                # 防止只按该组筛选下单时遗漏（Os09g25060 情形）
                order_rows.append(_order("amplicon_seq", locus, symbol,
                                         f"{locus}-{r['guide_no']}F1",
                                         pairs[0]["fwd_seq"],
                                         "internal seq primer (F, fallback = pair-1 fwd)"))

    # universal oligos once
    for grp, name, seq in UNIVERSAL_ORDER:
        order_rows.append(_order(grp, "", "", name, seq, "published, Zeng 2018 Table 2"))

    # amplicon genotyping primers are also orderable
    for r in amp_rows:
        if r["pair_no"] == 1:
            order_rows.append(_order("amplicon_t0", r["candidate"], r["symbol"],
                                     r["fwd_name"], r["fwd_seq"],
                                     f"genotyping fwd (chrom {r['chrom']}:{r['fwd_pos']})"))
            order_rows.append(_order("amplicon_t0", r["candidate"], r["symbol"],
                                     r["rev_name"], r["rev_seq"],
                                     f"genotyping rev (chrom {r['chrom']}:{r['rev_pos']})"))

    with open(out_dir / "primers_order.tsv", "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, ORDER_COLS, delimiter="\t")
        w.writeheader()
        w.writerows(order_rows)
    with open(out_dir / "build_plan.tsv", "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, PLAN_COLS, delimiter="\t")
        w.writeheader()
        w.writerows(plan_rows)
    with open(out_dir / "amplicon_primers.tsv", "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, AMP_COLS, delimiter="\t")
        w.writeheader()
        w.writerows(amp_rows)
    log(f"done: {len(order_rows)} order items, {len(plan_rows)} cassette rows, "
        f"{len(amp_rows)} amplicon pairs")


def _order(group, candidate, symbol, name, seq, note):
    tm, gc = __import__("primer_design").tm_gc(seq)
    return {"group": group, "candidate": candidate, "symbol": symbol,
            "item": "", "name": name, "seq": seq, "len": len(seq),
            "tm": tm, "note": f"{note}; GC {gc}%"}


if __name__ == "__main__":
    main()
