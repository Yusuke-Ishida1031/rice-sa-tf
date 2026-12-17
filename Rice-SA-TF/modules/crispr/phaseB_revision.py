# -*- coding: utf-8 -*-
"""Build an independent Phase B revision/addendum for vfinal2.

Frozen package results/09_crispr/phaseB_vfinal2 (commit 4524051) is kept
untouched.  This revision:
  - copies build_plan.tsv unchanged
  - adds the approved third amplicon pair for LOC_Os08g43090 g2 to
    amplicon_primers.tsv (pair_no=3)
  - adds the new pair's F/R oligos to primers_order.tsv (amplicon_t0)
  - writes revision_changes.tsv + README.txt
Output dir: results/09_crispr/phaseB_vfinal2_revision/
"""
import csv
import datetime
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
CRISPR_DIR = ROOT / "modules" / "crispr"
if str(CRISPR_DIR) not in sys.path:
    sys.path.insert(0, str(CRISPR_DIR))

from primer_design import tm_gc  # noqa: E402

BASE = ROOT / "results" / "09_crispr"
FROZEN = BASE / "phaseB_vfinal2"
REV = BASE / "phaseB_vfinal2_revision"
NOW = datetime.datetime.now().strftime("%Y-%m-%d %H:%M:%S")
BASELINE_VERSION = "vfinal2 (commit 971479f)"
FROZEN_COMMIT = "4524051"
REFERENCE = "MSU release 7 on IRGSP-1.0 (Nipponbare)"

F3 = "TTTTATTTTCGAGCTCCCCT"
R3 = "AATGTACCTCATCTTACGCT"
PAIR = {
    "candidate": "LOC_Os08g43090", "symbol": "", "guide_no": "2",
    "chrom": "Chr8", "guide_start": "27238319", "guide_end": "27238338",
    "strand": "-", "pair_no": "3",
    "fwd_name": "LOC_Os08g43090-2F3", "fwd_seq": F3,
    "fwd_pos": "27237250", "fwd_tm": str(tm_gc(F3)[0]),
    "rev_name": "LOC_Os08g43090-2R3", "rev_seq": R3,
    "rev_pos": "27238475", "rev_tm": str(tm_gc(R3)[0]),
    "product_bp": "1245",
    "seq_primer_name": "LOC_Os08g43090-2SQ",
    "seq_primer_dir": "R",
    "seq_primer_seq": "CCGATTTGCCAAAATTCTGT",
    "seq_primer_pos": "27238433",
    "seq_primer_tm": "62.9",
}


def read_tsv(p):
    with open(p, encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t")), \
            list(csv.reader(open(p, encoding="utf-8"), delimiter="\t"))[0]


def write_tsv(path, cols, rows):
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t")
        w.writeheader()
        w.writerows(rows)


def main():
    REV.mkdir(parents=True, exist_ok=True)
    # build_plan unchanged
    plan, plan_cols = read_tsv(FROZEN / "build_plan.tsv")
    write_tsv(REV / "build_plan.tsv", plan_cols, plan)

    # amplicon_primers + pair3
    amp, amp_cols = read_tsv(FROZEN / "amplicon_primers.tsv")
    new_amp = []
    for r in amp:
        new_amp.append(r)
        if (r["candidate"] == PAIR["candidate"]
                and r["guide_no"] == PAIR["guide_no"]
                and r["pair_no"] == "2"):
            new_amp.append(dict(PAIR))
    if not any(r["candidate"] == PAIR["candidate"] and r["guide_no"] == PAIR["guide_no"]
               and r["pair_no"] == "3" for r in new_amp):
        raise SystemExit("failed to insert pair3")
    write_tsv(REV / "amplicon_primers.tsv", amp_cols, new_amp)

    # primers_order + F3/R3 (amplicon_t0)
    order, order_cols = read_tsv(FROZEN / "primers_order.tsv")
    gc_f = tm_gc(F3)[1]
    gc_r = tm_gc(R3)[1]
    new_rows = [
        {"group": "amplicon_t0", "candidate": "LOC_Os08g43090", "symbol": "",
         "item": "", "name": "LOC_Os08g43090-2F3", "seq": F3, "len": str(len(F3)),
         "tm": str(tm_gc(F3)[0]),
         "note": f"genotyping fwd (chrom Chr8:27237250); GC {gc_f}%; "
                 f"approved third pair (revision addendum)"},
        {"group": "amplicon_t0", "candidate": "LOC_Os08g43090", "symbol": "",
         "item": "", "name": "LOC_Os08g43090-2R3", "seq": R3, "len": str(len(R3)),
         "tm": str(tm_gc(R3)[0]),
         "note": f"genotyping rev (chrom Chr8:27238475); GC {gc_r}%; "
                 f"approved third pair (revision addendum)"},
    ]
    idx = max(i for i, r in enumerate(order)
              if r["candidate"] == "LOC_Os08g43090" and r["group"] == "amplicon_t0")
    new_order = order[:idx + 1] + new_rows + order[idx + 1:]
    write_tsv(REV / "primers_order.tsv", order_cols, new_order)

    # revision change record
    changes = [
        {"change_id": "R1", "file": "amplicon_primers.tsv",
         "change_type": "add_pair", "candidate": "LOC_Os08g43090",
         "guide_no": "2", "pair_no": "3",
         "old_value": "554 rows (2 pairs for LOC_Os08g43090 g2)",
         "new_value": "555 rows (3 pairs for LOC_Os08g43090 g2)",
         "note": f"added F3={F3}, R3={R3}, product 1245 bp; "
                 f"shared SQ LOC_Os08g43090-2SQ",
         "baseline_version": BASELINE_VERSION,
         "frozen_commit": FROZEN_COMMIT,
         "reference_genome": REFERENCE, "generated_at": NOW},
        {"change_id": "R2", "file": "primers_order.tsv",
         "change_type": "add_oligos", "candidate": "LOC_Os08g43090",
         "guide_no": "2", "pair_no": "3",
         "old_value": "487 rows (amplicon_t0 188)",
         "new_value": "489 rows (amplicon_t0 190)",
         "note": "added LOC_Os08g43090-2F3 and -2R3 in amplicon_t0",
         "baseline_version": BASELINE_VERSION,
         "frozen_commit": FROZEN_COMMIT,
         "reference_genome": REFERENCE, "generated_at": NOW},
        {"change_id": "R3", "file": "build_plan.tsv",
         "change_type": "unchanged", "candidate": "", "guide_no": "",
         "pair_no": "", "old_value": "94 rows", "new_value": "94 rows",
         "note": "no cassette primer/vector change",
         "baseline_version": BASELINE_VERSION,
         "frozen_commit": FROZEN_COMMIT,
         "reference_genome": REFERENCE, "generated_at": NOW},
    ]
    write_tsv(REV / "revision_changes.tsv",
              list(changes[0].keys()), changes)

    readme = f"""vfinal2 Phase B 修订/增补包（LOC_Os08g43090 g2 第三对扩增子引物）
==================================================================
基准版本: {BASELINE_VERSION}
冻结 Phase B 包: results/09_crispr/phaseB_vfinal2 (commit {FROZEN_COMMIT}, 未修改)
参考基因组: {REFERENCE}
生成时间: {NOW}
生成脚本: modules/crispr/phaseB_revision.py

修订内容（仅此一项）:
- LOC_Os08g43090 g2 新增第 3 对扩增子引物（原则批准）:
    F3: {F3} @ Chr8:27237250 (Tm {tm_gc(F3)[0]}, GC {tm_gc(F3)[1]}%)
    R3: {R3} @ Chr8:27238475 (Tm {tm_gc(R3)[0]}, GC {tm_gc(R3)[1]}%)
    预期产物: 1245 bp; guide cut 27238322 与共享 SQ 27238433 均在扩增子内
- amplicon_primers.tsv: 554 -> 555 行（新增 pair_no=3）
- primers_order.tsv: 487 -> 489 行（新增 F3/R3 两条 amplicon_t0）
- build_plan.tsv: 94 行不变（cassette 引物/载体设计未改动）

原有 2 对引物（F1/R1, F2/R2）全部保留；原始冻结目录 phaseB_vfinal2/ 未修改。
修订后的完整审计见 results/09_crispr/phaseB_vfinal2_revision_audit/。
"""
    (REV / "README.txt").write_text(readme, encoding="utf-8")
    print(f"[phaseB_revision] -> {REV}")
    print(f"[phaseB_revision] build_plan={len(plan)} amplicon={len(new_amp)} "
          f"primers_order={len(new_order)}")


if __name__ == "__main__":
    main()
