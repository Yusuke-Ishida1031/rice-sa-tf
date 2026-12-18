# -*- coding: utf-8 -*-
"""其他家族高关联候选（11 基因）：同源扫描 + Phase A 靶点设计 + Phase B 2 盒载体设计。

候选来源：results/07_phylogeny/other_family_members.tsv 中 top20 关联靶基因数≥3
的非 Top3 家族 TF（n_targets >= 3），按 locus 排序共 11 个：
  bHLH     LOC_Os01g39330
  C2H2     LOC_Os02g45054
  HSF      LOC_Os03g12370
  NAC      LOC_Os05g10620
  Homeobox LOC_Os05g50310
  Homeobox LOC_Os06g39906
  NAC      LOC_Os07g48450
  Homeobox LOC_Os08g34010
  NAC      LOC_Os08g42400
  Homeobox LOC_Os09g24820
  Homeobox LOC_Os12g10630

步骤：
1. 同源扫描（与 modules/homology/scan_homologs.py 同一方法/阈值）→ homologs_per_TF.tsv
2. Phase A：design_targets.run_design（与 36 候选基线完全同一套算法/阈值）
   → phaseA/{guides_all_scored.tsv.gz, guides_selected.tsv,
             off_targets_selected.tsv.gz, candidate_summary.tsv}
3. Phase B：调用 design_primers.py（同一套 Method 2 一扩/判型/金门配对逻辑），
   再整理为与 coknock_4cassette / high_assoc_2cassette 统一的表结构：
   vector_plan.tsv / primers_order.tsv / amplicon_primers.tsv / vector_summary.tsv
   载体编号 SG06–SG16（延续 high_assoc 的 SG01–SG05）。

用法：python modules/crispr/design_other_family.py
（Phase A 全基因组脱靶穷举耗时约 15–25 分钟。）
Phase B 判型引物搜索翼宽 --flank 1000（默认 600 对该批高 GC 侧翼不足，
5 条 guide 在 ±600 bp 内无合格引物；±1000 bp 下原 oligo 规则全部可解）。
"""
import argparse
import csv
import gzip
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
CRISPR_DIR = ROOT / "modules" / "crispr"
sys.path.insert(0, str(CRISPR_DIR))
sys.path.insert(0, str(ROOT / "modules" / "homology"))

import design_targets as dt  # noqa: E402
from design_coknock import (  # noqa: E402
    AMP_COLS, ORDER_COLS, PLAN_COLS, SUMMARY_COLS,
    _short, _vector_digest,
)
from reference import OUT_DIR  # noqa: E402

OUT_SUBDIR = "other_family_high_assoc"
HOMOLOG_COLS = [
    "candidate", "family", "homolog_locus", "homolog_isoform", "in_candidates",
    "identity", "query_cov", "subject_cov", "class", "tandem",
    "genomic_gap_bp", "rap_symbol", "description",
]


def select_candidates(members_path):
    """other_family_members.tsv 中 n_targets >= 3 的成员（按 locus 排序）。"""
    rows = []
    with open(members_path, encoding="utf-8-sig") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            if int(row["n_targets"]) >= 3:
                rows.append(row)
    rows.sort(key=lambda r: r["tf_id"])
    return rows


def scan_homologs(rows, rap):
    """11 基因的同源扫描（与 scan_homologs.py main 相同的 SW + k-mer 方法）。"""
    import scan_homologs as sh

    prots = sh.load_proteome()
    tf_fams = sh.load_tf_families()
    locus_best = sh.best_iso_per_locus(prots)
    sh.COORDS = sh.load_locus_coords()
    ids, kh, ko = sh.build_kmer_index(prots)
    id2idx = {p: i for i, p in enumerate(ids)}
    cand_fam = {r["tf_id"]: r["family"] for r in rows}

    hom_rows = []
    for row in rows:
        g = row["tf_id"]
        fam = row["family"]
        iso = row.get("isoform_used", "")
        seq = sh.sanitize(prots[iso][0] if iso in prots else locus_best[g][1])
        fam_universe = {loc for loc in tf_fams.get(fam, []) if loc != g}
        seen = set()

        def record(loc, pid, ident, qc, sc, cls):
            if loc in seen:
                return
            seen.add(loc)
            tan, gap = sh.tandem_info(g, loc)
            sym, desc = rap.get(loc, ("", ""))
            hom_rows.append([
                g, fam, loc, pid, cand_fam.get(loc, ""),
                f"{ident:.3f}", f"{qc:.2f}", f"{sc:.2f}", cls, tan, gap,
                sym, (desc or prots[pid][2])[:150],
            ])

        # (a) exhaustive same-family TF scan
        for loc in sorted(fam_universe):
            pid, sseq, _ = locus_best[loc]
            ident, qc, sc = sh.sw_identity(seq, sh.sanitize(sseq))
            cls = sh.classify(ident, qc, sc)
            if cls != "weak":
                record(loc, pid, ident, qc, sc, cls)

        # (b) k-mer scan of the non-family proteome
        fam_idx = {id2idx[p] for p, (s, l, d) in prots.items() if l in fam_universe}
        qhash = [sh.kmer_code(seq[j:j + sh.K]) for j in range(len(seq) - sh.K + 1)]
        min_shared = max(3, int(0.03 * len(qhash)))
        for idx, _shared in sh.prefilter(qhash, kh, ko, len(ids), min_shared):
            if idx in fam_idx:
                continue
            pid = ids[idx]
            loc = prots[pid][1]
            if loc == g or loc in seen:
                continue
            ident, qc, sc = sh.sw_identity(seq, sh.sanitize(prots[pid][0]))
            cls = sh.classify(ident, qc, sc)
            if cls != "weak":
                record(loc, pid, ident, qc, sc, cls)

    hom_rows.sort(key=lambda r: (r[0], -float(r[5])))
    return hom_rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--skip-phasea", action="store_true",
                    help="reuse existing homologs_per_TF.tsv and phaseA/ outputs")
    ap.add_argument("--flank", type=int, default=1000,
                    help="Phase B amplicon primer search flank (bp, default 1000)")
    args = ap.parse_args()
    out_dir = OUT_DIR / OUT_SUBDIR
    phase_a = out_dir / "phaseA"
    phase_a.mkdir(parents=True, exist_ok=True)

    members_path = ROOT / "results" / "07_phylogeny" / "other_family_members.tsv"
    rows = select_candidates(members_path)
    print(f"[design_other_family] {len(rows)} other-family candidates (n_targets>=3)")
    for r in rows:
        print(f"  {r['tf_id']}  {r['family']:9s}  n_targets={r['n_targets']}  "
              f"isoform={r['isoform_used']}  domain={r['domain_acc']}"
              f"({r['domain_start']}-{r['domain_end']}, {r['domain_source']})")

    if not args.skip_phasea:
        # ---- 1) homology scan --------------------------------------------
        import scan_homologs as sh  # noqa: E402
        rap = sh.load_rap_symbols()
        hom_rows = scan_homologs(rows, rap)
        with open(out_dir / "homologs_per_TF.tsv", "w", newline="",
                  encoding="utf-8") as fh:
            w = csv.writer(fh, delimiter="\t")
            w.writerow(HOMOLOG_COLS)
            w.writerows(hom_rows)
        print(f"[design_other_family] homologs_per_TF.tsv: {len(hom_rows)} rows")

        # ---- 2) Phase A --------------------------------------------------
        candidates, members_custom = [], {}
        cand_tsv = phase_a / "candidates_input.tsv"
        with open(cand_tsv, "w", newline="", encoding="utf-8") as fh:
            w = csv.writer(fh, delimiter="\t")
            w.writerow(["locus", "family", "symbol", "isoform_used",
                        "pfam_domain", "domain_start", "domain_end"])
            for r in rows:
                locus = r["tf_id"]
                sym = rap.get(locus, ("", ""))[0]
                candidates.append((locus, r["family"], sym))
                members_custom[locus] = {
                    "isoform_used": r["isoform_used"],
                    "pfam_domain": r["domain_acc"],
                    "domain_start": r["domain_start"],
                    "domain_end": r["domain_end"],
                }
                w.writerow([locus, r["family"], sym, r["isoform_used"],
                            r["domain_acc"], r["domain_start"], r["domain_end"]])
        paralogs = {}
        for hr in hom_rows:
            paralogs.setdefault(hr[0], []).append((hr[2], hr[8], float(hr[5])))

        dt.run_design(candidates, members_custom, paralogs, phase_a)
    else:
        print("[design_other_family] --skip-phasea: reuse existing "
              "homologs_per_TF.tsv and phaseA/ outputs")

    # ---- 3) Phase B: design_primers with custom guides / out dir --------
    cmd = [sys.executable, str(CRISPR_DIR / "design_primers.py"),
           "--guides-tsv", str(phase_a / "guides_selected.tsv"),
           "--out-dir", str(out_dir),
           "--flank", str(args.flank),
           "--two-cassette-layout"]
    print("[design_other_family] running design_primers.py ...", flush=True)
    subprocess.run(cmd, check=True)

    # ---- 4) convert to unified vector tables ----------------------------
    with open(phase_a / "guides_selected.tsv", encoding="utf-8") as fh:
        sel = list(csv.DictReader(fh, delimiter="\t"))
    guide_by = {(r["candidate"], r["guide_no"]): r for r in sel}
    with open(phase_a / "candidate_summary.tsv", encoding="utf-8") as fh:
        summ = {r["candidate"]: r for r in csv.DictReader(fh, delimiter="\t")}
    with open(out_dir / "build_plan.tsv", encoding="utf-8") as fh:
        bp = list(csv.DictReader(fh, delimiter="\t"))
    with open(out_dir / "primers_order.tsv", encoding="utf-8") as fh:
        order_in = list(csv.DictReader(fh, delimiter="\t"))
    with open(out_dir / "amplicon_primers.tsv", encoding="utf-8") as fh:
        amp_in = list(csv.DictReader(fh, delimiter="\t"))
    with gzip.open(phase_a / "off_targets_selected.tsv.gz", "rt", encoding="utf-8") as fh:
        cocut_rows = {}
        for r in csv.DictReader(fh, delimiter="\t"):
            if r.get("cocut") == "yes":
                cocut_rows.setdefault((r["candidate"], r["protospacer"]), []).append(r)

    with open(ROOT / "results" / "05_integration" / "top20_TF_per_SA_gene.tsv",
              encoding="utf-8-sig") as fh:
        top20_counts = {}
        for r in csv.DictReader(fh, delimiter="\t"):
            top20_counts[r["tf_id"]] = top20_counts.get(r["tf_id"], 0) + 1

    genes_sorted = sorted(summ)
    vid_map = {g: f"SG{6 + i:02d}" for i, g in enumerate(genes_sorted)}
    note_row = {r["tf_id"]: r for r in rows}

    plan_rows = []
    for r in bp:
        g = r["candidate"]
        gs = guide_by[(g, r["cassette_no"])]
        plan_rows.append({
            "vector_id": vid_map[g], "vector_name": _short(g),
            "candidate": g, "family": r["family"], "symbol": r["symbol"],
            "cassette_no": r["cassette_no"], "gene_guide_no": gs["guide_no"],
            "promoter": r["promoter"], "protospacer": r["protospacer"],
            "pam": r["pam"], "chrom": gs["chrom"],
            "guide_start": gs["guide_start"], "guide_end": gs["guide_end"],
            "strand": gs["strand"], "cut_site": gs["cut_site"],
            "rs2": gs["rs2"], "gc_pct": gs["gc_pct"],
            "in_domain": gs["in_domain"], "place_rank": gs["place_rank"],
            "off_max_cfd": gs["off_max_cfd"],
            "off_max_cfd_nocut": gs["off_max_cfd_nocut"],
            "off_n_cocut": gs["off_n_cocut"],
            "primer_fwd_name": r["primer_fwd_name"],
            "primer_fwd": r["primer_fwd"],
            "primer_fwd_tm": r["primer_fwd_tm"],
            "primer_rev_name": r["primer_rev_name"],
            "primer_rev": r["primer_rev"],
            "primer_rev_tm": r["primer_rev_tm"],
            "adapter_top": r["adapter_top"],
            "adapter_bottom": r["adapter_bottom"],
            "start_base_rule": r["start_base_rule"],
            "gg_pair": r["gg_pair"], "colony_pcr_note": r["colony_pcr_note"],
        })

    order_rows = []
    for r in order_in:
        vid = vid_map.get(r["candidate"], "") if r["candidate"] else ""
        order_rows.append({
            "group": r["group"], "vector_id": vid,
            "candidate": r["candidate"], "symbol": r["symbol"],
            "item": r["item"], "name": r["name"], "seq": r["seq"],
            "len": r["len"], "tm": r["tm"], "note": r["note"],
        })

    amp_rows = []
    for r in amp_in:
        amp_rows.append({"vector_id": vid_map[r["candidate"]], **r})

    summary_rows = []
    for g in genes_sorted:
        vrows = [p for p in plan_rows if p["candidate"] == g]
        vrows.sort(key=lambda r: int(r["cassette_no"]))
        digest_enzyme, digest_note = _vector_digest(
            [r["protospacer"] for r in vrows])
        cocut_detail = []
        for r in vrows:
            for c in cocut_rows.get((g, r["protospacer"]), []):
                cocut_detail.append(
                    "%s-g%s->%s(%s,mm%s,CFD%s)" % (
                        _short(g), r["gene_guide_no"],
                        _short(c["host_locus"]), c["host_region"],
                        c["mismatches"], c["cfd"]))
        nr = note_row[g]
        note = ("single-gene 2-cassette vector; paralog_offtarget_risk=%s; "
                "domain=%s(%s %s-%s,%s)" % (
                    summ[g].get("paralog_offtarget_risk", ""),
                    nr.get("domain_acc", ""), nr.get("domain_source", ""),
                    nr.get("domain_start", ""), nr.get("domain_end", ""),
                    nr.get("domain_flag", "")))
        summary_rows.append({
            "vector_id": vid_map[g], "vector_name": _short(g),
            "genes": _short(g), "note": note,
            "n_cassettes": len(vrows),
            "cassette_order": ";".join(
                f"{_short(g)}-g{r['gene_guide_no']}" for r in vrows),
            "promoters": ";".join(r["promoter"] for r in vrows),
            "gg_pairs": ";".join(r["gg_pair"] for r in vrows),
            "digest_enzyme": digest_enzyme, "digest_note": digest_note,
            "max_off_cfd": "%.4f" % max(float(r["off_max_cfd"]) for r in vrows),
            "max_off_cfd_nocut": "%.4f" % max(
                float(r["off_max_cfd_nocut"]) for r in vrows),
            "n_cocut_sites": sum(int(r["off_n_cocut"]) for r in vrows),
            "cocut_detail": "; ".join(cocut_detail),
            "top20_target_counts": f"{_short(g)}={top20_counts.get(g, 0)}",
        })

    def _write(name, cols, rws):
        path = out_dir / name
        with open(path, "w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, cols, delimiter="\t")
            w.writeheader()
            w.writerows(rws)
        print(f"[design_other_family] {name}: {len(rws)} rows -> {path}")

    _write("vector_plan.tsv", PLAN_COLS, plan_rows)
    _write("primers_order.tsv", ORDER_COLS, order_rows)
    _write("amplicon_primers.tsv", AMP_COLS, amp_rows)
    _write("vector_summary.tsv", SUMMARY_COLS, summary_rows)
    # build_plan.tsv 是 design_primers 的中间产物，与 vector_plan.tsv 重复
    (out_dir / "build_plan.tsv").unlink(missing_ok=True)
    print(f"[design_other_family] done: {len(summary_rows)} vectors, "
          f"{len(plan_rows)} cassettes")


if __name__ == "__main__":
    main()
