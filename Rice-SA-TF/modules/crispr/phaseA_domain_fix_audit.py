# -*- coding: utf-8 -*-
"""Phase A impact analysis after the negative-strand domain coordinate fix.

Read-only for vfinal2 (971479f).  Recomputes in_domain / place_rank for all
Phase A candidates with the fixed reference.py logic, compares candidate
sorting and final selection against vfinal2, and writes an independent audit
under results/09_crispr/phaseA_domain_fix_audit/.

Corrected final selection is taken from
results/09_crispr/opt/vfinal2_domainfix_check/guides_selected.tsv (same
config as vfinal2: cov_mode=prefer, ot_key=deepspcas9, bulge_gate=True,
thresholds 0.9/0.5/0.8), run only for affected genes; unaffected genes keep
vfinal2 selection.
"""
import csv
import datetime
import gzip
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
CRISPR_DIR = ROOT / "modules" / "crispr"
if str(CRISPR_DIR) not in sys.path:
    sys.path.insert(0, str(CRISPR_DIR))

from design_iterations import load_all_candidates  # noqa: E402
from design_targets import (  # noqa: E402
    FAMILY_DOMAIN, selection_sort_key,
)
from on_target_deep import _IDX, _get_session  # noqa: E402
from reference import (  # noqa: E402
    domain_genomic_interval, load_transcripts, load_locus_transcripts, revcomp,
)

BASE = ROOT / "results" / "09_crispr"
VF2 = BASE / "opt" / "vfinal2"
CHECK = BASE / "opt" / "vfinal2_domainfix_check"
OUT = BASE / "phaseA_domain_fix_audit"
NOW = datetime.datetime.now().strftime("%Y-%m-%d %H:%M:%S")
BASELINE_VERSION = "vfinal2 (commit 971479f)"
REFERENCE = "MSU release 7 on IRGSP-1.0 (Nipponbare)"


def read_tsv(p):
    with open(p, encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def write_tsv(path, cols, rows):
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t")
        w.writeheader()
        w.writerows(rows)


def ctx30(genome, r):
    chrom_len = len(genome[r["chrom"]])
    gs, ge = int(r["guide_start"]), int(r["guide_end"])
    if r["strand"] == "+" and gs - 5 >= 0 and ge + 6 <= chrom_len:
        up = genome[r["chrom"]][gs - 5:gs - 1]
        dn = genome[r["chrom"]][ge + 3:ge + 6]
    elif r["strand"] == "-" and ge + 4 <= chrom_len and gs - 7 >= 0:
        up = revcomp(genome[r["chrom"]][ge:ge + 4])
        dn = revcomp(genome[r["chrom"]][gs - 7:gs - 4])
    else:
        return None
    ctx = up + r["protospacer"] + r["pam"] + dn
    if len(ctx) != 30 or set(ctx.upper()) - set("ACGT"):
        return None
    return ctx.upper()


def batch_deepspcas9(genome, rows):
    sess = _get_session()
    inp_name = sess.get_inputs()[0].name
    scores = [""] * len(rows)
    valid_idx, arrs = [], []
    for i, r in enumerate(rows):
        ctx = ctx30(genome, r)
        if ctx is None:
            continue
        arr = np.zeros((30, 4), dtype=np.float32)
        for j, ch in enumerate(ctx):
            arr[j, _IDX[ch]] = 1.0
        valid_idx.append(i)
        arrs.append(arr)
    for start in range(0, len(arrs), 2048):
        batch = np.stack(arrs[start:start + 2048], axis=0)
        out = sess.run(None, {inp_name: batch})[0].reshape(-1)
        for k, v in enumerate(out):
            scores[valid_idx[start + k]] = round(float(v), 3)
    return scores


def parse_span(s):
    try:
        a, b = s.replace(",", "").split("-")[:2]
        return int(a), int(b)
    except Exception:
        return None


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    cands, members, paralogs = load_all_candidates()
    tx = load_transcripts()
    by_locus = load_locus_transcripts(tx)
    genome = {}
    rows = list(csv.DictReader(
        gzip.open(VF2 / "guides_all_scored.tsv.gz", "rt", encoding="utf-8"),
        delimiter="\t"))
    for chrom in sorted({r["chrom"] for r in rows}):
        pass
    from reference import load_genome
    genome = load_genome(sorted({r["chrom"] for r in rows}))
    summ = {r["candidate"]: r for r in read_tsv(VF2 / "candidate_summary.tsv")}
    vf2_sel = read_tsv(VF2 / "guides_selected.tsv")
    vf2_sel_by_locus = defaultdict(list)
    for r in vf2_sel:
        vf2_sel_by_locus[r["candidate"]].append(r)
    for k in vf2_sel_by_locus:
        vf2_sel_by_locus[k].sort(key=lambda r: int(r["guide_no"]))

    # corrected domain spans per gene
    dom_info = {}
    for locus, fam, sym in cands:
        m = members.get(locus, {})
        iso = m.get("isoform_used", "")
        t = tx.get(iso)
        if t is None:
            continue
        acc = m.get("pfam_domain") or FAMILY_DOMAIN.get(fam)
        ds, de = int(m.get("domain_start", 0) or 0), int(m.get("domain_end", 0) or 0)
        new_span = None
        if acc and ds and de:
            lo, hi = domain_genomic_interval(t, acc, ds, de)
            new_span = (min(lo, hi), max(lo, hi))
        old_span = parse_span(summ.get(locus, {}).get("domain_span", ""))
        dom_info[locus] = {
            "isoform": iso, "strand": t.strand, "domain": acc or "",
            "domain_start": ds, "domain_end": de,
            "old_span": old_span, "new_span": new_span,
        }

    # deepspcas9 for all candidates (needed for sort ranks)
    scores = batch_deepspcas9(genome, rows)
    by_locus = defaultdict(list)
    for r, sc in zip(rows, scores):
        r["_deep"] = sc
        r["_old_in"] = (r["in_domain"] == "yes")
        r["_old_place"] = int(r["place_rank"])
        info = dom_info.get(r["locus"], {})
        t = tx.get(info.get("isoform", ""))
        cut = int(r["cut_site"])
        cds_off = t.cds_offset_of_genomic(cut) if t else None
        span = info.get("new_span")
        in_dom = bool(span and span[0] - 30 <= cut <= span[1] and cds_off is not None)
        early = cds_off is not None and cds_off <= 300
        place = 0 if in_dom else 1 if early else 2 if cds_off is not None else 3
        r["_new_in"] = in_dom
        r["_new_place"] = place
        r["_cds_off"] = cds_off
        r["_span"] = span
        by_locus[r["locus"]].append(r)

    # sort ranks old vs corrected
    for locus, rs in by_locus.items():
        def key_row(r, place, deep_key="_deep"):
            return selection_sort_key({
                "place_rank": place,
                "coverage": float(r["coverage"]),
                "deepspcas9": r[deep_key],
                "bad_mark": r["bad_mark"],
                "off_max_cfd": float(r["off_max_cfd_screen"] or 0),
                "off_sum_cfd": float(r["off_sum_cfd_screen"] or 0),
                "gc_pct": float(r["gc_pct"]),
                "cut_site": int(r["cut_site"]),
            }, cov_mode="prefer", ot_key="deepspcas9")
        order_old = sorted(range(len(rs)),
                           key=lambda i: (key_row(rs[i], rs[i]["_old_place"]),
                                          rs[i]["protospacer"]))
        order_new = sorted(range(len(rs)),
                           key=lambda i: (key_row(rs[i], rs[i]["_new_place"]),
                                          rs[i]["protospacer"]))
        for rank, i in enumerate(order_old, 1):
            rs[i]["_old_sort_rank"] = rank
        for rank, i in enumerate(order_new, 1):
            rs[i]["_new_sort_rank"] = rank

    affected_genes = sorted({r["locus"] for r in rows
                             if r["_old_in"] != r["_new_in"]
                             or r["_old_place"] != r["_new_place"]})

    # corrected selection: check dir for affected genes + vf2 for unaffected
    check_sel_by_locus = defaultdict(list)
    check_path = CHECK / "guides_selected.tsv"
    if check_path.exists():
        for r in read_tsv(check_path):
            check_sel_by_locus[r["candidate"]].append(r)
        for k in check_sel_by_locus:
            check_sel_by_locus[k].sort(key=lambda r: int(r["guide_no"]))
    corrected_sel_by_locus = {}
    for locus in summ:
        if locus in affected_genes:
            corrected_sel_by_locus[locus] = check_sel_by_locus.get(locus, [])
        else:
            corrected_sel_by_locus[locus] = vf2_sel_by_locus.get(locus, [])

    def row_out(r):
        info = dom_info.get(r["locus"], {})
        os_ = info.get("old_span")
        ns = info.get("new_span")
        return {
            "baseline_version": BASELINE_VERSION,
            "reference_genome": REFERENCE,
            "generated_at": NOW,
            "locus": r["locus"], "family": r.get("family", ""),
            "symbol": r.get("symbol", ""), "strand": r["strand"],
            "protospacer": r["protospacer"], "pam": r["pam"],
            "chrom": r["chrom"], "guide_start": r["guide_start"],
            "guide_end": r["guide_end"], "cut_site": r["cut_site"],
            "deepspcas9": r["_deep"],
            "coverage": r["coverage"], "gc_pct": r["gc_pct"],
            "off_max_cfd_screen": r["off_max_cfd_screen"],
            "off_sum_cfd_screen": r["off_sum_cfd_screen"],
            "old_domain_span": f"{os_[0]}-{os_[1]}" if os_ else "",
            "corrected_domain_span": f"{ns[0]}-{ns[1]}" if ns else "",
            "old_in_domain": "yes" if r["_old_in"] else "no",
            "corrected_in_domain": "yes" if r["_new_in"] else "no",
            "old_place_rank": r["_old_place"],
            "corrected_place_rank": r["_new_place"],
            "old_sort_rank": r["_old_sort_rank"],
            "corrected_sort_rank": r["_new_sort_rank"],
            "sort_rank_changed": "yes" if r["_old_sort_rank"] != r["_new_sort_rank"] else "no",
            "in_domain_changed": "yes" if r["_old_in"] != r["_new_in"] else "no",
            "place_rank_changed": "yes" if r["_old_place"] != r["_new_place"] else "no",
            "original_selected": r["selected"],
            "corrected_selected": "yes" if any(
                x["protospacer"] == r["protospacer"]
                for x in corrected_sel_by_locus.get(r["locus"], [])) else "no",
        }

    all_out = [row_out(r) for r in rows]
    write_tsv(OUT / "phaseA_domain_recalculation.tsv",
              list(all_out[0].keys()), all_out)

    neg_out = [row_out(r) for r in rows if r["strand"] == "-"]
    write_tsv(OUT / "phaseA_negative_strand_impact.tsv",
              list(neg_out[0].keys()) if neg_out else list(all_out[0].keys()),
              neg_out)

    # selection diff per slot (47 genes x 2 slots)
    sel_rows = []
    changed_genes = []
    for locus in sorted(summ):
        old_sel = vf2_sel_by_locus.get(locus, [])
        new_sel = corrected_sel_by_locus.get(locus, [])
        old_map = {r["guide_no"]: r for r in old_sel}
        new_map = {r["guide_no"]: r for r in new_sel}
        gene_changed = (sorted(r["protospacer"] for r in old_sel)
                        != sorted(r["protospacer"] for r in new_sel))
        if gene_changed:
            changed_genes.append(locus)
        for gno in ("1", "2"):
            o = old_map.get(gno, {})
            n = new_map.get(gno, {})
            o_ps = o.get("protospacer", "")
            n_ps = n.get("protospacer", "")
            # lookup candidate rows
            def find_row(ps):
                for r in by_locus.get(locus, []):
                    if r["protospacer"] == ps:
                        return r
                return None
            orow, nrow = find_row(o_ps), find_row(n_ps)
            sel_rows.append({
                "baseline_version": BASELINE_VERSION,
                "reference_genome": REFERENCE,
                "generated_at": NOW,
                "locus": locus, "symbol": summ[locus].get("symbol", ""),
                "family": summ[locus].get("family", ""),
                "strand": tx[summ[locus]["isoform"]].strand,
                "guide_no": gno,
                "affected_gene": "yes" if locus in affected_genes else "no",
                "old_protospacer": o_ps, "old_pam": o.get("pam", ""),
                "old_deepspcas9": o.get("deepspcas9", ""),
                "old_in_domain": (orow or {}).get("in_domain", ""),
                "old_place_rank": (orow or {}).get("place_rank", ""),
                "old_sort_rank": (orow or {}).get("_old_sort_rank", ""),
                "corrected_protospacer": n_ps, "corrected_pam": n.get("pam", ""),
                "corrected_deepspcas9": n.get("deepspcas9", ""),
                "corrected_in_domain": (("yes" if nrow["_new_in"] else "no")
                                        if nrow else ""),
                "corrected_place_rank": (nrow or {}).get("_new_place", ""),
                "corrected_sort_rank": (nrow or {}).get("_new_sort_rank", ""),
                "slot_changed": "yes" if o_ps != n_ps else "no",
                "gene_changed": "yes" if gene_changed else "no",
                "note": "",
            })
    write_tsv(OUT / "phaseA_selection_diff.tsv",
              list(sel_rows[0].keys()), sel_rows)

    # summary
    n_rows = len(rows)
    n_in_changed = sum(1 for r in rows if r["_old_in"] != r["_new_in"])
    n_place_changed = sum(1 for r in rows if r["_old_place"] != r["_new_place"])
    n_sort_changed = sum(1 for r in rows if r["_old_sort_rank"] != r["_new_sort_rank"])
    yes_to_no = [r for r in rows if r["_old_in"] and not r["_new_in"]]
    no_to_yes = [r for r in rows if not r["_old_in"] and r["_new_in"]]
    sel_affected = [r for r in vf2_sel
                    if any(x["protospacer"] == r["protospacer"]
                           and (x["in_domain"] != "yes" or int(x["place_rank"]) != 0)
                           for x in rows if x["locus"] == r["candidate"])]
    # selected guides whose own candidate row changed in_domain/place_rank
    sel_changed_flags = []
    for r in vf2_sel:
        for x in rows:
            if x["locus"] == r["candidate"] and x["protospacer"] == r["protospacer"]:
                if x["_old_in"] != x["_new_in"] or x["_old_place"] != x["_new_place"]:
                    sel_changed_flags.append((r, x))
                break
    wrong_selected = [(r, x) for r, x in sel_changed_flags
                      if x["_old_in"] and not x["_new_in"]]
    lines = []
    lines.append("Phase A 负链 domain 坐标 bug 影响分析报告")
    lines.append("=" * 72)
    lines.append(f"基准版本: {BASELINE_VERSION}")
    lines.append(f"参考基因组: {REFERENCE}")
    lines.append(f"生成时间: {NOW}")
    lines.append(f"候选总数（guides_all_scored）: {n_rows}")
    lines.append(f"受影响基因数: {len(affected_genes)}")
    lines.append("受影响基因: " + "; ".join(affected_genes))
    lines.append("")
    lines.append("1) domain 判断发生变化（in_domain yes<->no）的候选数: "
                 f"{n_in_changed} / {n_rows}")
    lines.append(f"   其中 yes->no: {len(yes_to_no)}; no->yes: {len(no_to_yes)}")
    lines.append(f"2) place_rank 发生变化的候选数: {n_place_changed} / {n_rows}")
    lines.append(f"   候选排序（sort_rank）变化数: {n_sort_changed} / {n_rows}")
    lines.append(f"3) 原最终选中 guide 中，自身 in_domain/place_rank 受影响的: "
                 f"{len(sel_changed_flags)} / {len(vf2_sel)}")
    lines.append(f"   校正后最终选点发生变化的槽位（gene×guide_no）: "
                 f"{sum(1 for r in sel_rows if r['slot_changed'] == 'yes')} / {len(sel_rows)}")
    lines.append(f"   校正后最终选点发生变化的基因: {len(changed_genes)} / {len(summ)}")
    if changed_genes:
        lines.append("   变化基因: " + "; ".join(changed_genes))
    lines.append(f"4) 原本不符合域内要求、但因 bug 被错误选中（old in_domain=yes -> "
                 f"corrected in_domain=no）的已选 guide: {len(wrong_selected)}")
    for r, x in wrong_selected:
        lines.append(f"   - {r['candidate']} {r.get('symbol','')} g{r['guide_no']} "
                     f"{r['protospacer']} cut={r['cut_site']} "
                     f"old_place={x['_old_place']} -> new_place={x['_new_place']}")
    if no_to_yes:
        lines.append("   另有 old in_domain=no -> corrected in_domain=yes 的候选: "
                     f"{len(no_to_yes)} 个（此前被错误排除在域外）")
    lines.append("")
    lines.append("5) 是否需要生成新的设计版本: "
                 + ("建议在人工批准后生成新的独立设计版本（如 vfinal3/domainfix）；"
                    "本轮不得自动覆盖 vfinal2。"
                    if changed_genes or sel_changed_flags else
                    "当前分析未发现最终选点变化；是否生成新版本仍建议人工确认。"))
    lines.append("")
    lines.append("说明: 校正后最终选点取自 opt/vfinal2_domainfix_check "
                 "(仅对受影响基因重跑，配置与 vfinal2 相同: cov_mode=prefer, "
                 "ot_key=deepspcas9, bulge_gate=True, 0.9/0.5/0.8)；未受影响基因"
                 "沿用 vfinal2 选点。vfinal2 未被修改。")
    (OUT / "phaseA_bug_impact_summary.txt").write_text(
        "\n".join(lines) + "\n", encoding="utf-8")
    print(f"[phaseA_audit] outputs -> {OUT}")
    print(f"[phaseA_audit] rows={n_rows} affected_genes={len(affected_genes)} "
          f"in_changed={n_in_changed} place_changed={n_place_changed} "
          f"sel_changed_guides={len(sel_changed_flags)} "
          f"changed_genes={len(changed_genes)}")


if __name__ == "__main__":
    main()
