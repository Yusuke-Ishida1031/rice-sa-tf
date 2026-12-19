# -*- coding: utf-8 -*-
"""独立全面核验：Phase A/B 结果 + 三套新增载体设计 + 基线快照。

以原始数据（基因组 fasta / GFF3 / Pfam 注释 / all.pep 同源表）为准，不依赖
设计时的中间对象，独立复算并对比所有交付结果表。

产出（results/09_crispr/audit/）：
- audit_summary.tsv    每个检查项的 PASS/FAIL/INFO 汇总
- audit_details.tsv    失败明细（最多每项 200 条）

检查分组：
  SNAP  基线快照 manifest MD5 复核（v2.10_20261204 / v3.0_20261203）
  GUIDE 全部 selected guide（36 基线 + 11 其他家族 = 94 条）：
        序列/PAM/链/切点/GC/polyT/bad_mark/RS2/结构域归属/异构体覆盖/间距
  OFF   off_targets_selected.tsv.gz 逐行复算（genome 匹配、错配、CFD、MIT、
        宿主标注、共切标注、top-30 截断一致性）
  PRIM  build/vector plan 引物重建、启动子轮换、金门配对、酶切规则、
        primers_order 完整性、通用引物逐条比对
  AMP   amplicon_primers 逐行基因组合对、产物长度、切点包含、oligo 规则、
        SQ 引物包含性与回退逻辑、旁系窗口交叉反应
  VEC   关联靶基因≥3 的 19 个基因覆盖完整性、共敲 4 盒/单基因 2 盒规则
  EXACT （--exact）全部 94 条 guide 的 scan_exact 全基因组复核

用法：
  python modules/crispr/audit_results.py            # 快速核验（< 2 分钟）
  python modules/crispr/audit_results.py --exact    # 含全基因组精确复核（~15-25 分钟）
"""
import argparse
import csv
import gzip
import hashlib
import sys
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "modules" / "crispr"))

from cfd import cfd_score  # noqa: E402
from constants import (  # noqa: E402
    PROMOTER_START_BASE, SGRNA_SCAFFOLD_76, SGRNA_TERMINATOR,
    golden_gate_pairings,
)
from design_coknock import _vector_digest  # noqa: E402
from design_targets import GeneIndex, host_region  # noqa: E402
from on_target import mit_guide_score, mit_hit_score, rs2_score  # noqa: E402
from primer_design import (  # noqa: E402
    UNIVERSAL_ORDER, _oligo_ok, method2_primers, tm_gc,
)
from reference import (  # noqa: E402
    load_genome, load_locus_transcripts, load_transcripts, revcomp,
)
from target_engine import bad_marks, polyt_len, scaffold_pair_maxlen  # noqa: E402

BASE = ROOT / "results" / "09_crispr"
OTHER = BASE / "other_family_high_assoc"
OTHER_A = OTHER / "phaseA"
COK = BASE / "coknock_4cassette"
HA = BASE / "high_assoc_2cassette"
TOP3_REM = BASE / "top3_remaining_2cassette"
AUDIT_DIR = BASE / "audit"

PRO_SUITES = (
    ("coknock_4cassette", COK),
    ("high_assoc_2cassette", HA),
    ("other_family_high_assoc", OTHER),
    ("top3_remaining_2cassette", TOP3_REM),
)

COK_PARTNERS = {
    "LOC_Os12g02440": "LOC_Os11g02520",
    "LOC_Os11g02520": "LOC_Os12g02440",
    "LOC_Os09g25060": "LOC_Os09g25070",
    "LOC_Os09g25070": "LOC_Os09g25060",
}


def _augment_cok_summary(summ):
    """Return a copy of `summ` where the 4 COK_PARTNERS genes include their
    intended co-knockout partner in `cocut_partners` (covers COK01 + COK02)."""
    out = {}
    for locus, row in summ.items():
        if locus in COK_PARTNERS:
            partner = COK_PARTNERS[locus]
            existing = [p for p in row.get("cocut_partners", "").split(";") if p]
            existing_loci = {p.split(":")[0] for p in existing}
            if partner not in existing_loci:
                existing.append(f"{partner}:coknock_partner")
            new_row = dict(row)
            new_row["cocut_partners"] = ";".join(existing)
            out[locus] = new_row
        else:
            out[locus] = row
    return out


# --------------------------------------------------------------------- io
def read_tsv(path):
    with open(path, encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def read_gz_tsv(path):
    with gzip.open(path, "rt", encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


class Report:
    def __init__(self):
        self.summary = []
        self.details = []
        self._count = Counter()

    def check(self, cid, category, desc, checked, failures, note=""):
        """failures: list of (item, message)."""
        nfail = len(failures)
        status = "PASS" if nfail == 0 else "FAIL"
        self.summary.append({
            "check_id": cid, "category": category, "description": desc,
            "n_checked": checked, "n_failed": nfail, "status": status,
            "note": note,
        })
        for item, msg in failures[:200]:
            self.details.append({
                "check_id": cid, "item": str(item), "message": str(msg),
            })
        print(f"[{status}] {cid:10s} {desc}: {checked - nfail}/{checked}"
              + (f"  ({nfail} failed)" if nfail else ""))

    def info(self, cid, category, desc, note):
        self.summary.append({
            "check_id": cid, "category": category, "description": desc,
            "n_checked": "", "n_failed": "", "status": "INFO", "note": note,
        })
        print(f"[INFO] {cid:10s} {desc}: {note}")


# ---------------------------------------------------------------- sections
def check_snapshots(rep):
    tags = ["v2.10_20261204", "v3.0_20261203"]
    for tag in tags:
        man = ROOT / "results" / "baseline" / tag / "manifest.tsv"
        if not man.exists():
            rep.info("SNAP-" + tag, "SNAP", f"snapshot {tag}", "manifest not found (skipped)")
            continue
        rows = read_tsv(man)
        fails = []
        for r in rows:
            p = ROOT / r["path"]
            if not p.exists():
                fails.append((r["file"], "missing"))
                continue
            md5 = hashlib.md5()
            with open(p, "rb") as fh:
                for chunk in iter(lambda: fh.read(1 << 20), b""):
                    md5.update(chunk)
            if md5.hexdigest() != r["md5"]:
                fails.append((r["file"], "md5 mismatch"))
        if tag == "v2.10_20261204":
            rep.check("SNAP-v2.10", "SNAP",
                      f"baseline manifest MD5 ({tag}, current baseline)", len(rows), fails)
        else:
            # 历史快照（早于 v2.10 的 cocut 口径升级），不要求与当前文件一致
            rep.info("SNAP-" + tag.split("_")[0], "SNAP",
                     f"historical snapshot {tag} (superseded by v2.10_20261204)",
                     f"{len(rows) - len(fails)}/{len(rows)} match; expected pre-cocut state")


def _guide_checks(rep, genome, tx_all, by_locus, guides, summ, cand_set, label,
                  is_cok=False):
    """guides: list of guide dicts; summ: locus -> candidate_summary row."""
    iso_by_gene = {}
    for locus, srow in summ.items():
        iso_by_gene[locus] = (tx_all.get(srow.get("isoform", "")),
                              srow.get("domain_span", ""))

    # precompute derived fields
    seq_fail, cut_fail, comp_fail, rs2_fail, dom_fail = [], [], [], [], []
    spacing_fail, gate_fail = [], []
    by_gene = defaultdict(list)
    for r in guides:
        gid = f"{r['candidate']} g{r['guide_no']}"
        by_gene[r["candidate"]].append(r)
        chrom, gs, ge = r["chrom"], int(r["guide_start"]), int(r["guide_end"])
        ps, pam, strand = r["protospacer"], r["pam"], r["strand"]
        seq = genome[chrom]
        # --- sequence / PAM / strand ---
        ok = (len(ps) == 20 and set(ps) <= set("ACGT") and len(pam) == 3
              and pam[1:] == "GG" and ge - gs + 1 == 20)
        if ok:
            if strand == "+":
                ok = (seq[gs - 1:ge] == ps and seq[ge:ge + 3] == pam)
            else:
                ok = (revcomp(seq[gs - 1:ge]) == ps
                      and revcomp(seq[gs - 4:gs - 1]) == pam)
        if not ok:
            seq_fail.append((gid, "genome slice / PAM / strand mismatch"))
        # --- cut site ---
        expect_cut = gs + 16 if strand == "+" else ge - 16
        if int(r["cut_site"]) != expect_cut:
            cut_fail.append((gid, f"cut {r['cut_site']} != {expect_cut}"))
        # --- GC / polyT / scaffold pairing / bad mark ---
        gc = (ps.count("G") + ps.count("C")) * 100.0 / len(ps)
        polyt, pair = polyt_len(ps), scaffold_pair_maxlen(ps)
        bm = bad_marks(gc, polyt, pair)
        if (abs(float(r["gc_pct"]) - round(gc, 1)) > 1e-9
                or int(r["polyt"]) != polyt or int(r["pair_len"]) != pair
                or r["bad_mark"] != bm
                or r["start_base_rule"] != "unassigned"):
            comp_fail.append((gid, "GC/polyT/pair_len/bad_mark mismatch"))
        # --- RS2 ---
        clen = len(seq)
        if strand == "+" and gs - 5 >= 0 and ge + 6 <= clen:
            up, dn = seq[gs - 5:gs - 1], seq[ge + 3:ge + 6]
        elif strand == "-" and ge + 4 <= clen and gs - 7 >= 0:
            up, dn = revcomp(seq[ge:ge + 4]), revcomp(seq[gs - 7:gs - 4])
        else:
            up = dn = None
        calc = rs2_score(ps, up, pam, dn) if up is not None else None
        try:
            stored = float(r["rs2"])
        except ValueError:
            stored = None
        if calc is None or stored is None or abs(calc - stored) > 1e-5:
            rs2_fail.append((gid, f"rs2 stored={r['rs2']} calc={calc}"))
        # --- region / domain / place_rank / isoforms coverage ---
        iso, dom_span = iso_by_gene.get(r["candidate"], (None, ""))
        if iso is None:
            dom_fail.append((gid, "isoform missing"))
        else:
            cut = int(r["cut_site"])
            cds_off = iso.cds_offset_of_genomic(cut)
            region = iso.region_of_genomic(cut)
            in_dom = False
            if dom_span and "-" in dom_span:
                lo, hi = map(int, dom_span.split("-"))
                in_dom = bool(lo - 30 <= cut <= hi and cds_off is not None)
            early = cds_off is not None and cds_off <= 300
            place = 0 if in_dom else 1 if early else 2 if cds_off is not None else 3
            isos = by_locus.get(r["candidate"], [])
            n_hit = sum(1 for t in isos if t.region_of_genomic(cut) == "CDS")
            cov = round(n_hit / len(isos), 2) if isos else 1.0
            if (r["region_sel"] != region
                    or r["in_domain"] != ("yes" if in_dom else "no")
                    or int(r["place_rank"]) != place
                    or r["isoforms_hit"] != f"{n_hit}/{len(isos)}"
                    or abs(float(r["coverage"]) - cov) > 1e-9
                    or r["cds_offset_sel"] != ("" if cds_off is None else str(cds_off))):
                dom_fail.append((gid, f"region/domain mismatch: stored={r['region_sel']}/"
                                      f"{r['in_domain']}/{r['place_rank']} calc={region}/"
                                      f"{in_dom}/{place}"))
        # --- selection gates ---
        try:
            om, on, onocut, nn, nin = (float(r["off_max_cfd"]), float(r["off_max_cfd_nocut"]),
                                       float(r["off_sum_cfd_nocut"]), int(r["off_n_le4mm"]),
                                       int(r["off_n_cocut"]))
            cfd_gate_val = on if is_cok else om
            if (cfd_gate_val > 0.6 + 1e-9 or r["cfd_fallback"] != "no" or on > om + 1e-9
                    or int(r["off_n_cocut"]) > nn
                    or int(r["off_cocut_in_cds"]) > int(r["off_n_cocut"])
                    or not (0 < float(r["rs2"]) < 1)
                    or not (0 < float(r["mit_specificity"]) <= 100.0)):
                gate_fail.append((gid, "selection gate violation"))
        except ValueError as e:
            gate_fail.append((gid, f"parse error {e}"))

    for locus, rows in by_gene.items():
        if len(rows) != 2:
            spacing_fail.append((locus, f"guide count {len(rows)} != 2"))
            continue
        cuts = sorted(int(r["cut_site"]) for r in rows)
        if cuts[1] - cuts[0] < 50:
            spacing_fail.append((locus, f"cut spacing {cuts[1] - cuts[0]} < 50"))

    rep.check(label + "-G1", "GUIDE", f"{label} guide sequence/PAM/strand vs genome",
              len(guides), seq_fail)
    rep.check(label + "-G2", "GUIDE", f"{label} guide cut site & spacing",
              len(guides), cut_fail + spacing_fail)
    rep.check(label + "-G3", "GUIDE", f"{label} GC/polyT/pair_len/bad_mark/start_base",
              len(guides), comp_fail)
    rep.check(label + "-G4", "GUIDE", f"{label} RS2 recompute",
              len(guides), rs2_fail)
    rep.check(label + "-G5", "GUIDE", f"{label} region/domain/place_rank/coverage",
              len(guides), dom_fail)
    gate_desc = (f"{label} selection gates (CFD_nocut<=0.6, fallback=no)"
                 if is_cok else f"{label} selection gates (CFD<=0.6, fallback=no)")
    rep.check(label + "-G6", "GUIDE", gate_desc,
              len(guides), gate_fail)


def check_offtarget_rows(rep, genome, tx_all, by_locus, gene_ix, guides, rows,
                         summ, homologs, cand_set, label):
    """Row-by-row independent recomputation of reported off-target tables."""
    gmap = {(g["candidate"], g["protospacer"]): g for g in guides}
    mism_fail, genome_fail, score_fail, host_fail = [], [], [], []
    host_fails2 = []
    for i, r in enumerate(rows):
        g = gmap.get((r["candidate"], r["protospacer"]))
        if g is None:
            genome_fail.append((f"row{i}", "guide not found"))
            continue
        gid = f"{r['candidate']} g{g['guide_no']}"
        ps = g["protospacer"]
        off = r["off_protospacer"]
        chrom = r["off_chrom"]
        gs = int(r["off_guide_start"])
        ge = int(r["off_guide_end"])
        strand = r["off_strand"]
        seq = genome.get(chrom)
        if seq is None:
            genome_fail.append((gid, f"unknown chrom {chrom}"))
            continue
        if strand == "+":
            ok = seq[gs - 1:ge] == off and seq[ge:ge + 3] == r["off_pam"]
        else:
            ok = (revcomp(seq[gs - 1:ge]) == off
                  and revcomp(seq[gs - 4:gs - 1]) == r["off_pam"])
        if not ok or ge - gs + 1 != 20:
            genome_fail.append((gid, f"off-site genome mismatch {chrom}:{gs}{strand}"))
        # mismatches & desc & seed mm
        pos = [k for k, (a, b) in enumerate(zip(ps, off)) if a != b]
        desc = ";".join(f"{k + 1}{ps[k]}>{off[k]}" for k in pos)
        seed_mm = sum(1 for k in pos if 8 <= k <= 19)
        if (str(len(pos)) != r["mismatches"] or desc != r["mismatch_desc"]
                or str(seed_mm) != r["off_seed_mm"]):
            mism_fail.append((gid, f"mismatch detail {chrom}:{gs} {strand}"))
        # CFD & MIT
        calc_cfd = cfd_score(ps, off, r["off_pam"])
        try:
            stored_cfd = float(r["cfd"])
        except ValueError:
            stored_cfd = -1
        if abs(calc_cfd - stored_cfd) > 5e-5 + 1e-9:
            score_fail.append((gid, f"CFD stored={r['cfd']} calc={calc_cfd}"))
        calc_mit = round(mit_hit_score(pos), 6)
        if abs(calc_mit - float(r["mit_hit"])) > 1e-6 + 1e-9:
            score_fail.append((gid, f"MIT stored={r['mit_hit']} calc={calc_mit}"))
        # host locus / region / candidate / paralog / cocut
        host = gene_ix.host(chrom, gs)
        region = host_region(by_locus, host, gs) if host else "intergenic"
        if host != (r["host_locus"] or "") or region != r["host_region"]:
            host_fail.append((gid, f"host {chrom}:{gs} stored={r['host_locus']}/{r['host_region']} "
                                    f"calc={host}/{region}"))
        cand_set_lbl = "yes" if host in cand_set else "no"
        if cand_set_lbl != r["host_is_candidate"]:
            host_fails2.append((gid, f"host_is_candidate stored={r['host_is_candidate']} calc={cand_set_lbl}"))
        hs = summ.get(r["candidate"], {})
        partners = {p.split(":")[0] for p in hs.get("cocut_partners", "").split(";") if p}
        cocut = "yes" if host in partners else "no"
        if cocut != r["cocut"]:
            host_fails2.append((gid, f"cocut stored={r['cocut']} calc={cocut} host={host}"))
        cls_map = homologs.get(r["candidate"], {})
        if cls_map.get(host, "") != r["host_paralog_class"]:
            host_fails2.append((gid, f"paralog_class stored={r['host_paralog_class']} "
                                     f"calc={cls_map.get(host, '')} host={host}"))

    rep.check(label + "-OFF1", "OFF", f"{label} off-target genome/mismatch detail",
              len(rows), genome_fail + mism_fail)
    rep.check(label + "-OFF2", "OFF", f"{label} off-target CFD & MIT recompute",
              len(rows), score_fail)
    rep.check(label + "-OFF3", "OFF", f"{label} off-target host/cocut/paralog annotation",
              len(rows), host_fail + host_fails2)

    # truncation / aggregate consistency per guide
    by_guide = defaultdict(list)
    for r in rows:
        g = gmap.get((r["candidate"], r["protospacer"]))
        if g is not None:
            by_guide[(r["candidate"], g["guide_no"], r["protospacer"])].append(r)
    agg_fail = []
    guides_with_rows = 0
    for r in guides:
        key = (r["candidate"], r["guide_no"], r["protospacer"])
        rr = by_guide.get(key, [])
        guides_with_rows += 1
        if len(rr) > 30:
            agg_fail.append((f"{r['candidate']} g{r['guide_no']}", f"rows {len(rr)} > 30"))
        cfds = [float(x["cfd"]) for x in rr]
        if cfds != sorted(cfds, reverse=True):
            agg_fail.append((f"{r['candidate']} g{r['guide_no']}", "rows not sorted by CFD desc"))
        n_full = int(r["off_n_le4mm"])
        if n_full <= 30:
            if len(rr) != n_full:
                agg_fail.append((f"{r['candidate']} g{r['guide_no']}",
                                 f"rows={len(rr)} != off_n_le4mm={n_full}"))
            if rr and abs(max(cfds) - float(r["off_max_cfd"])) > 1e-4 + 1e-9:
                agg_fail.append((f"{r['candidate']} g{r['guide_no']}",
                                 f"max row cfd {max(cfds)} != off_max_cfd {r['off_max_cfd']}"))
            if rr and abs(sum(cfds) - float(r["off_sum_cfd"])) > 0.01 + 1e-9:
                agg_fail.append((f"{r['candidate']} g{r['guide_no']}",
                                 f"sum rows {sum(cfds):.4f} != off_sum_cfd {r['off_sum_cfd']}"))
        else:
            if len(rr) != 30:
                agg_fail.append((f"{r['candidate']} g{r['guide_no']}", f"truncated rows {len(rr)} != 30"))
            if rr and max(cfds) > float(r["off_max_cfd"]) + 1e-4:
                agg_fail.append((f"{r['candidate']} g{r['guide_no']}", "row cfd > off_max_cfd"))
            if rr and sum(cfds) > float(r["off_sum_cfd"]) + 0.01:
                agg_fail.append((f"{r['candidate']} g{r['guide_no']}",
                                 "sum of top30 rows > off_sum_cfd"))
    rep.check(label + "-OFF4", "OFF", f"{label} off-target top-30 truncation/aggregate consistency",
              guides_with_rows, agg_fail)


def check_primers(rep, guides_map, plan_path, order_path, amp_path, label,
                  is_cok=False):
    plan = read_tsv(plan_path) if plan_path.exists() else []
    order = read_tsv(order_path)
    amp = read_tsv(amp_path) if amp_path.exists() else []

    # ---------------- D1: plan primer reconstruction / promoters / GG ------
    fails, digest_fails = [], []
    vectors = defaultdict(list)
    for r in plan:
        vid = r.get("vector_id") or r["candidate"]
        vectors[vid].append(r)
    for vid, rows in vectors.items():
        rows.sort(key=lambda r: int(r["cassette_no"]))
        n = len(rows)
        exp_prom = (["OsU6a", "OsU6c", "OsU3", "OsU6b"] if n == 4
                    else ["OsU6a", "OsU6c"])
        exp_gg = [f"{a}/{b}" for a, b, _ in golden_gate_pairings(n)]
        if [r["promoter"] for r in rows] != exp_prom:
            fails.append((vid, f"promoter order {[r['promoter'] for r in rows]}"))
        if [r["gg_pair"] for r in rows] != exp_gg:
            fails.append((vid, f"gg_pair {[r['gg_pair'] for r in rows]}"))
        for i, r in enumerate(rows):
            g = guides_map.get((r["candidate"], r.get("gene_guide_no") or r["cassette_no"]))
            if g is None:
                fails.append((f"{vid}#{r['cassette_no']}", "guide not in guides_selected"))
                continue
            if r["protospacer"] != g["protospacer"] or r["pam"] != g["pam"]:
                fails.append((f"{vid}#{r['cassette_no']}", "protospacer/pam != selected guide"))
            fwd, rev = method2_primers(r["promoter"], r["protospacer"])
            if r["primer_fwd"] != fwd or r["primer_rev"] != rev:
                fails.append((f"{vid}#{r['cassette_no']}", "Method2 primer mismatch"))
            tf, _ = tm_gc(fwd)
            tr, _ = tm_gc(rev)
            if abs(float(r["primer_fwd_tm"]) - tf) > 1e-6 or abs(float(r["primer_rev_tm"]) - tr) > 1e-6:
                fails.append((f"{vid}#{r['cassette_no']}", "primer Tm mismatch"))
            rule = "ok" if r["protospacer"][0] == PROMOTER_START_BASE[r["promoter"]] else "mismatch"
            if r["start_base_rule"] != rule:
                fails.append((f"{vid}#{r['cassette_no']}", "start_base_rule mismatch"))
            # digest: per-cassette check only for baseline notes; unified plans
            # report vector-level digest (checked immediately below).
            if label == "baseline":
                body = r["protospacer"] + SGRNA_SCAFFOLD_76 + SGRNA_TERMINATOR
                if "ACGCGT" in body and "ACTAGT" not in body:
                    exp_enzyme = "SpeI"
                elif "ACTAGT" in body and "ACGCGT" not in body:
                    exp_enzyme = "MluI"
                elif "ACGCGT" in body and "ACTAGT" in body:
                    exp_enzyme = "none"
                else:
                    exp_enzyme = "MluI"
                if f"vector digest: {exp_enzyme}" not in r["colony_pcr_note"]:
                    digest_fails.append((f"{vid}#{r['cassette_no']}",
                                         f"digest note expects {exp_enzyme}: {r['colony_pcr_note'][:80]}"))
        # vector-level digest for the new unified plans (baseline notes are
        # per-cassette; the special two-vector observation is reported separately)
        if label != "baseline":
            enz, _ = _vector_digest([r["protospacer"] for r in rows])
            for r in rows:
                if f"vector digest: {enz}" not in r["colony_pcr_note"]:
                    digest_fails.append((vid, f"vector-level digest note {enz} missing"))
    rep.check(label + "-PRIM1", "PRIM", f"{label} plan primer reconstruction/promoters/GG",
              len(plan), fails)
    rep.check(label + "-PRIM2", "PRIM", f"{label} digest rule vs internal MluI/SpeI",
              len(plan), digest_fails)

    # ---------------- D2: order table completeness -------------------------
    ofail = []
    # universal rows (candidate empty)
    univ = {r["name"]: r["seq"] for r in order if r["candidate"] == ""}
    for grp, name, seq in UNIVERSAL_ORDER:
        if univ.get(name) != seq:
            ofail.append((name, "universal primer missing/mismatch in order"))
    non_univ = [r for r in order if r["candidate"] != ""]
    by_cand_name = defaultdict(list)
    for r in non_univ:
        by_cand_name[(r["candidate"], r["name"])].append(r)
    for r in plan:
        for nm, sq in ((r["primer_fwd_name"], r["primer_fwd"]),
                       (r["primer_rev_name"], r["primer_rev"])):
            hits = by_cand_name.get((r["candidate"], nm), [])
            if len(hits) != 1 or hits[0]["seq"] != sq:
                ofail.append((f"{r['candidate']} {nm}", "cassette primer missing/mismatch"))
            elif abs(float(hits[0]["tm"]) - tm_gc(sq)[0]) > 1e-6:
                ofail.append((f"{r['candidate']} {nm}", "order Tm mismatch"))
    # amplicon rows per guide: 2 t0 primers + 1 seq primer (for amplicon-bearing batches)
    guides_per_gene = defaultdict(int)
    for r in plan:
        guides_per_gene[r["candidate"]] += 1
    for g in guides_per_gene:
        n_g = guides_per_gene[g]
        n_t0 = sum(1 for r in non_univ if r["candidate"] == g and r["group"] == "amplicon_t0")
        n_sq = sum(1 for r in non_univ if r["candidate"] == g and r["group"] == "amplicon_seq")
        if n_t0 != n_g * 2:
            ofail.append((g, f"amplicon_t0 rows {n_t0} != {n_g * 2}"))
        if n_sq != n_g:
            ofail.append((g, f"amplicon_seq rows {n_sq} != {n_g}"))
    rep.check(label + "-PRIM3", "PRIM", f"{label} primers_order completeness",
              len(order), ofail)

    # ---------------- D3: amplicon primers genome validation --------------
    afail = []
    if amp:
        by_guide_amp = defaultdict(list)
        for r in amp:
            by_guide_amp[(r["candidate"], r["guide_no"])].append(r)
            chrom = r["chrom"]
            seq = genome_get(chrom)
            gs, ge = int(r["guide_start"]), int(r["guide_end"])
            fwd_p, rev_p = int(r["fwd_pos"]), int(r["rev_pos"])
            fs, rs = r["fwd_seq"], r["rev_seq"]
            ok_f = seq[fwd_p - 1:fwd_p - 1 + len(fs)] == fs
            ok_r = revcomp(seq[rev_p - 1:rev_p - 1 + len(rs)]) == rs
            if not ok_f or not ok_r:
                afail.append((f"{r['candidate']} g{r['guide_no']} p{r['pair_no']}",
                              "fwd/rev primer genome mismatch"))
            prod = rev_p + len(rs) - fwd_p
            if prod != int(r["product_bp"]) or prod < 250 or prod > 3000:
                afail.append((f"{r['candidate']} g{r['guide_no']} p{r['pair_no']}",
                              f"product_bp {r['product_bp']} calc {prod}"))
            grow = guides_map.get((r["candidate"], r["guide_no"]))
            if grow:
                cut = int(grow["cut_site"])
                if not (fwd_p <= cut <= rev_p + len(rs) - 1):
                    afail.append((f"{r['candidate']} g{r['guide_no']} p{r['pair_no']}",
                                  "cut site not inside amplicon"))
                if (int(r["guide_start"]) != int(grow["guide_start"])
                        or int(r["guide_end"]) != int(grow["guide_end"])
                        or r["strand"] != grow["strand"]):
                    afail.append((f"{r['candidate']} g{r['guide_no']}",
                                  "guide coords mismatch vs guides_selected"))
            if not _oligo_ok(fs) or not _oligo_ok(rs):
                afail.append((f"{r['candidate']} g{r['guide_no']} p{r['pair_no']}",
                              "primer fails _oligo_ok rule"))
            if abs(float(r["fwd_tm"]) - tm_gc(fs)[0]) > 1e-6 or abs(float(r["rev_tm"]) - tm_gc(rs)[0]) > 1e-6:
                afail.append((f"{r['candidate']} g{r['guide_no']}", "amplicon Tm mismatch"))
        # SQ fields: shared SQ (containment inside all pairs) or per-pair fallback (sq = pair's own F)
        for (cand, gno), rows in by_guide_amp.items():
            grow = guides_map.get((cand, gno))
            if grow is None:
                continue
            rows.sort(key=lambda x: int(x["pair_no"]))
            mleft = max(int(r["fwd_pos"]) for r in rows)
            mright = min(int(r["rev_pos"]) + len(r["rev_seq"]) - 1 for r in rows)
            is_fallback = all(r["seq_primer_name"] == r["fwd_name"] for r in rows)
            if is_fallback:
                # 无共享 SQ 的靶点：每对回退用该对自身的 F 引物
                for r in rows:
                    if (r["seq_primer_dir"] != "F"
                            or r["seq_primer_seq"] != r["fwd_seq"]
                            or r["seq_primer_pos"] != r["fwd_pos"]):
                        afail.append((f"{cand} g{gno} p{r['pair_no']}",
                                      "fallback seq primer != own pair F primer"))
            else:
                r0 = rows[0]
                nm, sdir, spos, sseq = (r0["seq_primer_name"], r0["seq_primer_dir"],
                                        int(r0["seq_primer_pos"]), r0["seq_primer_seq"])
                for r in rows:
                    if (r["seq_primer_name"], r["seq_primer_dir"], r["seq_primer_seq"],
                            r["seq_primer_pos"]) != (nm, sdir, sseq, str(spos)):
                        afail.append((f"{cand} g{gno}", "SQ fields differ between pair rows"))
                        break
                if not nm.endswith("SQ"):
                    afail.append((f"{cand} g{gno}", "non-fallback seq primer name not -SQ"))
                if not (mleft <= spos and spos + len(sseq) - 1 <= mright):
                    afail.append((f"{cand} g{gno}", "SQ outside all amplicons"))
                if sdir == "F":
                    ok = genome_get(cand_chrom(rows))[spos - 1:spos - 1 + len(sseq)] == sseq
                    if not ok or spos + len(sseq) - 1 >= int(grow["guide_start"]):
                        afail.append((f"{cand} g{gno}", "SQ(F) sequence/position invalid"))
                else:
                    ok = revcomp(genome_get(cand_chrom(rows))[spos - 1:spos - 1 + len(sseq)]) == sseq
                    if not ok or spos <= int(grow["guide_end"]):
                        afail.append((f"{cand} g{gno}", "SQ(R) sequence/position invalid"))
    rep.check(label + "-AMP1", "AMP", f"{label} amplicon primers genome/product/SQ",
              len(amp), afail)
    return amp


def genome_get(chrom):
    return GENOME[chrom]


def cand_chrom(rows):
    return rows[0]["chrom"]


def check_base_plan_digest_note(rep, plan):
    """baseline per-cassette note only flags the offending cassette; report INFO."""
    groups = defaultdict(list)
    for r in plan:
        groups[r["candidate"]].append(r)
    issues = []
    for cand, rows in groups.items():
        any_internal = any(("ACGCGT" in (r["protospacer"] + SGRNA_SCAFFOLD_76 + SGRNA_TERMINATOR))
                           for r in rows)
        for r in rows:
            if any_internal and "vector digest: MluI" in r["colony_pcr_note"]:
                issues.append(f"{cand}#{r['cassette_no']}")
    if issues:
        rep.info("PRIM-NOTE1", "PRIM",
                 "baseline vector with internal MluI: sibling cassette note still says MluI (per-cassette wording)",
                 "; ".join(issues))


def check_cross_reactivity(rep, amp_rows, homologs, label):
    """homolog-window cross-reactivity of genotyping/sequencing primers (INFO)."""
    # homolog loci per candidate from homolog map: candidate -> list loci
    hits_info = []
    by_cand = defaultdict(set)
    for r in amp_rows:
        for k in ("fwd_seq", "rev_seq", "seq_primer_seq"):
            by_cand[r["candidate"]].add(r[k])
    for cand, seqs in by_cand.items():
        hom = homologs.get(cand, {})
        # examine windows of homolog loci (+-5 kb around their transcript span)
        for hl, cls in hom.items():
            if cls not in ("close_paralog", "near_identical"):
                continue
            isos = BY_LOCUS.get(hl, [])
            if not isos:
                continue
            lo = min(e[0] for t in isos for e in t.exons) - 5000
            hi = max(e[1] for t in isos for e in t.exons) + 5000
            chrom = isos[0].chrom
            if chrom not in GENOME:
                continue
            win = GENOME[chrom][max(0, lo - 1):hi]
            for s in seqs:
                if len(s) < 15:
                    continue
                if s in win or revcomp(s) in win:
                    hits_info.append(f"{cand}<->{hl}({cls})")
                    break
    if hits_info:
        rep.info(label + "-AMP-NOTE", "AMP",
                 f"{label} genotyping primers matching a close paralog window",
                 "; ".join(sorted(set(hits_info))))


def check_vectors(rep):
    """coverage of >=3 top20 targets and new vector files consistency."""
    with open(ROOT / "results" / "05_integration" / "top20_TF_per_SA_gene.tsv",
              encoding="utf-8-sig") as fh:
        cnt = Counter(r["tf_id"] for r in csv.DictReader(fh, delimiter="\t"))
    ge3 = {k for k, v in cnt.items() if v >= 3}
    rep.check("VEC-1", "VEC", "top20 >=3 associated-target TF count (expect 19)",
              len(ge3), [] if len(ge3) == 19 else [("set", f"count={len(ge3)}")])

    base_g = read_tsv(BASE / "guides_selected.tsv")
    other_g = read_tsv(OTHER_A / "guides_selected.tsv") if (OTHER_A / "guides_selected.tsv").exists() else []
    base_genes = {r["candidate"] for r in base_g}
    other_genes = {r["candidate"] for r in other_g}
    # 载体结果目录可能不在当前分支（main 只保留前期数据）：全部缺失时跳过 VEC-2..4
    if not any((p / "vector_plan.tsv").exists()
               for p in (COK, HA, OTHER)):
        rep.info("VEC-2", "VEC", "vector plan coverage",
                 "no vector result dirs on this branch (expected on main); skipped")
        rep.info("VEC-3", "VEC", "coknock_4cassette structure & summary consistency",
                 "vector results absent; skipped")
        rep.info("VEC-4-high_assoc_2cassette", "VEC",
                 "high_assoc_2cassette structure & summary consistency",
                 "vector results absent; skipped")
        rep.info("VEC-4-other_family_high_assoc", "VEC",
                 "other_family_high_assoc structure & summary consistency",
                 "vector results absent; skipped")
        return
    fails = []
    if not ge3 <= (base_genes | other_genes):
        fails.append(("missing", ",".join(sorted(ge3 - (base_genes | other_genes)))))
    # vector plan coverage: coknock + high_assoc + other
    plans = []
    for p in [COK / "vector_plan.tsv", HA / "vector_plan.tsv",
              OTHER / "vector_plan.tsv"]:
        if p.exists():
            plans.extend(read_tsv(p))
        else:
            fails.append((p.name, "missing vector_plan.tsv"))
    plan_genes = Counter()
    for r in plans:
        plan_genes[r["candidate"]] += 1
    for g in sorted(ge3):
        exp = 4 if g in ("LOC_Os09g25060", "LOC_Os09g25070", "LOC_Os11g02520") else 2
        # 09g25060/09g25070/11g02520 in coknock have 2 cassette rows each (one per guide)
        if plan_genes.get(g, 0) != 2:
            fails.append((g, f"vector plan rows {plan_genes.get(g, 0)} != 2"))
    # partner 12g02440 present in coknock
    if plan_genes.get("LOC_Os12g02440", 0) != 2:
        fails.append(("LOC_Os12g02440", "partner missing in coknock plan"))
    rep.check("VEC-2", "VEC", "all 19 >=3-target genes + partner covered by vector plans",
              len(ge3) + 1, fails)

    # coknock structure & summary consistency
    cplan = read_tsv(COK / "vector_plan.tsv")
    csum = read_tsv(COK / "vector_summary.tsv")
    cfails = []
    if len(cplan) != 8 or len(csum) != 2:
        cfails.append(("counts", f"plan={len(cplan)} summary={len(csum)}"))
    cvecs = defaultdict(list)
    for r in cplan:
        cvecs[r["vector_id"]].append(r)
    for vid, rows in cvecs.items():
        genes = [r["candidate"] for r in rows]
        if not (genes[0] == genes[1] and genes[2] == genes[3] and genes[0] != genes[2]):
            cfails.append((vid, f"gene order {genes}"))
        if len({r["protospacer"] for r in rows}) != 4:
            cfails.append((vid, "duplicated protospacer in vector"))
        for g in {r["candidate"] for r in rows}:
            if sum(1 for r in rows if r["candidate"] == g) != 2:
                cfails.append((vid, f"{g} guide count != 2"))
        # summary consistency
        srow = [s for s in csum if s["vector_id"] == vid]
        if len(srow) != 1:
            cfails.append((vid, "summary missing"))
        else:
            s = srow[0]
            mx = max(float(r["off_max_cfd"]) for r in rows)
            if abs(float(s["max_off_cfd"]) - mx) > 1e-6:
                cfails.append((vid, f"summary max_off_cfd {s['max_off_cfd']} != {mx}"))
            if s["promoters"] != ";".join(r["promoter"] for r in rows):
                cfails.append((vid, "summary promoters mismatch"))
            if int(s["n_cocut_sites"]) != sum(int(r["off_n_cocut"]) for r in rows):
                cfails.append((vid, "summary cocut sites mismatch"))
    rep.check("VEC-3", "VEC", "coknock_4cassette structure & summary consistency",
              len(cplan) + len(csum), cfails)

    # high_assoc, other, and top3_remaining summary consistency
    for name, folder in [
        ("high_assoc_2cassette", HA),
        ("other_family_high_assoc", OTHER),
        ("top3_remaining_2cassette", TOP3_REM),
    ]:
        if not (folder / "vector_plan.tsv").exists():
            rep.info("VEC-4-" + name, "VEC", f"{name} summary consistency", "not found (skipped)")
            continue
        plan = read_tsv(folder / "vector_plan.tsv")
        summ = read_tsv(folder / "vector_summary.tsv")
        sf = []
        byv = defaultdict(list)
        for r in plan:
            byv[r["vector_id"]].append(r)
        if len(byv) != len(summ):
            sf.append((name, f"vectors {len(byv)} != summary {len(summ)}"))
        for vid, rows in byv.items():
            s = [x for x in summ if x["vector_id"] == vid]
            if len(s) != 1:
                sf.append((vid, "summary missing"))
                continue
            s = s[0]
            if len({r["candidate"] for r in rows}) != 1:
                sf.append((vid, "mixed genes in single-gene vector"))
            mx = max(float(r["off_max_cfd"]) for r in rows)
            if abs(float(s["max_off_cfd"]) - mx) > 1e-6:
                sf.append((vid, "summary max_off_cfd mismatch"))
            if s["promoters"] != ";".join(r["promoter"] for r in rows):
                sf.append((vid, "summary promoters mismatch"))
        rep.check("VEC-4-" + name, "VEC", f"{name} structure & summary consistency",
                  len(plan) + len(summ), sf)

    # Full 36-gene Top-3 family coverage across COK + HA + TOP3_REM
    if (TOP3_REM / "vector_plan.tsv").exists():
        top3_plan_cnt = Counter()
        for folder in (COK, HA, TOP3_REM):
            if (folder / "vector_plan.tsv").exists():
                for r in read_tsv(folder / "vector_plan.tsv"):
                    top3_plan_cnt[r["candidate"]] += 1
        t3_fails = []
        for g in sorted(base_genes):
            if top3_plan_cnt.get(g, 0) != 2:
                t3_fails.append((g, f"top3 vector plan rows {top3_plan_cnt.get(g, 0)} != 2"))
        rep.check("VEC-5", "VEC", "all 36 Top-3 baseline genes covered by COK+HA+TOP3_REM plans",
                  len(base_genes), t3_fails)


def check_scientific_observations(rep, base_guides, other_guides):
    """Design-level caveats that are scientifically relevant but not failures."""
    for label, gs in [("baseline", base_guides), ("other_family", other_guides)]:
        outside = [f"{r['candidate']}-g{r['guide_no']}" for r in gs if r["in_domain"] == "no"]
        if outside:
            rep.info(label + "-SCI1", "SCI",
                     f"{label} guides not breaking the annotated domain (early-CDS place_rank 1)",
                     "; ".join(outside))
        cov = [f"{r['candidate']}-g{r['guide_no']}({r['isoforms_hit']})"
               for r in gs if float(r["coverage"]) < 1]
        if cov:
            rep.info(label + "-SCI2", "SCI",
                     f"{label} guides cut in CDS of only part of annotated isoforms",
                     "; ".join(cov))
    if other_guides and (OTHER_A / "guides_all_scored.tsv.gz").exists():
        scored = read_gz_tsv(OTHER_A / "guides_all_scored.tsv.gz")
        for gene in sorted({r["candidate"] for r in other_guides if r["in_domain"] == "no"}):
            cand = [r for r in scored if r["locus"] == gene and r["in_domain"] == "yes"]
            if cand:
                m = min(float(r["off_max_cfd_screen"]) for r in cand)
                n_ok = sum(1 for r in cand if float(r["off_max_cfd_screen"]) <= 0.6)
                rep.info("OTHER-SCI3", "SCI",
                         f"{gene}: guides outside annotated domain despite in-domain candidates",
                         f"{len(cand)} in-domain candidates, min screen max-CFD={m}, "
                         f"count<=0.6: {n_ok}")
    # alt domain annotation (InterPro fallback) genes in the other-family batch
    if (ROOT / "results" / "07_phylogeny" / "other_family_members.tsv").exists():
        mem = []
        with open(ROOT / "results" / "07_phylogeny" / "other_family_members.tsv",
                  encoding="utf-8-sig") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                if r["tf_id"] in {g["candidate"] for g in other_guides} and r["domain_flag"] == "alt":
                    mem.append(f"{r['tf_id']}({r['family']}:{r['domain_acc']})")
        if mem:
            rep.info("OTHER-SCI4", "SCI",
                     "other-family genes using InterPro fallback domain annotation (domain_flag=alt)",
                     "; ".join(sorted(mem)))


def check_homolog_file(rep):
    p = OTHER / "homologs_per_TF.tsv"
    if not p.exists():
        rep.info("HOM-1", "HOM", "other-family homology table", "missing (skipped)")
        return
    rows = read_tsv(p)
    fails = []
    for r in rows:
        if r["class"] not in ("near_identical", "close_paralog", "homolog"):
            fails.append((r["candidate"], f"class {r['class']}"))
        if not (0 <= float(r["identity"]) <= 1):
            fails.append((r["candidate"], "identity out of range"))
    rep.check("HOM-1", "HOM", "other-family homology table sanity",
              len(rows), fails)


def check_exact(rep, genome, all_guides, summ, gene_ix, by_locus, label):
    from off_target import OffTargetIndex
    index = OffTargetIndex(genome)
    fails = []
    for g in all_guides:
        ps = g["protospacer"]
        gid = f"{g['candidate']} g{g['guide_no']}"
        gs = int(g["guide_start"])
        hits = [h for h in index.scan_exact(ps, 4)
                if not (h["mismatches"] == 0 and h["chrom"] == g["chrom"]
                        and abs(h["guide_start"] - gs) < 20)]
        n = len(hits)
        mx = hits[0]["cfd"] if hits else 0.0
        su = round(sum(h["cfd"] for h in hits), 4)
        n_gt = sum(1 for h in hits if h["cfd"] > 0.2)
        n_seed0 = sum(1 for h in hits
                      if sum(1 for k, (a, b) in enumerate(zip(ps, h["off_protospacer"]))
                             if a != b and 8 <= k <= 19) == 0)
        partners = {p.split(":")[0] for p in summ.get(g["candidate"], {}).get("cocut_partners", "").split(";") if p}
        hosts = [gene_ix.host(h["chrom"], h["guide_start"]) for h in hits]
        cocut_idx = [i for i, h in enumerate(hosts) if h in partners]
        risk = [i for i, h in enumerate(hosts) if h not in partners]
        n_cocut = len(cocut_idx)
        mx_nocut = max((hits[i]["cfd"] for i in risk), default=0.0)
        su_nocut = round(sum(hits[i]["cfd"] for i in risk), 4)
        cocut_cds = sum(1 for i in cocut_idx
                        if host_region(by_locus, hosts[i], hits[i]["guide_start"]) == "CDS")
        mit = round(mit_guide_score([
            mit_hit_score([k for k, (a, b) in enumerate(zip(ps, h["off_protospacer"])) if a != b])
            for h in hits]), 4)
        chk = [
            ("off_max_cfd", float(g["off_max_cfd"]), mx),
            ("off_n_le4mm", float(g["off_n_le4mm"]), n),
            ("off_sum_cfd", float(g["off_sum_cfd"]), su),
            ("off_n_gt02cfd", float(g["off_n_gt02cfd"]), n_gt),
            ("off_n_seed0", float(g["off_n_seed0"]), n_seed0),
            ("off_n_cocut", float(g["off_n_cocut"]), n_cocut),
            ("off_cocut_in_cds", float(g["off_cocut_in_cds"]), cocut_cds),
            ("off_max_cfd_nocut", float(g["off_max_cfd_nocut"]), mx_nocut),
            ("off_sum_cfd_nocut", float(g["off_sum_cfd_nocut"]), su_nocut),
            ("mit_specificity", float(g["mit_specificity"]), mit),
        ]
        for name, stored, calc in chk:
            if abs(stored - calc) > 1e-4 + 1e-9:
                fails.append((gid, f"{name} stored={stored} exact={calc}"))
    rep.check(label + "-EXACT", "EXACT", "full-genome exact off-target rescan (94 guides)",
              len(all_guides), fails)


def _check_suite_pro_qc(rep, suite_dir, label):
    """Extra Pro QC checks: 6 distinct pairs/guide, 0 duplicate ordered oligos,
    and genotyping QC thresholds (cut margin >= 80, genome copies == 1, paralog specificity)."""
    order_path = suite_dir / "primers_order.tsv"
    amp_path = suite_dir / "amplicon_primers.tsv"
    if order_path.exists() and amp_path.exists():
        order = read_tsv(order_path)
        amp = read_tsv(amp_path)
        fails = []
        non_u = [r for r in order if r["candidate"] != ""]
        seq_cnt = Counter(r["seq"] for r in non_u)
        for s, n in seq_cnt.items():
            if n > 1:
                fails.append((s[:16], f"duplicate ordered oligo count={n}"))
        by_g = defaultdict(list)
        for r in amp:
            by_g[(r["candidate"], r["guide_no"])].append(r)
        for (c, gno), rows in by_g.items():
            if len(rows) != 6:
                fails.append((f"{c} g{gno}", f"pair count {len(rows)} != 6"))
            if len({(r["fwd_seq"], r["rev_seq"]) for r in rows}) != len(rows):
                fails.append((f"{c} g{gno}", "duplicate F/R pair"))
        rep.check(label + "-AMP2", "AMP", f"{label} 6 distinct pairs/guide & 0 dup ordered oligos",
                  len(by_g) + len(non_u), fails)
    gqc_path = suite_dir / "genotyping_qc.tsv"
    if gqc_path.exists():
        gqc = read_tsv(gqc_path)
        fails = []
        for r in gqc:
            gid = f"{r['candidate']} g{r['guide_no']} p{r['pair_no']}"
            if int(r["fwd_genome_copies"]) != 1 or int(r["rev_genome_copies"]) != 1:
                fails.append((gid, "non-unique genome copy"))
            if r.get("sq_mode", "shared_SQ") == "shared_SQ" and int(r["sq_genome_copies"]) != 1:
                fails.append((gid, "SQ non-unique genome copy"))
            if int(r["sq_dist_to_target"]) < 65 or int(r["sq_dist_to_target"]) > 700:
                fails.append((gid, f"SQ dist {r['sq_dist_to_target']} outside Sanger [65,700]"))
            if int(r["cut_margin_fwd"]) < 80 or int(r["cut_margin_rev"]) < 80:
                fails.append((gid, "cut margin < 80 bp"))
            if int(r["fwd_paralog_pmm"]) < 1 or int(r["rev_paralog_pmm"]) < 1:
                fails.append((gid, "paralog 3' mismatch < 1"))
            if str(r.get("pair_no", "")) == "1" and r.get("pair_3p_dimer_dg", "") != "":
                d_run = int(r["pair_3p_dimer_run"]) if r.get("pair_3p_dimer_run", "") != "" else 0
                d_dg = float(r["pair_3p_dimer_dg"])
                if d_run >= 4 and d_dg <= -4.0:
                    fails.append((gid, f"severe Pair-1 3' dimer (run={d_run}, dG={d_dg})"))
        rep.check(label + "-AMP3", "AMP", f"{label} genotyping Pro QC (genome-unique, paralog-3', margin>=80)",
                  len(gqc), fails)


def _check_pro_assembled_vectors(rep):
    """Independently re-parse all assembled circular .gb plasmids & verify digests/overhangs/seq."""
    pro_dir = BASE / "pro_design"
    vec_dir = pro_dir / "vectors"
    if not vec_dir.exists():
        return
    try:
        from Bio import SeqIO
        from vector_assembler_zeng2018 import (
            BACKBONE_PLASMIDS, PLASMID_DIR, _find_circular_sites, _find_all,
            _digest_circular,
        )
        from constants import DIAG_SITES, PRIMER_SP_L1, PRIMER_SP_R
    except Exception as e:
        rep.info("PRO-VEC", "VEC", "Pro assembled vectors", f"import skipped: {e}")
        return

    dig_rows = read_tsv(pro_dir / "digest_plan.tsv") if (pro_dir / "digest_plan.tsv").exists() else []
    gb_fails = []
    for r in dig_rows:
        gbp = vec_dir / r["gb_file"]
        if not gbp.exists():
            gb_fails.append((r["gb_file"], "missing .gb"))
            continue
        rec = SeqIO.read(str(gbp), "genbank")
        seq = str(rec.seq).upper()
        if len(seq) != int(r["length_bp"]):
            gb_fails.append((r["gb_file"], f"len {len(seq)} != {r['length_bp']}"))
        bsai = len(_find_circular_sites(seq, "GGTCTC")) + len(_find_circular_sites(seq, "GAGACC"))
        if bsai != 0:
            gb_fails.append((r["gb_file"], f"remaining BsaI sites={bsai}"))
        if len(_find_all(seq, PRIMER_SP_L1)) != 1 or len(_find_all(seq, revcomp(PRIMER_SP_R))) != 1:
            gb_fails.append((r["gb_file"], "SP-L1/SP-R binding count != 1"))
        if ";".join(map(str, _digest_circular(seq, "GGCGCGCC"))) != r["asci_frags_bp"]:
            gb_fails.append((r["gb_file"], "AscI digest mismatch"))
        if ";".join(map(str, _digest_circular(seq, DIAG_SITES["MluI"]))) != r["mlui_frags_bp"]:
            gb_fails.append((r["gb_file"], "MluI digest mismatch"))
    rep.check("PRO-VEC1", "VEC",
              f"{len(dig_rows)} assembled circular .gb plasmids (len, 0 BsaI, SP-L1/R, AscI/MluI)",
              len(dig_rows), gb_fails)

    if (pro_dir / "overhang_audit.tsv").exists():
        ov = read_tsv(pro_dir / "overhang_audit.tsv")
        ov_fails = [(r["vector_id"], "Potapov overhang audit failed")
                    for r in ov if r["potapov_audit"] != "PASS"]
        rep.check("PRO-VEC2", "VEC", "Potapov 2018 Golden Gate 4-nt overhang orthogonality",
                  len(ov), ov_fails)

    if (pro_dir / "sequencing_plan.tsv").exists():
        sp = read_tsv(pro_dir / "sequencing_plan.tsv")
        sp_fails = [(f"{r['vector_id']}#{r['cassette_no']}", f"read_dist={r['read_dist_bp']}")
                    for r in sp if r["readable_le800bp"] != "PASS"]
        rep.check("PRO-VEC3", "VEC", "Zeng 2018 Sanger sequencing plan (all cassettes <=800 bp)",
                  len(sp), sp_fails)


def _check_pro_span(rep, genome):
    """PRO-SPAN: verify span_primers.tsv covers all Pro target genes + COK02_Chr9_16kb,
    exact genome slices, wt_product_bp <= 3000 (non-tandem), cut margins >= 80, exact copies == 1."""
    from genotyping_pro import batch_genome_exact_counts

    active_suites = [(n, d) for n, d in PRO_SUITES if (d / "guides_selected.tsv").exists()]
    expected_genes = set()
    for _sname, sdir in active_suites:
        for r in read_tsv(sdir / "guides_selected.tsv"):
            expected_genes.add(r["candidate"])
    expected_labels = expected_genes | {"COK02_Chr9_16kb"}
    exp_n = len(expected_labels)

    span_rows = []
    fails = []
    for sname, sdir in active_suites:
        sp = sdir / "span_primers.tsv"
        if not sp.exists():
            fails.append((sname, "missing span_primers.tsv"))
            continue
        for r in read_tsv(sp):
            span_rows.append((sname, r))

    seen_labels = set()
    oligos = set()
    for sname, r in span_rows:
        lbl = r.get("label") or r.get("candidate", "")
        seen_labels.add(lbl)
        chrom = r["chrom"]
        seq = genome.get(chrom)
        if seq is None:
            fails.append((lbl, f"unknown chrom {chrom}"))
            continue
        fs, rs = r["fwd_seq"].upper(), r["rev_seq"].upper()
        oligos.add(fs)
        oligos.add(rs)
        fp, rp = int(r["fwd_pos"]), int(r["rev_pos"])
        ok_f = seq[fp - 1:fp - 1 + len(fs)] == fs
        ok_r = revcomp(seq[rp - 1:rp - 1 + len(rs)]) == rs
        if not ok_f or not ok_r:
            fails.append((lbl, f"span primer genome slice mismatch ({chrom}:{fp}/{rp})"))
        wt_bp = rp + len(rs) - fp
        stored_wt = int(r["wt_product_bp"])
        if wt_bp != stored_wt:
            fails.append((lbl, f"wt_product_bp stored={stored_wt} calc={wt_bp}"))
        is_tandem = (r.get("mode") == "tandem_deletion_junction" or lbl == "COK02_Chr9_16kb")
        if not is_tandem and stored_wt > 3000:
            fails.append((lbl, f"non-tandem wt_product_bp {stored_wt} > 3000"))
        if r.get("cut_margin_fwd", "") != "" and int(r["cut_margin_fwd"]) < 80:
            fails.append((lbl, f"cut_margin_fwd {r['cut_margin_fwd']} < 80"))
        if r.get("cut_margin_rev", "") != "" and int(r["cut_margin_rev"]) < 80:
            fails.append((lbl, f"cut_margin_rev {r['cut_margin_rev']} < 80"))

    missing = sorted(expected_labels - seen_labels)
    if missing:
        fails.append(("coverage", f"missing span assays ({len(missing)}): {','.join(missing[:10])}"))
    if len(span_rows) != exp_n:
        fails.append(("row_count", f"total span_primers rows={len(span_rows)} != {exp_n}"))

    if oligos:
        counts = batch_genome_exact_counts(sorted(oligos), genome=genome)
        for sname, r in span_rows:
            lbl = r.get("label") or r.get("candidate", "")
            for col in ("fwd_seq", "rev_seq"):
                sq = r[col].upper()
                if counts.get(sq, 0) != 1:
                    fails.append((f"{lbl}:{col}", f"genome exact copies={counts.get(sq, 0)} != 1"))

    rep.check("PRO-SPAN", "PRO",
              f"spanning deletion primers ({len(expected_genes)} genes + COK02_Chr9_16kb, exact slice, <=3kb, 1-copy)",
              max(len(span_rows), exp_n), fails,
              note=f"rows={len(span_rows)}/{exp_n}, unique_oligos={len(oligos)}")


def _check_pro_bulge(rep):
    """PRO-BULGE: verify 0 unintended 1-bp <=1mm NGG/NAG CDS bulge off-targets across active Pro suites."""
    active_suites = [(n, d) for n, d in PRO_SUITES if (d / "guides_selected.tsv").exists()]
    all_rows = []
    fails = []
    tier_cds = Counter()
    for sname, sdir in active_suites:
        bp = sdir / "bulge_offtargets_selected.tsv"
        if not bp.exists():
            fails.append((sname, "missing bulge_offtargets_selected.tsv"))
            continue
        for r in read_tsv(bp):
            all_rows.append((sname, r))
            cand = r["candidate"]
            allowed = {cand}
            if sname == "coknock_4cassette" and cand in COK_PARTNERS:
                allowed.add(COK_PARTNERS[cand])

            if r.get("bulge_size", "") != "":
                bsz = int(r["bulge_size"])
            else:
                bt = str(r.get("bulge_type", ""))
                bsz = 2 if bt.endswith("2bp") else 1
            mm = int(r["mismatches"])
            pam_cls = r.get("pam_class", "")
            if not pam_cls:
                pam = r.get("pam", "")
                pam_cls = {"GG": "NGG", "AG": "NAG", "GA": "NGA"}.get(pam[1:], pam)

            host = r.get("host_locus", "")
            bio_host = r.get("bio_host", "")
            h_reg = r.get("host_region", "")
            b_reg = r.get("bio_region", "")
            unintended_cds = (
                (h_reg == "CDS" and host not in allowed)
                or (b_reg == "CDS" and (bio_host or host) not in allowed)
            )
            if not unintended_cds:
                continue
            if pam_cls == "NGA":
                tier_cds["nga"] += 1
            elif bsz >= 2:
                tier_cds["2bp"] += 1
            elif mm >= 2:
                tier_cds["1bp_2mm"] += 1
            elif pam_cls in ("NGG", "NAG") and bsz == 1 and mm <= 1:
                tier_cds["1bp_1mm"] += 1
                fails.append((
                    f"{sname}:{cand}-g{r['guide_no']}",
                    f"unintended 1bp<=1mm {pam_cls} CDS bulge host={bio_host or host} "
                    f"{r.get('bulge_type')} mm={mm} score={r.get('bulge_score')}"
                ))

    note = (f"rows={len(all_rows)}; unintended CDS by tier: "
            f"1bp<=1mm={tier_cds['1bp_1mm']}, 1bp+2mm={tier_cds['1bp_2mm']}, "
            f"2bp={tier_cds['2bp']}, NGA={tier_cds['nga']}")
    rep.check("PRO-BULGE", "PRO",
              f"0 unintended 1-bp <=1mm NGG/NAG CDS bulge off-targets across {len(active_suites)} Pro suites",
              len(all_rows), fails, note=note)


def _check_pro_rapdb(rep):
    """PRO-RAPDB: verify RAP-DB 2026-02-05 CDS concordance on all delivered Pro guides."""
    from knockout_bio import RiceIsoformConcordance

    active_suites = [(n, d) for n, d in PRO_SUITES if (d / "guides_selected.tsv").exists()]
    pro_guides = []
    for sname, sdir in active_suites:
        for r in read_tsv(sdir / "guides_selected.tsv"):
            pro_guides.append((sname, r))

    expected_guides = 94 if (TOP3_REM / "guides_selected.tsv").exists() else 40
    fails = []
    if len(pro_guides) != expected_guides:
        fails.append(("guide_count", f"delivered Pro guides={len(pro_guides)} != {expected_guides}"))

    target_loci = sorted({r["candidate"] for _, r in pro_guides})
    concord = RiceIsoformConcordance(target_loci=target_loci)
    n_constitutive = 0
    for sname, r in pro_guides:
        ev = concord.evaluate_cut(r["candidate"], r["chrom"], int(r["cut_site"]))
        if ev["ensembl_constitutive_cds"]:
            n_constitutive += 1
        if not ev["rapdb_cds_concordant"]:
            fails.append((
                f"{sname}:{r['candidate']}-g{r['guide_no']}",
                f"RAP-DB 2026-02-05 non-concordant ({ev['rapdb_id']} @ {r['chrom']}:{r['cut_site']})"
            ))

    rep.check("PRO-RAPDB", "PRO",
              f"RAP-DB 2026-02-05 CDS concordance on all {len(pro_guides)} delivered Pro guides",
              len(pro_guides), fails,
              note=f"concordant={len(pro_guides) - sum(1 for k, _ in fails if k != 'guide_count')}/{len(pro_guides)}, "
                   f"ensembl_constitutive={n_constitutive}/{len(pro_guides)}")


# -------------------------------------------------------------------- main
GENOME = None
BY_LOCUS = None


def main():
    global GENOME, BY_LOCUS
    ap = argparse.ArgumentParser()
    ap.add_argument("--exact", action="store_true",
                    help="also run full-genome exact off-target rescan (~15-25 min)")
    args = ap.parse_args()

    rep = Report()
    AUDIT_DIR.mkdir(parents=True, exist_ok=True)

    print("[audit] loading genome / transcripts ...", flush=True)
    tx_all = load_transcripts()
    by_locus = load_locus_transcripts(tx_all)
    BY_LOCUS = by_locus
    chroms = sorted({t.chrom for t in tx_all.values()})
    genome = load_genome(chroms)
    GENOME = genome
    gene_ix = GeneIndex(tx_all)

    # ---- data loads ------------------------------------------------------
    base_guides = read_tsv(BASE / "guides_selected.tsv")
    base_sum = {r["candidate"]: r for r in read_tsv(BASE / "candidate_summary.tsv")}
    base_hom_rows = read_tsv(ROOT / "results" / "08_homology" / "homologs_per_TF.tsv")
    base_hom = {}
    for r in base_hom_rows:
        base_hom.setdefault(r["candidate"], {})[r["homolog_locus"]] = r["class"]
    base_off = read_gz_tsv(BASE / "off_targets_selected.tsv.gz")
    base_plan = read_tsv(BASE / "build_plan.tsv")

    other_guides = read_tsv(OTHER_A / "guides_selected.tsv") if (OTHER_A / "guides_selected.tsv").exists() else []
    other_sum = {r["candidate"]: r for r in read_tsv(OTHER_A / "candidate_summary.tsv")} if (OTHER_A / "candidate_summary.tsv").exists() else {}
    other_hom = {}
    if (OTHER / "homologs_per_TF.tsv").exists():
        for r in read_tsv(OTHER / "homologs_per_TF.tsv"):
            other_hom.setdefault(r["candidate"], {})[r["homolog_locus"]] = r["class"]
    other_off = read_gz_tsv(OTHER_A / "off_targets_selected.tsv.gz") if (OTHER_A / "off_targets_selected.tsv.gz").exists() else []

    all_guides = base_guides + other_guides
    all_sum = {**base_sum, **other_sum}
    all_hom = {**base_hom, **other_hom}
    gno_map = {(g["candidate"], g["guide_no"]): g for g in all_guides}

    # ---- SNAP ------------------------------------------------------------
    check_snapshots(rep)

    # ---- GUIDE -----------------------------------------------------------
    _guide_checks(rep, genome, tx_all, by_locus, base_guides, base_sum,
                  {c for c in base_sum}, "BASE")
    if other_guides:
        _guide_checks(rep, genome, tx_all, by_locus, other_guides, other_sum,
                      {c for c in other_sum}, "OTHER")
    else:
        rep.info("OTHER-G0", "GUIDE", "other-family guides", "Phase A output not found")

    # ---- OFF -------------------------------------------------------------
    if base_off:
        check_offtarget_rows(rep, genome, tx_all, by_locus, gene_ix, base_guides, base_off,
                             base_sum, base_hom, set(base_sum), "BASE")
    if other_off:
        check_offtarget_rows(rep, genome, tx_all, by_locus, gene_ix, other_guides, other_off,
                             other_sum, other_hom, set(other_sum), "OTHER")

    # ---- PRIM / AMP ------------------------------------------------------
    check_primers(rep, gno_map, BASE / "build_plan.tsv", BASE / "primers_order.tsv",
                  BASE / "amplicon_primers.tsv", "baseline")
    base_amp = read_tsv(BASE / "amplicon_primers.tsv")
    check_cross_reactivity(rep, base_amp, base_hom, "baseline")
    check_base_plan_digest_note(rep, base_plan)

    cok_sum = _augment_cok_summary(base_sum)
    if (COK / "vector_plan.tsv").exists():
        cok_gmap = gno_map
        if (COK / "guides_selected.tsv").exists():
            cok_guides = read_tsv(COK / "guides_selected.tsv")
            _guide_checks(rep, genome, tx_all, by_locus, cok_guides, cok_sum,
                          set(base_sum), "COK", is_cok=True)
            if (COK / "off_targets_selected.tsv.gz").exists():
                check_offtarget_rows(rep, genome, tx_all, by_locus, gene_ix, cok_guides,
                                     read_gz_tsv(COK / "off_targets_selected.tsv.gz"),
                                     cok_sum, base_hom, set(base_sum), "COK")
            cok_gmap = {(g["candidate"], g["guide_no"]): g for g in cok_guides}
        cok_amp = check_primers(rep, cok_gmap, COK / "vector_plan.tsv", COK / "primers_order.tsv",
                                COK / "amplicon_primers.tsv", "coknock", is_cok=True)
        check_cross_reactivity(rep, cok_amp, base_hom, "coknock")
        _check_suite_pro_qc(rep, COK, "coknock")

    if (HA / "vector_plan.tsv").exists():
        ha_gmap = gno_map
        if (HA / "guides_selected.tsv").exists():
            ha_guides = read_tsv(HA / "guides_selected.tsv")
            _guide_checks(rep, genome, tx_all, by_locus, ha_guides, base_sum,
                          set(base_sum), "HA")
            if (HA / "off_targets_selected.tsv.gz").exists():
                check_offtarget_rows(rep, genome, tx_all, by_locus, gene_ix, ha_guides,
                                     read_gz_tsv(HA / "off_targets_selected.tsv.gz"),
                                     base_sum, base_hom, set(base_sum), "HA")
            ha_gmap = {(g["candidate"], g["guide_no"]): g for g in ha_guides}
        ha_amp = check_primers(rep, ha_gmap, HA / "vector_plan.tsv", HA / "primers_order.tsv",
                               HA / "amplicon_primers.tsv", "high_assoc")
        check_cross_reactivity(rep, ha_amp, base_hom, "high_assoc")
        _check_suite_pro_qc(rep, HA, "high_assoc")

    if (OTHER / "vector_plan.tsv").exists():
        oth_gmap = gno_map
        if (OTHER / "guides_selected.tsv").exists():
            oth_opt_guides = read_tsv(OTHER / "guides_selected.tsv")
            _guide_checks(rep, genome, tx_all, by_locus, oth_opt_guides, other_sum,
                          set(other_sum), "OTHER-OPT")
            if (OTHER / "off_targets_selected.tsv.gz").exists():
                check_offtarget_rows(rep, genome, tx_all, by_locus, gene_ix, oth_opt_guides,
                                     read_gz_tsv(OTHER / "off_targets_selected.tsv.gz"),
                                     other_sum, other_hom, set(other_sum), "OTHER-OPT")
            oth_gmap = {(g["candidate"], g["guide_no"]): g for g in oth_opt_guides}
        other_amp = check_primers(rep, oth_gmap, OTHER / "vector_plan.tsv", OTHER / "primers_order.tsv",
                                  OTHER / "amplicon_primers.tsv", "other_family")
        check_cross_reactivity(rep, other_amp, other_hom, "other_family")
        _check_suite_pro_qc(rep, OTHER, "other_family")

    if (TOP3_REM / "vector_plan.tsv").exists():
        t3_gmap = gno_map
        if (TOP3_REM / "guides_selected.tsv").exists():
            t3_guides = read_tsv(TOP3_REM / "guides_selected.tsv")
            _guide_checks(rep, genome, tx_all, by_locus, t3_guides, base_sum,
                          set(base_sum), "TOP3-REM")
            if (TOP3_REM / "off_targets_selected.tsv.gz").exists():
                check_offtarget_rows(rep, genome, tx_all, by_locus, gene_ix, t3_guides,
                                     read_gz_tsv(TOP3_REM / "off_targets_selected.tsv.gz"),
                                     base_sum, base_hom, set(base_sum), "TOP3-REM")
            t3_gmap = {(g["candidate"], g["guide_no"]): g for g in t3_guides}
        t3_amp = check_primers(rep, t3_gmap, TOP3_REM / "vector_plan.tsv", TOP3_REM / "primers_order.tsv",
                               TOP3_REM / "amplicon_primers.tsv", "top3_remaining")
        check_cross_reactivity(rep, t3_amp, base_hom, "top3_remaining")
        _check_suite_pro_qc(rep, TOP3_REM, "top3_remaining")

    # ---- PRO ASSEMBLED VECTORS & PRO V2 AUDITS ---------------------------
    _check_pro_assembled_vectors(rep)
    if (BASE / "pro_design").exists():
        _check_pro_span(rep, genome)
        _check_pro_bulge(rep)
        _check_pro_rapdb(rep)

    # ---- VEC / HOM -------------------------------------------------------
    check_vectors(rep)
    check_homolog_file(rep)
    check_scientific_observations(rep, base_guides, other_guides)

    # ---- optional EXACT --------------------------------------------------
    if args.exact:
        check_exact(rep, genome, all_guides, all_sum, gene_ix, by_locus, "ALL")
        opt_all = []
        for _sname, sdir in PRO_SUITES:
            if (sdir / "guides_selected.tsv").exists():
                opt_all.extend(read_tsv(sdir / "guides_selected.tsv"))
        if opt_all:
            pro_opt_sum = _augment_cok_summary(all_sum)
            check_exact(rep, genome, opt_all, pro_opt_sum, gene_ix, by_locus, "PRO-OPT")

    # ---- write reports ---------------------------------------------------
    with open(AUDIT_DIR / "audit_summary.tsv", "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, ["check_id", "category", "description",
                                "n_checked", "n_failed", "status", "note"], delimiter="\t")
        w.writeheader()
        w.writerows(rep.summary)
    with open(AUDIT_DIR / "audit_details.tsv", "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, ["check_id", "item", "message"], delimiter="\t")
        w.writeheader()
        w.writerows(rep.details)

    n_fail = sum(1 for r in rep.summary if r["status"] == "FAIL")
    print(f"\n[audit] done: {len(rep.summary)} checks, {n_fail} FAIL, "
          f"details={len(rep.details)} -> {AUDIT_DIR}")


if __name__ == "__main__":
    main()
