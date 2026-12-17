# -*- coding: utf-8 -*-
"""vfinal2 Phase B functional-effect review preparation (read-only).

Generates results/09_crispr/phaseB_vfinal2_review/ without modifying any
frozen Phase B / vfinal2 / vfinal file:
  - inframe_deletion_review.tsv     15 genomic-inframe deletion genes
  - pfam_uncovered_review.tsv       5 requested Pfam-uncovered genes
  - pair_deletion_cds_review_all47.tsv  strand/CDS-corrected all-47 analysis
  - LOC_Os08g43090_amplicon_review.tsv  existing 2 pairs + extended-flank search
  - recipient_genotype_validation_checklist.txt
  - functional_review_summary.txt
  - README.txt

All functional statements are annotation/sequence-based; none is an
experimental validation of knockout effect.  In-frame deletion is NOT
equated with functional retention or loss.
"""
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

from primer_design import (  # noqa: E402
    _oligo_ok, design_amplicon, tm_gc,
)
from reference import (  # noqa: E402
    load_genome, load_transcripts, revcomp,
)

BASE = ROOT / "results" / "09_crispr"
VF2 = BASE / "opt" / "vfinal2"
PHASEB = BASE / "phaseB_vfinal2"
AUDIT = BASE / "phaseB_vfinal2_audit"
OUT = BASE / "phaseB_vfinal2_review_corrected"

BASELINE_VERSION = "vfinal2 (commit 971479f)"
REFERENCE_GENOME = "MSU release 7 on IRGSP-1.0 (Nipponbare)"
NOW = datetime.datetime.now().strftime("%Y-%m-%d %H:%M:%S")


def read_tsv(p):
    with open(p, encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def write_tsv(path, cols, rows):
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t")
        w.writeheader()
        w.writerows(rows)


# ---------------------------------------------------------------- annotations
def load_annotations():
    brief = {}
    for r in read_tsv(ROOT / "database" / "annotation" /
                      "all.locus_brief_info.7.0"):
        loc = r["locus"]
        if loc not in brief or r.get("is_representative") == "Y":
            brief[loc] = r
    rapmap = defaultdict(set)
    with gzip.open(ROOT / "database" / "annotation" / "rapdb" /
                   "RAP-MSU_2026-02-05.txt.gz", "rt", encoding="utf-8",
                   errors="ignore") as fh:
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) >= 2 and p[1].startswith("LOC_Os"):
                rapmap[p[1].split(".")[0]].add(p[0])
    rapann = {}
    with gzip.open(ROOT / "database" / "annotation" / "rapdb" /
                   "IRGSP-1.0_representative_annotation_2026-02-05.tsv.gz",
                   "rt", encoding="utf-8", errors="ignore") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            rapann[r["Locus_ID"]] = r
    pfam = defaultdict(list)
    for r in read_tsv(ROOT / "database" / "annotation" / "all.pfam"):
        if r["prot_match_start"] == "prot_match_start":
            continue
        pfam[r["model"]].append(
            (r["hmm_acc"].split(".")[0], r["hmm_name"],
             int(r["prot_match_start"]), int(r["prot_match_end"]),
             r["evalue"]))
    interpro = defaultdict(list)
    for r in read_tsv(ROOT / "database" / "annotation" / "all.interpro"):
        if r["match_start"] == "match_start":
            continue
        interpro[r["model"]].append(
            (r["method_acc"], r["method_desc"], int(r["match_start"]),
             int(r["match_end"]), r["ipr_acc"], r["ipr_desc"]))
    go = defaultdict(set)
    for row in csv.reader(open(ROOT / "database" / "annotation" /
                               "all.GOSlim_assignment", encoding="utf-8"),
                          delimiter="\t"):
        if len(row) >= 5:
            go[row[0]].add((row[2], row[3]))
    return brief, rapmap, rapann, pfam, interpro, go


def clean(s, n=180):
    s = " ".join(str(s).split())
    return s if len(s) <= n else s[:n - 1] + "…"


# ---------------------------------------------------------------- deletion calc
def analyze_deletion(guides, isoform_tx, pfam_iso, ip_iso):
    g1, g2 = guides
    t = isoform_tx
    c1, c2 = int(g1["cut_site"]), int(g2["cut_site"])
    lo, hi = min(c1, c2), max(c1, c2)
    a, b = lo + 1, hi                  # deleted bases (lo, hi]
    offs = []
    for seg_s, seg_e, o1, o2 in t.cds_chain():
        ov_s, ov_e = max(seg_s, a), min(seg_e, b)
        if ov_s <= ov_e:
            for pos in range(ov_s, ov_e + 1):
                offs.append(o1 + (pos - seg_s) if t.strand == "+"
                            else o2 - (pos - seg_s))
    offs = sorted(set(offs))
    cds_bp = len(offs)
    aa_len = t.spliced_len // 3
    aa_min = (min(offs) - 1) // 3 + 1 if offs else 0
    aa_max = (max(offs) - 1) // 3 + 1 if offs else 0
    exons = [i + 1 for i, (s, e) in enumerate(t.exons)
             if not (e < a or s > b)]
    ex = sorted(t.exons)
    introns = [(ex[i][1] + 1, ex[i + 1][0] - 1) for i in range(len(ex) - 1)]
    spans_intron = any(not (ie < a or is_ > b) for is_, ie in introns)
    full_removed = [i + 1 for i, (s, e) in enumerate(t.exons)
                    if a <= s and e <= b]
    pfam_ov = []
    for acc, name, ps, pe, _ev in pfam_iso:
        d1, d2 = (ps - 1) * 3 + 1, pe * 3
        n = sum(1 for o in offs if d1 <= o <= d2)
        if n > 0:
            ovaa = max(0, min(aa_max, pe) - max(aa_min, ps) + 1)
            pfam_ov.append({"acc": acc, "name": name, "ps": ps, "pe": pe,
                            "bp": n, "aa": ovaa})
    ip_ov = []
    seen = set()
    for macc, desc, ms, me, ipracc, iprdesc in ip_iso:
        if ipracc == "N/A":
            continue
        d1, d2 = (ms - 1) * 3 + 1, me * 3
        n = sum(1 for o in offs if d1 <= o <= d2)
        if n > 0 and (ipracc, iprdesc, macc) not in seen:
            seen.add((ipracc, iprdesc, macc))
            ip_ov.append({"ipr": ipracc, "desc": iprdesc, "method": macc,
                          "mdesc": desc, "ms": ms, "me": me, "bp": n})
    return {
        "cut1": c1, "cut2": c2, "lo": lo, "hi": hi,
        "genomic_len": hi - lo, "genomic_mod3": (hi - lo) % 3,
        "cds_offsets": offs, "cds_deleted_bp": cds_bp,
        "cds_mod3": cds_bp % 3,
        "cds_frame_preserved": "yes" if cds_bp % 3 == 0 else "no",
        "aa_min": aa_min, "aa_max": aa_max, "aa_len": aa_len,
        "protein_fraction": round((aa_max - aa_min + 1) / aa_len, 3)
        if aa_len else 0,
        "exons": exons, "exons_fully_removed": full_removed,
        "spans_intron": "yes" if spans_intron else "no",
        "pfam_ov": pfam_ov, "ip_ov": ip_ov,
    }


def pfam_str(pfam_iso):
    if not pfam_iso:
        return "none"
    return "; ".join(f"{a}:{n}(aa{ps}-{pe})" for a, n, ps, pe, _ in pfam_iso)


def pfam_ov_str(pfam_ov):
    if not pfam_ov:
        return "none"
    return "; ".join(f"{x['acc']}:{x['name']}(aa{x['ps']}-{x['pe']},"
                     f"{x['bp']}bp/{x['aa']}aa)" for x in pfam_ov)


def ipr_ov_str(ip_ov):
    if not ip_ov:
        return "none"
    by_ipr = defaultdict(list)
    for x in ip_ov:
        by_ipr[(x["ipr"], x["desc"])].append(x["method"])
    return "; ".join(f"{ipr} {desc} [{','.join(sorted(set(ms)))}]"
                     for (ipr, desc), ms in sorted(by_ipr.items()))


# ---------------------------------------------------------------- curated text
ASSESSMENT = {
    "LOC_Os01g60640": (
        "直接注释支持（非本基因实验验证）",
        "框内删除 111 bp（aa126–163，38 aa），覆盖 WRKY DNA 结合域 "
        "PF03106/IPR003657（aa113–174）约 2/3；可能破坏 DNA 结合与转录调控。"
        "框内缺失不必然等于功能完全丧失（可能产生内部缺失蛋白），且 NHEJ "
        "实际修复可能改变阅读框。",
        "T0 扩增子测序确认实际缺失/修复；蛋白水平与表型验证；核对 OsWRKY21 "
        "功能域必要性文献。"),
    "LOC_Os02g45054": (
        "当前证据不足",
        "框内删除 123 bp（aa6–47，42 aa），位于 N 端，未覆盖注释的 C2H2 锌指域 "
        "PF12171（aa94–117）或任何 InterPro 结构域；删除区域功能未知，可能影响 "
        "N 端调控/蛋白互作，也可能耐受；现有注释不足以判断功能后果。",
        "需核对 N 端保守性/文献与结构预测；T0 测序；表型验证；不得仅凭框内删除"
        "判定功能保留或失活。"),
    "LOC_Os03g08470": (
        "当前证据不足",
        "框内删除 63 bp（aa295–316，22 aa），位于 C 端，未覆盖 AP2 域 PF00847"
        "（aa110–159），无 InterPro 域重叠；AP2 域完整，C 端功能未知；可能保留 "
        "DNA 结合能力但调控功能未知。",
        "需确认 C 端保守性/转录调控基序；T0 测序；表型验证。注：审计旧 Pfam "
        "重叠 60 bp 系负链坐标换算错误，本表按 CDS 偏移校正为 0。"),
    "LOC_Os03g08490": (
        "当前证据不足",
        "框内删除 78 bp（aa196–222，27 aa），位于 C 端，未覆盖 AP2 域 PF00847"
        "（aa91–141），无 InterPro 域重叠；AP2 域完整，C 端功能未知；可能保留 "
        "DNA 结合能力。",
        "需核对 C 端功能与文献；T0 测序/表型。注：审计旧 Pfam 重叠 79 bp 系负链"
        "坐标换算错误，校正为 0。"),
    "LOC_Os03g21710": (
        "直接注释支持（非本基因实验验证）",
        "基因组删除 228 bp 跨越 exon2–3 内含子，CDS 实际删除 90 bp（aa133–163，"
        "31 aa，框内）；覆盖 WRKY DNA 结合域 PF03106/IPR003657（aa133–193）约"
        "一半；可能破坏 DNA 结合。",
        "T0 测序确认缺失与剪接；蛋白/表型验证；核对 WRKY79 文献。"),
    "LOC_Os05g50310": (
        "基于序列/结构域推断",
        "基因组/CDS 删除 59 bp，mod3=2 → 移码；aa202–221（20 aa）；未覆盖 Pfam "
        "ZF-HD_dimer PF04770（aa41–95），但覆盖 InterPro ZF-HD 类同源异形盒域 "
        "IPR006455（TIGR01565，aa172–229）59 bp 及 IPR012287（aa156–235）；"
        "预测移码 + homeobox 域破坏，LOF 可能性高。",
        "T0 测序确认移码；蛋白/DNA 结合验证；关注胚胎/发育相关表型（GO 提示）。"),
    "LOC_Os07g48450": (
        "直接注释支持（非本基因实验验证）",
        "基因组删除 210 bp 跨 exon1–2 内含子；CDS 实际删除 130 bp，mod3=1 → "
        "移码；覆盖 NAM/NAC 域 PF02365/IPR003441（aa12–139）约 130 bp；预测 "
        "NAC 域破坏 + 移码/截短，LOF 可能性高。注意其基因组删除长度为 3 的倍数"
        "但 CDS 层面为移码，不应按框内删除处理。",
        "T0 测序确认移码/提前终止；株高、衰老表型验证（RAP 注释提示）。"),
    "LOC_Os07g48820": (
        "基于序列/结构域推断",
        "基因组删除 363 bp 跨 exon5–6 内含子；CDS 删除 103 bp，mod3=1 → 移码；"
        "覆盖 bZIP_1 域 PF00170/IPR011616/IPR004827（aa50–89）103 bp；预测 bZIP "
        "域破坏 + 移码，LOF 可能性高；CDS 层面不是框内。",
        "T0 测序；蛋白/表型验证；核对 bZIP 同源功能。"),
    "LOC_Os08g07970": (
        "基于序列/结构域推断",
        "基因组删除 300 bp 跨 exon4–6（exon5 完全删除）；CDS 删除 74 bp，mod3=2 "
        "→ 移码；覆盖 bZIP_1 域 PF00170/IPR004827（aa106–142）74 bp；预测 bZIP "
        "域破坏 + 移码，LOF 可能性高；CDS 层面不是框内。",
        "T0 测序；蛋白/表型验证；注意 exon5 完全删除。"),
    "LOC_Os08g34010": (
        "基于序列/结构域推断",
        "基因组/CDS 删除 124 bp，mod3=1 → 移码；aa30–71（42 aa）；覆盖 Pfam "
        "ZF-HD_dimer PF04770（aa36–91）106 bp 及 InterPro IPR006456"
        "（PD125774/PF04770/TIGR01566）；预测移码 + 二聚化域破坏，LOF 可能性高。",
        "T0 测序确认移码；蛋白/DNA 结合验证。注：审计旧 Pfam 重叠 0 bp 系负链"
        "坐标 bug，按 CDS 偏移校正为 106 bp。"),
    "LOC_Os09g24820": (
        "当前证据不足",
        "框内删除 105 bp（aa91–126，36 aa）；Pfam ZF-HD_dimer PF04770"
        "（aa39–94）仅 3' 端约 10 bp 重叠（aa91–94），InterPro IPR006456 重叠"
        "极小；大部分二聚化域保留；删除主要落在域 C 端相邻区域，功能后果不"
        "确定；框内缺失可能产生内部缺失蛋白。",
        "需核对 ZF-HD 结构域边界/C 端功能与文献；T0 测序/表型。注：审计旧 Pfam "
        "重叠 0 bp 系负链坐标 bug，校正为 10 bp。"),
    "LOC_Os11g06170": (
        "直接注释支持（非本基因实验验证）",
        "框内删除 72 bp（aa173–197，25 aa），覆盖 bZIP_1 域 PF00170/IPR011616/"
        "IPR004827（aa162–209）约一半；可能破坏 DNA 结合/二聚化。",
        "T0 测序；蛋白/表型验证；其为 OsbZIP81 剪接变体，需结合同源基因背景解释。"),
    "LOC_Os11g29870": (
        "直接注释支持（非本基因实验验证）",
        "基因组删除 2424 bp 跨 exon1–2 内含子（大片段内含子删除），CDS 实际仅"
        "删除 27 bp（aa156–164，9 aa，框内）；覆盖 WRKY 域 PF03106/IPR003657"
        "（aa136–194）27 bp；蛋白仅缺 9 aa 但位于 DNA 结合域内，可能影响结合"
        "活性；大片段基因组删除也可能影响剪接/调控序列，需评估。",
        "T0 测序确认大片段缺失与剪接；蛋白/DNA 结合实验；ABA/胁迫表型验证。"),
    "LOC_Os12g02440": (
        "基于序列/结构域推断",
        "基因组删除 354 bp 跨 exon1–3（exon2 完全删除）；CDS 删除 155 bp，"
        "mod3=2 → 移码；覆盖 WRKY 域 PF03106/IPR003657（aa106–170）68 bp；"
        "预测 WRKY 域破坏 + 移码，LOF 可能性高；CDS 层面不是框内。",
        "T0 测序；注意 exon2 完全删除与 CDS 移码；蛋白/表型验证。"),
    "LOC_Os12g10630": (
        "基于序列/结构域推断",
        "框内删除 57 bp（aa208–227，20 aa）；未覆盖 Pfam ZF-HD_dimer PF04770"
        "（aa71–126），但覆盖 InterPro ZF-HD 类同源异形盒域 IPR006455"
        "（TIGR01565，aa193–243）57 bp 及 IPR012287（aa177–242）；可能破坏 "
        "DNA 结合 homeobox 域；框内缺失不必然等于功能丧失。",
        "需核对 ZF-HD homeobox 域边界/文献；T0 测序；蛋白/DNA 结合验证。"),
    "LOC_Os12g13170": (
        "直接注释支持（非本基因实验验证）",
        "基因组删除 3477 bp 跨 exon2–11（exon3–10 完全删除）；CDS 删除 870 bp"
        "（aa31–320，约 290 aa，占蛋白 74%，mod3=0 框内）；覆盖 MFMR 域 "
        "PF07777/IPR012900（aa1–203）519 bp 及 bZIP_1 域 PF00170/IPR011616/"
        "IPR004827（aa294–356）81 bp；预测严重结构破坏/截短，即使框内也极可能"
        "功能丧失。",
        "T0 测序确认大片段缺失；蛋白/ABA 表型验证；核对 miR2105 调控文献。"),
    "LOC_Os12g37415": (
        "基于序列/结构域推断",
        "框内删除 60 bp（aa34–54，21 aa），覆盖 bZIP_1 域 PF00170/IPR011616/"
        "IPR004827（aa24–84）60 bp；预测破坏 bZIP 域约 1/3；基因注释仅 "
        "expressed protein（无 RAP 映射），功能证据弱，但结构域破坏提示可能"
        "影响 bZIP 功能。",
        "需补充表达/功能文献；T0 测序；蛋白/DNA 结合验证。"),
    "LOC_Os03g08460": (
        "基于序列/结构域推断",
        "基因组/CDS 删除 65 bp，mod3=2 → 移码；aa179–200；未覆盖 Pfam AP2 域 "
        "PF00847（aa120–170），但覆盖 InterPro ERF DNA-binding 域 IPR001471 "
        "（SM00380 aa121–184 / G3DSA aa120–181）3' 端约 6 aa（约 18 bp）；"
        "移码 + ERF 域边缘破坏，可能影响 DNA 结合/C 端结构，功能后果需验证。",
        "需核对 ERF 域边界/C 端保守性与文献；T0 测序确认移码；表型验证。"),
    "LOC_Os07g42510": (
        "基于序列/结构域推断",
        "基因组/CDS 删除 109 bp，mod3=1 → 移码；aa271–307；位于 AP2 域 PF00847"
        "（aa110–160）下游，未覆盖 AP2/InterPro 域；移码可能影响 C 端结构/"
        "调控区，功能后果不确定。",
        "需核对 C 端功能与文献；T0 测序；表型验证。"),
    "LOC_Os11g02480": (
        "基于序列/结构域推断",
        "基因组/CDS 删除 110 bp，mod3=2 → 移码；aa149–185；位于 WRKY 域 "
        "PF03106（aa44–105）下游，未覆盖 WRKY/InterPro 域；移码可能破坏 C 端"
        "结构/调控区，功能后果不确定。",
        "需核对 C 端功能与文献；T0 测序；表型验证。"),
}


# ---------------------------------------------------------------- amplicon review
def unique_hits(genome, seq):
    """Exact occurrences of seq or revcomp(seq) across genome -> list."""
    rc = revcomp(seq)
    hits = []
    for chrom, s in genome.items():
        start = 0
        while True:
            i = s.find(seq, start)
            if i < 0:
                break
            hits.append((chrom, i + 1, "+"))
            start = i + 1
        start = 0
        while True:
            i = s.find(rc, start)
            if i < 0:
                break
            hits.append((chrom, i + 1, "-"))
            start = i + 1
    return hits


def max_homopoly(seq):
    best = run = 1
    for i in range(1, len(seq)):
        run = run + 1 if seq[i] == seq[i - 1] else 1
        best = max(best, run)
    return best


def dimer_scores(seqs):
    """Return dict of 3'end-3'end and 3'end-internal max complement runs."""
    names = list(seqs)
    e3 = 0
    eint = 0
    for i in range(len(names)):
        for j in range(i, len(names)):
            a, b = seqs[names[i]], seqs[names[j]]
            for k in range(4, min(len(a), len(b)) + 1):
                if a[-k:] == revcomp(b[-k:]):
                    e3 = max(e3, k)
            for k in range(4, len(a) + 1):
                if revcomp(a[-k:]) in b:
                    eint = max(eint, k)
    return e3, eint


def primer_metrics(genome, seq):
    hits = unique_hits(genome, seq)
    tm, gc = tm_gc(seq)
    return {
        "seq": seq, "len": len(seq), "tm": tm, "gc": gc,
        "oligo_ok": "yes" if _oligo_ok(seq) else "no",
        "unique_hits": len(hits),
        "hit_desc": ";".join(f"{c}:{p}{s}" for c, p, s in hits[:4]),
        "max_homopoly": max_homopoly(seq),
    }


def build_amplicon_review(genome):
    amp = read_tsv(PHASEB / "amplicon_primers.tsv")
    rows = [r for r in amp if r["candidate"] == "LOC_Os08g43090"
            and r["guide_no"] == "2"]
    rows.sort(key=lambda r: int(r["pair_no"]))
    guide = [r for r in read_tsv(VF2 / "guides_selected.tsv")
             if r["candidate"] == "LOC_Os08g43090" and r["guide_no"] == "2"][0]
    gs, ge = int(guide["guide_start"]), int(guide["guide_end"])
    cut = int(guide["cut_site"])
    existing_primer_positions = []
    out = []
    for r in rows:
        fseq, rseq = r["fwd_seq"], r["rev_seq"]
        sseq = r["seq_primer_seq"]
        fm = primer_metrics(genome, fseq)
        rm = primer_metrics(genome, rseq)
        sm = primer_metrics(genome, sseq)
        fpos, rpos, spos = int(r["fwd_pos"]), int(r["rev_pos"]), int(r["seq_primer_pos"])
        prod = rpos + len(rseq) - fpos
        cut_in = fpos <= cut <= rpos + len(rseq) - 1
        sq_in = (fpos <= spos <= rpos + len(rseq) - 1
                 or fpos <= spos + len(sseq) - 1 <= rpos + len(rseq) - 1)
        e3, eint = dimer_scores({"F": fseq, "R": rseq, "SQ": sseq})
        existing_primer_positions.append((fpos, fpos + len(fseq) - 1, "F" + r["pair_no"]))
        existing_primer_positions.append((rpos, rpos + len(rseq) - 1, "R" + r["pair_no"]))
        out.append({
            "row_type": "existing_pair",
            "pair_id": f"existing_pair_{r['pair_no']}",
            "fwd_name": r["fwd_name"], "fwd_seq": fseq, "fwd_pos": fpos,
            "fwd_tm": fm["tm"], "fwd_gc": fm["gc"],
            "rev_name": r["rev_name"], "rev_seq": rseq, "rev_pos": rpos,
            "rev_tm": rm["tm"], "rev_gc": rm["gc"],
            "product_bp": r["product_bp"], "calc_product_bp": prod,
            "cut_inside": "yes" if cut_in else "no",
            "sq_name": r["seq_primer_name"], "sq_seq": sseq,
            "sq_pos": spos, "sq_inside": "yes" if sq_in else "no",
            "fwd_oligo_ok": fm["oligo_ok"], "rev_oligo_ok": rm["oligo_ok"],
            "sq_oligo_ok": sm["oligo_ok"],
            "fwd_unique_hits": fm["unique_hits"],
            "rev_unique_hits": rm["unique_hits"],
            "sq_unique_hits": sm["unique_hits"],
            "fwd_hit_desc": fm["hit_desc"], "rev_hit_desc": rm["hit_desc"],
            "sq_hit_desc": sm["hit_desc"],
            "fwd_max_homopoly": fm["max_homopoly"],
            "rev_max_homopoly": rm["max_homopoly"],
            "sq_max_homopoly": sm["max_homopoly"],
            "dimer_3end_3end_max": e3, "dimer_3end_internal_max": eint,
            "overlaps_existing_primers": "shared R primer; F primers overlap 5 bp"
            if r["pair_no"] == "1" else "shared R primer with pair1; F overlaps F1 5 bp",
            "notes": "existing formal Phase B pair (frozen; not modified)",
        })

    # extended-flank candidate search (same quality rules; only search window widened)
    seq = genome["Chr8"][gs - 1 - 1500: ge + 1500]
    off = gs - 1 - 1500
    t_lo, t_hi = gs - off, ge - off
    cands = design_amplicon(
        seq, (max(1, t_lo - 1500), max(1, t_lo - 120)),
        (min(len(seq), t_hi + 120), min(len(seq), t_hi + 1500)), n_pairs=30)
    # pick candidate pairs not overlapping existing primers (>20 bp gap)
    picked = []
    for p in cands:
        fpos, rpos = off + p["fwd_pos"], off + p["rev_pos"]
        if any(not (fpos + len(p["fwd_seq"]) - 1 < a - 20 or fpos > b + 20)
               for a, b, _ in existing_primer_positions):
            continue
        if any(not (rpos + len(p["rev_seq"]) - 1 < a - 20 or rpos > b + 20)
               for a, b, _ in existing_primer_positions):
            continue
        picked.append(p)
        if len(picked) >= 3:
            break
    for i, p in enumerate(picked, 1):
        fseq, rseq = p["fwd_seq"], p["rev_seq"]
        fm = primer_metrics(genome, fseq)
        rm = primer_metrics(genome, rseq)
        fpos, rpos = off + p["fwd_pos"], off + p["rev_pos"]
        prod = rpos + len(rseq) - fpos
        cut_in = fpos <= cut <= rpos + len(rseq) - 1
        # shared existing SQ must be inside candidate amplicon
        sseq = rows[0]["seq_primer_seq"]
        spos = int(rows[0]["seq_primer_pos"])
        sq_in = fpos <= spos and spos + len(sseq) - 1 <= rpos + len(rseq) - 1
        e3, eint = dimer_scores({"F": fseq, "R": rseq})
        out.append({
            "row_type": "candidate_extended_flank_1500",
            "pair_id": f"candidate_{i}",
            "fwd_name": f"LOC_Os08g43090-2F_cand{i}",
            "fwd_seq": fseq, "fwd_pos": fpos,
            "fwd_tm": fm["tm"], "fwd_gc": fm["gc"],
            "rev_name": f"LOC_Os08g43090-2R_cand{i}",
            "rev_seq": rseq, "rev_pos": rpos,
            "rev_tm": rm["tm"], "rev_gc": rm["gc"],
            "product_bp": p["product_bp"], "calc_product_bp": prod,
            "cut_inside": "yes" if cut_in else "no",
            "sq_name": rows[0]["seq_primer_name"], "sq_seq": sseq,
            "sq_pos": spos, "sq_inside": "yes" if sq_in else "no",
            "fwd_oligo_ok": fm["oligo_ok"], "rev_oligo_ok": rm["oligo_ok"],
            "sq_oligo_ok": "yes",
            "fwd_unique_hits": fm["unique_hits"],
            "rev_unique_hits": rm["unique_hits"],
            "sq_unique_hits": len(unique_hits(genome, sseq)),
            "fwd_hit_desc": fm["hit_desc"], "rev_hit_desc": rm["hit_desc"],
            "sq_hit_desc": "",
            "fwd_max_homopoly": fm["max_homopoly"],
            "rev_max_homopoly": rm["max_homopoly"],
            "sq_max_homopoly": max_homopoly(sseq),
            "dimer_3end_3end_max": e3, "dimer_3end_internal_max": eint,
            "overlaps_existing_primers": "no overlap (>20 bp gap)",
            "notes": f"extended-flank candidate (flank=1500; same quality rules); "
                     f"design_amplicon score={p.get('score','')}; NOT applied",
        })
    cols = list(out[0].keys())
    for r in out:
        r["baseline_version"] = BASELINE_VERSION
        r["reference_genome"] = REFERENCE_GENOME
        r["generated_at"] = NOW
    cols = ["baseline_version", "reference_genome", "generated_at"] + cols
    write_tsv(OUT / "LOC_Os08g43090_amplicon_review.tsv", cols, out)
    return out


# ---------------------------------------------------------------- main
def main():
    OUT.mkdir(parents=True, exist_ok=True)
    brief, rapmap, rapann, pfam, interpro, go = load_annotations()
    tx = load_transcripts()
    genome = load_genome(sorted({t.chrom for t in tx.values()}))

    vf2_guides = read_tsv(VF2 / "guides_selected.tsv")
    by_gene = defaultdict(list)
    for g in vf2_guides:
        by_gene[g["candidate"]].append(g)
    for g in by_gene:
        by_gene[g].sort(key=lambda r: int(r["guide_no"]))
    summ = {r["candidate"]: r for r in read_tsv(VF2 / "candidate_summary.tsv")}
    pairs = {r["candidate"]: r for r in read_tsv(
        AUDIT / "pair_deletion_analysis.tsv")}

    inframe15 = [c for c, r in pairs.items() if r["frame_shift"] == "no"]
    pfam5 = [c for c, r in pairs.items() if r["domain_disrupted"] == "no"]
    overlap = sorted(set(inframe15) & set(pfam5))
    # corrected analysis for all 47 genes (strand-aware CDS offsets)
    analysis = {}
    for c in pairs:
        iso = summ[c]["isoform"]
        analysis[c] = analyze_deletion(
            by_gene[c], tx[iso], pfam.get(iso, []), interpro.get(iso, []))
    truly_uncovered = [c for c in sorted(pairs) if not analysis[c]["pfam_ov"]]
    overlap_inframe_uncovered = sorted(set(inframe15) & set(truly_uncovered))

    def row_for(c):
        r = pairs[c]
        gs = by_gene[c]
        iso = summ[c]["isoform"]
        t = tx[iso]
        d = analysis[c]
        rapids = sorted(rapmap.get(c, []))
        rapdesc = ""
        if rapids and rapids[0] in rapann:
            rapdesc = clean(rapann[rapids[0]].get("Description", ""), 220)
        b = brief.get(c, {})
        go_terms = sorted(go.get(iso, set()))
        go_str = "; ".join(f"{a}:{dsc}" for a, dsc in go_terms[:8])
        ev, impact, verify = ASSESSMENT.get(
            c, ("当前证据不足", "待补充", "待补充"))
        return {
            "baseline_version": BASELINE_VERSION,
            "reference_genome": REFERENCE_GENOME,
            "generated_at": NOW,
            "candidate": c, "symbol": r.get("symbol", ""),
            "family": summ[c].get("family", ""), "isoform": iso,
            "strand": t.strand, "protein_length_aa": t.spliced_len // 3,
            "cds_length_bp": t.spliced_len,
            "guide1_no": gs[0]["guide_no"],
            "guide1_protospacer": gs[0]["protospacer"],
            "guide1_cut": gs[0]["cut_site"],
            "guide2_no": gs[1]["guide_no"],
            "guide2_protospacer": gs[1]["protospacer"],
            "guide2_cut": gs[1]["cut_site"],
            "genomic_deletion_len_bp": d["genomic_len"],
            "genomic_mod3": d["genomic_mod3"],
            "cds_deleted_bp": d["cds_deleted_bp"],
            "cds_mod3": d["cds_mod3"],
            "genomic_frame_preserved": "yes" if d["genomic_mod3"] == 0 else "no",
            "cds_frame_preserved": d["cds_frame_preserved"],
            "deleted_cds_offsets_range": f"{min(d['cds_offsets'])}-{max(d['cds_offsets'])}"
            if d["cds_offsets"] else "",
            "affected_protein_aa_range": f"{d['aa_min']}-{d['aa_max']}",
            "protein_fraction_deleted_span": d["protein_fraction"],
            "exons_affected": ",".join(str(x) for x in d["exons"]),
            "exons_fully_removed": ",".join(str(x) for x in d["exons_fully_removed"]) or "none",
            "spans_intron": d["spans_intron"],
            "pfam_domains_all": pfam_str(pfam.get(iso, [])),
            "pfam_overlap_bp_corrected": sum(x["bp"] for x in d["pfam_ov"]),
            "pfam_overlap_aa_corrected": sum(x["aa"] for x in d["pfam_ov"]),
            "pfam_overlap_detail": pfam_ov_str(d["pfam_ov"]),
            "pfam_affected": "yes" if d["pfam_ov"] else "no",
            "interpro_overlapping": ipr_ov_str(d["ip_ov"]),
            "annotation_brief": clean(b.get("annotation", ""), 140),
            "is_expressed": b.get("is_expressed", ""),
            "rap_id": rapids[0] if rapids else "NA",
            "rap_description": rapdesc or "NA",
            "go_summary": go_str,
            "possible_functional_impact": impact,
            "evidence_level": ev,
            "evidence_detail": "注释/序列推断；非本基因敲除实验验证",
            "verification_needed": verify,
            "in_inframe_15": "yes" if c in inframe15 else "no",
            "in_pfam_uncovered_5": "yes" if c in pfam5 else "no",
            "truly_pfam_uncovered_corrected": "yes" if not d["pfam_ov"] else "no",
            "interpro_affected": "yes" if d["ip_ov"] else "no",
            "original_pfam_uncovered_5": "yes" if c in pfam5 else "no",
            "correction_note": (
                "removed from Pfam-uncovered list: corrected Pfam overlap "
                f"{sum(x['bp'] for x in d['pfam_ov'])}bp (frozen audit said 0; "
                "minus-strand coordinate bug)"
                if (c in pfam5 and d["pfam_ov"]) else
                "remains truly Pfam-uncovered (frozen audit 0bp; corrected 0bp)"
                if (c in pfam5 and not d["pfam_ov"]) else
                f"newly identified as truly Pfam-uncovered after strand correction "
                f"(frozen audit reported {r.get('pfam_overlap_bp', '')}bp)"
                if (c not in pfam5 and not d["pfam_ov"]) else ""),
            "overlap_both_lists": "yes" if c in overlap_inframe_uncovered else "no",
            "audit_pfam_overlap_bp": r.get("pfam_overlap_bp", ""),
            "audit_pfam_discrepancy": "yes" if
            ((float(r.get("pfam_overlap_bp", 0) or 0) > 0) != bool(d["pfam_ov"]))
            else "no",
            "audit_genomic_frame_shift": r.get("frame_shift", ""),
        }

    inframe_rows = [row_for(c) for c in sorted(inframe15)]
    pfam_rows = [row_for(c) for c in sorted(truly_uncovered)]
    pfam5_rows = [row_for(c) for c in sorted(pfam5)]
    write_tsv(OUT / "inframe_deletion_review.tsv",
              list(inframe_rows[0].keys()), inframe_rows)
    write_tsv(OUT / "pfam_uncovered_review.tsv",
              list(pfam_rows[0].keys()), pfam_rows)
    write_tsv(OUT / "pfam5_correction.tsv",
              list(pfam5_rows[0].keys()), pfam5_rows)

    # corrected all-47 table
    all_rows = []
    for c in sorted(pairs):
        r = pairs[c]
        iso = summ[c]["isoform"]
        t = tx[iso]
        d = analysis[c]
        all_rows.append({
            "baseline_version": BASELINE_VERSION,
            "reference_genome": REFERENCE_GENOME,
            "generated_at": NOW,
            "candidate": c, "symbol": r.get("symbol", ""),
            "isoform": iso, "strand": t.strand,
            "genomic_deletion_len_bp": d["genomic_len"],
            "genomic_mod3": d["genomic_mod3"],
            "audit_frame_shift": r.get("frame_shift", ""),
            "cds_deleted_bp": d["cds_deleted_bp"],
            "cds_mod3": d["cds_mod3"],
            "cds_frame_preserved": d["cds_frame_preserved"],
            "frame_class_changed_vs_audit": "yes" if
            ((d["genomic_mod3"] == 0) != (d["cds_mod3"] == 0)) else "no",
            "pfam_overlap_bp_audit": r.get("pfam_overlap_bp", ""),
            "pfam_overlap_bp_corrected": sum(x["bp"] for x in d["pfam_ov"]),
            "pfam_overlap_detail_corrected": pfam_ov_str(d["pfam_ov"]),
            "interpro_overlapping_corrected": ipr_ov_str(d["ip_ov"]),
            "interpro_affected": "yes" if d["ip_ov"] else "no",
            "pfam_sign_discrepancy_vs_audit": "yes" if
            ((float(r.get("pfam_overlap_bp", 0) or 0) > 0) != bool(d["pfam_ov"]))
            else "no",
            "in_inframe_15": "yes" if c in inframe15 else "no",
            "in_pfam_uncovered_5": "yes" if c in pfam5 else "no",
            "truly_pfam_uncovered_corrected": "yes" if not d["pfam_ov"] else "no",
        })
    write_tsv(OUT / "pair_deletion_cds_review_all47.tsv",
              list(all_rows[0].keys()), all_rows)

    amp_rows = build_amplicon_review(genome)

    # ---- structured recipient validation target tables ----
    guide_targets = []
    for g in vf2_guides:
        gs, ge = int(g["guide_start"]), int(g["guide_end"])
        chrom = g["chrom"]
        if g["strand"] == "+":
            ref23 = genome[chrom][gs - 1:ge + 3]
        else:
            ref23 = genome[chrom][gs - 4:ge]
        guide_targets.append({
            "baseline_version": BASELINE_VERSION,
            "reference_genome": REFERENCE_GENOME,
            "generated_at": NOW,
            "candidate": g["candidate"], "guide_no": g["guide_no"],
            "chrom": chrom, "guide_start": gs, "guide_end": ge,
            "strand": g["strand"], "cut_site": g["cut_site"],
            "protospacer": g["protospacer"], "pam": g["pam"],
            "guide_strand_23nt": g["protospacer"] + g["pam"],
            "ref_plus_strand_target_23nt": ref23,
            "checks": "SNP/InDel in protospacer(1-20), PAM(1-3), seed(8-20), "
                      "cut site; classify match/mismatch/PAM loss",
        })
    write_tsv(OUT / "recipient_validation_targets.tsv",
              list(guide_targets[0].keys()), guide_targets)

    rev_amp_path = BASE / "phaseB_vfinal2_revision" / "amplicon_primers.tsv"
    amp_src = rev_amp_path if rev_amp_path.exists() else PHASEB / "amplicon_primers.tsv"
    amp_all = read_tsv(amp_src)
    primer_targets = []
    sq_done = set()
    for r in amp_all:
        chrom = r["chrom"]
        src = ("revision_addendum"
               if (r["candidate"] == "LOC_Os08g43090" and r["guide_no"] == "2"
                   and r["pair_no"] == "3") else "frozen_phaseB_vfinal2")
        for role, name, seq, pos in (
                ("fwd", r["fwd_name"], r["fwd_seq"], int(r["fwd_pos"])),
                ("rev", r["rev_name"], r["rev_seq"], int(r["rev_pos"]))):
            gplus = genome[chrom][pos - 1:pos - 1 + len(seq)]
            primer_targets.append({
                "baseline_version": BASELINE_VERSION,
                "reference_genome": REFERENCE_GENOME,
                "generated_at": NOW,
                "source": src, "candidate": r["candidate"],
                "guide_no": r["guide_no"], "pair_no": r["pair_no"],
                "primer_role": role, "primer_name": name,
                "primer_seq": seq, "chrom": chrom, "genome_pos": pos,
                "genome_plus_binding_seq": gplus,
                "checks": "SNP/InDel in primer binding site, especially 3' 1-5 nt",
            })
        sq_key = (r["candidate"], r["guide_no"])
        if sq_key not in sq_done:
            sq_done.add(sq_key)
            sseq = r["seq_primer_seq"]
            spos = int(r["seq_primer_pos"])
            gplus = genome[chrom][spos - 1:spos - 1 + len(sseq)]
            primer_targets.append({
                "baseline_version": BASELINE_VERSION,
                "reference_genome": REFERENCE_GENOME,
                "generated_at": NOW,
                "source": src, "candidate": r["candidate"],
                "guide_no": r["guide_no"], "pair_no": "shared",
                "primer_role": "SQ(" + r["seq_primer_dir"] + ")",
                "primer_name": r["seq_primer_name"],
                "primer_seq": sseq, "chrom": chrom, "genome_pos": spos,
                "genome_plus_binding_seq": gplus,
                "checks": "SNP/InDel in SQ binding site, especially 3' 1-5 nt",
            })
    write_tsv(OUT / "recipient_primer_binding_targets.tsv",
              list(primer_targets[0].keys()), primer_targets)

    interval_rows = []
    for c in sorted(pairs):
        r = pairs[c]
        gs = by_gene[c]
        t = tx[summ[c]["isoform"]]
        c1, c2 = int(gs[0]["cut_site"]), int(gs[1]["cut_site"])
        lo, hi = min(c1, c2), max(c1, c2)
        seq = genome[gs[0]["chrom"]][lo:hi]
        interval_rows.append({
            "baseline_version": BASELINE_VERSION,
            "reference_genome": REFERENCE_GENOME,
            "generated_at": NOW,
            "candidate": c, "symbol": r.get("symbol", ""),
            "chrom": gs[0]["chrom"], "strand": t.strand,
            "cut1": c1, "cut2": c2,
            "interval_start_after_cut1": lo + 1,
            "interval_end_at_cut2": hi,
            "interval_len_bp": hi - lo,
            "interval_sequence_plus_strand": seq,
            "cds_deleted_bp_corrected": len(analysis[c]["cds_offsets"]),
            "cds_mod3_corrected": analysis[c]["cds_mod3"],
            "checks": "compare recipient vs reference interval sequence; "
                      "recompute deletion length and CDS frame in recipient",
        })
    write_tsv(OUT / "recipient_dual_guide_intervals.tsv",
              list(interval_rows[0].keys()), interval_rows)

    # recipient checklist
    checklist = f"""实验材料（转化受体）适配检查清单
==================================
基准版本: {BASELINE_VERSION}
Phase B: results/09_crispr/phaseB_vfinal2 (frozen, commit 4524051)
参考基因组: {REFERENCE_GENOME}
生成时间: {NOW}
当前状态: 未提供实验材料（受体品种）序列；以下各项全部为【待验证/待数据】，
          不得将 Nipponbare 参考基因组与实验受体默认视为一致。

一、所需输入数据清单
1. 实验材料（转化受体）基因组组装 FASTA（染色体/contig 级别；含 N 处理说明），
   或至少覆盖 47 个目标基因位点及全部引物结合区的靶向捕获/扩增子组装序列。
2. 原始测序 reads（WGS 推荐 ≥20×，或目标区域扩增子测序 ≥100×）及测序平台/
   样本信息（品种名、株系、倍性、参考版本）。
3. 变异检测结果（VCF：SNP/InDel；含 FILTER/PASS 与基因型；建议同时提供原始
   BAM/CRAM 以便复核）。
4. 若为多份材料/单株，需提供样本清单与对应关系（每个材料一套结果）。

二、检查项（逐项输出：位点、参考序列、材料序列、变异类型、影响、结论）
1. 94 条 guide 靶位点 SNP/InDel
   - 对每条 guide 提取参考基因组 23 nt（20 nt protospacer + 3 nt PAM）及上下游
     各 200 bp 作为比对窗口。
   - 在材料中核对 protospacer 20 nt 与 PAM 是否与参考一致；记录 SNP/InDel
     位置（相对 protospacer 1–20、PAM 1–3）、是否位于种子区（protospacer 8–20）
     或近 PAM 区、是否改变切割。
   - 输出：每条 guide 的靶位点一致性表（94 行）。
2. PAM 完整性
   - 逐条核对材料中 PAM 是否为 NGG（或设计时的 PAM 序列）；PAM 内 SNP/InDel
     可能显著影响 Cas9 切割；标记 PAM 破坏/新 PAM 产生。
3. 引物结合区域 SNP/InDel
   - 对 Phase B 全部扩增子引物（冻结包 554 对 = 1108 条 fwd/rev；修订增补包
     新增 LOC_Os08g43090 g2 第 3 对 F3/R3，共 555 对 = 1110 条）及 94 条 SQ
     引物，在材料基因组中定位其结合区（按参考坐标与引物序列精确/近似匹配），
     核对结合区序列；重点检查 3' 端 1–5 nt 及长度 20–24 nt 区域内的 SNP/InDel。
   - 注意：cassette_method2 引物用于载体构建（非基因组扩增），不在此项做
     基因组结合检查；但若材料用于 Cas9 载体设计，可单独核对 guide 序列。
4. 预期扩增子长度和序列
   - 用材料基因组做电子 PCR（in silico PCR）：核对 555 对引物（含修订新增
     F3/R3，预期 1245 bp）的产物长度、产物序列、是否包含对应 guide 切点；
     与参考产物长度/序列比较，记录因 SNP/InDel 导致的长度变化或扩增失败风险。
5. 双 guide 两个切点之间的序列差异
   - 对 47 个基因提取两条 guide 切点之间区间（参考基因组），在材料中比较该
     区间序列；记录 SNP/InDel、插入/缺失长度变化，并按材料序列重新计算
     实际删除长度与 CDS 阅读框变化（注意参考分析中已发现 4 个基因在 CDS
     层面为移码，见 functional_review_summary.txt）。
6. 可能影响 guide 结合和引物扩增的变异
   - 汇总所有位于 guide 种子区/PAM、引物 3' 端/结合区、扩增子引物结合区及
     切点间区间的变异；按“可能破坏结合/可能不影响/需实验验证”分类。
   - 若材料中变异导致参考 guide 不匹配，需人工评估是否需要重新设计（本轮
     不自动修改任何 guide/引物/载体）。

三、验收与交付格式建议
- 建议输出：recipient_guide_targets.tsv（94 行）、recipient_pam_check.tsv、
  recipient_primer_bindings.tsv（引物级）、recipient_amplicon_insilico_pcr.tsv、
  recipient_dual_guide_intervals.tsv、recipient_variant_impact_summary.txt。
- 所有检查需保留：参考版本（MSU r7/IRGSP-1.0）、材料版本/样本 ID、软件与
  参数、参考坐标与材料坐标、判定结论。
- 未取得材料序列前，以上检查均为“待验证”；不得以 Nipponbare 结果替代。
- 配套结构化目标表（本目录）: recipient_validation_targets.tsv (94 guide),
  recipient_primer_binding_targets.tsv (555 对引物 + 94 SQ), 
  recipient_dual_guide_intervals.tsv (47 区间)。

四、当前已知需特别关注位点（来自本轮审阅）
- LOC_Os08g43090 g2：冻结包 2 对（F1/F2 共享 R1 且 F1/F2 重叠 5 bp）+ 修订
  增补包第 3 对独立引物 F3/R3（产物 1245 bp）；优先检查其 F1/F2/F3、R1/R3
  与共享 SQ 的结合区。
- 47 个双 guide 区间中 15 个基因组删除长度为 3 的倍数，但其中 4 个在 CDS
  层面为移码（LOC_Os07g48450/07g48820/08g07970/12g02440）；材料中若发生
  额外 InDel，阅读框结论需重新计算。
- 校正后全 47 基因真正无 Pfam 重叠 8 个（02g45054/03g08460/03g08470/
  03g08490/05g50310/07g42510/11g02480/12g10630）；其中 03g08460 覆盖
  InterPro ERF DNA-binding 域，05g50310/12g10630 覆盖 InterPro ZF-HD
  homeobox 域，其余 5 个无 InterPro 域重叠；材料变异评估时应按链校正后的
  结构域坐标核对。
"""
    (OUT / "recipient_genotype_validation_checklist.txt").write_text(
        checklist, encoding="utf-8")

    # summary text
    n_inf = len(inframe_rows)
    n_cds_fs = sum(1 for r in inframe_rows if r["cds_frame_preserved"] == "no")
    n_cds_in = n_inf - n_cds_fs
    lines = []
    lines.append("vfinal2 Phase B 功能效果审阅准备报告")
    lines.append("=" * 72)
    lines.append(f"基准版本: {BASELINE_VERSION}")
    lines.append(f"Phase B 冻结包: results/09_crispr/phaseB_vfinal2 (commit 4524051)")
    lines.append(f"参考基因组: {REFERENCE_GENOME}")
    lines.append(f"生成时间: {NOW}")
    lines.append("")
    lines.append("重要声明: 本报告仅基于注释与序列/结构域推断，不是实验验证结果；"
                 "不得将框内删除直接认定为功能保留或功能失活。")
    lines.append("")
    lines.append("一、证据等级定义")
    lines.append("-" * 72)
    lines.append("  直接注释支持（非本基因实验验证）：RAP-DB/MSU 有明确基因/结构域"
                 "描述，且删除覆盖该注释结构域或关键区域；仍属注释推断。")
    lines.append("  基于序列/结构域推断：主要依据 Pfam/InterPro 结构域或同源注释，"
                 "缺少本基因直接功能实验。")
    lines.append("  当前证据不足：无已知结构域/基序覆盖，或基因功能注释不足。")
    lines.append("")
    lines.append("二、15 个基因组框内删除基因（genomic deletion length mod3 == 0）")
    lines.append("-" * 72)
    lines.append(f"  共 {n_inf} 个；按 CDS 偏移校正后：CDS 层面框内 {n_cds_in} 个，"
                 f"CDS 层面移码 {n_cds_fs} 个"
                 + (": " + "; ".join(r["candidate"] for r in inframe_rows
                                     if r["cds_frame_preserved"] == "no")
                    if n_cds_fs else "") + "。")
    for r in inframe_rows:
        lines.append(
            f"  {r['candidate']} {r['symbol']}: 基因组删除 {r['genomic_deletion_len_bp']}bp"
            f"(mod3={r['genomic_mod3']}); CDS 删除 {r['cds_deleted_bp']}bp"
            f"(mod3={r['cds_mod3']}, 框内={r['cds_frame_preserved']}); "
            f"蛋白 aa{r['affected_protein_aa_range']}; 外显子 {r['exons_affected']}"
            f"{'(完全删除:'+r['exons_fully_removed']+')' if r['exons_fully_removed']!='none' else ''}; "
            f"跨内含子={r['spans_intron']}; Pfam={r['pfam_overlap_detail']}; "
            f"证据={r['evidence_level']}")
        lines.append(f"    影响: {r['possible_functional_impact']}")
    lines.append("")
    lines.append("三、Pfam 未覆盖校正：真正无 Pfam 重叠的 8 个基因（与 InterPro 分开统计）")
    lines.append("-" * 72)
    lines.append("  原始审计 5 个列表: " + "; ".join(sorted(pfam5)))
    lines.append("  校正后真正无 Pfam 重叠 8 个: " + "; ".join(truly_uncovered))
    lines.append("  与 15 个框内删除基因重叠（校正后 8 列表）: "
                 + "; ".join(overlap_inframe_uncovered))
    lines.append("  原始 5 个列表校正: 08g34010 实际覆盖 PF04770 106bp、09g24820 "
                 "覆盖 10bp（均移出未覆盖列表）；02g45054/05g50310/12g10630 维持 "
                 "0bp；新增 03g08460/03g08470/03g08490/07g42510/11g02480 共 5 个"
                 "（审计旧值因负链 bug 误报有重叠）。")
    lines.append("  8 个真正无 Pfam 重叠基因中，有 InterPro 域重叠的: "
                 + "; ".join(r["candidate"] for r in pfam_rows
                             if r["interpro_affected"] == "yes")
                 + f"（共 {sum(1 for r in pfam_rows if r['interpro_affected'] == 'yes')} 个）；"
                 "无 Pfam 且无 InterPro 域重叠的: "
                 + "; ".join(r["candidate"] for r in pfam_rows
                             if r["interpro_affected"] == "no"))
    for r in pfam_rows:
        lines.append(
            f"  {r['candidate']} {r['symbol']}: 基因组删除 {r['genomic_deletion_len_bp']}bp; "
            f"CDS 删除 {r['cds_deleted_bp']}bp (mod3={r['cds_mod3']}); "
            f"Pfam={r['pfam_overlap_detail']}; InterPro={r['interpro_overlapping']}; "
            f"证据={r['evidence_level']}")
        lines.append(f"    影响: {r['possible_functional_impact']}")
    lines.append("")
    lines.append("四、LOC_Os08g43090 g2 扩增子引物专项复核")
    lines.append("-" * 72)
    ex = [r for r in amp_rows if r["row_type"] == "existing_pair"]
    ca = [r for r in amp_rows if r["row_type"].startswith("candidate")]
    for r in ex:
        lines.append(f"  {r['pair_id']}: F {r['fwd_seq']}@{r['fwd_pos']} Tm{r['fwd_tm']} "
                     f"/ R {r['rev_seq']}@{r['rev_pos']} Tm{r['rev_tm']} "
                     f"产物 {r['product_bp']}bp; cut_inside={r['cut_inside']}; "
                     f"SQ_inside={r['sq_inside']}; unique F/R/SQ="
                     f"{r['fwd_unique_hits']}/{r['rev_unique_hits']}/{r['sq_unique_hits']}; "
                     f"dimer={r['dimer_3end_3end_max']}/{r['dimer_3end_internal_max']}; "
                     f"{r['overlaps_existing_primers']}")
    lines.append(f"  两对现有引物: 均满足原有质量约束且在参考基因组唯一；但共享同一"
                 f"反向引物，F1/F2 结合位点重叠 5 bp，不是独立两对；无强 3' 互补"
                 f"二聚体信号。")
    if ca:
        lines.append(f"  扩大搜索窗口至 flank=1500（不改变引物质量标准）后找到 "
                     f"{len(ca)} 个与现有引物不重叠的候选对；首选候选:")
        r = ca[0]
        lines.append(f"    F {r['fwd_seq']}@{r['fwd_pos']} Tm{r['fwd_tm']} GC{r['fwd_gc']}% "
                     f"/ R {r['rev_seq']}@{r['rev_pos']} Tm{r['rev_tm']} GC{r['rev_gc']}% "
                     f"产物 {r['product_bp']}bp; cut_inside={r['cut_inside']}; "
                     f"SQ_inside={r['sq_inside']}; unique F/R/SQ="
                     f"{r['fwd_unique_hits']}/{r['rev_unique_hits']}/{r['sq_unique_hits']}; "
                     f"oligo_ok={r['fwd_oligo_ok']}/{r['rev_oligo_ok']}; "
                     f"max_homopoly F/R={r['fwd_max_homopoly']}/{r['rev_max_homopoly']}; "
                     f"dimer={r['dimer_3end_3end_max']}/{r['dimer_3end_internal_max']}")
        lines.append("    该候选已按批准写入独立 Phase B revision/addendum "
                     "(results/09_crispr/phaseB_vfinal2_revision/)；冻结包 "
                     "phaseB_vfinal2/ 未修改。")
    else:
        lines.append("  扩大搜索窗口后未找到与现有引物不重叠且满足全部质量约束的"
                     "第三对候选；保留两对并记录原因。")
    lines.append("  无受体材料变异数据：参考基因组结合区唯一、低复杂度检查通过；"
                 "材料中是否存在 SNP/InDel 仍为待验证。")
    lines.append("")
    lines.append("五、实验材料适配检查")
    lines.append("-" * 72)
    lines.append("  当前无受体材料序列；检查清单见 recipient_genotype_validation_checklist.txt。")
    lines.append("  覆盖：94 guide 靶位点 SNP/InDel、PAM 完整性、554 对（冻结）/"
                 "555 对（修订）扩增子引物结合区、94 SQ、47 个双 guide 删除区间、"
                 "影响结合/扩增的变异。")
    lines.append("")
    lines.append("六、尚未解决的问题与需要人工决策的设计问题")
    lines.append("-" * 72)
    lines.append("  1) 负链坐标 bug 已修复：reference.py spliced_pos_of_cds_offset 现按"
                 "链方向换算（正链 s+(off-o1)，负链 e-(off-o1)）；domain_genomic_interval"
                 " 与新增 cds_offsets_in_genomic_interval / cds_offsets_between_cuts 均已"
                 "通过正链/负链/跨外显子/跨内含子单元测试。冻结审计 pair_deletion_analysis.tsv"
                 " 旧值保留未改；校正结果见本目录；Phase A 影响另见 "
                 "results/09_crispr/phaseA_domain_fix_audit/（本轮不覆盖 vfinal2）。")
    lines.append("  2) 15 个“基因组框内删除”基因中 4 个（LOC_Os07g48450、"
                 "LOC_Os07g48820、LOC_Os08g07970、LOC_Os12g02440）在 CDS 层面"
                 "为移码（基因组区间跨内含子，CDS 实际删除长度 mod3≠0）；不应"
                 "按框内删除处理。")
    lines.append("  3) LOC_Os08g43090 g2 第三对独立引物 F3/R3 已写入独立 revision "
                 "addendum（phaseB_vfinal2_revision/）；冻结包 phaseB_vfinal2/ 保留"
                 "原 2 对未修改；是否将 revision 正式替代冻结包需人工确认。")
    lines.append("  4) 校正后真正无 Pfam 重叠 8 个（02g45054/03g08460/03g08470/"
                 "03g08490/05g50310/07g42510/11g02480/12g10630）；其中 03g08460 "
                 "有 InterPro ERF DNA-binding 域重叠，05g50310/12g10630 有 "
                 "InterPro ZF-HD homeobox 域重叠，其余 5 个无 InterPro 域重叠；"
                 "原始 5 个校正见 pfam5_correction.tsv。")
    lines.append(f"  5) 15 个框内删除基因与校正后 8 个真正 Pfam 未覆盖基因有 "
                 f"{len(overlap_inframe_uncovered)} 个重叠（"
                 + "; ".join(overlap_inframe_uncovered)
                 + f"），合并去重后共 {len(set(inframe15) | set(truly_uncovered))} "
                 "个基因；统计时不应重复计数。")
    lines.append("  6) 无实验材料（受体）序列：参考-材料一致性、guide/PAM/引物"
                 "结合区变异均待验证；不得默认 Nipponbare 与受体一致。")
    lines.append("  7) 所有功能影响判断均为注释/序列推断，不是实验验证；框内删除"
                 "不等于功能保留或失活；需 T0 测序与表型/分子实验确认。")
    (OUT / "functional_review_summary.txt").write_text(
        "\n".join(lines) + "\n", encoding="utf-8")

    readme = f"""vfinal2 Phase B 功能效果审阅目录（校正版）
==================================
基准版本: {BASELINE_VERSION}
Phase B 冻结包: results/09_crispr/phaseB_vfinal2 (commit 4524051)
Phase B 修订包: results/09_crispr/phaseB_vfinal2_revision (addendum, 未替代冻结包)
参考基因组: {REFERENCE_GENOME}
生成时间: {NOW}
生成脚本: modules/crispr/functional_review.py

文件清单:
- inframe_deletion_review.tsv        15 个基因组框内删除基因逐基因审阅（含 CDS 校正）
- pfam_uncovered_review.tsv          8 个真正无 Pfam 重叠基因审阅（InterPro 分开列）
- pfam5_correction.tsv               原始 5 个 Pfam 未覆盖基因校正明细
- pair_deletion_cds_review_all47.tsv 全 47 基因按 CDS 偏移/链方向校正的删除与
                                     Pfam/InterPro 分析（含与审计旧值差异标记）
- LOC_Os08g43090_amplicon_review.tsv 现有 2 对 + 扩展候选（pair3 已入 revision）
- recipient_genotype_validation_checklist.txt 受体材料适配检查清单
- recipient_validation_targets.tsv   94 条 guide 靶位点参考序列与检查项
- recipient_primer_binding_targets.tsv 555 对引物 + 94 SQ 结合区目标（1204 行）
- recipient_dual_guide_intervals.tsv 47 个双 guide 删除区间参考序列
- functional_review_summary.txt      功能审阅汇总（含证据等级、重叠标记、
                                     未解决问题与人工决策项）
- README.txt                         本文件

重要边界:
- 本目录为审阅准备报告，不修改任何 guide、引物、载体或冻结 Phase B/vfinal2 文件。
- 所有功能判断基于注释/序列/结构域推断，不是实验验证；框内删除不等于
  功能保留或失活；预测结果不是实验验证结果。
- 无受体材料序列；参考基因组-材料一致性 = 待验证，未默认一致。
- reference.py 负链坐标 bug 已修复；本目录使用修复后的 CDS/protein 坐标。
- 冻结提交 72e56ca 中的 phaseB_vfinal2_review/ 保持原样，本目录为校正版。
"""
    (OUT / "README.txt").write_text(readme, encoding="utf-8")
    print(f"[functional_review] outputs -> {OUT}")
    print(f"[functional_review] inframe={len(inframe_rows)} "
          f"truly_pfam_uncovered={len(pfam_rows)} "
          f"overlap={len(overlap_inframe_uncovered)} "
          f"all47={len(all_rows)} amp_rows={len(amp_rows)}")


if __name__ == "__main__":
    main()
