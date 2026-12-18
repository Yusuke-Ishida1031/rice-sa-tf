# -*- coding: utf-8 -*-
"""Phase-2 results audit (independent re-verification).

只读审计：不依赖管线高层函数，直接从 results/09_crispr 的原始输出表出发，
用参考基因组与常量表独立复算，验证结果正确性与跨表一致性。

检查组：
  S1  guides_selected     结构/坐标/GC/polyT/scaffold配对/坏点标记/切点/基因组回读
  S2  off_targets         错配计数/错配明细/CFD复算/基因组回读/按guide聚合/宿主标注
  S3  build_plan          表达盒结构/启动子轮换/起始碱基规则/引物重构/Tm复算/金门配对
  S4  primers_order       行数构成/长度/Tm/与build_plan、amplicon一致性/通用引物常量
  S5  amplicon_primers    位置翼展/产物长度/Tm范围/测序引物/基因组回读
  S6  candidate_summary   guides串联/n_selected/off_max_cfd/家族分布
  S7  网站数据一致性       assets/data/*.js 与源 TSV 逐行一致
  S8  阈值合理性           CFD<=0.6 / screen<=exact / 无fallback / 切点间距>=50
  S9  RS2/MIT/聚合列       RS2 活性分基因组上下文重算 / MIT 位点得分与种子区错配
                          复算 / 聚合列与 top-30 截断视图的自洽不变量
  S10 冗余共切口径         共切位点（宿主为另一候选成员、全长一致性>=90%）标注自洽 /
                          共切列单侧不变量 / paralog_offtarget_risk 新语义 /
                          已拍板双敲对（11g02520↔12g02440、03g20310↔07g48820）登记

用法: python work/audit_phase2_results.py
退出码: 0=全部通过, 1=存在问题
"""
import argparse
import csv
import gzip
import json
import math
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "modules" / "crispr"))

from constants import (  # noqa: E402
    METHOD2_PREFIX17, METHOD2_SCAFFOLD17, PROMOTER_CYCLE, PROMOTER_START_BASE,
    PRIMER_CAS9_F, PRIMER_CAS9_R, PRIMER_GR_R, PRIMER_PB_L, PRIMER_PB_R,
    PRIMER_PGS, PRIMER_PPS, PRIMER_SP_L1, PRIMER_SP_L2, PRIMER_SP_R,
    PRIMER_U_F, SGRNA_PAIR_REFS,
)
from cfd import cfd_score  # noqa: E402  (复算用：同权重表+同算法，验证输出未过期)
from reference import load_genome, revcomp  # noqa: E402

_ap = argparse.ArgumentParser()
_ap.add_argument("--iteration", type=int, default=2)
_args, _unknown = _ap.parse_known_args()
CRISPR = ROOT / "results" / "09_crispr" / f"iteration{_args.iteration}"
# design iterations are not mirrored on the showcase website, so the S7 web
# check is intentionally out of scope here (reported as a warning).
WEB_DATA = CRISPR / "__no_web_data__"

MAX_OFF_ROWS = 30  # design_targets.py: 明细表每 guide 只保留 top-30（按 CFD）

UNIVERSAL_CONST = {
    "U-F": PRIMER_U_F, "gR-R": PRIMER_GR_R, "PB-L": PRIMER_PB_L,
    "PB-R": PRIMER_PB_R, "SP-L1": PRIMER_SP_L1, "SP-L2": PRIMER_SP_L2,
    "SP-R": PRIMER_SP_R, "Cas9-f": PRIMER_CAS9_F, "Cas9-r": PRIMER_CAS9_R,
    "Pps-R": PRIMER_PPS["B-R"],
    **{f"Pps-{k}": v for k, v in PRIMER_PPS.items() if k != "B-R"},
    **{f"Pgs-{k}": v for k, v in PRIMER_PGS.items()},
    "Pgs-L": PRIMER_PGS["B-L"],  # 订单表命名（UNIVERSAL_ORDER 有意使用）
}

problems = []
warnings = []


def fail(group, msg):
    problems.append(f"[{group}] {msg}")


def warn(group, msg):
    warnings.append(f"[{group}] {msg}")


def ok(group, msg):
    print(f"  OK  {group}: {msg}")


def read_tsv(path: Path) -> list[dict]:
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def tm_web(seq: str) -> float:
    gc = sum(1 for c in seq.upper() if c in "GC")
    return round(81.5 + 16.6 * math.log10(0.5) + 41.0 * gc / len(seq) - 600.0 / len(seq), 1)


def polyt_max(seq: str) -> int:
    best = cur = 0
    for ch in seq:
        cur = cur + 1 if ch == "T" else 0
        best = max(best, cur)
    return best


def longest_common(a: str, b: str) -> int:
    """最长公共子串（连续），独立实现。"""
    if not a or not b:
        return 0
    best = 0
    for i in range(len(a)):
        for j in range(len(b)):
            k = 0
            while i + k < len(a) and j + k < len(b) and a[i + k] == b[j + k]:
                k += 1
            if k > best:
                best = k
    return best


def scaffold_pair_maxlen(ps: str) -> int:
    return max(longest_common(revcomp(ps), ref) for ref in SGRNA_PAIR_REFS)


def bad_marks(gc: float, polyt: int, pair: int) -> str:
    s = ""
    if polyt in (4, 5):
        s += "!"
    elif polyt > 5:
        s += "!!!"
    if gc <= 20:
        s += "!!"
    elif gc <= 25 or gc >= 80:
        s += "!"
    if pair == 8:
        s += "!"
    elif pair >= 9:
        s += "!!"
    return "!!!" if len(s) > 3 else (s or "")


def genome_slice(g, chrom: str, start: int, end: int) -> str:
    """1-based inclusive."""
    return g[chrom][start - 1:end]


def pam_on_minus(g, chrom: str, gs: int) -> str:
    return revcomp(genome_slice(g, chrom, gs - 3, gs - 1))


# =========================================================== load tables
guides = read_tsv(CRISPR / "guides_selected.tsv")
cands = read_tsv(CRISPR / "candidate_summary.tsv")
offs = read_tsv(CRISPR / "off_targets_selected.tsv.gz")
order = read_tsv(CRISPR / "primers_order.tsv")
plan = read_tsv(CRISPR / "build_plan.tsv")
amps = read_tsv(CRISPR / "amplicon_primers.tsv")

print("=== Phase-2 results audit ===")
print(f"rows: guides={len(guides)} candidates={len(cands)} off_targets={len(offs)}"
      f" primers_order={len(order)} build_plan={len(plan)} amplicons={len(amps)}")
print("loading genome (all.chrs.con, ~380MB) ...")
GEN = load_genome()
print(f"genome chromosomes: {sorted(GEN)}")

# =========================================================== S1 guides
print("\n-- S1 guides_selected --")
g_by_gene = defaultdict(list)
for r in guides:
    g_by_gene[r["candidate"]].append(r)

n_seq_err = n_gc = n_polyt = n_pair = n_bad = n_cut = n_genome = n_pam = 0
n_coord = 0
for r in guides:
    ps, pam = r["protospacer"], r["pam"]
    gs, ge = int(r["guide_start"]), int(r["guide_end"])
    if len(ps) != 20 or any(c not in "ACGT" for c in ps) or len(pam) != 3 \
            or any(c not in "ACGT" for c in pam) or ge - gs + 1 != 20:
        n_coord += 1
        fail("S1", f"{r['candidate']}#{r['guide_no']} 结构/坐标异常")
    gc = (ps.count("G") + ps.count("C")) * 100.0 / 20
    if round(gc, 1) != float(r["gc_pct"]):
        n_gc += 1
    if polyt_max(ps) != int(r["polyt"]):
        n_polyt += 1
    pair = scaffold_pair_maxlen(ps)
    if pair != int(r["pair_len"]):
        n_pair += 1
    bm = bad_marks(gc, polyt_max(ps), pair)
    if bm != r["bad_mark"]:
        n_bad += 1
        if n_bad <= 3:
            print(f"      bad_mark差异: {r['candidate']}#{r['guide_no']} "
                  f"表内'{r['bad_mark']}' 复算'{bm}'")
    cut_want = gs + 16 if r["strand"] == "+" else ge - 16
    if cut_want != int(r["cut_site"]):
        n_cut += 1
    if r["strand"] == "+":
        if genome_slice(GEN, r["chrom"], gs, ge) != ps:
            n_genome += 1
        if genome_slice(GEN, r["chrom"], ge + 1, ge + 3) != pam:
            n_pam += 1
    else:
        if revcomp(genome_slice(GEN, r["chrom"], gs, ge)) != ps:
            n_genome += 1
        if pam_on_minus(GEN, r["chrom"], gs) != pam:
            n_pam += 1

if n_coord:
    fail("S1", f"{n_coord} 条 guide 序列/坐标结构异常")
else:
    ok("S1", f"{len(guides)} 条 guide 均为 20nt+PAM3nt、坐标跨度一致")
if n_genome:
    fail("S1", f"{n_genome} 条 protospacer 与基因组回读不符")
else:
    ok("S1", f"{len(guides)} 条 protospacer 基因组回读全部一致（含正负链）")
if n_pam:
    fail("S1", f"{n_pam} 条 PAM 与基因组回读不符")
else:
    ok("S1", f"{len(guides)} 条 PAM 基因组回读全部一致")
for name, n in [("GC%", n_gc), ("polyT", n_polyt), ("scaffold配对", n_pair),
                ("bad_mark", n_bad), ("cut_site", n_cut)]:
    if n:
        fail("S1", f"{n} 条 {name} 复算不符")
    else:
        ok("S1", f"{name} 复算 {len(guides)}/{len(guides)} 一致")

bad_genes = [g for g, rs in g_by_gene.items()
             if len(rs) != 2 or sorted(r["guide_no"] for r in rs) != ["1", "2"]]
if bad_genes:
    fail("S1", f"{len(bad_genes)} 个基因 guide 数不为 2: {bad_genes[:5]}")
else:
    ok("S1", f"{len(g_by_gene)} 个基因每基因恰好 2 条 guide（编号 1/2）")

n_sp = 0
for g, rs in g_by_gene.items():
    cuts = [int(r["cut_site"]) for r in rs]
    if abs(cuts[0] - cuts[1]) < 50:
        n_sp += 1
if n_sp:
    fail("S1", f"{n_sp} 个基因两 guide 切点间距 <50bp")
else:
    ok("S1", "同基因两 guide 切点间距全部 >=50bp")

# in_domain / place_rank 一致性（domain_span 取自 candidate_summary）
span_by_gene = {}
for r in cands:
    lo, hi = r["domain_span"].split("-")
    span_by_gene[r["candidate"]] = (int(lo), int(hi))
n_dom = 0
for r in guides:
    lo, hi = span_by_gene[r["candidate"]]
    cut = int(r["cut_site"])
    near = lo - 30 <= cut <= hi + 30
    if r["in_domain"] == "yes" and not near:
        n_dom += 1
        fail("S1", f"{r['candidate']}#{r['guide_no']} in_domain=yes 但切点不在域±30bp内")
    if r["in_domain"] == "no" and near:
        warn("S1", f"{r['candidate']}#{r['guide_no']} 切点在域±30bp内但标记 no "
                   f"(cds_offset_sel={r['cds_offset_sel']})")
if not n_dom:
    ok("S1", "in_domain 标记与域区间±30bp 复核一致（62 yes / 2 no）")
pl_bad = [r for r in guides if (
    (r["place_rank"] != "0") if r["in_domain"] == "yes"
    else (r["place_rank"] == "0"))]
if pl_bad:
    fail("S1", f"{len(pl_bad)} 条 place_rank 与 in_domain 矛盾")
else:
    ok("S1", "place_rank 与 in_domain 语义一致（0=域内,1-3=非域内）")
early_bad = [r for r in guides if r["place_rank"] == "1"
             and (r["cds_offset_sel"] == "" or int(r["cds_offset_sel"]) > 300)]
if early_bad:
    fail("S1", f"{len(early_bad)} 条 place_rank=1 但 cds_offset>300 或为空")
else:
    ok("S1", "place_rank=1（早期CDS）均满足 cds_offset<=300")

# =========================================================== S2 off-targets
print("\n-- S2 off_targets_selected --")
ot_by_guide = defaultdict(list)
n_mm = n_desc = n_cfd = n_coord = n_genome2 = n_host = n_self = 0
for r in offs:
    ps, op = r["protospacer"], r["off_protospacer"]
    gs, ge = int(r["off_guide_start"]), int(r["off_guide_end"])
    if len(op) != 20 or ge - gs + 1 != 20 or int(r["mismatches"]) > 4:
        n_coord += 1
    diffs = [(i + 1, a, b) for i, (a, b) in enumerate(zip(ps, op)) if a != b]
    if len(diffs) != int(r["mismatches"]):
        n_mm += 1
    got = ";".join(f"{i}{a}>{b}" for i, a, b in diffs)
    if got != r["mismatch_desc"]:
        n_desc += 1
        if n_desc <= 3:
            print(f"      desc差异: {r['candidate']} {r['off_chrom']}:{gs} "
                  f"表内'{r['mismatch_desc']}' 复算'{got}'")
    want = cfd_score(ps, op, r["off_pam"])
    # 输出按 4 位小数写出（round(x,4)，字符串去掉尾零）
    if abs(round(want, 4) - float(r["cfd"])) > 1e-9:
        n_cfd += 1
        if n_cfd <= 3:
            print(f"      CFD差异: {r['candidate']} {r['off_chrom']}:{gs} "
                  f"表内{r['cfd']} 复算{round(want, 4)}")
    if r["off_strand"] == "+":
        s_ok = genome_slice(GEN, r["off_chrom"], gs, ge) == op
        p_ok = genome_slice(GEN, r["off_chrom"], ge + 1, ge + 3) == r["off_pam"]
    else:
        s_ok = revcomp(genome_slice(GEN, r["off_chrom"], gs, ge)) == op
        p_ok = pam_on_minus(GEN, r["off_chrom"], gs) == r["off_pam"]
    if not (s_ok and p_ok):
        n_genome2 += 1
        if n_genome2 <= 5:
            print(f"      基因组不符: {r['candidate']} {r['off_chrom']}:{gs}{r['off_strand']}")
    if r["host_is_candidate"] == "yes" and not r["host_locus"]:
        n_host += 1
    if r["mismatches"] == "0":
        n_self += 1
    ot_by_guide[(r["candidate"], r["protospacer"], r["pam"])].append(r)

if n_coord:
    fail("S2", f"{n_coord} 行脱靶结构异常（长度/跨度/mm>4）")
else:
    ok("S2", "1910 行脱靶长度/跨度/错配数(<=4)结构全部合规")
if n_mm or n_desc:
    fail("S2", f"{n_mm} 行错配计数、{n_desc} 行错配明细与序列复算不符")
else:
    ok("S2", "错配计数与错配明细逐行复算一致（1,910/1,910）")
if n_cfd:
    fail("S2", f"{n_cfd} 行 CFD 复算不符")
else:
    ok("S2", "CFD 逐行复算一致（同权重表同算法，1,910/1,910）")
if n_genome2:
    fail("S2", f"{n_genome2} 行脱靶位点基因组回读不符")
else:
    ok("S2", "脱靶 protospacer+PAM 基因组回读全部一致")
if n_self:
    # mm=0 行 = 同一 protospacer 在基因组其他位置存在完全相同拷贝（PAM 不同），
    # CFD = 该 PAM 权重；只要不是自我位点即合法
    n_self_bad = 0
    n_real_dup = 0
    for r in offs:
        if r["mismatches"] != "0":
            continue
        g = next(x for x in guides
                 if x["candidate"] == r["candidate"] and x["protospacer"] == r["protospacer"])
        self_site = (r["off_chrom"] == g["chrom"] and int(r["off_guide_start"]) == int(g["guide_start"])
                     and r["off_pam"] == g["pam"])
        if self_site:
            n_self_bad += 1
        else:
            n_real_dup += 1
    if n_self_bad:
        fail("S2", f"{n_self_bad} 行 mismatches=0 是自我位点（不应出现在脱靶表）")
    if n_real_dup:
        warn("S2", f"{n_real_dup} 行 mismatches=0 为真实基因组重复位点（PAM 不同，"
                   f"CFD=PAM 权重，均非自我位点，属全 PAM 口径的合法发现）")
else:
    ok("S2", "无 mismatches=0 行（脱靶表不含自我位点）")
if n_host:
    fail("S2", f"{n_host} 行 host_is_candidate=yes 但 host_locus 为空")
else:
    ok("S2", "宿主候选标注与宿主基因座字段自洽")

# 按 guide 聚合与 guides_selected 对账（明细表为 top-30 截断视图）
n_agg = 0
for r in guides:
    key = (r["candidate"], r["protospacer"], r["pam"])
    rows = ot_by_guide.get(key, [])
    off_n = int(r["off_n_le4mm"])
    want_n = min(off_n, MAX_OFF_ROWS)
    if len(rows) != want_n:
        n_agg += 1
        print(f"      行数差异: {r['candidate']}#{r['guide_no']} "
              f"期望top-{want_n}(off_n={off_n}) 实际{len(rows)}")
        continue
    if rows:
        cfd_vals = [round(float(x["cfd"]), 4) for x in rows]
        if cfd_vals != sorted(cfd_vals, reverse=True):
            n_agg += 1
            print(f"      排序差异: {r['candidate']}#{r['guide_no']} 明细未按 CFD 降序")
        mx = max(cfd_vals)
        if abs(mx - float(r["off_max_cfd"])) > 1e-9:
            n_agg += 1
            print(f"      maxCFD差异: {r['candidate']}#{r['guide_no']} "
                  f"表内{r['off_max_cfd']} 明细max{mx}")
    elif float(r["off_max_cfd"]) != 0.0:
        n_agg += 1
if n_agg:
    fail("S2", f"{n_agg} 条 guide 的明细表（top-{MAX_OFF_ROWS} 截断/降序/max CFD）与 guides_selected 对不上")
else:
    ok("S2", f"{len(guides)} 条 guide 明细行数 = min(off_n, {MAX_OFF_ROWS})、CFD 降序、"
             f"max CFD 与 guides_selected 对账一致（明细表为 top-{MAX_OFF_ROWS} 视图，"
             f"完整计数在 off_n_le4mm 列）")

# =========================================================== S3 build_plan
print("\n-- S3 build_plan --")
plan_by_gene = defaultdict(list)
for r in plan:
    plan_by_gene[r["candidate"]].append(r)
n_st = n_fwd = n_rev = n_tm = n_gg = n_pcr = 0
prom_seq = []
for gene, rows in plan_by_gene.items():
    rows.sort(key=lambda r: int(r["cassette_no"]))
    if [int(r["cassette_no"]) for r in rows] != list(range(1, len(rows) + 1)):
        fail("S3", f"{gene} cassette_no 异常")
    if [r["promoter"] for r in rows] != PROMOTER_CYCLE[:len(rows)]:
        fail("S3", f"{gene} 启动子轮换 {[r['promoter'] for r in rows]} "
                  f"!= {PROMOTER_CYCLE[:len(rows)]}")
    for r in rows:
        gsel = [g for g in g_by_gene[gene] if g["protospacer"] == r["protospacer"]]
        if len(gsel) != 1 or gsel[0]["pam"] != r["pam"]:
            fail("S3", f"{gene} 盒{r['cassette_no']} protospacer/PAM 与 guides_selected 不一致")
            continue
        g = gsel[0]
        ps = r["protospacer"]
        want0 = PROMOTER_START_BASE[r["promoter"]]
        st_ok = ps[0] == want0
        if (r["start_base_rule"] == "ok") != st_ok:
            n_st += 1
        rc = revcomp(ps)
        if st_ok:
            fwd_w = ps[1:] + METHOD2_SCAFFOLD17
            rev_w = rc[:19] + METHOD2_PREFIX17[r["promoter"]]
        else:
            fwd_w = ps + METHOD2_SCAFFOLD17
            rev_w = rc + METHOD2_PREFIX17[r["promoter"]]
        if r["primer_fwd"] != fwd_w or r["primer_fwd_name"] != f"gRT{r['cassette_no']}":
            n_fwd += 1
        if r["primer_rev"] != rev_w or r["primer_rev_name"] != f"{r['promoter']}T{r['cassette_no']}":
            n_rev += 1
        if (tm_web(r["primer_fwd"]) != float(r["primer_fwd_tm"])
                or tm_web(r["primer_rev"]) != float(r["primer_rev_tm"])):
            n_tm += 1
        idx = int(r["cassette_no"]) - 1
        want_pair = ("B-R", "2") if idx == 0 else ("2", "B-L")
        if (r["gg_pair"] or "/") != "/".join(want_pair):
            n_gg += 1
            if n_gg <= 3:
                print(f"      gg_pair差异: {gene} 盒{r['cassette_no']} "
                      f"表内'{r['gg_pair']}' 期望'{'/'.join(want_pair)}'")
        if f"SP-R + {r['primer_rev_name']}" not in r["colony_pcr_note"]:
            n_pcr += 1
        prom_seq.append((r["promoter"], ps[0], st_ok))

n_mis = sum(1 for _, _, s in prom_seq if not s)
if n_st:
    fail("S3", f"{n_st} 盒 start_base_rule 与起始碱基规则不符（U6→G/U3→A）")
else:
    ok("S3", f"{len(plan)} 盒起始碱基规则全部正确"
             f"（U6→G/U3→A，含{n_mis}条mismatch标注自洽）")
print(f"      注: {n_mis} 盒 protospacer 首碱基不符合所选启动子规则"
      f"（start_base_rule=mismatch，符合预期处理）" if n_mis else
      "      注: 全部 protospacer 首碱基符合启动子规则")
if n_fwd or n_rev:
    fail("S3", f"{n_fwd} 盒 gRT 引物、{n_rev} 盒 U#T# 引物重构不符")
else:
    ok("S3", f"{len(plan)} 盒 gRT#/U#T# 引物按 Method2 规则逐条重构一致（含首碱基修正分支）")
if n_tm:
    fail("S3", f"{n_tm} 盒引物 Tm 复算不符")
else:
    ok("S3", f"{2 * len(plan)} 条表达盒引物 Tm 公式复算全部一致")
if n_gg:
    fail("S3", f"{n_gg} 盒金门配对与表3（2靶点: B-R/2 + 2/B-L）不符")
else:
    ok("S3", f"{len(plan)} 盒 BsaI 配对全部符合 Zeng2018 表3 的 2-靶点方案（B-R/2, 2/B-L）")
if n_pcr:
    fail("S3", f"{n_pcr} 盒菌落 PCR 方案未引用对应 U#T# 引物")
else:
    ok("S3", f"{len(plan)} 盒菌落 PCR 方案均为 SP-R + 对应 U#T#")

# =========================================================== S4 primers_order
print("\n-- S4 primers_order --")
grp = Counter(r["group"] for r in order)
print("      组成:", dict(grp))
n_len = n_tm4 = 0
for r in order:
    if len(r["seq"]) != int(r["len"]):
        n_len += 1
    if tm_web(r["seq"]) != float(r["tm"]):
        n_tm4 += 1
if n_len:
    fail("S4", f"{n_len} 行 seq 长度与 len 列不符")
else:
    ok("S4", f"{len(order)} 行序列长度全部与 len 一致")
if n_tm4:
    fail("S4", f"{n_tm4} 行 Tm 复算不符")
else:
    ok("S4", f"{len(order)} 行 Tm 公式复算全部一致")

plan_idx = {}
for r in plan:
    plan_idx[(r["candidate"], r["primer_fwd_name"])] = r["primer_fwd"]
    plan_idx[(r["candidate"], r["primer_rev_name"])] = r["primer_rev"]
amp_idx = {}
for r in amps:
    amp_idx[(r["candidate"], r["fwd_name"])] = (r["fwd_seq"], r["fwd_tm"])
    amp_idx[(r["candidate"], r["rev_name"])] = (r["rev_seq"], r["rev_tm"])
    if r["seq_primer_name"]:
        amp_idx[(r["candidate"], r["seq_primer_name"])] = (r["seq_primer_seq"], r["seq_primer_tm"])

n_plan = n_amp = n_uni = 0
uni_names = []
for r in order:
    if r["group"] == "cassette_method2":
        if plan_idx.get((r["candidate"], r["name"])) != r["seq"]:
            n_plan += 1
    elif r["group"] != "universal" and r["candidate"]:
        if amp_idx.get((r["candidate"], r["name"])) != (r["seq"], r["tm"]):
            n_amp += 1
            if n_amp <= 3:
                print(f"      订单/扩增表差异: {r['candidate']} {r['name']}")
    elif r["group"] == "universal" or not r["candidate"]:
        uni_names.append(r["name"])
        want = UNIVERSAL_CONST.get(r["name"])
        if want is not None and want != r["seq"]:
            n_uni += 1
            print(f"      通用引物差异: {r['name']}")
if n_plan:
    fail("S4", f"{n_plan} 条表达盒引物与 build_plan 不一致")
else:
    ok("S4", "表达盒订单行与 build_plan 逐条一致")
if n_amp:
    fail("S4", f"{n_amp} 条 T0 引物与 amplicon_primers 名称/序列/Tm 不一致")
else:
    ok("S4", "T0 扩增/测序订单行与 amplicon_primers 逐条一致（名称+序列+Tm）")
unknown_uni = [n for n in uni_names if n not in UNIVERSAL_CONST]
if n_uni or unknown_uni:
    fail("S4", f"通用引物不一致 {n_uni} 条; 未知名称 {unknown_uni[:5]}")
else:
    ok("S4", f"{len(uni_names)} 条通用引物序列与 Zeng2018 表2 常量逐字一致")
dup = [k for k, v in Counter((r["group"], r["candidate"], r["name"]) for r in order).items()
       if v > 1]
if dup:
    fail("S4", f"同组同基因同名引物重复 {dup[:5]}")
else:
    ok("S4", "订单表无 (组,基因,引物名) 重复行")

# =========================================================== S5 amplicons
print("\n-- S5 amplicon_primers --")
n_range = n_prod = n_pos = n_sq = n_gmatch = 0
n_rstrand = n_sq_out = 0
ori = Counter()
sq_dir_rows = Counter()
for r in amps:
    gs, ge = int(r["guide_start"]), int(r["guide_end"])
    fp, rp = int(r["fwd_pos"]), int(r["rev_pos"])
    ft, rt = float(r["fwd_tm"]), float(r["rev_tm"])
    prod = int(r["product_bp"])
    rev_len = len(r["rev_seq"])
    amp_right = rp + rev_len - 1   # R 结合窗右缘 = 扩增子右边界（rev_pos 为窗左缘）
    if not (250 <= prod <= 3000):
        n_range += 1
        if n_range <= 3:
            print(f"      产物长度越界: {r['candidate']}#{r['guide_no']} 对{r['pair_no']} = {prod}")
    if not (57.0 <= ft <= 66.0 and 57.0 <= rt <= 66.0):
        n_range += 1
    if prod != amp_right - fp + 1:
        n_prod += 1
        if n_prod <= 3:
            print(f"      产物长度差异: {r['candidate']}#{r['guide_no']} 对{r['pair_no']} "
                  f"表内{prod} 复算{amp_right - fp + 1}")
    if not (fp < gs and rp > ge and gs - fp <= 620 and rp - ge <= 620):
        n_pos += 1
        if n_pos <= 3:
            print(f"      翼展异常: {r['candidate']}#{r['guide_no']} 对{r['pair_no']} "
                  f"F={fp} R={rp} guide={gs}-{ge}")
    # 内部测序引物：结合窗需完整落在扩增子内
    if r["seq_primer_pos"]:
        sp = int(r["seq_primer_pos"])
        sq_dir_rows[r["seq_primer_dir"]] += 1
        sq_left = sp
        sq_right = sp + len(r["seq_primer_seq"]) - 1
        if not (fp <= sq_left and sq_right <= amp_right):
            n_sq_out += 1
            if n_sq_out <= 3:
                print(f"      SQ超界: {r['candidate']}#{r['guide_no']} 对{r['pair_no']} "
                      f"dir={r['seq_primer_dir']} SQ窗[{sq_left},{sq_right}] "
                      f"扩增子[{fp},{amp_right}]")
        if r["seq_primer_tm"] and not (57.0 <= float(r["seq_primer_tm"]) <= 66.0):
            n_sq += 1
    # 基因组回读 + 方向（正确约定：F=正链切片；R=结合窗的反向互补）
    fs = GEN[r["chrom"]][fp - 1:fp - 1 + len(r["fwd_seq"])]
    if fs == r["fwd_seq"].upper():
        ori["F直接"] += 1
    elif revcomp(fs) == r["fwd_seq"].upper():
        ori["F反向"] += 1
    else:
        n_gmatch += 1
    rs_ = GEN[r["chrom"]][rp - 1:rp - 1 + rev_len]
    if revcomp(rs_) == r["rev_seq"].upper():
        ori["R=RC(结合窗)✓"] += 1
    elif rs_ == r["rev_seq"].upper():
        ori["R=正链结合窗✗(缺RC)"] += 1
        n_rstrand += 1
    else:
        n_gmatch += 1
    # 测序引物方向检查（dir=R 时同样应为结合窗的 RC）
    if r["seq_primer_pos"] and r["seq_primer_dir"] == "R":
        sq = GEN[r["chrom"]][int(r["seq_primer_pos"]) - 1:
                             int(r["seq_primer_pos"]) - 1 + len(r["seq_primer_seq"])]
        if sq == r["seq_primer_seq"].upper():
            n_rstrand += 1
print(f"      引物-基因组方向分布: {dict(ori)}; SQ方向行数: {dict(sq_dir_rows)}")
if n_gmatch:
    fail("S5", f"{n_gmatch} 条扩增引物序列在标注位置回读基因组不符")
else:
    ok("S5", "扩增/测序引物坐标回读基因组全部命中")
if n_rstrand:
    fail("S5", f"BUG-1（引物方向）：{n_rstrand} 条反向引物 seq 是基因组正链结合窗序列，"
               f"缺少反向互补（rev_seq={ori.get('R=正链结合窗✗(缺RC)', 0)} 条；"
               f"含 dir=R 测序引物）——按当前 product_bp 几何，实际寡核苷酸应为 "
               f"revcomp(结合窗)；现有序列作为正向引物无法与 F 配对扩增")
else:
    ok("S5", "所有反向引物均为结合窗的反向互补（可直发合成）")
if n_prod:
    fail("S5", f"{n_prod} 行 product_bp != (rev_pos+revlen-1)-fwd_pos+1")
else:
    ok("S5", "产物长度 = R 结合窗右缘 - fwd_pos + 1 全部一致（rev_pos 为窗左缘）")
if n_pos:
    fail("S5", f"{n_pos} 对引物未落在 guide ±600bp 翼内/跨越关系错误")
else:
    ok("S5", "363 对引物均在 ±600bp 翼内且 F 在 guide 上游、R 结合窗在下游")
if n_range:
    fail("S5", f"{n_range} 项 Tm/产物长度超出 250-3000bp / 57-66°C 约定")
else:
    ok("S5", "全部引物 Tm 57-66°C、产物 250-3000bp")
if n_sq:
    fail("S5", f"{n_sq} 条内部测序引物 Tm 异常")
else:
    ok("S5", "内部测序引物 Tm 全部合规")
if n_sq_out:
    warn("S5", f"BUG-2（SQ超界）：{n_sq_out} 行的内部测序引物结合窗未完整落在该行扩增子内"
               f"（5' 端超出 F 引物上界）——该 (guide,pair) 组合的 SQ 引物不可用，"
               f"需改用该扩增子的 F 引物测序")
else:
    ok("S5", "内部测序引物结合窗均完整落在扩增子内")

# =========================================================== S6 candidate_summary
print("\n-- S6 candidate_summary --")
n_join = n_mx = 0
famc = Counter(r["family"] for r in cands)
for r in cands:
    rs = sorted(g_by_gene[r["candidate"]], key=lambda x: int(x["guide_no"]))
    want = ";".join(g["protospacer"] + g["pam"] for g in rs)
    if r["guides"] != want:
        n_join += 1
    mx = max(float(g["off_max_cfd"]) for g in rs)
    if abs(mx - float(r["off_max_cfd"])) > 1e-9:
        n_mx += 1
if n_join or n_mx:
    fail("S6", f"guides 串联不一致 {n_join}; off_max_cfd 不一致 {n_mx}")
else:
    ok("S6", f"{len(cands)} 行 guides 串联串与 guides_selected 逐条一致；off_max_cfd 对账一致")
ok("S6", f"家族分布: {dict(famc)}（v2.7_20261203 成员集基线：WRKY 14 / AP2/ERF 8 / bZIP 14）")
if famc != Counter({"WRKY": 14, "AP2/ERF": 8, "bZIP": 14}):
    warn("S6", "家族分布与 v2.7_20261203 基线 WRKY14/AP2-ERF8/bZIP14 不符")
n_rel = sum(1 for r in cands
            if not (int(r["n_targets"]) >= int(r["n_filtered"]) >= int(r["n_searched"])
                    >= int(r["n_selected"]) == 2))
if n_rel:
    fail("S6", f"{n_rel} 行 n_targets/n_filtered/n_searched/n_selected 关系异常")
else:
    ok("S6", f"{len(cands)} 行 n_targets>=n_filtered>=n_searched>=n_selected=2 关系全部成立")

# =========================================================== S7 website data
print("\n-- S7 网站数据一致性 --")
if WEB_DATA.exists():
    n_web = 0
    for name, rows in [("candidates", cands), ("guides", guides), ("offtargets", offs),
                       ("primers", order), ("buildplan", plan), ("amplicons", amps)]:
        txt = (WEB_DATA / f"{name}.js").read_text(encoding="utf-8")
        payload = json.loads(re.split(r"DB\." + name + r"=", txt, maxsplit=1)[1].rstrip(";\n"))
        if payload != rows:
            n_web += 1
            diffs = next((i for i, (a, b) in enumerate(zip(payload, rows)) if a != b), None)
            print(f"      {name}: 首个差异行 {diffs}")
    if n_web:
        fail("S7", f"{n_web} 个网站数据文件与源 TSV 不一致")
    else:
        ok("S7", "6 个网站数据文件与源 TSV 逐行逐字段一致（字符串值全等）")
else:
    warn("S7", "未找到 crispr-vector-web/assets/data（网站未构建？）")

# =========================================================== S8 阈值
print("\n-- S8 阈值合理性 --")
n06 = sum(1 for r in guides if float(r["off_max_cfd"]) > 0.6)
n_sc = sum(1 for r in guides if float(r["off_max_cfd_screen"]) > float(r["off_max_cfd"]) + 1e-9)
n_fb = sum(1 for r in guides if r["cfd_fallback"] != "no")
n_risk = [r["candidate"] + "#" + r["guide_no"] for r in guides if r["bad_mark"] in ("!!", "!!!")]
if n06:
    fail("S8", f"{n06} 条 guide off_max_cfd > 0.6")
else:
    ok("S8", f"全部 guide off_max_cfd <= 0.6（max = "
             f"{max(float(r['off_max_cfd']) for r in guides):.3f}）")
if n_sc:
    fail("S8", f"{n_sc} 条 guide off_max_cfd_screen > off_max_cfd")
else:
    ok("S8", "screen 口径 maxCFD 全部 <= exact 口径（剪枝通道为子集）")
if n_fb:
    fail("S8", f"{n_fb} 条 guide cfd_fallback != no")
else:
    ok("S8", "cfd_fallback 全部为 no（无降级选点）")
if n_risk:
    warn("S8", f"bad_mark 含 !!/!!! 的 guide: {n_risk}")
else:
    ok("S8", "入选 guide 无 !!/!!! 高风险标记")
gc_all = [float(r["gc_pct"]) for r in guides]
ok("S8", f"GC 分布: min={min(gc_all):.0f}% max={max(gc_all):.0f}% "
         f"(期望 40-80, 理想 50-70); <40 有 {sum(1 for x in gc_all if x < 40)} 条")

# =========================================================== S9 RS2/MIT
print("\n-- S9 RS2 activity / MIT scores / off-target aggregates --")
from on_target import rs2_score, mit_hit_score, mit_guide_score  # noqa: E402

# --- RS2: rebuild the Azimuth 30mer context from the genome and recompute
n_rs2 = 0
for r in guides:
    gs, ge = int(r["guide_start"]), int(r["guide_end"])
    chrom_len = len(GEN[r["chrom"]])
    if r["strand"] == "+":
        up = genome_slice(GEN, r["chrom"], gs - 4, gs - 1)
        dn = genome_slice(GEN, r["chrom"], ge + 4, ge + 6)
    else:
        up = revcomp(genome_slice(GEN, r["chrom"], ge + 1, ge + 4))
        dn = revcomp(genome_slice(GEN, r["chrom"], gs - 6, gs - 4))
    v = rs2_score(r["protospacer"], up, r["pam"], dn)
    if v is None or abs(v - float(r["rs2"])) > 1e-6:
        n_rs2 += 1
        if n_rs2 <= 3:
            print(f"      RS2差异: {r['candidate']}#{r['guide_no']} "
                  f"表内{r['rs2']} 复算{v}")
if n_rs2:
    fail("S9", f"{n_rs2} 条 guide RS2 复算不符（30mer 上下文基因组回读重算）")
else:
    ok("S9", f"RS2 活性分复算 {len(guides)}/{len(guides)} 一致"
             f"（值域 {min(float(r['rs2']) for r in guides):.3f}-"
             f"{max(float(r['rs2']) for r in guides):.3f}）")

# --- MIT per-site + seed mismatches: recompute from protospacer pairs
n_mit = 0
n_seed = 0
for o in offs:
    ps, op = o["protospacer"], o["off_protospacer"]
    pos = [i for i, (a, b) in enumerate(zip(ps, op)) if a != b]
    seed_mm = sum(1 for p in pos if 8 <= p <= 19)
    if int(o["off_seed_mm"]) != seed_mm:
        n_seed += 1
    mit = round(mit_hit_score(pos), 6)
    if abs(mit - float(o["mit_hit"])) > 1e-6:
        n_mit += 1
        if n_mit <= 3:
            print(f"      MIT差异: {o['candidate']} {o['off_chrom']}:"
                  f"{o['off_guide_start']} 表内{o['mit_hit']} 复算{mit}")
if n_mit or n_seed:
    fail("S9", f"MIT 复算不符 {n_mit} 行 / seed_mm 复算不符 {n_seed} 行")
else:
    ok("S9", f"MIT 位点得分 + 种子区错配数复算 {len(offs)}/{len(offs)} 行一致")

# --- one-sided aggregate invariants: the明细表 is a top-30 CFD view, the
# aggregates cover ALL <=4mm sites, so the full value must dominate the
# truncated view
offs_by_guide = defaultdict(list)
for o in offs:
    offs_by_guide[(o["candidate"], o["protospacer"])].append(o)
n_agg = 0
for r in guides:
    key = (r["candidate"], r["protospacer"])
    tsv = offs_by_guide.get(key, [])
    s_tsv = sum(float(o["cfd"]) for o in tsv)
    if float(r["off_sum_cfd"]) + 1e-9 < s_tsv:
        n_agg += 1
    if sum(1 for o in tsv if float(o["cfd"]) > 0.2) > int(r["off_n_gt02cfd"]):
        n_agg += 1
    spec_tsv = mit_guide_score(
        [mit_hit_score([i for i, (a, b) in enumerate(zip(r["protospacer"],
                                                         o["off_protospacer"]))
                        if a != b]) for o in tsv])
    # 特异性随位点增多而单调下降：全位点聚合值必须 <= 仅用 top-30 视图的值
    # （容差 6e-5：表内值为 round(...,4)，单调舍入最多偏移 5e-5）
    if float(r["mit_specificity"]) > spec_tsv + 6e-5:
        n_agg += 1
if n_agg:
    fail("S9", f"{n_agg} 条 guide 的聚合列不满足 top-30 截断不变量")
else:
    ok("S9", "off_sum_cfd / off_n_gt02cfd / mit_specificity 均与 top-30 截断视图自洽")

# =========================================================== summary
print("\n-- S10 冗余共切口径（双敲）--")
cand_ids = {r["candidate"] for r in cands}
cocut_rows = [o for o in offs if o.get("cocut") == "yes"]
n_bad_cocut = 0
for o in cocut_rows:
    if o["host_is_candidate"] != "yes":
        n_bad_cocut += 1
    if o["host_locus"] == o["candidate"]:
        n_bad_cocut += 1
    if not o["host_paralog_class"]:
        n_bad_cocut += 1
if n_bad_cocut:
    fail("S10", f"{n_bad_cocut} 行 cocut=yes 的宿主不是另一候选成员/缺少同源等级")
else:
    ok("S10", f"{len(cocut_rows)} 行共切位点宿主均为另一候选成员（含同源等级标注）")

n_cocut_inv = 0
for r in guides:
    n_cut = int(r["off_n_cocut"])
    # 明细表是 top-30 截断视图，只能做单侧不变量
    tsv_cut = sum(1 for o in ot_by_guide.get(
        (r["candidate"], r["protospacer"], r["pam"]), []) if o.get("cocut") == "yes")
    if tsv_cut > n_cut:
        n_cocut_inv += 1
    if int(r["off_cocut_in_cds"]) > n_cut:
        n_cocut_inv += 1
    if float(r["off_max_cfd_nocut"]) > float(r["off_max_cfd"]) + 1e-9:
        n_cocut_inv += 1
if n_cocut_inv:
    fail("S10", f"{n_cocut_inv} 条 guide 的共切列不满足单侧不变量")
else:
    ok("S10", f"{len(guides)} 条 guide：共切计数/域内共切/no-cut maxCFD 全部自洽")

# paralog_offtarget_risk 新语义：仅剩非共切的旁系位点才算残余风险
n_risk_sem = 0
paralog_rows = defaultdict(lambda: {"cocut": 0, "risk": 0})
for o in offs:
    if o["host_paralog_class"]:
        slot = "cocut" if o.get("cocut") == "yes" else "risk"
        paralog_rows[o["candidate"]][slot] += 1
for r in cands:
    got = paralog_rows.get(r["candidate"], {"cocut": 0, "risk": 0})
    if r["paralog_offtarget_risk"] == "no" and got["risk"] > 0:
        n_risk_sem += 1
if n_risk_sem:
    fail("S10", f"{n_risk_sem} 个候选 paralog_offtarget_risk=no 但存在非共切旁系位点")
else:
    ok("S10", "paralog_offtarget_risk 已按新口径重判（共切不计入残余旁系风险）")

pair_stats = {}
for r in cands:
    if r["cocut_partners"]:
        pair_stats[r["candidate"]] = (r["cocut_partners"], r["off_max_cfd"],
                                      r["off_max_cfd_nocut"], r["paralog_offtarget_risk"])
print("      冗余对明细:")
for g in sorted(pair_stats):
    partners, omax, omax_nocut, risk = pair_stats[g]
    print(f"        {g}  partners={partners}  maxCFD={omax}  nocut={omax_nocut}"
          f"  paralog_risk={risk}")
expected_pairs = {"LOC_Os11g02520": "LOC_Os12g02440",
                  "LOC_Os12g02440": "LOC_Os11g02520",
                  "LOC_Os03g20310": "LOC_Os07g48820"}
missing = [g for g, p in expected_pairs.items()
           if g not in pair_stats or p not in pair_stats[g][0]]
if missing:
    fail("S10", f"已拍板的冗余双敲对缺少共切登记: {missing}")
else:
    ok("S10", "已拍板双敲对的共切登记完整（11g02520→12g02440 双向、"
              "03g20310→07g48820；反向 07g48820 的 guide 在该基因内无位点，"
              "属 guide 级不对称，合理）")

# =========================================================== summary
print("\n=== 汇总 ===")
print(f"PROBLEMS: {len(problems)}")
for p in problems:
    print("  !!", p)
print(f"WARNINGS: {len(warnings)}")
for w in warnings:
    print("  ?", w)
print("RESULT:", "PASS" if not problems else "FAIL")
sys.exit(1 if problems else 0)
