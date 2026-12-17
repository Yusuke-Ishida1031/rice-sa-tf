# -*- coding: utf-8 -*-
"""双基因共敲 guide 联合优化（第 1 轮：残余脱靶 + 组合活性）。

基线 design_targets.py 面向单基因敲除，总 CFD 包含高同源伙伴的预期共切，
可能误排适合双敲的高效 guide。本流程在不放宽非共敲风险的前提下：

1. 每基因保留活性/低风险候选及基线 guide，最终候选全部 full-PAM exact-scan；
2. 宿主为共敲伙伴且全长蛋白一致性 >=0.90 的位点单列为 cocut，其他位点
   才计入残余 off_max_cfd_nocut / off_sum_cfd_nocut；残余 max CFD 必须 <=0.6；
3. 每基因枚举切点间距 >=50 bp 的双 guide 组合，再联合选择四盒组合：
   先减少非结构域靶点，再最大化最差 guide 的 RS2，随后最小化残余 max/ΣCFD，
   最后最大化平均 RS2。四条 protospacer 必须不同，避免重复表达盒；
4. 新选 guide 的 T0 引物全部由 design_primers.build_amplicon_rows 重建。

输出到 results/09_crispr/coknock_4cassette/optimization/，随后运行
python modules/crispr/design_coknock.py 生成最终载体与订单表。
"""
import csv
import itertools
import sys
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "modules" / "crispr"))

from design_coknock import OUT_SUBDIR, PAIRS  # noqa: E402
from design_primers import AMP_COLS, build_amplicon_rows  # noqa: E402
from design_targets import (  # noqa: E402
    COCUT_MIN_IDENTITY, MIN_CUT_SPACING, OFF_COLS, SEL_COLS,
    GeneIndex, _mm_positions, _open_gz, annotate_off_rows, host_cds_count,
    host_region,
)
from off_target import OffTargetIndex  # noqa: E402
from on_target import mit_guide_score, mit_hit_score  # noqa: E402
from reference import (  # noqa: E402
    OUT_DIR, load_genome, load_locus_transcripts, load_paralog_map,
    load_transcripts,
)

ACTIVITY_POOL = 10
RISK_POOL = 4
RESIDUAL_CFD_CAP = 0.6
ALGORITHM = "r1_pair_residual_cfd"
OPT_DIR = OUT_DIR / OUT_SUBDIR / "optimization"

SUMMARY_COLS = [
    "vector_id", "design", "algorithm", "genes", "selected_guides",
    "n_guides", "n_domain_guides", "min_isoform_coverage", "min_rs2",
    "mean_rs2", "max_off_cfd", "max_residual_cfd", "sum_residual_cfd",
    "n_cocut_sites", "candidate_pool", "selection_rule",
]
METRIC_COLS = [
    "vector_id", "candidate", "protospacer", "pam", "chrom", "guide_start",
    "guide_end", "strand", "cut_site", "rs2", "gc_pct", "place_rank",
    "coverage", "off_max_cfd_screen", "off_max_cfd", "off_max_cfd_nocut",
    "off_sum_cfd_nocut", "off_n_cocut", "residual_cap_pass", "selected",
]


def log(msg):
    print(f"[optimize_coknock] {msg}", flush=True)


def _float(row, key, default=0.0):
    value = row.get(key, "")
    return float(value) if value not in ("", None) else default


def shortlist(rows, baseline, gene):
    """确定性双视角候选池；精确扫描只用于入围候选，不用 screen 代替终审。"""
    candidates = [dict(r) for r in rows
                  if r["locus"] == gene and r.get("rs2") not in ("", None)
                  and _float(r, "coverage", 1.0) == 1.0]
    activity = sorted(candidates, key=lambda r: (
        int(r["place_rank"]), -_float(r, "rs2"),
        _float(r, "off_max_cfd_screen"), abs(_float(r, "gc_pct") - 60.0),
        int(r["cut_site"]), r["protospacer"]))
    risk = sorted(candidates, key=lambda r: (
        int(r["place_rank"]), _float(r, "off_max_cfd_screen"),
        _float(r, "off_sum_cfd_screen"), -_float(r, "rs2"),
        int(r["cut_site"]), r["protospacer"]))
    picked = {}
    for r in activity[:ACTIVITY_POOL] + risk[:RISK_POOL]:
        picked[(r["chrom"], r["guide_start"], r["protospacer"])] = r
    by_key = {(r["chrom"], r["guide_start"], r["protospacer"]): r
              for r in candidates}
    for r in baseline:
        if r["candidate"] != gene:
            continue
        key = (r["chrom"], r["guide_start"], r["protospacer"])
        if key not in by_key:
            raise ValueError(f"baseline guide absent from scored table: {gene} {key}")
        picked[key] = by_key[key]
    out = list(picked.values())
    out.sort(key=lambda r: (int(r["place_rank"]), -_float(r, "rs2"),
                            int(r["cut_site"]), r["protospacer"]))
    return out


def evaluate_exact(target, raw_hits, partners, gene_ix, by_locus):
    """将 exact-scan 位点拆成预期共切和残余风险，并补齐 SEL_COLS 指标。"""
    t = dict(target)
    t["candidate"] = t["locus"]
    gs, ge = int(t["guide_start"]), int(t["guide_end"])
    hits = [h for h in raw_hits
            if not (h["mismatches"] == 0 and h["chrom"] == t["chrom"]
                    and h["guide_start"] == gs and h["guide_end"] == ge
                    and h["strand"] == t["strand"])]
    host_pairs = [(h, gene_ix.host(h["chrom"], h["guide_start"])) for h in hits]
    cocut = [(h, host) for h, host in host_pairs if host in partners]
    risk = [(h, host) for h, host in host_pairs if host not in partners]
    risk_hits = [h for h, _host in risk]
    t.update({
        "rs2": _float(t, "rs2"),
        "gc_pct": _float(t, "gc_pct"),
        "off_max_cfd": hits[0]["cfd"] if hits else 0.0,
        "off_n_le4mm": len(hits),
        "off_sum_cfd": round(sum(h["cfd"] for h in hits), 4),
        "off_n_gt02cfd": sum(h["cfd"] > 0.2 for h in hits),
        "off_n_seed0": sum(
            all(a == b for a, b in zip(t["protospacer"][8:], h["off_protospacer"][8:]))
            for h in hits),
        "mit_specificity": round(mit_guide_score([
            mit_hit_score(_mm_positions(t["protospacer"], h["off_protospacer"]))
            for h in hits]), 4),
        "off_host_cds": host_cds_count(hits, gene_ix, by_locus),
        "off_max_cfd_screen": _float(t, "off_max_cfd_screen"),
        "cfd_fallback": "no",
        "off_max_cfd_nocut": max((h["cfd"] for h in risk_hits), default=0.0),
        "off_sum_cfd_nocut": round(sum(h["cfd"] for h in risk_hits), 4),
        "off_n_cocut": len(cocut),
        "off_cocut_in_cds": sum(
            host_region(by_locus, host, h["guide_start"]) == "CDS"
            for h, host in cocut),
        "exact_hits": hits,
    })
    return t


def co_cut_partners(genes, paralogs):
    """构建双向一致的高同源共敲伙伴映射，容忍同源表只记录单方向。"""
    partners = {}
    for gene in genes:
        partners[gene] = {h for h, _cls, identity in paralogs.get(gene, [])
                          if h in genes and h != gene and identity >= COCUT_MIN_IDENTITY}
    for gene in genes:
        for partner in list(partners[gene]):
            partners[partner].add(gene)
    return partners


def vector_sort_key(group):
    """四盒联合目标；所有数值越小越优先，末项保证结果可复现。"""
    rs2 = [_float(r, "rs2") for r in group]
    return (
        max(int(r["place_rank"]) for r in group),
        -min(rs2),
        max(_float(r, "off_max_cfd_nocut") for r in group),
        round(sum(_float(r, "off_sum_cfd_nocut") for r in group), 4),
        -(sum(rs2) / len(rs2)),
        tuple(r["protospacer"] for r in group),
    )


def choose_vector_guides(by_gene, genes):
    """从每基因 exact 终审候选中选择一组四条不同的 protospacer。"""
    pair_options = []
    for gene in genes:
        valid = [r for r in by_gene[gene]
                 if _float(r, "off_max_cfd_nocut") <= RESIDUAL_CFD_CAP]
        pairs = []
        for a, b in itertools.combinations(valid, 2):
            if abs(int(a["cut_site"]) - int(b["cut_site"])) < MIN_CUT_SPACING:
                continue
            group = sorted((a, b), key=lambda r: (-_float(r, "rs2"),
                                                  int(r["cut_site"]),
                                                  r["protospacer"]))
            pairs.append(group)
        pair_options.append(sorted(pairs, key=vector_sort_key))
    best = None
    for left, right in itertools.product(*pair_options):
        group = left + right
        if len({r["protospacer"] for r in group}) != 4:
            continue
        key = vector_sort_key(group)
        if best is None or key < best[0]:
            best = (key, group)
    if best is None:
        raise ValueError(f"no valid four-guide combination for {'/'.join(genes)}")
    selected = []
    for i, row in enumerate(best[1]):
        r = dict(row)
        r["guide_no"] = i % 2 + 1
        selected.append(r)
    return selected


def metrics(vector_id, design, genes, rows, pools=None):
    rs2 = [_float(r, "rs2") for r in rows]
    return {
        "vector_id": vector_id, "design": design,
        "algorithm": ALGORITHM if design == "optimized" else "single_gene_baseline",
        "genes": ";".join(genes),
        "selected_guides": ";".join(
            f"{r['candidate']}-g{r.get('guide_no', '?')}={r['protospacer']}{r['pam']}"
            for r in rows),
        "n_guides": len(rows),
        "n_domain_guides": sum(r["in_domain"] == "yes" for r in rows),
        "min_isoform_coverage": min(_float(r, "coverage", 1.0) for r in rows),
        "min_rs2": round(min(rs2), 6),
        "mean_rs2": round(sum(rs2) / len(rs2), 6),
        "max_off_cfd": max(_float(r, "off_max_cfd") for r in rows),
        "max_residual_cfd": max(_float(r, "off_max_cfd_nocut") for r in rows),
        "sum_residual_cfd": round(sum(_float(r, "off_sum_cfd_nocut") for r in rows), 4),
        "n_cocut_sites": sum(int(r["off_n_cocut"]) for r in rows),
        "candidate_pool": "" if pools is None else ";".join(
            f"{g}={len(pools[g])}" for g in genes),
        "selection_rule": ("domain>minRS2>residualMaxCFD>residualSumCFD>meanRS2"
                           if design == "optimized" else "independent single-gene selection"),
    }


def _write_tsv(path, cols, rows):
    with open(path, "w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, cols, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)
    log(f"{path.name}: {len(rows)} rows")


def main():
    OPT_DIR.mkdir(parents=True, exist_ok=True)
    wanted = {g for pair in PAIRS for g in pair["genes"]}
    import gzip
    with gzip.open(OUT_DIR / "guides_all_scored.tsv.gz", "rt", encoding="utf-8") as fh:
        all_rows = [r for r in csv.DictReader(fh, delimiter="\t") if r["locus"] in wanted]
    with open(OUT_DIR / "guides_selected.tsv", encoding="utf-8") as fh:
        baseline = [r for r in csv.DictReader(fh, delimiter="\t") if r["candidate"] in wanted]

    log("loading genome / transcripts / homology")
    tx_all = load_transcripts()
    by_locus = load_locus_transcripts(tx_all)
    gene_ix = GeneIndex(tx_all)
    paralogs = load_paralog_map()
    chroms = sorted({t.chrom for t in tx_all.values()})
    genome = load_genome(chroms)
    log("building genome-wide off-target index")
    index = OffTargetIndex(genome)
    raw_cache = {}

    def raw_hits(ps):
        if ps not in raw_cache:
            log(f"exact scan {len(raw_cache) + 1}: {ps}")
            raw_cache[ps] = index.scan_exact(ps, 4)
        return raw_cache[ps]

    all_selected, all_off_rows, summary_rows, metric_rows = [], [], [], []
    for pair in PAIRS:
        vid, genes = pair["vector_id"], pair["genes"]
        baseline_rows = []
        for gene in genes:
            rows = [r for r in baseline if r["candidate"] == gene]
            rows.sort(key=lambda r: int(r["guide_no"]))
            baseline_rows.extend(rows)
        summary_rows.append(metrics(vid, "baseline", genes, baseline_rows))

        partners = co_cut_partners(genes, paralogs)
        pools = {gene: shortlist(all_rows, baseline, gene) for gene in genes}
        evaluated = {}
        for gene in genes:
            evaluated[gene] = [evaluate_exact(r, raw_hits(r["protospacer"]),
                                              partners[gene], gene_ix, by_locus)
                               for r in pools[gene]]
            log(f"{vid} {gene}: {len(pools[gene])} exact-scored candidates")
        selected = choose_vector_guides(evaluated, genes)
        selected_keys = {(r["candidate"], r["protospacer"]) for r in selected}
        for gene in genes:
            fam_off = {h: cls for h, cls, _identity in paralogs.get(gene, [])}
            for r in evaluated[gene]:
                metric_rows.append({
                    "vector_id": vid, **r,
                    "residual_cap_pass": "yes" if _float(r, "off_max_cfd_nocut") <= RESIDUAL_CFD_CAP else "no",
                    "selected": "yes" if (gene, r["protospacer"]) in selected_keys else "no",
                })
            for r in [x for x in selected if x["candidate"] == gene]:
                all_off_rows.extend(annotate_off_rows(
                    r, r["exact_hits"], gene_ix, by_locus,
                    wanted, fam_off, partners[gene]))
        all_selected.extend(selected)
        summary_rows.append(metrics(vid, "optimized", genes, selected, evaluated))

    amp_rows = []
    for gene in dict.fromkeys(r["candidate"] for r in all_selected):
        rows = [r for r in all_selected if r["candidate"] == gene]
        rows.sort(key=lambda r: int(r["guide_no"]))
        new_amp_rows, _ = build_amplicon_rows(rows, genome)
        if not new_amp_rows:
            raise ValueError(f"no T0 amplicon primers for {gene}")
        amp_rows.extend(new_amp_rows)

    _write_tsv(OPT_DIR / "guides_optimized.tsv", SEL_COLS, all_selected)
    with _open_gz(OPT_DIR / "off_targets_optimized.tsv.gz") as fh:
        writer = csv.DictWriter(fh, OFF_COLS, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(all_off_rows)
    log(f"off_targets_optimized.tsv.gz: {len(all_off_rows)} rows")
    _write_tsv(OPT_DIR / "amplicon_primers.tsv", AMP_COLS, amp_rows)
    _write_tsv(OPT_DIR / "optimization_summary.tsv", SUMMARY_COLS, summary_rows)
    _write_tsv(OPT_DIR / "candidate_metrics.tsv", METRIC_COLS, metric_rows)
    log(f"done: {len(all_selected)} optimized guides, {len(raw_cache)} unique exact scans")


if __name__ == "__main__":
    main()
