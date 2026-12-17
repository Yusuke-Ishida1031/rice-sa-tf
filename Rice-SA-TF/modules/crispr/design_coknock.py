# -*- coding: utf-8 -*-
"""Phase B 扩展：双基因共敲 4 盒（4 靶点）敲除载体设计。

对每个共敲基因对（每基因 2 条已选 guide、共 4 条）输出一套 pYLCRISPR/Cas9
四盒串联载体的构建方案：

- 启动子按 PROMOTER_CYCLE 轮换：盒 1-4 = OsU6a / OsU6c / OsU3 / OsU6b（四盒互不相同）；
- 金门第二 PCR 配对（Zeng 2018 表 3，n=4）：B-R/2、2/3、3/4、4/B-L；
- Method 2 重叠 PCR 一扩引物（gR-T# / U#-T#，规则同 design_primers.py）；
- T0 判型扩增/测序引物沿用阶段 B 原表（逐 guide 不变，此处过滤为 4 基因子集）；
- 载体级诊断酶切：扫描 4 个表达盒内部的 MluI/SpeI 位点后给出推荐酶。

输出目录 results/09_crispr/coknock_4cassette/：
- vector_plan.tsv        2 载体 × 4 盒 = 8 行
- primers_order.tsv      两载体合成寡核苷酸订单（表达盒/判型/测序 + 17 条通用引物）
- amplicon_primers.tsv   4 基因的 T0 判型引物子集（阶段 B 原表过滤）
- vector_summary.tsv     载体级汇总（启动子、金门配对、酶切、脱靶/共切、关联靶标数）

用法：python modules/crispr/design_coknock.py
"""
import csv
import gzip
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "modules" / "crispr"))

from constants import (  # noqa: E402
    DIAG_SITES, SGRNA_SCAFFOLD_76, SGRNA_TERMINATOR,
)
from primer_design import (  # noqa: E402
    cassette_plan, design_amplicon, design_seq_primer, method2_primers, tm_gc,
)
from reference import (  # noqa: E402
    OUT_DIR, load_genome, load_transcripts,
)

OUT_SUBDIR = "coknock_4cassette"

# 双基因同时敲除的基因对（每基因 2 条 guide、一载体 4 盒）。
# 基因顺序 = 盒顺序：基因 1 的 g1/g2 占盒 1/2，基因 2 的 g1/g2 占盒 3/4。
PAIRS = [
    {
        "vector_id": "COK01",
        "genes": ["LOC_Os12g02440", "LOC_Os11g02520"],
        "note": ("near-identical redundant pair; dual-knockout decision v1.5. "
                 "Genotyping: locus-specific primer pairs selected by excluding "
                 "oligos that match the partner locus window."),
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
    "off_max_cfd", "off_max_cfd_nocut", "off_n_cocut",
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
    "vector_id", "vector_name", "genes", "note", "n_cassettes",
    "cassette_order", "promoters", "gg_pairs", "digest_enzyme", "digest_note",
    "max_off_cfd", "max_off_cfd_nocut", "n_cocut_sites", "cocut_detail",
    "top20_target_counts",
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


def _design_amplicons_for_guides(guide_rows, n_pairs=6):
    """Iteration 5 deep genotyping design.

    - 3'-end partner-specificity (multiple mismatches, disrupted 3' anchor);
    - whole-genome exact single-copy requirement for every primer;
    - six distinct primer pairs per guide via min-cost matching;
    - internal Sanger primer jointly chosen and contained in all amplicons.
    """
    import json
    from reference import load_locus_transcripts
    from genotyping_opt import (
        batch_genome_exact_counts, build_seed_index,
        collect_guide_candidates, design_guide_from_candidates,
    )
    tx_all = load_transcripts()
    by_locus = load_locus_transcripts(tx_all)
    chroms = sorted({t.chrom for t in tx_all.values()})
    genome = load_genome(chroms)
    partner_windows = {}
    partner_sidx = {}
    for pair in PAIRS:
        for i, gene in enumerate(pair["genes"]):
            other = pair["genes"][1 - i]
            isos = by_locus.get(other, [])
            if not isos:
                partner_windows[gene] = ""
                partner_sidx[gene] = {}
                continue
            lo = min(e[0] for t in isos for e in t.exons) - 5000
            hi = max(e[1] for t in isos for e in t.exons) + 5000
            chrom = isos[0].chrom
            w = genome[chrom][max(0, lo - 1):hi]
            partner_windows[gene] = w
            partner_sidx[gene] = build_seed_index(w)
    gene_to_vid = {}
    for pair in PAIRS:
        for gene in pair["genes"]:
            gene_to_vid[gene] = pair["vector_id"]

    ctxs = {}
    all_oligos = set()
    for r in guide_rows:
        gene = r["candidate"]
        ctx = collect_guide_candidates(
            r, genome, partner_windows[gene], partner_sidx[gene],
            flank=3000, max_per_dir=50)
        ctxs[(gene, r["guide_no"])] = ctx
        for d in ("F", "R"):
            for c in ctx["cands"][d]:
                all_oligos.add(c["seq"])
            for c in ctx["sq_cands"][d]:
                all_oligos.add(c["seq"])
    cache_path = ROOT / "work" / "genotyping_unique_cache.json"
    gcache = {}
    if cache_path.exists():
        gcache = json.loads(cache_path.read_text(encoding="utf-8"))
    gcache = batch_genome_exact_counts(all_oligos, n_workers=12, cache=gcache)
    cache_path.write_text(json.dumps(gcache), encoding="utf-8")

    amp_by_guide = {}
    qc_rows = []
    used_global = set()
    order_used = set()
    ordered = sorted(guide_rows,
                     key=lambda x: (x["candidate"], int(x["guide_no"])))
    for r in ordered:
        gene = r["candidate"]
        gno = r["guide_no"]
        chrom = r["chrom"]
        gs, ge = int(r["guide_start"]), int(r["guide_end"])
        ctx = ctxs[(gene, gno)]
        res = design_guide_from_candidates(
            r, ctx, gcache, n_pairs=n_pairs, avoid_seqs=used_global)
        if len(res["pairs"]) < n_pairs or res["sq"] is None:
            res2 = design_guide_from_candidates(
                r, ctx, gcache, n_pairs=n_pairs, avoid_seqs=None)
            if (len(res2["pairs"]) > len(res["pairs"])
                    or (res2["sq"] is not None and res["sq"] is None)):
                res = res2
        pairs = res["pairs"]
        sq = res["sq"]
        # Put a pair whose two primers are not already in the synthesis order
        # first, so the ordered pair-1 primers are always unique.
        for idx, p in enumerate(pairs):
            if p["fwd_seq"] not in order_used and p["rev_seq"] not in order_used:
                if idx:
                    pairs = [p] + pairs[:idx] + pairs[idx + 1:]
                break
        off = ctx["off"]
        rows = []
        for i, p in enumerate(pairs, 1):
            if sq is None:
                sq_i = {"dir": "F", "pos": off + p["fwd_pos"],
                        "seq": p["fwd_seq"], "tm": p["fwd_tm"]}
                sq_name = f"{gene}-{gno}F{i}"
            else:
                sq_i = sq
                sq_name = f"{gene}-{gno}SQ"
            rows.append({
                "candidate": gene, "symbol": r["symbol"],
                "guide_no": gno, "chrom": chrom,
                "guide_start": gs, "guide_end": ge, "strand": r["strand"],
                "pair_no": str(i),
                "fwd_name": f"{gene}-{gno}F{i}",
                "fwd_seq": p["fwd_seq"], "fwd_pos": off + p["fwd_pos"],
                "fwd_tm": p["fwd_tm"],
                "rev_name": f"{gene}-{gno}R{i}",
                "rev_seq": p["rev_seq"], "rev_pos": off + p["rev_pos"],
                "rev_tm": p["rev_tm"], "product_bp": str(p["product_bp"]),
                "seq_primer_name": sq_name,
                "seq_primer_dir": sq_i["dir"],
                "seq_primer_seq": sq_i["seq"],
                "seq_primer_pos": sq_i["pos"],
                "seq_primer_tm": sq_i["tm"],
            })
            qc_rows.append({
                "vector_id": gene_to_vid.get(gene, ""),
                "candidate": gene, "guide_no": gno, "pair_no": str(i),
                "fwd_name": f"{gene}-{gno}F{i}",
                "fwd_seq": p["fwd_seq"],
                "fwd_partner_tmm": p["fwd_partner_tmm"],
                "fwd_partner_3p_mm": p["fwd_partner_pmm"],
                "fwd_genome_copies": gcache.get(p["fwd_seq"], ""),
                "rev_name": f"{gene}-{gno}R{i}",
                "rev_seq": p["rev_seq"],
                "rev_partner_tmm": p["rev_partner_tmm"],
                "rev_partner_3p_mm": p["rev_partner_pmm"],
                "rev_genome_copies": gcache.get(p["rev_seq"], ""),
                "product_bp": p["product_bp"],
                "fwd_tm": p["fwd_tm"], "rev_tm": p["rev_tm"],
                "fwd_hairpin": p.get("fwd_hairpin", ""),
                "rev_hairpin": p.get("rev_hairpin", ""),
                "fwd_clamp_gc5": p.get("fwd_clamp_gc5", ""),
                "rev_clamp_gc5": p.get("rev_clamp_gc5", ""),
                "cut_margin_fwd": p.get("cut_margin_fwd", ""),
                "cut_margin_rev": p.get("cut_margin_rev", ""),
            })
        if sq is not None:
            qc_rows.append({
                "vector_id": gene_to_vid.get(gene, ""),
                "candidate": gene, "guide_no": gno, "pair_no": "SQ",
                "fwd_name": f"{gene}-{gno}SQ", "fwd_seq": sq["seq"],
                "fwd_partner_tmm": sq["partner_tmm"],
                "fwd_partner_3p_mm": sq["partner_pmm"],
                "fwd_genome_copies": gcache.get(sq["seq"], ""),
                "rev_name": "", "rev_seq": "",
                "rev_partner_tmm": "", "rev_partner_3p_mm": "",
                "rev_genome_copies": "", "product_bp": "",
                "fwd_tm": sq["tm"], "rev_tm": "",
                "fwd_hairpin": "", "rev_hairpin": "",
                "fwd_clamp_gc5": "", "rev_clamp_gc5": "",
                "cut_margin_fwd": "", "cut_margin_rev": "",
            })
        amp_by_guide[(gene, gno)] = rows
        for p in pairs:
            used_global.add(p["fwd_seq"])
            used_global.add(p["rev_seq"])
        if pairs:
            order_used.add(pairs[0]["fwd_seq"])
            order_used.add(pairs[0]["rev_seq"])
        if sq:
            used_global.add(sq["seq"])
            order_used.add(sq["seq"])
    return amp_by_guide, qc_rows


def main():
    out_dir = OUT_DIR / OUT_SUBDIR
    out_dir.mkdir(parents=True, exist_ok=True)

    # Iteration 2: prefer the jointly optimised co-knockout guide table when
    # present; otherwise fall back to the Phase A baseline table.
    opt_guides = out_dir / "guides_selected.tsv"
    guide_src = opt_guides if opt_guides.exists() else OUT_DIR / "guides_selected.tsv"
    with open(guide_src, encoding="utf-8") as fh:
        sel = list(csv.DictReader(fh, delimiter="\t"))
    by_gene = {}
    for r in sel:
        by_gene.setdefault(r["candidate"], []).append(r)
    for rows in by_gene.values():
        rows.sort(key=lambda r: int(r["guide_no"]))

    pair_genes = {g for pair in PAIRS for g in pair["genes"]}
    amp_by_guide, qc_rows = _design_amplicons_for_guides(
        [r for r in sel if r["candidate"] in pair_genes])
    if qc_rows:
        with open(out_dir / "genotyping_qc.tsv", "w", newline="",
                  encoding="utf-8") as fh:
            w = csv.DictWriter(fh, list(qc_rows[0].keys()), delimiter="\t")
            w.writeheader()
            w.writerows(qc_rows)

    with open(OUT_DIR / "primers_order.tsv", encoding="utf-8") as fh:
        order_all = list(csv.DictReader(fh, delimiter="\t"))
    universal_rows = [r for r in order_all if r["candidate"] == ""]

    cok_off = out_dir / "off_targets_selected.tsv.gz"
    off_path = cok_off if cok_off.exists() else OUT_DIR / "off_targets_selected.tsv.gz"
    with gzip.open(off_path, "rt", encoding="utf-8") as fh:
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

        # Iteration 2: order each gene's two guides onto its two cassette
        # promoters to maximise start-base regularity and minimise Tm spread.
        from coknock_opt import assign_cassettes
        g_a = assign_cassettes(cassettes[0:2], ["OsU6a", "OsU6c"])
        g_b = assign_cassettes(cassettes[2:4], ["OsU3", "OsU6b"])
        cassettes = [r["row"] for r in g_a] + [r["row"] for r in g_b]

        guides = [(i + 1, r["protospacer"]) for i, r in enumerate(cassettes)]
        records, gg = cassette_plan(guides, method="method2")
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
        summary_rows.append({
            "vector_id": vid, "vector_name": vector_name,
            "genes": ";".join(_short(g) for g in genes),
            "note": pair.get("note", "") + (
                " | Iter5 deep optimisation: vector-level union off-target risk "
                "(CDS-weighted, no double counting), coverage=1.0 and RS2>=0.40 "
                "filters, Tm-aware cassette assignment; genotyping primers "
                "require 3'-end partner discrimination + whole-genome single-copy "
                "uniqueness, 6 distinct pairs per guide (min-cost matching) and "
                "a jointly selected specific Sanger primer. "
                "Iter6 biology-aware optimisation: rice SA RNA-seq expression / "
                "SA-TF / WRKY-family / promoter-weighted off-target risk, "
                "GC 40-70% preference, exon-boundary and sgRNA hairpin safety, "
                "Pol III +1 start-base weighting; genotyping primers add "
                "hairpin/3'-GC-clamp scoring and >=80 bp cut-to-primer margin."
                if opt_guides.exists() else ""),
            "n_cassettes": len(records),
            "cassette_order": ";".join(order_lbl),
            "promoters": ";".join(rec["promoter"] for rec in records),
            "gg_pairs": ";".join(f"{pps}/{pgs}" for pps, pgs, _ in gg),
            "digest_enzyme": digest_enzyme, "digest_note": digest_note,
            "max_off_cfd": "%.4f" % max(float(r["off_max_cfd"]) for r in cassettes),
            "max_off_cfd_nocut": "%.4f" % max(float(r["off_max_cfd_nocut"]) for r in cassettes),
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
    print(f"[design_coknock] done: {len(PAIRS)} vectors, {len(plan_rows)} cassettes")


if __name__ == "__main__":
    main()
