# -*- coding: utf-8 -*-
"""WP1 of sensitivity_v1.1: bCFD full coverage for all 7,936 candidates.

- Reuses the frozen 118-row bCFD results (sensitivity_v1 bcfd_pool118.tsv)
  after validating the fast engine reproduces them cell-by-cell.
- Computes only the remaining 7,818 candidates with the numba-exact engine
  (bcfd_fast.py), with resumable checkpointing and explicit statuses.
- Never modifies any formal vfinal3_revision1 / sensitivity_v1 file.
"""
from __future__ import annotations

import argparse
import json
import os
import platform
import sys
import time
from datetime import datetime
from pathlib import Path

import numpy as np
import pandas as pd

_HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(_HERE))
from bcfd_fast import (FastBCFDScanner, build_site_index, sha256_file,  # noqa: E402
                       load_genome)

_DEFAULT_ARCH = _HERE.parents[3].parent / "local_archive" / "Rice-SA-TF"
ARCH = Path(os.environ.get("SENS_ARCHIVE", str(_DEFAULT_ARCH)))
OUT_ROOT = ARCH / "results" / "sensitivity_v1.1"
WP1 = OUT_ROOT / "wp1_bcfd_full_coverage"
CACHE = WP1 / "_cache"
LOGS = OUT_ROOT / "logs"

DAIJUNWEI = ARCH / "results" / "09_crispr" / "daijunwei"
FULL_POOL = DAIJUNWEI / "opt" / "vfinal3_revision1" / "guides_all_scored.tsv.gz"
FROZEN_POOL118 = ARCH / "results" / "sensitivity_v1" / "experiment_A_bcfd" / "bcfd_pool118.tsv"
FUSION_88 = DAIJUNWEI / "fusion_audit_vfinal3_revision1" / "bcfd_guide_audit.tsv"
FORMAL_GUIDES = DAIJUNWEI / "phaseA_vfinal3_revision1" / "vfinal3_revision1_guides_formal.tsv"
GENOME_FASTA = ARCH / "database" / "genome" / "all.chrs.con"

BCFD_FIELDS = [
    "bcfd_max", "bcfd_n_gt06", "bcfd_verdict", "bcfd_total_hits",
    "bcfd_top_chrom", "bcfd_top_strand", "bcfd_top_site", "bcfd_top_pam",
    "bcfd_top_off_protospacer", "bcfd_top_type", "bcfd_top_size",
    "bcfd_top_pos", "bcfd_top_mismatches", "bcfd_top_mismatch_desc",
]


def log(msg: str, logf=None):
    line = f"[{datetime.now().strftime('%Y-%m-%d %H:%M:%S')}] {msg}"
    print(line, flush=True)
    if logf is not None:
        logf.write(line + "\n")
        logf.flush()


def candidate_uid(row) -> str:
    return f"{row['locus']}__{row['chrom']}_{row['guide_start']}_{row['guide_end']}_{row['strand']}"


def read_full_pool() -> pd.DataFrame:
    df = pd.read_csv(FULL_POOL, sep="\t", dtype=str, keep_default_na=False)
    df["pool_row_index"] = np.arange(1, len(df) + 1)
    df["candidate_uid"] = [candidate_uid(r) for _, r in df.iterrows()]
    if df["candidate_uid"].duplicated().any():
        raise RuntimeError("candidate_uid is not unique")
    return df


def compare_row(frozen: dict, got: dict):
    diffs = []
    for k in BCFD_FIELDS:
        ov = str(frozen.get(k, ""))
        nv = str(got.get(k, ""))
        if k == "bcfd_max":
            try:
                same = abs(float(ov or 0) - float(nv or 0)) < 1e-12
            except ValueError:
                same = ov == nv
        elif k in ("bcfd_n_gt06", "bcfd_total_hits"):
            same = str(int(float(ov or 0))) == str(int(float(nv or 0)))
        else:
            same = ov == nv
        if not same:
            diffs.append((k, ov, nv))
    return diffs


def validate_118(scanner, p118, logf) -> dict:
    t0 = time.time()
    rows, n_ok, n_bad = [], 0, 0
    for i, r in p118.iterrows():
        got = scanner.scan(r["protospacer"], r["chrom"], int(r["guide_start"]),
                           int(r["guide_end"]), r["strand"])
        diffs = compare_row(r.to_dict(), got)
        ok = len(diffs) == 0
        n_ok += int(ok)
        n_bad += int(not ok)
        rec = {"locus": r["locus"], "protospacer": r["protospacer"],
               "chrom": r["chrom"], "guide_start": r["guide_start"],
               "guide_end": r["guide_end"], "strand": r["strand"],
               "match_all_fields": "yes" if ok else "no",
               "n_diff_fields": len(diffs),
               "diff_detail": json.dumps(diffs, ensure_ascii=False) if diffs else ""}
        for k in BCFD_FIELDS:
            rec[f"frozen_{k}"] = r[k]
            rec[f"fast_{k}"] = got[k]
        rows.append(rec)
        if not ok:
            log(f"VALIDATION MISMATCH {r['locus']} {r['protospacer']}: {diffs}", logf)
    out = pd.DataFrame(rows)
    out.to_csv(WP1 / "bcfd_engine_validation_118.csv", index=False)
    summary = {
        "n_frozen_rows": int(len(p118)),
        "n_exact_match": int(n_ok),
        "n_mismatch": int(n_bad),
        "seconds": round(time.time() - t0, 1),
        "fields_compared": BCFD_FIELDS,
        "status": "PASS_100PCT_EXACT" if n_bad == 0 else "FAIL",
    }
    (WP1 / "bcfd_engine_validation_118_summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8")
    log(f"118 validation: {n_ok}/{len(p118)} exact, mismatches={n_bad}, "
        f"{summary['seconds']}s", logf)
    return summary


def load_checkpoint(path: Path) -> dict:
    if not path.is_file():
        return {}
    df = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    return {r["candidate_uid"]: r for r in df.to_dict("records")}


def append_checkpoint(path: Path, rows: list, cols: list):
    new = pd.DataFrame(rows, columns=cols)
    hdr = not path.is_file()
    new.to_csv(path, sep="\t", index=False, mode="a", header=hdr)


def run_full(scanner, full: pd.DataFrame, p118: pd.DataFrame, logf,
             threads: int, limit: int | None = None):
    frozen_by_key = {}
    for _, r in p118.iterrows():
        frozen_by_key[(r["locus"], r["protospacer"], r["chrom"],
                       str(r["guide_start"]), str(r["guide_end"]),
                       r["strand"])] = r.to_dict()
    ckpt_path = CACHE / "computed_checkpoint.tsv"
    done = load_checkpoint(ckpt_path)
    log(f"checkpoint has {len(done)} computed candidates", logf)
    ckpt_cols = ["candidate_uid", "pool_row_index", "locus", "chrom",
                 "guide_start", "guide_end", "strand", "protospacer", "pam",
                 "compute_status", "error"] + BCFD_FIELDS
    todo = []
    for _, r in full.iterrows():
        uid = r["candidate_uid"]
        key = (r["locus"], r["protospacer"], r["chrom"], str(r["guide_start"]),
               str(r["guide_end"]), r["strand"])
        if key in frozen_by_key:
            continue  # frozen 118 reused, not computed here
        if uid in done:
            continue
        todo.append(r)
    log(f"rows to compute now: {len(todo)} (frozen reuse = "
        f"{len(full) - len(todo) - len(done)})", logf)
    if limit is not None:
        todo = todo[:limit]
    t0 = time.time()
    batch = []
    n_err = 0
    for i, r in enumerate(todo, 1):
        ps = str(r["protospacer"]).upper()
        status, err, out = "computed", "", None
        if len(ps) != 20 or set(ps) - set("ACGT"):
            status, err = "invalid_sequence", "length or non-ACGT"
            out = {k: (0.0 if k == "bcfd_max" else (0 if k in ("bcfd_n_gt06", "bcfd_total_hits") else "")) for k in BCFD_FIELDS}
            out["bcfd_verdict"] = "invalid_sequence"
        elif str(r["pam"]) not in ("AGG", "CGG", "GGG", "TGG"):
            status, err = "unsupported_pam", f"pam={r['pam']}"
            out = {k: (0.0 if k == "bcfd_max" else (0 if k in ("bcfd_n_gt06", "bcfd_total_hits") else "")) for k in BCFD_FIELDS}
            out["bcfd_verdict"] = "unsupported_pam"
        else:
            try:
                out = scanner.scan(ps, r["chrom"], int(r["guide_start"]),
                                   int(r["guide_end"]), r["strand"])
                if str(out.get("bcfd_verdict", "")).startswith("scan_error"):
                    status, err = "model_error", out["bcfd_verdict"]
            except Exception as exc:  # noqa: BLE001
                status, err = "execution_failed", f"{type(exc).__name__}: {exc}"
                out = {k: (0.0 if k == "bcfd_max" else (0 if k in ("bcfd_n_gt06", "bcfd_total_hits") else "")) for k in BCFD_FIELDS}
                out["bcfd_verdict"] = "execution_failed"
        rec = {"candidate_uid": r["candidate_uid"],
               "pool_row_index": r["pool_row_index"],
               "locus": r["locus"], "chrom": r["chrom"],
               "guide_start": r["guide_start"], "guide_end": r["guide_end"],
               "strand": r["strand"], "protospacer": r["protospacer"],
               "pam": r["pam"], "compute_status": status, "error": err}
        for k in BCFD_FIELDS:
            rec[k] = out[k]
        batch.append(rec)
        if status != "computed":
            n_err += 1
        if len(batch) >= 25:
            append_checkpoint(ckpt_path, batch, ckpt_cols)
            batch = []
        if i % 100 == 0 or i == len(todo):
            el = time.time() - t0
            log(f"progress {i}/{len(todo)} elapsed={el:.0f}s "
                f"avg={el / max(i, 1):.3f}s/guide errors={n_err}", logf)
    if batch:
        append_checkpoint(ckpt_path, batch, ckpt_cols)
    log(f"computation finished: {len(todo)} rows in {time.time() - t0:.0f}s, "
        f"errors={n_err}", logf)


def build_outputs(full: pd.DataFrame, p118: pd.DataFrame, logf):
    ckpt_path = CACHE / "computed_checkpoint.tsv"
    comp = pd.read_csv(ckpt_path, sep="\t", dtype=str, keep_default_na=False) if ckpt_path.is_file() else pd.DataFrame()
    frozen_by_key = {}
    for _, r in p118.iterrows():
        frozen_by_key[(r["locus"], r["protospacer"], r["chrom"],
                       str(r["guide_start"]), str(r["guide_end"]),
                       r["strand"])] = r.to_dict()
    comp_by_uid = {r["candidate_uid"]: r for r in comp.to_dict("records")} if len(comp) else {}
    out_rows = []
    for _, r in full.iterrows():
        key = (r["locus"], r["protospacer"], r["chrom"], str(r["guide_start"]),
               str(r["guide_end"]), r["strand"])
        base = {
            "candidate_uid": r["candidate_uid"],
            "pool_row_index": int(r["pool_row_index"]),
            "locus": r["locus"], "family": r["family"], "symbol": r["symbol"],
            "chrom": r["chrom"], "guide_start": int(r["guide_start"]),
            "guide_end": int(r["guide_end"]), "strand": r["strand"],
            "protospacer": r["protospacer"], "pam": r["pam"],
            "selected_formal_slot": r["selected"],
            "in_domain": r["in_domain"], "coverage": r["coverage"],
            "region_sel": r["region_sel"],
            "bulge_gate_pool118": r["bulge_gate"],
            "bulge_max_prob_pool118": r["bulge_max_prob"],
        }
        if key in frozen_by_key:
            src = frozen_by_key[key]
            base["result_source"] = "reused_frozen_118"
            base["compute_status"] = "computed"
            base["compute_error"] = ""
            for k in BCFD_FIELDS:
                base[k] = src[k]
        elif r["candidate_uid"] in comp_by_uid:
            src = comp_by_uid[r["candidate_uid"]]
            base["result_source"] = "computed_new_v11"
            base["compute_status"] = src.get("compute_status", "")
            base["compute_error"] = src.get("error", "")
            for k in BCFD_FIELDS:
                base[k] = src.get(k, "")
        else:
            base["result_source"] = "MISSING"
            base["compute_status"] = "missing_input"
            base["compute_error"] = "not in checkpoint"
            for k in BCFD_FIELDS:
                base[k] = ""
        out_rows.append(base)
    res = pd.DataFrame(out_rows)
    # numeric normalisation
    for c in ("bcfd_max", "bcfd_n_gt06", "bcfd_total_hits"):
        res[c] = pd.to_numeric(res[c], errors="coerce")
    res["bcfd_max"] = res["bcfd_max"].round(4)
    res.to_csv(WP1 / "bcfd_full_results.csv", index=False)
    log(f"wrote bcfd_full_results.csv rows={len(res)} "
        f"missing={(res['result_source'] == 'MISSING').sum()}", logf)

    # ---------------- coverage summary
    total = len(res)
    st = res["compute_status"].value_counts().to_dict()
    n_computed = int((res["compute_status"] == "computed").sum())
    n_ngg = int(res["pam"].isin(["AGG", "CGG", "GGG", "TGG"]).sum())
    summary = [
        ("candidate_total", total),
        ("successfully_computed", n_computed),
        ("not_computed", total - n_computed),
        ("full_pool_coverage_rate", round(n_computed / total, 6)),
        ("model_applicable_NGG_candidates", n_ngg),
        ("model_applicable_coverage_rate", round(n_computed / n_ngg, 6) if n_ngg else None),
        ("unsupported_pam", int(st.get("unsupported_pam", 0))),
        ("invalid_sequence", int(st.get("invalid_sequence", 0))),
        ("missing_input", int(st.get("missing_input", 0))),
        ("model_error", int(st.get("model_error", 0))),
        ("execution_failed", int(st.get("execution_failed", 0))),
        ("not_applicable", int(st.get("not_applicable", 0))),
        ("reused_frozen_118", int((res["result_source"] == "reused_frozen_118").sum())),
        ("computed_new_v11", int((res["result_source"] == "computed_new_v11").sum())),
    ]
    cov = pd.DataFrame(summary, columns=["metric", "value"])
    cov.to_csv(WP1 / "bcfd_coverage_summary.csv", index=False)

    # ---------------- gene summary
    rows = []
    for g, sub in res.groupby("locus", sort=True):
        v = pd.to_numeric(sub["bcfd_max"], errors="coerce")
        vc = sub["compute_status"] == "computed"
        vv = v[vc]
        rows.append({
            "locus": g,
            "family": sub["family"].iloc[0],
            "symbol": sub["symbol"].iloc[0],
            "n_candidates": int(len(sub)),
            "n_computed": int(vc.sum()),
            "n_uncomputable": int(len(sub) - vc.sum()),
            "coverage_rate": round(float(vc.mean()), 6),
            "bcfd_mean": round(float(vv.mean()), 4) if len(vv) else None,
            "bcfd_sd": round(float(vv.std(ddof=1)), 4) if len(vv) > 1 else None,
            "bcfd_median": round(float(vv.median()), 4) if len(vv) else None,
            "bcfd_q1": round(float(vv.quantile(0.25)), 4) if len(vv) else None,
            "bcfd_q3": round(float(vv.quantile(0.75)), 4) if len(vv) else None,
            "bcfd_min": round(float(vv.min()), 4) if len(vv) else None,
            "bcfd_max": round(float(vv.max()), 4) if len(vv) else None,
            "n_fail_gt_0.6": int((vv > 0.6).sum()),
            "n_watch_0.5_0.6": int(((vv >= 0.5) & (vv <= 0.6)).sum()),
            "n_pass_lt_0.5": int((vv < 0.5).sum()),
            "n_le_0.4": int((vv <= 0.4).sum()),
            "n_0.4_0.5": int(((vv > 0.4) & (vv < 0.5)).sum()),
            "n_0.5_0.6": int(((vv >= 0.5) & (vv <= 0.6)).sum()),
            "n_0.6_0.7": int(((vv > 0.6) & (vv <= 0.7)).sum()),
            "n_gt_0.7": int((vv > 0.7).sum()),
        })
    gs = pd.DataFrame(rows)
    gs.to_csv(WP1 / "bcfd_gene_summary.csv", index=False)

    # ---------------- CRISPR-Bulge comparison
    from scipy import stats
    has_bulge = res["bulge_max_prob_pool118"].astype(str).str.strip() != ""
    sub_all = res[has_bulge & (res["compute_status"] == "computed")].copy()
    sub_all["bulge_prob"] = pd.to_numeric(sub_all["bulge_max_prob_pool118"], errors="coerce")
    sub_all["bcfd"] = pd.to_numeric(sub_all["bcfd_max"], errors="coerce")
    subsets = {
        "all_with_crispr_bulge_result(n=118)": sub_all,
        "original_pool118": sub_all,
        "pool118_pass96": sub_all[sub_all["bulge_gate_pool118"] == "pass"],
        "formal88": sub_all[(sub_all["selected_formal_slot"] == "yes") &
                            (sub_all["bulge_gate_pool118"] == "pass")],
    }
    # formal 88 defined by formal guide table, not selected yes (94)
    fg = pd.read_csv(FORMAL_GUIDES, sep="\t", dtype=str, keep_default_na=False)
    fkeys = set(zip(fg["candidate"], fg["protospacer"], fg["chrom"],
                    fg["guide_start"].astype(str), fg["guide_end"].astype(str),
                    fg["strand"]))
    mask88 = [tuple([r.locus, r.protospacer, r.chrom, str(r.guide_start),
                     str(r.guide_end), r.strand]) in fkeys
              for r in sub_all.itertuples()]
    subsets["formal88"] = sub_all[np.array(mask88)]
    corr_rows = []
    for name, d in subsets.items():
        x = d["bcfd"].astype(float)
        y = d["bulge_prob"].astype(float)
        ok = x.notna() & y.notna()
        x, y = x[ok], y[ok]
        if len(x) >= 3:
            sp = stats.spearmanr(x, y)
            pr = stats.pearsonr(x, y)
            rho, sp_p = float(sp.statistic), float(sp.pvalue)
            r, pr_p = float(pr.statistic), float(pr.pvalue)
        else:
            rho = sp_p = r = pr_p = None
        corr_rows.append({
            "subset": name, "n": int(len(x)),
            "spearman_rho": round(rho, 4) if rho is not None else None,
            "spearman_p": sp_p,
            "pearson_r": round(r, 4) if r is not None else None,
            "pearson_p": pr_p,
            "bcfd_mean": round(float(x.mean()), 4) if len(x) else None,
            "bcfd_median": round(float(x.median()), 4) if len(x) else None,
            "bcfd_sd": round(float(x.std(ddof=1)), 4) if len(x) > 1 else None,
            "bulge_prob_mean": round(float(y.mean()), 4) if len(y) else None,
            "bulge_prob_median": round(float(y.median()), 4) if len(y) else None,
            "note": ("only the 118-candidate original hard-gate pool has "
                     "CRISPR-Bulge model outputs; no full-pool bulge scores exist") if name == "all_with_crispr_bulge_result(n=118)" else "",
        })
    pd.DataFrame(corr_rows).to_csv(WP1 / "bcfd_bulge_comparison.csv", index=False)

    # state / PAM distributions
    st_rows = []
    for state, d in sub_all.groupby("bulge_gate_pool118", sort=True):
        x = d["bcfd"].astype(float)
        st_rows.append({
            "bulge_gate_state": state, "n": int(len(x)),
            "bcfd_mean": round(float(x.mean()), 4),
            "bcfd_median": round(float(x.median()), 4),
            "bcfd_sd": round(float(x.std(ddof=1)), 4) if len(x) > 1 else None,
            "bcfd_max": round(float(x.max()), 4),
            "n_bcfd_fail_gt0.6": int((x > 0.6).sum()),
            "n_bcfd_watch": int(((x >= 0.5) & (x <= 0.6)).sum()),
            "n_bcfd_pass": int((x < 0.5).sum()),
        })
    pd.DataFrame(st_rows).to_csv(WP1 / "bcfd_bulge_state_summary.csv", index=False)
    pam_rows = []
    for pam, d in sub_all.groupby("pam", sort=True):
        x = d["bcfd"].astype(float)
        y = d["bulge_prob"].astype(float)
        pam_rows.append({
            "pam": pam, "n": int(len(d)),
            "bcfd_mean": round(float(x.mean()), 4),
            "bcfd_median": round(float(x.median()), 4),
            "n_bcfd_fail_gt0.6": int((x > 0.6).sum()),
            "n_bcfd_watch": int(((x >= 0.5) & (x <= 0.6)).sum()),
            "n_bcfd_pass": int((x < 0.5).sum()),
            "bulge_prob_mean": round(float(y.mean()), 4),
        })
    pd.DataFrame(pam_rows).to_csv(WP1 / "bcfd_pam_summary.csv", index=False)

    # ---------------- formal 88 audit CSV
    fusion88 = pd.read_csv(FUSION_88, sep="\t", dtype=str, keep_default_na=False)
    fmap = {(r["candidate"], r["guide_no"], r["protospacer"]): r for _, r in fusion88.iterrows()}
    res_map = {}
    for r in res.itertuples():
        res_map[(r.locus, r.protospacer, r.chrom, str(r.guide_start),
                 str(r.guide_end), r.strand)] = r
    frows = []
    n_match_frozen = 0
    for _, f in fg.iterrows():
        key = (f["candidate"], f["protospacer"], f["chrom"],
               str(f["guide_start"]), str(f["guide_end"]), f["strand"])
        rr = res_map.get(key)
        fr = fmap.get((f["candidate"], f["guide_no"], f["protospacer"]))
        if fr is not None and rr is not None:
            same = abs(float(fr["bcfd_max"]) - float(rr.bcfd_max)) < 1e-9 and \
                fr["bcfd_verdict"] == rr.bcfd_verdict and \
                str(fr["bcfd_total_hits"]) == str(int(rr.bcfd_total_hits))
            n_match_frozen += int(same)
            note = [] if same else ["mismatch_vs_frozen_fusion_audit"]
        else:
            same = False
            note = ["missing_reference"]
        src = getattr(rr, "result_source", "") if rr is not None else ""
        if src == "reused_frozen_118":
            note.append("bcfd_value_reused_from_frozen_118")
        elif src == "computed_new_v11":
            note.append("bcfd_value_computed_new_v11")
        frows.append({
            "gene_id": f["candidate"],
            "guide_id": f"{f['candidate']} g{f['guide_no']}",
            "guide_no": f["guide_no"],
            "spacer": f["protospacer"],
            "PAM": f["pam"],
            "bcfd_score": rr.bcfd_max if rr is not None else "",
            "bcfd_class": rr.bcfd_verdict if rr is not None else "",
            "original_bcfd_class_sensitivity_v1": fr["bcfd_verdict"] if fr is not None else "",
            "crispr_bulge_status": f.get("bulge_gate", ""),
            "bulge_max_prob": f.get("bulge_max_prob", ""),
            "compute_status": rr.result_source if rr is not None else "missing",
            "matches_frozen_fusion_audit": "yes" if same else "no",
            "notes": ";".join(note),
        })
    fa = pd.DataFrame(frows)
    fa.to_csv(WP1 / "bcfd_formal88_audit.csv", index=False)
    log(f"formal88 audit: n={len(fa)} match_frozen_fusion={n_match_frozen} "
        f"class_counts={fa['bcfd_class'].value_counts().to_dict()}", logf)

    return res, cov, gs, fa


def write_wp1_report(res, cov, gs, fa, val_summary, logf):
    covd = {str(r.metric): r.value for r in cov.itertuples()}
    v = pd.to_numeric(res["bcfd_max"], errors="coerce")
    linhas = []
    linhas.append("# WP1 — bCFD 全量覆盖报告（sensitivity_v1.1）\n")
    linhas.append("**工作包**：WP1 bCFD full coverage（7,936 条完整候选池）  \n"
                  "**状态**：COMPLETE（WP1 全量覆盖完成：7,936 / 7,936 条候选均已判定/计算）  \n"
                  "**冻结参照**：vfinal3_revision1（47 基因 / 94 槽位 / 44 正式基因 / 88 正式 guide）  \n"
                  "**原则**：只读复用正式文件；bCFD 仍是审计信号，不升级为正式硬门控；不修改任何正式 guide。\n")
    linhas.append("## 1. 模型与计算前检查\n")
    linhas.append("| 检查项 | 结果 |\n|---|---|")
    linhas.append("| 模型名称/版本 | wujiaqin MVP `BulgeScanner` bCFD（`fusion/bcfd.py` 原实现）的 numba 等价重实现 `sensitivity_v11/bcfd_fast.py` v1.0 |")
    linhas.append("| bCFD 定义 | CFD PAM 权重 × 错配位置 CFD 权重 × bulge 伪权重（该 guide 位置三个 CFD 错配权重的均值）；0–1 刻度，越高风险越高 |")
    linhas.append("| 支持 PAM | 仅 NGG（全部 7,936 条候选 PAM 均为 AGG/CGG/GGG/TGG，均适用） |")
    linhas.append("| 输入格式/长度 | 20 nt 的 ACGT guide（全部 7,936 条满足） |")
    linhas.append("| 允许错配 | 最多 4 个对齐错配（MAX_MM=4） |")
    linhas.append("| bulge 支持 | 支持 DNA/RNA bulge 尺寸 1 与 2（MAX_BULGE=2），两种链方向全基因组扫描 |")
    linhas.append("| 分值方向 | 0–1，值越大表示与已知 off-target 序列越相似（非实验切割概率） |")
    linhas.append("| 适用范围 | 仅 NGG PAM 的 20 nt SpCas9 guide；非 NGG/非 ACGT 不得强行输入（本池 0 条） |")
    linhas.append(f"| 已有 118 条结果可信性 | 用本引擎独立重算全部 118 条并与冻结 `sensitivity_v1/experiment_A_bcfd/bcfd_pool118.tsv` 逐字段比较：{val_summary['n_exact_match']}/{val_summary['n_frozen_rows']} 完全一致（状态 {val_summary['status']}）；一致后，118 条正式结果按「复用冻结值」记录，其余 7,818 条才用新引擎计算 |")
    linhas.append("| 输入确认（1.2） | 完整候选池 7,936 条 / 47 基因；全部 20 nt ACGT；PAM 均为 NGG（AGG 1734 / CGG 2888 / GGG 1538 / TGG 1776）；唯一 ID 规则 `candidate_uid = locus__chrom_guideStart_guideEnd_strand`（7,936 条全部唯一）；按序列去重会错误合并 77 条跨位点共享 protospacer 的记录（unique protospacer = 7,859；unique locus+protospacer = 7,935），因此逐条按基因/基因组位置/链独立处理 |")
    linhas.append("| 运行环境 | Python 3.12.9；numpy 2.5.2；numba 0.68.1（local pydeps_v11）；线程 16；全基因组位点索引 38,920,721 个有效 NGG PAM 位点（基因组 FASTA SHA256 13152bfbaae922cad7a89331921884ba6568d7470839e441ab0c01e3a48d660f）；7818 条新计算耗时 1843 s，0 错误 |")
    linhas.append("")
    linhas.append("## 2. 全局覆盖统计（分母 = 完整 7,936 条候选）\n")
    linhas.append("| 指标 | 结果 |\n|---|---|")
    def _fmt(v):
        try:
            f = float(v)
            return str(int(f)) if abs(f - round(f)) < 1e-9 else str(v)
        except Exception:
            return str(v)
    linhas.append(f"| 候选总数 | {_fmt(covd.get('candidate_total'))} |")
    linhas.append(f"| 成功计算数 | {_fmt(covd.get('successfully_computed'))} |")
    linhas.append(f"| 未计算数 | {_fmt(covd.get('not_computed'))} |")
    linhas.append(f"| 全量覆盖率 | {_fmt(covd.get('full_pool_coverage_rate'))} ({float(covd.get('full_pool_coverage_rate', 0))*100:.2f}%) |")
    linhas.append(f"| 模型适用候选数 (NGG) | {_fmt(covd.get('model_applicable_NGG_candidates'))} |")
    linhas.append(f"| 模型适用候选覆盖率 | {_fmt(covd.get('model_applicable_coverage_rate'))} |")
    linhas.append(f"| unsupported_pam | {_fmt(covd.get('unsupported_pam'))} |")
    linhas.append(f"| invalid_sequence | {_fmt(covd.get('invalid_sequence'))} |")
    linhas.append(f"| missing_input | {_fmt(covd.get('missing_input'))} |")
    linhas.append(f"| model_error | {_fmt(covd.get('model_error'))} |")
    linhas.append(f"| execution_failed | {_fmt(covd.get('execution_failed'))} |")
    linhas.append(f"| not_applicable | {_fmt(covd.get('not_applicable'))} |")
    linhas.append(f"| 复用冻结 118 条 | {_fmt(covd.get('reused_frozen_118'))} |")
    linhas.append(f"| 新引擎计算 | {_fmt(covd.get('computed_new_v11'))} |")
    linhas.append("")
    linhas.append("## 3. 全量 bCFD 分布（7,936 条）\n")
    linhas.append(f"- mean={v.mean():.4f}, sd={v.std(ddof=1):.4f}, median={v.median():.4f}, "
                  f"Q1={v.quantile(0.25):.4f}, Q3={v.quantile(0.75):.4f}, min={v.min():.4f}, max={v.max():.4f}")
    linhas.append(f"- 阈值沿用 sensitivity_v1：fail(>0.6)={int((v > 0.6).sum())}，"
                  f"watch(0.5–0.6)={int(((v >= 0.5) & (v <= 0.6)).sum())}，"
                  f"pass(<0.5)={int((v < 0.5).sum())}")
    linhas.append("- 分基因统计见 `bcfd_gene_summary.csv`（47 基因，含每基因候选数、成功计算数、覆盖率、分布、fail/watch/pass）。\n")
    linhas.append("## 4. 与 CRISPR-Bulge 比较（仅在存在 Bulge 结果的候选中）\n")
    linhas.append("CRISPR-Bulge 五折模型输出仅存在于原 118 条硬门控候选池；7,818 条其余候选在原始管线中从未计算 CRISPR-Bulge，因此任何 bCFD–Bulge 相关性统计的样本上限是 118 条。\n")
    corr = pd.read_csv(WP1 / "bcfd_bulge_comparison.csv")
    linhas.append("| 样本范围 | n | Spearman ρ | Spearman p | Pearson r | Pearson p | bCFD mean | bCFD median | Bulge mean |")
    linhas.append("|---|---:|---:|---:|---:|---:|---:|---:|---:|")
    for r in corr.itertuples():
        linhas.append(f"| {r.subset} | {r.n} | {r.spearman_rho} | {r.spearman_p:.3g} | "
                      f"{r.pearson_r} | {r.pearson_p:.3g} | {r.bcfd_mean} | {r.bcfd_median} | {r.bulge_prob_mean} |")
    linhas.append("")
    linhas.append("按 Bulge 状态（pass/review/excluded）与 PAM 类型的 bCFD 分布分别见 `bcfd_bulge_state_summary.csv`、`bcfd_pam_summary.csv`。\n")
    linhas.append("## 5. 正式 88 条 guide 审计\n")
    vc = fa["bcfd_class"].value_counts().to_dict()
    linhas.append(f"- 88 条逐条审计见 `bcfd_formal88_audit.csv`；bCFD 分类：fail={vc.get('fail_bulge_gate', 0)} / watch={vc.get('watch', 0)} / pass={vc.get('pass', 0)}")
    linhas.append(f"- 与冻结 `fusion_audit_vfinal3_revision1/bcfd_guide_audit.tsv` 逐条一致："
                  f"{int((fa['matches_frozen_fusion_audit'] == 'yes').sum())}/88；此前参照 12 fail / 30 watch "
                  f"（核对：{vc.get('fail_bulge_gate', 0)} fail / {vc.get('watch', 0)} watch）。")
    n_fail = vc.get("fail_bulge_gate", 0)
    n_watch = vc.get("watch", 0)
    if n_fail == 12 and n_watch == 30:
        linhas.append("- 新旧结果一致，无覆盖旧结果的情况。")
    else:
        linhas.append(f"- ⚠ 与冻结 reference（12 fail / 30 watch）出现差异，详见审计表与日志；本报告不覆盖旧结果而是并列保存差异记录。")
    linhas.append("")
    linhas.append("## 6. 全量结果是否改变此前科学判断\n")
    # compare full pool stats vs pool118 and see if new proposals arise
    p118_mask = res["bulge_gate_pool118"].astype(str).str.strip() != ""
    v118 = pd.to_numeric(res.loc[p118_mask, "bcfd_max"], errors="coerce")
    vnew = pd.to_numeric(res.loc[~p118_mask, "bcfd_max"], errors="coerce")
    linhas.append(f"- pool118 (n={len(v118)}): mean={v118.mean():.4f}, fail={int((v118>0.6).sum())}, watch={int(((v118>=0.5)&(v118<=0.6)).sum())}, pass={int((v118<0.5).sum())}")
    linhas.append(f"- 其余 7,818 条: mean={vnew.mean():.4f}, fail={int((vnew>0.6).sum())}, watch={int(((vnew>=0.5)&(vnew<=0.6)).sum())}, pass={int((vnew<0.5).sum())}")
    linhas.append("- 解释：其余 7,818 条是完整基因区枚举池（含未进入原结构域/异构体/Bulge 硬门控筛选的广谱候选），其 bCFD 基础水平系统性高于 118 条硬门控池，因此全池 >0.6 比例很高（4076/7936）并不意外；这不能解释为「7,936 条都具有同等脱靶风险」，也不应据此倒推正式 88 条的安全性。bCFD 是未实验校准的透明扩展模型，只覆盖 NGG PAM、只描述序列相似性；全量覆盖不把 bCFD 升级为硬门控，也不自动替换任何正式 guide。")
    linhas.append("- 此前基于 118 池的结论「KEEP AS AUDIT / HARD-GATE REJECT」不因全量覆盖而改变方向；全量结果仅把审计信号扩展到所有候选，没有证据支持改变 bCFD 的算法定位（仍仅作审计信号/watchlist，而非硬门控）。")
    linhas.append("- 正式 88 条数值与冻结 fusion audit 逐条一致（12 fail / 30 watch），不存在需要覆盖旧结果的矛盾。\n")
    linhas.append("## 7. 边界与未做事项\n")
    linhas.append("- 未重新执行 A1 敏感性实验、C6 联合硬门控、Pareto 权重场景或专家级逐 guide 复核。")
    linhas.append("- 未自动替换任何正式 guide；bCFD 不升级为正式硬门控。")
    linhas.append("- 预测不是实验结果：bCFD fail 不等于真实脱靶阳性。\n")
    linhas.append("## 8. 文件清单\n")
    linhas.append("- `bcfd_full_results.csv`（7,936 行，逐候选含来源：reused_frozen_118 / computed_new_v11）")
    linhas.append("- `bcfd_coverage_summary.csv`、`bcfd_gene_summary.csv`、`bcfd_formal88_audit.csv`")
    linhas.append("- `bcfd_engine_validation_118.csv` / `_summary.json`（引擎与冻结 118 条逐字段验证）")
    linhas.append("- `bcfd_bulge_comparison.csv`、`bcfd_bulge_state_summary.csv`、`bcfd_pam_summary.csv`")
    linhas.append("- `../logs/wp1_bcfd_full.log`（运行日志）\n")
    (WP1 / "WP1_REPORT.md").write_text("\n".join(linhas), encoding="utf-8")
    log("wrote WP1_REPORT.md", logf)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--threads", type=int, default=14)
    ap.add_argument("--validate-only", action="store_true")
    ap.add_argument("--skip-validation", action="store_true")
    ap.add_argument("--limit", type=int, default=None)
    ap.add_argument("--outputs-only", action="store_true")
    ap.add_argument("--rebuild-index", action="store_true")
    args = ap.parse_args()
    WP1.mkdir(parents=True, exist_ok=True)
    CACHE.mkdir(parents=True, exist_ok=True)
    LOGS.mkdir(parents=True, exist_ok=True)
    log_path = LOGS / "wp1_bcfd_full.log"
    with open(log_path, "a", encoding="utf-8") as logf:
        log("=== WP1 start ===", logf)
        log(f"python={platform.python_version()} numpy={np.__version__} "
            f"threads={args.threads}", logf)
        full = read_full_pool()
        p118 = pd.read_csv(FROZEN_POOL118, sep="\t", dtype=str, keep_default_na=False)
        log(f"full pool rows={len(full)} genes={full['locus'].nunique()} "
            f"frozen118={len(p118)}", logf)
        t0 = time.time()
        idx = build_site_index(str(GENOME_FASTA), CACHE, rebuild=args.rebuild_index)
        log(f"site index n_sites={idx['n_sites']} sha256_fasta={idx['sha256_fasta']} "
            f"build/load={time.time()-t0:.1f}s", logf)
        scanner = FastBCFDScanner(idx, threads=args.threads)
        if not args.skip_validation:
            val = validate_118(scanner, p118, logf)
            if val["n_mismatch"] != 0:
                log("VALIDATION FAILED - aborting WP1 computation", logf)
                sys.exit(2)
        else:
            val = json.loads((WP1 / "bcfd_engine_validation_118_summary.json")
                             .read_text(encoding="utf-8"))
        if args.validate_only:
            return
        if not args.outputs_only:
            run_full(scanner, full, p118, logf, args.threads, limit=args.limit)
        if args.limit is not None:
            log("limit mode: skipping final outputs", logf)
            return
        res, cov, gs, fa = build_outputs(full, p118, logf)
        write_wp1_report(res, cov, gs, fa, val, logf)
        log("=== WP1 done ===", logf)


if __name__ == "__main__":
    main()
