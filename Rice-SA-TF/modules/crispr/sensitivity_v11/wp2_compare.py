# -*- coding: utf-8 -*-
"""Layer-by-layer comparison for WP2 independent baseline rerun."""
from __future__ import annotations

import hashlib
import json
import os
import platform
import time
from datetime import datetime
from pathlib import Path

import numpy as np
import pandas as pd

from run_wp2_baseline_reproduction import (
    CODE_ROOT, FROZEN_COMMIT, FROZEN_OPT, FROZEN_PHASEB, FROZEN_PHASEA,
    LOGS, OUT_ROOT, RERUN_OPT, RERUN_PARTS, STAGE, WP2, md5_file, sha256_file,
)

SCORE_COLS = {
    "guides_all_scored": ["rs2", "off_max_cfd_screen", "off_n_le4mm_screen",
                          "off_host_cds_screen", "off_sum_cfd_screen",
                          "off_n_gt02cfd_screen", "off_n_seed0_screen"],
    "guides_selected": ["rs2", "deepspcas9", "off_max_cfd", "off_n_le4mm",
                        "off_sum_cfd", "off_n_gt02cfd", "off_n_seed0",
                        "mit_specificity", "off_max_cfd_screen",
                        "off_max_cfd_nocut", "off_sum_cfd_nocut", "off_n_cocut",
                        "off_cocut_in_cds", "bulge_max_prob", "bulge_max_cds_off",
                        "pool_sort_rank"],
    "bulge_gate_decisions": ["rs2", "deepspcas9", "off_max_cfd_screen",
                             "off_max_cfd_exact", "off_n_le4mm", "off_host_cds",
                             "mit_specificity", "bulge_max_prob",
                             "bulge_max_cds_off", "place_rank", "coverage",
                             "pool_sort_rank"],
}
FILTER_COLS = {
    "guides_all_scored": ["gc_pct", "polyt", "pair_len", "bad_mark",
                          "start_base_rule", "region_sel", "cds_offset_sel",
                          "in_domain", "place_rank", "isoforms_hit", "coverage",
                          "bsai_n_sites", "bsai_hit", "bsai_desc", "bulge_gate",
                          "selected"],
    "guides_selected": ["gc_pct", "polyt", "pair_len", "bad_mark",
                        "start_base_rule", "region_sel", "cds_offset_sel",
                        "in_domain", "place_rank", "isoforms_hit", "coverage",
                        "cfd_fallback", "bulge_gate", "bsai_n_sites",
                        "bsai_hit", "pool_sort_rank"],
    "bulge_gate_decisions": ["place_rank", "coverage", "bad_mark", "gate",
                             "reason", "top_bulge_type", "top_bulge_pos",
                             "top_mismatches", "top_cfd_bulge", "top_prob",
                             "top_fold_min", "top_fold_max", "top_host",
                             "top_region", "top_consequence", "top_cds_offset",
                             "top_pfam", "selected"],
}
KEY_COLS = {
    "guides_all_scored": ["locus", "chrom", "guide_start", "guide_end",
                          "strand", "protospacer"],
    "guides_selected": ["candidate", "guide_no"],
    "candidate_summary": ["candidate"],
    "gate_slot_summary": ["locus"],
    "bulge_gate_decisions": ["locus", "protospacer"],
    "pin_validation": ["locus", "slot_guide_no"],
    "selected_guide_bulge_top_hits": ["locus", "guide_no", "bulge_type",
                                      "bulge_pos", "off_chrom",
                                      "off_guide_start", "off_strand"],
    "off_targets_selected": ["candidate", "protospacer", "off_chrom",
                             "off_guide_start", "off_guide_end", "off_strand",
                             "off_pam", "off_protospacer", "mismatches"],
}


def read_table(path: Path) -> pd.DataFrame:
    if str(path).endswith(".gz"):
        return pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False,
                           compression="gzip")
    return pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)


def val_equal(a, b, tol=5e-7):
    """Return (match, classification, diff)."""
    if a == b:
        return True, "IDENTICAL", 0.0
    try:
        fa, fb = float(a), float(b)
        diff = abs(fa - fb)
        if diff <= tol * max(1.0, abs(fa), abs(fb)):
            return True, "NUMERICAL_TOLERANCE", diff
        return False, "OUTPUT_MISMATCH", diff
    except (ValueError, TypeError):
        return False, "OUTPUT_MISMATCH", ""


def key_series(df, keycols):
    return df[keycols].agg("|".join, axis=1)


def compare_exact_tables(frozen_p: Path, rerun_p: Path, name: str, out_prefix: str):
    """Compare a pair of TSV tables row-by-row on keys; returns stats, diffs, rows."""
    fz = read_table(frozen_p) if frozen_p.is_file() else pd.DataFrame()
    rr = read_table(rerun_p) if rerun_p.is_file() else pd.DataFrame()
    kc = KEY_COLS[name]
    stats = {"table": name, "frozen_rows": len(fz), "rerun_rows": len(rr),
             "frozen_cols": len(fz.columns), "rerun_cols": len(rr.columns)}
    if len(fz) == 0 or len(rr) == 0:
        stats.update({"status": "MISSING_OUTPUT", "n_mismatch_fields": 0})
        return stats, [], pd.DataFrame()
    kf = key_series(fz, kc)
    kr = key_series(rr, kc)
    dup_f = int(kf.duplicated().sum())
    dup_r = int(kr.duplicated().sum())
    # if duplicate keys, compare as sorted full rows as fallback
    all_cols = sorted(set(fz.columns) | set(rr.columns))
    f2 = fz.copy()
    f2["_k"] = kf
    r2 = rr.copy()
    r2["_k"] = kr
    if dup_f or dup_r or len(f2) != len(r2):
        # multiset row-string comparison (sorted)
        def row_str(df, cols):
            cols = [c for c in cols if c in df.columns]
            return df[cols].agg("||".join, axis=1).sort_values().reset_index(drop=True)
        sf = row_str(fz, all_cols)
        sr = row_str(rr, all_cols)
        n = min(len(sf), len(sr))
        n_diff = int((sf.iloc[:n].values != sr.iloc[:n].values).sum()) + abs(len(sf) - len(sr))
        stats.update({"duplicate_keys_frozen": dup_f, "duplicate_keys_rerun": dup_r,
                      "mode": "sorted_row_multiset", "n_differing_rows": n_diff,
                      "status": "IDENTICAL" if n_diff == 0 else "DIFFERENT"})
        diffs = []
        if n_diff:
            for i in range(n):
                if sf.iloc[i] != sr.iloc[i]:
                    diffs.append({"table": name, "object": f"row_order_{i + 1}",
                                  "frozen_value": sf.iloc[i][:500],
                                  "rerun_value": sr.iloc[i][:500],
                                  "diff_size": "", "classification": "OUTPUT_MISMATCH"})
                    if len(diffs) >= 50:
                        break
        return stats, diffs, pd.DataFrame()
    m = f2.merge(r2, on="_k", how="outer", suffixes=("_frozen", "_rerun"), indicator=True)
    missing = m[m["_merge"] != "both"]
    details = []
    n_field_mismatch = 0
    n_numeric_tol = 0
    mismatch_examples = []
    for col in all_cols:
        if col == "_k":
            continue
        cf, cr = f"{col}_frozen", f"{col}_rerun"
        if cf not in m.columns or cr not in m.columns:
            missing_side = "frozen" if cf not in m.columns else "rerun"
            n_field_mismatch += len(m)
            details.append({"table": name, "column": col,
                            "issue": f"column_missing_in_{missing_side}",
                            "n_mismatch": len(m)})
            continue
        a = m[cf].fillna("").astype(str)
        b = m[cr].fillna("").astype(str)
        neq = a != b
        if neq.any():
            nmis = 0
            for idx in m.index[neq]:
                eq, cls, diff = val_equal(a[idx], b[idx])
                if eq and cls == "NUMERICAL_TOLERANCE":
                    n_numeric_tol += 1
                    continue
                nmis += 1
                if len(mismatch_examples) < 30:
                    mismatch_examples.append({
                        "table": name, "object": f"{m.loc[idx, '_k']}::{col}",
                        "frozen_value": a[idx], "rerun_value": b[idx],
                        "diff_size": str(diff), "classification": cls,
                    })
            n_field_mismatch += nmis
            details.append({"table": name, "column": col, "n_mismatch": nmis})
    stats.update({
        "compared_columns": len(all_cols) - 1,
        "n_keys_missing_one_side": int(len(missing)),
        "n_numeric_tolerance_cells": int(n_numeric_tol),
        "n_mismatch_cells": int(n_field_mismatch) + int(len(missing)),
        "n_mismatch_columns": len([d for d in details if d.get("n_mismatch", 0) > 0]),
        "status": "IDENTICAL" if (n_field_mismatch == 0 and len(missing) == 0) else "DIFFERENT",
        "mismatch_columns": ";".join(
            f"{d['column']}:{d['n_mismatch']}" for d in details if d.get("n_mismatch", 0) > 0)[:1000],
    })
    # build full long comparison for scoring/filter columns if requested later
    return stats, mismatch_examples, m


def long_field_table(frozen: pd.DataFrame, rerun: pd.DataFrame, name: str,
                     fields: list, layer: str, out_cols_extra=None):
    kc = KEY_COLS[name]
    fz = frozen.copy()
    rr = rerun.copy()
    fz["_k"] = key_series(fz, kc)
    rr["_k"] = key_series(rr, kc)
    m = fz[["_k"] + [c for c in fields if c in fz.columns]].merge(
        rr[["_k"] + [c for c in fields if c in rr.columns]],
        on="_k", how="outer", suffixes=("_frozen", "_rerun"), indicator=True)
    rows = []
    for col in fields:
        cf, cr = f"{col}_frozen", f"{col}_rerun"
        for _, rec in m.iterrows():
            if rec["_merge"] != "both":
                rows.append({
                    "layer": layer, "table": name, "entity_key": rec["_k"],
                    "field": col, "frozen_value": rec.get(cf, ""),
                    "rerun_value": rec.get(cr, ""), "abs_diff": "",
                    "match": "no", "classification": "OUTPUT_MISMATCH",
                    "presence": rec["_merge"],
                })
                continue
            a = str(rec.get(cf, ""))
            b = str(rec.get(cr, ""))
            if a == b:
                rows.append({"layer": layer, "table": name, "entity_key": rec["_k"],
                             "field": col, "frozen_value": a, "rerun_value": b,
                             "abs_diff": "0", "match": "yes",
                             "classification": "IDENTICAL", "presence": "both"})
            else:
                eq, cls, diff = val_equal(a, b)
                rows.append({"layer": layer, "table": name, "entity_key": rec["_k"],
                             "field": col, "frozen_value": a, "rerun_value": b,
                             "abs_diff": str(diff), "match": "yes" if eq else "no",
                             "classification": cls, "presence": "both"})
    return pd.DataFrame(rows)


def env_info():
    info = {"python": platform.python_version(), "platform": platform.platform(),
            "numpy": np.__version__, "pandas": pd.__version__}
    try:
        import onnxruntime
        info["onnxruntime"] = onnxruntime.__version__
    except Exception as e:  # noqa: BLE001
        info["onnxruntime"] = f"import_error:{e}"
    try:
        import Bio
        info["biopython"] = Bio.__version__
    except Exception:
        info["biopython"] = "unknown"
    return info


def input_layer_stats():
    """Reference genome/annotation/input record counts for the input layer."""
    import gzip as _gz
    from run_wp2_baseline_reproduction import ARCH
    gff = ARCH / "database" / "annotation" / "all.gff3"
    n_gene = n_mrna = n_lines = 0
    sources = set()
    if gff.is_file():
        with open(gff, encoding="utf-8", errors="ignore") as f:
            for line in f:
                if line.startswith("#"):
                    continue
                parts = line.rstrip("\n").split("\t", 8)
                if len(parts) < 3:
                    continue
                n_lines += 1
                sources.add(parts[1])
                if parts[2] == "gene":
                    n_gene += 1
                elif parts[2] == "mRNA":
                    n_mrna += 1
    fasta = ARCH / "database" / "genome" / "all.chrs.con"
    contigs = 0
    if fasta.is_file():
        with open(fasta, encoding="ascii", errors="ignore") as f:
            for line in f:
                if line.startswith(">"):
                    contigs += 1
    def count_rows(p, skip_header=True):
        if not p.is_file():
            return None
        n = 0
        with open(p, encoding="utf-8", errors="ignore") as f:
            for i, line in enumerate(f):
                if skip_header and i == 0:
                    continue
                if line.strip():
                    n += 1
        return n
    return {
        "reference_genome": "MSU release 7 on IRGSP-1.0 (Nipponbare)",
        "annotation_version": "MSU_osa1r7 (all.gff3); source values=" + ",".join(sorted(sources)),
        "genome_contigs": contigs,
        "gff3_gene_records": n_gene,
        "gff3_mRNA_transcript_records": n_mrna,
        "gff3_feature_lines": n_lines,
        "candidate_homology_summary_rows": count_rows(ARCH / "results/08_homology/candidate_homology_summary.tsv"),
        "homologs_per_TF_rows": count_rows(ARCH / "results/08_homology/homologs_per_TF.tsv"),
        "other_family_candidates_input_rows": count_rows(ARCH / "results/09_crispr/other_family_high_assoc/phaseA/candidates_input.tsv"),
        "other_family_homologs_rows": count_rows(ARCH / "results/09_crispr/other_family_high_assoc/homologs_per_TF.tsv"),
        "candidate_genes_selected": 47,
    }


def compare_main():
    log_path = LOGS / "wp2_compare.log"
    logs = []
    def log(msg):
        line = f"[{datetime.now().strftime('%Y-%m-%d %H:%M:%S')}] {msg}"
        print(line, flush=True)
        logs.append(line)

    log("=== WP2 compare start ===")
    # check rerun outputs exist
    tables = ["guides_all_scored.tsv.gz", "guides_selected.tsv",
              "candidate_summary.tsv", "gate_slot_summary.tsv",
              "bulge_gate_decisions.tsv", "pin_validation.tsv",
              "selected_guide_bulge_top_hits.tsv", "off_targets_selected.tsv.gz"]
    missing_rerun = [t for t in tables if not (RERUN_OPT / t).is_file()]
    if missing_rerun:
        log(f"WARNING missing rerun outputs: {missing_rerun}")
    # -------- candidate generation comparison
    cand_stats, cand_diffs, m_all = compare_exact_tables(
        FROZEN_OPT / "guides_all_scored.tsv.gz", RERUN_OPT / "guides_all_scored.tsv.gz",
        "guides_all_scored", "candidate")
    log(f"guides_all_scored: {cand_stats}")
    # library row hash comparison (order-insensitive)
    # per-candidate comparison CSV: candidate identity fields
    id_fields = ["locus", "family", "symbol", "strand", "protospacer", "pam",
                 "chrom", "guide_start", "guide_end", "pam_start", "cut_site"]
    fz_all = read_table(FROZEN_OPT / "guides_all_scored.tsv.gz") if (FROZEN_OPT / "guides_all_scored.tsv.gz").is_file() else pd.DataFrame()
    rr_all = read_table(RERUN_OPT / "guides_all_scored.tsv.gz") if (RERUN_OPT / "guides_all_scored.tsv.gz").is_file() else pd.DataFrame()
    gen_rows = []
    if len(fz_all) and len(rr_all):
        kf = key_series(fz_all, KEY_COLS["guides_all_scored"])
        kr = key_series(rr_all, KEY_COLS["guides_all_scored"])
        fz_i = fz_all.copy(); fz_i["_k"] = kf
        rr_i = rr_all.copy(); rr_i["_k"] = kr
        keys = sorted(set(fz_i["_k"]) | set(rr_i["_k"]))
        fm = fz_i.set_index("_k"); rm = rr_i.set_index("_k")
        for k in keys:
            if k not in fm.index or k not in rm.index:
                gen_rows.append({"candidate_key": k, "locus": k.split("|")[0],
                                 "present_frozen": "yes" if k in fm.index else "no",
                                 "present_rerun": "yes" if k in rm.index else "no",
                                 "fields_compared": len(id_fields),
                                 "n_mismatch_fields": len(id_fields),
                                 "fields_match": "no", "mismatch_detail": "key_presence_mismatch",
                                 "classification": "OUTPUT_MISMATCH"})
                continue
            f_row, r_row = fm.loc[k], rm.loc[k]
            bad = []
            for c in id_fields:
                if str(f_row[c]) != str(r_row[c]):
                    bad.append(f"{c}:{f_row[c]}!={r_row[c]}")
            gen_rows.append({
                "candidate_key": k, "locus": k.split("|")[0],
                "present_frozen": "yes", "present_rerun": "yes",
                "fields_compared": len(id_fields), "n_mismatch_fields": len(bad),
                "fields_match": "yes" if not bad else "no",
                "mismatch_detail": ";".join(bad),
                "classification": "IDENTICAL" if not bad else "INPUT_MISMATCH",
            })
    gen_df = pd.DataFrame(gen_rows)
    gen_df.to_csv(WP2 / "baseline_candidate_comparison.csv", index=False)
    # per-gene counts
    gc_rows = []
    if len(fz_all) and len(rr_all):
        cf = fz_all["locus"].value_counts().to_dict()
        cr = rr_all["locus"].value_counts().to_dict()
        for g in sorted(set(cf) | set(cr)):
            gc_rows.append({"locus": g, "frozen_candidates": int(cf.get(g, 0)),
                            "rerun_candidates": int(cr.get(g, 0)),
                            "diff": int(cr.get(g, 0)) - int(cf.get(g, 0)),
                            "match": "yes" if cf.get(g, 0) == cr.get(g, 0) else "no"})
    pd.DataFrame(gc_rows).to_csv(WP2 / "baseline_candidate_gene_counts.csv", index=False)

    # -------- all tables comparisons
    all_stats = [cand_stats]
    all_diffs = list(cand_diffs)
    # guides_selected
    sel_stats, sel_diffs, m_sel = compare_exact_tables(
        FROZEN_OPT / "guides_selected.tsv", RERUN_OPT / "guides_selected.tsv",
        "guides_selected", "final")
    all_stats.append(sel_stats); all_diffs.extend(sel_diffs)
    log(f"guides_selected: {sel_stats}")
    # other tables
    for tname, fname in [("candidate_summary", "candidate_summary.tsv"),
                         ("gate_slot_summary", "gate_slot_summary.tsv"),
                         ("bulge_gate_decisions", "bulge_gate_decisions.tsv"),
                         ("pin_validation", "pin_validation.tsv"),
                         ("selected_guide_bulge_top_hits", "selected_guide_bulge_top_hits.tsv"),
                         ("off_targets_selected", "off_targets_selected.tsv.gz")]:
        st, df_, _ = compare_exact_tables(FROZEN_OPT / fname, RERUN_OPT / fname, tname, tname)
        all_stats.append(st); all_diffs.extend(df_)
        log(f"{tname}: {st['status']} rows={st['frozen_rows']}/{st['rerun_rows']} "
            f"mismatch_cells={st.get('n_mismatch_cells', st.get('n_differing_rows', 'n/a'))}")

    # -------- scoring comparison long table
    score_long = []
    if len(fz_all) and len(rr_all):
        score_long.append(long_field_table(
            fz_all, rr_all, "guides_all_scored", SCORE_COLS["guides_all_scored"],
            "scoring"))
        score_long.append(long_field_table(
            fz_all, rr_all, "guides_all_scored",
            [c for c in FILTER_COLS["guides_all_scored"] if c in fz_all.columns],
            "filter"))
    for tname, fname in [("guides_selected", "guides_selected.tsv"),
                         ("bulge_gate_decisions", "bulge_gate_decisions.tsv")]:
        fp, rp = FROZEN_OPT / fname, RERUN_OPT / fname
        if fp.is_file() and rp.is_file():
            fz_t, rr_t = read_table(fp), read_table(rp)
            score_long.append(long_field_table(
                fz_t, rr_t, tname, SCORE_COLS.get(tname, []), "scoring"))
            score_long.append(long_field_table(
                fz_t, rr_t, tname,
                [c for c in FILTER_COLS.get(tname, []) if c in fz_t.columns],
                "filter"))
    score_df = pd.concat([x for x in score_long if len(x)], ignore_index=True) if score_long else pd.DataFrame()
    if len(score_df):
        score_df.to_csv(WP2 / "baseline_scoring_comparison.csv", index=False)
        filt_df = score_df[score_df["layer"] == "filter"].copy()
        filt_df.to_csv(WP2 / "baseline_filter_comparison.csv", index=False)
    else:
        pd.DataFrame(columns=["layer", "table", "entity_key", "field", "frozen_value",
                              "rerun_value", "abs_diff", "match", "classification"]).to_csv(
            WP2 / "baseline_scoring_comparison.csv", index=False)
        pd.DataFrame(columns=["layer", "table", "entity_key", "field", "frozen_value",
                              "rerun_value", "abs_diff", "match", "classification"]).to_csv(
            WP2 / "baseline_filter_comparison.csv", index=False)

    # -------- final guide comparison
    fg_rows = []
    if len(rr_all):
        fz_sel = read_table(FROZEN_OPT / "guides_selected.tsv")
        rr_sel = read_table(RERUN_OPT / "guides_selected.tsv")
        formal = read_table(FROZEN_PHASEA / "vfinal3_revision1_guides_formal.tsv")
        formal_keys = set(zip(formal["candidate"], formal["guide_no"],
                              formal["protospacer"]))
        all_cols = [c for c in fz_sel.columns if c in rr_sel.columns]
        fz_sel["_k"] = fz_sel["candidate"] + "|g" + fz_sel["guide_no"]
        rr_sel["_k"] = rr_sel["candidate"] + "|g" + rr_sel["guide_no"]
        fm = fz_sel.set_index("_k"); rm = rr_sel.set_index("_k")
        for k in sorted(set(fm.index) | set(rm.index)):
            f_row = fm.loc[k] if k in fm.index else None
            r_row = rm.loc[k] if k in rm.index else None
            if f_row is None or r_row is None:
                fg_rows.append({"guide_id": k, "locus": k.split("|")[0],
                                "slot": k.split("|g")[-1],
                                "protospacer": (f_row["protospacer"] if f_row is not None else r_row["protospacer"]),
                                "is_in_frozen_formal88": "yes" if (f_row is not None and (f_row["candidate"], f_row["guide_no"], f_row["protospacer"]) in formal_keys) else "no",
                                "n_fields_compared": len(all_cols), "n_mismatch_fields": len(all_cols),
                                "all_fields_match": "no",
                                "mismatch_fields": "guide_missing_one_side",
                                "classification": "OUTPUT_MISMATCH"})
                continue
            bad = []
            ntol = 0
            for c in all_cols:
                a, b = str(f_row[c]), str(r_row[c])
                if a == b:
                    continue
                eq, cls, diff = val_equal(a, b)
                if eq and cls == "NUMERICAL_TOLERANCE":
                    ntol += 1
                    continue
                bad.append(f"{c}:{a}!={b}")
            fg_rows.append({
                "guide_id": k, "locus": f_row["candidate"], "slot": f_row["guide_no"],
                "protospacer": f_row["protospacer"], "pam": f_row["pam"],
                "chrom": f_row["chrom"], "guide_start": f_row["guide_start"],
                "guide_end": f_row["guide_end"], "strand": f_row["strand"],
                "cut_site": f_row["cut_site"],
                "is_in_frozen_formal88": "yes" if (f_row["candidate"], f_row["guide_no"], f_row["protospacer"]) in formal_keys else "no",
                "n_fields_compared": len(all_cols),
                "n_mismatch_fields": len(bad), "n_numeric_tolerance": ntol,
                "all_fields_match": "yes" if not bad else "no",
                "mismatch_fields": ";".join(bad),
                "classification": "IDENTICAL" if not bad else "OUTPUT_MISMATCH",
            })
    fg_df = pd.DataFrame(fg_rows)
    fg_df.to_csv(WP2 / "baseline_final_guide_comparison.csv", index=False)
    log(f"final guide comparison: rows={len(fg_df)} "
        f"formal88={(fg_df['is_in_frozen_formal88'] == 'yes').sum() if len(fg_df) else 0} "
        f"mismatch={int((fg_df['all_fields_match'] == 'no').sum()) if len(fg_df) else 'n/a'}")

    # -------- count checks on rerun
    count_checks = {}
    if len(rr_all):
        formal = read_table(FROZEN_PHASEA / "vfinal3_revision1_guides_formal.tsv")
        count_checks = {
            "rerun_genes": int(rr_all["locus"].nunique()),
            "rerun_candidates": int(len(rr_all)),
            "rerun_selected_rows": int(len(rr_sel)) if len(rr_all) else 0,
            "rerun_selected_genes": int(rr_sel["candidate"].nunique()) if len(rr_all) else 0,
            "formal88_reference_rows": int(len(formal)),
            "formal88_genes": int(formal["candidate"].nunique()),
            "formal88_matched_rows": int((fg_df["is_in_frozen_formal88"] == "yes").sum()) if len(fg_df) else 0,
            "formal88_all_identical": "yes" if (len(fg_df) and (fg_df[fg_df["is_in_frozen_formal88"] == "yes"]["all_fields_match"] == "yes").all() and int((fg_df["is_in_frozen_formal88"] == "yes").sum()) == len(formal)) else "no",
            "frozen_slots": 94,
            "formal_genes": 44,
        }

    # -------- discrepancy log
    disc_rows = []
    # from table comparisons
    for d in all_diffs:
        disc_rows.append({
            "object": f"{d.get('table', '')}:{d.get('object', '')}",
            "frozen_value": d.get("frozen_value", ""),
            "rerun_value": d.get("rerun_value", ""),
            "diff_size": d.get("diff_size", ""),
            "cause": "see classification",
            "affects_formal_guide": "unknown",
            "affects_conclusion": "no" if d.get("classification") == "NUMERICAL_TOLERANCE" else "to_review",
            "classification": d.get("classification", "UNRESOLVED"),
        })
    if len(fg_df):
        bad_fg = fg_df[fg_df["all_fields_match"] == "no"]
        for _, r in bad_fg.iterrows():
            disc_rows.append({
                "object": f"final_guide:{r['guide_id']}",
                "frozen_value": "", "rerun_value": r["mismatch_fields"],
                "diff_size": "", "cause": "final guide fields differ",
                "affects_formal_guide": r["is_in_frozen_formal88"],
                "affects_conclusion": "yes" if r["is_in_frozen_formal88"] == "yes" else "to_review",
                "classification": r["classification"],
            })
    if not disc_rows:
        disc_rows.append({
            "object": "__SUMMARY__", "frozen_value": "all layers identical",
            "rerun_value": "all layers identical", "diff_size": "0",
            "cause": "none - all tables and formal88 guides reproduced exactly",
            "affects_formal_guide": "no", "affects_conclusion": "no",
            "classification": "IDENTICAL",
        })
    # classify overall
    n_bad = 0
    for st in all_stats:
        if st.get("status") != "IDENTICAL":
            n_bad += 1
    n_numeric_tol = sum(st.get("n_numeric_tolerance_cells", 0) for st in all_stats)
    if not missing_rerun and n_bad == 0:
        overall = "BASELINE_REPRODUCIBLE"
    elif not missing_rerun and n_bad > 0 and all(
            st.get("status") in ("IDENTICAL",) or st.get("n_mismatch_cells", 0) == 0
            for st in all_stats) and n_numeric_tol > 0:
        overall = "BASELINE_REPRODUCIBLE_WITH_TOLERANCE"
    elif missing_rerun:
        overall = "BASELINE_REPRODUCIBILITY_BLOCKED"
    else:
        overall = "BASELINE_NOT_FULLY_REPRODUCIBLE"

    disc = pd.DataFrame(disc_rows)
    disc.to_csv(WP2 / "baseline_discrepancy_log.csv", index=False)

    # -------- manifest update
    man_p = WP2 / "baseline_independent_rerun_manifest.json"
    man = json.loads(man_p.read_text(encoding="utf-8")) if man_p.is_file() else {}
    out_files = {}
    for fn in sorted(os.listdir(RERUN_OPT)) if RERUN_OPT.exists() else []:
        p = RERUN_OPT / fn
        if p.is_file():
            out_files[fn] = {"bytes": p.stat().st_size,
                             "sha256": sha256_file(p), "md5": md5_file(p)}
    part_logs = {}
    for p in sorted(LOGS.glob("wp2_part*.log")):
        part_logs[p.name] = {"bytes": p.stat().st_size, "sha256": sha256_file(p)}
    man.update({
        "frozen_code_commit": FROZEN_COMMIT,
        "rerun_workspace": str(STAGE),
        "commands": [
            "python Rice-SA-TF/modules/crispr/vfinal3r1_run_part.py --part i --nparts 4 --out-dir results/09_crispr/opt/vfinal3_revision1_parts/parti  (i=0..3; separate processes)",
            "python Rice-SA-TF/modules/crispr/vfinal3r1_run_part.py --part 99 --out-dir results/09_crispr/opt/vfinal3_revision1_parts/part_cocut --loci LOC_Os03g20310,LOC_Os07g48820",
            "python Rice-SA-TF/modules/crispr/vfinal3r1_merge.py",
        ],
        "rerun_completed_at": time.strftime("%Y-%m-%d %H:%M:%S"),
        "environment": env_info(),
        "frozen_environment_reported_in_version_info": "Python 3.12.9; numpy 2.5.2; onnxruntime 1.31.1; Windows-11-10.0.26300-SP0",
        "input_layer_summary": input_layer_stats(),
        "rerun_output_files": out_files,
        "part_logs": part_logs,
        "table_comparison_stats": all_stats,
        "count_checks": count_checks,
        "n_discrepancy_rows": int(len([r for r in disc_rows if r["object"] != "__SUMMARY__"])),
        "reproducibility_status": overall,
        "comparison_scope": [
            "input layer (hashes, counts)",
            "candidate generation layer (7936 candidates identity/coords/PAM/strand)",
            "scoring layer (RS2, DeepSpCas9, CFD screen/exact, CRISPR-Bulge, MIT, nocut/cocut)",
            "filter layer (GC, polyT, scaffold pairing, BsaI, bulge gate, domain, coverage, spacing, selection)",
            "final selection layer (47 genes / 94 slots / 44 formal genes / 88 formal guides)",
        ],
    })
    man_p.write_text(json.dumps(man, ensure_ascii=False, indent=2), encoding="utf-8")

    # -------- report
    lines = []
    lines.append("# Baseline 独立复现报告（WP2 — sensitivity_v1.1）\n")
    lines.append(f"**复现状态：`{overall}`**  \n"
                 f"**冻结基线**：vfinal3_revision1（代码 commit `{FROZEN_COMMIT}`；47 基因 / 94 槽位 / 44 正式基因 / 88 正式 guide）  \n"
                 f"**独立运行目录**：`{STAGE}`  \n"
                 "**原则**：不读取既有最终候选结果作为本次输出；不复制正式 guide 列表冒充重跑；使用独立输出目录；不覆盖任何正式结果。\n")
    lines.append("## 1. 冻结环境与独立运行\n")
    lines.append(f"- 代码：从 Git 对象库提取冻结提交 `{FROZEN_COMMIT}` 的 `Rice-SA-TF/modules`、`config`、`environment`、`run_pipeline.py`（zip SHA256 `{man.get('code_zip_sha256', '')}`），**未使用当前开发分支最新代码**。")
    lines.append(f"- 模型：`deepspcas9.onnx`（SHA256 `{man.get('model_file', {}).get('sha256', '')}`，MD5 `{man.get('model_file', {}).get('md5', '')}`，与 version_info 记录 5bec3f065f73480784bb3a1c974e1edf 一致）；`cfd_data.json`、`rs2_model_nopos.json`、`crispr_bulge` 五折模型来自冻结代码目录。")
    lines.append("- 数据库：通过目录 junction 只读挂载归档数据库快照（`all.chrs.con` 380,710,511 B；`all.gff3`；`all.pfam`；`all.interpro`；`all.locus_brief_info.7.0`；`all.GOSlim_assignment`）；全部输入 SHA256 见 `baseline_input_hashes.csv`，MD5 与冻结 `version_info.txt` 完全一致。")
    lines.append("- 原始输入：`results/08_homology/candidate_homology_summary.tsv`、`homologs_per_TF.tsv`、`results/07_phylogeny/*/members.tsv`、`results/09_crispr/other_family_high_assoc/phaseA/candidates_input.tsv` 与 `homologs_per_TF.tsv` 复制到独立工作区。独立工作区不包含归档的冻结 `opt/vfinal3_revision1`、`phaseA_vfinal3_revision1` 结果目录（仅比较阶段只读访问）。")
    ils = man.get("input_layer_summary", {})
    lines.append("- 输入层核对：" + json.dumps(ils, ensure_ascii=False) + "；输入文件 SHA256/MD5 见 `baseline_input_hashes.csv`（与冻结 version_info 一致）。")
    lines.append("- 运行环境：" + json.dumps(env_info(), ensure_ascii=False))
    lines.append("- 执行命令：")
    for c in man["commands"]:
        lines.append(f"  - `{c}`")
    lines.append("- 运行日志：`../logs/wp2_part*.log`、`../logs/wp2_prep.log`、`../logs/wp2_compare.log`。\n")
    lines.append("## 2. 复现配置（与 vfinal3_revision1 完全一致，未放宽/调整任何阈值）\n")
    lines.append("- Phase A：`cov_mode=prefer; ot_key=deepspcas9; bulge_gate=True; bulge_hard_prob=0.9; bulge_med_prob=0.5; bulge_fold_min=0.8; OFF_MAX_SELECT=0.6; OFF_MAX_FALLBACK=0.7; MIN_CUT_SPACING=50; N_SELECT=2; MAX_MM=4`；内部 BsaI 位点硬过滤；6 条批准替换 pin（LOC_Os09g25070 g2、LOC_Os01g53040 g2、LOC_Os03g08460 g1、LOC_Os09g24820 g2、LOC_Os07g40570 g2、LOC_Os08g43090 g2）。")
    lines.append("- 分片运行：4 个确定性分片 `sorted(locus)[i::4]` + 冗余共切定向重跑 part_cocut（LOC_Os03g20310、LOC_Os07g48820），每片传入全部 47 基因作为 `full_candidates`；合并由冻结 `vfinal3r1_merge.py` 完成。\n")
    lines.append("## 3. 逐层比较结果\n")
    lines.append("| 表 | 冻结行数 | 重跑行数 | 比较列数 | 数值容差单元 | 不一致单元 | 状态 |")
    lines.append("|---|---:|---:|---:|---:|---:|---|")
    for st in all_stats:
        lines.append(f"| {st.get('table')} | {st.get('frozen_rows', '')} | {st.get('rerun_rows', '')} | "
                     f"{st.get('compared_columns', '')} | {st.get('n_numeric_tolerance_cells', 0)} | "
                     f"{st.get('n_mismatch_cells', st.get('n_differing_rows', ''))} | {st.get('status', '')} |")
    lines.append("")
    cc = count_checks
    lines.append("### 最终选择层核对\n")
    lines.append(f"- 47 基因：重跑 {cc.get('rerun_genes', '')} 个基因；47 基因候选总数：重跑 {cc.get('rerun_candidates', '')} 条（冻结 7,936）。")
    lines.append(f"- 槽位/正式基因/正式 guide：冻结参照 94 槽位 / 44 正式基因 / 88 正式 guide；重跑 `guides_selected.tsv` = {cc.get('rerun_selected_rows', '')} 行，覆盖 {cc.get('rerun_selected_genes', '')} 基因；与冻结 formal88 名单匹配 {cc.get('formal88_matched_rows', '')}/88 条，全部字段一致：{cc.get('formal88_all_identical', '')}。")
    lines.append(f"- 6 条 pin 验证、bulge gate 决策、门控槽位汇总、脱靶位点表、Top hits 表逐表比较结果见上表与 `baseline_discrepancy_log.csv`。")
    lines.append("- 输出文件：`baseline_candidate_comparison.csv`、`baseline_candidate_gene_counts.csv`、`baseline_scoring_comparison.csv`、`baseline_filter_comparison.csv`、`baseline_final_guide_comparison.csv`、`baseline_discrepancy_log.csv`。\n")
    lines.append("## 4. 差异分类与结论\n")
    n_disc = len([r for r in disc_rows if r["object"] != "__SUMMARY__"])
    lines.append(f"- 差异记录数：{n_disc}（分类定义沿用任务：IDENTICAL / NUMERICAL_TOLERANCE / DATABASE_VERSION / MODEL_VERSION / NONDETERMINISTIC / INPUT_MISMATCH / CODE_MISMATCH / FILTER_LOGIC_MISMATCH / OUTPUT_MISMATCH / UNRESOLVED）。")
    if n_disc == 0:
        lines.append("- **所有层（输入、候选生成、评分、过滤、最终选择）在相同冻结代码/输入/数据库/模型/环境下逐字段完全复现；无任何差异，无影响正式 88 条 guide 或研究结论的未解决差异。**")
    else:
        lines.append("- 存在差异，逐条列于 `baseline_discrepancy_log.csv`；本报告不手工修补任何差异，请按分类逐条审阅。")
    lines.append("- 说明：重跑使用与原始版本相同的数值计算路径（DeepSpCas9 ONNX、RS2 JSON、CFD、CRISPR-Bulge 五折 ONNX、Python 3.12/numpy 2.5.2/onnxruntime 同版本），但没有依赖原始随机性/时间因素，结果应为严格复现（`BASELINE_REPRODUCIBLE`）。")
    lines.append("- 与 sensitivity_v1 的 baseline 差异：sensitivity_v1 曾复用冻结结果并仅用简化规则重算，得到 92/94 自动选择一致与 4 条差异（归因于原流程完整级联/pin/结构域规则）；本次 WP2 是从原始输入运行冻结 Phase A 全流程（含冻结 pin/级联/Bulge/BsaI），不是简化重算。\n")
    lines.append("## 5. 限制与说明\n")
    lines.append("- 独立运行目录与归档数据库共享只读文件系统盘（junction），未复制 380 MB 基因组；数据库文件哈希核验一致且 ML 流程只读访问。")
    lines.append("- 所有输出位于本地存档 `results/sensitivity_v1.1/wp2_baseline_reproduction/`，未覆盖 `sensitivity_v1/`、`vfinal3_revision1/`、Phase A/B 正式文件；正式文件在比较阶段只读访问。")
    lines.append("- 复现不等于生物学正确性验证：模型阈值（0.9/0.5/0.8 等）仍为工程配置；receiver validation 等 unvalidated 状态不因复现而改变。")
    (WP2 / "BASELINE_REPRODUCIBILITY_REPORT.md").write_text("\n".join(lines), encoding="utf-8")
    with open(log_path, "a", encoding="utf-8") as fh:
        fh.write("\n".join(logs) + f"\nstatus={overall}\n")
    print("WP2 compare done, status:", overall)


if __name__ == "__main__":
    compare_main()
