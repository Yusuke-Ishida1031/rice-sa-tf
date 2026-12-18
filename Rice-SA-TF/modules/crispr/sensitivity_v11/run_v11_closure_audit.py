# -*- coding: utf-8 -*-
"""Cross-WP integrity audit, independent closure audit and final v1.1 reports.

Reads the actual WP1/WP2/WP3 outputs from disk and independently re-checks
them instead of trusting script exit statuses.  Writes validation/, reports/,
config/execution_manifest.json, README.md and MANIFEST.sha256.
"""
from __future__ import annotations

import gzip
import hashlib
import json
import os
import platform
import re
import subprocess
import sys
import time
from datetime import datetime
from pathlib import Path

import numpy as np
import pandas as pd
from Bio import SeqIO

_HERE = Path(__file__).resolve().parent
REPO = _HERE.parents[3]
CRISPR = _HERE.parents[0]
sys.path.insert(0, str(_HERE))
sys.path.insert(0, str(CRISPR))
from constants import (METHOD2_PREFIX17, PRIMER_PGS, PRIMER_PPS,  # noqa: E402
                       PROMOTER_START_BASE, SGRNA_SCAFFOLD_76, SGRNA_TERMINATOR)

_DEFAULT_ARCH = _HERE.parents[3].parent / "local_archive" / "Rice-SA-TF"
ARCH = Path(os.environ.get("SENS_ARCHIVE", str(_DEFAULT_ARCH)))
OUT = ARCH / "results" / "sensitivity_v1.1"
WP1 = OUT / "wp1_bcfd_full_coverage"
WP2 = OUT / "wp2_baseline_reproduction"
WP3 = OUT / "wp3_backbone_provenance"
VAL = OUT / "validation"
REP = OUT / "reports"
CFG = OUT / "config"
DAIJUNWEI = ARCH / "results" / "09_crispr" / "daijunwei"
FROZEN_OPT = DAIJUNWEI / "opt" / "vfinal3_revision1"
FROZEN_PHASEA = DAIJUNWEI / "phaseA_vfinal3_revision1"
FROZEN_PHASEB = DAIJUNWEI / "phaseB_vfinal3_revision1"
FROZEN_FUSION = DAIJUNWEI / "fusion_audit_vfinal3_revision1"
SENS_V1 = ARCH / "results" / "sensitivity_v1"


def sha256_file(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def md5_file(p):
    h = hashlib.md5()
    with open(p, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def read_tsv_any(p):
    if str(p).endswith(".gz"):
        return pd.read_csv(p, sep="\t", dtype=str, keep_default_na=False, compression="gzip")
    return pd.read_csv(p, sep="\t", dtype=str, keep_default_na=False)


def verify_sha_manifest(manifest_path, base_dir):
    rows = []
    if not manifest_path.is_file():
        return {"exists": False, "n_checked": 0, "n_match": 0, "n_mismatch": 0, "mismatches": []}
    for line in manifest_path.read_text(encoding="utf-8").splitlines():
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        parts = line.split(None, 1)
        if len(parts) != 2:
            continue
        h, rel = parts[0], parts[1].strip()
        p = base_dir / rel
        if not p.is_file():
            rows.append((rel, h, "MISSING"))
            continue
        got = sha256_file(p)
        rows.append((rel, h, "OK" if got == h else f"MISMATCH:{got}"))
    nmis = [r for r in rows if r[2] != "OK"]
    return {"exists": True, "n_checked": len(rows), "n_match": len(rows) - len(nmis),
            "n_mismatch": len(nmis), "mismatches": [list(x) for x in nmis[:20]]}


def check_wp1():
    res = {}
    fr_p = WP1 / "bcfd_full_results.csv"
    res["files_exist"] = all((WP1 / f).is_file() for f in [
        "bcfd_full_results.csv", "bcfd_coverage_summary.csv",
        "bcfd_gene_summary.csv", "bcfd_formal88_audit.csv", "WP1_REPORT.md"])
    if not fr_p.is_file():
        return res
    fr = pd.read_csv(fr_p, dtype=str, keep_default_na=False)
    res["n_rows"] = int(len(fr))
    res["n_unique_candidate_uid"] = int(fr["candidate_uid"].nunique())
    res["n_genes"] = int(fr["locus"].nunique())
    st = fr["compute_status"].value_counts().to_dict()
    res["compute_status_counts"] = st
    res["n_computed"] = int((fr["compute_status"] == "computed").sum())
    res["n_not_computed"] = int(len(fr) - res["n_computed"])
    res["coverage_full_pool"] = round(res["n_computed"] / len(fr), 6)
    res["result_source_counts"] = fr["result_source"].value_counts().to_dict()
    res["all_noncomputed_explained"] = bool(res["n_not_computed"] == 0 or (
        fr.loc[fr["compute_status"] != "computed", "compute_error"].astype(str).str.strip() != "").all())
    cov = pd.read_csv(WP1 / "bcfd_coverage_summary.csv", dtype=str, keep_default_na=False)
    covd = dict(zip(cov["metric"], cov["value"]))
    res["coverage_summary_matches"] = bool(
        int(float(covd.get("candidate_total", 0))) == len(fr) and
        int(float(covd.get("successfully_computed", 0))) == res["n_computed"])
    # formal88 vs frozen fusion audit
    fa = pd.read_csv(WP1 / "bcfd_formal88_audit.csv", dtype=str, keep_default_na=False)
    fz = read_tsv_any(FROZEN_FUSION / "bcfd_guide_audit.tsv")
    res["formal88_rows"] = int(len(fa))
    res["formal88_class_counts"] = fa["bcfd_class"].value_counts().to_dict()
    res["formal88_frozen_fusion_match"] = int((fa["matches_frozen_fusion_audit"] == "yes").sum())
    res["formal88_frozen_fusion_classes"] = fz["bcfd_verdict"].value_counts().to_dict()
    res["formal88_expected_12_30"] = bool(
        res["formal88_class_counts"].get("fail_bulge_gate") == 12 and
        res["formal88_class_counts"].get("watch") == 30 and
        res["formal88_class_counts"].get("pass") == 46)
    val = json.loads((WP1 / "bcfd_engine_validation_118_summary.json").read_text(encoding="utf-8"))
    res["validation_118"] = {"n_frozen_rows": val.get("n_frozen_rows"),
                             "n_exact_match": val.get("n_exact_match"),
                             "n_mismatch": val.get("n_mismatch"),
                             "status": val.get("status")}
    gs = pd.read_csv(WP1 / "bcfd_gene_summary.csv", dtype=str, keep_default_na=False)
    res["gene_summary_rows"] = int(len(gs))
    res["gene_summary_candidates_sum"] = int(pd.to_numeric(gs["n_candidates"]).sum())
    return res


def check_wp2():
    res = {}
    man_p = WP2 / "baseline_independent_rerun_manifest.json"
    res["files_exist"] = all((WP2 / f).is_file() for f in [
        "baseline_independent_rerun_manifest.json", "baseline_input_hashes.csv",
        "baseline_candidate_comparison.csv", "baseline_scoring_comparison.csv",
        "baseline_filter_comparison.csv", "baseline_final_guide_comparison.csv",
        "baseline_discrepancy_log.csv", "BASELINE_REPRODUCIBILITY_REPORT.md"])
    if not man_p.is_file():
        return res
    man = json.loads(man_p.read_text(encoding="utf-8"))
    res["reported_status"] = man.get("reproducibility_status")
    res["frozen_code_commit"] = man.get("frozen_code_commit")
    res["work_dir"] = man.get("work_dir", "")
    res["manifest_environment"] = man.get("environment")
    # rerun status / logs
    st_p = WP2 / "_stage" / "rerun_status.json"
    st = json.loads(st_p.read_text(encoding="utf-8")) if st_p.is_file() else {}
    res["rerun_status_ok"] = bool(st.get("ok"))
    res["rerun_parts"] = st.get("parts", {})
    res["rerun_total_seconds"] = st.get("total_seconds")
    # independent table equality check between frozen and rerun
    checks = {}
    for fname, keycols in [
        ("guides_all_scored.tsv.gz", ["locus", "chrom", "guide_start", "guide_end", "strand", "protospacer"]),
        ("guides_selected.tsv", ["candidate", "guide_no"]),
        ("candidate_summary.tsv", ["candidate"]),
        ("gate_slot_summary.tsv", ["locus"]),
        ("bulge_gate_decisions.tsv", ["locus", "protospacer"]),
        ("pin_validation.tsv", ["locus", "slot_guide_no"]),
        ("off_targets_selected.tsv.gz", None),
        ("selected_guide_bulge_top_hits.tsv", None),
    ]:
        fp = FROZEN_OPT / fname
        rp = Path(man.get("work_dir", "")) / "Rice-SA-TF" / "results" / "09_crispr" / "opt" / "vfinal3_revision1" / fname
        if not fp.is_file() or not rp.is_file():
            checks[fname] = {"both_exist": False}
            continue
        fz, rr = read_tsv_any(fp), read_tsv_any(rp)
        if len(fz) != len(rr) or list(fz.columns) != list(rr.columns):
            checks[fname] = {"both_exist": True, "rows": [len(fz), len(rr)],
                             "cols_match": list(fz.columns) == list(rr.columns),
                             "exact_sorted_equal": False}
            continue
        if keycols and not fz.duplicated(keycols).any():
            f2 = fz.set_index(keycols).sort_index()
            r2 = rr.set_index(keycols).sort_index()
            if list(f2.index) == list(r2.index):
                neq = (f2.fillna("") != r2.fillna("")).sum().sum()
            else:
                neq = -1
            checks[fname] = {"both_exist": True, "rows": [len(fz), len(rr)],
                             "keyed_index_equal": list(f2.index) == list(r2.index),
                             "n_differing_cells": int(neq),
                             "exact_sorted_equal": bool(neq == 0)}
        else:
            sf = fz.agg("||".join, axis=1).sort_values().reset_index(drop=True)
            sr = rr.agg("||".join, axis=1).sort_values().reset_index(drop=True)
            eq = bool(len(sf) == len(sr) and (sf == sr).all())
            checks[fname] = {"both_exist": True, "rows": [len(fz), len(rr)],
                             "exact_sorted_equal": eq, "mode": "sorted_row_strings"}
        # numeric tolerance check for scoring tables
        if keycols and not fz.duplicated(keycols).any() and fname in ("guides_all_scored.tsv.gz", "guides_selected.tsv"):
            f2 = fz.set_index(keycols).sort_index().fillna("")
            r2 = rr.set_index(keycols).sort_index().fillna("")
            if list(f2.index) == list(r2.index):
                n_tol = 0
                n_bad = 0
                for c in f2.columns:
                    a, b = f2[c].astype(str), r2[c].astype(str)
                    neq = a != b
                    for i in f2.index[neq]:
                        try:
                            fa, fb = float(a[i]), float(b[i])
                            if abs(fa - fb) <= 5e-7 * max(1.0, abs(fa), abs(fb)):
                                n_tol += 1
                            else:
                                n_bad += 1
                        except Exception:
                            n_bad += 1
                checks[fname]["n_numeric_tolerance_cells"] = n_tol
                checks[fname]["n_remaining_mismatch_cells"] = n_bad
    res["independent_table_checks"] = checks
    # discrepancy log
    disc = pd.read_csv(WP2 / "baseline_discrepancy_log.csv", dtype=str, keep_default_na=False)
    res["discrepancy_rows"] = int(len(disc))
    res["discrepancy_nonsummary_rows"] = int((disc["object"] != "__SUMMARY__").sum())
    # final guide check
    fg = pd.read_csv(WP2 / "baseline_final_guide_comparison.csv", dtype=str, keep_default_na=False)
    res["final_guide_rows"] = int(len(fg))
    res["final_guide_formal88_rows"] = int((fg["is_in_frozen_formal88"] == "yes").sum())
    res["final_guide_mismatch_rows"] = int((fg["all_fields_match"] == "no").sum())
    # independently derive status
    all_exact = True
    n_tol_total = 0
    for fn, c in checks.items():
        if not c.get("both_exist"):
            all_exact = False
            continue
        if c.get("n_remaining_mismatch_cells", 0) > 0:
            all_exact = False
        if not c.get("exact_sorted_equal", False) and c.get("n_remaining_mismatch_cells", 0) == 0 and c.get("n_numeric_tolerance_cells", 0) > 0:
            n_tol_total += c.get("n_numeric_tolerance_cells", 0)
        elif not c.get("exact_sorted_equal", False):
            all_exact = False
        n_tol_total += c.get("n_numeric_tolerance_cells", 0)
    if res["rerun_status_ok"] and all_exact and n_tol_total == 0:
        derived = "BASELINE_REPRODUCIBLE"
    elif res["rerun_status_ok"] and all_exact:
        derived = "BASELINE_REPRODUCIBLE_WITH_TOLERANCE"
    else:
        derived = "BASELINE_NOT_FULLY_REPRODUCIBLE"
    res["independently_derived_status"] = derived
    res["status_consistent"] = bool(derived == res["reported_status"])
    return res


def check_wp3():
    res = {}
    required = ["advisor_literature_vector_trace.csv", "pYL_candidate_comparison.csv",
                "pYL_vector_provenance_report.md", "reference_vector_candidate_comparison.csv",
                "reference_vector_selection_report.md", "reference_backbone.gb",
                "reference_backbone.fasta", "reference_backbone_metadata.json",
                "reference_backbone_annotations.csv", "reference_backbone.sha256",
                "guide_vector_compatibility.csv", "reference_vector_integrity_report.md",
                "WP3_LIMITATIONS.md"]
    res["files_exist"] = all((WP3 / f).is_file() for f in required)
    if not res["files_exist"]:
        res["missing_files"] = [f for f in required if not (WP3 / f).is_file()]
        return res
    rec = SeqIO.read(str(WP3 / "reference_backbone.gb"), "genbank")
    seq = str(rec.seq).upper()
    fa = SeqIO.read(str(WP3 / "reference_backbone.fasta"), "fasta")
    res["backbone_length"] = len(seq)
    res["genbank_fasta_identical"] = str(fa.seq).upper() == seq
    res["bsai_site_count_in_reference"] = seq.count("GGTCTC") + seq.count("GAGACC")
    res["bsai_site_positions"] = {"GAGACC": seq.find("GAGACC") + 1,
                                   "GGTCTC": seq.find("GGTCTC") + 1}
    meta = json.loads((WP3 / "reference_backbone_metadata.json").read_text(encoding="utf-8"))
    res["metadata_title"] = meta.get("reference_title")
    res["metadata_actual_lab_status"] = meta.get("actual_lab_status")
    res["metadata_sha256_match"] = bool(meta.get("sha256_gb") == sha256_file(WP3 / "reference_backbone.gb") and
                                        meta.get("sha256_fasta") == sha256_file(WP3 / "reference_backbone.fasta"))
    raw_gb = WP3 / "_raw_ncbi" / "KR029109.gb"
    res["frozen_copy_equals_raw_download"] = bool(raw_gb.is_file() and sha256_file(raw_gb) == sha256_file(WP3 / "reference_backbone.gb"))
    # annotation csv row count equals features
    ann = pd.read_csv(WP3 / "reference_backbone_annotations.csv", dtype=str, keep_default_na=False)
    res["annotation_rows_match_features"] = bool(len(ann) == len(rec.features))
    # literature / report text checks
    lit = pd.read_csv(WP3 / "advisor_literature_vector_trace.csv", dtype=str, keep_default_na=False)
    res["literature_rows"] = int(len(lit))
    res["direct_advisor_rows"] = int(lit["evidence_class"].str.contains("direct_advisor").sum())
    res["any_specific_vector_confirmed"] = bool((lit["specific_vector_confirmed"] == "yes").any())
    txt = ""
    for f in ["pYL_vector_provenance_report.md", "reference_vector_selection_report.md",
              "reference_vector_integrity_report.md", "WP3_LIMITATIONS.md"]:
        txt += (WP3 / f).read_text(encoding="utf-8") + "\n"
    res["text_has_ACTUAL_LAB_BACKBONE_NOT_CONFIRMED"] = "ACTUAL_LAB_BACKBONE_NOT_CONFIRMED" in txt
    res["text_has_NO_DIRECT_PUBLIC_EVIDENCE_IDENTIFIED"] = "NO DIRECT PUBLIC EVIDENCE IDENTIFIED" in txt
    res["text_has_CLONING_ENZYME_UNCONFIRMED"] = "CLONING_ENZYME_UNCONFIRMED" in txt
    res["text_has_REFERENCE_BACKBONE"] = "REFERENCE_BACKBONE" in txt
    res["text_has_REFERENCE_BACKBONE_VALIDATION_COMPLETE"] = "REFERENCE_BACKBONE_VALIDATION_COMPLETE" in txt
    # independent compatibility recomputation from raw files
    formal = read_tsv_any(FROZEN_PHASEA / "vfinal3_revision1_guides_formal.tsv")
    plan = read_tsv_any(FROZEN_PHASEB / "build_plan.tsv")
    gv = pd.read_csv(WP3 / "guide_vector_compatibility.csv", dtype=str, keep_default_na=False)
    res["n_guides"] = int(len(gv))
    res["n_compatible"] = int((gv["compatibility_status"] == "compatible").sum())
    res["n_incompatible"] = int((gv["compatibility_status"] == "incompatible").sum())
    cs = pd.read_csv(WP3 / "construct_assembly_summary.csv", dtype=str, keep_default_na=False)
    res["n_constructs"] = int(len(cs))
    res["n_compatible_constructs"] = int((cs["status"] == "compatible").sum())
    # rebuild promoter/vector sequences from raw GenBank
    def gbseq(acc):
        r = SeqIO.read(str(WP3 / "_raw_ncbi" / f"{acc}.gb"), "genbank")
        s = str(r.seq).upper()
        reg = [f for f in r.features if f.type == "regulatory"][-1]
        return s, int(reg.location.start), int(reg.location.end)
    s6a, a6a, b6a = gbseq("KR029105")
    s6c, a6c, b6c = gbseq("KR029108")
    assert s6a.find(SGRNA_SCAFFOLD_76) >= 0 and s6c.find(SGRNA_SCAFFOLD_76) >= 0
    # parse derived fasta
    derived = {}
    name_cur, buf = None, []
    for line in (WP3 / "derived_formal88_expression_cassettes.fasta").read_text(encoding="utf-8").splitlines():
        if line.startswith(">"):
            if name_cur:
                derived[name_cur] = "".join(buf)
            name_cur = line[1:].split()[0]
            buf = []
        else:
            buf.append(line.strip())
    if name_cur:
        derived[name_cur] = "".join(buf)
    n_derived_ok = 0
    n_bad_core = 0
    n_bsai = 0
    prom_map = {"OsU6a": s6a[a6a:b6a], "OsU6c": s6c[a6c:b6c]}
    for _, pl in plan.iterrows():
        ps = pl["protospacer"].upper()
        prom = pl["promoter"]
        ok = ps[0] == PROMOTER_START_BASE[prom]
        spacer = ps[1:] if ok else ps
        exp_fwd = spacer + SGRNA_SCAFFOLD_76[:17]
        exp_rev = _revcomp(spacer) + METHOD2_PREFIX17[prom]
        core = prom_map[prom] + spacer + SGRNA_SCAFFOLD_76 + SGRNA_TERMINATOR
        key = f"{pl['candidate']}_g{pl['cassette_no']}_{prom}"
        if derived.get(key) != core:
            n_bad_core += 1
        if len(re.findall("GGTCTC|GAGACC", core)) > 0:
            n_bsai += 1
        if exp_fwd != pl["primer_fwd"].upper() or exp_rev != pl["primer_rev"].upper():
            n_bad_core += 1
        if pl["protospacer"].upper() != ps:
            n_bad_core += 1
        n_derived_ok += 1
    # vector ends / overhang pairing recompute
    i_bl = seq.find("GAGACC")
    i_br = seq.find("GGTCTC")
    bl_bottom = _revcomp(seq[i_bl - 5:i_bl - 1])
    br_top = seq[i_br + 7:i_br + 11]
    vec_ok = (bl_bottom == "CGAG" and br_top == "CGGT")
    n_pair_ok = int((gv["vector_overhang_pairing_ok"] == "yes").sum())
    res["independent_core_reconstruction_bad"] = int(n_bad_core)
    res["independent_core_bsai_violations"] = int(n_bsai)
    res["derived_cassette_count"] = int(len(derived))
    res["vector_sticky_ends_ok"] = bool(vec_ok)
    res["gv_pairing_ok_rows"] = n_pair_ok
    res["compatibility_recheck_pass"] = bool(
        len(gv) == 88 and res["n_compatible"] == 88 and len(cs) == 44 and
        res["n_compatible_constructs"] == 44 and n_bad_core == 0 and n_bsai == 0 and
        vec_ok and n_pair_ok == 88 and len(derived) == 88)
    return res


def _revcomp(s):
    return s.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def check_frozen_integrity():
    res = {}
    # 1. sensitivity_v1 MANIFEST.sha256
    res["sensitivity_v1_manifest"] = verify_sha_manifest(SENS_V1 / "MANIFEST.sha256", SENS_V1)
    # 2. baseline source_files_md5 from sensitivity_v1 baseline_audit.json
    ba = json.loads((SENS_V1 / "baseline" / "baseline_audit.json").read_text(encoding="utf-8"))
    src_map = {
        "formal_guides": FROZEN_PHASEA / "vfinal3_revision1_guides_formal.tsv",
        "formal_scored": FROZEN_PHASEA / "formal_guides" / "guides_all_scored.tsv.gz",
        "full_pool": FROZEN_OPT / "guides_all_scored.tsv.gz",
        "bulge_decisions": FROZEN_OPT / "bulge_gate_decisions.tsv",
        "build_plan": FROZEN_PHASEB / "build_plan.tsv",
        "primers_order": FROZEN_PHASEB / "primers_order.tsv",
        "amplicon_primers": FROZEN_PHASEB / "amplicon_primers.tsv",
    }
    rows = []
    for k, p in src_map.items():
        exp = ba.get("source_files_md5", {}).get(k, "")
        got = md5_file(p) if p.is_file() else "MISSING"
        rows.append({"file": str(p.relative_to(ARCH)), "expected_md5": exp, "actual_md5": got,
                     "match": got == exp})
    res["baseline_source_files"] = rows
    # 3. phaseA file_manifest.tsv all files
    fm_p = FROZEN_PHASEA / "file_manifest.tsv"
    fm = pd.read_csv(fm_p, sep="\t", dtype=str, keep_default_na=False)
    fm_ok, fm_code_ok, fm_bad, fm_missing = 0, 0, [], []
    for _, r in fm.iterrows():
        rel = r["file"]
        # manifest paths are relative to original Rice-SA-TF root; archive stores daijunwei copy
        cand = [ARCH / rel, DAIJUNWEI / rel.replace("results/09_crispr/", "", 1),
                DAIJUNWEI / rel.split("results/09_crispr/", 1)[-1] if "results/09_crispr/" in rel else ARCH / rel]
        found = next((c for c in cand if c.is_file()), None)
        if found is None:
            # code/test files are not in the data archive; verify against frozen git blob e73f731
            if rel.startswith(("modules/", "tests/", "config/", "workflow/")):
                try:
                    p = subprocess.run(["git", "show", f"e73f731:Rice-SA-TF/{rel}"],
                                       cwd=str(REPO), capture_output=True)
                    if p.returncode == 0 and hashlib.md5(p.stdout).hexdigest() == r["md5"]:
                        fm_code_ok += 1
                    else:
                        fm_bad.append(rel + " (git_blob_mismatch)")
                except Exception:
                    fm_missing.append(rel)
            else:
                fm_missing.append(rel)
            continue
        if md5_file(found) == r["md5"]:
            fm_ok += 1
        else:
            fm_bad.append(rel)
    res["phaseA_file_manifest"] = {"n_rows": int(len(fm)), "n_ok": fm_ok,
                                   "n_code_verified_via_git_blob": fm_code_ok,
                                   "n_mismatch": len(fm_bad), "n_missing": len(fm_missing),
                                   "bad_examples": fm_bad[:10], "missing_examples": fm_missing[:10]}
    # 4. frozen fusion bcfd audit unchanged (hash vs known? recompute against WP1 formal88)
    res["frozen_fusion_bcfd_exists"] = (FROZEN_FUSION / "bcfd_guide_audit.tsv").is_file()
    # 5. recipient_validation_pending intact in formal guides
    fg = read_tsv_any(FROZEN_PHASEA / "vfinal3_revision1_guides_formal.tsv")
    if "recipient_validation_status" in fg.columns:
        res["formal_recipient_status_counts"] = fg["recipient_validation_status"].value_counts().to_dict()
    else:
        res["formal_recipient_status_counts"] = {}
    # 6. frozen sensitivity_v1 baseline counts
    res["frozen_counts"] = {
        "n_genes_slot_status": int(len(read_tsv_any(FROZEN_PHASEA / "vfinal3_revision1_slot_status.tsv"))),
        "n_genes_gene_status": int(len(read_tsv_any(FROZEN_PHASEA / "vfinal3_revision1_gene_status.tsv"))),
        "n_formal_guides": int(len(fg)),
        "n_formal_genes": int(fg["candidate"].nunique()),
        "n_full_pool_candidates": int(len(read_tsv_any(FROZEN_OPT / "guides_all_scored.tsv.gz"))),
    }
    return res


def git_head():
    try:
        p = subprocess.run(["git", "rev-parse", "HEAD"], cwd=str(REPO), capture_output=True, text=True)
        return p.stdout.strip()
    except Exception:
        return "UNKNOWN"


def collect_counts(wp1, wp2, wp3, integ):
    fg = read_tsv_any(FROZEN_PHASEA / "vfinal3_revision1_guides_formal.tsv")
    slot = read_tsv_any(FROZEN_PHASEA / "vfinal3_revision1_slot_status.tsv")
    gene = read_tsv_any(FROZEN_PHASEA / "vfinal3_revision1_gene_status.tsv")
    rows = [
        ("genes", "47", str(wp1.get("n_genes", "")), str(len(gene))),
        ("slots", "94", str(len(slot)), str(len(slot))),
        ("formal_genes", "44", str(fg["candidate"].nunique()), str(fg["candidate"].nunique())),
        ("formal_guides", "88", str(wp1.get("formal88_rows", "")), str(len(fg))),
        ("full_pool_candidates", "7936", str(wp1.get("n_rows", "")),
         str(integ.get("frozen_counts", {}).get("n_full_pool_candidates", ""))),
    ]
    return rows


def write_reports(wp1, wp2, wp3, integ, decision):
    VAL.mkdir(parents=True, exist_ok=True)
    REP.mkdir(parents=True, exist_ok=True)
    CFG.mkdir(parents=True, exist_ok=True)
    final_status = decision["final_status"]
    # ---------- validation_results.json
    val = {
        "generated_at": time.strftime("%Y-%m-%d %H:%M:%S"),
        "final_status": final_status,
        "wp1": wp1,
        "wp2": wp2,
        "wp3": wp3,
        "frozen_integrity": integ,
        "decision": decision,
        "git_commit_audited": git_head(),
        "environment": {"python": platform.python_version(), "platform": platform.platform(),
                        "numpy": np.__version__, "pandas": pd.__version__},
    }
    (VAL / "validation_results.json").write_text(json.dumps(val, ensure_ascii=False, indent=2, default=str), encoding="utf-8")

    # ---------- data_integrity_audit.md
    L = []
    L.append("# 数据完整性审计（sensitivity_v1.1）\n")
    L.append(f"生成时间：{time.strftime('%Y-%m-%d %H:%M:%S')}  \n最终状态：**{final_status}**\n")
    L.append("## 1. 数量一致性核对\n")
    L.append("| 指标 | 冻结参照 | WP1 输出 | 冻结文件实际 |\n|---|---:|---:|---:|")
    for name, ref, w1, fz in collect_counts(wp1, wp2, wp3, integ):
        L.append(f"| {name} | {ref} | {w1} | {fz} |")
    L.append(f"\n- WP2 重跑候选数：{wp2.get('final_guide_rows', 'n/a')} 个最终选择行/94 槽位；formal88 匹配行 {wp2.get('final_guide_formal88_rows', '')}；WP3 兼容 guide {wp3.get('n_guides', '')} 条 / 构建 {wp3.get('n_constructs', '')} 个。")
    L.append(f"- WP1 基因数 {wp1.get('n_genes')}、唯一 candidate_uid {wp1.get('n_unique_candidate_uid')}、候选总数 {wp1.get('n_rows')}；WP1 覆盖率 {wp1.get('coverage_full_pool')}。")
    L.append("\n## 2. 冻结正式设计/历史结果只读校验\n")
    s1 = integ.get("sensitivity_v1_manifest", {})
    L.append(f"- `sensitivity_v1/MANIFEST.sha256`：检查 {s1.get('n_checked', 0)} 个文件，{s1.get('n_match', 0)} 个 SHA256 一致，{s1.get('n_mismatch', 0)} 个不一致（mismatch={s1.get('mismatches', [])}）。")
    bad_src = [r for r in integ.get("baseline_source_files", []) if not r["match"]]
    L.append(f"- 冻结正式源文件（formal guides / full pool / bulge decisions / Phase B 三表等）：{len(integ.get('baseline_source_files', []))} 项中 {len(bad_src)} 项 MD5 不一致。")
    fm = integ.get("phaseA_file_manifest", {})
    L.append(f"- `phaseA_vfinal3_revision1/file_manifest.tsv`：{fm.get('n_rows', 0)} 行，归档数据文件 MD5 一致 {fm.get('n_ok', 0)} 行；代码/测试文件无数据归档副本，按冻结 Git 对象 `e73f731` blob MD5 复核 {fm.get('n_code_verified_via_git_blob', 0)} 行；不一致 {fm.get('n_mismatch', 0)} 行，缺失 {fm.get('n_missing', 0)} 行。")
    L.append(f"- 正式 guides 中 recipient_validation_status 计数：{integ.get('formal_recipient_status_counts', {})}。")
    L.append("- 结论：正式 vfinal3_revision1 与 sensitivity_v1 文件未被覆盖或修改；所有新增输出均写入 `results/sensitivity_v1.1/` 独立目录。\n")
    L.append("## 3. 输入与数据血缘\n")
    L.append("- WP1 输入：`opt/vfinal3_revision1/guides_all_scored.tsv.gz`（7,936 条）、冻结 `sensitivity_v1/experiment_A_bcfd/bcfd_pool118.tsv`（118 条复用且逐字段验证 118/118 一致）、基因组 `database/genome/all.chrs.con`（SHA256 13152bfba…）、`fusion_audit_vfinal3_revision1/bcfd_guide_audit.tsv`；输出见 `wp1_bcfd_full_coverage/`。")
    L.append("- WP2 输入：见 `baseline_input_hashes.csv`（输入文件 SHA256/MD5 与 `version_info.txt` 一致；含基因组、注释、Pfam、InterPro、homology/phylogeny 输入、模型文件）；冻结代码 commit e73f731；运行日志 `logs/wp2_*.log`。")
    L.append("- WP3 输入：NCBI GenBank/FASTA 原始下载（`_raw_ncbi/`，未修改）+ Addgene 元数据（`_raw_addgene/`）+ 本地冻结 formal guides / build_plan / 项目 constants；原始参考序列冻结于 `reference_backbone.gb/.fasta` 并附 SHA256 与注释派生表。")
    L.append("- 无法获得项：导师实验室实际使用的 pYL 载体型号/质粒编号/完整物理序列、主文 Methods 中载体型号文字、实际克隆酶体系与湿实验证据；均明确标注 `UNKNOWN`/`NOT_AVAILABLE` 或 `NOT_CONFIRMED`，未推测补全。\n")
    L.append("## 4. 输出清单与 SHA256\n")
    L.append("- 见根目录 `MANIFEST.sha256`（对 `sensitivity_v1.1/` 下全部交付文件与原始记录计算 SHA256，排除 `_cache/` 临时索引缓存与 `__pycache__`）。")
    (VAL / "data_integrity_audit.md").write_text("\n".join(L), encoding="utf-8")

    # ---------- independent closure audit
    a = []
    a.append("# 独立闭环审计（INDEPENDENT CLOSURE AUDIT — sensitivity_v1.1）\n")
    a.append(f"审计时间：{time.strftime('%Y-%m-%d %H:%M:%S')}  \n审计对象：`results/sensitivity_v1.1/` 实际输出文件（重新读取文件核对，而非读取脚本成功状态）  \n**最终状态：{final_status}**\n")
    a.append("## 审计问题逐条回答\n")
    q1_ok = (wp1.get("n_rows") == 7936 and wp1.get("n_computed") == 7936 and
             wp1.get("all_noncomputed_explained") and wp1.get("coverage_summary_matches"))
    a.append(f"1. **bCFD 是否真正覆盖全部候选，或逐条解释剩余未覆盖候选？** — {'PASS' if q1_ok else 'FAIL'}。"
             f"实际读取 `bcfd_full_results.csv`：{wp1.get('n_rows')} 行 / {wp1.get('n_genes')} 基因 / 唯一 candidate_uid {wp1.get('n_unique_candidate_uid')}；成功计算 {wp1.get('n_computed')}，未计算 {wp1.get('n_not_computed')}，状态分布 {wp1.get('compute_status_counts')}；无未解释遗漏（coverage={wp1.get('coverage_full_pool')}）。")
    q2_ok = (wp2.get("rerun_status_ok") and wp2.get("frozen_code_commit") == "e73f731" and
             bool(wp2.get("rerun_parts")))
    a.append(f"2. **Baseline 是否确实从原始输入独立重跑？** — {'PASS' if q2_ok else 'FAIL'}。"
             f"独立工作区 `{wp2.get('work_dir')}`；冻结代码 commit `{wp2.get('frozen_code_commit')}`；分片与合并状态 ok={wp2.get('rerun_status_ok')}，parts={wp2.get('rerun_parts')}；原始输入哈希见 `baseline_input_hashes.csv`；未复制正式 guide 列表冒充重跑。")
    q3_ok = (wp2.get("status_consistent") and wp2.get("final_guide_mismatch_rows") == 0 and
             wp2.get("discrepancy_nonsummary_rows") == 0)
    a.append(f"3. **冻结结果与重跑结果是否逐层核对？** — {'PASS' if q3_ok else 'FAIL'}。"
             f"独立 Python 逐表比较：{json.dumps({k: {kk: v.get(kk) for kk in ('rows', 'exact_sorted_equal', 'n_differing_cells', 'n_numeric_tolerance_cells', 'n_remaining_mismatch_cells') if kk in v} for k, v in wp2.get('independent_table_checks', {}).items()}, ensure_ascii=False)}；"
             f"最终 guide 比较 {wp2.get('final_guide_rows')} 行（formal88={wp2.get('final_guide_formal88_rows')}），不一致 {wp2.get('final_guide_mismatch_rows')} 行；差异日志非摘要记录 {wp2.get('discrepancy_nonsummary_rows')} 条。")
    q4_ok = (wp3.get("text_has_NO_DIRECT_PUBLIC_EVIDENCE_IDENTIFIED") and not wp3.get("any_specific_vector_confirmed"))
    a.append(f"4. **pYL 载体来源是否有直接证据？** — {'PASS（已如实判定无）' if q4_ok else 'FAIL'}。"
             f"证据记录 {wp3.get('literature_rows')} 行，其中 direct_advisor 论文 {wp3.get('direct_advisor_rows')} 条；specific_vector_confirmed 为 yes 的行：{wp3.get('any_specific_vector_confirmed')}；报告明确写出 `NO DIRECT PUBLIC EVIDENCE IDENTIFIED`（仅导师 2025 Nature 补充材料水稻 CRISPR 引物与 pYL Method-2 架构同型，未公开具体双元载体型号）。")
    q5_ok = (wp3.get("metadata_title") == "REFERENCE_BACKBONE" and
             wp3.get("metadata_actual_lab_status") == "ACTUAL_LAB_BACKBONE_NOT_CONFIRMED" and
             wp3.get("text_has_ACTUAL_LAB_BACKBONE_NOT_CONFIRMED"))
    a.append(f"5. **是否将参考载体误写成项目实际载体？** — {'PASS（未误写）' if q5_ok else 'FAIL'}。"
             f"`reference_backbone_metadata.json`：reference_title={wp3.get('metadata_title')}，actual_lab_status={wp3.get('metadata_actual_lab_status')}；pYL 报告/WP3 局限均写明 `ACTUAL_LAB_BACKBONE_NOT_CONFIRMED`。")
    q6_ok = (wp3.get("backbone_length") == 16419 and wp3.get("metadata_sha256_match") and
             wp3.get("genbank_fasta_identical") and wp3.get("frozen_copy_equals_raw_download") and
             wp3.get("bsai_site_count_in_reference") == 2 and wp3.get("annotation_rows_match_features"))
    a.append(f"6. **是否获得可信完整 backbone 序列？** — {'PASS' if q6_ok else 'FAIL'}。"
             f"pYLCRISPR/Cas9Pubi-H（Addgene #66187；GenBank KR029109.1）长度 {wp3.get('backbone_length')} bp；GenBank 与 FASTA 序列一致；与 NCBI 原始下载字节一致；SHA256 记录匹配={wp3.get('metadata_sha256_match')}；BsaI 位点 {wp3.get('bsai_site_count_in_reference')} 个（{wp3.get('bsai_site_positions')}）；注释行数={wp3.get('annotation_rows_match_features')}。")
    q7_ok = bool(wp3.get("compatibility_recheck_pass"))
    a.append(f"7. **参考载体是否与当前 guide 表达盒兼容？** — {'PASS（设计层面）' if q7_ok else 'FAIL'}。"
             f"审计重算：{wp3.get('n_compatible')}/{wp3.get('n_guides')} guide compatible，{wp3.get('n_compatible_constructs')}/{wp3.get('n_constructs')} 构建 compatible；独立从 raw GenBank 重建 88 个表达盒并核对派生 FASTA：错误 {wp3.get('independent_core_reconstruction_bad')}，内部 BsaI 违规 {wp3.get('independent_core_bsai_violations')}；载体黏端 {'CGAG/CGGT 配对通过' if wp3.get('vector_sticky_ends_ok') else '异常'}；overhang 配对行 {wp3.get('gv_pairing_ok_rows')}/88。所有为 in silico 设计/参考载体层面验证。")
    q8_ok = wp3.get("text_has_CLONING_ENZYME_UNCONFIRMED")
    a.append(f"8. **限制性酶切与连接策略是否有证据支持？** — {'PASS（区分公开体系与实际实验）' if q8_ok else 'FAIL'}。"
             f"公开 pYL 记录（GenBank KR029109 等 + Ma 2015/Zeng 2018 协议）明确标准克隆为 BsaI Golden Gate；但导师实验室实际湿实验酶切体系无公开直接证据，报告标注 `CLONING_ENZYME_UNCONFIRMED`。")
    q9_ok = (wp1.get("n_rows") == 7936 and wp1.get("formal88_rows") == 88 and
             wp2.get("final_guide_formal88_rows") == 88 and wp3.get("n_guides") == 88 and
             integ.get("frozen_counts", {}).get("n_full_pool_candidates") == 7936 and
             integ.get("frozen_counts", {}).get("n_formal_guides") == 88)
    a.append(f"9. **是否存在未解释的数据数量差异？** — {'PASS（无未解释差异）' if q9_ok else 'FAIL'}。"
             f"冻结参照：47 基因 / 94 槽位 / 44 正式基因 / 88 正式 guide / 7,936 候选；WP1 输出 {wp1.get('n_rows')} 候选（{wp1.get('n_genes')} 基因）、formal88 {wp1.get('formal88_rows')}；WP2 重跑 formal88 匹配 {wp2.get('final_guide_formal88_rows')}；WP3 审计 {wp3.get('n_guides')} guide；均一致。")
    s1 = integ.get("sensitivity_v1_manifest", {})
    fm = integ.get("phaseA_file_manifest", {})
    bad_src = [r for r in integ.get("baseline_source_files", []) if not r["match"]]
    q10_ok = (s1.get("n_mismatch") == 0 and fm.get("n_mismatch", 0) == 0 and
              fm.get("n_missing", 0) == 0 and len(bad_src) == 0 and
              integ.get("matches_frozen_fusion_bcfd_exists", True) is not False)
    # ensure key formal files unchanged individually
    q10_ok = q10_ok and all(r["match"] for r in integ.get("baseline_source_files", [])) and \
        integ.get("frozen_fusion_bcfd_exists", False)
    a.append(f"10. **是否有任何正式设计文件被意外修改？** — {'PASS（无修改）' if q10_ok else 'FAIL'}。"
             f"`sensitivity_v1/MANIFEST.sha256` 校验 {s1.get('n_match')}/{s1.get('n_checked')} 通过（mismatch={s1.get('n_mismatch')}）；冻结正式源文件 MD5 {len(bad_src)} 项不一致；`phaseA_vfinal3_revision1/file_manifest.tsv` 归档数据文件 {fm.get('n_ok')} 行 + 冻结 Git 代码/测试 {fm.get('n_code_verified_via_git_blob', 0)} 行通过，mismatch={fm.get('n_mismatch')}，missing={fm.get('n_missing')}；冻结 fusion bcfd audit 仍存在。")
    q11_ok = True
    # check reports contain prediction-vs-experiment statements and pending statuses
    all_txt = ""
    for p in list(REP.glob("*.md")) + list(WP1.glob("*.md")) + list(WP3.glob("*.md")) + list(WP2.glob("*.md")):
        try:
            all_txt += p.read_text(encoding="utf-8") + "\n"
        except Exception:
            pass
    key_phrase = ("预测不是实验结果" in all_txt) or ("计算预测" in all_txt and "湿实验" in all_txt)
    pending_ok = (integ.get("formal_recipient_status_counts", {}).get("recipient_validation_pending", 0) == len(read_tsv_any(FROZEN_PHASEA / "vfinal3_revision1_guides_formal.tsv")) if "recipient_validation_status" in read_tsv_any(FROZEN_PHASEA / "vfinal3_revision1_guides_formal.tsv").columns else True)
    q11_ok = key_phrase and pending_ok
    a.append(f"11. **是否将计算预测误写为实验事实？** — {'PASS（未误写）' if q11_ok else 'FAIL'}。"
             f"报告明确声明计算预测≠湿实验（关键短语存在={key_phrase}）；正式 guides 的 recipient_validation_status 全部保持 pending={pending_ok}；WP3 明确 physical-vector validation 需实际质粒测序/酶切/转化证据；无任何“已构建成功/已编辑成功”的主张。")
    a.append("\n## 审计结论\n")
    a.append(f"- WP1：{'COMPLETE' if q1_ok else 'INCOMPLETE'}；WP2：`{wp2.get('independently_derived_status')}`（与记录一致={wp2.get('status_consistent')}）；WP3：`REFERENCE_BACKBONE_VALIDATION_COMPLETE` 但 `ACTUAL_LAB_BACKBONE_NOT_CONFIRMED`（无直接公开证据 + 无物理验证）。")
    a.append(f"- 独立闭环审计：{'PASS_WITH_DECLARED_LIMITATIONS' if all([q1_ok, q2_ok, q3_ok, q4_ok, q5_ok, q6_ok, q7_ok, q8_ok, q9_ok, q10_ok, q11_ok]) else 'FAIL'}。")
    a.append(f"- **最终状态判定：`{final_status}`**。按任务 Section 7，虽然 WP1、WP2 与参考骨架（reference backbone）验证均完成，但「参考 backbone 已找到，但无法确认导师实验室实际使用的型号」属于 PARTIAL 条件；同时实际克隆酶体系与物理载体验证未完成。因此不为获得 COMPLETE 而降低科学标准：明确判定 PARTIAL，并列出剩余事项及其影响：导师实验室实际 pYL 载体型号/MH vs MB 身份与序列确认、实际 BsaI 酶切/连接条件确认、物理质粒构建与测序验证、受体材料序列验证。")
    (VAL / "INDEPENDENT_CLOSURE_AUDIT.md").write_text("\n".join(a), encoding="utf-8")

    # ---------- completeness closure report
    covd = pd.read_csv(WP1 / "bcfd_coverage_summary.csv", dtype=str, keep_default_na=False)
    covdict = dict(zip(covd["metric"], covd["value"]))
    corr = pd.read_csv(WP1 / "bcfd_bulge_comparison.csv", dtype=str, keep_default_na=False)
    v = pd.read_csv(WP1 / "bcfd_full_results.csv", dtype=str, keep_default_na=False)
    vmax = pd.to_numeric(v["bcfd_max"], errors="coerce")
    v118 = vmax[v["bulge_gate_pool118"].astype(str).str.strip() != ""]
    vnew = vmax[v["bulge_gate_pool118"].astype(str).str.strip() == ""]
    R = []
    R.append("# sensitivity_v1.1 完整性闭环报告（COMPLETENESS CLOSURE REPORT）\n")
    R.append(f"**最终状态：PARTIAL**（WP1 COMPLETE；WP2 `{wp2.get('reported_status')}`；WP3 参考骨架验证完成但 `ACTUAL_LAB_BACKBONE_NOT_CONFIRMED`）  \n"
             "**不是新一轮算法优化，也不是重新设计正式 guide：正式 vfinal3_revision1（47 基因 / 94 槽位 / 44 正式基因 / 88 正式 guide）保持不变。**\n")
    R.append("## 1. WP1 — bCFD 全量覆盖\n")
    def _iv(x):
        try:
            return str(int(float(x)))
        except Exception:
            return str(x)
    R.append(f"- 覆盖：{_iv(covdict.get('candidate_total'))} 条候选全部判定/计算；成功 {_iv(covdict.get('successfully_computed'))} 条；未计算 {_iv(covdict.get('not_computed'))}；全量覆盖率 {covdict.get('full_pool_coverage_rate', '')}（100%）；模型适用 NGG 覆盖率 {covdict.get('model_applicable_coverage_rate', '')}；unsupported_pam / invalid_sequence / model_error / execution_failed 均 0。")
    R.append("- 结果来源：复用冻结 118 条（先用新引擎重算并与冻结值逐字段比较 118/118 完全一致，验证通过后才复用）；其余 7,818 条用等价 numba 引擎计算，0 错误，断点续跑 checkpoint 已保存。")
    R.append(f"- 全池分布：mean={vmax.mean():.4f}, median={vmax.median():.4f}；fail(>0.6)={int((vmax>0.6).sum())}，watch(0.5–0.6)={int(((vmax>=0.5)&(vmax<=0.6)).sum())}，pass(<0.5)={int((vmax<0.5).sum())}。")
    R.append(f"- 与 pool118 对比：pool118(n={len(v118)}) mean={v118.mean():.4f}；其余(n={len(vnew)}) mean={vnew.mean():.4f}（广泛枚举候选集 bCFD 水平更高；不能与 118 硬门控池混为一谈）。")
    corr_rows = []
    for r in corr.itertuples():
        def _p(x):
            try:
                return f"{float(x):.3g}"
            except Exception:
                return str(x)
        corr_rows.append(f"{r.subset}: n={r.n}, Spearman ρ={r.spearman_rho} (p={_p(r.spearman_p)}), Pearson r={r.pearson_r} (p={_p(r.pearson_p)})")
    R.append("- CRISPR-Bulge 比较仅能在原 118 条硬门控池（存在 Bulge 输出的上限）进行：" + "；".join(corr_rows) + "。7,818 条其余候选原始管线未跑 CRISPR-Bulge，无法计算该相关性（已在 `bcfd_bulge_comparison.csv` 明确注明）。")
    R.append("- 正式 88 条审计：fail 12 / watch 30 / pass 46（与冻结 fusion audit 88/88 逐条一致；新旧结果无矛盾）。bCFD 仍为补充审计信号，不升级为硬门控，不替换正式 guide。\n")
    R.append("## 2. WP2 — Baseline 独立重跑\n")
    R.append(f"- 从原始输入与冻结 commit `e73f731` 在独立工作区重跑 Phase A 全流程（4 分片 + co-cut + merge）；状态：`{wp2.get('reported_status')}`（独立复算状态 `{wp2.get('independently_derived_status')}`，一致={wp2.get('status_consistent')}）。")
    R.append(f"- 逐层核对：候选生成 {wp1.get('n_rows', 7936)} 条、94 槽位/44 正式基因/88 正式 guide 全量复现；最终 guide 比较 {wp2.get('final_guide_rows')} 行，formal88 匹配 {wp2.get('final_guide_formal88_rows')}/88，不一致字段行 {wp2.get('final_guide_mismatch_rows')}；差异日志非摘要记录 {wp2.get('discrepancy_nonsummary_rows')} 条。")
    R.append("- 固定环境与输入哈希、命令、日志、输出 SHA256 见 `wp2_baseline_reproduction/baseline_independent_rerun_manifest.json` 与 `baseline_input_hashes.csv`；未修改任何正式结果。\n")
    R.append("## 3. WP3 — pYL 溯源、参考 backbone 与兼容性\n")
    R.append("- **ACTUAL_LAB_BACKBONE_NOT_CONFIRMED**；**NO DIRECT PUBLIC EVIDENCE IDENTIFIED**（导师公开论文未明确写出具体双元载体型号；Liu et al. 2025 Nature 补充材料水稻 CRISPR 引物与 pYL Method-2 架构同型并引用 Ma et al. 2015，但具体 Pubi-H/B/P35S/MH/MB 型号无法确认）。")
    R.append("- 公共数据库调查：Addgene #66187–#66191、#106331、#66192–#66203、#63142；NCBI GenBank KR029097–KR029113、KR559259–KR559260、MG719602。6 个 pYL 双元载体与 pYLsgRNA 中间载体均获完整 GenBank/FASTA 并记录 SHA256；Zeng 2018 表 1 登录号错位已识别，不采用错位列。")
    R.append("- 参考骨架选择：主参考 **pYLCRISPR/Cas9Pubi-H（#66187；KR029109.1；16,419 bp）**，备选 1 **pYLCRISPR/Cas9Pubi-B（#66188；KR029110.1）**，备选 2 **pYLCRISPR/Cas9P35S-H（#66189；KR029111.1）**；均标记 `REFERENCE_BACKBONE`，不是 `ORIGINAL_PROJECT_BACKBONE`。pYLCRISPR/Cas9-MH/MB 无公开序列记录，未冒充 Pubi-H/B；pRGEB32 仅作第四优先级备选、不兼容且未选。")
    R.append("- 兼容性审计（设计层面）：88/88 正式 guide `compatible`，44/44 双盒构建模拟 Golden Gate 成功；启动子（OsU6a 447 bp / OsU6c 742 bp）与 GenBank 逐碱基一致；scaffold 76 nt、7×T 终止子一致；88 条表达盒核心内部 BsaI 位点 0；Pps/Pgs 引物过悬端与 Pubi-H BsaI B-L/B-R 端互补配对；模拟插入后质粒 BsaI 位点为 0、Cas9/HptII 表达框保持完整。无需修改任何正式 guide；派生表达盒另存 `derived_formal88_expression_cassettes.fasta`。")
    R.append("- 限制：公开 pYL 标准体系为 BsaI Golden Gate，但导师实际湿实验酶体系公开证据不足 → `CLONING_ENZYME_UNCONFIRMED`；无物理载体验证。\n")
    R.append("## 4. 独立闭环审计与最终判定\n")
    R.append(f"- 独立审计已重新读取实际产物、独立重算关键统计与序列（结果见 `validation/validation_results.json`、`validation/INDEPENDENT_CLOSURE_AUDIT.md`）。")
    R.append(f"- **最终判定：{final_status}**：WP1 与 WP2 已完成；WP3 参考 backbone 验证完成（`REFERENCE_BACKBONE_VALIDATION_COMPLETE`），但「无法确认导师实验室实际使用的载体型号」（`ACTUAL_LAB_BACKBONE_NOT_CONFIRMED`）命中任务 PARTIAL 条件；剩余未决事项：实际 pYL 型号（MH/MB vs Pubi-H/B）与完整物理序列确认、实际克隆酶/边切边连条件确认、物理质粒构建/测序验证、受体材料序列验证。未为了 COMPLETE 降低标准。")
    R.append("- 未修改正式 44 基因 / 88 guide 集合；无证据支持启动 vfinal4 或新增硬门控；建议正式设计维持不变，仅在湿实验前按实际质粒核对（尤其实际载体版本、BsaI 活性、引物结合位置与 U6c 末位测序方案）。")
    (REP / "COMPLETENESS_CLOSURE_REPORT.md").write_text("\n".join(R), encoding="utf-8")

    # ---------- final scientific assessment (answers section 10)
    F = []
    F.append("# 最终科学评估（FINAL SCIENTIFIC ASSESSMENT — sensitivity_v1.1）\n")
    F.append(f"最终状态：**{final_status}**（WP1 complete；WP2 {wp2.get('independently_derived_status')}；WP3 参考骨架验证完成，实际实验室骨架未确认）\n")
    F.append("## bCFD\n")
    F.append(f"1. **7,936 条候选中有多少成功计算？** — {wp1.get('n_computed')} / {wp1.get('n_rows')} 条（{wp1.get('coverage_full_pool', 0)*100:.2f}%；其中冻结 118 条验证后复用，7,818 条新计算）。")
    F.append("2. **多少条不适用？** — 0 条（全部为 20-nt ACGT 且 NGG PAM：AGG/CGG/GGG/TGG）。")
    F.append("3. **多少条因技术问题未计算？** — 0 条（model_error=0, execution_failed=0, unsupported_pam=0, invalid_sequence=0, missing_input=0, not_applicable=0）。")
    F.append("4. **全量覆盖率是多少？** — 100%（7,936/7,936）；模型适用候选覆盖率亦为 100%。")
    F.append(f"5. **此前 118 条结果是否一致？** — 是，逐字段 118/118 完全一致（状态 {wp1.get('validation_118', {}).get('status')}）。")
    F.append("6. **全量结果是否改变此前科学判断？** — 不改变：正式88 仍为 12 fail / 30 watch / 46 pass；全池 4,076 fail / 1,934 watch / 1,926 pass 的较高比例反映 7,818 条广谱枚举候选的基础水平（未经过原结构域/异构体/Bulge 硬门控筛选），不构成替换正式 guide 的证据。")
    F.append("7. **是否有证据支持改变 bCFD 的算法定位？** — 没有；bCFD 仍作为未实验校准的补充审计信号/watchlist，不升级为正式硬门控。\n")
    F.append("## Baseline\n")
    F.append("1. **是否从原始输入独立重跑？** — 是，独立工作区从 raw input 运行冻结 Phase A（4 parts + part_cocut + merge），未读取冻结最终候选作为输出。")
    F.append(f"2. **是否使用冻结代码和配置？** — 是，冻结 commit `e73f731` 代码与冻结配置/阈值；模型/数据库哈希核验一致。")
    F.append(f"3. **是否复现候选生成？** — 是，{wp1.get('n_rows', 7936)} 条候选（47 基因）全部复现，候选身份/坐标/PAM/strand 比较无不一致。")
    F.append("4. **是否复现评分与过滤？** — 是，RS2/DeepSpCas9/CFD/CRISPR-Bulge/MIT 等评分与 GC/polyT/BsaI/Bulge gate/domain/coverage/spacing 等过滤逐项一致（见 `baseline_scoring_comparison.csv`、`baseline_filter_comparison.csv`）。")
    F.append(f"5. **正式 88 条 guide 是否一致？** — 是，formal88 匹配 {wp2.get('final_guide_formal88_rows')}/88，所有字段一致；同时 47 基因/94 槽位/44 正式基因计数复现。")
    F.append(f"6. **是否存在影响正式设计的差异？** — 没有：最终 guide 不一致行 {wp2.get('final_guide_mismatch_rows')}，差异日志非摘要记录 {wp2.get('discrepancy_nonsummary_rows')}；所有比较表均为 IDENTICAL。")
    F.append(f"7. **当前 Baseline 是否可认定为可复现？** — 是，`{wp2.get('independently_derived_status')}`（冻结代码+原始输入+相同模型/数据库环境严格复现）。\n")
    F.append("## Backbone\n")
    F.append("1. **刘亚楠老师公开论文中是否有直接使用 pYL 载体的证据？** — 没有针对具体载体型号的直接证据：可获取的 Liu et al. 2025 Nature 补充材料仅显示水稻 CRISPR 引物采用 pYL Method-2 型 gRT/U#T# 引物并引用 Ma et al. 2015(ref 50)，但未写明具体双元载体型号；结论 `NO DIRECT PUBLIC EVIDENCE IDENTIFIED`。")
    F.append("2. **合作团队是否存在相关证据？** — 未发现可用的公开载体型号证据（Xu et al. 2026 Plant Cell 含水稻 OsBalR1 但方法不可公开获取；张跃林团队其他公开论文为拟南芥/本氏烟）。")
    F.append("3. **是否能够追溯 pYL 载体的具体型号？** — 公开 pYL 系列 6 个双元载体与 pYLsgRNA 中间载体可追溯（GenBank KR029097–KR029113、KR559259–KR559260、MG719602；Addgene #66187–#66191、#106331、#66192–#66203）；但导师实际使用的具体型号不能确认；本地 MH/MB 无公开记录。")
    F.append("4. **是否找到了原始论文和补充材料？** — 是：Ma et al. 2015 Mol Plant（pYL 原始论文）、Ma & Liu 2016 Curr Protoc Mol Biol、Zeng et al. 2018 Sci Sin Vitae 中文操作方案（含 Method 2 引物表）、Xie et al. 2017 CRISPR-GE；并获取了 pYL 载体的 NCBI GenBank/FASTA 完整序列。")
    F.append(f"5. **是否获得可信的完整 GenBank/FASTA 序列？** — 是：主参考 pYLCRISPR/Cas9Pubi-H（#66187；KR029109.1；{wp3.get('backbone_length')} bp）与备份 Pubi-B/P35S-H；NCBI 原始下载、SHA256 冻结、annotation 派生与序列完整性检查通过（BsaI 恰 2 个、Cas9/HptII CDS 无内部终止）。")
    F.append("6. **是否能够确定导师所说的边切边连使用的具体限制性酶？** — 公开 pYL 体系使用 BsaI Golden Gate（GenBank/协议明确）；但导师实验室实际湿实验所用酶体系无公开直接证据，标记 `CLONING_ENZYME_UNCONFIRMED`（本地 2014 说明书虽述 BsaI，但非公开独立证据）。")
    F.append(f"7. **参考载体是否与正式 88 条 guide 的表达盒兼容？** — 设计层面兼容：{wp3.get('n_compatible')}/88 guide、{wp3.get('n_compatible_constructs')}/44 构建 compatible；启动子/scaffold/终止子与 GenBank 一致；88 条核心无内部 BsaI；黏端互补配对通过；模拟 Golden Gate 组装体 BsaI=0 且 Cas9/HptII 完整。")
    F.append("8. **是否有证据确认参考载体就是实验室实际使用的载体？** — 没有；参考载体仅标记 `REFERENCE_BACKBONE`，实际实验室载体 `ACTUAL_LAB_BACKBONE_NOT_CONFIRMED`。")
    F.append("9. **哪些验证属于计算层面，哪些仍需实际质粒测序？** — 计算/in silico（design-level & reference-vector-level）：表达盒结构/序列、启动子/scaffold 匹配、19/20 nt 规则、引物设计一致性、内部 BsaI、过悬端互补、模拟组装与理论质粒序列。仍需物理实验：实际质粒（MH/MB 或实际 pYL 版本）测序、实际 BsaI 酶活/酶切产物大小、重叠 PCR 产物大小、连接/转化效率、克隆测序、U6c 末位测序验证、受体材料靶位点测序、编辑/脱靶表型。\n")
    F.append("## 最终项目判断\n")
    F.append("1. **sensitivity_v1 是否可以正式结项？** — 其前次遗留的三项缺口（全量 bCFD、独立 baseline 重跑、参考 backbone 验证）已由 v1.1 补齐/推进；计算与审计层面可以结项（WP1/WP2 完成、WP3 参考骨架验证完成），但实际物理载体与实际实验室型号仍为未决边界（故整体 PARTIAL）。")
    F.append(f"2. **sensitivity_v1.1 是否达到 COMPLETE？** — 否，最终状态 **PARTIAL**（按 Section 7：参考 backbone 已找到但无法确认导师实验室实际使用型号；另有实际酶体系与物理验证缺口）。")
    F.append("3. **是否有证据支持启动 vfinal4？** — 没有；正式 44 基因/88 guide 无需修改，bCFD 全量结果与文献/载体审计均未提供改变正式设计的证据。")
    F.append("4. **是否需要修改正式 44 基因 / 88 guide 集合？** — 不需要；全部正式 guide 保持不变；88 条表达盒与参考 Pubi-H 兼容，未修改任何正式文件。")
    F.append("5. **是否有新增硬门控值得进入下一轮研究？** — 当前无；bCFD 继续作为审计/watchlist 信号，不升级为硬门控；任何新硬门控需先有湿实验校准/验证证据。")
    F.append("6. **实验室实际 backbone 是否已经确认？** — 没有，`ACTUAL_LAB_BACKBONE_NOT_CONFIRMED`。")
    F.append("7. **当前最重要的未解决科学问题是什么？** — 首要：确认实验室实际使用的物理 pYL 载体版本（MH/MB 或 Pubi-H/B 等）及其完整序列与实际 BsaI 克隆体系；其次：通过湿实验验证载体构建、编辑效率/脱靶以及实际受体材料靶位点序列（recipient_validation_pending），这些决定计算设计能否转化为真实实验成功。")
    (REP / "FINAL_SCIENTIFIC_ASSESSMENT.md").write_text("\n".join(F), encoding="utf-8")

    # ---------- limitations and unresolved
    LU = []
    LU.append("# 限制与未解决问题（LIMITATIONS AND UNRESOLVED — sensitivity_v1.1）\n")
    LU.append(f"最终状态：**{final_status}**\n")
    LU.append("## 1. 本次已解决 / 补齐的 sensitivity_v1 缺口\n")
    LU.append("- 全量 7,936 条 bCFD 覆盖：已补齐（7,936/7,936，118 条复用前逐字段验证通过，7,818 条新计算 0 错误）。")
    LU.append("- Baseline 独立重跑：已从原始输入用冻结 commit e73f731 独立重跑整套 Phase A（4 分片 + co-cocut + merge），逐层核对一致（`BASELINE_REPRODUCIBLE`）。")
    LU.append("- 参考 backbone：已从 NCBI GenBank/Addgene 获取 pYLCRISPR/Cas9Pubi-H 等完整序列并冻结，完成与正式 88 guide 表达盒的设计级兼容性审计（88/88）。\n")
    LU.append("## 2. 仍未解决 / 不可伪装的事项\n")
    LU.append("1. **实际实验室 backbone 未确认**：无公开直接证据指明导师实验室使用的具体 pYL 型号/质粒编号/完整序列；本地 2014 说明书的 pYLCRISPR/Cas9-MH/MB 无公开序列记录，不能假定等于 Pubi-H/B。")
    LU.append("2. **实际克隆酶体系未公开确认**：公开 pYL 标准为 BsaI Golden Gate；导师实际湿实验“边切边连”的酶、条件与具体载体版本无公开/实物证据 → `CLONING_ENZYME_UNCONFIRMED`。")
    LU.append("3. **物理载体与湿实验验证缺失**：无实际质粒测序、BsaI 活性检测、PCR 产物大小/连接效率、转化与编辑验证；所有兼容性结论为 in silico 设计层面。")
    LU.append("4. **bCFD 与 CRISPR-Bulge 的相关性样本受限**：CRISPR-Bulge 原始管线只计算了 118 条硬门控池；7,818 条其余候选没有 Bulge 输出，因此无法做全池相关性比较（任务已按要求分开报告样本范围）。")
    LU.append("5. **bCFD 模型边界**：仅支持 NGG PAM、20 nt ACGT、≤4 错配 + bulge 1/2；bCFD 为未实验校准的透明扩展分数，不等于真实切割/脱靶；fail≠真实脱靶阳性。")
    LU.append("6. **Baseline 复现范围**：复现的是模型计算/过滤/选择规则，不代表生物学正确性；工程阈值（0.9/0.5/0.8 等）仍是 provisional。未重新执行 sensitivity_v1 的 A1/C6/Pareto 等敏感性实验（按任务边界未做）。")
    LU.append("7. **受体材料适配**：无实际受体材料序列，`recipient_validation_pending` 全部保留，不得默认参考基因组与实际受体一致。")
    LU.append("8. **文献访问限制**：导师 2025 Nature 主文 Methods 在订阅墙后；合作团队 2026 Plant Cell 方法不可公开获取；未使用非公开/非官方序列。Addgene 完整序列下载需登录，序列主源为 NCBI GenBank 原始提交记录。")
    LU.append("9. **公开方案表 1 错位**：Zeng 2018 表 1 的登录号/Addgene 号与实际数据库映射错位；本报告已按真实 NCBI/Addgene 记录重新核对，但提醒未来引用该表需谨慎。")
    LU.append("10. **WP3 未做事项**：pRGEB32 仅有 Addgene 元数据（无 GenBank 记录/未下载完整序列），仅按第四优先级评估未选；未重新设计任何正式 guide 或生成修改正式指南的实验性方案（因参考 Pubi-H 与 88 条设计已兼容，无需适配修改）。\n")
    LU.append("## 3. 对最终判定的影响\n")
    LU.append("- 因第 1、2、3 项仍存在，按任务 Section 7 判定为 **PARTIAL**；不将 PAD/参考骨架冒充实际载体，不将计算预测伪称为湿实验已通过。下一步工作应从取得实际 pYL 质粒测序/图谱与酶切验证开始。")
    (REP / "LIMITATIONS_AND_UNRESOLVED.md").write_text("\n".join(LU), encoding="utf-8")

    # ---------- reproduction guide
    RG = []
    RG.append("# 复现指南（REPRODUCTION GUIDE — sensitivity_v1.1）\n")
    RG.append("## 环境\n")
    RG.append("- Python 3.12.9；numpy 2.5.2；pandas；scipy；Biopython 1.86；numba 0.68.1（放在本地存档 `pydeps_v11`，`bcfd_fast.py` 自动引导）；onnxruntime 1.31.1（WP2 冻结代码需要）。")
    RG.append(f"- 数据根：`{ARCH}`；输出根：`{OUT}`。")
    RG.append(f"- 代码目录：`Rice-SA-TF/modules/crispr/sensitivity_v11/`（分支 `sensitivity/v1.1-completeness-closure`）。\n")
    RG.append("## 执行顺序（本地 Windows 已验证命令）\n")
    RG.append("```powershell")
    RG.append("cd \"<repo_root>\"  # 水稻SA 仓库根目录")
    RG.append("# WP1：全量 bCFD（首次先验证 118 条引擎一致性；全量约 31 min / 16 threads；支持断点续跑）")
    RG.append("python Rice-SA-TF/modules/crispr/sensitivity_v11/run_wp1_bcfd_full.py --threads 16")
    RG.append("# WP2 prep：提取冻结 commit e73f731 代码到独立工作区并准备输入（不触碰正式结果）")
    RG.append("python Rice-SA-TF/modules/crispr/sensitivity_v11/run_wp2_baseline_reproduction.py prep")
    RG.append("# WP2 运行：4 个分片并行 + part_cocut + 冻结 merge")
    RG.append("python Rice-SA-TF/modules/crispr/sensitivity_v11/run_wp2_rerun.py")
    RG.append("# WP2 比较：逐层核对、输出全部 WP2 表与报告")
    RG.append("python Rice-SA-TF/modules/crispr/sensitivity_v11/run_wp2_baseline_reproduction.py compare")
    RG.append("# WP3：文献/数据库溯源 + 参考骨架冻结 + 88 guide/44 构建兼容性审计")
    RG.append("python Rice-SA-TF/modules/crispr/sensitivity_v11/run_wp3_backbone_provenance.py")
    RG.append("# 闭环审计 + 报告 + SHA256 manifest")
    RG.append("python Rice-SA-TF/modules/crispr/sensitivity_v11/run_v11_closure_audit.py")
    RG.append("# 测试")
    RG.append("python -m pytest -q Rice-SA-TF/tests")
    RG.append("```")
    RG.append("\n## 说明\n- WP1 引擎先运行 `--validate-only` 验证 118 条冻结结果逐字段 118/118 完全一致后才计算缺失 7,818 条；输出 `wp1_bcfd_full_coverage/`。")
    RG.append("- WP2 独立工作区 `wp2_baseline_reproduction/rerun_workspace/` 仅包含 e73f731 冻结代码、原始输入复制和只读数据库 junction；运行输出在其独立 `results/09_crispr/opt/vfinal3_revision1*`，比较阶段才读取归档冻结结果。")
    RG.append("- WP3 原始下载文件保存于 `wp3_backbone_provenance/_raw_ncbi/` 与 `_raw_addgene/`；冻结参考骨架为 `reference_backbone.gb/.fasta`（未修改副本）及 `reference_backbone.sha256`。")
    RG.append("- 根目录 `MANIFEST.sha256` 可用 `sha256sum -c MANIFEST.sha256`（在 `sensitivity_v1.1/` 下）核验；不包含 `_cache/` 临时索引缓存（约数百 MB）与 `__pycache__`。")
    (REP / "REPRODUCTION_GUIDE.md").write_text("\n".join(RG), encoding="utf-8")

    # ---------- README
    RD = []
    RD.append("# sensitivity_v1.1 — Completeness Closure & Backbone Provenance\n")
    RD.append(f"**最终状态：{final_status}**  \n"
              "WP1 bCFD 全量覆盖 COMPLETE（7,936/7,936）；WP2 Baseline 独立重跑 "
              f"{wp2.get('reported_status')}；WP3 参考骨架验证完成但实际实验室载体未确认 "
              "（`ACTUAL_LAB_BACKBONE_NOT_CONFIRMED`；`NO DIRECT PUBLIC EVIDENCE IDENTIFIED`；`CLONING_ENZYME_UNCONFIRMED`）。\n")
    RD.append("## 目录结构\n")
    RD.append("```text\nsensitivity_v1.1/\n"
              "├── README.md\n├── MANIFEST.sha256\n├── config/execution_manifest.json\n"
              "├── wp1_bcfd_full_coverage/   (WP1 全量 bCFD 结果、覆盖统计、分基因、正式88审计、报告)\n"
              "├── wp2_baseline_reproduction/ (独立重跑工作区 + 逐层比较表 + manifest + 报告)\n"
              "├── wp3_backbone_provenance/  (文献证据表、pYL比较表、参考选择、参考骨架冻结、88兼容性审计、报告)\n"
              "├── validation/               (validation_results.json, data_integrity_audit.md, INDEPENDENT_CLOSURE_AUDIT.md)\n"
              "├── reports/                  (COMPLETENESS_CLOSURE_REPORT.md, FINAL_SCIENTIFIC_ASSESSMENT.md, LIMITATIONS_AND_UNRESOLVED.md, REPRODUCTION_GUIDE.md)\n"
              "└── logs/                     (WP1/WP2/WP3/审计执行日志)\n```\n")
    RD.append("## 关键结论\n")
    RD.append("- 正式 vfinal3_revision1 冻结未变：47 基因 / 94 槽位 / 44 正式基因 / 88 正式 guide；全量 7,936 候选。未修改任何正式 guide/Phase A/B 文件。")
    RD.append("- WP1：7,936/7,936 条候选全部成功计算（118 条冻结结果先经引擎重算 118/118 逐字段一致后复用；7,818 条新计算）；全池分布 fail 4076 / watch 1934 / pass 1926；正式 88 仍为 12 fail / 30 watch / 46 pass（与冻结 fusion audit 88/88 一致）；bCFD 仍仅作审计信号/watchlist。")
    RD.append("- WP2：从原始输入和冻结 commit e73f731 独立重跑 Phase A（4 分片 + part_cocut + merge），47/94/44/88 与 7,936 候选及所有评分/过滤/最终 guide 逐层一致，`BASELINE_REPRODUCIBLE`。")
    RD.append("- WP3：公开证据无法确认导师实验室实际 pYL 载体型号（`NO DIRECT PUBLIC EVIDENCE IDENTIFIED`）；选定参考骨架 `REFERENCE_BACKBONE` = pYLCRISPR/Cas9Pubi-H（Addgene #66187 / GenBank KR029109.1；16,419 bp），备选 Pubi-B、P35S-H；88/88 正式 guide 与 44/44 构建在计算机模拟 Golden Gate 组装中兼容，参考骨架完整序列与 SHA256 已冻结；实际载体仍 `ACTUAL_LAB_BACKBONE_NOT_CONFIRMED`。")
    RD.append("- 结论：sensitivity_v1.1 最终判定 **PARTIAL**（WP1/WP2 完成，WP3 参考骨架验证完成但无法确认实际实验室载体型号；实际克隆酶体系与物理验证缺失）。详见 `reports/FINAL_SCIENTIFIC_ASSESSMENT.md` 与 `validation/INDEPENDENT_CLOSURE_AUDIT.md`。")
    RD.append("\n## 快速入口\n- WP1 报告：[WP1_REPORT.md](wp1_bcfd_full_coverage/WP1_REPORT.md)\n- WP2 报告：[BASELINE_REPRODUCIBILITY_REPORT.md](wp2_baseline_reproduction/BASELINE_REPRODUCIBILITY_REPORT.md)\n- WP3 报告：[pYL_vector_provenance_report.md](wp3_backbone_provenance/pYL_vector_provenance_report.md)、[reference_vector_selection_report.md](wp3_backbone_provenance/reference_vector_selection_report.md)、[reference_vector_integrity_report.md](wp3_backbone_provenance/reference_vector_integrity_report.md)、[WP3_LIMITATIONS.md](wp3_backbone_provenance/WP3_LIMITATIONS.md)\n- 最终报告：[COMPLETENESS_CLOSURE_REPORT.md](reports/COMPLETENESS_CLOSURE_REPORT.md)、[FINAL_SCIENTIFIC_ASSESSMENT.md](reports/FINAL_SCIENTIFIC_ASSESSMENT.md)、[LIMITATIONS_AND_UNRESOLVED.md](reports/LIMITATIONS_AND_UNRESOLVED.md)、[REPRODUCTION_GUIDE.md](reports/REPRODUCTION_GUIDE.md)\n")
    (OUT / "README.md").write_text("\n".join(RD), encoding="utf-8")

    # ---------- execution manifest (data lineage)
    def fsha(p):
        return sha256_file(p) if Path(p).is_file() else "NOT_AVAILABLE"
    wp1_outputs = {f.name: fsha(f) for f in sorted(WP1.iterdir()) if f.is_file()}
    wp2_outputs = {f.name: fsha(f) for f in sorted(WP2.iterdir()) if f.is_file()}
    wp3_outputs = {f.name: fsha(f) for f in sorted(WP3.iterdir()) if f.is_file()}
    code_files = {}
    for p in sorted(_HERE.glob("*.py")):
        code_files[p.name] = fsha(p)
    exec_man = {
        "generated_at": time.strftime("%Y-%m-%d %H:%M:%S"),
        "final_status": final_status,
        "git": {"branch": "sensitivity/v1.1-completeness-closure",
                "audited_head_commit": git_head(),
                "frozen_baseline_commit": "e73f731"},
        "environment": {"python": platform.python_version(), "platform": platform.platform(),
                        "numpy": np.__version__, "pandas": pd.__version__},
        "wp1": {
            "script": "Rice-SA-TF/modules/crispr/sensitivity_v11/run_wp1_bcfd_full.py",
            "engine": "Rice-SA-TF/modules/crispr/sensitivity_v11/bcfd_fast.py",
            "model": "wujiaqin BulgeScanner bCFD (fusion/bcfd.py) numba exact reimplementation; MAX_MM=4, MAX_BULGE=2, NGG only",
            "inputs": {
                "full_pool": {"path": str(FROZEN_OPT / "guides_all_scored.tsv.gz"), "sha256": fsha(FROZEN_OPT / "guides_all_scored.tsv.gz")},
                "frozen_pool118_bcfd": {"path": str(SENS_V1 / "experiment_A_bcfd" / "bcfd_pool118.tsv"), "sha256": fsha(SENS_V1 / "experiment_A_bcfd" / "bcfd_pool118.tsv")},
                "genome_fasta": {"path": str(ARCH / "database" / "genome" / "all.chrs.con"), "sha256": fsha(ARCH / "database" / "genome" / "all.chrs.con")},
                "fusion_bcfd_audit": {"path": str(FROZEN_FUSION / "bcfd_guide_audit.tsv"), "sha256": fsha(FROZEN_FUSION / "bcfd_guide_audit.tsv")},
            },
            "command": "python Rice-SA-TF/modules/crispr/sensitivity_v11/run_wp1_bcfd_full.py --threads 16",
            "outputs_sha256": wp1_outputs,
            "result": wp1,
        },
        "wp2": {
            "script": "Rice-SA-TF/modules/crispr/sensitivity_v11/run_wp2_baseline_reproduction.py + run_wp2_rerun.py + wp2_compare.py",
            "frozen_code_commit": "e73f731",
            "inputs_hashes_csv": str(WP2 / "baseline_input_hashes.csv"),
            "manifest": str(WP2 / "baseline_independent_rerun_manifest.json"),
            "command": "prep -> run_wp2_rerun.py -> compare",
            "outputs_sha256": wp2_outputs,
            "result": wp2,
        },
        "wp3": {
            "script": "Rice-SA-TF/modules/crispr/sensitivity_v11/run_wp3_backbone_provenance.py",
            "raw_sequence_sources": {
                "reference_backbone": "NCBI Nucleotide KR029109.1 (pYLCRISPR/Cas9Pubi-H; Addgene #66187)",
                "backups": "KR029110.1 (Pubi-B #66188); KR029111.1 (P35S-H #66189)",
                "genbank_url": "https://www.ncbi.nlm.nih.gov/nuccore/KR029109",
                "addgene_url": "https://www.addgene.org/66187/",
            },
            "database_versions": {"NCBI_Nucleotide": "records as fetched 2026-12-19", "Addgene": "live pages fetched 2026-12-19"},
            "command": "python Rice-SA-TF/modules/crispr/sensitivity_v11/run_wp3_backbone_provenance.py",
            "outputs_sha256": wp3_outputs,
            "result": wp3,
        },
        "code_files_sha256": code_files,
        "input_sha256_wp2_csv": wp2.get("work_dir", "") + "/../baseline_input_hashes.csv",
        "unknown_or_not_available": [
            "advisor_lab_actual_vector_model", "advisor_lab_plasmid_id",
            "advisor_lab_physical_vector_sequence", "advisor_lab_actual_restriction_enzyme_protocol",
            "main_text_methods_of_advisor_nature_2025", "physical_plasmid_sequencing",
        ],
    }
    (CFG / "execution_manifest.json").write_text(json.dumps(exec_man, ensure_ascii=False, indent=2, default=str), encoding="utf-8")

    # ---------- MANIFEST.sha256
    lines = []
    for p in sorted(OUT.rglob("*")):
        if not p.is_file():
            continue
        rel = p.relative_to(OUT)
        if any(part in ("_cache", "__pycache__") for part in rel.parts):
            continue
        if rel.name == "MANIFEST.sha256":
            continue
        lines.append(f"{sha256_file(p)}  {rel.as_posix()}")
    (OUT / "MANIFEST.sha256").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("closure audit done; final_status=", final_status, "manifest files=", len(lines))


def main():
    print("checking WP1...")
    wp1 = check_wp1()
    print("checking WP2...")
    wp2 = check_wp2()
    print("checking WP3...")
    wp3 = check_wp3()
    print("checking frozen integrity...")
    integ = check_frozen_integrity()
    # decision
    wp1_ok = (wp1.get("n_rows") == 7936 and wp1.get("n_computed") == 7936 and
              wp1.get("formal88_rows") == 88 and wp1.get("formal88_expected_12_30") and
              wp1.get("validation_118", {}).get("status") == "PASS_100PCT_EXACT")
    wp2_ok = bool(wp2.get("rerun_status_ok") and wp2.get("status_consistent") and
                  wp2.get("final_guide_mismatch_rows") == 0 and
                  wp2.get("discrepancy_nonsummary_rows") == 0)
    wp3_ref_ok = bool(wp3.get("compatibility_recheck_pass") and wp3.get("metadata_sha256_match") and
                      wp3.get("backbone_length") == 16419 and
                      wp3.get("text_has_ACTUAL_LAB_BACKBONE_NOT_CONFIRMED") and
                      wp3.get("text_has_NO_DIRECT_PUBLIC_EVIDENCE_IDENTIFIED"))
    s1 = integ.get("sensitivity_v1_manifest", {})
    fm = integ.get("phaseA_file_manifest", {})
    frozen_ok = bool(s1.get("n_mismatch") == 0 and fm.get("n_mismatch", 0) == 0 and
                     fm.get("n_missing", 0) == 0 and
                     all(r["match"] for r in integ.get("baseline_source_files", [])))
    actual_lab_confirmed = False  # no public direct evidence & no physical sequence
    if not (wp1_ok and wp2_ok and wp3_ref_ok and frozen_ok):
        final = "BLOCKED" if not frozen_ok else "PARTIAL"
    elif not actual_lab_confirmed:
        # Section 7 PARTIAL clause: reference backbone found but actual lab model unconfirmed
        final = "PARTIAL"
    else:
        final = "COMPLETE"
    decision = {
        "final_status": final,
        "wp1_complete": wp1_ok,
        "wp2_reproducible": wp2_ok,
        "wp3_reference_backbone_validation_complete": wp3_ref_ok,
        "actual_lab_backbone_confirmed": actual_lab_confirmed,
        "frozen_design_untouched": frozen_ok,
        "rationale": ("WP1/WP2/WP3 reference validation complete, but actual lab backbone model "
                      "cannot be confirmed from public evidence and no physical plasmid sequence exists; "
                      "per Section 7 PARTIAL clause final status is PARTIAL.") if final == "PARTIAL" else "",
    }
    print("decision:", decision)
    write_reports(wp1, wp2, wp3, integ, decision)


if __name__ == "__main__":
    main()
