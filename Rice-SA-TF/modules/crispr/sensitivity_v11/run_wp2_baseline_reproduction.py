# -*- coding: utf-8 -*-
"""WP2 of sensitivity_v1.1: independent rerun of frozen vfinal3_revision1
Phase A from raw inputs using commit e73f731 in an isolated staging tree.

Subcommands:
  prep    : create isolated rerun_workspace with frozen code (git show e73f731),
            raw input copies, database junction, input hashes and manifest.
  compare : compare independent rerun outputs against frozen archived outputs
            layer by layer; write all WP2 deliverables and report.

The staging tree never sees the archived frozen results as outputs; after
the rerun finishes, comparison reads frozen files only for read-only
verification.
"""
from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import os
import platform
import shutil
import subprocess
import sys
import time
import zipfile
from datetime import datetime
from pathlib import Path

import numpy as np
import pandas as pd

_HERE = Path(__file__).resolve().parent
REPO = _HERE.parents[3]
_DEFAULT_ARCH = _HERE.parents[3].parent / "local_archive" / "Rice-SA-TF"
ARCH = Path(os.environ.get("SENS_ARCHIVE", str(_DEFAULT_ARCH)))
OUT_ROOT = ARCH / "results" / "sensitivity_v1.1"
WP2 = OUT_ROOT / "wp2_baseline_reproduction"
STAGE = WP2 / "rerun_workspace"
CODE_ROOT = STAGE / "Rice-SA-TF"
FROZEN_COMMIT = "e73f731"
FROZEN_ROOT = ARCH / "results" / "09_crispr" / "daijunwei"
FROZEN_OPT = FROZEN_ROOT / "opt" / "vfinal3_revision1"
FROZEN_PHASEA = FROZEN_ROOT / "phaseA_vfinal3_revision1"
FROZEN_PHASEB = FROZEN_ROOT / "phaseB_vfinal3_revision1"
RERUN_PARTS = CODE_ROOT / "results" / "09_crispr" / "opt" / "vfinal3_revision1_parts"
RERUN_OPT = CODE_ROOT / "results" / "09_crispr" / "opt" / "vfinal3_revision1"
LOGS = OUT_ROOT / "logs"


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


def run_cmd(args, cwd, logf):
    logf.write(f"$ {' '.join(str(x) for x in args)}  (cwd={cwd})\n")
    logf.flush()
    p = subprocess.run([str(x) for x in args], cwd=str(cwd), capture_output=True,
                       text=True, encoding="utf-8", errors="replace")
    logf.write(p.stdout[-4000:] + "\n")
    if p.stderr:
        logf.write("STDERR: " + p.stderr[-2000:] + "\n")
    logf.write(f"exit={p.returncode}\n")
    logf.flush()
    if p.returncode != 0:
        raise RuntimeError(f"command failed ({p.returncode}): {args}")
    return p


def prep():
    WP2.mkdir(parents=True, exist_ok=True)
    STAGE.mkdir(parents=True, exist_ok=True)
    LOGS.mkdir(parents=True, exist_ok=True)
    log_path = LOGS / "wp2_prep.log"
    with open(log_path, "a", encoding="utf-8") as logf:
        logf.write(f"\n[{datetime.now().strftime('%Y-%m-%d %H:%M:%S')}] === WP2 prep ===\n")
        # 1. extract frozen code from commit
        if CODE_ROOT.exists():
            # remove only generated results if re-prepping; keep code if complete
            pass
        zip_path = WP2 / "_stage" / "code_e73f731.zip"
        zip_path.parent.mkdir(parents=True, exist_ok=True)
        if not zip_path.is_file() or zip_path.stat().st_size < 1000:
            if zip_path.is_file():
                zip_path.unlink()
            run_cmd(["git", "archive", "--format=zip", "--output", str(zip_path),
                     FROZEN_COMMIT, "Rice-SA-TF/modules", "Rice-SA-TF/config",
                     "Rice-SA-TF/environment", "Rice-SA-TF/run_pipeline.py"], REPO, logf)
        # clear code tree then extract fresh
        if CODE_ROOT.exists():
            shutil.rmtree(CODE_ROOT)
        CODE_ROOT.mkdir(parents=True, exist_ok=True)
        with zipfile.ZipFile(zip_path) as z:
            z.extractall(CODE_ROOT.parent)  # zip paths start with Rice-SA-TF/
        # deepspcas9.onnx is not in git object store (binary model preserved in workspace)
        model_src = REPO / "Rice-SA-TF" / "modules" / "crispr" / "data" / "deepspcas9.onnx"
        model_dst = CODE_ROOT / "modules" / "crispr" / "data" / "deepspcas9.onnx"
        shutil.copyfile(model_src, model_dst)
        # 2. raw results inputs
        res_root = CODE_ROOT / "results"
        for rel in ["08_homology/candidate_homology_summary.tsv",
                    "08_homology/homologs_per_TF.tsv",
                    "09_crispr/other_family_high_assoc/phaseA/candidates_input.tsv",
                    "09_crispr/other_family_high_assoc/homologs_per_TF.tsv"]:
            src = ARCH / "results" / rel
            dst = res_root / rel
            dst.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(src, dst)
        phylo_src = ARCH / "results" / "07_phylogeny"
        for d in sorted(phylo_src.iterdir()):
            mf = d / "members.tsv"
            if mf.is_file():
                dst = res_root / "07_phylogeny" / d.name / "members.tsv"
                dst.parent.mkdir(parents=True, exist_ok=True)
                shutil.copyfile(mf, dst)
        # 3. database junction
        db_dst = CODE_ROOT / "database"
        db_src = ARCH / "database"
        if db_dst.exists() or db_dst.is_symlink():
            if db_dst.is_dir() and not db_dst.is_symlink():
                # check if junction: removing a junction with rmdir does not delete target
                try:
                    os.rmdir(db_dst)
                except OSError:
                    shutil.rmtree(db_dst)
        if not db_dst.exists():
            r = subprocess.run(["cmd", "/c", "mklink", "/J", str(db_dst), str(db_src)],
                               capture_output=True, text=True, encoding="utf-8", errors="replace")
            logf.write(r.stdout + r.stderr + "\n")
            if not db_dst.exists():
                raise RuntimeError("failed to create database junction")
        # ensure results/09_crispr/opt fresh (remove stale rerun outputs if any)
        opt_dir = CODE_ROOT / "results" / "09_crispr" / "opt"
        if opt_dir.exists():
            shutil.rmtree(opt_dir)
        opt_dir.mkdir(parents=True, exist_ok=True)
        # 4. input hashes
        rows = []
        inputs = [
            ("database/genome/all.chrs.con", "genome_fasta", "3c12b8583312250221d24c30d1634f85"),
            ("database/annotation/all.gff3", "annotation_gff3", "4a8e0be436e73bdf85baa362947c6dba"),
            ("database/annotation/all.pfam", "pfam_hmm", "f5d230c77118f0b1df5f2db7a90bd87e"),
            ("database/annotation/all.interpro", "interpro", "b1d7466f578d119db3b1a48ef1c1bdbf"),
            ("database/annotation/all.locus_brief_info.7.0", "locus_brief", "27c3a5759da8ae9ef3fbd0dfebb9cd85"),
            ("database/annotation/all.GOSlim_assignment", "goslim", "743b6166e5f723af13e4413dcd3797dd"),
            ("results/08_homology/candidate_homology_summary.tsv", "candidate_homology_summary", "05ff5922ced781bdd83dc5ba68d35100"),
            ("results/08_homology/homologs_per_TF.tsv", "homologs_per_TF", "5bc021c58e58d091fff97a6282a57cc7"),
            ("source_workspace:modules/crispr/data/deepspcas9.onnx", "deepspcas9_model", "5bec3f065f73480784bb3a1c974e1edf"),
        ]
        for rel, role, exp_md5 in inputs:
            if rel.startswith("source_workspace:"):
                p = REPO / "Rice-SA-TF" / rel.split(":", 1)[1]
            else:
                p = ARCH / rel
            rows.append({
                "file": rel, "role": role, "bytes": p.stat().st_size,
                "md5": md5_file(p), "sha256": sha256_file(p),
                "expected_md5_from_version_info": exp_md5,
                "matches_version_info_md5": "yes" if md5_file(p) == exp_md5 else "no",
                "source_path": str(p),
            })
        # add model files/data tracked in frozen code
        for rel in ["Rice-SA-TF/modules/crispr/data/cfd_data.json",
                    "Rice-SA-TF/modules/crispr/data/rs2_model_nopos.json"]:
            p = CODE_ROOT.parent / rel
            rows.append({"file": rel, "role": "frozen_code_model", "bytes": p.stat().st_size,
                         "md5": md5_file(p), "sha256": sha256_file(p),
                         "expected_md5_from_version_info": "",
                         "matches_version_info_md5": "n/a", "source_path": str(p)})
        for p in sorted((CODE_ROOT / "modules" / "crispr" / "data" / "crispr_bulge").glob("*")):
            if p.is_file():
                rel = str(p.relative_to(CODE_ROOT.parent))
                rows.append({"file": rel, "role": "frozen_code_model", "bytes": p.stat().st_size,
                             "md5": md5_file(p), "sha256": sha256_file(p),
                             "expected_md5_from_version_info": "",
                             "matches_version_info_md5": "n/a", "source_path": str(p)})
        # phylo members
        for p in sorted((res_root / "07_phylogeny").glob("*/members.tsv")):
            rel = str(p.relative_to(CODE_ROOT.parent)) if p.is_relative_to(CODE_ROOT.parent) else str(p)
            rows.append({"file": rel, "role": "phylogeny_members_input", "bytes": p.stat().st_size,
                         "md5": md5_file(p), "sha256": sha256_file(p),
                         "expected_md5_from_version_info": "",
                         "matches_version_info_md5": "n/a", "source_path": str(p)})
        ih = pd.DataFrame(rows)
        ih.to_csv(WP2 / "baseline_input_hashes.csv", index=False)
        # manifest
        man = {
            "frozen_code_commit": FROZEN_COMMIT,
            "frozen_baseline_version": "vfinal3_revision1",
            "work_dir": str(STAGE),
            "code_zip_sha256": sha256_file(zip_path),
            "database_source_junction": str(ARCH / "database"),
            "raw_inputs_copied": True,
            "frozen_results_visible_to_stage": False,
            "model_file": {"name": "deepspcas9.onnx", "sha256": sha256_file(model_dst),
                           "md5": md5_file(model_dst), "bytes": model_dst.stat().st_size,
                           "note": "binary model not stored in git tree e73f731; copied from workspace, md5 matches version_info 5bec3f065f73480784bb3a1c974e1edf"},
            "prepared_at": time.strftime("%Y-%m-%d %H:%M:%S"),
            "n_input_files_hashed": int(len(ih)),
        }
        (WP2 / "baseline_independent_rerun_manifest.json").write_text(
            json.dumps(man, ensure_ascii=False, indent=2), encoding="utf-8")
        print("prep done. stage=", STAGE)
        print("files hashed:", len(ih))
        bad = ih[ih["matches_version_info_md5"] == "no"]
        if len(bad):
            print("WARNING md5 mismatch vs version_info:")
            print(bad[["file", "md5", "expected_md5_from_version_info"]].to_string())


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=["prep", "compare"])
    args = ap.parse_args()
    if args.cmd == "prep":
        prep()
    else:
        from wp2_compare import compare_main
        compare_main()
