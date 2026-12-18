# -*- coding: utf-8 -*-
"""Run the frozen vfinal3_revision1 Phase A parts in the isolated WP2 staging
workspace, then the targeted co-cut part and the frozen merge script.

All commands use the frozen commit e73f731 code extracted into
rerun_workspace/Rice-SA-TF; results are written only inside that staging tree.
"""
from __future__ import annotations

import json
import os
import subprocess
import sys
import time
from datetime import datetime
from pathlib import Path

_HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(_HERE))
from run_wp2_baseline_reproduction import (  # noqa: E402
    CODE_ROOT, LOGS, RERUN_OPT, RERUN_PARTS, STAGE, WP2,
)


def run(args, log_path, cwd=CODE_ROOT):
    env = dict(os.environ)
    env["PYTHONIOENCODING"] = "utf-8"
    with open(log_path, "w", encoding="utf-8") as fh:
        fh.write(f"$ {' '.join(str(x) for x in args)}  cwd={cwd}\n")
        fh.write(f"start={datetime.now().strftime('%Y-%m-%d %H:%M:%S')}\n")
        fh.flush()
        p = subprocess.run([str(x) for x in args], cwd=str(cwd), env=env,
                           stdout=fh, stderr=subprocess.STDOUT)
        fh.write(f"\nend={datetime.now().strftime('%Y-%m-%d %H:%M:%S')} exit={p.returncode}\n")
    return p.returncode


def main():
    LOGS.mkdir(parents=True, exist_ok=True)
    RERUN_PARTS.mkdir(parents=True, exist_ok=True)
    script = CODE_ROOT / "modules" / "crispr" / "vfinal3r1_run_part.py"
    part_procs = []
    t0 = time.time()
    for i in range(4):
        out_dir = RERUN_PARTS / f"part{i}"
        logp = LOGS / f"wp2_part{i}.log"
        env = dict(os.environ)
        env["PYTHONIOENCODING"] = "utf-8"
        fh = open(logp, "w", encoding="utf-8")
        fh.write(f"$ {sys.executable} {script} --part {i} --nparts 4 --out-dir {out_dir}\n")
        fh.write(f"start={datetime.now().strftime('%Y-%m-%d %H:%M:%S')}\n")
        fh.flush()
        p = subprocess.Popen([sys.executable, str(script), "--part", str(i),
                              "--nparts", "4", "--out-dir", str(out_dir)],
                             cwd=str(CODE_ROOT), env=env, stdout=fh, stderr=subprocess.STDOUT)
        part_procs.append((i, p, fh, logp))
    status = {"parts": {}, "started_at": time.strftime("%Y-%m-%d %H:%M:%S")}
    ok_all = True
    for i, p, fh, logp in part_procs:
        rc = p.wait()
        fh.write(f"\nend={datetime.now().strftime('%Y-%m-%d %H:%M:%S')} exit={rc}\n")
        fh.close()
        status["parts"][f"part{i}"] = {"exit_code": rc,
                                       "seconds": round(time.time() - t0, 1)}
        print(f"part{i} exit={rc} elapsed={time.time() - t0:.0f}s", flush=True)
        ok_all &= rc == 0
    if ok_all:
        cocut_dir = RERUN_PARTS / "part_cocut"
        rc = run([sys.executable, script, "--part", "99", "--out-dir", str(cocut_dir),
                  "--loci", "LOC_Os03g20310,LOC_Os07g48820"],
                 LOGS / "wp2_part_cocut.log")
        status["parts"]["part_cocut"] = {"exit_code": rc,
                                         "seconds": round(time.time() - t0, 1)}
        print(f"part_cocut exit={rc}", flush=True)
        ok_all &= rc == 0
    else:
        status["parts"]["part_cocut"] = {"exit_code": None, "note": "skipped due to part failure"}
    if ok_all:
        merge_script = CODE_ROOT / "modules" / "crispr" / "vfinal3r1_merge.py"
        rc = run([sys.executable, merge_script], LOGS / "wp2_merge.log")
        status["merge"] = {"exit_code": rc, "seconds": round(time.time() - t0, 1)}
        print(f"merge exit={rc}", flush=True)
        ok_all &= rc == 0
    else:
        status["merge"] = {"exit_code": None, "note": "skipped due to part failure"}
    status["finished_at"] = time.strftime("%Y-%m-%d %H:%M:%S")
    status["total_seconds"] = round(time.time() - t0, 1)
    status["ok"] = bool(ok_all)
    sp = WP2 / "_stage" / "rerun_status.json"
    sp.parent.mkdir(parents=True, exist_ok=True)
    sp.write_text(json.dumps(status, ensure_ascii=False, indent=2), encoding="utf-8")
    print("WP2 rerun finished ok=", ok_all, "seconds=", status["total_seconds"], flush=True)
    sys.exit(0 if ok_all else 2)


if __name__ == "__main__":
    main()
