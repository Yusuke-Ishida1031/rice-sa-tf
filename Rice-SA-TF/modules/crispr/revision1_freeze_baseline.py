# -*- coding: utf-8 -*-
"""Record md5 baseline of every file in the frozen vfinal2/vfinal3 result dirs.

Read-only history protection for vfinal3_revision1: the generated JSON is
consumed by tests (frozen-history check) to prove no historical file changed.
Run once at revision1 workspace setup; re-run only to extend the baseline.
"""
import hashlib
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results" / "09_crispr"
OUT = BASE / "phaseA_vfinal3_revision1" / "frozen_baseline_md5.json"

PROTECTED = [
    BASE / "opt" / "vfinal2",
    BASE / "phaseB_vfinal2",
    BASE / "phaseB_vfinal2_revision",
    BASE / "phaseB_vfinal2_revision_audit",
    BASE / "opt" / "vfinal3",
    BASE / "opt" / "vfinal3_parts",
    BASE / "phaseA_vfinal3",
    BASE / "phaseB_vfinal3",
    BASE / "phaseB_vfinal3_audit",
    BASE / "phaseB_vfinal3_review",
]
# top-level historical deliverables of the vfinal3 round (reconciliation /
# manual_review reports that live directly under phaseA_vfinal3 are already
# covered by the dir walk; explicit loose files listed for safety)
EXTRA_FILES = [
    BASE / "manual_review",
]


def md5(p):
    h = hashlib.md5()
    with open(p, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main():
    rec = {}
    roots = list(PROTECTED) + [d for d in EXTRA_FILES if d.exists()]
    for d in roots:
        if not d.exists():
            print("WARN missing protected dir:", d)
            continue
        for f in sorted(d.rglob("*")):
            if f.is_file():
                rec[str(f.relative_to(ROOT)).replace("\\", "/")] = md5(f)
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(
        {"generated_for": "vfinal3_revision1", "n_files": len(rec),
         "files": rec}, indent=1, sort_keys=True), encoding="utf-8")
    print("baseline files:", len(rec), "->", OUT.relative_to(ROOT))


if __name__ == "__main__":
    sys.exit(main())
