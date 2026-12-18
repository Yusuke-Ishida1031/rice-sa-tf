"""Replay the personal MVP without writing into shared result paths."""

import argparse
import subprocess
import sys
import tempfile
from pathlib import Path
from time import perf_counter

HERE = Path(__file__).resolve().parent
PROJECT = HERE.parents[2]
RESULTS = PROJECT / "results" / "09_crispr" / "liu-112"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out-dir", type=Path, help="A new output directory")
    args = parser.parse_args()
    if args.out_dir is None:
        out = Path(tempfile.mkdtemp(prefix="rice-crispr-liu-112-"))
    else:
        out = args.out_dir.resolve()
        if out.is_relative_to(PROJECT) and not out.is_relative_to(RESULTS):
            parser.error("repository outputs must stay within the personal results directory")
        out.mkdir(parents=True, exist_ok=False)
    print(f"Output: {out}", flush=True)

    started = perf_counter()
    baseline = (
        "import sys; sys.path.insert(0, sys.argv[1]); "
        "import design_coknock as baseline; "
        "baseline.OUT_SUBDIR = sys.argv[2]; baseline.main()"
    )
    stages = [
        ("baseline", ["-c", baseline, HERE.parent, out / "baseline"]),
        ("round 1", [HERE / "iterate_wrky_coknock.py", "--baseline", out / "baseline",
                     "--out-dir", out / "iteration1"]),
        ("round 2", [HERE / "compare_wrky_combinations.py", "--iteration1", out / "iteration1",
                     "--out-dir", out / "iteration2"]),
        ("round 5", [HERE / "optimize_wrky_joint_risk.py", "--iteration2", out / "iteration2",
                     "--out-dir", out / "iteration5"]),
    ]
    for stage, command in stages:
        tick = perf_counter()
        print(f"Start {stage}", flush=True)
        subprocess.run([sys.executable, "-B", "-u", *map(str, command)], check=True)
        print(f"End {stage}: {perf_counter() - tick:.2f} s", flush=True)
    print(f"Total: {perf_counter() - started:.2f} s", flush=True)


if __name__ == "__main__":
    main()
