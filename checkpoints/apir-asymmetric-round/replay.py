"""Replay local certificate computations in the private archive, without modifying expected logs."""
import difflib
from pathlib import Path
import subprocess
import sys

import flint
import sympy

ROOT = Path(__file__).resolve().parent
CHECKS = [
    ("actual/basis.py", "actual/basis.log"),
    ("sym/first_row.py", "sym/exact.log"),
    ("actual/power_star.py", "actual/exact.log"),
    ("positive/triad.py", "positive/exact.log"),
    ("box/mini.py", "box/mini.log"),
    ("integral/flow_test.py", "integral/flow_test.log"),
]


def main():
    print(f"Python {sys.version.split()[0]}, SymPy {sympy.__version__}, "
          f"python-flint {flint.__version__}", flush=True)
    for program, log in CHECKS:
        result = subprocess.run(
            [sys.executable, "-B", str(ROOT / program)], cwd=ROOT,
            text=True, check=True, stdout=subprocess.PIPE,
        )
        expected = (ROOT / log).read_text()
        if expected != result.stdout:
            sys.stderr.writelines(difflib.unified_diff(
                expected.splitlines(True), result.stdout.splitlines(True),
                fromfile=log, tofile="recomputed",
            ))
            raise SystemExit(1)
        print(f"PASS {program} -> {log}", flush=True)


if __name__ == "__main__":
    main()
