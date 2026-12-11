"""Run this checkpoint's certificate programs and compare their exact printed results."""
import argparse
import difflib
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
CHECKS = (
    ("lift/check.py", "lift/exact.log"),
    ("tensor/check.py", "tensor/exact.log"),
    ("operator/check.py", "operator/rectangle.log"),
    ("operator/choices.py", "operator/choices.log"),
    ("operator/radon.py", "operator/radon.log"),
    ("bundles/check.py", "bundles/exact.log"),
    ("adaptive/check.py", "adaptive/exact.log"),
    ("adaptive/dense_check.py", "adaptive/dense.log"),
    ("adaptive/affine_check.py", "adaptive/affine.log"),
    ("local-update/check.py", "local-update/exact.log"),
)
LEAN = ("lift/Tagged.lean", "tensor/TensorGlue.lean", "operator/Cycle.lean",
        "adaptive/Flat.lean", "bundles/ForcedCut.lean")


def exact(python, script, log):
    output = subprocess.check_output([python, "-B", str(ROOT / script)], cwd=ROOT)
    expected = (ROOT / log).read_bytes()
    if expected != output:
        sys.stderr.writelines(difflib.unified_diff(
            expected.decode().splitlines(True), output.decode().splitlines(True),
            fromfile=log, tofile=script))
        raise SystemExit(1)
    print("verified", script, flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--flint-python", help="also repeat the earlier HNF test using this Python with python-flint")
    parser.add_argument("--lake-wrapper", help="also compile the five Lean units in a pinned Mathlib environment")
    parser.add_argument("--only-lean", action="store_true", help="skip the Python checks")
    args = parser.parse_args()
    if args.only_lean and not args.lake_wrapper:
        parser.error("--only-lean requires --lake-wrapper")
    if not args.only_lean:
        for script, log in CHECKS:
            exact(sys.executable, script, log)
        if args.flint_python:
            exact(args.flint_python, "prior/replay.py", "prior/exact.log")
    if args.lake_wrapper:
        subprocess.run([args.lake_wrapper, "env", "lean", "--version"], check=True)
        for script in LEAN:
            print("lake env lean", script, flush=True)
            result = subprocess.run([args.lake_wrapper, "env", "lean", str(ROOT / script)])
            print("exit_code", result.returncode, flush=True)
            result.check_returncode()


if __name__ == "__main__":
    main()
