"""Check the exact native arithmetic, moment identities and lower-bound examples."""
from pathlib import Path
import subprocess
import sys


ROOT = Path(__file__).resolve().parent
CHECKS = ("gate", "packing", "queries", "randupper", "terminal", "robust", "errors", "ambient")


def main():
    for name in CHECKS:
        directory = ROOT / name
        output = subprocess.check_output([sys.executable, "-B", "check.py"], cwd=directory)
        if output != (directory / "exact.log").read_bytes():
            raise SystemExit(f"{name}: output differs from exact.log")
        print(f"{name}: exact.log matches")


if __name__ == "__main__":
    main()
