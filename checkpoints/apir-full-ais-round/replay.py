"""Run the finite exact checks and compare their output to the archived logs."""
from pathlib import Path
import subprocess
import sys


ROOT = Path(__file__).resolve().parent
CHECKS = ("frequency", "frobenius", "generic", "native", "pack", "splice", "tangent")


def main():
    for name in CHECKS:
        folder = ROOT / name
        output = subprocess.check_output([sys.executable, "-B", "check.py"], cwd=folder)
        if output != (folder / "exact.log").read_bytes():
            raise SystemExit(f"{name}: output differs from exact.log")
        print(f"{name}: exact.log matches")


if __name__ == "__main__":
    main()
