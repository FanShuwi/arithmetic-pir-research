"""Recompute each exact certificate and compare stdout with its archived output."""
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
CHECKS = [
    ("mv/check.py", "exact.log"),
    ("cross/slots.py", "exact.log"),
    ("layers/certificate.py", "certificate.log"),
    ("layers/integer.py", "integer.log"),
    ("layers/exceptions.py", "exceptions.log"),
    ("layers/binary_stack.py", "binary_stack.log"),
    ("nonlin/cuts.py", "cuts.log"),
    ("nonlin/check.py", "exact.log"),
    ("nonlin/restriction.py", "restriction.log"),
    ("series/check.py", "exact.log"),
    ("code/check.py", "exact.log"),
    ("lattice/check.py", "exact.log"),
    ("lattice/sparse.py", "sparse.log"),
    ("lattice/wronskian.py", "wronskian.log"),
    ("orbit/check.py", "exact.log"),
    ("shift/verify_group.py", "exact.log"),
]

def main():
    for script, saved in CHECKS:
        path = ROOT / script
        actual = subprocess.run(
            [sys.executable, "-B", str(path)],
            cwd=path.parent, capture_output=True, check=True,
        ).stdout
        if actual != path.with_name(saved).read_bytes():
            raise SystemExit(f"Output differs from the archived certificate for {script}")
        print(f"PASS {script}", flush=True)

if __name__ == "__main__":
    main()
