"""Run only this checkpoint's independent exact checks, and compare raw bytes."""
import difflib
from pathlib import Path
import subprocess
import sys

root = Path(__file__).resolve().parent
for directory in ("readout", "uniqueness", "shared-data", "symbolic", "geometry", "integral", "precision"):
    case = root / directory
    actual = subprocess.check_output([sys.executable, "-B", str(case / "check.py")], cwd=case)
    expected = (case / "exact.log").read_bytes()
    if actual != expected:
        delta = difflib.unified_diff(expected.decode().splitlines(True),
                                    actual.decode().splitlines(True),
                                    fromfile="archived", tofile="replayed")
        sys.exit(directory + "\n" + "".join(delta))
    print(f"{directory}: matched")
