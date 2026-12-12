"""Run only the five local exact checks. Requires Python >= 3.10 and NumPy."""
import difflib
from pathlib import Path
import subprocess
import sys

root = Path(__file__).resolve().parent
for sub in ("zeropath", "refine", "large", "sampling", "boolean"):
    here = root / sub
    result = subprocess.run([sys.executable, "-B", "-E", "check.py"],
                            cwd=here, stdout=subprocess.PIPE, check=True)
    expected = (here / "exact.log").read_bytes()
    if result.stdout != expected:
        print("".join(difflib.unified_diff(
            expected.decode().splitlines(True), result.stdout.decode().splitlines(True),
            fromfile=sub + "/exact.log", tofile=sub + "/rerun")))
        raise SystemExit(1)
    print(sub, len(expected.splitlines()), "lines, exact match", flush=True)
