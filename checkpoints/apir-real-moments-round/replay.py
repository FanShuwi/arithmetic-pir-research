"""Re-run the exact checks in this checkpoint and compare to recorded output."""
from pathlib import Path
import subprocess
import sys


ROOT = Path(__file__).resolve().parent
CHECKS = (
    ("scalar/check.py", "scalar/exact.log"),
    ("physical/check.py", "physical/exact.log"),
    ("physical/extensions.py", "physical/extensions.log"),
    ("newton/check.py", "newton/exact.log"),
    ("coded/parity_check.py", "coded/parity.log"),
    ("coded/ternary_check.py", "coded/ternary.log"),
    ("no_flatten_check.py", "no_flatten.log"),
    ("cover_check.py", "cover.log"),
    ("virtual_check.py", "virtual.log"),
    ("lifts/check.py", "lifts/exact.log"),
    ("lifts/cyclic_check.py", "lifts/cyclic.log"),
    ("matrix/check.py", "matrix/exact.log"),
    ("window/check.py", "window/exact.log"),
)


if __name__ == "__main__":
    for script, reference in CHECKS:
        actual = subprocess.check_output([sys.executable, "-B", str(ROOT/script)], cwd=ROOT)
        if actual != (ROOT/reference).read_bytes():
            raise SystemExit(f"Output mismatch for {script} against {reference}")
        print(f"verified {script}", flush=True)
