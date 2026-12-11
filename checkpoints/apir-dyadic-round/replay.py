"""Reproduce archived exact outputs with the standard library alone."""
import difflib
from pathlib import Path
import subprocess
import sys

checks = [
    ("symmetry/check.py", "symmetry/exact.log"),
    ("symmetry/density.py", "symmetry/density.log"),
    ("scores/cyclic_check.py", "scores/cyclic.log"),
    ("scores/check.py", "scores/exact.log"),
    ("scales/check.py", "scales/exact.log"),
    ("spectral/check.py", "spectral/exact.log"),
]
root = Path(__file__).resolve().parent
for script, logfile in checks:
    result = subprocess.run([sys.executable, "-B", str(root / script)], cwd=root,
                            text=True, stdout=subprocess.PIPE, check=True)
    expected = (root / logfile).read_text()
    if result.stdout != expected:
        sys.exit("".join(difflib.unified_diff(expected.splitlines(True),
                                              result.stdout.splitlines(True),
                                              fromfile=logfile, tofile=script)))
    print(f"PASS {script} -> {logfile}")
