"""Regenerate the finite certificates and compare their exact output."""
import difflib
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
CHECKS = [
    (["core/verify_paths.py"], "core/verify_paths.log"),
    (["symmetry/check.py", "symmetry/cyclic.py"], "symmetry/exact.log"),
    (["core/projection.py"], "core/projection.log"),
    (["actual/native_torsion.py"], "actual/native_torsion.log"),
    (["paths/check.py"], "paths/exact.log"),
    (["freedom/verify.py"], "freedom/exact.log"),
    (["growthrank/averaging.py"], "growthrank/averaging.log"),
]

def main():
    import sympy
    print(f"Python {sys.version.split()[0]}, SymPy {sympy.__version__}", flush=True)
    for scripts, log in CHECKS:
        actual = []
        for script in scripts:
            result = subprocess.run(
                [sys.executable, "-B", str(ROOT / script)], cwd=ROOT,
                stdout=subprocess.PIPE, text=True, check=True,
            )
            actual.append(result.stdout)
        observed = "".join(actual)
        expected = (ROOT / log).read_text()
        if observed != expected:
            delta = difflib.unified_diff(
                expected.splitlines(True), observed.splitlines(True),
                fromfile=log, tofile="recomputed",
            )
            sys.stderr.writelines(delta)
            raise SystemExit(1)
        print(f"PASS {' + '.join(scripts)} -> {log}", flush=True)
    print("All seven finite output comparisons passed.", flush=True)

if __name__ == "__main__":
    main()
