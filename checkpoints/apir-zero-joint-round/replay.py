"""Run the finite checks and compare their stdout with the committed logs."""
import subprocess
import sys
from pathlib import Path

base = Path(__file__).resolve().parent
if not __debug__ or sys.version_info < (3, 10):
    raise SystemExit("Use Python >= 3.10 with assertions enabled")
for name in ("joint", "cyclic", "codes", "fiber"):
    folder = base / name
    result = subprocess.run([sys.executable, "-B", "check.py"], cwd=folder,
                            capture_output=True, check=False)
    if result.returncode or result.stdout != (folder / "exact.log").read_bytes():
        sys.stderr.buffer.write(result.stderr)
        sys.stderr.buffer.write(result.stdout)
        raise SystemExit(f"{name}: check or byte comparison failed")
    print(f"{name}: matches exact.log ({len(result.stdout.splitlines())} lines)")
