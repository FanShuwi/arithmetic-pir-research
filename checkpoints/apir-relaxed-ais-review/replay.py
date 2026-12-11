"""Replay the pinned check suite and the four independent review fixtures."""
from pathlib import Path
import subprocess
import sys

root = Path(__file__).resolve().parent
checks = (
    (root.parent / "apir-relaxed-ais-round" / "replay.py", root / "upstream.log"),
    (root / "moments" / "check.py", root / "moments" / "exact.log"),
    (root / "recursive" / "check_recursion.py", root / "recursive" / "exact.log"),
    (root / "small" / "check.py", root / "small" / "exact.log"),
    (root / "fallback" / "check_cover.py", root / "fallback" / "exact.log"),
)
for script, log in checks:
    result = subprocess.run([sys.executable, "-B", script.name], cwd=script.parent,
                            check=True, capture_output=True)
    if result.stdout != log.read_bytes():
        raise SystemExit(f"mismatch in {script.parent.name}/{script.name}")
    print(f"{script.parent.name}/{script.name}: matches")
