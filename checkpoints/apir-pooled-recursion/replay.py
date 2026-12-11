"""Recompute each exact check and compare it to its archived output."""
from pathlib import Path
from subprocess import run
import sys

root = Path(__file__).resolve().parent
checks = [
    ("tagged", "check.py", "exact.log"),
    ("seven", "check.py", "exact.log"),
    ("period", "check.py", "exact.log"),
    ("period", "growing.py", "growing.log"),
]
for topic, script, log in checks:
    folder = root / topic
    result = run([sys.executable, "-B", script], cwd=folder, check=True,
                 capture_output=True, text=True)
    if result.stdout != (folder / log).read_text():
        raise SystemExit(f"{topic}/{script}: output differs from the archived log")
    print(f"[{topic}/{script}]", flush=True)
    print(result.stdout, end="", flush=True)
