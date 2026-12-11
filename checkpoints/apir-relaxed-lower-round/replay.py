"""Recheck this lower-bound checkpoint and its three baseline dependencies."""

import os
from pathlib import Path
import subprocess
import sys


def verify(folder):
    proc = subprocess.run(
        [sys.executable, "-B", "check.py"],
        cwd=folder,
        env={**os.environ, "PYTHONHASHSEED": "0"},
        stdout=subprocess.PIPE,
        check=True,
    )
    if proc.stdout != (folder / "exact.log").read_bytes():
        raise RuntimeError(f"replay output differs in {folder.name}")
    print(f"verified {folder.parent.name}/{folder.name}", flush=True)


def main():
    here = Path(__file__).resolve().parent
    baseline = here.parent / "apir-relaxed-ais-round"
    if not baseline.is_dir():
        baseline = here.parent / "relaxed"
    for name in ("robust", "errors", "ambient"):
        verify(baseline / name)
    for name in ("bridge", "trade", "count", "names", "geometry", "boolean", "char"):
        verify(here / name)


if __name__ == "__main__":
    main()
