"""Run the finite checks, compare complete stdout, and audit local file links."""
import difflib
import os
from pathlib import Path
import re
import subprocess
import sys

ROOT = Path(__file__).resolve().parent


def replay():
    if not __debug__:
        raise SystemExit("Run without -O")
    files = sorted(p for p in ROOT.glob("*.py") if p.name != "replay.py")
    assert {p.stem for p in files} == {p.stem for p in ROOT.glob("*.log")}
    for p in files:
        expected = p.with_suffix(".log").read_text(encoding="utf-8")
        proc = subprocess.run([sys.executable, "-B", str(p)], cwd=ROOT, text=True,
                              stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                              env={**os.environ, "PYTHONHASHSEED": "0", "PYTHONOPTIMIZE": ""})
        if proc.returncode or proc.stderr or proc.stdout != expected:
            print(proc.stderr)
            print("".join(difflib.unified_diff(expected.splitlines(True), proc.stdout.splitlines(True),
                                               fromfile=p.stem+".log", tofile="replay")))
            raise SystemExit(f"failed {p.name}, exit {proc.returncode}")
        print(f"OK {p.name} ({expected.count(chr(10))} lines)", flush=True)
    count = external = 0
    for p in ROOT.glob("*.md"):
        body = p.read_text(encoding="utf-8")
        assert body.count("$$") % 2 == 0, p
        for ref in re.findall(r"\]\(([^)\n]+)\)", body):
            if "://" in ref or ref.startswith("#"):
                continue
            path = ref.split("#")[0]
            if not path: continue
            if path.startswith("../") and not (ROOT.parent / "apir-strict-lower-round").is_dir():
                external += 1
                continue
            if not (ROOT/path).is_file():
                raise SystemExit(f"broken relative link {p.name} -> {ref}")
            count += 1
    print(f"Matched {len(files)} logs and checked {count} relative links.")
    if external:
        print(f"Outside this directory, {external} links need the full repository.")


if __name__ == "__main__":
    replay()
