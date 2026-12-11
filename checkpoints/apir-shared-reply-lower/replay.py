"""Run all independent checks and compare their complete stdout to the archive."""
from pathlib import Path
from subprocess import run
import sys

root = Path(__file__).resolve().parent
cases = [(folder, "check", "exact") for folder in
         ("audit", "ais", "controls", "petals", "readout", "frozen")]
cases += [("readout", "instance", "instance"), ("frozen", "large", "large")]
for folder, script, log in cases:
    result = run([sys.executable, "-B", script + ".py"], cwd=root / folder,
                 capture_output=True, text=True, check=True)
    if result.stdout != (root / folder / (log + ".log")).read_text():
        raise SystemExit(f"{folder}/{script}: output differs from archived log")
    print(f"{folder}/{script}.py: matched", flush=True)
