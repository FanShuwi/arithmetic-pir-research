"""Run deterministic standard-library checks and compare each complete log."""
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
CHECKS = [
    (["verify.py"], "verify.log"),
    (["geometry/check.py"], "geometry/exact.log"),
    (["growth/check.py"], "growth/exact.log"),
    (["rank/check.py", "rank/flat_graph_check.py"], "rank/exact.log"),
    (["rank/val_check.py"], "rank/val.log"),
    (["rank/check_alignment.py"], "rank/alignment.log"),
    (["root-graph/check.py"], "root-graph/exact.log"),
    (["root-graph/signature_check.py"], "root-graph/signature.log"),
]
for scripts, log in CHECKS:
    result = b""
    for name in scripts:
        script = HERE / name
        result += subprocess.check_output([sys.executable, "-B", script.name], cwd=script.parent)
    if result != (HERE/log).read_bytes():
        sys.exit(f"Replay differs from {log}")
    print(f"Verified {log}", flush=True)
