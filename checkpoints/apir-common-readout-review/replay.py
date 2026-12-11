"""Run the independent checks; verify both reused inputs against the reviewed commit."""
import difflib
import hashlib
from pathlib import Path
import subprocess
import sys

root = Path(__file__).resolve().parent
source = root.parent / "apir-common-readout-round"
inputs = {
    "nonlin/check.py": "5b909a2917c40d9314678392997d33ee6e4e0dc9d66bcdce955f4177b24bda3c",
    "layers/integer.log": "2c87ee9c442695a181600f983a21dc7f5401cc901794244a78df5c647068bdf8",
}
for name, digest in inputs.items():
    if hashlib.sha256((source / name).read_bytes()).hexdigest() != digest:
        sys.exit(f"Reviewed input differs: {name}")
cases = [("cut", [source/"nonlin"]), ("finite", [source/"layers"/"integer.log"]),
         ("layers", []), ("sampler", [])]
for name, args in cases:
    case = root / name
    run = subprocess.run([sys.executable, "-B", str(case/"check.py"), *map(str, args)],
                         cwd=case, capture_output=True, check=True)
    expect = (case/"exact.log").read_bytes()
    if expect != run.stdout:
        sys.exit("".join(difflib.unified_diff(expect.decode().splitlines(True),
                                              run.stdout.decode().splitlines(True),
                                              fromfile=f"{name}/exact.log", tofile="replay")))
    print(f"PASS {name}", flush=True)
