"""Re-run the independent exact checks in place, without modifying the archived logs."""
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from pathlib import Path
from subprocess import run
from sys import executable

ROOT = Path(__file__).resolve().parent
TESTS = [
    ("archive/finite.py", "archive/finite.log"),
    ("archive/colors.py", "archive/colors.log"),
    ("newqueries/auxiliary.py", "newqueries/exact.log"),
    ("tower/exact.py", "tower/exact.log"),
    ("tower/parameter.py", "tower/parameter.log"),
    ("restart/check.py", "restart/run.log"),
    ("dense/chirp.py", "dense/exact.log"),
    ("dense/resolvent.py", "dense/resolvent.log"),
    ("dense/variable.py", "dense/variable.log"),
    ("middle/verify.py", "middle/exact.log"),
    ("middle/joint_min.py", "middle/joint_min.log"),
    ("connect/check.py", "connect/exact.log"),
]

def check(test):
    script, logfile = test
    path = ROOT / script
    result = run([executable, "-B", path], cwd=path.parent, capture_output=True)
    if result.returncode:
        raise RuntimeError(f"{script} exited {result.returncode}: {result.stderr.decode()}")
    data = result.stdout
    if data != (ROOT / logfile).read_bytes():
        raise ValueError(f"{script} output differs from {logfile}: {data[-1000:]!r}")
    return f"PASS {script}  sha256 {sha256(data).hexdigest()}"

if __name__ == "__main__":
    with ThreadPoolExecutor(max_workers=3) as workers:
        for message in workers.map(check, TESTS):
            print(message, flush=True)
