"""Regenerate the finite transcripts with Python and a C++17 compiler."""
from pathlib import Path
import argparse
import concurrent.futures
import difflib
import os
import subprocess
import sys
import tempfile

root = Path(__file__).resolve().parent
quick = ("readout", "area", "gap", "information", "cancellation", "cartesian",
         "shortsums", "lineentropy", "moments", "topfrequency", "basefamily", "ranktrades")


def check(log, tmp, cache):
    src = log.with_suffix(".py")
    env = dict(os.environ, PYTHONHASHSEED="0", PYTHONDONTWRITEBYTECODE="1")
    if src.exists():
        cmd = [sys.executable, "-B", src.name]
        if log.stem == "schemes":
            cmd.append(str(cache))
    else:
        src = log.with_suffix(".cpp")
        if not src.exists():
            raise ValueError(f"missing source for {log.name}")
        exe = str(Path(tmp)/log.stem)
        subprocess.run([os.environ.get("CXX", "g++"), "-O3", "-std=c++17", src.name,
                        "-o", exe], cwd=root, check=True)
        cmd = [exe]
    run = subprocess.run(cmd, cwd=root, env=env, capture_output=True)
    if run.returncode:
        return False, f"{log.name} exited {run.returncode}\n" + run.stderr.decode()[-1200:]
    if run.stdout == log.read_bytes():
        return True, log.stem
    diff = difflib.unified_diff(log.read_text().splitlines(), run.stdout.decode().splitlines(),
                                fromfile=log.name, tofile="fresh output", lineterm="")
    return False, log.name + "\n" + "\n".join(diff)[:1600]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--quick", action="store_true", help="12 representative Python checks only")
    parser.add_argument("--jobs", type=int, default=1, help="number of local jobs (default 1)")
    parser.add_argument("--schemes", type=Path, metavar="CACHE",
                        help="also run the external census (see ORBITAL.md for dependencies and data)")
    args = parser.parse_args()
    if args.quick and args.schemes:
        parser.error("--quick and --schemes cannot be combined")
    logs = sorted(root.glob("*.log")) if not args.quick else [root/(s+".log") for s in quick]
    cache = args.schemes.resolve() if args.schemes else None
    if cache is None and not args.quick:
        logs = [f for f in logs if f.stem != "schemes"]
        print("External census excluded. Use --schemes CACHE to include it.", flush=True)
    if not logs or args.jobs < 1:
        raise ValueError("missing logs or invalid job count")
    fails = []
    with tempfile.TemporaryDirectory(prefix="pir-replay-") as tmp:
        with concurrent.futures.ThreadPoolExecutor(args.jobs) as pool:
            tasks = {pool.submit(check, f, tmp, cache): f for f in logs}
            for task in concurrent.futures.as_completed(tasks):
                ok, msg = task.result()
                print("PASS" if ok else "FAIL", msg, flush=True)
                if not ok:
                    fails.append(tasks[task].stem)
    print(f"{len(logs)-len(fails)}/{len(logs)} exact transcript matches")
    if fails:
        raise SystemExit("failed checks: " + ", ".join(sorted(fails)))


if __name__ == "__main__":
    main()
