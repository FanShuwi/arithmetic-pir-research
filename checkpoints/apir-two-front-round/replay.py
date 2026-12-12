"""Execute every deposited calibration in a fresh interpreter and compare stdout."""
import difflib
from pathlib import Path
import subprocess
import sys


def main():
    root = Path(__file__).resolve().parent
    pairs = []
    for side in ("lower","upper"):
        directory = root / side
        for prog in sorted(directory.glob("*.py")):
            log = prog.with_name("exact.log") if prog.name == "check.py" else prog.with_suffix(".log")
            pairs.append((prog,log))
        assert set(directory.glob("*.log")) == {log for _,log in pairs if log.parent == directory}
    assert sys.flags.optimize == 0
    for prog, log in pairs:
        run = subprocess.run([sys.executable, "-B", prog.name], cwd=prog.parent,
                             check=True, stdout=subprocess.PIPE)
        before = log.read_bytes()
        if before != run.stdout:
            print("".join(difflib.unified_diff(before.decode().splitlines(True),
                  run.stdout.decode().splitlines(True),fromfile=str(log.relative_to(root)),
                  tofile=str(prog.relative_to(root)))), file=sys.stderr)
            raise SystemExit("unexpected output")
        print("ok", prog.relative_to(root), flush=True)
    print(f"All {len(pairs)} recorded outputs match.")


if __name__ == "__main__":
    main()
