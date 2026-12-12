"""Offline check of this checkpoint only. No git or network access required."""
from pathlib import Path
from argparse import ArgumentParser
from subprocess import run
from sys import executable, flags, version_info
import difflib

BASE=Path(__file__).resolve().parent
TESTS=("selective/cycle","lower/check","outer/check","storage/check",
       "storage/bounds","inner/gram","inner/jet","outer/join","outer/four")


def check(path,cmd,cwd=BASE):
    expected=(BASE/(path+".log")).read_bytes()
    res=run(cmd, cwd=cwd, capture_output=True)
    if res.returncode:
        raise SystemExit((res.stdout+res.stderr).decode(errors="replace"))
    if res.stdout!=expected or res.stderr:
        print(res.stderr.decode(errors="replace"))
        print("".join(difflib.unified_diff(expected.decode().splitlines(True),
                    res.stdout.decode().splitlines(True),fromfile=path+".log",tofile=path)))
        raise SystemExit("different output: "+path)
    print("OK",path,flush=True)


if __name__=="__main__":
    parser=ArgumentParser()
    parser.add_argument("--mathlib",type=Path,help="existing Lean/Mathlib project")
    parser.add_argument("--lake",default="lake",help="lake executable or wrapper")
    args=parser.parse_args()
    if flags.optimize or version_info<(3,10):
        raise SystemExit("Use Python 3.10+ without optimization.")
    for path in TESTS:
        check(path,[executable,"-I","-B",str(BASE/(path+".py"))])
    if args.mathlib:
        check("formal/Local",[args.lake,"env","lean",str(BASE/"formal/Local.lean")],
              cwd=args.mathlib)
    print("all",len(TESTS),"Python logs match. Lean:", "matched" if args.mathlib else "skipped")
