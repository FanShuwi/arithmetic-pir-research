"""Offline replay. No package installs, network access, or writes to archives."""
import argparse
import difflib
from pathlib import Path
import subprocess
import sys


def compare(cmd,source,expected):
    old=expected.read_bytes()
    run=subprocess.run(cmd,cwd=source.parent,check=True,stdout=subprocess.PIPE)
    if run.stdout != old:
        print("".join(difflib.unified_diff(old.decode().splitlines(True),
              run.stdout.decode().splitlines(True),fromfile=str(expected.name),
              tofile=str(source.name))),file=sys.stderr)
        raise SystemExit("output mismatch")
    print("ok",source.parent.name+"/"+source.name,flush=True)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--with-base",action="store_true",
                        help="also check the relevant previous slot and wrap tests")
    parser.add_argument("--lean-wrapper",type=Path,
                        help="absolute path to a project wrapper running Lake in the pinned Mathlib tree")
    opt=parser.parse_args()
    root=Path(__file__).resolve().parent
    assert sys.flags.optimize==0 and sys.version_info>=(3,10)
    programs=["native/merge.py","native/nodes.py","native/joined.py","native/pool.py",
              "capacity/signs.py"]
    if opt.with_base:
        programs.extend("../apir-two-front-round/upper/"+name+".py"
                        for name in ("resolvent","integer","wrap","fair"))
    for label in programs:
        source=(root/label).resolve()
        compare([sys.executable,"-B",source.name],source,source.with_suffix(".log"))
    if opt.lean_wrapper is not None:
        source=root/"native/Core.lean"
        compare([str(opt.lean_wrapper.absolute()),"env","lean",str(source)],
                source,source.with_suffix(".log"))
    print("matched",len(programs),"Python outputs, Lean",bool(opt.lean_wrapper))


if __name__=="__main__":main()
