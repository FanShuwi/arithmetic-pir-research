#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
here=$PWD
tmp=$(mktemp -d)
trap 'rm -rf -- "$tmp"' EXIT
mode=${1:-check}
run_all() {
    python3 -B local/verify.py
    g++ -O3 -std=c++17 -Wall -Wextra local/truth.cpp -o "$tmp/truth"
    (cd local && "$tmp/truth")
    python3 -B fibers.py
    python3 -B compose.py
    python3 -B protocol.py
    python3 -B checks.py
}
case "$mode" in
    check)
        run_all | tee "$tmp/run.log"
        diff -u exact.log "$tmp/run.log"
        ;;
    discover)
        g++ -O3 -std=c++17 -Wall -Wextra local/discover.cpp -o "$tmp/search"
        (
            cd "$tmp"
            python3 -B "$here/local/findsmall.py"
            ./search
            for f in p20.txt p21.txt p30.txt; do
                cmp "$here/local/$f" "$f" && echo "$f identical"
            done
        ) | tee "$tmp/find.log"
        diff -u discovery.log "$tmp/find.log"
        ;;
    lean)
        # Give the absolute path to lake or an equivalent wrapper.
        lake=${LAKE:-lake}
        (cd "${LEAN_PROJECT:?Set LEAN_PROJECT to the prepared Mathlib project directory}" &&
            "$lake" env lean "$here/Spare.lean") | tee "$tmp/lean.log"
        diff -u lean.log "$tmp/lean.log"
        ;;
    *) exit 2;;
esac
