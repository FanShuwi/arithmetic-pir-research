#!/usr/bin/env bash
set -eu
here="$(cd "$(dirname "$0")" && pwd)"
wrapper="${LAKE_WRAPPER:-/workspace/pir-dec03/pir-mathlib/lakew}"
"$wrapper" env lean --version
for source in TwoPhase.lean TwoDiagonals.lean; do
    echo "Compiling $source with lake env lean"
    rc=0
    "$wrapper" env lean "$here/$source" || rc=$?
    echo "exit_code=$rc"
    if [ "$rc" -ne 0 ]; then exit "$rc"; fi
done
