#!/usr/bin/env bash
set -eu
target="$(cd "$(dirname "$0")" && pwd)/Cycle.lean"
wrap=${LAKE_WRAPPER:-/workspace/pir-dec03/pir-mathlib/lakew}
"$wrap" env lean --version
echo 'lake env lean Cycle.lean'
rc=0
"$wrap" env lean "$target" || rc=$?
echo "exit_code=$rc"
exit "$rc"
