#!/usr/bin/env bash
set -eu
src="$(cd "$(dirname "$0")" && pwd)/Alignment.lean"
wrapper=${LAKE_WRAPPER:-/workspace/pir-dec03/pir-mathlib/lakew}
"$wrapper" env lean --version
echo 'lake env lean Alignment.lean'
code=0
"$wrapper" env lean "$src" || code=$?
echo "exit_code=$code"
exit "$code"
