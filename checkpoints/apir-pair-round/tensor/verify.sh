#!/usr/bin/env bash
set -eu
here="$(cd "$(dirname "$0")" && pwd)"
wrapper="${LAKE_WRAPPER:-/workspace/pir-dec03/pir-mathlib/lakew}"
"$wrapper" env lean --version
rc=0
"$wrapper" env lean "$here/TensorGlue.lean" || rc=$?
echo "exit_code=$rc"
exit "$rc"
