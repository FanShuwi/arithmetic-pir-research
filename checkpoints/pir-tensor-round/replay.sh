#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")"
out=$(mktemp -d)
trap 'rm -rf -- "$out"' EXIT
python=${PYTHON:-python3}
if ! "$python" -B -c 'raise SystemExit(0 if __debug__ else 1)' ; then
    echo "Run with Python assertions enabled." >&2
    exit 1
fi
for name in jet sweep balance pass end lower odd binary cluster rational hasse fiber slice ; do
    file=${name}_check
    "$python" -B "$file.py" > "$out/$file.log"
    diff -u "$file.log" "$out/$file.log"
    printf '%s\n' "PASS $file"
done
if [[ -n "${LAKE_BIN:-}" ]] ; then
    for name in Jets Balance ; do
        "$LAKE_BIN" env lean "$PWD/$name.lean" > "$out/$name.log"
        diff -u "$name.log" "$out/$name.log"
        printf '%s\n' "PASS $name (Lean)"
    done
else
    echo 'Lean skipped. Set LAKE_BIN to an entry point using the pinned Mathlib project.'
fi
