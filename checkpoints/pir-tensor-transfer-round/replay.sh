#!/usr/bin/env bash
# Run the finite checks. Optionally compare the local Lean statements.
set -euo pipefail
cd "$(dirname "$0")"
HERE=$(pwd -P)
tmp=$(mktemp -d)
trap 'rm -rf -- "$tmp"' EXIT
export PYTHONHASHSEED=0
unset PYTHONOPTIMIZE
for name in carry *_check.py; do
  case "$name" in
    carry) py=carry.py; label=carry ;;
    unit_check.py) py=$name; label=units ;;
    pad_check.py) py=$name; label=pads ;;
    mixed_pads_check.py) py=$name; label=mixed-pads ;;
    *) py=$name; label=$(basename "$name" _check.py) ;;
  esac
  echo "Checking $py"
  python3 -B "$py" > "$tmp/$label.log"
  diff -u "$label.log" "$tmp/$label.log"
done
if [[ -n "${LEAN_PROJECT:-}" ]]; then
  project=$(cd "$LEAN_PROJECT" && pwd -P)
  for name in Align Carry Forest HalfCube Partition Repair Peel Coherence Channel Flats; do
    echo "Checking $name.lean"
    label=$(printf '%s' "$name" | tr '[:upper:]' '[:lower:]')
    (cd "$project" && "${LAKE:-lake}" env lean "$HERE/$name.lean") > "$tmp/$label-lean.log" || { cat "$tmp/$label-lean.log"; exit 1; }
    diff -u "$label-lean.log" "$tmp/$label-lean.log"
  done
fi
echo 'All requested checks matched.'
