"""Repeat the exact checkpoint fixtures and compare stdout byte-for-byte."""
from pathlib import Path
import subprocess
import sys

BASE = Path(__file__).resolve().parent
CHECKS = [
    ('flag/block_check.py', 'flag/block.log'),
    ('flag/matrix_check.py', 'flag/matrix.log'),
    ('soft/check.py', 'soft/exact.log'),
    ('forced/check.py', 'forced/exact.log'),
    ('wrapper/check.py', 'wrapper/exact.log'),
]
for script, evidence in CHECKS:
    result = subprocess.check_output([sys.executable, '-B', str(BASE / script)], cwd=BASE)
    if result != (BASE / evidence).read_bytes():
        raise SystemExit(f'Output differs for {script} versus {evidence}')
    print(f'verified {script} against {evidence}', flush=True)
