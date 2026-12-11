"""Reproduce all archived exact checks with the Python standard library."""
from pathlib import Path
import subprocess
import sys

root = Path(__file__).resolve().parent
checks = [
    ('six/check.py','exact.log'),
    ('distance/check.py','exact.log'),
    ('distance/whole.py','whole.log'),
    ('cuts/check.py','exact.log'),
    ('cuts/signed_check.py','signed.log'),
    ('nodes/check.py','exact.log'),
    ('reference/test.py','log'),
    ('transport/transport_check.py','transport.log'),
]
for source, logfile in checks:
    file = root / source
    output = subprocess.check_output([sys.executable,'-B',file.name],cwd=file.parent)
    if output != (file.parent / logfile).read_bytes():
        sys.exit(f'Unexpected output from {source}')
    print(f'OK {source}',flush=True)
