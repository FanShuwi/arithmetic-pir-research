"""Run the portable exact checks; any certificate-writing script runs in a temporary copy."""
from pathlib import Path
from tempfile import TemporaryDirectory
import os
import shutil
import subprocess
import sys

base = Path(__file__).resolve().parent
checks = [
    'baseline/unwrapped-linear/honest_embedding.py', 'baseline/unwrapped-linear/variable.py',
    'global/full.py', 'global/cut.py', 'global/floor.py', 'global/extend_eight.py', 'global/anchored.py', 'finite/gadget.py',
    'finite/pair_tables.py', 'finite/nonlinear_cert.py', 'construction/check.py',
    'structural/verify.py', 'honest/center_star_check.py', 'honest/alphabet.py',
    'matrix/check.py', 'lift/check.py', 'algebra/check.py',
]
with TemporaryDirectory() as tmp:
    clone = Path(tmp)/'apir-edge-round'
    shutil.copytree(base, clone)
    for item in checks:
        p = clone/item
        print('\n'+item, flush=True)
        subprocess.run([sys.executable, '-B', str(p)], cwd=p.parent, check=True,
                       env={**os.environ,'PYTHONDONTWRITEBYTECODE':'1'})
print('\nAll portable checks passed.')
