"""Replay the archived finite certificates offline and compare to the recorded stdout."""
from pathlib import Path
import os
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parent
CASES = [
    ('core', 'locality.log', ('locality.py',)),
    ('core', 'product.log', ('product.py',)),
    ('core', 'exterior.log', ('exterior.py',)),
    ('lifting', 'exact.log', ('check.py',)),
    ('representation', 'exact.log', ('verify.py', 'faces.py', 'exposed.py')),
    ('lifting', 'residue_paths.log', ('residue_paths.py',)),
    ('lattices', 'exact.log', ('check.py',)),
    ('support', 'exact.log', ('replay.py',)),
    ('positive', 'exact.log', ('check.py',)),
    ('positive', 'signature.log', ('signature_check.py',)),
    ('positive', 'archived_signatures.log', ('archived_signatures.py',)),
    ('partition', 'exact.log', ('check.py',)),
    ('partition', 'checkerboard.log', ('checkerboard.py',)),
    ('partition', 'cycles.log', ('cycles.py',)),
]
if __name__ == '__main__':
    for directory, log, scripts in CASES:
        folder = ROOT / directory
        pieces = []
        for script in scripts:
            result = subprocess.run([sys.executable, '-B', script], cwd=folder,
                                    env={**os.environ, 'PYTHONUTF8': '1'},
                                    capture_output=True, check=True)
            pieces.append(result.stdout)
        actual = b''.join(pieces).strip()
        expected = (folder / log).read_bytes().strip()
        if actual != expected:
            with tempfile.NamedTemporaryFile(delete=False, suffix='.log') as output:
                output.write(actual)
            sys.exit(f'OUTPUT DIFFERS: {directory}/{log}. Actual output: {output.name}')
        print(f'PASS {directory}/{log} ({", ".join(scripts)})', flush=True)
