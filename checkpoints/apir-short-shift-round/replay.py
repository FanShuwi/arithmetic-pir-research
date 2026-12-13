"""Byte-compare every saved local experiment. No packages, downloads, or -O."""
from pathlib import Path
from hashlib import sha256
from subprocess import run
import sys


def replay(stem):
    here = Path(__file__).resolve().parent
    expected = (here / (stem + '.log')).read_bytes()
    process = run([sys.executable, '-B', stem + '.py'], cwd=here,
                  capture_output=True, check=True)
    if process.stdout != expected:
        sys.stderr.buffer.write(process.stdout)
        raise RuntimeError(stem + ' did not match its log')
    print(stem, 'PASS', len(expected), sha256(expected).hexdigest(), flush=True)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run without -O')
    for name in ('reciprocal', 'translations', 'chain', 'carries', 'pairs', 'wires', 'transpose', 'ternary',
                 'find_groups', 'groups', 'walks', 'triples', 'couplings',
                 'find_matrices', 'matrices', 'coded_pairs', 'packed', 'half',
                 'cuts', 'adaptive', 'extra', 'mellin', 'inverse', 'five', 'frames',
                 'curves', 'hankel', 'lists', 'pivots', 'odd', 'rows', 'prime_pairs', 'orbit', 'digit', 'cyclic',
                 'row_poly', 'row_min', 'gluing', 'newton', 'forest', 'two_sided', 'grid', 'local', 'blocks',
                 'center', 'four', 'sparse', 'pencil', 'layers', 'one_more', 'residues', 'planes',
                 'support', 'rays', 'stripes', 'towers', 'diagonal', 'quadratic', 'affine', 'cosets', 'flow', 'truncation', 'defect', 'joint', 'slots', 'wrap',
                 'anchors'):
        replay(name)
