"""Exact Boolean-ANF checker for the three finite identities, standard Python >=3.10.

Each term is a tuple (xmask, row1mask, ..., rowdmask). Products are squarefree.
The two larger files specify odd-order orbit SUMS, including any stabilizers.
No search or linear-algebra solver is needed for this verification.
"""
from collections import Counter
from pathlib import Path
from itertools import product


def rot(mask, offset, length, amount):
    z = 0
    for i in range(mask.bit_length()):
        j = offset + (i - offset + amount) % length if offset <= i < offset + length else i
        z |= ((mask >> i) & 1) << j
    return z


def unpack(d, b, q):
    n = d + b
    p = Path(__file__).with_name(f'p{d}{q}.txt')
    reps = [int(t) for t in p.read_text(encoding='ascii').split()]
    assert len(reps) == len(set(reps))
    f = set()
    for w in reps:
        assert 0 <= w < 1 << ((1 + d) * n)
        t = tuple((w >> (n * i)) & ((1 << n)-1) for i in range(1 + d))
        if d == 2 and q == 0:
            f ^= {t}
        elif d == 2 and q == 1:
            for k in range(5):
                f ^= {tuple(rot(x, 2, 5, k) for x in t)}
        elif d == 3 and q == 0:
            for j,k in product(range(3), repeat=2):
                # First three positions and the three mask rows move together.
                u = (t[0],) + tuple(t[1 + (i-j) % 3] for i in range(3))
                f ^= {tuple(rot(rot(x, 0, 3, j), 3, 3, k) for x in u)}
        else:
            raise ValueError((d,b,q))
    return reps, f


def diff(f, j):
    # Expand P(x,Y with row j toggled by x) + P(x,Y).
    g = set()
    for w in f:
        e = w[j]
        while e:
            v = list(w)
            v[0] |= e
            v[j] ^= e
            g ^= {tuple(v)}
            e = (e-1) & w[j]
    return g


def verify(d, b, q):
    reps, f = unpack(d, b, q)
    lead = (((1 << b) - 1) << d,) + tuple(1 << i for i in range(d))
    assert {m for m in f if m[0].bit_count() >= b-q} == {lead}
    sizes = sorted(Counter(m[0].bit_count() for m in f).items())
    row_cap = max(sum(u.bit_count() for u in m[1:]) for m in f)
    assert row_cap <= d+b
    residuals = [len(diff(f, i)) for i in range(1, d+1)]
    assert residuals == [0]*d
    print(f'd={d} b={b} q={q} reps={len(reps)} terms={len(f)} '
          f'by_x_degree={sizes} row_degree={row_cap} derivatives={residuals}')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run without -O')
    for args in [(2,3,0), (2,5,1), (3,4,0)]:
        verify(*args)
