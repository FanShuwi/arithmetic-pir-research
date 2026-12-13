"""Exact parity check by solving the simultaneous projections from cell spans.

Only the partitions use the recursion in FIBRES.md. The projections are found
by binary elimination, independently of the formulas for their coefficients.
Uses packed integers for vectors. Bit j of an input vector names position j.
"""
from functools import reduce
from itertools import combinations
from math import comb
from operator import xor


def flats(k, widths):
    if len(widths) == 1:
        n = widths[0]
        return n, [(2**n - 1,)*2**n]
    if k == 1:
        n = sum(widths)
        return n, [(((1 << b) - 1) << sum(widths[:i]),)*2**n
                   for i, b in enumerate(widths)]
    p, old = flats(k, widths[:-1])
    q, lower = flats(k - 1, (widths[-1],)*2**p)
    n = p+q
    return n, [f*2**q for f in old] + [
        tuple(lower[x % 2**p][x >> p] << p for x in range(2**n))]


def masks(n, k, start=1):
    return [sum(1 << j for j in inds) for d in range(start, k+1)
            for inds in combinations(range(n), d)]


def independent_basis(vectors):
    pivots = {}
    for vec in vectors:
        while vec:
            j = vec.bit_length()-1
            if j not in pivots:
                pivots[j] = vec
                break
            vec ^= pivots[j]
    return pivots


def test(k, widths):
    n, colors = flats(k, widths)
    X = range(2**n)
    mons = masks(n, k)
    m = len(mons)
    delta = [sum((x & a == a) << i for i, a in enumerate(mons)) for x in X]
    basis = {}
    dies = []
    ranks = []
    for c, (b, f) in enumerate(zip(widths, colors, strict=True)):
        # A flat at x has free-coordinate mask f[x]. Check consistency.
        dirs = []
        for x in X:
            assert f[x].bit_count() == b
            for j in range(n):
                if f[x] >> j & 1:
                    y = x ^ 1 << j
                    assert f[x] == f[y]
                    dirs.append(delta[x] ^ delta[y])
        local = independent_basis(dirs)
        ranks.append(len(local))
        # The decompositions of each basis element have disjoint blocks
        # containing the element itself in the slot of the color.
        for v in local.values():
            w = v << (m*c)
            while v:
                j = v.bit_length()-1
                if j not in basis:
                    basis[j] = (v, w)
                    break
                u, z = basis[j]
                v ^= u
                w ^= z
            assert v, 'a color derivative lies in the span of the other colors'
        dies.append(masks(n, b-1, 0))
    for j in range(m):
        if j not in basis:
            basis[j] = (1 << j, 1 << j)
    parts = []
    for d in delta:
        v, w = d, 0
        while v:
            u, z = basis[v.bit_length()-1]
            v ^= u
            w ^= z
        row = [(w >> (m*c)) % 2**m for c in range(len(widths))]
        assert reduce(xor, row) == d
        parts.append(row)
    for c, f in enumerate(colors):
        sums = {}
        for x in X:
            # For color c, shifted address (all other parts) is fixed.
            y = delta[x] ^ parts[x][c]
            assert y == (delta[x & ~f[x]] ^ parts[x & ~f[x]][c])
            # Simultaneous parity against ALL functions of the actual
            # address and each allowed monomial. Common translation just
            # relabels the keys here.
            sums[y] = sums.get(y, 0) ^ sum(
                (x & a == a) << i for i, a in enumerate(dies[c]))
        assert not any(sums.values())
    assert sum(x == 2**n - 1 for x in X) % 2
    assert all(len(m) == sum(comb(n, i) for i in range(b))
               for b, m in zip(widths, dies, strict=True))
    print(k, widths, n, m, ranks, len(X), list(map(len, dies)))


if __name__ == '__main__':
    print('degree, widths, labels (bits), dictionary, independent ranks, points, control counts')
    for args in [(1, (2, 3, 2)), (2, (1, 1, 1)), (2, (2, 2)), (3, (1, 2)),
                 (3, (1, 1)), (4, (1, 1)), (5, (1, 1))]:
        test(*args)
