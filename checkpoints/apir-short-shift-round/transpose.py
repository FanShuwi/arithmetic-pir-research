"""An exact 4 by 4 exchange test, including arbitrary (two-sided) replies."""
from collections import Counter
from itertools import combinations
from functools import reduce
from operator import xor


def add(seq):
    return reduce(xor, seq, 0)


def dot(mask, bits):
    return (mask & bits).bit_count() & 1


P = (0, 1, 2)
Q = (8, 12, 14)
D = ((1, 2, 3), (4, 8, 12), (5, 10, 15))
E = [(D[i][j], p ^ q, p, q)
     for i, p in enumerate(P) for j, q in enumerate(Q)]
# A[y][k] as linear forms in the 9 data bits. The first bit is the LSB.
A = {1: (0, 0, 0, 1),
     2: (0, 7, 0, 2),
     4: (0, 73, 0, 8),
     5: (0, 0, 511, 0),
     6: (511, 511, 511, 511),
     8: (228, 113, 0, 244),
     9: (511, 511, 511, 0),
     12: (511, 0, 0, 511)}


def ans(y, db):
    coeffs = (add(c[i] for s, c in A.items() if y & s == s)
              for i in range(4))
    return sum(dot(c, db) << i for i, c in enumerate(coeffs))


def check():
    assert len(E) == 9
    assert all(add(row) == 0 for row in D)
    assert all(add(col) == 0 for col in zip(*D))
    for db in range(512):
        table = [ans(y, db) for y in range(16)]
        for k, (d, h, p, q) in enumerate(E):
            assert Counter(y ^ d for y in range(16)) == Counter(range(16))
            for y in range(16):
                assert dot(h, table[y] ^ table[y ^ d]) == (db >> k) & 1
    print("primary all messages, columns and seeds", 512 * 9 * 16, "checks")
    # The dual equations for these chosen seeds have separate unknowns
    # for each site's output bit at each local query.
    assert all(p ^ h == q for d, h, p, q in E)
    conflict = add(d << (4 * p) | d << (64 + 4 * q) for d, h, p, q in E)
    assert conflict == 0
    rhs = add(1 << k for k in range(9))
    assert rhs == 511
    print("swapped sum of equations, LHS mask", conflict, "RHS mask", rhs)


def rank(rows):
    basis = {}
    for row in rows:
        while row:
            p = row.bit_length() - 1
            if p not in basis:
                basis[p] = row
                break
            row ^= basis[p]
    return len(basis)


def dim(edges, deg, same):
    cols = [s for s in range(16) if 1 <= s.bit_count() <= deg]
    w = len(cols)
    rows = []
    for k, (d, h) in enumerate(edges):
        t = sum(1 << j for j, s in enumerate(cols) if h & s == s)
        for y in range(16):
            u = (t << (w * y)) ^ (t << (w * ((y ^ d) + (0 if same else 16))))
            rows.append((u << 9) | (1 << k))
    # Codimension is the excess rank after adjoining the columns
    # for the nine independent right hand sides.
    return 9 - rank(rows) + rank(z >> 9 for z in rows)


def rcheck():
    primary = [(d, h) for d, h, p, q in E]
    swapped = [(h, d) for d, h, p, q in E]
    for same in (True, False):
        vals = [dim(primary, 1, same), dim(swapped, 1, same),
                dim(swapped, 2, same)]
        print("same answer function", same, "dimensions", vals)
        assert vals == [9, 8, 9]


def contraction():
    # Independent small test of the determinant identity in TRANSPOSE.
    # 2^k columns in arbitrary binary matrices are encoded by row masks.
    for k in range(1, 4):
        n = 1 << k
        count = 0
        for m in range(1, n + 1):
            # coordinate vectors, then geometrically overlapping rows
            rows = [1 << j for j in range(n)] + [
                sum(1 << j for j in range(n) if (j & i) == i) for i in range(n)]
            for mat in combinations(rows, m):
                if any(b == 0 for b in mat):
                    continue
                value = 0
                for cols in combinations(range(n), m):
                    keep = sum(1 << j for j in cols)
                    value ^= rank(x & keep for x in mat) == m
                # Expand perfect pairings using the first row at each step.
                def paired(seq):
                    if not seq:
                        return 1
                    return add((dot(seq[0], seq[i]) ^
                                ((seq[0].bit_count() & 1) * (seq[i].bit_count() & 1)))
                               * paired(seq[1:i] + seq[i+1:]) for i in range(1, len(seq)))
                if m & 1:
                    ref = add((mat[j].bit_count() & 1) * paired(mat[:j] + mat[j+1:])
                              for j in range(m))
                else:
                    ref = paired(mat)
                assert ref == value
                count += 1
        print("determinant pair contraction, columns", n, "matrices", count)


if __name__ == '__main__':
    check()
    rcheck()
    contraction()
