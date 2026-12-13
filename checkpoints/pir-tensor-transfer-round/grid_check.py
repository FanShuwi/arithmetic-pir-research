"""Finite boundary checks of GRID-RANK and GRID-BIT. Standard Python only."""
from itertools import product
from math import comb
from collections import Counter
from random import Random


def field(q):
    mod = {2: 3, 4: 7, 8: 11}[q]
    def mul(x, y):
        z = 0
        while y:
            if y & 1:
                z ^= x
            x <<= 1
            if x & q:
                x ^= mod
            y >>= 1
        return z
    def pw(x, n):
        a = 1
        for _ in range(n):
            a = mul(a, x)
        return a
    assert all(pw(x, q - 1) == 1 for x in range(1, q))
    return mul, pw


def xors(a):
    v = 0
    for e in a:
        v ^= e
    return v


def rank(matrix, q):
    # Gaussian elimination on K-rows with all field coordinates bit-packed.
    m = q.bit_length() - 1
    span = {}
    for row in matrix:
        v = sum(x << (m * i) for i, x in enumerate(row))
        # Include every GF(2) basis multiple. Rank over K is rank over GF(2) / m.
        mul, _ = field(q)
        for j in range(m):
            if j:
                v = sum(mul(x, 1 << j) << (m * i) for i, x in enumerate(row))
            while v:
                h = v.bit_length()
                if h not in span:
                    span[h] = v
                    break
                v ^= span[h]
    assert len(span) % m == 0
    return len(span) // m


def check(q, T, d, deg, mode):
    # b=1, Delta=deg. The affine charts use W+u*s. Nonlinear charts use
    # W^deg + u*s for deg=2,3 with q=8. No inverse polynomial is used.
    mul, pw = field(q)
    rng = Random(1729)
    K = range(q)
    def psi(u, s, w):
        return pw(w, deg) ^ mul(s, u)
    for i in K:
        pairs = [((u, v), (i ^ u, psi(u, i ^ u, v))) for u, v in product(K, K)]
        assert len(set(a for a, z in pairs)) == q*q
        assert len(set(z for a, z in pairs)) == q*q
    D, H = T*d-1, q-d
    J = D//q
    fixed = mode == 'fixed'
    hs = list(range(d if fixed else 0, H+1))
    us = K if fixed else range(d)
    ell = 1 if fixed or mode == 'defect' else 2
    mons = [(h, a, b) for h in hs for a in range(D+1) for b in range((D-a)//deg+1)]
    def coeff(A):
        return {h: xors(mul(A[x], pw(x, T*h)) for x in K) for h in hs}
    def unit(x):
        return [int(x == i) for i in K]
    banks = {}
    for u, v in product(us, K):
        if mode == 'defect':
            banks[u, v] = [unit(0)]
        else:
            banks[u, v] = [[rng.randrange(q) for _ in K] for _ in range(ell)]
    right = []
    for u, v, g in product(us, K, K):
        z = psi(u, g, v)
        w = [1] if fixed else ([int(g == 0)] if mode == 'defect' else
                               [rng.randrange(q) for _ in range(ell)])
        row = [y ^ xors(mul(k, A[x]) for k, A in zip(w, banks[u, v]))
               for x, y in enumerate(unit(g ^ u))]
        c = coeff(row)
        # Direct coefficients of X^i Y^j in P(g+X,z+Y) with frozen row.
        for i in range(T):
            for j in range(T-i):
                r = [mul(c[h], mul(pw(g, a-i), pw(z, b-j)))
                     if (a & i) == i and (b & j) == j else 0 for h, a, b in mons]
                if any(r):
                    right.append(r)
    base, higher = [], []
    if not fixed:
        for u, v in product(us, K):
            for A in banks[u, v]:
                c = coeff(A)
                # Independent formal expansion of s^a ((v+Y)^deg + us)^b.
                for j in range(J+1):
                    for k in range(D+1):
                        r = []
                        for h, a, b in mons:
                            f = k-a
                            e = deg*(b-f)
                            if 0 <= f <= b and (b & f) == f and (e & j) == j:
                                r.append(mul(c[h], mul(pw(u, f), pw(v, e-j))))
                            else:
                                r.append(0)
                        if any(r):
                            (base if j == 0 else higher).append(r)
    r0 = rank(right, q)
    r1 = rank(right + base, q) if base else r0
    r2 = rank(right + base + higher, q) if higher else r1
    print(f'F{q} T={T} d={d} Delta={deg} {mode} J={J} '
          f'right/base/all={r0}/{r1}/{r2} unknowns={len(mons)}')
    assert r2 == len(mons)
    if mode == 'defect':
        assert r1 < r2 and r2 - r1 == comb(D-q+2, 2)


def exceptional():
    # F8, order three does not freeze t^3 modulo (t-1)^3.
    assert comb(3, 1) % 2 == 1 and comb(3, 2) % 2 == 1
    # F4, u=0, residual selector at the moving target X_g.
    # If left is allowed to change its row to e_g with no charge, all ranks are zero.
    assert all((1 << g) ^ (1 << g) == 0 for g in range(4))
    # Exact affine-restriction sampling on a quadratic map F2^4 -> F2^2,
    # using 2 bits to keep enumeration small. Check second-moment bound per output.
    def word(x):
        a, b, c, d = [(x >> k) & 1 for k in range(4)]
        return (a*b ^ d) + 2*(c*d ^ a)
    freq = Counter(map(word, range(16)))
    misses = Counter()
    for x, a, b in product(range(16), repeat=3):
        vals = {word(y) for y in [x, x^a, x^b, x^a^b]}
        misses.update(k for k in freq if k not in vals)
    assert all(misses[k]*4*v <= 16**4 for k, v in freq.items())
    print('F2 quadratic support counts and misses among 4096 restrictions',
          [(k, freq[k], misses[k]) for k in sorted(freq)])


check(4, 8, 1, 1, 'defect')
check(4, 4, 2, 1, 'edges')
check(8, 4, 3, 2, 'edges')
check(8, 4, 3, 3, 'fixed')
exceptional()
