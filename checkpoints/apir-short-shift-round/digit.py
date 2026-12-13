"""Check the digit identity by independent Boolean factorization and direct messages."""
from decimal import Decimal, localcontext
from itertools import product
from math import comb, factorial, prod
from random import Random


def valuation(n, p):
    assert n
    e = 0
    while n % p == 0:
        n //= p
        e += 1
    return e


def bits(p, length):
    if p == 2:
        return length
    if length < 100000:
        return (p ** length - 1).bit_length()
    # Both logarithms are correctly rounded. These large cases have p <= 19.
    assert 2 < p <= 19 and length < 10**80
    with localcontext() as ctx:
        ctx.prec = 145
        raw = Decimal(length) * Decimal(p).ln() / Decimal(2).ln()
        # Total absolute error is less than 10^-60 by the bounds above.
        result = int(raw) + 1
        assert Decimal('1e-59') < result - raw < 1 - Decimal('1e-59')
        return result


def params(p, k):
    assert p >= 2 and all(p % t for t in range(2, p))
    assert k >= 1
    w = p * (k + 1) - 1
    e = k + valuation(factorial(k), p)
    u = factorial(k) // p ** (e - k)
    q = p ** (e + 1)
    h, t = (sum(comb(w, i) for i in range(d + 1)) for d in (k, p - 1))
    L = 1
    while L + valuation(factorial(L), p) <= e:
        L += p - 1
    assert k + L * (p - 1) >= w
    if k % (p - 1) == 0:
        assert L == k + 1 and k + L * (p - 1) == w
    # For off-cube counts use independent extraction and binomial rule.
    for D in range(3 * w + 10):
        A = weight(D, p, k, q, u)
        B = label(D, p)
        if B:
            assert A % (q // p) == 0
        C = (A // (q // p)) * B % p
        assert C == comb(D, w) % p
        for offset in (-11, 0, 7):
            T = B + p * offset
            P = prod(T - p * i for i in range(L))
            assert A * P % q == C * (q // p)
    wire = 2 * (bits(p, t) + bits(p, (e + 1) * h))
    print('p k w e L h t N wire', p, k, w, e, L, h, t, 1 << w, wire)
    return w, e, u, q, h, t


def weight(D, p, k, q, u):
    return prod(D - (p - 1) - i * p for i in range(k)) * pow(u, -1, q) % q


def label(D, p):
    return (1 - pow(D + 1, p - 1, p)) % p


def mobius(values, w, modulus):
    vec = list(values)
    for l in range(w):
        for x in range(1 << w):
            if (x >> l) & 1:
                vec[x] = (vec[x] - vec[x ^ (1 << l)]) % modulus
    return vec


def test(p, k, exhaustive=False):
    w, e, u, q, h, t = params(p, k)
    N = 1 << w
    rowsA, rowsB = ([m for m in range(N) if m.bit_count() <= d]
                    for d in (k, p - 1))
    assert len(rowsA) == h and len(rowsB) == t
    basisA = [[i for i, m in enumerate(rowsA) if m & x == m] for x in range(N)]
    basisB = [[int(m & x == m) for m in rowsB] for x in range(N)]
    matches = lambda x, j: w - (x ^ j).bit_count()
    ca = []
    cb = []
    for j in range(N):
        A = [weight(matches(x, j), p, k, q, u) for x in range(N)]
        B = [label(matches(x, j), p) for x in range(N)]
        ac = mobius(A, w, q)
        bc = mobius(B, w, p)
        assert all(not u0 or m.bit_count() <= k for m, u0 in enumerate(ac))
        assert all(not v0 or m.bit_count() < p for m, v0 in enumerate(bc))
        ca.append([ac[m] for m in rowsA])
        cb.append([bc[m] for m in rowsB])
        for x in range(N):
            assert sum(ca[j][i] for i in basisA[x]) % q == A[x]
            assert sum(v * d for v, d in zip(basisB[x], cb[j])) % p == B[x]
            assert A[x] * B[x] % q == (q // p) * int(x == j)
    rng = Random(159265)
    count = 0
    masks = list(product(range(p), repeat=t)) if exhaustive else None
    if exhaustive:
        targets = range(N)
        databases = list(product(range(p), repeat=N))
    else:
        targets = [0, 1, N - 1, N // 3, rng.randrange(N)]
        databases = [[rng.randrange(p) for _ in range(N)] for _ in range(2)]
    for X in databases:
        def reply(y):
            zv = [z * (sum(v * a for v, a in zip(y, d)) % p)
                  for d, z in zip(cb, X)]
            return tuple(sum(sz * c for sz, c in zip(zv, row)) % q for row in zip(*ca))
        cache = {y: reply(y) for y in masks} if exhaustive else None
        for x in targets:
            seen = set()
            for y in (masks if exhaustive else [tuple(rng.randrange(p) for _ in range(t))]):
                other = tuple((v + a) % p for v, a in zip(y, basisB[x]))
                if exhaustive:
                    seen.add(other)
                    vL, vR = cache[y], cache[other]
                else:
                    vL, vR = reply(y), reply(other)
                got = sum(vR[i] - vL[i] for i in basisA[x]) % q
                assert got == X[x] * (q // p)
                count += 1
            if exhaustive:
                assert seen == set(masks)
    print('minor entries', N * N, 'direct runs', count, 'last x z digit', x, X[x], got // (q // p))


if __name__ == '__main__':
    test(2, 1, True)
    test(3, 2)
    test(2, 4)
    for P in [5, 7, 11, 19]:
        params(P, P - 1)
    params(3, 12)
