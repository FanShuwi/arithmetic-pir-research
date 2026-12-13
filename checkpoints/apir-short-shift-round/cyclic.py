"""Check multiplicative differences, cyclic wraparound, and all database basis columns."""
from itertools import product
from math import comb
from random import Random


def depth(s):
    return s - (s.bit_length() - 1)


def cutoff(L):
    d = 1
    while (1 << d) <= (d+1)*(1 << (L-1)):
        d += 1
    return d


def members(mask):
    while mask:
        lsb = mask & -mask
        mask -= lsb
        yield lsb.bit_length() - 1


def subsets(mask):
    sub = mask
    while True:
        yield sub
        if sub == 0:
            return
        sub = (sub - 1) & mask


def test_products():
    # Sparse polynomial over F2, completely independent of the cyclic queries.
    for s in range(1, 7):
        cap = 1 << (s-1)
        P = {(0,) * s}
        for m in range(1 << s):
            if m.bit_count() % 2 == 0:
                continue
            B = set()
            for i in members(m):
                for z in P:
                    B ^= {z[:i] + (z[i]+1,) + z[i+1:]}
            P = B
        candidates = tuple(1 << i for i in range(s))
        def split(left, k):
            if left < k:
                return
            if k == 0:
                if left == 0:
                    yield ()
                return
            for u in candidates:
                if left >= u:
                    for other in split(left-u, k-1):
                        yield (u,) + other
        assert P == set(split(cap, s))
        for L in range(1, 8):
            assert any(max(z) < (1 << L) for z in P) == (s <= cutoff(L))
        print('product s terms min-L', s, len(P), depth(s), flush=True)


def test_protocol(h, L, trials, exhaustive=False):
    d = cutoff(L)
    assert h >= d
    D, order = 1 << (d-1), 1 << L
    # Exponents at each position fit L bits. Compute directly with small
    # tuples for setup, then cache products of unit powers for the protocol.
    one = (0,) * h
    e = [tuple(int(j == i) for j in range(h)) for i in range(h)]
    one_poly = {one}
    def mul(a, b):
        out = set()
        for i in a:
            for j in b:
                if sum(i) + sum(j) > D:
                    continue
                v = tuple(x+y for x, y in zip(i, j))
                if max(v) < order:
                    out ^= {v}
        return out
    def power(a, k):
        res = one_poly
        while k > 0:
            if k & 1:
                res = mul(res, a)
            k >>= 1
            if k:
                a = mul(a, a)
        return res
    points = [x for x in range(1 << h) if x.bit_count() <= d]
    N = len(points)
    idx = {x: i for i, x in enumerate(points)}
    coords = [x for x in points if 0 < x.bit_count() < d]
    ell = {x: min(d+1-x.bit_count(), L+1-depth(x.bit_count())) for x in coords}
    U = sum(ell.values())
    u = {x: {one} | {e[i] for i in members(x)} for x in points}
    recip = {x: power(u[x], order-1) for x in points}
    R = {}
    for x in points:
        value = one_poly
        for s in subsets(x):
            value = mul(value, (recip if (x ^ s).bit_count() & 1 else u)[s])
        R[x] = value
        back = one_poly
        for s in subsets(x):
            back = mul(back, R[s])
        assert back == u[x]
    # Preprocessing the database: test all N columns in parallel.
    f = {s: sum(1 << idx[t] for t in subsets(s)) for s in points}
    proj = {}
    for x in points:
        if x.bit_count() == d:
            P = R[x] ^ one_poly
            assert P and all(sum(m) == D for m in P)
            for m in P:
                assert sum(1 << j for j, v in enumerate(m) if v) == x
            proj[min(P)] = f[x]
    table = []
    for x in coords:
        limit = 1 << ell[x]
        assert power(R[x], limit) == one_poly
        assert power(R[x], limit // 2) != one_poly
        table.append([power(R[x], i) for i in range(limit)])
    def project(poly):
        v = 0
        for m in proj:
            if m in poly:
                v ^= proj[m]
        return v
    def local(y, scalar):
        W = one_poly
        c = 0
        for i, (s, a) in enumerate(zip(coords, y)):
            W = mul(W, table[i][a])
            if a % 2:
                c ^= f[s]
        c ^= project(W)
        if scalar:
            return c
        return [c ^ f[0]] + [project(mul(W, {ei})) for ei in e]
    rng = Random(131101)
    sizes = [1 << ell[s] for s in coords]
    if exhaustive:
        masks = list(product(*(range(m) for m in sizes)))
        views = {x: set() for x in points}
    else:
        masks = [tuple(0 for _ in sizes), tuple(m-1 for m in sizes)]
        masks.extend(tuple(rng.randrange(m) for m in sizes) for _ in range(trials))
    wraps, count = 0, 0
    for y in masks:
        left = local(y, False)
        for x in points:
            raw = [a + int(s & x == s) for s, a in zip(coords, y)]
            other = tuple(a % m for a, m in zip(raw, sizes))
            wraps += sum(a != b for a, b in zip(raw, other))
            if exhaustive:
                views[x].add(other)
            right = local(other, True)
            out = left[0] ^ right
            for j in members(x):
                out ^= left[j+1]
            assert out == 1 << idx[x]
            count += N
    assert wraps
    if exhaustive:
        assert all(v == set(masks) for v in views.values())
    print('h L d N t U Vleft Vright bits checks wraps', h, L, d, N, len(coords),
          U, h+1, 1, 2*U+h+2, count, wraps, flush=True)


if __name__ == '__main__':
    assert [cutoff(x) for x in range(1, 7)] == [2, 4, 5, 6, 8, 9]
    for L in range(1, 1024):
        d = cutoff(L)
        assert depth(d) == L < depth(d+1)
    test_products()
    test_protocol(4, 1, 0, True)
    test_protocol(4, 2, 12)
    test_protocol(5, 2, 2)
    for L, h in [(2, 32), (3, 128), (5, 512)]:
        d = cutoff(L)
        N = sum(comb(h,s) for s in range(d+1))
        U = sum(comb(h,s)*min(d+1-s, L+1-depth(s)) for s in range(1, d))
        print('count-only h L d N U bits', h, L, d, N, U, 2*U+h+2)
