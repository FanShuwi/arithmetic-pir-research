"""Reproduce the capacity calculation and the two binary pencils. Python 3."""
from itertools import product


def rank(vecs):
    piv = {}
    for z in vecs:
        while z:
            k = z.bit_length()
            if k not in piv:
                piv[k] = z
                break
            z ^= piv[k]
    return len(piv)


def extra(h, w):
    j, u = divmod(w, h)
    return j * ((1 << h) - 1) + (1 << u) - 1


def minimum(h, q, d):
    return next(w for w in range(h * d + 1)
                if (d << h) <= q + extra(h, w))


def lift(y, c, q):
    return c ^ sum(c << ((i + 1) * q)
                   for i in range(y.bit_length()) if y >> i & 1)


def width(rows, q):
    # Rank on the intersection with U tensor V, subtracting projection to V.
    return (rank(lift(y, c, q) for y, row in enumerate(rows) for c in row)
            - rank(c for row in rows for c in row))


def test_all(h, q, d, alphabet):
    assert all(rank(row) == d for row in alphabet)
    dist = [0] * (h * q + 1)
    for rows in product(alphabet, repeat=1 << h):
        dist[width(rows, q)] += 1
    assert next(i for i, k in enumerate(dist) if k) == minimum(h, q, d)
    print("all", (h, q, d), "families", sum(dist), "width counts", dist)


def extremal(h, q, d):
    # The i-th channel identifies all labels of a coordinate flat of size 2^s.
    w = minimum(h, q, d)
    j, u = divmod(w, h)
    ss = [h] * j + [u] * (u != 0)
    ss += [0] * (d - len(ss))
    rows = [[] for _ in range(1 << h)]
    labels = 0
    for s in ss:
        for y in range(1 << h):
            label = labels + max(0, 1 + y - (1 << s))
            rows[y].append(1 << label)
        labels += (1 << h) + 1 - (1 << s)
    assert labels <= q
    assert all(rank(row) == d for row in rows)
    assert width(rows, q) == w
    # For large q most ambient coordinates are unused. Equations for the used
    # columns in V are sufficient to witness the asserted kernels.
    return w


def example():
    # Matrix units 00,01,10,11 have packed values 1,2,4,8.
    def linear(cols, x):
        return (cols[0] if x & 1 else 0) ^ (cols[1] if x & 2 else 0)

    def a(y):
        i, j = y & 1, y >> 1
        return j * 2, (1 - j) * 9 ^ i * 2

    def b(z):
        i, j = z & 1, z >> 1
        return i, (1 - i) * 6 ^ j

    def ker(m):
        assert rank(m) == 1
        return next(t for t in (1, 2, 3) if not linear(m, t))

    pairs = [tuple(ker(f(i)) for i in range(4)) for f in (a, b)]
    assert all(set(p) == {1, 2, 3} for p in pairs)
    print("binary kernels A, B", pairs)
    for y, z in product(range(4), repeat=2):
        yz = (z if y & 1 else 0) ^ (z << 2 if y & 2 else 0)
        assert (linear(a(y), z) ^ linear(a(0), z)
                ^ linear(b(z), y) ^ linear(b(0), y)) == yz
    # In F4 = F2[t]/(t^2+t+1), t(1+t)=1. The indicated 2x2 minors
    # have factors t and 1+t. Check the actual column pairs as F2 bases.
    def scale(x, s):
        if not s:
            return 0
        return ((x & 15) << 4 ^ (x >> 4) * 17) ^ (x if s == 3 else 0)

    def extend(fn, index):
        zero = fn(0)
        change = [x ^ y for x, y in zip(fn(index), zero)]
        cols = [x ^ scale(dx, 2) for x, dx in zip(zero, change)]
        assert rank(cols + [scale(c, 2) for c in cols]) == 4
        return cols

    print("rank two over F4 (real nibble + t nibble)", extend(a, 2), extend(b, 1))
    # The affine substitution for the forbidden constant decoder, not only ranks.
    for mask in range(16):
        left = [{mask ^ linear(a(y), z) ^ linear(b(0), y)
                 for z in range(4)} for y in range(4)]
        right = [{mask ^ linear(b(z), y) ^ linear(a(0), z)
                  for y in range(4)} for z in range(4)]
        assert all(len(s) == 2 for s in left + right)
        for y, z in product(range(4), repeat=2):
            m = mask ^ linear(a(y), z) ^ linear(b(0), y)
            n = mask ^ linear(b(z), y) ^ linear(a(0), z)
            assert m ^ n == (z if y & 1 else 0) ^ (z << 2 if y & 2 else 0)
    print("all masks and inputs", 16 * 16)


if __name__ == "__main__":
    test_all(3, 2, 1, [(i,) for i in range(1, 4)])
    test_all(2, 3, 1, [(i,) for i in range(1, 8)])
    planes = [(x, y) for x in range(1, 8) for y in range(x + 1, 8)
              if y < (x ^ y)]
    assert len(planes) == 7
    test_all(2, 3, 2, planes)
    count = 0
    for h in range(1, 6):
        for d in range(1, 5):
            for q in range(d, (d << h) + 1):
                extremal(h, q, d)
                count += 1
    print("sharp constructions", count)
    print("h=4,d=3: minimum w by q=3,...,48",
          [minimum(4, q, 3) for q in range(3, 49)])
    example()
