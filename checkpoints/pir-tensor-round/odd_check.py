"""Targeted checks for ODD.md, using only Python integers."""
from itertools import product
from math import comb


def span(cols, q, n):
    out = {(0,) * n}
    for c in cols:
        out = {tuple((x + a*y) % q for x, y in zip(u, c))
               for u in out for a in range(q)}
    return out


def cdigit(x, p, t):
    return x // p**t % p


def diagonal():
    q = 9
    # H = span of columns 1,2. Its projection is a copy of 3R + R.
    cols = [(6, 3, 0), (4, 0, 1)]
    H = span(cols, q, 3)
    pH = {tuple(3*x % q for x in v) for v in H}
    assert len(H) == 27 and len(H)//len(pH) == 9
    assert len(span(cols, 3, 3)) == 3  # rank one after entrywise reduction
    assert all(not v[0] or any(v[1:]) for v in H)
    ext = [(a, b) for a, b in product(range(q), repeat=2)
           if all((a*y+b*z-x) % q == 0 for x, y, z in H)]
    assert len(ext) == 3
    for a, b in ext:
        x = (6*a + 4*b) % q
        assert (x, 6, 4) in H
    # e0 is not in the span, 3e0 is. A field-only direct case misses it.
    H2 = span([(3, 0, 0), (0, 0, 1)], q, 3)
    assert (3, 0, 0) in H2 and (1, 0, 0) not in H2
    print("Z/9: full image generators 2, reduced rank 1, extensions", ext,
          "and direct nonunit 3e0")


def carry():
    pairs = 0
    for p, e in [(2, 3), (3, 2), (5, 2)]:
        q = p**e
        for t in range(e):
            for u in range(1, q):
                if u % p == 0:
                    continue
                w = pow(u, -1, q)
                for L, target in product(range(q), range(2)):
                    R = (target*p**t*u - L) % q
                    got = (cdigit(L*w % q, p, t) - cdigit(-R*w % q, p, t)) % p
                    assert got == target
                    pairs += 1
    # unnegated right digit before subtraction would miss the carry
    assert (cdigit(1, 3, 1) + cdigit(2, 3, 1)) % 3 == 0
    print("digit subtraction checks", pairs, "naive digit addition fails at 1+2 mod 9")


def crt():
    m = 45
    for p, e in [(3, 2), (5, 1)]:
        q = p**e
        c = (m//q) * pow(m//q, -1, q) % m
        L = (2, 1, 4)
        Z = [[(p**(e-1)*c*x*y) % m for y in L] for x in L]
        assert all(x % (m//q) == 0 for row in Z for x in row)
        assert len(span(Z, m, 3)) == p
        assert len({sum(Z[i][j]*v[i]*v[j] for i in range(3) for j in range(3)) % m
                    for v in product((-1, 1), repeat=3)}) >= 2
    print("Z/45 low-generator CRT layers checked")


def degree():
    p, t = 3, 1
    # The output uses 8 trits. Verify interpolation degree <= 12 < 16.
    vals = {}
    for a in product(range(p), repeat=8):
        S = sum((i + 1)*a[i]*a[(i+1) % 8] for i in range(8))
        y = cdigit(S, p, t)
        assert y == comb(S, p**t) % p
        vals[a] = y
    # convert each axis to polynomial coefficients 1, x, x^2
    for j in range(8):
        for idx in product(range(p), repeat=7):
            tri = [idx[:j] + (v,) + idx[j:] for v in range(p)]
            a, b, c = [vals[x] for x in tri]
            vals[tri[1]], vals[tri[2]] = (c-b) % 3, (-a-b-c) % 3
    d = max(sum(k) for k, c in vals.items() if c)
    assert d <= 2*(p-1)*p**t
    print("trit interpolation points", len(vals), "degree", d)


if __name__ == "__main__":
    diagonal()
    carry()
    crt()
    degree()
