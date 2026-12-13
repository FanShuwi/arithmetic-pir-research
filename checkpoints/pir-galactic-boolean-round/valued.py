"""Check the local polynomial step with poles, exactly over Q. No packages."""

from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations, product
from math import inf, prod


@lru_cache(None)
def val(x, p):
    if not x:
        return inf
    a, b = x.numerator, x.denominator
    v = 0
    while a % p == 0:
        a //= p
        v += 1
    while b % p == 0:
        b //= p
        v -= 1
    return v


def add(pol, key, c):
    if c:
        pol[key] = pol.get(key, 0) + c
        if not pol[key]:
            del pol[key]


def terms(s):
    for n in range(len(s)+1):
        yield from combinations(s, n)


def shifted(pol, x):
    # Coefficients in Y after substituting Y+x.
    out = {}
    for s, c in pol.items():
        for t in terms(s):
            add(out, t, c*prod(x[j] for j in s if j not in t))
    return out


def curve(pol, b):
    d, out = len(b), {}
    for s, c in shifted(pol, [-t for t in b]).items():
        add(out, sum(d+i for i in s), c)
    return out


def step(chain, d):
    # Ordered derivatives are tagged by distinct monomials of fresh w's.
    out = {}
    for word, pol in chain.items():
        for j in range(d):
            der = {tuple(i for i in s if i != j): c
                   for s, c in pol.items() if j in s}
            if der:
                out[word+(j,)] = der
    return out


def profile(chain, x, p):
    small, value, higher = inf, inf, inf
    for pol in chain.values():
        for s, c in shifted(pol, x).items():
            t = val(c, p)
            small = min(small, t)
            if s:
                higher = min(higher, t)
            else:
                value = min(value, t)
    return small, value, higher


def root(chain, b, xi, p):
    gs = [curve(pol, b) for pol in chain.values()]
    low = min(val(c, p) for g in gs for c in g.values())
    hit = min(val(sum(c*xi**k for k, c in g.items()), p) for g in gs)
    return low, hit


def check(pol, a, b, xi, p):
    k, d = len(next(iter(pol))), len(b)
    assert all(val(x+y-xi**(d+j), p) > 0
               for j, (x, y) in enumerate(zip(a, b)))
    chain = {(): pol}
    cur = profile(chain, a, p)
    assert cur[1] == inf
    first = None
    for j in range(1, k+1):
        new = step(chain, d)
        nxt = profile(new, b, p)
        assert cur[0] == profile(chain, b, p)[0]
        assert cur[2] == nxt[0]
        if cur[1] > cur[0] and nxt[1] == nxt[0]:
            low, hit = root(chain, b, xi, p)
            assert low == cur[0] == nxt[0] < hit
            first = first or (j, low, hit)
        a, b, cur, chain = b, a, nxt, new
    assert cur[0] == cur[1] < inf and first
    return first


def example(p, m):
    t = Q(p**m)
    pol = {(0, 3, 4): 1, (1, 2, 4): -1, (5, 6, 7): 1}
    a = (1, 1, 1, 1, 1-1/t, 0, 0, 0)
    b = (t, 0, 0, 0, 1/t, 1, 1, 1)
    chain = {(): pol}
    der = {(5,): step(chain, 8)[(5,)]}
    assert profile(chain, a, p)[:2] == (-m, inf)
    assert profile(der, b, p)[:2] == (0, 0)
    old = root(chain, b, 1, p)
    assert old == (0, 0)
    new = check(pol, a, b, 1, p)
    assert new[0] == 2 and new[1] == -m
    print("p,m", p, m, "fixed (min coeff,at 1)", old,
          "generic (first step,min coeff,at 1)", new)


def sweep(p):
    # All members of a finite family of exact zeros, with varying p-errors.
    counts = {}
    for xi, x, y in product(range(1, p), (0, 1, Q(1, p), p), (1, Q(1, p), p)):
        for pol, a in [
            ({(0, 1, 2): 1}, (0, x, y)),
            ({(0, 1): y, (0, 2): -x}, (1, x, y)),
            ({(0, 1): 1, (1, 2): -1}, (y, x, y)),
        ]:
            for errors in product((-p, 0, p), repeat=3):
                b = tuple(xi**(3+j)+errors[j]-a[j] for j in range(3))
                index, _, _ = check(pol, a, b, xi, p)
                counts[index] = counts.get(index, 0)+1
    print("p", p, "first transitions", sorted(counts.items()), "total", sum(counts.values()))


if __name__ == "__main__":
    for prime in (2, 3, 5):
        sweep(prime)
        example(prime, 1)
        example(prime, 500)
