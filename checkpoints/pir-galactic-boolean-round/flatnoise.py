"""Check binomial domination in finite examples and all relative weights via direct lifts."""
from itertools import product, combinations
from math import comb
from functools import reduce
from operator import xor, or_
from fractions import Fraction


def rank(a):
    p = {}
    for x in a:
        while x and x.bit_length() in p:
            x ^= p[x.bit_length()]
        if x:
            p[x.bit_length()] = x
    return len(p)


def linear(a, x):
    return reduce(xor, (z for j, z in enumerate(a) if (x >> j) & 1), 0)


def slices(m, r):
    # A symmetric multiplication with fixed square B(x,x)=first r bits
    pairs = list(combinations(range(m), 2))
    tested = same = 0
    for h in product(range(1 << r), repeat=len(pairs)):
        b = [[0] * m for _ in range(m)]
        for i in range(r):
            b[i][i] = 1 << i
        for (i, j), v in zip(pairs, h):
            b[i][j] = b[j][i] = v
        ranks = [rank(linear(row, x) for row in b) for x in range(1 << m)]
        obs = [sum(j <= k for j in ranks) for k in range(r)]
        cap = [(1 << (m-r)) * sum(comb(r, j) for j in range(k + 1)) for k in range(r)]
        assert all(x <= y for x, y in zip(obs, cap))
        tested += 1
        same += obs == cap
    print("slice", m, r, "tested", tested, "all tails equal", same)


def rghw(m, d):
    L = 1 << (m*d)
    # Construct evaluations, then do a Boolean transform to find all generator rows.
    raw = []
    for x in range(1 << m):
        row = 0
        for v, a in enumerate(product(range(1 << m), repeat=d)):
            if all((x & y).bit_count() & 1 for y in a):
                row |= 1 << v
        raw.append(row)
    coeff = raw.copy()
    for j in range(m):
        for x in range(1 << m):
            if x >> j & 1:
                coeff[x] ^= coeff[x ^ (1 << j)]
    lin = [coeff[1 << j] for j in range(m)]
    high = [coeff[x] for x in range(1 << m) if 1 < x.bit_count() <= d]
    assert rank(lin + high) == len(lin) + len(high)
    assert all(v == 0 for x, v in enumerate(coeff) if x.bit_count() > d)
    lifts = {}
    for x in range(1, 1 << m):
        lifts[x] = [linear(lin, x) ^ linear(high, y) for y in range(1 << len(high))]
        minima = [z for z in lifts[x] if z.bit_count() <= L >> d]
        assert minima == [raw[x]]  # unique nonlinear leader
    ans, checks = [], []
    for t in range(1, m+1):
        best = L
        count = 0
        # Every t-space of quotient directions is GL-equivalent to any other.
        # m<=3: actually visit every choice of independent directions.
        choices = (combinations(range(1, 1 << m), t) if m <= 3
                   else [tuple(1 << i for i in range(t))])
        for b in choices:
            if rank(b) != t:
                continue
            for rows in product(*(lifts[i] for i in b)):
                best = min(best, reduce(or_, rows).bit_count())
                count += 1
        assert best == L - ((1 << d)-1)**t * (1 << (d*(m-t)))
        ans.append(best)
        checks.append(count)
    print("code", m, d, "length", L, "dims", len(lin)+len(high), len(high),
          "weights", ans, "lifts", checks)


if __name__ == "__main__":
    for m in (2, 3, 4):
        for r in range(1, m + 1):
            if m == r == 4:
                continue
            slices(m, r)
    for m, d in [(2, 2), (2, 3), (3, 2), (3, 3), (3, 4), (3, 6)]:
        rghw(m, d)
    for d in (2, 4, 6, 10):
        t = 1 << d
        p = Fraction(1, t)
        best = 1 - (1-p)**t
        upper = 1 - reduce(lambda x, y: x*y,
                           (1-p/(1-Fraction(1, 1 << i)) for i in range(1, t+1)),
                           Fraction(1, 1))
        assert best <= upper <= best+2*p
        print("transition", d, t, "our", f"{float(best):.9f}",
              "universal", f"{float(upper):.9f}")
