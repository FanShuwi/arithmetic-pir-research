"""Exact checks of the single-bank collision argument. Standard library only."""
from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from math import comb


def walsh(a):
    a = list(a)
    step = 1
    while step < len(a):
        for i in range(len(a)):
            if not i & step:
                a[i], a[i + step] = a[i] + a[i + step], a[i] - a[i + step]
        step *= 2
    return a


def sign(x):
    return 1 - 2 * (x.bit_count() % 2)


def high_gap(s, d):
    # Formula over Z for the local parity term. A is computed on a public
    # address and the shifted vector y. B sees the original pad w.
    ell = s - d - 1
    full = 2**s - 1
    coeff = [(-1)**(ell - k) * comb(d + ell - k, d) for k in range(ell + 1)]
    for j in range(d + 1, s + 1):
        assert sum(comb(j, k) * coeff[k] for k in range(ell + 1)) == (j == s)

    def gate(v, y):
        ans = 0
        for subset in range(full + 1):
            k = subset.bit_count()
            if k <= ell:
                a = coeff[k] * sign(subset & v)
                for i in range(s):
                    if not (subset >> i) & 1:
                        a *= y[i]
                ans += a
        return ans

    count = 0
    for b in (0, 1):
        for w in product((-2, 1, 3), repeat=s):
            residual = []
            for v in range(full + 1):
                h = sign(v)
                y = [x + b * sign(v & (1 << j)) for j, x in enumerate(w)]
                z = gate(v, y)
                left = h - 2 * z
                right = 2 * (z - b * h)
                assert left + right == (1 - 2 * b) * h
                residual.append(right)
                count += 1
            spec = walsh(residual)
            assert all(not c for j, c in enumerate(spec) if j.bit_count() > d)
    print(f"threshold gate s={s}, d={d}: {count} integer input triples")


def check_coupling():
    # For N=16 and masks alpha uniform, the offset is chi_j(v)*b(alpha),
    # where b is alpha's parity. Verify complete marginal TV, and the
    # glued pair of true local queries at all corners for every anchor.
    n = 4
    addresses = range(1 << n)
    U = 3
    V = 12
    words = tuple(product(range(3), repeat=n))

    def add(x, y):
        return tuple((a + b) % 3 for a, b in zip(x, y))

    def minus(x, y):
        return tuple((a - b) % 3 for a, b in zip(x, y))

    def shift(v, b, block):
        return tuple(b * sign((1 << j) & v) * ((block >> j) & 1) for j in range(n))

    def left(v, b, w):
        return (v, add(w, shift(v, b, U | V)))

    def tv(mu, nu):
        total = sum(mu.values())
        assert sum(nu.values()) == total
        return Fraction(total - sum((mu & nu).values()), total)

    # Bias the all-zero word by one extra copy.
    for biased in (False, True):
        pads = words + (((0,) * n,) if biased else ())
        hist = []
        for i in addresses:
            lh, rh = Counter(), Counter()
            for a in addresses:
                for w in pads:
                    lh[left(a ^ i, a.bit_count() % 2, w)] += 1
                    rh[a, w] += 1
            hist.append(lh)
            if i == 0:
                ref = rh
            assert ref == rh
        delta = max(tv(hist[i], hist[j]) for i, j in combinations(addresses, 2))
        assert delta == (Fraction(1, 82) if biased else 0)
        cost = Fraction()
        corners = 0
        for b in (0, 1):
            t = 2*b - 1
            anchors = Counter(add(w, shift(u, t, U)) for w in pads for u in range(4))
            for v in addresses:
                a = Counter(add(w, shift(v, t, U)) for w in pads for _ in range(4))
                c = Counter(minus(w, shift(v, t, V)) for w in pads for _ in range(4))
                cost += tv(anchors, a) + tv(anchors, c)
                for anchor in words:
                    w = minus(anchor, shift(v, t, U))
                    w2 = add(anchor, shift(v, t, V))
                    assert left(v, b, w) == left(v, 1 - b, w2)
                    corners += 1
        cost /= 2 * len(addresses)
        assert cost <= 3*delta
        print(f"F3 complete laws: left TV={delta}, right TV=0, summed coupling TV={cost}, {corners} glued corners")


def check_rank():
    # For a box of sizes m,m the projected Gram of the error is -I.
    for m, d in ((3, 0), (4, 1), (5, 2), (6, 1)):
        half = 2**m - 1
        size = 2**(2*m)
        r = (m - d - 1)//2
        ids = [x for x in range(size) if (x & half).bit_count() <= r and (x >> m).bit_count() <= r]
        assert len(ids) == sum(comb(m, j) for j in range(r + 1))**2
        # Choose nontrivial low-degree functions on opposite blocks.
        bank = [y for y in range(half+1) if y.bit_count() <= d]
        err = []
        for v in range(size):
            u, t = v & half, v >> m
            left = (u+1) * sign(t & bank[u % len(bank)])
            right = (t-2) * sign(u & bank[t % len(bank)])
            err.append((left - right) * sign(v) - 1)
        ft = walsh(err)
        assert all(ft[i ^ j] == -size * (i == j) for i in ids for j in ids)
        for p in (3, 5, 7, 11):
            assert sum(x % p != 0 for x in err) >= len(ids)
        print(f"Gram m={m}, d={d}: diagonal rank {len(ids)}/{size}, verified over Z and four odd primes")


if __name__ == "__main__":
    for dims in ((1, 0), (2, 1), (3, 1), (4, 2), (5, 2)):
        high_gap(*dims)
    check_coupling()
    check_rank()
