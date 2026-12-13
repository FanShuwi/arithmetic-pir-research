"""Exact small checks for HILBERT and PACKING. Python 3.10+, standard library."""

from functools import lru_cache
from itertools import combinations, product
from math import comb
from random import Random


def add(values):
    r = 0
    for x in values:
        r ^= x
    return r


class Field:
    def __init__(self, modulus):
        self.b = modulus.bit_length() - 1
        self.q = q = 1 << self.b
        self.elements = range(q)

        def raw(x, y):
            a = 0
            for _ in range(self.b):
                if y & 1:
                    a ^= x
                x <<= 1
                if x & q:
                    x ^= modulus
                y >>= 1
            return a

        self.m = [[raw(x, y) for y in self.elements] for x in self.elements]
        self.inv = [0] + [row.index(1) for row in self.m[1:]]
        self.tr = [add(self.power(a, 1 << j) for j in range(self.b))
                   for a in self.elements]
        assert set(self.tr) == {0, 1}
        self.dual = [next(x for x in self.elements if
                          all(self.tr[self.m[x][1 << i]] == int(i == j)
                              for i in range(self.b)))
                     for j in range(self.b)]

    def power(self, a, exponent):
        r = 1
        for _ in range(exponent):
            r = self.m[r][a]
        return r

    def eliminate(self, rows, n):
        rows = [list(r) for r in rows]
        r = 0
        for i in range(n):
            p = next((j for j in range(r, len(rows)) if rows[j][i]), None)
            if p is None:
                continue
            rows[r], rows[p] = rows[p], rows[r]
            rows[r] = [self.m[self.inv[rows[r][i]]][x] for x in rows[r]]
            for l, a in enumerate(rows):
                if l != r and a[i]:
                    rows[l] = [x ^ self.m[a[i]][y] for x, y in zip(a, rows[r])]
            r += 1
        return rows[:r]

    def moore(self, positions, h):
        t = len(positions)
        assert 1 <= t <= self.b
        rows = []
        for l, a in enumerate(positions):
            row = [self.power(1 << l, 1 << ((-i) % self.b)) for i in range(t)]
            row += [self.dual[a % self.b] if a // self.b == j else 0
                    for j in range(h)]
            rows.append(row)
        solved = self.eliminate(rows, t)
        assert len(solved) == t
        return [[self.power(solved[i][t + j], 1 << i) for i in range(t)]
                for j in range(h)]

    def pack(self, coefs, x):
        return add(self.m[a][self.power((x >> (j*self.b)) % self.q, 1 << i)]
                   for j, row in enumerate(coefs) for i, a in enumerate(row))

    def bit(self, c, i):
        return self.tr[self.m[c][1 << i]]

    def check_moore(self, h):
        n = self.b*h
        tests = 0
        for t in range(1, self.b+1):
            for positions in combinations(range(n), t):
                coefs = self.moore(positions, h)
                for x in range(1 << n):
                    c = self.pack(coefs, x)
                    assert all(self.bit(c, i) == ((x >> p) & 1)
                               for i, p in enumerate(positions))
                    tests += 1
        print("Moore", (self.q, h), "assignment checks", tests)

    def interpolate(self, values, domain):
        # Domain is a subset of K. Return a coefficient vector, not point values.
        z = [0]*len(domain)
        for i in domain:
            p = [values[i]]
            for j in domain:
                if i == j:
                    continue
                a = self.inv[i ^ j]
                p = [self.m[a][self.m[j][x] ^ y]
                     for x, y in zip(p + [0], [0] + p)]
            z = [x ^ y for x, y in zip(z, p)]
        return z

    def value(self, p, x):
        r = 0
        for a in reversed(p):
            r = self.m[r][x] ^ a
        return r


def polynomial_trial():
    # Start with 16 coordinate functions x^I, independent by Boolean inversion.
    # Majority on five slots with repeated one pads has precisely |J|=1,2.
    f = Field(0b111)
    n, h, T = 4, 2, 2
    q = f.q
    rng = Random(59031)
    labels = range(1 << n)
    bases = tuple(combinations(range(n), 1)) + tuple(combinations(range(n), 2))
    ltab = {a: [f.pack(f.moore(a, h), x) for x in labels] for a in bases}
    names = [(j, a, c) for a in bases for j in range(n+1) for c in range(1, q)]
    u = n+1+len(names)
    lags = {}
    for a in bases:
        t = len(a)
        values = [int(all(f.bit(c, l) for l in range(t))) for c in f.elements]
        for mask in range(1, 1 << q):
            cols = [c for c in f.elements if mask >> c & 1]
            p = f.interpolate(values, cols)
            assert len(p) <= len(cols)
            assert all(f.value(p, c) == values[c] for c in cols)
            lags[a, mask] = p

    terms = []
    for target in labels:
        slots = [j for j in range(n) if target >> j & 1]
        slots += [n]*(5-len(slots))  # Shared pad Y_n, shift one.
        row = set()
        for d in (1, 2):
            for js in combinations(range(5), d):
                a = tuple(slots[j] for j in js if slots[j] < n)
                b = tuple(sorted(set(slots[j] for j in range(5) if j not in js)))
                row.symmetric_difference_update({(a, b)})
        terms.append(sorted(row))

    def query(seed, x=None):
        shift = 0 if x is None else x | (1 << n)
        y = (seed ^ shift) % (1 << (n+1))
        columns = {(j, a): (y >> j) & 1 for j in range(n+1) for a in bases}
        for k, (j, a, c) in enumerate(names, n+1):
            v = ((seed >> k) & 1) ^ int((shift >> j) & 1 and ltab[a][x] == c)
            if v:
                columns[j, a] ^= (1 << c) ^ 1
        for (j, a), bits in columns.items():
            assert bits.bit_count() % 2 == ((y >> j) & 1)
        return y, columns

    def polynomial(keep):
        y, columns = keep

        @lru_cache(None)
        def term(a, b):
            if not a:
                return (int(all((y >> j) & 1 for j in b)),)
            masks = {0}
            for j in b:
                s = set()
                for mask in masks:
                    for c in f.elements:
                        if columns[j, a] >> c & 1:
                            s.symmetric_difference_update({mask | (1 << c)})
                masks = s
            return tuple(add(lags[a, mask][i] for mask in masks
                             if i < len(lags[a, mask])) for i in range(len(b)))

        # I(L_A(W)) terms. Convert x^I coordinates to the point basis.
        return [[(a, term(a, b)) for a, b in row] for row in terms]

    def evaluate(ps, x):
        z = [add(f.value(p, ltab[a][x] if a else 0) for a, p in row)
             for row in ps]
        return [add(z[j] for j in labels if j & i == i) for i in labels]

    def hilbert(ps, degree):
        vals = [evaluate(ps, x) for x in labels]
        cols = list(zip(*vals))
        bh = [[1]*len(vals)]
        hist = [1]
        for _ in range(degree):
            rows = bh + [[f.m[x][y] for x, y in zip(v, w)]
                         for v in bh for w in cols]
            bh = f.eliminate(rows, len(vals))
            hist.append(len(bh))
        return hist, any(y > 1 for row in vals for y in row)

    histograms = {}
    outside = 0
    checked = 0
    seeds = [0, (1 << u)-1] + [rng.getrandbits(u) for _ in range(30)]
    for seed in seeds:
        left = query(seed)
        lp = polynomial(left)
        hist, nonbinary = hilbert(lp, 4)
        hist = tuple(hist)
        histograms[hist] = 1 + histograms.get(hist, 0)
        outside += nonbinary
        for x in labels:
            right = query(seed, x)
            for (j, a), bits in left[1].items():
                diff = bits ^ right[1][j, a]
                assert diff == (((x | (1 << n)) >> j & 1) << ltab[a][x])
            l = evaluate(lp, x)
            r = evaluate(polynomial(right), x)
            assert [a ^ b for a, b in zip(l, r)] == [int(i == x) for i in labels]
            checked += 1
    print("old bits", n+1, "selectors", len(bases), "query bits", u)
    print("checked actual pairs", checked, "left seeds with nonbinary rows", outside)
    print("observed H(0..4) counts", sorted(histograms.items()))
    assert outside > 0


def balance():
    # Power-of-two examples avoid rounding. Use L=2^(2 log m + 3)
    # as an illustrative degree envelope, not a small-m UPPER certificate.
    for j in (4, 8, 12, 16):
        alpha = 1 << (2*j)
        m = alpha**2
        b = 1 << (3*j)
        h = 1 << j
        degree_log = 8*j+3
        log_bound = 3*j + h*(1 + alpha + degree_log)
        assert b*h == m and b*b == m*alpha
        print("alpha", alpha, "b", b, "h", h, "log2 coefficient bits <=", log_bound)


if __name__ == "__main__":
    Field(0b111).check_moore(3)
    Field(0b1011).check_moore(3)
    Field(0b10011).check_moore(2)
    polynomial_trial()
    balance()
