"""Exact checks of the proposed wrapper and the scope of two counting steps."""
from collections import Counter
from itertools import combinations, product
from math import prod

PRIMES = (2, 3, 5)


class Field:
    # Pair (a,b) represents a + b*t, where t^2 = c + d*t.
    def __init__(self, p, deg):
        self.p = p
        self.c, self.d = {2: (1, 1), 3: (-1, 0), 5: (2, 0), 7: (-1, 0)}[p]
        if deg == 2:
            assert all((u*u - self.c - self.d*u) % p for u in range(p))
        self.xs = list(product(range(p), range(p if deg == 2 else 1)))

    def scalar(self, n):
        return n % self.p, 0

    def add(self, x, y):
        return (x[0]+y[0]) % self.p, (x[1]+y[1]) % self.p

    def mul(self, x, y):
        a, b = x
        c, d = y
        return ((a*c+self.c*b*d) % self.p,
                (a*d+b*c+self.d*b*d) % self.p)

    # A dual number is (value, derivative). Freeze every zerocheck.
    def const(self, n):
        return self.scalar(n), self.scalar(0)

    def plus(self, a, b):
        return self.add(a[0], b[0]), self.add(a[1], b[1])

    def times(self, a, b):
        return (self.mul(a[0], b[0]),
                self.add(self.mul(a[1], b[0]), self.mul(a[0], b[1])))

    def z(self, a):
        return self.const(int(a[0] == self.scalar(0)))

    def wrap(self, x):
        out = x
        for r in PRIMES:
            v = self.const(1)
            for _ in range(r):
                v = self.times(v, x)
            t = self.plus(v, self.times(self.const(-1), x))
            out = self.plus(out, self.times(self.z(self.const(r)),
                                            self.times(self.z(t), t)))
        return out


def check_wrapper(p, degree):
    f = Field(p, degree)
    zero, one = f.scalar(0), f.scalar(1)
    changed = {}
    for x in f.xs:
        y, dy = f.wrap((x, one))
        assert y == x
        assert dy == (zero if p in PRIMES and x[1] == 0 else one)
        changed[x] = y, dy
    masks = list(product((0, 1), repeat=2))
    total = units = both_zero = 0
    for i in range(2):
        names = [Counter(), Counter()]
        for q in masks:
            pair = (q, tuple(bit ^ (j == i) for j, bit in enumerate(q)))
            for s, name in enumerate(pair):
                names[s][name] += 1
            sign = 1 - 2*q[i]

            def decode(a, b):
                return f.times(f.const(sign), f.plus(b, f.times(f.const(-1), a)))

            for x in product(f.xs, repeat=2):
                def reply(name, v):
                    return f.plus(*(f.times(f.const(a), b) for a, b in zip(name, v)))
                old = [reply(name, [(t, zero) for t in x])[0] for name in pair]
                rows = [[], []]
                deriv = []
                for j in range(2):
                    state = [(changed[t][0], changed[t][1] if l == j else zero)
                             for l, t in enumerate(x)]
                    answers = [reply(name, state) for name in pair]
                    assert [a[0] for a in answers] == old
                    for s, a in enumerate(answers):
                        rows[s].append(a[1])
                    value, delta = decode(*answers)
                    assert value == x[i]
                    deriv.append(delta)
                partials = [decode((old[0], one), (old[1], zero))[1],
                            decode((old[0], zero), (old[1], one))[1]]
                assert partials == [f.scalar(-sign), f.scalar(sign)]
                assert all(u != zero for u in partials)
                assert all(deriv[j] == f.add(*(f.mul(partials[s], rows[s][j])
                                               for s in range(2))) for j in range(2))
                assert deriv == [changed[x[j]][1] if j == i else zero for j in range(2)]
                units += deriv[i] == one
                both_zero += all(y == zero for row in rows for y in row)
                total += 1
        assert names[0] == names[1] == Counter(masks)
    if p in PRIMES and degree == 1:
        assert both_zero == total and units == 0
    # The integer test inputs alone already contribute this divisor to G.
    assert (prod(PRIMES) % p == 0) == (p in PRIMES)
    print(f"F{len(f.xs)}: unchanged and correct {total}/{total}, two nonzero decoder partials,"
          f" unit derivative {units}, both local Jacobians zero {both_zero}, query TV 0")


def check_crossing():
    # Compare polynomial coefficients in T, not just values at base-field points.
    D = 5
    for p in (2, 3, 5):
        checked = 0
        for degree in range(1, 5):
            for support in combinations(range(D), degree):
                for point in product(range(p), repeat=degree):
                    poly = {0: 1}
                    for j, val in zip(support, point):
                        new = Counter()
                        for e, c in poly.items():
                            new[e] -= c*val
                            new[e+D+j] += c
                        poly = new
                    for j in range(D):
                        derivative = (prod(-v for u, v in zip(support, point) if u != j)
                                      if j in support else 0)
                        assert (poly.get(D+j, 0) - derivative) % p == 0
                        checked += 1
        print(f"F{p}: formal transition coefficients checked {checked}")


def check_side_info():
    m, u, p = 6, 1, 2
    hist = [Counter(v ^ r for r in range(2**m)) for v in range(2**m)]
    assert all(counts == hist[0] for counts in hist)
    for r in range(2**m):
        decoded = set()
        for v in range(2**m):
            label, header = 0, v ^ r
            decoded.add((header ^ r) + label)
        assert len(decoded) == 2**m > p**u
    assert (m-3)//u >= 1
    print("Marginally independent H=M xor R and R: 64 decodable masks at fixed R, label capacity 2")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    for p in PRIMES + (7,):
        for deg in (1, 2):
            check_wrapper(p, deg)
    check_crossing()
    check_side_info()
