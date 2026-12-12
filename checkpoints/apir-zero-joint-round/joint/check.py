"""Finite tests for edgewise recovery from additive Frobenius packets."""

from collections import Counter
from itertools import product
from math import gcd


class Quotient:
    """F_p[T] modulo T^d + sum_j lower[j] T^j."""

    def __init__(self, p, lower):
        self.p = p
        self.lower = lower
        self.d = len(lower)
        self.zero = (0,) * self.d
        self.one = (1,) + self.zero[1:]
        self.t = (0, 1) + self.zero[2:]

    def add(self, *args):
        return tuple(sum(values) % self.p for values in zip(*args))

    def scale(self, scalar, value):
        return tuple(scalar * x % self.p for x in value)

    def mul(self, x, y):
        c = [0] * (2 * self.d - 1)
        for i, a in enumerate(x):
            if a:
                for j, b in enumerate(y):
                    c[i+j] += a * b
        for k in range(2 * self.d - 2, self.d - 1, -1):
            a = c[k] % self.p
            if a:
                for j, b in enumerate(self.lower):
                    c[k-self.d+j] -= a * b
        return tuple(x % self.p for x in c[:self.d])

    def frob(self, x):
        result = x
        for _ in range(1, self.p):
            result = self.mul(x, result)
        return result

    def orbit(self, x, count):
        values = [x]
        for _ in range(count - 1):
            values.append(self.frob(values[-1]))
        return values

    def irreducible_prime_degree(self):
        assert all(self.d % j for j in range(2, self.d))
        for c in range(self.p):
            val = c ** self.d + sum(v * c ** j for j, v in enumerate(self.lower))
            if val % self.p == 0:
                return False
        return self.orbit(self.t, self.d + 1)[-1] == self.t


def rank(vectors, p):
    pivots = {}
    for vector in vectors:
        row = list(vector)
        for j in range(len(row)):
            if not row[j]:
                continue
            if j not in pivots:
                inv = pow(row[j], -1, p)
                pivots[j] = [(inv * x) % p for x in row]
                break
            row = [(x - row[j] * y) % p for x, y in zip(row, pivots[j])]
    return len(pivots)


def scattered():
    # T^d + b T^j + 1. Each finite-field realization embeds in one
    # algebraic closure and hence in the same finite compositum.
    specs = [(31, 1, 1), (37, 13, 4), (41, 3, 1), (43, 1, 2), (47, 8, 4)]
    fields, ranks = [], []
    for d, j, b in specs:
        assert all(gcd(d, f.d) == 1 for f in fields)
        low = [0] * d
        low[0], low[j] = 1, b
        f = Quotient(5, low)
        assert f.irreducible_prime_degree()
        assert d > 4 * len(specs) + 3
        fields.append(f)
        ranks.append(rank(f.orbit(f.t, d), 5))
    assert min(ranks) > 2 * len(specs)
    f = fields[0]
    first, changed = f.t, f.frob(f.t)
    assert changed != first
    trace_a = f.add(*f.orbit(first, 31))
    trace_b = f.add(*f.orbit(changed, 31))
    assert trace_a == trace_b
    # r = (0,1,0,0,0), s = (1,1,0,0,0). Evaluate answer differences
    # in the changing subfield. Every other record cancels identically.
    for r in ((0, 1, 0, 0, 0), (1, 1, 0, 0, 0)):
        def changing_term(x, tr):
            return f.scale(r[0], tr if r[1] else x)
        assert changing_term(first, trace_a) == changing_term(changed, trace_b)
    assert 31 % f.p == 1
    print(f"F5, subfield degrees {[f.d for f in fields]}, Frobenius ranks {ranks}")
    print("g=0, target 1: distinct answers required, both physical packets coincide")

    # Rewriting the filtered packets using the same genuine seed pair.
    def native_filter(a):
        v = f.orbit(a, 6)
        return f.add(v[5], f.scale(-1, v[1]))
    shifted = f.add(first, f.one)
    assert first != shifted and native_filter(first) == native_filter(shifted)
    assert rank(f.orbit(shifted, f.d), 5) > 2 * len(fields)
    assert all((i**5-i) % 5 == 0 for i in range(5))
    k = fields[1]
    factor = k.add(k.frob(k.t), k.scale(-1, k.t))
    assert k.d > 2*5 and factor != k.zero
    masks = list(product(range(2), repeat=5))
    count = 0
    for i in range(5):
        for q in masks:
            r = tuple(b ^ (j == i) for j, b in enumerate(q))
            for j in range(5):
                delta = k.add(k.scale(r[j], factor), k.scale(-q[j], factor))
                assert k.scale(1-2*q[i], delta) == (factor if j == i else k.zero)
            count += 1
    print(f"F5: z^5-z fails at all base scalars, degree-37 rewrite valid on {count} honest edges")


def repeated_root():
    # F_3[t]/(t^3-t-1), with (sigma-1)t=1 and (sigma-1)^2 t=0.
    f = Quotient(3, [2, 2, 0])
    assert f.irreducible_prime_degree()
    def diff(x):
        return f.add(f.frob(x), f.scale(-1, x))
    def packets(x, y):
        header = diff(diff(y))
        return ((f.zero, header), (f.add(x, diff(y)), header))
    assert diff(f.t) == f.one
    assert packets(f.zero, f.zero) == packets(f.scale(-1, f.one), f.t)
    print("F27, target 1: repeated root defeats all scalar specialization tests")


def calibration():
    fields = [Quotient(2, [1, 1, 0]), Quotient(3, [2, 2, 0]), Quotient(5, [2, 0])]
    n = 3
    masks = list(product(range(2), repeat=n))
    for i in range(n):
        flipped = [tuple(bit ^ (j == i) for j, bit in enumerate(q)) for q in masks]
        assert Counter(flipped) == Counter(masks)
    for f in fields:
        assert f.irreducible_prime_degree()
        values = list(product(range(f.p), repeat=f.d))
        # Every basis input, plus all native triples for the smallest field.
        data = [(a, b, c) for a, b, c in product(values, repeat=3)] if f.p == 2 else [
            tuple(v if i == j else f.zero for i in range(n))
            for j in range(n) for v in values
        ]
        checks = 0
        for db in data:
            orbit = f.orbit(f.add(*db), 4)
            def packet(role, q):
                dot = f.add(*(f.scale(bit, x) for bit, x in zip(q, db)))
                y = f.add(dot, orbit[role])
                correction = f.add(orbit[role+2], f.scale(-1, orbit[0]))
                return y, correction
            for i, mask in product(range(n), masks):
                flipped = tuple(bit ^ (j == i) for j, bit in enumerate(mask))
                left, u = packet(0, mask)
                right, v = packet(1, flipped)
                raw = f.add(right, f.scale(-1, left), f.frob(u), f.scale(-1, v))
                assert f.scale(1-2*mask[i], raw) == db[i]
                checks += 1
        print(f"F{f.p ** f.d}: {checks} joint corrected edge/data checks; full query marginals identical")


if __name__ == "__main__":
    scattered()
    repeated_root()
    calibration()
