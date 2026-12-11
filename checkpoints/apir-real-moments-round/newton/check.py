"""Exact tests for the divided-power moment obstruction. Standard library only."""
from functools import reduce
from itertools import combinations
from math import comb, factorial, gcd, prod


def choose(n, k):
    if n < 0:
        return (-1) ** k * comb(k - n - 1, k)
    return comb(n, k) if k <= n else 0


def primes(n):
    return [x for x in range(2, n + 1) if all(x % d for d in range(2, int(x ** 0.5) + 1))]


def digit_sum(n, p):
    val = 0
    while n:
        n, digit = divmod(n, p)
        val += digit
    return val


def partitions(total, length, minimum=1):
    if length == 0:
        if total == 0:
            yield ()
        return
    for val in range(minimum, total // length + 1):
        for tail in partitions(total - val, length - 1, val):
            yield (val,) + tail


def gcd_exact(D, m):
    seq = (factorial(D) // prod(factorial(v) for v in part) for part in partitions(D, m))
    return reduce(gcd, seq)


def gcd_formula(D, m):
    return prod(p ** max(0, (m - digit_sum(D, p) + p - 2) // (p - 1)) for p in primes(D))


def mixed_profiles(m, D):
    # The zero-coordinate (z-axis) exponent is unrestricted. The remaining
    # factors are symmetric in the diagonal AND coefficient.
    for total in range(m, D + 1):
        for kz in range(total - m + 1):
            for indices in partitions(total - kz, m):
                yield (kz,) + indices


def diagonal(ks, z):
    return prod(choose(z, k) for k in ks)


def leading_newton(ks, z0, step):
    D = sum(ks)
    return sum((-1) ** (D - r) * comb(D, r) * diagonal(ks, z0 + step * r) for r in range(D + 1))


class Span:
    def __init__(self, p):
        self.p = p
        self.rows = {}

    def reduce(self, vector):
        row = [x % self.p for x in vector]
        for i in sorted(self.rows):
            scale = row[i]
            if scale:
                row = [(x - scale * y) % self.p for x, y in zip(row, self.rows[i])]
        return row

    def add(self, vector):
        row = self.reduce(vector)
        pivot = next((i for i, x in enumerate(row) if x), None)
        if pivot is not None:
            inv = pow(row[pivot], -1, self.p)
            self.rows[pivot] = [x * inv % self.p for x in row]


def moments(m, d):
    D = m + 2 * d
    s = (D + 1).bit_length()
    points = [(1 << s) - 1 - 2 * q for q in range(1 << s)]
    profiles = list(mixed_profiles(m, D))
    checks = 0
    for p in primes(D):
        span = Span(p)
        max_q_deg = 0 if p <= 2 * d + 1 else d
        masks = [sum(1 << j for j in group) for k in range(max_q_deg + 1) for group in combinations(range(s), k)]
        for mask in masks:
            for e in range(D - d):
                span.add([int(q & mask == mask) * choose(z, e) for q, z in enumerate(points)])
        for ks in profiles:
            assert not any(span.reduce([diagonal(ks, z) for z in points])), (m, d, p, ks)
            checks += 1
    print(f'm={m} d={d} D={D} primes={primes(D)} mixed_columns={len(profiles)} span_checks={checks} sharp_gcd={gcd_exact(D,m)}')
    return checks


if __name__ == '__main__':
    for D in range(1, 34):
        for m in range(1, D + 1):
            assert gcd_exact(D, m) == gcd_formula(D, m)
    print('Sharp gcd: exhaustive unordered positive compositions for 561 (D,m) pairs, 1 <= m <= D <= 33.')
    for ks in mixed_profiles(8, 12):
        D = sum(ks)
        assert leading_newton(ks, 37, -2) == (-2) ** D * factorial(D) // prod(factorial(k) for k in ks)
    print('Top finite differences: exact integer comparison on the shifted step -2 progression.')
    total = sum(moments(m,d) for m,d in [(5,1),(8,2),(11,3),(14,4)])
    print(f'All {total} prime × Newton-column memberships verified on the full sign cubes.')
