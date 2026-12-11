"""Exact tests of the odd-primary sampling lemma; no complex arithmetic."""
from itertools import product
from math import gcd


def remainder(poly, divisor):
    while poly.bit_length() >= divisor.bit_length():
        poly ^= divisor << (poly.bit_length() - divisor.bit_length())
    return poly


def binary_field_product(u):
    irred = next(poly for poly in range((1 << u) + 1, 2 << u, 2)
                 if all(remainder(poly, test) for deg in range(1, u // 2 + 1)
                        for test in range(1 << deg, 2 << deg)))
    def mul(a, b):
        result = 0
        while b:
            if b & 1:
                result ^= a
            b >>= 1
            a = remainder(a << 1, irred)
        return result
    return mul


def hyperbolic_cross(k, budget):
    if k == 0:
        yield ()
        return
    for a in range(budget):
        for rest in hyperbolic_cross(k - 1, budget // (a + 1)):
            yield (a,) + rest


def offsets(r, m, d):
    if d == 1:
        return {(0,) * r}
    u = (2 * (r + 1) * (d * d + 1) - 1).bit_length()
    k = (d * d).bit_length()
    mul = binary_field_product(u)
    generators = set()
    for a in range(1 << u):
        powers = [1]
        for _ in range(1, r):
            powers.append(mul(a, powers[-1]))
        for scale in range(1, 1 << u):
            values = [mul(scale, p) for p in powers]
            # Permuting the k vectors preserves the hyperbolic cross.
            rows = tuple(sorted(tuple((v >> j) & 1 for v in values) for j in range(k)))
            generators.add(rows)
    result = set()
    exponents = list(hyperbolic_cross(k, d))
    for rows in generators:
        for alpha in exponents:
            result.add(tuple(sum(a * row[t] for a, row in zip(alpha, rows)) % m
                             for t in range(r)))
    return result


def rank_mod(rows, p):
    basis = {}
    for row in rows:
        row = list(row)
        for j, value in enumerate(row):
            if not value:
                continue
            if j not in basis:
                inv = pow(value, -1, p)
                basis[j] = [v * inv % p for v in row]
                break
            row = [(a - value * b) % p for a, b in zip(row, basis[j])]
    return len(basis)


def odd_part(a):
    if a == 0:
        return 0
    while a % 2 == 0:
        a //= 2
    return a


def run():
    r, m, d = 4, 8, 4  # empty, two singleton monomials and their product
    sample = offsets(r, m, d)
    zero = (0, 0, 0, 0)
    supports = [
        [zero, (4, 0, 0, 0), (0, 4, 0, 0), (4, 4, 0, 0)],
        [zero, (1, 0, 0, 0), (3, 4, 0, 0), (2, 2, 4, 5)],
    ]
    for p in (17, 41, 73):
        root = next(z for z in range(p) if pow(z, m, p) == 1 and pow(z, m//2, p) != 1)
        for support in supports:
            rows = ([pow(root, sum(a*b for a,b in zip(s, char)) % m, p)
                     for char in support] for s in sorted(sample))
            assert rank_mod(rows, p) == len(support)
    def f(x):
        phase = (x[0] + x[1] + 2*x[3]) % 4
        sign = (-1) ** (x[2] % 2)
        return 5 * (2 + sign + (2, 0, -2, 0)[phase])
    states = list(product(range(m), repeat=r))
    global_gcd = gcd(*(f(x) for x in states))
    observed = set()
    for x in states:
        g = 0
        for s in sample:
            g = gcd(g, f(tuple((u+v) % m for u,v in zip(x,s))))
            if g == global_gcd:
                break
        assert odd_part(g) == odd_part(global_gcd) == 5
        observed.add(g)
    print(f"m={m}, r={r}, d={d}, {len(sample)} distinct offsets, {len(states)} translations")
    print("Six exact character matrix ranks = 4 over F17,F41,F73; example local gcds", sorted(observed))
    even_plane = [b for b in product(range(2), repeat=3) if sum(b) % 2 == 0]
    restrictions = {tuple(1 for _ in even_plane)}
    restrictions.update(tuple((-1)**b[j] for b in even_plane) for j in range(3))
    assert len(restrictions) == 4
    assert gcd(*(sum(b) for b in even_plane)) == 2
    assert gcd(*(sum(b) for b in product(range(2), repeat=3))) == 1
    print("Parity boundary: 4 distinct restricted characters; subgroup gcd 2, global gcd 1")


if __name__ == "__main__":
    run()
