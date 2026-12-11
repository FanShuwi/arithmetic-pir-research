"""Exact binary experiment for the Frobenius-span dictionary."""
from itertools import product
from collections import Counter
from math import lcm


def mul(a, b):
    out = 0
    while b:
        if b & 1:
            out ^= a
        a <<= 1
        b >>= 1
    return out


def divrem(a, b):
    assert b
    quotient = 0
    while a.bit_length() >= b.bit_length():
        j = a.bit_length() - b.bit_length()
        quotient ^= 1 << j
        a ^= b << j
    return quotient, a


def exact(a, b):
    q, rem = divrem(a, b)
    assert not rem
    return q


def gcd(a, b):
    while b:
        a, b = b, divrem(a, b)[1]
    return a


def modpow(a, k, modulus):
    v = 1
    while k:
        if k & 1:
            v = divrem(mul(v, a), modulus)[1]
        a = divrem(mul(a, a), modulus)[1]
        k >>= 1
    return divrem(v, modulus)[1]


def irreducible_12():
    for f in range(4097, 8192, 2):
        if (modpow(2, 4096, f) == 2
                and all(gcd(modpow(2, 1 << d, f) ^ 2, f) == 1 for d in (4, 6))):
            return f
    raise ArithmeticError


FIELD_MODULUS = irreducible_12()


def frob(x):
    return divrem(mul(x, x), FIELD_MODULUS)[1]


def apply(poly, x):
    out = 0
    while poly:
        if poly & 1:
            out ^= x
        x = frob(x)
        poly >>= 1
    return out


def orbit_and_ann(x):
    pivots = {}
    cols = []
    for j in range(13):
        v, relation = x, 1 << j
        while v and (pivot := v.bit_length()) in pivots:
            value, coeff = pivots[pivot]
            v ^= value
            relation ^= coeff
        if not v:
            return cols, relation
        pivots[v.bit_length()] = v, relation
        cols.append(x)
        x = frob(x)
    raise ArithmeticError


def combine(a, b, R):
    A, B = orbit_and_ann(a)[1], orbit_and_ann(b)[1]
    L = mul(exact(A, gcd(A, B)), B)
    assert L.bit_length() - 1 <= R
    S = gcd(L, modpow(exact(L, A), R, L))
    D = exact(L, S)
    g = apply(exact(A, D), a) ^ apply(exact(B, S), b)
    assert orbit_and_ann(g)[1] == L
    return g


def degree(x):
    v = frob(x)
    for d in range(1, 13):
        if v == x:
            return d
        v = frob(v)
    raise ArithmeticError


def xor(xs):
    val = 0
    for x in xs:
        val ^= x
    return val


def main():
    x, y = [next(t for t in range(1, 4096) if degree(t) == d and len(orbit_and_ann(t)[0]) == d)
            for d in (3, 4)]
    db = [x, y, 1, frob(x), frob(y)]
    g = 0
    for item in db:
        g = combine(g, item, 6)
    cols, ann = orbit_and_ann(g)
    assert len(cols) == 6 and lcm(*(degree(t) for t in db)) == 12
    # Coordinates explicitly enumerated only for this independent 6-dimensional test oracle.
    basis_table = {xor(v for v, use in zip(cols, bits) if use): bits
                   for bits in product(range(2), repeat=len(cols))}
    assert len(basis_table) == 64
    coordinates = [basis_table[item] for item in db]
    masks = list(product(range(2), repeat=len(db)))
    packets = {}
    for mask in masks:
        bits = [xor(r * row[k] for r, row in zip(mask, coordinates)) for k in range(6)]
        packets[mask] = g, xor(v*b for v,b in zip(cols,bits))
    for i, item in enumerate(db):
        rightnames = []
        for mask in masks:
            partner = tuple(t ^ (k == i) for k,t in enumerate(mask))
            rightnames.append(partner)
            g1, l = packets[mask]
            g2, r = packets[partner]
            assert g1 == g2 == g
            digits = [a ^ b for a,b in zip(basis_table[l],basis_table[r])]
            assert xor(v*b for v,b in zip(cols,digits)) == item
        assert Counter(rightnames) == Counter(masks)
    print(f"F_2^12 modulus={FIELD_MODULUS:#x}, source degrees {[degree(v) for v in db]}, compositum degree 12")
    print(f"Frobenius span dimension {len(cols)}, annihilator {ann:#b}, header {g:#x}; {len(db)*len(masks)} complete target/seed pairs")


if __name__ == "__main__":
    main()
