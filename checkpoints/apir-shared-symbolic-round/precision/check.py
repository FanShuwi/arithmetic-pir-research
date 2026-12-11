"""Exact tests for the two-site prime-power formal lift. Python standard library."""
from collections import Counter
from itertools import combinations, product
from math import factorial, prod


def add(*polys):
    return tuple(sum(poly[i] for poly in polys if i < len(poly))
                 for i in range(max(map(len, polys))))


def scale(poly, n):
    return tuple(n * value for value in poly)


def mul(a, b):
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] += x * y
    return tuple(out)


def power(poly, exponent):
    out = (1,)
    for _ in range(exponent):
        out = mul(out, poly)
    return out


def reduce_poly(poly, modulus):
    reduced = [n % modulus for n in poly]
    while reduced and not reduced[-1]:
        reduced.pop()
    return tuple(reduced)


def multis(b, total):
    if b == 1:
        yield (total,)
        return
    for k in range(total + 1):
        for rest in multis(b - 1, total - k):
            yield (k, *rest)


def local_rows(readouts, weights, prime, precision):
    exponent = prime ** (precision - 1)
    modulus = prime ** precision
    out = (0,)
    for alpha in multis(len(readouts), exponent):
        coeff = factorial(exponent) // prod(factorial(a) for a in alpha)
        if coeff % modulus == 0:
            continue
        word = (coeff * prod(v ** a for v, a in zip(weights, alpha)),)
        for row, a in zip(readouts, alpha):
            word = mul(word, power(row, a))
        out = add(out, word)
    return out


def gradient(column, name):
    rows = [(0,)] * len(name)
    for i in column:
        j, k = sorted(set(column) - {i})
        rows[i] = mul(name[j], name[k])
    return rows


def cubic():
    # r, left fillers, right fillers restricted independently to specified
    # univariate polynomial curves; all coefficients along these curves tested.
    r = [(2, 3, 1), (1, -1), (0, 2, 1), (3, 1)]
    left_fill = [(2, 1), (3, -1), (1, 0, 2), (0, 1)]
    right_fill = [(1, -1), (0, 2, 1), (-2, 1), (1, 2)]
    cols = list(combinations(range(4), 3))
    for precision in (1, 2, 3):
        D, modulus = 2 ** (precision - 1), 2 ** precision
        nz_raw = 0
        for target in cols:
            weights = [int(i in target) for i in range(4)]
            left = [add(x, scale(y, 2)) for x, y in zip(r, left_fill)]
            right = [add(x, (w,), scale(y, 2))
                     for x, y, w in zip(r, right_fill, weights)]
            unit = []
            for col in cols:
                rows_l, rows_r = gradient(col, left), gradient(col, right)
                A = add(*(scale(x, c) for x, c in zip(rows_l, weights)))
                B = add(*(scale(x, c) for x, c in zip(rows_r, weights)))
                assert reduce_poly(add(A, B, (-int(col == target),)), 2) == ()
                if col != target and reduce_poly(add(A, B), 8):
                    nz_raw += 1
                p_l = local_rows(rows_l, weights, 2, precision)
                p_r = local_rows(rows_r, weights, 2, precision)
                assert reduce_poly(add(p_l, scale(power(A, D), -1)), modulus) == ()
                assert reduce_poly(add(p_r, scale(power(B, D), -1)), modulus) == ()
                unit.append(add(p_l, scale(p_r, -((-1) ** D))))
            H = unit[cols.index(target)]
            inverse = add(*(power(add((1,), scale(H, -1)), k) for k in range(precision)))
            for col, val in zip(cols, unit):
                assert reduce_poly(add(mul(inverse, val), (-int(col == target),)), modulus) == ()
        print(f"cubic gradients mod {modulus}: 16 polynomial column checks;"
              f" raw sum nonzero off-target mod 8 on {nz_raw}/12")


def padded():
    # q=(r_1^2,r_2^2); over extensions of F2 squaring is bijective.
    # Independently add 2T to each role, then use one linear row per side.
    names = list(product(range(4), repeat=2))
    laws = [[], []]
    for target in range(2):
        marginal = [Counter(), Counter()]
        count = 0
        for seed in names:
            q = [x * x for x in seed]
            for s, t in product(names, repeat=2):
                left = [(x + 2 * e) % 4 for x, e in zip(q, s)]
                right = [(x + (j == target) + 2 * e) % 4
                         for j, (x, e) in enumerate(zip(q, t))]
                marginal[0][tuple(left)] += 1
                marginal[1][tuple(right)] += 1
                row = [(x*x - y*y) % 4 for x, y in zip(left, right)]
                inv = 2 - row[target]
                assert [(inv * x) % 4 for x in row] == [int(j == target) for j in range(2)]
                count += 1
        for role in (0, 1):
            assert len(marginal[role]) == 16 and set(marginal[role].values()) == {256}
            laws[role].append(marginal[role])
        assert count == 4096
    assert all(a == b for a, b in laws)
    print("Z/4 squared-mask protocol: 8,192 complete honest seeds across two targets;"
          " both marginals uniform on 16 names; all column units exact")


def parity():
    b, t = 4, 2
    def mobius(values):
        a = list(values)
        for j in range(b):
            for s in range(1 << b):
                if s & (1 << j):
                    a[s] -= a[s ^ (1 << j)]
        return a
    # Invert the square table on both sides over the integers.
    rows = [mobius([(s & c).bit_count() % 2 for c in range(1 << b)])
            for s in range(1 << b)]
    cols = [mobius(col) for col in zip(*rows)]
    for i, col in enumerate(cols):
        for j, x in enumerate(col):
            assert x == ((-2)**(i.bit_count()-1) if i == j and i else 0)
    orders = Counter((2**t)//(2**(i.bit_count()-1))
                     for i in range(1, 1 << b) if i.bit_count() <= t)
    assert orders == {2: 6, 4: 4}
    print("integer Boolean parity table 16 x 16: two-sided inversion diagonal;"
          " mod 4 shared-span invariant factors 4^4, 2^6; minimum ten rows")


if __name__ == "__main__":
    cubic()
    padded()
    parity()
