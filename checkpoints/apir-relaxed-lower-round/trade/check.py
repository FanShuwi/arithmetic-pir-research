"""Exact checks for the affine generic-translate transfer."""
from collections import Counter
from itertools import product
from fractions import Fraction


def mul(x, y, modulus, order):
    value = 0
    while y:
        if y & 1:
            value ^= x
        y >>= 1
        x <<= 1
        if x & order:
            x ^= modulus
    return value


def native_replay(order, modulus, n=3):
    field = range(order)
    coordinates = list(product(field, repeat=n))
    marginal_left = Counter()
    marginal_right = Counter()
    inverter = {a: next(b for b in field if mul(a, b, modulus, order) == 1)
                for a in range(1, order)}
    products = [[mul(a, b, modulus, order) for b in field] for a in field]

    def dot(v, x):
        value = 0
        for a, b in zip(v,x):
            value ^= products[a][b]
        return value

    largest_error = Fraction(0)
    edge_count = 0
    for i in range(n):
        left = Counter()
        right = Counter()
        data_failures = Counter()
        for v, t, z in product(coordinates, field, field):
            v2 = tuple(a ^ (j == i) for j, a in enumerate(v))
            t2 = t ^ (z if i % 2 else 0)
            left[v,t] += 1
            right[v2,t2] += 1
            edge_count += 1
            low_name = all(a < 2 for a in v)
            assert low_name == all(b < 2 for b in v2)
            for x in coordinates:
                erased = low_name and any(a >= 2 for a in x)
                answer1 = answer2 = 0
                if not erased:
                    answer1 = products[t or 1][dot(v,x)]
                    answer2 = products[t2 or 1][dot(v2,x)]
                value = products[inverter[t or 1]][answer1] ^ products[inverter[t2 or 1]][answer2]
                if value != x[i]:
                    data_failures[x] += 1
        if i == 0:
            marginal_left, marginal_right = left, right
        assert (left, right) == (marginal_left, marginal_right)
        largest_error = max(largest_error, Fraction(max(data_failures.values(), default=0),sum(left.values())))
    assert largest_error == (0 if order == 2 else Fraction(2,order)**n)
    print(f"F_{order}, N={n}: {edge_count} complete honest seed-targets; perfect marginals; worst data error {largest_error}")


def synthetic(n=3, h=2):
    width = n + 1
    all_coeffs = list(range(1 << (n+2)))
    low_mask = (1 << width) - 1
    baseline = None
    total = len(all_coeffs)**(h+1)
    missing = []
    for i in range(n):
        right = Counter()
        left = Counter()
        not_spanned = 0
        for v in product(all_coeffs, repeat=h+1):
            # Last source bit is the independent shift of the auxiliary coordinate.
            ltuple = tuple(x & low_mask for x in v)
            rtuple = tuple(x ^ ((v[j] >> width) << n if i % 2 else 0)
                           ^ (1 << i if j == 0 else 0)
                           for j,x in enumerate(ltuple))
            left[ltuple] += 1
            right[rtuple] += 1
            if i%2 and not any(x >> width for x in v[1:]):
                not_spanned += 1
            # Evaluate one good translate in F16. The common constant 8 lies
            # outside the binary span of 1, 2, 4, hence v is never binary.
            for j in range(n):
                q1 = 8
                q2 = 8
                for k in range(h+1):
                    q1 ^= ((ltuple[k] >> j)&1) << k
                    q2 ^= ((rtuple[k] >> j)&1) << k
                assert q1 >= 8 and q2 >= 8
                assert q1 ^ q2 == (i == j)
        if baseline is None:
            baseline = (left,right)
        assert (left,right) == baseline
        assert len(left) == 2**(width*(h+1)) == len(right)
        lost = Fraction(not_spanned,total)
        assert lost == (Fraction(1, 2**h) if i%2 else 0)
        missing.append(str(lost))
    print(f"Generic-translate simulation: {n*total} edges; {(h+1)*width}-bit local names; target-independent complete marginals; lost-rank fractions {', '.join(missing)}")


if __name__ == '__main__':
    native_replay(2, 0b11)
    native_replay(4, 0b111)
    synthetic()
